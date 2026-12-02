// Copyright (c) 2026-present Natera, Inc.
// Licensed under the Apache License, Version 2.0 (see LICENSE).

//! Entry point for the VEP Rust CLI binary.
//!
//! Exit status: 0 on success, and when the command line asks for help or the
//! version or names no argument at all (the usage, as `vep` prints it, vep:29);
//! 1 on a refusal or a failed run, after `ERROR: [<component>] <message>` on
//! standard error, one line unless the message carries a second; 2 on an
//! argument syntax error, in clap's words.
//! A line standard error refuses is dropped (`vep_cli::stderr`), and the exit
//! status is the run's either way.
//!
//! The command line is read through [`argv::prepass`] first, which adds the
//! flags of the `--config` file, `<dir>/vep.ini` and the `VEP_*` variables
//! behind the command line's own and spells every option as the parser
//! declares it. `vep filter ...` and `vep recode ...` are the companion tools
//! (`vep_cli::filter_cli`, `vep_cli::recode_cli`), dispatched on their
//! first word before any of that, and each reads its own options. `vep filter`
//! reads none of the sources above; `vep recode` reads all three behind its
//! command line (`argv::with_config_file`).
//!
//! The process ends as soon as its outputs are written and closed: the loaded
//! cache is left to the operating system, which reclaims the heap in one step
//! (`Teardown::LeaveToExit`), and the exit skips the runtime's and the
//! allocator's own teardown. An allocator asked to report at exit
//! ([`allocator_reports_at_exit`]) gets the full teardown instead, so the
//! report prints.
//!
//! While the process runs, the allocator keeps the memory the run frees and
//! reuses it ([`keep_freed_memory`]); `MIMALLOC_PURGE_DELAY` gives it a delay
//! after which it returns freed memory to the operating system instead.

use std::ffi::OsString;
use std::io::Write;

use tracing_subscriber::filter::filter_fn;
use tracing_subscriber::prelude::*;

use vep_cli::config::{self, CliError, ParseFailure};
use vep_cli::runner::Teardown;
use vep_cli::{args, argv, status_colour, stderr, warnings};

vep_core::cpu_floor_check!("vep");

/// The annotation path allocates and frees per (variant x transcript
/// consequence), and glibc malloc dominates its profile; mimalloc's
/// thread-local heaps take that cost off the rayon workers.
#[cfg(feature = "mimalloc")]
#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

fn main() {
    keep_freed_memory();
    stderr::drop_refused_writes();
    let teardown = if allocator_reports_at_exit() {
        Teardown::Release
    } else {
        Teardown::LeaveToExit
    };
    let code = run(std::env::args_os().collect(), teardown);
    end_process(code, teardown)
}

/// Whether the allocator prints a report when the process ends, which the
/// immediate exit of [`end_process`] would skip: mimalloc's `show_stats` and
/// `verbose` options, the second and third members of its `mi_option_e`, set
/// by `MIMALLOC_SHOW_STATS`, `MIMALLOC_VERBOSE` or a build's own defaults.
#[cfg(feature = "mimalloc")]
fn allocator_reports_at_exit() -> bool {
    const MI_OPTION_SHOW_STATS: std::ffi::c_int = 1;
    const MI_OPTION_VERBOSE: std::ffi::c_int = 2;
    extern "C" {
        fn mi_option_is_enabled(option: std::ffi::c_int) -> bool;
    }
    // SAFETY: a read of two options of the allocator this binary links; the
    // function takes a plain integer and touches nothing of ours.
    unsafe { mi_option_is_enabled(MI_OPTION_SHOW_STATS) || mi_option_is_enabled(MI_OPTION_VERBOSE) }
}

#[cfg(not(feature = "mimalloc"))]
fn allocator_reports_at_exit() -> bool {
    false
}

/// mimalloc's `purge_delay` option, the sixteenth member of its `mi_option_e`:
/// the milliseconds the allocator waits before it returns freed memory to the
/// operating system, 0 for no wait and -1 for never returning it.
#[cfg(feature = "mimalloc")]
const MI_OPTION_PURGE_DELAY: std::ffi::c_int = 15;

/// Tells the allocator to keep the memory the run frees, where its own default
/// returns it to the operating system after a delay: a run frees and takes
/// memory batch after batch, and a page handed back is faulted in again by a
/// later batch. The call sets the default of mimalloc's `purge_delay` to -1
/// and leaves a delay the environment gave (`MIMALLOC_PURGE_DELAY`) as it is.
#[cfg(feature = "mimalloc")]
fn keep_freed_memory() {
    extern "C" {
        fn mi_option_set_default(option: std::ffi::c_int, value: std::ffi::c_long);
    }
    // SAFETY: a write of one option of the allocator this binary links, a plain
    // integer the allocator reads at each purge; `main` makes it before any
    // other thread starts. The function takes two plain integers and touches
    // nothing of ours.
    unsafe { mi_option_set_default(MI_OPTION_PURGE_DELAY, -1) }
}

#[cfg(not(feature = "mimalloc"))]
fn keep_freed_memory() {}

/// Ends the process with `code` once every output is written and closed.
/// Standard output is flushed first. Under `Teardown::LeaveToExit` the exit
/// skips the runtime's and the allocator's teardown, which would walk a heap the
/// kernel is about to reclaim; under `Teardown::Release` it is the ordinary
/// one, with the allocator's exit hook and its report.
fn end_process(code: i32, teardown: Teardown) -> ! {
    let _ = std::io::stdout().flush();
    match teardown {
        Teardown::Release => std::process::exit(code),
        Teardown::LeaveToExit => exit_immediately(code),
        _ => std::process::exit(code),
    }
}

#[cfg(unix)]
fn exit_immediately(code: i32) -> ! {
    extern "C" {
        fn _exit(status: std::ffi::c_int) -> !;
    }
    // SAFETY: `_exit` takes one plain integer, never returns and runs no
    // handler of ours; every output is written and closed before it is reached.
    unsafe { _exit(code) }
}

#[cfg(not(unix))]
fn exit_immediately(code: i32) -> ! {
    std::process::exit(code)
}

fn run(argv: Vec<OsString>, teardown: Teardown) -> i32 {
    if argv.len() < 2 {
        let mut command = args::Args::command_with_error_table();
        if command.print_long_help().is_err() {
            return 1;
        }
        return 0;
    }
    if argv[1] == "filter" {
        return vep_cli::filter_cli::run(argv[2..].to_vec());
    }
    if argv[1] == "recode" {
        return vep_cli::recode_cli::run(argv[2..].to_vec());
    }

    let prepassed = match argv::prepass_with_sources(argv, std::env::vars_os()) {
        Ok(prepassed) => prepassed,
        Err(error) => {
            stderr::write(format_args!("{error}\n"));
            return 1;
        }
    };
    let parsed = match config::parse_command_line(prepassed.argv) {
        Ok(parsed) => parsed.with_defined_off(
            prepassed
                .defined_off
                .iter()
                .map(|(flag, value)| (flag.as_str(), value.as_str())),
        ),
        Err(ParseFailure::Usage(error)) => error.exit(),
        Err(ParseFailure::Refused(error)) => {
            stderr::write(format_args!("{error}\n"));
            return 1;
        }
        Err(failure) => {
            stderr::write(format_args!("{failure}\n"));
            return 1;
        }
    };

    // vep:32 warns before anything else and whatever --quiet says; its line
    // ends with a space before the newline.
    if let [_, .., last] = parsed.args.output_file.as_slice() {
        stderr::write(format_args!(
            "WARNING: More than one output file command-line flag provided. Using the last value provided: '{last}' \n"
        ));
    }

    // Every warning goes to the sink instead of the status layer, whatever the
    // level, so --quiet keeps it in the warnings file (BaseVEP.pm:821 drops the
    // standard-error copy alone). --quiet silences every status message
    // (BaseVEP.pm:782), --verbose beside it included: the pair passes under --safe.
    let status_level = if parsed.args.quiet {
        tracing::Level::ERROR
    } else if parsed.args.verbose {
        tracing::Level::DEBUG
    } else {
        tracing::Level::INFO
    };
    let quiet = parsed.args.quiet;
    let status = tracing_subscriber::fmt::layer()
        .with_ansi(status_colour::on_standard_error())
        .with_writer(|| stderr::Stream)
        .with_filter(filter_fn(move |metadata| {
            *metadata.level() != tracing::Level::WARN && *metadata.level() <= status_level
        }));
    let warnings_layer = warnings::WarningLayer.with_filter(filter_fn(|metadata| {
        *metadata.level() == tracing::Level::WARN
    }));
    tracing_subscriber::registry()
        .with(status)
        .with(warnings_layer)
        .init();
    // Configured before the resolution, whose own warnings are the run's too. A
    // skip names no line number once --input_data is given, whatever its value
    // (BaseVEP.pm:854 tests `defined`), while the value decides what is read.
    let warnings_target = warnings::target_for(&config::warning_file_for_parsed(&parsed));
    // A warning creates the warnings file, and the resolution below can raise
    // one, so a warnings file named at a Parquet output path or inside it is
    // refused before the sink takes it.
    #[cfg(feature = "parquet")]
    if let Some(refusal) = config::warnings_file_in_the_parquet_output(&parsed, &warnings_target) {
        stderr::write(format_args!("{refusal}\n"));
        return 1;
    }
    warnings::global().configure(warnings_target, quiet, parsed.args.input_data.is_some());
    // A file the flag names is tested with the run's other files; the file
    // under the default name is opened by the first warning alone, as
    // Ensembl VEP opens it (BaseVEP.pm:817).
    if config::named_warning_file(&parsed.args).is_some() {
        warnings::global().test_file_before_first_record();
    }

    let config = match config::Config::from_parsed(parsed) {
        Ok(config) => config,
        Err(error) => {
            stderr::write(format_args!("{error}\n"));
            return 1;
        }
    };

    // The resolved knobs are a property of the configuration and the input, so
    // they print before any cache is resolved or opened.
    if config.resolved_config {
        let written =
            vep_cli::runner::write_resolved_config(&config, &mut std::io::stdout().lock());
        return exit_status(written);
    }

    // Cache shards parse on rayon's global pool, whose threads would otherwise
    // inherit the name of whichever thread first touches it; --parse_threads
    // sets its width, the pool's own default (the available parallelism) when
    // the flag is 0.
    if let Err(error) = rayon::ThreadPoolBuilder::new()
        .thread_name(|i| format!("vep-parse-{i}"))
        .num_threads(config.parse_threads.unwrap_or(0))
        .build_global()
    {
        stderr::write(format_args!(
            "{}\n",
            CliError::new("run", error.to_string())
        ));
        return 1;
    }

    if !quiet {
        stderr::write(format_args!(
            "-------------------- -------------------- --------------------\n"
        ));
        stderr::write(format_args!(
            "Ensembl VEP (Rust)   v{}.{}\n",
            vep_core::VEP_VERSION,
            vep_core::VEP_SUB_VERSION,
        ));
        stderr::write(format_args!(
            "-------------------- -------------------- --------------------\n"
        ));
    }

    exit_status(vep_cli::runner::Runner::new(config).and_then(|runner| runner.run_with(teardown)))
}

/// The exit status of a run or a `--resolved_config` probe: 0 when it succeeded,
/// else 1 after its `ERROR: [<component>] <message>` line on standard error.
fn exit_status(result: anyhow::Result<()>) -> i32 {
    match result {
        Ok(()) => 0,
        Err(error) => {
            stderr::write(format_args!("{}\n", CliError::from_run(&error)));
            1
        }
    }
}

#[cfg(all(test, feature = "mimalloc"))]
mod tests {
    use super::{keep_freed_memory, MI_OPTION_PURGE_DELAY};

    const VARIABLE: &str = "MIMALLOC_PURGE_DELAY";

    /// The allocator's purge delay as this process holds it.
    fn purge_delay() -> std::ffi::c_long {
        extern "C" {
            fn mi_option_get(option: std::ffi::c_int) -> std::ffi::c_long;
        }
        // SAFETY: a read of one option of the allocator this binary links; the
        // function takes a plain integer and touches nothing of ours.
        unsafe { mi_option_get(MI_OPTION_PURGE_DELAY) }
    }

    /// The start-up call leaves the purge delay at -1, never, in a process whose
    /// environment names none, and at the environment's delay in one that names
    /// it: a whole number is that delay, and any other text leaves the delay the
    /// allocator read from it before the call, or -1 where the allocator refuses
    /// the text. The test runs itself again as a child process under
    /// `MIMALLOC_PURGE_DELAY=250`, which also holds the option's number to the
    /// option the variable names.
    #[test]
    fn freed_memory_is_kept_unless_the_environment_gives_a_purge_delay() {
        let read_at_start = purge_delay();
        keep_freed_memory();
        if let Ok(given) = std::env::var(VARIABLE) {
            match given.parse::<std::ffi::c_long>() {
                Ok(delay) => assert_eq!(purge_delay(), delay, "{VARIABLE}={given}"),
                Err(_) => assert!(
                    [read_at_start, -1].contains(&purge_delay()),
                    "{VARIABLE}={given}: {} after {read_at_start}",
                    purge_delay()
                ),
            }
            return;
        }
        assert_eq!(purge_delay(), -1);
        let child = std::process::Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "tests::freed_memory_is_kept_unless_the_environment_gives_a_purge_delay",
            ])
            .env(VARIABLE, "250")
            .output()
            .unwrap();
        let stdout = String::from_utf8_lossy(&child.stdout);
        assert!(
            child.status.success() && stdout.contains("test result: ok. 1 passed"),
            "{stdout}{}",
            String::from_utf8_lossy(&child.stderr)
        );
    }
}
