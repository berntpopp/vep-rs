// Copyright (c) 2026-present Natera, Inc.
// Licensed under the Apache License, Version 2.0 (see LICENSE).

//! The startup check in a binary of its own: this test binary carries the
//! constructor `vep_core::cpu_floor_check!` adds, which returns on the CPU the
//! binary was built for.

vep_core::cpu_floor_check!("cpu-floor-test");

#[test]
fn the_check_passes_on_the_cpu_the_binary_was_built_for() {
    // The constructor ran before the harness: a refusal would have ended the
    // process with status 1 before this test.
    #[cfg(all(target_arch = "x86_64", target_os = "linux"))]
    {
        use vep_core::cpu_floor::{missing, EXT1_ECX, LEAF1_ECX, LEAF7_EBX, NAMED, XCR0};
        assert!(!missing(NAMED[0], NAMED[1], NAMED[2], NAMED[3]));
        assert!(!missing(LEAF1_ECX, LEAF7_EBX, EXT1_ECX, XCR0));
    }
    #[cfg(all(target_arch = "aarch64", target_os = "linux"))]
    {
        use vep_core::cpu_floor::{lack, lacks, Lack, NEEDS};
        const AT_HWCAP: std::ffi::c_ulong = 16;
        const AT_HWCAP2: std::ffi::c_ulong = 26;
        extern "C" {
            fn getauxval(kind: std::ffi::c_ulong) -> std::ffi::c_ulong;
        }
        // SAFETY: the C library's reader of the two feature words the kernel
        // hands every process; it takes a plain integer and returns one.
        let (hwcap, hwcap2) = unsafe { (getauxval(AT_HWCAP), getauxval(AT_HWCAP2)) };
        assert_eq!(lack(hwcap, hwcap2, &NEEDS), Lack::Nothing);
        assert_eq!(lacks(hwcap, hwcap2, &NEEDS), Lack::Nothing as u32);
    }
}
