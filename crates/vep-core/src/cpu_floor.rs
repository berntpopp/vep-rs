// Copyright (c) 2026-present Natera, Inc.
// Licensed under the Apache License, Version 2.0 (see LICENSE).

//! The build's name, read from the target features the binary was compiled
//! with, and the startup check that refuses, in one line, a Linux processor
//! too old for the build, where the binary would otherwise die of an illegal
//! instruction.
//!
//! A build with `-C target-cpu` above the target's default (`x86-64-v3`,
//! `neoverse-v1`, `native`) may run instructions of that processor from its
//! first Rust constructor on, so the check is assembly alone:
//! [`cpu_floor_check!`](crate::cpu_floor_check) puts a constructor into the
//! binary's `.init_array.00000`, which runs before every other constructor of
//! the binary. On x86_64 the constructor reads CPUID; on aarch64 it reads the
//! kernel's two feature words, `AT_HWCAP` and `AT_HWCAP2`. A default build
//! requires no bit, and its check passes on every processor.

/// Whether `name` is the bytes `text[start..end]`.
const fn is_at(text: &[u8], start: usize, end: usize, name: &str) -> bool {
    let name = name.as_bytes();
    if name.len() != end - start {
        return false;
    }
    let mut i = 0;
    while i < name.len() {
        if text[start + i] != name[i] {
            return false;
        }
        i += 1;
    }
    true
}

/// Whether `a` and `b` are the same text.
const fn same(a: &str, b: &str) -> bool {
    is_at(a.as_bytes(), 0, a.len(), b)
}

/// The start and the end of the first word of the space-separated `list` at
/// or after `from`.
const fn word(list: &[u8], from: usize) -> Option<(usize, usize)> {
    let mut start = from;
    while start < list.len() && list[start] == b' ' {
        start += 1;
    }
    if start == list.len() {
        return None;
    }
    let mut end = start;
    while end < list.len() && list[end] != b' ' {
        end += 1;
    }
    Some((start, end))
}

/// A target feature by the compiler's name, and whether the binary was
/// compiled with it.
pub type Compiled = (&'static str, bool);

/// Whether the build was compiled with `name`.
const fn has(compiled: &[Compiled], name: &str) -> bool {
    let mut i = 0;
    while i < compiled.len() {
        if compiled[i].1 && same(compiled[i].0, name) {
            return true;
        }
        i += 1;
    }
    false
}

/// Whether the build was compiled with every feature of the space-separated
/// `list`.
const fn has_all(compiled: &[Compiled], list: &str) -> bool {
    let list = list.as_bytes();
    let mut at = 0;
    while let Some((start, end)) = word(list, at) {
        let mut i = 0;
        let mut found = false;
        while i < compiled.len() {
            found |= compiled[i].1 && is_at(list, start, end, compiled[i].0);
            i += 1;
        }
        if !found {
            return false;
        }
        at = end;
    }
    true
}

/// Whether the build was compiled with no feature outside the
/// space-separated `list`.
const fn has_only(compiled: &[Compiled], list: &str) -> bool {
    let list = list.as_bytes();
    let mut i = 0;
    while i < compiled.len() {
        if compiled[i].1 {
            let mut at = 0;
            let mut listed = false;
            while let Some((start, end)) = word(list, at) {
                listed |= is_at(list, start, end, compiled[i].0);
                at = end;
            }
            if !listed {
                return false;
            }
        }
        i += 1;
    }
    true
}

macro_rules! compiled {
    ($($name:literal)*) => {
        &[$(($name, cfg!(target_feature = $name))),*]
    };
}

// The lists hold the feature names `cfg!` reads on a stable compiler; a
// feature outside them is not seen, and a build that adds only such a feature
// to a named target reads as that target.
/// The features the build's name is read from.
#[cfg(target_arch = "x86_64")]
pub const COMPILED: &[Compiled] = compiled!(
    "adx" "aes" "avx" "avx2" "avx512bf16" "avx512bitalg" "avx512bw" "avx512cd" "avx512dq"
    "avx512f" "avx512fp16" "avx512ifma" "avx512vbmi" "avx512vbmi2" "avx512vl" "avx512vnni"
    "avx512vp2intersect" "avx512vpopcntdq" "avxifma" "avxneconvert" "avxvnni" "avxvnniint16"
    "avxvnniint8" "bmi1" "bmi2" "cmpxchg16b" "f16c" "fma" "fxsr" "gfni" "kl" "lzcnt" "movbe"
    "pclmulqdq" "popcnt" "rdrand" "rdseed" "sha" "sha512" "sm3" "sm4" "sse" "sse2" "sse3"
    "sse4.1" "sse4.2" "ssse3" "vaes" "vpclmulqdq" "widekl" "xsave" "xsavec" "xsaveopt" "xsaves"
);

/// The features the build's name is read from.
#[cfg(target_arch = "aarch64")]
pub const COMPILED: &[Compiled] = compiled!(
    "aes" "bf16" "bti" "crc" "dit" "dotprod" "dpb" "dpb2" "f32mm" "f64mm" "fcma" "fhm" "flagm"
    "fp16" "frintts" "i8mm" "jsconv" "lor" "lse" "mte" "neon" "paca" "pacg" "pan" "pmuv3" "rand"
    "ras" "rcpc" "rcpc2" "rdm" "sb" "sha2" "sha3" "sm4" "spe" "ssbs" "sve" "sve2" "sve2-aes"
    "sve2-bitperm" "sve2-sha3" "sve2-sm4" "vh"
);

/// The features the build's name is read from: none on this architecture.
#[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
pub const COMPILED: &[Compiled] = &[];

/// The architectures whose builds have names of their own.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Arch {
    /// x86_64: `generic`, `avx2` and `avx512`.
    X86_64,
    /// aarch64: `generic`, `sve` and `sve2`.
    Aarch64,
    /// Any other architecture: `generic` alone.
    Other,
}

/// The architecture the binary was compiled for.
pub const ARCH: Arch = if cfg!(target_arch = "x86_64") {
    Arch::X86_64
} else if cfg!(target_arch = "aarch64") {
    Arch::Aarch64
} else {
    Arch::Other
};

/// A processor target of the compiler that a build is named after: the
/// compiler's name for it, the build it gives, who that build is for, and the
/// features the compiler enables for it.
#[derive(Debug)]
pub struct Target {
    /// The value of `-C target-cpu`.
    pub cpu: &'static str,
    /// The build's name.
    pub build: &'static str,
    /// Who the build is for, as the version output ends.
    pub audience: &'static str,
    /// The features of [`COMPILED`]'s kind the compiler enables for `cpu`,
    /// separated by spaces, as `rustc --print cfg -C target-cpu=<cpu>` lists
    /// them.
    pub features: &'static str,
}

const X86_64_V2: &str = "cmpxchg16b fxsr popcnt sse sse2 sse3 sse4.1 sse4.2 ssse3";
const X86_64_V3: &str = "avx avx2 bmi1 bmi2 cmpxchg16b f16c fma fxsr lzcnt movbe popcnt sse sse2 \
                         sse3 sse4.1 sse4.2 ssse3 xsave";
const X86_64_V4: &str = "avx avx2 avx512bw avx512cd avx512dq avx512f avx512vl bmi1 bmi2 \
                         cmpxchg16b f16c fma fxsr lzcnt movbe popcnt sse sse2 sse3 sse4.1 sse4.2 \
                         ssse3 xsave";

/// The x86_64 targets a build is named after, the lowest first.
pub const X86_64_TARGETS: &[Target] = &[
    Target {
        cpu: "x86-64",
        build: "generic",
        audience: "for any x86_64 machine",
        features: "fxsr sse sse2",
    },
    Target {
        cpu: "penryn",
        build: "generic",
        audience: "for any x86_64 machine with SSE4.1",
        features: "cmpxchg16b fxsr sse sse2 sse3 sse4.1 ssse3",
    },
    Target {
        cpu: "x86-64-v2",
        build: "generic",
        audience: "for any x86_64 machine with SSE4.2",
        features: X86_64_V2,
    },
    Target {
        cpu: "x86-64-v3",
        build: "avx2",
        audience: "for machines with AVX2",
        features: X86_64_V3,
    },
    Target {
        cpu: "x86-64-v4",
        build: "avx512",
        audience: "for servers with AVX-512",
        features: X86_64_V4,
    },
];

/// The aarch64 targets a build is named after, the lowest first.
pub const AARCH64_TARGETS: &[Target] = &[
    Target {
        cpu: "generic",
        build: "generic",
        audience: "for any 64-bit Arm machine",
        features: "neon",
    },
    Target {
        cpu: "apple-m1",
        build: "generic",
        audience: "for any Apple-silicon Mac",
        features: "aes crc dit dotprod dpb dpb2 fcma fhm flagm fp16 frintts jsconv lor lse neon \
                   paca pacg pan pmuv3 ras rcpc rcpc2 rdm sb sha2 sha3 ssbs vh",
    },
    Target {
        cpu: "neoverse-v1",
        build: "sve",
        audience: "for Arm servers with SVE",
        features: "aes bf16 crc dit dotprod dpb dpb2 fcma fhm flagm fp16 i8mm jsconv lor lse \
                   neon paca pacg pan pmuv3 rand ras rcpc rcpc2 rdm sha2 sha3 sm4 spe ssbs sve vh",
    },
    Target {
        cpu: "neoverse-v2",
        build: "sve2",
        audience: "for Arm servers with SVE2",
        features: "bf16 bti crc dit dotprod dpb dpb2 fcma fhm flagm fp16 frintts i8mm jsconv \
                   lor lse mte neon paca pacg pan pmuv3 rand ras rcpc rcpc2 rdm sb spe ssbs sve \
                   sve2 vh",
    },
];

/// Which build a binary is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Build {
    /// `generic`, `avx2` or `avx512` on x86_64; `generic`, `sve` or `sve2` on
    /// aarch64; `generic` elsewhere.
    pub name: &'static str,
    /// The compiler's target whose features are exactly the binary's.
    pub target: Option<&'static str>,
    /// Whether the binary was compiled for more than a named target, as a
    /// `native` build is.
    pub custom: bool,
    /// Who the build is for.
    pub audience: &'static str,
}

/// The build of a binary of `arch` compiled with `compiled`: the highest name
/// its features meet, and the target they are exactly.
pub const fn build_of(arch: Arch, compiled: &[Compiled]) -> Build {
    let (targets, name) = match arch {
        Arch::X86_64 => (
            X86_64_TARGETS,
            if has_all(compiled, X86_64_V4) {
                "avx512"
            } else if has_all(compiled, X86_64_V3) {
                "avx2"
            } else {
                "generic"
            },
        ),
        Arch::Aarch64 => (
            AARCH64_TARGETS,
            if has(compiled, "sve2") {
                "sve2"
            } else if has(compiled, "sve") {
                "sve"
            } else {
                "generic"
            },
        ),
        Arch::Other => {
            return Build {
                name: "generic",
                target: None,
                custom: false,
                audience: "for any machine of its architecture",
            }
        }
    };
    let mut i = 0;
    while i < targets.len() {
        let target = &targets[i];
        if has_all(compiled, target.features) && has_only(compiled, target.features) {
            return Build {
                name,
                target: Some(target.cpu),
                custom: false,
                audience: target.audience,
            };
        }
        i += 1;
    }
    Build {
        name,
        target: None,
        custom: true,
        audience: "for the processor it was compiled for",
    }
}

/// The build this binary is.
pub const BUILD: Build = build_of(ARCH, COMPILED);

impl Build {
    /// The second line of the version output: the build's name, the compiler's
    /// target where it has another name, and who the build is for.
    pub fn line(&self) -> String {
        let detail = match self.target {
            Some(target) if target != self.name => format!(" ({target})"),
            None if self.custom => " (custom)".to_string(),
            _ => String::new(),
        };
        format!("build: {}{detail}, {}", self.name, self.audience)
    }
}

/// What a binary of `version` prints after its name for `--version`: the
/// version, then the line that names the build.
pub fn version(version: &str) -> String {
    format!("{version}\n{}", BUILD.line())
}

/// The two refusals of a build, each the text after the
/// `ERROR: [<component>] ` prefix.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Refusal {
    /// The processor lacks the instruction set the build is named for.
    pub named: &'static str,
    /// The processor has that set and lacks another feature the build needs.
    pub other: &'static str,
}

macro_rules! archive {
    ($arch:literal, $build:literal) => {
        concat!(
            "vep-",
            env!("CARGO_PKG_VERSION"),
            "-",
            $arch,
            "-unknown-linux-gnu-",
            $build,
            ".tar.gz"
        )
    };
}

macro_rules! refusal {
    ($this:literal, $build:literal, $named:expr, $other:expr) => {
        Refusal {
            named: concat!(
                "this is ",
                $this,
                " ",
                $build,
                " build and this processor ",
                $named,
                "\n"
            ),
            other: concat!(
                "this is ",
                $this,
                " ",
                $build,
                " build and this processor ",
                $other,
                "\n"
            ),
        }
    };
}

macro_rules! refusals {
    ($arch:expr, $name:expr, $this:literal, $x86_64_generic:literal, $sve2_others:expr) => {
        match $arch {
            Arch::X86_64 if same($name, "avx512") => refusal!(
                $this,
                "avx512",
                concat!(
                    "has no AVX-512; use ",
                    archive!("x86_64", "avx2"),
                    " or the generic build"
                ),
                concat!(
                    "has AVX-512 but lacks another feature of x86-64-v4 ",
                    "(AVX2, BMI1, BMI2, FMA, F16C, LZCNT, MOVBE); use ",
                    archive!("x86_64", "generic")
                )
            ),
            Arch::X86_64 if same($name, "avx2") => refusal!(
                $this,
                "avx2",
                concat!("has no AVX2; use ", archive!("x86_64", "generic")),
                concat!(
                    "has AVX2 but lacks another feature of x86-64-v3 ",
                    "(BMI1, BMI2, FMA, F16C, LZCNT, MOVBE); use ",
                    archive!("x86_64", "generic")
                )
            ),
            Arch::X86_64 => refusal!(
                $this,
                "generic",
                concat!("lacks a feature ", $x86_64_generic, "; ", source_build!()),
                concat!("lacks a feature ", $x86_64_generic, "; ", source_build!())
            ),
            Arch::Aarch64 if same($name, "sve2") => refusal!(
                $this,
                "sve2",
                concat!(
                    "has no SVE2; use ",
                    archive!("aarch64", "sve"),
                    " or the generic build"
                ),
                concat!(
                    "has SVE2 but lacks another feature the build needs (one of ",
                    $sve2_others,
                    "); use ",
                    archive!("aarch64", "generic")
                )
            ),
            Arch::Aarch64 if same($name, "sve") => refusal!(
                $this,
                "sve",
                concat!("has no SVE; use ", archive!("aarch64", "generic")),
                concat!(
                    "has SVE but lacks another feature the build needs (one of ",
                    aarch64_others!(),
                    "); use ",
                    archive!("aarch64", "generic")
                )
            ),
            _ => refusal!(
                $this,
                "generic",
                concat!(
                    "lacks a feature the build was compiled for (one of ",
                    aarch64_others!(),
                    "); use ",
                    archive!("aarch64", "generic")
                ),
                concat!(
                    "lacks a feature the build was compiled for (one of ",
                    aarch64_others!(),
                    "); use ",
                    archive!("aarch64", "generic")
                )
            ),
        }
    };
}

// The features of `AARCH64_TESTED` beside SVE and SVE2, as a refusal names
// them; the compiler's neoverse-v2 has no `sha3`, so the `sve2` build's list
// ends before it.
macro_rules! aarch64_others {
    () => {
        concat!(aarch64_others!(sve2), ", SHA3")
    };
    (sve2) => {
        "LSE, LRCPC, LRCPC2, DotProd, FCMA, FP16, I8MM"
    };
}

macro_rules! source_build {
    () => {
        "a build from source without -C target-cpu runs on any x86_64 processor"
    };
}

/// The refusals of the build `name` of `arch`, each naming the release
/// archive to use instead; `custom` words the build as a custom one. The
/// `generic` builds have one refusal, under both names.
pub const fn refusal_of(arch: Arch, name: &str, custom: bool) -> Refusal {
    if custom {
        refusals!(
            arch,
            name,
            "a custom",
            "the build was compiled for",
            aarch64_others!()
        )
    } else {
        refusals!(
            arch,
            name,
            "the",
            "of x86-64-v2 (SSE3, SSSE3, SSE4.1, SSE4.2, POPCNT, CMPXCHG16B)",
            aarch64_others!(sve2)
        )
    }
}

/// The refusals of this binary.
pub const REFUSAL: Refusal = refusal_of(ARCH, BUILD.name, BUILD.custom);

/// `prefix` followed by `message`, as the bytes the constructor writes.
pub const fn join<const N: usize>(prefix: &str, message: &str) -> [u8; N] {
    let (a, b) = (prefix.as_bytes(), message.as_bytes());
    assert!(a.len() + b.len() == N);
    let mut out = [0u8; N];
    let mut i = 0;
    while i < N {
        out[i] = if i < a.len() { a[i] } else { b[i - a.len()] };
        i += 1;
    }
    out
}

/// The bit `bit` when `on`.
const fn bit(on: bool, bit: u32) -> u32 {
    if on {
        1 << bit
    } else {
        0
    }
}

/// The CPUID leaf 1 ECX bits of the features the build assumes; AVX adds
/// OSXSAVE (bit 27), which the XCR0 read needs.
pub const LEAF1_ECX: u32 = bit(cfg!(target_feature = "sse3"), 0)
    | bit(cfg!(target_feature = "ssse3"), 9)
    | bit(cfg!(target_feature = "fma"), 12)
    | bit(cfg!(target_feature = "cmpxchg16b"), 13)
    | bit(cfg!(target_feature = "sse4.1"), 19)
    | bit(cfg!(target_feature = "sse4.2"), 20)
    | bit(cfg!(target_feature = "movbe"), 22)
    | bit(cfg!(target_feature = "popcnt"), 23)
    | bit(cfg!(target_feature = "xsave"), 26)
    | bit(cfg!(target_feature = "avx"), 27)
    | bit(cfg!(target_feature = "avx"), 28)
    | bit(cfg!(target_feature = "f16c"), 29);

/// The CPUID leaf 7 subleaf 0 EBX bits of the features the build assumes.
pub const LEAF7_EBX: u32 = bit(cfg!(target_feature = "bmi1"), 3)
    | bit(cfg!(target_feature = "avx2"), 5)
    | bit(cfg!(target_feature = "bmi2"), 8)
    | bit(cfg!(target_feature = "avx512f"), 16)
    | bit(cfg!(target_feature = "avx512dq"), 17)
    | bit(cfg!(target_feature = "avx512cd"), 28)
    | bit(cfg!(target_feature = "avx512bw"), 30)
    | bit(cfg!(target_feature = "avx512vl"), 31);

/// The CPUID leaf 0x8000_0001 ECX bits of the features the build assumes.
pub const EXT1_ECX: u32 = bit(cfg!(target_feature = "lzcnt"), 5);

/// The XCR0 bits the build needs the operating system to save: SSE and AVX
/// state for AVX, the three AVX-512 states for AVX-512.
pub const XCR0: u32 = bit(cfg!(target_feature = "avx"), 1)
    | bit(cfg!(target_feature = "avx"), 2)
    | bit(cfg!(target_feature = "avx512f"), 5)
    | bit(cfg!(target_feature = "avx512f"), 6)
    | bit(cfg!(target_feature = "avx512f"), 7);

// The masks cover the x86-64-v2, v3 and v4 features; a `native` build that
// also enables later ones (GFNI, VAES, AVX-512 VNNI) can still fault.
/// The masks of the instruction set an x86_64 build is named for, in the
/// order of [`LEAF1_ECX`], [`LEAF7_EBX`], [`EXT1_ECX`] and [`XCR0`]: for
/// `avx512` its five features of x86-64-v4 with their saved state, for `avx2`
/// AVX2 with its saved state, and for `generic` every bit of the build, whose
/// one refusal is the named one.
pub const fn x86_64_named(name: &str) -> [u32; 4] {
    if same(name, "avx512") {
        [
            1 << 27,
            LEAF7_EBX & (1 << 16 | 1 << 17 | 1 << 28 | 1 << 30 | 1 << 31),
            0,
            XCR0,
        ]
    } else if same(name, "avx2") {
        [1 << 27 | 1 << 28, 1 << 5, 0, XCR0 & (1 << 1 | 1 << 2)]
    } else {
        [LEAF1_ECX, LEAF7_EBX, EXT1_ECX, XCR0]
    }
}

/// [`x86_64_named`] of this binary.
pub const NAMED: [u32; 4] = x86_64_named(BUILD.name);

// System V call: the four masks in edi, esi, edx and ecx; eax is 0 when the
// CPU has every bit, 1 otherwise. A leaf the CPU lacks reads as no bit, and
// XCR0 is read only after the leaf 1 mask, which then holds OSXSAVE, passed.
#[cfg(all(target_arch = "x86_64", target_os = "linux"))]
core::arch::global_asm!(
    ".pushsection .text.vep_core_cpu_floor_missing,\"ax\",@progbits",
    ".globl vep_core_cpu_floor_missing",
    ".hidden vep_core_cpu_floor_missing",
    ".p2align 4",
    "vep_core_cpu_floor_missing:",
    "push rbx",
    "mov r8d, edi",
    "mov r9d, esi",
    "mov r10d, edx",
    "mov r11d, ecx",
    "xor eax, eax",
    "cpuid",
    "mov esi, eax",
    "mov eax, 1",
    "xor ecx, ecx",
    "cpuid",
    "and ecx, r8d",
    "cmp ecx, r8d",
    "jne 9f",
    "xor ebx, ebx",
    "cmp esi, 7",
    "jb 4f",
    "mov eax, 7",
    "xor ecx, ecx",
    "cpuid",
    "4:",
    "and ebx, r9d",
    "cmp ebx, r9d",
    "jne 9f",
    "mov eax, 0x80000000",
    "cpuid",
    "mov esi, eax",
    "xor ecx, ecx",
    "cmp esi, 0x80000001",
    "jb 2f",
    "mov eax, 0x80000001",
    "cpuid",
    "2:",
    "and ecx, r10d",
    "cmp ecx, r10d",
    "jne 9f",
    "test r11d, r11d",
    "jz 3f",
    "xor ecx, ecx",
    "xgetbv",
    "and eax, r11d",
    "cmp eax, r11d",
    "jne 9f",
    "3:",
    "xor eax, eax",
    "pop rbx",
    "ret",
    "9:",
    "mov eax, 1",
    "pop rbx",
    "ret",
    ".popsection",
);

#[cfg(all(target_arch = "x86_64", target_os = "linux"))]
unsafe extern "sysv64" {
    fn vep_core_cpu_floor_missing(leaf1_ecx: u32, leaf7_ebx: u32, ext1_ecx: u32, xcr0: u32) -> u32;
}

/// Whether this CPU lacks a bit of the masks, read as [`LEAF1_ECX`],
/// [`LEAF7_EBX`], [`EXT1_ECX`] and [`XCR0`] are; an XCR0 mask adds OSXSAVE.
#[cfg(all(target_arch = "x86_64", target_os = "linux"))]
pub fn missing(leaf1_ecx: u32, leaf7_ebx: u32, ext1_ecx: u32, xcr0: u32) -> bool {
    let leaf1_ecx = leaf1_ecx | bit(xcr0 != 0, 27);
    // SAFETY: the routine reads CPUID, and XCR0 only once OSXSAVE is present;
    // it keeps rbx and writes no memory.
    unsafe { vep_core_cpu_floor_missing(leaf1_ecx, leaf7_ebx, ext1_ecx, xcr0) != 0 }
}

/// A feature of an aarch64 build the check tests: the compiler's name for it
/// and the bits of `AT_HWCAP` and `AT_HWCAP2` the kernel sets for it.
#[derive(Debug)]
pub struct Tested {
    /// The feature, as [`COMPILED`] names it.
    pub name: &'static str,
    /// Its bits of `AT_HWCAP`.
    pub hwcap: u64,
    /// Its bits of `AT_HWCAP2`.
    pub hwcap2: u64,
}

const fn tested(name: &'static str, hwcap: u64, hwcap2: u64) -> Tested {
    Tested {
        name,
        hwcap,
        hwcap2,
    }
}

// Left out: a feature only an intrinsic, assembly or a compiler flag reaches
// (aes, sha2, sm4, crc, rand, bf16, fhm, rdm, jsconv, frintts, flagm, dit,
// dpb, dpb2, ssbs, sb, paca, pacg, bti, mte) and one with no instruction of a
// user program (lor, pan, pmuv3, ras, spe, vh). Processors with SVE or SVE2
// lack some of them, and a build starts there.
/// The features the check tests on aarch64: SVE, SVE2, and the others whose
/// instructions the compiler selects for ordinary code. `fp16` is the
/// half-precision negate a vector constant is built with, and `sha3` the
/// three-way exclusive OR and its kin, which plain vector logic becomes.
pub const AARCH64_TESTED: &[Tested] = &[
    tested("sve", 1 << 22, 0),
    tested("sve2", 0, 1 << 1),
    tested("lse", 1 << 8, 0),
    tested("rcpc", 1 << 15, 0),
    tested("rcpc2", 1 << 26, 0),
    tested("dotprod", 1 << 20, 0),
    tested("fcma", 1 << 14, 0),
    tested("fp16", 1 << 9 | 1 << 10, 0),
    tested("i8mm", 0, 1 << 13),
    tested("sha3", 1 << 17, 0),
];

/// The bits of `AT_HWCAP` and `AT_HWCAP2` an aarch64 build needs: those of
/// the instruction set it is named for, then those of its other tested
/// features. The constructor reads the four words in this order.
#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Needs {
    /// `AT_HWCAP` and `AT_HWCAP2` bits of SVE for `sve`, of SVE and SVE2 for
    /// `sve2`, and none for `generic`.
    pub named: [u64; 2],
    /// `AT_HWCAP` and `AT_HWCAP2` bits of the other features of
    /// [`AARCH64_TESTED`] the build was compiled with.
    pub other: [u64; 2],
}

/// What a processor lacks of a build's [`Needs`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Lack {
    /// Nothing: the build starts.
    Nothing = 0,
    /// The instruction set the build is named for.
    Named = 1,
    /// Another tested feature, with the named set present.
    Other = 2,
}

/// The `AT_HWCAP2` bit of the scalable form of the `i8mm` dot product, which
/// the compiler selects beside the fixed-width form in a build with SVE.
const SVE_I8MM: u64 = 1 << 9;

/// The [`Needs`] of an aarch64 build compiled with `compiled`.
pub const fn needs_of(compiled: &[Compiled]) -> Needs {
    let mut needs = Needs {
        named: [0; 2],
        other: [0; 2],
    };
    let mut i = 0;
    while i < AARCH64_TESTED.len() {
        let tested = &AARCH64_TESTED[i];
        if has(compiled, tested.name) {
            let words = if same(tested.name, "sve") || same(tested.name, "sve2") {
                &mut needs.named
            } else {
                &mut needs.other
            };
            words[0] |= tested.hwcap;
            words[1] |= tested.hwcap2;
        }
        i += 1;
    }
    if has(compiled, "sve") && has(compiled, "i8mm") {
        needs.other[1] |= SVE_I8MM;
    }
    needs
}

/// What a processor whose kernel reports `hwcap` and `hwcap2` lacks of
/// `needs`.
pub const fn lack(hwcap: u64, hwcap2: u64, needs: &Needs) -> Lack {
    if needs.named[0] & !hwcap != 0 || needs.named[1] & !hwcap2 != 0 {
        Lack::Named
    } else if needs.other[0] & !hwcap != 0 || needs.other[1] & !hwcap2 != 0 {
        Lack::Other
    } else {
        Lack::Nothing
    }
}

/// The [`Needs`] of this binary.
#[cfg(target_arch = "aarch64")]
pub const NEEDS: Needs = needs_of(COMPILED);

// AAPCS64 call: `AT_HWCAP` in x0, `AT_HWCAP2` in x1 and the address of a
// `Needs` in x2; w0 is `lack`'s answer, as its discriminant.
#[cfg(all(target_arch = "aarch64", target_os = "linux"))]
core::arch::global_asm!(
    ".pushsection .text.vep_core_cpu_floor_lacks,\"ax\",@progbits",
    ".globl vep_core_cpu_floor_lacks",
    ".hidden vep_core_cpu_floor_lacks",
    ".p2align 2",
    "vep_core_cpu_floor_lacks:",
    "ldp x3, x4, [x2]",
    "bic x3, x3, x0",
    "bic x4, x4, x1",
    "orr x3, x3, x4",
    "cbnz x3, 1f",
    "ldp x3, x4, [x2, #16]",
    "bic x3, x3, x0",
    "bic x4, x4, x1",
    "orr x3, x3, x4",
    "cbnz x3, 2f",
    "mov w0, #0",
    "ret",
    "1:",
    "mov w0, #1",
    "ret",
    "2:",
    "mov w0, #2",
    "ret",
    ".popsection",
);

#[cfg(all(target_arch = "aarch64", target_os = "linux"))]
unsafe extern "C" {
    fn vep_core_cpu_floor_lacks(hwcap: u64, hwcap2: u64, needs: *const Needs) -> u32;
}

/// [`lack`] as the constructor computes it, as its discriminant.
#[cfg(all(target_arch = "aarch64", target_os = "linux"))]
pub fn lacks(hwcap: u64, hwcap2: u64, needs: &Needs) -> u32 {
    // SAFETY: the routine reads the four words of `needs` and its two
    // register arguments, and writes no memory.
    unsafe { vep_core_cpu_floor_lacks(hwcap, hwcap2, needs) }
}

/// Puts the startup check into the binary that names it, with `component` in
/// its `ERROR: [<component>]` line; the refusal exits with status 1 before
/// `main`. Elsewhere than Linux on x86_64 and aarch64 it adds nothing.
#[doc(hidden)]
#[macro_export]
macro_rules! cpu_floor_check {
    ($component:literal) => {
        #[cfg(all(target_arch = "x86_64", target_os = "linux"))]
        mod vep_cpu_floor_check {
            const PREFIX: &str = concat!("ERROR: [", $component, "] ");
            const NAMED: &str = $crate::cpu_floor::REFUSAL.named;
            const OTHER: &str = $crate::cpu_floor::REFUSAL.other;
            #[used]
            static NAMED_LINE: [u8; PREFIX.len() + NAMED.len()] =
                $crate::cpu_floor::join(PREFIX, NAMED);
            #[used]
            static OTHER_LINE: [u8; PREFIX.len() + OTHER.len()] =
                $crate::cpu_floor::join(PREFIX, OTHER);
            // The named set is tested first, then every bit; a failed test
            // ends in write(2, line) and exit_group(1) by system call.
            ::core::arch::global_asm!(
                ".pushsection .text.vep_cpu_floor_check,\"ax\",@progbits",
                ".p2align 4",
                "vep_cpu_floor_check:",
                "sub rsp, 8",
                "mov edi, {named1}",
                "mov esi, {named7}",
                "mov edx, {named_ext1}",
                "mov ecx, {named_xcr0}",
                "call vep_core_cpu_floor_missing",
                "test eax, eax",
                "jnz 5f",
                "mov edi, {leaf1}",
                "mov esi, {leaf7}",
                "mov edx, {ext1}",
                "mov ecx, {xcr0}",
                "call vep_core_cpu_floor_missing",
                "test eax, eax",
                "jnz 6f",
                "add rsp, 8",
                "ret",
                "5:",
                "lea rsi, [rip + {named_line}]",
                "mov edx, {named_len}",
                "jmp 7f",
                "6:",
                "lea rsi, [rip + {other_line}]",
                "mov edx, {other_len}",
                "7:",
                "mov eax, 1",
                "mov edi, 2",
                "syscall",
                "mov eax, 231",
                "mov edi, 1",
                "syscall",
                ".popsection",
                ".pushsection .init_array.00000,\"aw\"",
                ".p2align 3",
                ".quad vep_cpu_floor_check",
                ".popsection",
                named1 = const $crate::cpu_floor::NAMED[0],
                named7 = const $crate::cpu_floor::NAMED[1],
                named_ext1 = const $crate::cpu_floor::NAMED[2],
                named_xcr0 = const $crate::cpu_floor::NAMED[3],
                leaf1 = const $crate::cpu_floor::LEAF1_ECX,
                leaf7 = const $crate::cpu_floor::LEAF7_EBX,
                ext1 = const $crate::cpu_floor::EXT1_ECX,
                xcr0 = const $crate::cpu_floor::XCR0,
                named_line = sym NAMED_LINE,
                named_len = const PREFIX.len() + NAMED.len(),
                other_line = sym OTHER_LINE,
                other_len = const PREFIX.len() + OTHER.len(),
            );
        }

        #[cfg(all(target_arch = "aarch64", target_os = "linux"))]
        mod vep_cpu_floor_check {
            const PREFIX: &str = concat!("ERROR: [", $component, "] ");
            const NAMED: &str = $crate::cpu_floor::REFUSAL.named;
            const OTHER: &str = $crate::cpu_floor::REFUSAL.other;
            #[used]
            static NAMED_LINE: [u8; PREFIX.len() + NAMED.len()] =
                $crate::cpu_floor::join(PREFIX, NAMED);
            #[used]
            static OTHER_LINE: [u8; PREFIX.len() + OTHER.len()] =
                $crate::cpu_floor::join(PREFIX, OTHER);
            #[used]
            static NEEDS: $crate::cpu_floor::Needs = $crate::cpu_floor::NEEDS;
            // getauxval(AT_HWCAP) and getauxval(AT_HWCAP2) are the C
            // library's, which is ready before any constructor of the binary;
            // a lack ends in write(2, line) and exit_group(1) by system call.
            ::core::arch::global_asm!(
                ".pushsection .text.vep_cpu_floor_check,\"ax\",@progbits",
                ".p2align 2",
                "vep_cpu_floor_check:",
                "stp x29, x30, [sp, #-32]!",
                "mov x29, sp",
                "str x19, [sp, #16]",
                "mov x0, #16",
                "bl getauxval",
                "mov x19, x0",
                "mov x0, #26",
                "bl getauxval",
                "mov x1, x0",
                "mov x0, x19",
                "adrp x2, {needs}",
                "add x2, x2, :lo12:{needs}",
                "bl vep_core_cpu_floor_lacks",
                "cbnz w0, 5f",
                "ldr x19, [sp, #16]",
                "ldp x29, x30, [sp], #32",
                "ret",
                "5:",
                "adrp x1, {named_line}",
                "add x1, x1, :lo12:{named_line}",
                "mov x2, #{named_len}",
                "cmp w0, #1",
                "b.eq 6f",
                "adrp x1, {other_line}",
                "add x1, x1, :lo12:{other_line}",
                "mov x2, #{other_len}",
                "6:",
                "mov x0, #2",
                "mov x8, #64",
                "svc #0",
                "mov x0, #1",
                "mov x8, #94",
                "svc #0",
                ".popsection",
                ".pushsection .init_array.00000,\"aw\"",
                ".p2align 3",
                ".xword vep_cpu_floor_check",
                ".popsection",
                needs = sym NEEDS,
                named_line = sym NAMED_LINE,
                named_len = const PREFIX.len() + NAMED.len(),
                other_line = sym OTHER_LINE,
                other_len = const PREFIX.len() + OTHER.len(),
            );
        }
    };
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A build compiled with exactly `features`.
    fn compiled_with(features: &[&'static str]) -> Vec<Compiled> {
        features.iter().map(|name| (*name, true)).collect()
    }

    /// The features the compiler enables for `cpu`.
    fn features(targets: &'static [Target], cpu: &str) -> Vec<&'static str> {
        target(targets, cpu).features.split(' ').collect()
    }

    fn target(targets: &'static [Target], cpu: &str) -> &'static Target {
        targets.iter().find(|target| target.cpu == cpu).unwrap()
    }

    /// The `AT_HWCAP` and `AT_HWCAP2` words of a processor that has the
    /// tested features `names` and nothing else: no bit of a left-out feature.
    fn words(names: &[&str]) -> (u64, u64) {
        let (mut hwcap, mut hwcap2) = (0, 0);
        for name in names {
            let tested = AARCH64_TESTED
                .iter()
                .find(|tested| tested.name == *name)
                .unwrap_or_else(|| panic!("{name} is not a tested feature"));
            hwcap |= tested.hwcap;
            hwcap2 |= tested.hwcap2;
        }
        if names.contains(&"sve") && names.contains(&"i8mm") {
            hwcap2 |= SVE_I8MM;
        }
        (hwcap, hwcap2)
    }

    /// The tested features beside SVE, SVE2 and `sha3`: every tuned build
    /// needs them.
    const OTHERS: [&str; 7] = ["lse", "rcpc", "rcpc2", "dotprod", "fcma", "fp16", "i8mm"];

    #[test]
    fn a_named_target_gives_its_build_and_its_line() {
        for (arch, targets, cpu, line) in [
            (
                Arch::X86_64,
                X86_64_TARGETS,
                "x86-64",
                "build: generic (x86-64), for any x86_64 machine",
            ),
            (
                Arch::X86_64,
                X86_64_TARGETS,
                "penryn",
                "build: generic (penryn), for any x86_64 machine with SSE4.1",
            ),
            (
                Arch::X86_64,
                X86_64_TARGETS,
                "x86-64-v2",
                "build: generic (x86-64-v2), for any x86_64 machine with SSE4.2",
            ),
            (
                Arch::X86_64,
                X86_64_TARGETS,
                "x86-64-v3",
                "build: avx2 (x86-64-v3), for machines with AVX2",
            ),
            (
                Arch::X86_64,
                X86_64_TARGETS,
                "x86-64-v4",
                "build: avx512 (x86-64-v4), for servers with AVX-512",
            ),
            (
                Arch::Aarch64,
                AARCH64_TARGETS,
                "generic",
                "build: generic, for any 64-bit Arm machine",
            ),
            (
                Arch::Aarch64,
                AARCH64_TARGETS,
                "apple-m1",
                "build: generic (apple-m1), for any Apple-silicon Mac",
            ),
            (
                Arch::Aarch64,
                AARCH64_TARGETS,
                "neoverse-v1",
                "build: sve (neoverse-v1), for Arm servers with SVE",
            ),
            (
                Arch::Aarch64,
                AARCH64_TARGETS,
                "neoverse-v2",
                "build: sve2 (neoverse-v2), for Arm servers with SVE2",
            ),
        ] {
            let target = target(targets, cpu);
            let build = build_of(arch, &compiled_with(&features(targets, cpu)));
            assert_eq!(build.name, target.build, "{cpu}");
            assert_eq!(build.target, Some(cpu), "{cpu}");
            assert!(!build.custom, "{cpu}");
            assert_eq!(build.line(), line, "{cpu}");
        }
    }

    #[test]
    fn more_than_a_named_target_is_a_custom_build_of_the_highest_name_it_meets() {
        for (arch, targets, cpu, extra, name) in [
            (Arch::X86_64, X86_64_TARGETS, "x86-64-v4", "gfni", "avx512"),
            (Arch::X86_64, X86_64_TARGETS, "x86-64-v3", "avx512f", "avx2"),
            (Arch::X86_64, X86_64_TARGETS, "x86-64-v2", "avx", "generic"),
            (
                Arch::Aarch64,
                AARCH64_TARGETS,
                "neoverse-v2",
                "sha3",
                "sve2",
            ),
            (Arch::Aarch64, AARCH64_TARGETS, "neoverse-v1", "bti", "sve"),
            (Arch::Aarch64, AARCH64_TARGETS, "generic", "lse", "generic"),
        ] {
            let mut features = features(targets, cpu);
            features.push(extra);
            let build = build_of(arch, &compiled_with(&features));
            assert_eq!(build.name, name, "{cpu} with {extra}");
            assert_eq!(build.target, None, "{cpu} with {extra}");
            assert!(build.custom, "{cpu} with {extra}");
            assert_eq!(
                build.line(),
                format!("build: {name} (custom), for the processor it was compiled for"),
                "{cpu} with {extra}"
            );
        }
    }

    #[test]
    fn a_build_short_of_a_named_target_takes_the_name_below() {
        let without = |targets: &'static [Target], cpu: &str, dropped: &str| {
            let mut features = features(targets, cpu);
            features.retain(|name| *name != dropped);
            compiled_with(&features)
        };
        let build = build_of(
            Arch::X86_64,
            &without(X86_64_TARGETS, "x86-64-v4", "avx512vl"),
        );
        assert_eq!((build.name, build.custom), ("avx2", true));
        let build = build_of(Arch::X86_64, &without(X86_64_TARGETS, "x86-64-v3", "bmi2"));
        assert_eq!((build.name, build.custom), ("generic", true));
        let build = build_of(
            Arch::Aarch64,
            &without(AARCH64_TARGETS, "neoverse-v2", "sve2"),
        );
        assert_eq!((build.name, build.custom), ("sve", true));
    }

    #[test]
    fn another_architecture_is_generic_and_no_custom_build() {
        let build = build_of(Arch::Other, &[]);
        assert_eq!(
            build.line(),
            "build: generic, for any machine of its architecture"
        );
        assert!(!build.custom);
    }

    #[test]
    fn this_binary_names_a_build_of_its_architecture() {
        let (names, targets): (&[&str], &[Target]) = match ARCH {
            Arch::X86_64 => (&["generic", "avx2", "avx512"], X86_64_TARGETS),
            Arch::Aarch64 => (&["generic", "sve", "sve2"], AARCH64_TARGETS),
            Arch::Other => (&["generic"], &[]),
        };
        assert!(names.contains(&BUILD.name), "{BUILD:?}");
        if let Some(cpu) = BUILD.target {
            assert_eq!(target(targets, cpu).build, BUILD.name);
            assert!(!BUILD.custom);
        }
    }

    #[test]
    fn the_version_output_is_the_version_then_the_build_line() {
        let text = version("9.8.7");
        let mut lines = text.split('\n');
        assert_eq!(lines.next(), Some("9.8.7"));
        assert_eq!(lines.next(), Some(BUILD.line().as_str()));
        assert_eq!(lines.next(), None);
        assert!(BUILD.line().starts_with("build: "));
    }

    #[test]
    fn every_refusal_is_one_line_that_names_its_build_and_an_archive_or_a_source_build() {
        let version = env!("CARGO_PKG_VERSION");
        for (arch, name, triple, next) in [
            (
                Arch::X86_64,
                "avx512",
                "x86_64-unknown-linux-gnu",
                Some("avx2"),
            ),
            (Arch::X86_64, "avx2", "x86_64-unknown-linux-gnu", None),
            (
                Arch::Aarch64,
                "sve2",
                "aarch64-unknown-linux-gnu",
                Some("sve"),
            ),
            (Arch::Aarch64, "sve", "aarch64-unknown-linux-gnu", None),
            (Arch::Aarch64, "generic", "aarch64-unknown-linux-gnu", None),
        ] {
            for (custom, this) in [(false, "the"), (true, "a custom")] {
                let refusal = refusal_of(arch, name, custom);
                let generic = format!("vep-{version}-{triple}-generic.tar.gz");
                let named = match next {
                    Some(next) => {
                        format!("; use vep-{version}-{triple}-{next}.tar.gz or the generic build\n")
                    }
                    None => format!("; use {generic}\n"),
                };
                for line in [refusal.named, refusal.other] {
                    assert!(
                        line.starts_with(&format!(
                            "this is {this} {name} build and this processor "
                        )),
                        "{line}"
                    );
                    assert_eq!(line.matches('\n').count(), 1, "{line}");
                    assert!(line.ends_with('\n'), "{line}");
                }
                assert!(refusal.named.ends_with(&named), "{}", refusal.named);
                assert!(
                    refusal.other.ends_with(&format!("; use {generic}\n")),
                    "{}",
                    refusal.other
                );
            }
        }
        let refusal = refusal_of(Arch::X86_64, "generic", false);
        assert_eq!(refusal.named, refusal.other);
        assert!(refusal.named.starts_with(
            "this is the generic build and this processor lacks a feature of x86-64-v2 ("
        ));
        assert!(refusal
            .named
            .ends_with("a build from source without -C target-cpu runs on any x86_64 processor\n"));
        assert_eq!(refusal.named.matches('\n').count(), 1);
    }

    #[test]
    fn the_refusals_name_what_the_processor_lacks() {
        let version = env!("CARGO_PKG_VERSION");
        assert_eq!(
            refusal_of(Arch::X86_64, "avx512", false).named,
            format!(
                "this is the avx512 build and this processor has no AVX-512; use \
                 vep-{version}-x86_64-unknown-linux-gnu-avx2.tar.gz or the generic build\n"
            )
        );
        assert_eq!(
            refusal_of(Arch::X86_64, "avx2", false).named,
            format!(
                "this is the avx2 build and this processor has no AVX2; use \
                 vep-{version}-x86_64-unknown-linux-gnu-generic.tar.gz\n"
            )
        );
        assert_eq!(
            refusal_of(Arch::Aarch64, "sve2", false).named,
            format!(
                "this is the sve2 build and this processor has no SVE2; use \
                 vep-{version}-aarch64-unknown-linux-gnu-sve.tar.gz or the generic build\n"
            )
        );
        assert_eq!(
            refusal_of(Arch::Aarch64, "sve", false).named,
            format!(
                "this is the sve build and this processor has no SVE; use \
                 vep-{version}-aarch64-unknown-linux-gnu-generic.tar.gz\n"
            )
        );
        assert!(refusal_of(Arch::Aarch64, "sve2", false)
            .other
            .starts_with("this is the sve2 build and this processor has SVE2 but lacks another"));
    }

    #[test]
    fn the_refusal_of_a_component_is_one_error_line() {
        const PREFIX: &str = "ERROR: [vep] ";
        let line: [u8; PREFIX.len() + REFUSAL.named.len()] = join(PREFIX, REFUSAL.named);
        let line = std::str::from_utf8(&line).unwrap();
        assert!(line.starts_with("ERROR: [vep] this is "), "{line}");
        assert!(line.contains(&format!(" {} build and this processor ", BUILD.name)));
        assert_eq!(line.matches('\n').count(), 1);
        assert!(line.ends_with('\n'));
    }

    #[test]
    fn the_refusals_list_every_tested_feature_beside_sve_and_sve2() {
        let spelled = |name: &str| match name {
            "dotprod" => "DotProd".to_string(),
            "rcpc" => "LRCPC".to_string(),
            "rcpc2" => "LRCPC2".to_string(),
            name => name.to_uppercase(),
        };
        let others = |cpu: Option<&str>| -> Vec<String> {
            AARCH64_TESTED
                .iter()
                .filter(|tested| !tested.name.starts_with("sve"))
                .filter(|tested| {
                    cpu.is_none_or(|cpu| features(AARCH64_TARGETS, cpu).contains(&tested.name))
                })
                .map(|tested| spelled(tested.name))
                .collect()
        };
        let listed = |list: &'static str| -> Vec<&'static str> { list.split(", ").collect() };
        assert_eq!(listed(aarch64_others!()), others(None));
        assert_eq!(listed(aarch64_others!()), others(Some("neoverse-v1")));
        assert_eq!(listed(aarch64_others!(sve2)), others(Some("neoverse-v2")));
        for (name, custom, list) in [
            ("sve", false, aarch64_others!()),
            ("sve", true, aarch64_others!()),
            ("sve2", false, aarch64_others!(sve2)),
            ("sve2", true, aarch64_others!()),
            ("generic", true, aarch64_others!()),
        ] {
            let other = refusal_of(Arch::Aarch64, name, custom).other;
            assert!(other.contains(&format!("(one of {list})")), "{other}");
        }
    }

    #[test]
    fn the_needs_of_the_named_aarch64_builds() {
        let needs = |cpu: &str| needs_of(&compiled_with(&features(AARCH64_TARGETS, cpu)));
        let (hwcap, i8mm) = words(&OTHERS);
        let hwcap2 = i8mm | SVE_I8MM;
        let (sha3, _) = words(&["sha3"]);
        assert_eq!(
            needs("generic"),
            Needs {
                named: [0; 2],
                other: [0; 2]
            }
        );
        assert_eq!(
            needs("neoverse-v1"),
            Needs {
                named: [1 << 22, 0],
                other: [hwcap | sha3, hwcap2]
            }
        );
        assert_eq!(
            needs("neoverse-v2"),
            Needs {
                named: [1 << 22, 1 << 1],
                other: [hwcap, hwcap2]
            }
        );
        assert_eq!(
            needs("apple-m1").other,
            [hwcap | sha3, 0],
            "apple-m1 has sha3 and no i8mm"
        );
    }

    /// The decision on made-up feature words, by `lack` and, on aarch64
    /// Linux, by the routine the constructor calls.
    fn assert_lack(cpu: &str, has: &[&str], expected: Lack) {
        let needs = needs_of(&compiled_with(&features(AARCH64_TARGETS, cpu)));
        let (hwcap, hwcap2) = words(has);
        assert_eq!(lack(hwcap, hwcap2, &needs), expected, "{cpu} on {has:?}");
        #[cfg(all(target_arch = "aarch64", target_os = "linux"))]
        assert_eq!(
            lacks(hwcap, hwcap2, &needs),
            expected as u32,
            "{cpu} on {has:?}"
        );
    }

    #[test]
    fn a_core_without_sve_is_refused_by_both_tuned_builds_as_lacking_the_named_set() {
        let core = [&OTHERS[..], &["sha3"]].concat();
        assert_lack("neoverse-v1", &core, Lack::Named);
        assert_lack("neoverse-v2", &core, Lack::Named);
        assert_lack("generic", &core, Lack::Nothing);
        assert_lack("generic", &[], Lack::Nothing);
        assert_lack("neoverse-v1", &[], Lack::Named);
    }

    #[test]
    fn a_core_with_sve_and_no_sve2_starts_the_sve_build_alone() {
        let core = [&OTHERS[..], &["sha3", "sve"]].concat();
        assert_lack("neoverse-v1", &core, Lack::Nothing);
        assert_lack("neoverse-v2", &core, Lack::Named);
    }

    #[test]
    fn a_core_with_sve2_that_lacks_only_left_out_features_starts_both_tuned_builds() {
        // `words` sets no bit of a left-out feature: no AES, SHA-2, random
        // number, pointer authentication, BTI or memory tagging bit.
        let core = [&OTHERS[..], &["sha3", "sve", "sve2"]].concat();
        assert_lack("neoverse-v1", &core, Lack::Nothing);
        assert_lack("neoverse-v2", &core, Lack::Nothing);
    }

    #[test]
    fn a_core_with_sve2_and_no_sha3_starts_the_sve2_build_alone() {
        let core = [&OTHERS[..], &["sve", "sve2"]].concat();
        assert_lack("neoverse-v1", &core, Lack::Other);
        assert_lack("neoverse-v2", &core, Lack::Nothing);
    }

    #[test]
    fn a_core_with_sve_whose_i8mm_is_fixed_width_alone_is_refused_as_lacking_another_feature() {
        let (hwcap, hwcap2) = words(&[&OTHERS[..], &["sha3", "sve", "sve2"]].concat());
        for cpu in ["neoverse-v1", "neoverse-v2"] {
            let needs = needs_of(&compiled_with(&features(AARCH64_TARGETS, cpu)));
            assert_eq!(lack(hwcap, hwcap2, &needs), Lack::Nothing, "{cpu}");
            assert_eq!(
                lack(hwcap, hwcap2 & !SVE_I8MM, &needs),
                Lack::Other,
                "{cpu}"
            );
        }
    }

    #[test]
    fn a_core_with_the_named_set_that_lacks_another_tested_feature_is_refused_as_such() {
        for dropped in OTHERS {
            let core: Vec<&str> = OTHERS
                .iter()
                .chain(&["sha3", "sve", "sve2"])
                .copied()
                .filter(|name| *name != dropped)
                .collect();
            assert_lack("neoverse-v1", &core, Lack::Other);
            assert_lack("neoverse-v2", &core, Lack::Other);
        }
    }

    #[test]
    fn the_named_masks_of_the_x86_64_builds_are_within_the_build_s_own() {
        let named = x86_64_named(BUILD.name);
        assert_eq!(named[0] & !(LEAF1_ECX | 1 << 27), 0);
        assert_eq!(named[1] & !LEAF7_EBX, 0);
        assert_eq!(named[2] & !EXT1_ECX, 0);
        assert_eq!(named[3] & !XCR0, 0);
        assert_eq!(NAMED, named);
    }

    #[cfg(all(target_arch = "x86_64", target_os = "linux"))]
    #[test]
    fn the_build_floor_and_no_floor_pass() {
        assert!(!missing(0, 0, 0, 0));
        assert!(!missing(LEAF1_ECX, LEAF7_EBX, EXT1_ECX, XCR0));
        assert!(!missing(NAMED[0], NAMED[1], NAMED[2], NAMED[3]));
    }

    #[cfg(all(target_arch = "x86_64", target_os = "linux"))]
    #[test]
    fn a_feature_no_cpu_has_is_missing() {
        assert!(missing(u32::MAX, 0, 0, 0));
        assert!(missing(0, u32::MAX, 0, 0));
        assert!(missing(0, 0, u32::MAX, 0));
        assert!(missing(0, 0, 0, u32::MAX));
    }
}
