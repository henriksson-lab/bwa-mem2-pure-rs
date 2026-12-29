//! Runtime SIMD selection.
//!
//! Upstream ships one binary per instruction set and picks between them in
//! `runsimd.cpp`. Here a single binary carries all kernels and selects one per
//! process, so library users never have to think about SIMD.
//!
//! * AVX-512BW uses the thin wrappers in this module. `fearless_simd`'s AVX-512
//!   level requires the Ice Lake feature set, which would leave Skylake-SP and
//!   Cascade Lake on AVX2 although upstream runs its AVX-512 kernels there.
//! * Every other level (AVX2, SSE4.2, SSE2, NEON, portable fallback) goes through
//!   `fearless_simd`.
//!
//! Kernels are written once against [`SwVec`] and must be `#[inline(always)]`, so
//! that they are compiled with the target features of the dispatching function.

use fearless_simd::{Bytes, Level, Select, Simd, SimdBase, SimdInt, SimdMask};
use std::sync::OnceLock;

/// Lane type of a banded Smith-Waterman kernel: `i8` or `i16`.
pub(crate) trait SwElem: Copy + Default + Eq + Into<i32> + 'static {
    /// Largest lane value, as `i32`.
    const MAX_I32: i32;
    /// Keep the low bits, like a C cast.
    fn wrap(v: i32) -> Self;
    /// Clamp to `0..=MAX`. Used for penalties and thresholds: scores never exceed `MAX`, so
    /// a clamped penalty behaves like the unclamped one instead of changing sign.
    fn clamp_nonneg(v: i32) -> Self {
        Self::wrap(v.clamp(0, Self::MAX_I32))
    }
}

impl SwElem for i8 {
    const MAX_I32: i32 = i8::MAX as i32;
    #[inline(always)]
    fn wrap(v: i32) -> Self {
        v as i8
    }
}

impl SwElem for i16 {
    const MAX_I32: i32 = i16::MAX as i32;
    #[inline(always)]
    fn wrap(v: i32) -> Self {
        v as i16
    }
}

/// One boolean per lane.
pub(crate) trait SwMask: Copy {
    fn and(self, o: Self) -> Self;
    fn or(self, o: Self) -> Self;
    fn not(self) -> Self;
    fn any(self) -> bool;
    fn all(self) -> bool;
}

/// The vector operations needed by the banded Smith-Waterman kernels. Arithmetic wraps and
/// comparisons are signed unless the name says otherwise.
pub(crate) trait SwVec: Copy {
    type Elem: SwElem;
    type Mask: SwMask;
    /// Proof that the CPU supports this vector type.
    type Token: Copy;
    const LANES: usize;

    fn splat(t: Self::Token, v: Self::Elem) -> Self;
    /// `s` must hold exactly `LANES` elements.
    fn load(t: Self::Token, s: &[Self::Elem]) -> Self;
    /// `s` must hold exactly `LANES` elements.
    fn store(self, s: &mut [Self::Elem]);
    fn add(self, o: Self) -> Self;
    fn sub(self, o: Self) -> Self;
    /// Unsigned saturating subtraction.
    fn subs_u(self, o: Self) -> Self;
    fn max(self, o: Self) -> Self;
    fn min_u(self, o: Self) -> Self;
    fn abs(self) -> Self;
    fn bitor(self, o: Self) -> Self;
    fn eq(self, o: Self) -> Self::Mask;
    fn gt(self, o: Self) -> Self::Mask;
    /// `m ? a : b`
    fn select(m: Self::Mask, a: Self, b: Self) -> Self;
}

// --- fearless_simd ---

#[derive(Clone, Copy)]
pub(crate) struct FMask<S: Simd, M: SimdMask<S>>(M, std::marker::PhantomData<S>);

impl<S: Simd, M: SimdMask<S>> SwMask for FMask<S, M> {
    #[inline(always)]
    fn and(self, o: Self) -> Self {
        Self(self.0 & o.0, self.1)
    }
    #[inline(always)]
    fn or(self, o: Self) -> Self {
        Self(self.0 | o.0, self.1)
    }
    #[inline(always)]
    fn not(self) -> Self {
        Self(!self.0, self.1)
    }
    #[inline(always)]
    fn any(self) -> bool {
        self.0.any_true()
    }
    #[inline(always)]
    fn all(self) -> bool {
        self.0.all_true()
    }
}

/// A native-width signed `fearless_simd` vector.
#[derive(Clone, Copy)]
pub(crate) struct FVec<S: Simd, V: SimdInt<S>>(V, std::marker::PhantomData<S>);

impl<S, V> SwVec for FVec<S, V>
where
    S: Simd,
    V: SimdInt<S>,
    V::Element: SwElem,
    V::Mask: Select<V>,
{
    type Elem = V::Element;
    type Mask = FMask<S, V::Mask>;
    type Token = S;
    const LANES: usize = V::LEN;

    #[inline(always)]
    fn splat(t: S, v: Self::Elem) -> Self {
        Self(V::simd_from(t, v), std::marker::PhantomData)
    }
    #[inline(always)]
    fn load(t: S, s: &[Self::Elem]) -> Self {
        Self(V::from_slice(t, s), std::marker::PhantomData)
    }
    #[inline(always)]
    fn store(self, s: &mut [Self::Elem]) {
        self.0.store_slice(s);
    }
    #[inline(always)]
    fn add(self, o: Self) -> Self {
        Self(self.0 + o.0, self.1)
    }
    #[inline(always)]
    fn sub(self, o: Self) -> Self {
        Self(self.0 - o.0, self.1)
    }
    #[inline(always)]
    fn subs_u(self, o: Self) -> Self {
        let r = self.0.cast_unsigned().saturating_sub(o.0.cast_unsigned());
        Self(r.bitcast(), self.1)
    }
    #[inline(always)]
    fn max(self, o: Self) -> Self {
        Self(self.0.max(o.0), self.1)
    }
    #[inline(always)]
    fn min_u(self, o: Self) -> Self {
        let r = self.0.cast_unsigned().min(o.0.cast_unsigned());
        Self(r.bitcast(), self.1)
    }
    #[inline(always)]
    fn abs(self) -> Self {
        Self(self.0.abs(), self.1)
    }
    #[inline(always)]
    fn bitor(self, o: Self) -> Self {
        Self(self.0 | o.0, self.1)
    }
    #[inline(always)]
    fn eq(self, o: Self) -> Self::Mask {
        FMask(self.0.simd_eq(o.0), self.1)
    }
    #[inline(always)]
    fn gt(self, o: Self) -> Self::Mask {
        FMask(self.0.simd_gt(o.0), self.1)
    }
    #[inline(always)]
    fn select(m: Self::Mask, a: Self, b: Self) -> Self {
        Self(m.0.select(a.0, b.0), a.1)
    }
}

// --- AVX-512BW ---

#[cfg(target_arch = "x86_64")]
pub(crate) mod avx512 {
    use super::{SwMask, SwVec};
    use core::arch::x86_64::*;

    /// Proof that AVX-512F and AVX-512BW are available. Only [`Avx512Bw::detect`] makes one,
    /// which is what makes the safe wrappers below sound.
    #[derive(Clone, Copy, Debug)]
    pub(crate) struct Avx512Bw(());

    impl Avx512Bw {
        pub(crate) fn detect() -> Option<Self> {
            (std::is_x86_feature_detected!("avx512f") && std::is_x86_feature_detected!("avx512bw"))
                .then_some(Self(()))
        }
    }

    macro_rules! mask_impl {
        ($m:ty) => {
            impl SwMask for $m {
                #[inline(always)]
                fn and(self, o: Self) -> Self {
                    self & o
                }
                #[inline(always)]
                fn or(self, o: Self) -> Self {
                    self | o
                }
                #[inline(always)]
                fn not(self) -> Self {
                    !self
                }
                #[inline(always)]
                fn any(self) -> bool {
                    self != 0
                }
                #[inline(always)]
                fn all(self) -> bool {
                    self == <$m>::MAX
                }
            }
        };
    }
    mask_impl!(u64);
    mask_impl!(u32);

    macro_rules! vec_impl {
        ($name:ident, $elem:ty, $mask:ty, $lanes:literal, $set1:ident, $add:ident, $sub:ident,
         $subs_u:ident, $max:ident, $min_u:ident, $abs:ident, $eq:ident, $gt:ident, $blend:ident) => {
            #[derive(Clone, Copy)]
            pub(crate) struct $name(__m512i);

            // SAFETY (all blocks below): values of this type, and the token, only exist after
            // `Avx512Bw::detect` succeeded, so the required CPU features are present.
            impl SwVec for $name {
                type Elem = $elem;
                type Mask = $mask;
                type Token = Avx512Bw;
                const LANES: usize = $lanes;

                #[inline(always)]
                fn splat(_: Avx512Bw, v: $elem) -> Self {
                    Self(unsafe { $set1(v) })
                }
                #[inline(always)]
                fn load(_: Avx512Bw, s: &[$elem]) -> Self {
                    assert!(s.len() == $lanes);
                    // SAFETY: the slice spans exactly 64 bytes; the load is unaligned.
                    Self(unsafe { _mm512_loadu_si512(s.as_ptr().cast()) })
                }
                #[inline(always)]
                fn store(self, s: &mut [$elem]) {
                    assert!(s.len() == $lanes);
                    // SAFETY: the slice spans exactly 64 bytes; the store is unaligned.
                    unsafe { _mm512_storeu_si512(s.as_mut_ptr().cast(), self.0) }
                }
                #[inline(always)]
                fn add(self, o: Self) -> Self {
                    Self(unsafe { $add(self.0, o.0) })
                }
                #[inline(always)]
                fn sub(self, o: Self) -> Self {
                    Self(unsafe { $sub(self.0, o.0) })
                }
                #[inline(always)]
                fn subs_u(self, o: Self) -> Self {
                    Self(unsafe { $subs_u(self.0, o.0) })
                }
                #[inline(always)]
                fn max(self, o: Self) -> Self {
                    Self(unsafe { $max(self.0, o.0) })
                }
                #[inline(always)]
                fn min_u(self, o: Self) -> Self {
                    Self(unsafe { $min_u(self.0, o.0) })
                }
                #[inline(always)]
                fn abs(self) -> Self {
                    Self(unsafe { $abs(self.0) })
                }
                #[inline(always)]
                fn bitor(self, o: Self) -> Self {
                    Self(unsafe { _mm512_or_si512(self.0, o.0) })
                }
                #[inline(always)]
                fn eq(self, o: Self) -> $mask {
                    unsafe { $eq(self.0, o.0) }
                }
                #[inline(always)]
                fn gt(self, o: Self) -> $mask {
                    unsafe { $gt(self.0, o.0) }
                }
                #[inline(always)]
                fn select(m: $mask, a: Self, b: Self) -> Self {
                    Self(unsafe { $blend(m, b.0, a.0) })
                }
            }
        };
    }
    vec_impl!(
        I8x64,
        i8,
        u64,
        64,
        _mm512_set1_epi8,
        _mm512_add_epi8,
        _mm512_sub_epi8,
        _mm512_subs_epu8,
        _mm512_max_epi8,
        _mm512_min_epu8,
        _mm512_abs_epi8,
        _mm512_cmpeq_epi8_mask,
        _mm512_cmpgt_epi8_mask,
        _mm512_mask_blend_epi8
    );
    vec_impl!(
        I16x32,
        i16,
        u32,
        32,
        _mm512_set1_epi16,
        _mm512_add_epi16,
        _mm512_sub_epi16,
        _mm512_subs_epu16,
        _mm512_max_epi16,
        _mm512_min_epu16,
        _mm512_abs_epi16,
        _mm512_cmpeq_epi16_mask,
        _mm512_cmpgt_epi16_mask,
        _mm512_mask_blend_epi16
    );
}

/// The instruction set used by this process.
#[derive(Clone, Copy, Debug)]
pub(crate) enum SimdLevel {
    #[cfg(target_arch = "x86_64")]
    Avx512(avx512::Avx512Bw),
    Fearless(Level),
}

impl SimdLevel {
    /// Best level of this CPU. `BWA_MEM2_SIMD` (`avx512bw`, `avx2`, `sse42`, `sse2`) selects a
    /// lower one for testing; names that are unknown or not supported here are ignored.
    pub(crate) fn get() -> Self {
        static LEVEL: OnceLock<SimdLevel> = OnceLock::new();
        *LEVEL.get_or_init(|| {
            std::env::var("BWA_MEM2_SIMD")
                .ok()
                .and_then(|name| Self::by_name(&name))
                .unwrap_or_else(Self::detect)
        })
    }

    fn detect() -> Self {
        #[cfg(target_arch = "x86_64")]
        if let Some(token) = avx512::Avx512Bw::detect() {
            return Self::Avx512(token);
        }
        Self::Fearless(Level::new())
    }

    fn by_name(name: &str) -> Option<Self> {
        #[cfg(target_arch = "x86_64")]
        {
            let level = Level::new();
            match name {
                "avx512bw" => avx512::Avx512Bw::detect().map(Self::Avx512),
                "avx2" => level.as_avx2().map(|t| Self::Fearless(t.level())),
                "sse42" => level.as_sse4_2().map(|t| Self::Fearless(t.level())),
                "sse2" => level.as_sse2().map(|t| Self::Fearless(t.level())),
                _ => None,
            }
        }
        #[cfg(not(target_arch = "x86_64"))]
        {
            let _ = name;
            None
        }
    }

    /// Every level this CPU can run, best first.
    #[cfg(test)]
    pub(crate) fn all_supported() -> Vec<Self> {
        let mut levels: Vec<_> = ["avx512bw", "avx2", "sse42", "sse2"]
            .into_iter()
            .filter_map(Self::by_name)
            .collect();
        if levels.is_empty() {
            levels.push(Self::detect());
        }
        levels
    }
}

/// Run `f` compiled for the POPCNT instruction if the CPU has it.
///
/// Upstream builds every tier with SSE4.1 or newer and counts bits with that instruction. It is
/// not part of baseline x86-64. `f` must be `#[inline(always)]` to benefit.
#[inline(always)]
pub(crate) fn with_popcnt<R>(f: impl FnOnce() -> R) -> R {
    #[cfg(all(target_arch = "x86_64", not(target_feature = "popcnt")))]
    {
        #[target_feature(enable = "popcnt")]
        fn popcnt<R>(f: impl FnOnce() -> R) -> R {
            f()
        }
        if std::arch::is_x86_feature_detected!("popcnt") {
            // SAFETY: the CPU has just been found to support it.
            return unsafe { popcnt(f) };
        }
    }
    f()
}

/// Run `f`, which uses SSE2 instructions, compiled for AVX2 if the level in use has it.
///
/// The vectors stay the same, but the instructions have three operands and need fewer moves, as in
/// upstream's AVX2 build. `f` must be `#[inline(always)]` to benefit.
#[cfg(target_arch = "x86_64")]
#[inline(always)]
pub(crate) fn with_avx2<R>(f: impl FnOnce() -> R) -> R {
    #[target_feature(enable = "avx2")]
    fn avx2<R>(f: impl FnOnce() -> R) -> R {
        f()
    }
    let supported = match SimdLevel::get() {
        SimdLevel::Avx512(_) => true,
        SimdLevel::Fearless(level) => level.as_avx2().is_some(),
    };
    if supported {
        // SAFETY: the CPU supports it. AVX-512BW implies AVX2.
        unsafe { avx2(f) }
    } else {
        f()
    }
}
