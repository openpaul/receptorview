//! Eight i16 lanes for the multi-target alignment in `align::local_many`: SSE2 on x86-64,
//! simd128 in WASM (`.cargo/config.toml` turns it on), plain arrays elsewhere. Only the few
//! operations the alignment needs. Comparisons return masks: all bits set (-1) or 0.

#[cfg(target_arch = "x86_64")]
mod imp {
    use core::arch::x86_64::*;

    #[derive(Clone, Copy)]
    #[repr(transparent)]
    pub struct I16x8(__m128i);

    // SSE2 is part of every x86-64 CPU, so these intrinsics are always available.
    impl I16x8 {
        #[inline(always)]
        pub fn splat(x: i16) -> Self { unsafe { Self(_mm_set1_epi16(x)) } }
        #[inline(always)]
        pub fn from_bytes(b: [u8; 8]) -> Self { Self::from_array(b.map(|x| x as i16)) }
        #[inline(always)]
        pub fn from_array(a: [i16; 8]) -> Self { unsafe { Self(_mm_loadu_si128(a.as_ptr() as *const __m128i)) } }
        #[inline(always)]
        pub fn to_array(self) -> [i16; 8] {
            let mut a = [0i16; 8];
            unsafe { _mm_storeu_si128(a.as_mut_ptr() as *mut __m128i, self.0) };
            a
        }
        #[inline(always)]
        pub fn add(self, o: Self) -> Self { unsafe { Self(_mm_add_epi16(self.0, o.0)) } }
        #[inline(always)]
        pub fn sub(self, o: Self) -> Self { unsafe { Self(_mm_sub_epi16(self.0, o.0)) } }
        #[inline(always)]
        pub fn max(self, o: Self) -> Self { unsafe { Self(_mm_max_epi16(self.0, o.0)) } }
        #[inline(always)]
        pub fn gt(self, o: Self) -> Self { unsafe { Self(_mm_cmpgt_epi16(self.0, o.0)) } }
        #[inline(always)]
        pub fn eq(self, o: Self) -> Self { unsafe { Self(_mm_cmpeq_epi16(self.0, o.0)) } }
        #[inline(always)]
        pub fn and(self, o: Self) -> Self { unsafe { Self(_mm_and_si128(self.0, o.0)) } }
        #[inline(always)]
        pub fn or(self, o: Self) -> Self { unsafe { Self(_mm_or_si128(self.0, o.0)) } }
        /// `self` where `mask` is set, else `o`.
        #[inline(always)]
        pub fn select(mask: Self, a: Self, b: Self) -> Self { unsafe { Self(_mm_or_si128(_mm_and_si128(mask.0, a.0), _mm_andnot_si128(mask.0, b.0))) } }
        /// The low byte of each lane.
        #[inline(always)]
        pub fn to_bytes(self) -> [u8; 8] {
            let mut a = [0u8; 16];
            unsafe { _mm_storeu_si128(a.as_mut_ptr() as *mut __m128i, _mm_packus_epi16(self.0, self.0)) };
            [a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7]]
        }
    }
}

#[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
mod imp {
    use core::arch::wasm32::*;

    #[derive(Clone, Copy)]
    #[repr(transparent)]
    pub struct I16x8(v128);

    impl I16x8 {
        #[inline(always)]
        pub fn splat(x: i16) -> Self { Self(i16x8_splat(x)) }
        #[inline(always)]
        pub fn from_bytes(b: [u8; 8]) -> Self { Self::from_array(b.map(|x| x as i16)) }
        #[inline(always)]
        pub fn from_array(a: [i16; 8]) -> Self { Self(i16x8(a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7])) }
        #[inline(always)]
        pub fn to_array(self) -> [i16; 8] {
            let v = self.0;
            [
                i16x8_extract_lane::<0>(v), i16x8_extract_lane::<1>(v), i16x8_extract_lane::<2>(v), i16x8_extract_lane::<3>(v),
                i16x8_extract_lane::<4>(v), i16x8_extract_lane::<5>(v), i16x8_extract_lane::<6>(v), i16x8_extract_lane::<7>(v),
            ]
        }
        #[inline(always)]
        pub fn add(self, o: Self) -> Self { Self(i16x8_add(self.0, o.0)) }
        #[inline(always)]
        pub fn sub(self, o: Self) -> Self { Self(i16x8_sub(self.0, o.0)) }
        #[inline(always)]
        pub fn max(self, o: Self) -> Self { Self(i16x8_max(self.0, o.0)) }
        #[inline(always)]
        pub fn gt(self, o: Self) -> Self { Self(i16x8_gt(self.0, o.0)) }
        #[inline(always)]
        pub fn eq(self, o: Self) -> Self { Self(i16x8_eq(self.0, o.0)) }
        #[inline(always)]
        pub fn and(self, o: Self) -> Self { Self(v128_and(self.0, o.0)) }
        #[inline(always)]
        pub fn or(self, o: Self) -> Self { Self(v128_or(self.0, o.0)) }
        #[inline(always)]
        pub fn select(mask: Self, a: Self, b: Self) -> Self { Self(v128_bitselect(a.0, b.0, mask.0)) }
        #[inline(always)]
        pub fn to_bytes(self) -> [u8; 8] {
            let v = u8x16_narrow_i16x8(self.0, self.0);
            [
                u8x16_extract_lane::<0>(v), u8x16_extract_lane::<1>(v), u8x16_extract_lane::<2>(v), u8x16_extract_lane::<3>(v),
                u8x16_extract_lane::<4>(v), u8x16_extract_lane::<5>(v), u8x16_extract_lane::<6>(v), u8x16_extract_lane::<7>(v),
            ]
        }
    }
}

#[cfg(not(any(target_arch = "x86_64", all(target_arch = "wasm32", target_feature = "simd128"))))]
mod imp {
    #[derive(Clone, Copy)]
    pub struct I16x8([i16; 8]);

    impl I16x8 {
        fn zip(self, o: Self, f: impl Fn(i16, i16) -> i16) -> Self { Self(std::array::from_fn(|i| f(self.0[i], o.0[i]))) }
        pub fn splat(x: i16) -> Self { Self([x; 8]) }
        pub fn from_bytes(b: [u8; 8]) -> Self { Self(b.map(|x| x as i16)) }
        pub fn from_array(a: [i16; 8]) -> Self { Self(a) }
        pub fn to_array(self) -> [i16; 8] { self.0 }
        pub fn add(self, o: Self) -> Self { self.zip(o, i16::wrapping_add) }
        pub fn sub(self, o: Self) -> Self { self.zip(o, i16::wrapping_sub) }
        pub fn max(self, o: Self) -> Self { self.zip(o, i16::max) }
        pub fn gt(self, o: Self) -> Self { self.zip(o, |a, b| -((a > b) as i16)) }
        pub fn eq(self, o: Self) -> Self { self.zip(o, |a, b| -((a == b) as i16)) }
        pub fn and(self, o: Self) -> Self { self.zip(o, |a, b| a & b) }
        pub fn or(self, o: Self) -> Self { self.zip(o, |a, b| a | b) }
        pub fn select(mask: Self, a: Self, b: Self) -> Self { Self(std::array::from_fn(|i| (a.0[i] & mask.0[i]) | (b.0[i] & !mask.0[i]))) }
        pub fn to_bytes(self) -> [u8; 8] { self.0.map(|x| x.clamp(0, 255) as u8) }
    }
}

pub use imp::I16x8;
