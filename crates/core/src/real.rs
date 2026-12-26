//! The floating-point types the solver can run in, and small vectors of them.

use std::fmt::Debug;
use std::ops::{Add, AddAssign, Mul, Neg, Sub, SubAssign};

/// What the collision kernels need: a scalar, or a [`Lane`] of scalars.
pub trait Num:
    Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self>
{
    /// The same value in every lane.
    fn splat(v: f64) -> Self;
}

/// A floating-point scalar. `f32` is what the browser uses; `f64` is what the
/// gradient checks use.
pub trait Real:
    Num
    + Debug
    + Default
    + PartialOrd
    + Send
    + Sync
    + Neg<Output = Self>
    + AddAssign
    + SubAssign
    + 'static
{
    /// Additive identity.
    const ZERO: Self;
    /// The vector type the sweeps use.
    type Wide: Wide<Self>;
    /// Converts from `f64`, rounding if needed.
    fn of(v: f64) -> Self;
    /// Converts to `f64`.
    fn f64(self) -> f64;
}

/// A fixed number of neighbouring cells, processed together.
pub trait Wide<T>: Num {
    /// Number of cells.
    const N: usize;
    /// Reads the first `N` values of `s`.
    fn load(s: &[T]) -> Self;
    /// Writes the first `N` values of `s`.
    fn store(self, s: &mut [T]);
}

/// `N` scalars with element-wise arithmetic. The compiler turns this into SIMD
/// instructions on every target, with no intrinsics and no unsafe code.
#[derive(Clone, Copy)]
pub struct Lane<T, const N: usize>([T; N]);

macro_rules! lanewise {
    ($trait:ident, $f:ident, $op:tt) => {
        impl<T: Real, const N: usize> $trait for Lane<T, N> {
            type Output = Self;
            #[inline(always)]
            fn $f(self, o: Self) -> Self {
                let mut out = self;
                for k in 0..N {
                    out.0[k] = self.0[k] $op o.0[k];
                }
                out
            }
        }
    };
}
lanewise!(Add, add, +);
lanewise!(Sub, sub, -);
lanewise!(Mul, mul, *);

impl<T: Real, const N: usize> Num for Lane<T, N> {
    #[inline(always)]
    fn splat(v: f64) -> Self {
        Self([T::of(v); N])
    }
}

impl<T: Real, const N: usize> Wide<T> for Lane<T, N> {
    const N: usize = N;
    #[inline(always)]
    fn load(s: &[T]) -> Self {
        Self(s[..N].try_into().expect("length was checked"))
    }
    #[inline(always)]
    fn store(self, s: &mut [T]) {
        s[..N].copy_from_slice(&self.0);
    }
}

/// Width of the widest vector register the build may use, in bytes.
const REGISTER: usize = if cfg!(target_feature = "avx512f") {
    64
} else if cfg!(target_feature = "avx") {
    32
} else {
    16
};

macro_rules! real {
    ($t:ty) => {
        impl Num for $t {
            #[inline(always)]
            fn splat(v: f64) -> Self {
                Self::of(v)
            }
        }
        impl Real for $t {
            const ZERO: Self = 0.0;
            type Wide = Lane<$t, { REGISTER / size_of::<$t>() }>;
            #[inline(always)]
            #[allow(clippy::cast_possible_truncation)]
            fn of(v: f64) -> Self {
                v as $t
            }
            #[inline(always)]
            fn f64(self) -> f64 {
                self.into()
            }
        }
    };
}
real!(f32);
real!(f64);
