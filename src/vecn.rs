use super::combinatorics::binomial;
use crate::bivecn::BivecN;
use std::ops::{
    Add, AddAssign, Div, DivAssign, Mul, MulAssign, Neg, Rem, RemAssign, Sub, SubAssign,
};

#[derive(Copy, Clone, Debug, PartialEq)]
pub struct VecN<const N: usize> {
    pub coefs: [f32; N],
}

impl<const N: usize> VecN<N> {
    //pub const SIGNATURE: [i8; N] = signature(N, 0, 0); //TODO: neg and zero sigature; dot product and norm depending on signature

    #[inline]
    pub const fn new(coefs: [f32; N]) -> Self {
        Self { coefs }
    }

    #[inline]
    pub const fn zero() -> Self {
        Self::new([0.0; N])
    }

    #[inline]
    pub fn dot(self, other: Self) -> f32 {
        self.coefs
            .into_iter()
            .zip(other.coefs.into_iter())
            .map(|(a, b)| a * b)
            //.zip(Self::SIGNATURE.into_iter())
            //.map(|((a, b), sign)| sign as f32 * a * b)
            .sum()
    }

    // TODO: check correctness
    #[inline]
    pub fn wedge_generic(self, other: Self) -> BivecN<{ binomial(N, 2) }> {
        let mut res = [0.0; binomial(N, 2)];
        let mut index = 0;
        for index_a in 0..N {
            for index_b in 0..N {
                if index_a > index_b {
                    res[index] += self.coefs[index_a] * other.coefs[index_b];
                    index += 1;
                } else if index_b > index_a {
                    res[index] -= self.coefs[index_a] * other.coefs[index_b];
                    index += 1;
                }
            }
        }
        BivecN::new(res)
    }

    /// geometric product
    //#[inline]
    //pub fn g(self, other: Self) -> (f32, Bivec3) {
    //    (self.dot(other), self.wedge(other))
    //}

    #[inline]
    pub fn length_squared(self) -> f32 {
        self.dot(self)
    }

    #[inline]
    pub fn length(self) -> f32 {
        self.dot(self).sqrt()
    }

    #[inline]
    pub fn normalize(self) -> Self {
        let l = self.length();
        if l < 1.0e-9 {
            return Self::new([0.0; N]);
        };
        self / l
    }

    #[inline]
    pub fn project_onto(self, other: Self) -> Self {
        let other_normalized = other.normalize();
        other_normalized * self.dot(other_normalized)
    }

    #[inline]
    pub fn reject_from(self, other: Self) -> Self {
        self - self.project_onto(other)
    }

    #[inline]
    pub fn lerp(self, other: Self, t: f32) -> Self {
        let mut res = [0.0; N];
        for index in 0..N {
            res[index] = (1.0 - t) * self.coefs[index] + t * other.coefs[index];
        }
        Self::new(res)
    }

    #[inline]
    pub fn is_close(self, other: Self, eps: f32) -> bool {
        (self - other).coefs.into_iter().all(|val| val.abs() < eps)
    }

    #[inline]
    pub fn floor(self) -> Self {
        Self::new(self.coefs.map(|val| val.floor()))
    }

    #[inline]
    pub fn abs(self) -> Self {
        Self::new(self.coefs.map(|val| val.abs()))
    }

    #[inline]
    pub fn signum(self) -> Self {
        Self::new(self.coefs.map(|val| val.signum()))
    }
}

impl<const N: usize> Add for VecN<N> {
    type Output = Self;

    #[inline]
    fn add(self, rhs: Self) -> Self {
        let mut res = [0.0; N];
        for index in 0..N {
            res[index] = self.coefs[index] + rhs.coefs[index];
        }
        Self::new(res)
    }
}

impl<const N: usize> AddAssign for VecN<N> {
    #[inline]
    fn add_assign(&mut self, rhs: Self) {
        *self = *self + rhs
    }
}

impl<const N: usize> Add<f32> for VecN<N> {
    type Output = Self;

    #[inline]
    fn add(self, rhs: f32) -> Self {
        Self::new(self.coefs.map(|val| val + rhs))
    }
}

impl<const N: usize> Sub for VecN<N> {
    type Output = Self;

    #[inline]
    fn sub(self, rhs: Self) -> Self {
        let mut res = [0.0; N];
        for index in 0..N {
            res[index] = self.coefs[index] - rhs.coefs[index];
        }
        Self::new(res)
    }
}

impl<const N: usize> SubAssign for VecN<N> {
    #[inline]
    fn sub_assign(&mut self, rhs: Self) {
        *self = *self - rhs;
    }
}

impl<const N: usize> Sub<f32> for VecN<N> {
    type Output = Self;

    #[inline]
    fn sub(self, rhs: f32) -> Self {
        Self::new(self.coefs.map(|val| val - rhs))
    }
}

impl<const N: usize> Mul for VecN<N> {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: Self) -> Self {
        let mut res = [0.0; N];
        for index in 0..N {
            res[index] = self.coefs[index] * rhs.coefs[index];
        }
        Self::new(res)
    }
}

impl<const N: usize> MulAssign for VecN<N> {
    #[inline]
    fn mul_assign(&mut self, rhs: Self) {
        *self = *self * rhs;
    }
}

impl<const N: usize> Mul<f32> for VecN<N> {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: f32) -> Self {
        Self::new(self.coefs.map(|val| val * rhs))
    }
}

impl<const N: usize> MulAssign<f32> for VecN<N> {
    #[inline]
    fn mul_assign(&mut self, rhs: f32) {
        *self = *self * rhs;
    }
}

impl<const N: usize> Mul<&f32> for VecN<N> {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: &f32) -> Self {
        Self::new(self.coefs.map(|val| val * rhs))
    }
}

impl<const N: usize> Div for VecN<N> {
    type Output = Self;

    #[inline]
    fn div(self, rhs: Self) -> Self {
        let mut res = [0.0; N];
        for index in 0..N {
            res[index] = self.coefs[index] / rhs.coefs[index];
        }
        Self::new(res)
    }
}

impl<const N: usize> DivAssign for VecN<N> {
    #[inline]
    fn div_assign(&mut self, rhs: Self) {
        *self = *self / rhs
    }
}

impl<const N: usize> Div<f32> for VecN<N> {
    type Output = Self;

    #[inline]
    fn div(self, rhs: f32) -> Self {
        Self::new(self.coefs.map(|val| val / rhs))
    }
}

impl<const N: usize> DivAssign<f32> for VecN<N> {
    #[inline]
    fn div_assign(&mut self, rhs: f32) {
        *self = *self / rhs
    }
}

impl<const N: usize> Rem for VecN<N> {
    type Output = Self;

    #[inline]
    fn rem(self, rhs: Self) -> Self {
        let mut res = [0.0; N];
        for index in 0..N {
            res[index] = self.coefs[index] % rhs.coefs[index];
        }
        Self::new(res)
    }
}

impl<const N: usize> RemAssign for VecN<N> {
    #[inline]
    fn rem_assign(&mut self, rhs: Self) {
        *self = *self % rhs
    }
}

impl<const N: usize> Rem<f32> for VecN<N> {
    type Output = Self;

    #[inline]
    fn rem(self, rhs: f32) -> Self {
        Self::new(self.coefs.map(|val| val % rhs))
    }
}

impl<const N: usize> RemAssign<f32> for VecN<N> {
    #[inline]
    fn rem_assign(&mut self, rhs: f32) {
        *self = *self % rhs
    }
}

impl<const N: usize> Neg for VecN<N> {
    type Output = Self;

    #[inline]
    fn neg(self) -> Self {
        Self::new(self.coefs.map(|val| val * -1.0))
    }
}
