use std::ops::{Mul, Neg};

#[derive(Copy, Clone, Debug, PartialEq)]
pub struct BivecN<const N: usize> {
    pub e: [f32; N], // magnitude of e2e3
}

impl<const N: usize> BivecN<N> {
    #[inline]
    pub const fn new(e: [f32; N]) -> Self {
        Self { e }
    }
}

impl<const N: usize> Neg for BivecN<N> {
    type Output = Self;

    #[inline]
    fn neg(self) -> Self {
        Self::new(self.e.map(|val| val * -1.0))
    }
}

impl<const N: usize> Mul<f32> for BivecN<N> {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: f32) -> Self {
        Self::new(self.e.map(|val| val * rhs))
    }
}
