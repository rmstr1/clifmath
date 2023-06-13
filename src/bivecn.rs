use std::ops::{Add, Mul, Neg};

#[derive(Copy, Clone, Debug, PartialEq)]
pub struct BivecN<const N: usize> {
    pub coefs: [f32; N], // magnitude of e2e3
}

impl<const N: usize> BivecN<N> {
    #[inline]
    pub const fn new(coefs: [f32; N]) -> Self {
        Self { coefs }
    }

    // TODO
    //#[inline]
    //pub fn g(self, other: BivecN<N>) -> (f32, Self) {
    //}
}

impl<const N: usize> Add<Self> for BivecN<N> {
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

impl<const N: usize> Mul<f32> for BivecN<N> {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: f32) -> Self {
        Self::new(self.coefs.map(|val| val * rhs))
    }
}

impl<const N: usize> Neg for BivecN<N> {
    type Output = Self;

    #[inline]
    fn neg(self) -> Self {
        Self::new(self.coefs.map(|val| val * -1.0))
    }
}
