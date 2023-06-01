use std::ops::{Add, Mul, Neg};

#[derive(Copy, Clone, Debug, PartialEq)]
pub struct BivecN<const N: usize> {
    pub e: [f32; N], // magnitude of e2e3
}

impl<const N: usize> BivecN<N> {
    #[inline]
    pub const fn new(e: [f32; N]) -> Self {
        Self { e }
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
        let mut ret = [0.0; N];
        for index in 0..N {
            ret[index] = self.e[index] + rhs.e[index];
        }
        Self::new(ret)
    }
}

impl<const N: usize> Mul<f32> for BivecN<N> {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: f32) -> Self {
        Self::new(self.e.map(|val| val * rhs))
    }
}

impl<const N: usize> Neg for BivecN<N> {
    type Output = Self;

    #[inline]
    fn neg(self) -> Self {
        Self::new(self.e.map(|val| val * -1.0))
    }
}
