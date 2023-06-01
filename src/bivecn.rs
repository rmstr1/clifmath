use std::ops::Neg;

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
