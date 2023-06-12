use crate::clif::*;

/// Even subalgebra of the clifford algebra with signature P + Q + R
#[derive(Clone)]
pub struct ClifEven<const P: usize, const Q: usize, const R: usize>
where
    [(); 2_usize.pow((P + Q + R - 1) as u32)]:,
{
    pub coefs: Coefs<{ P + Q + R - 1 }>,
}

impl<const P: usize, const Q: usize, const R: usize> ClifEven<P, Q, R>
where
    [(); 2_usize.pow((P + Q + R) as u32)]:,
    [(); 2_usize.pow((P + Q + R - 1) as u32)]:,
    [(); P + Q + R + 1]:,
{
    #[inline]
    pub const fn new(coefs: Coefs<{ P + Q + R - 1 }>) -> Self {
        Self { coefs }
    }

    #[inline]
    pub const fn zero() -> Self {
        Self::new([0.0; 2_usize.pow((P + Q + R - 1) as u32)])
    }

    // TODO: gprod, kvec prod
}
