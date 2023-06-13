use std::ops::Mul;

use crate::vecn::VecN;

/// column-major N x N matrix based on VecN
#[derive(Clone, Debug, PartialEq)]
pub struct MatN<const N: usize> {
    pub cols: [VecN<N>; N],
}

impl<const N: usize> MatN<N> {
    #[inline]
    pub const fn from_cols(cols: [VecN<N>; N]) -> Self {
        Self { cols }
    }

    #[inline]
    pub fn unit() -> Self {
        let mut res = Self::from_cols([VecN::<N>::zero(); N]);
        for index in 0..N {
            res.cols[index].coefs[index] = 1.0;
        }
        res
    }

    #[inline]
    pub fn row(&self, index: usize) -> VecN<N> {
        VecN::new(self.cols.map(|col| col.coefs[index]))
    }

    #[inline]
    pub fn rows(&self) -> [VecN<N>; N] {
        let indices = core::array::from_fn(|index| index);
        indices.map(|index| self.row(index))
    }

    #[inline]
    pub fn transpose(&self) -> Self {
        Self::from_cols(self.rows())
    }

    /// M * v
    #[inline]
    pub fn mul_vecn(&self, other: VecN<N>) -> VecN<N> {
        VecN::new(self.rows().map(|row| row.dot(other)))
    }

    /// Self * other
    #[inline]
    pub fn mul_matn(&self, other: &Self) -> Self {
        let mut new_cols = [VecN::<N>::zero(); N];
        for index in 0..N {
            new_cols[index] = self.mul_vecn(other.cols[index]);
        }
        Self::from_cols(new_cols)
    }
}

impl<const N: usize> Mul<Self> for &MatN<N> {
    type Output = MatN<N>;

    #[inline]
    fn mul(self, rhs: Self) -> MatN<N> {
        self.mul_matn(rhs)
    }
}

impl<const N: usize> Mul<Self> for MatN<N> {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: Self) -> Self {
        self.mul_matn(&rhs)
    }
}

impl<const N: usize> Mul<VecN<N>> for &MatN<N> {
    type Output = VecN<N>;

    #[inline]
    fn mul(self, rhs: VecN<N>) -> VecN<N> {
        self.mul_vecn(rhs)
    }
}
