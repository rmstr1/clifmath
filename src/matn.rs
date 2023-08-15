use super::combinatorics::binomial;
use super::kvec::KVec;
use super::util::{Assert, IsTrue};
use std::ops::{Add, Mul, Sub};

/// column-major N x N matrix
#[derive(Clone, Debug, PartialEq)]
pub struct MatN<const N: usize> {
    pub cols: [[f32; N]; N],
}

impl<const N: usize> MatN<N> {
    #[inline]
    pub const fn from_cols(cols: [[f32; N]; N]) -> Self {
        Self { cols }
    }

    #[inline]
    pub fn unit() -> Self {
        let mut res = Self::from_cols([[0.0; N]; N]);
        for index in 0..N {
            res.cols[index][index] = 1.0;
        }
        res
    }

    #[inline]
    pub fn row(&self, index: usize) -> [f32; N] {
        self.cols.map(|col| col[index])
    }

    #[inline]
    pub fn rows(&self) -> [[f32; N]; N] {
        let indices = core::array::from_fn(|index| index);
        indices.map(|index| self.row(index))
    }

    #[inline]
    pub fn transpose(&self) -> Self {
        Self::from_cols(self.rows())
    }

    fn dot(a: [f32; N], b: [f32; N]) -> f32 {
        a.into_iter().zip(b.into_iter()).map(|(a, b)| a * b).sum()
    }

    /// M * v
    #[inline]
    pub fn mul_col(&self, other: [f32; N]) -> [f32; N] {
        self.rows().map(|row| Self::dot(row, other))
    }

    /// Self * other
    #[inline]
    pub fn mul_matn(&self, other: &Self) -> Self {
        let mut new_cols = [[0.0; N]; N];
        for index in 0..N {
            new_cols[index] = self.mul_col(other.cols[index]);
        }
        Self::from_cols(new_cols)
    }
}

impl<const N: usize> Add for MatN<N> {
    type Output = MatN<N>;

    #[inline]
    fn add(mut self, rhs: Self) -> MatN<N> {
        for (col, rhs_col) in self.cols.iter_mut().zip(rhs.cols.into_iter()) {
            for (coef, rhs_coef) in col.iter_mut().zip(rhs_col.into_iter()) {
                *coef += rhs_coef;
            }
        }
        self
    }
}

impl<const N: usize> Sub for MatN<N> {
    type Output = MatN<N>;

    #[inline]
    fn sub(mut self, rhs: Self) -> MatN<N> {
        for (col, rhs_col) in self.cols.iter_mut().zip(rhs.cols.into_iter()) {
            for (coef, rhs_coef) in col.iter_mut().zip(rhs_col.into_iter()) {
                *coef -= rhs_coef;
            }
        }
        self
    }
}

impl<const N: usize> Mul for &MatN<N> {
    type Output = MatN<N>;

    #[inline]
    fn mul(self, rhs: Self) -> MatN<N> {
        self.mul_matn(rhs)
    }
}

impl<const N: usize> Mul<MatN<N>> for &MatN<N> {
    type Output = MatN<N>;

    #[inline]
    fn mul(self, rhs: MatN<N>) -> MatN<N> {
        self.mul_matn(&rhs)
    }
}

impl<const N: usize> Mul for MatN<N> {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: Self) -> Self {
        self.mul_matn(&rhs)
    }
}

impl<const N: usize> Mul<&MatN<N>> for MatN<N> {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: &Self) -> Self {
        self.mul_matn(rhs)
    }
}

/// Matrix Vector multiplication
impl<const P: usize, const Q: usize, const R: usize> Mul<KVec<1, P, Q, R>> for &MatN<{ P + Q + R }>
where
    [(); 2_usize.pow((P + Q + R) as u32)]:,
    [(); P + Q + R + 1]:,
    [(); binomial(P + Q + R, 1)]:,
    Assert<{ 1 <= P + Q + R }>: IsTrue,
{
    type Output = KVec<1, P, Q, R>;

    #[inline]
    fn mul(self, rhs: KVec<1, P, Q, R>) -> KVec<1, P, Q, R> {
        // Need to convert and fill coef arrays since the typechecker does not know that binomial(P + Q + R, 1) == P + Q + R.

        let mut coefs_const_gen_converted = [0.0; P + Q + R];
        for index in 0..binomial(P + Q + R, 1) {
            coefs_const_gen_converted[index] = rhs.coefs[index];
        }

        let res = self.mul_col(coefs_const_gen_converted);

        let mut res_const_gen_converted = [0.0; binomial(P + Q + R, 1)];
        for index in 0..binomial(P + Q + R, 1) {
            res_const_gen_converted[index] = res[index];
        }

        KVec::<1, P, Q, R>::new(res_const_gen_converted)
    }
}

/// Matrix Vector multiplication
impl<const P: usize, const Q: usize, const R: usize> Mul<KVec<1, P, Q, R>> for MatN<{ P + Q + R }>
where
    [(); 2_usize.pow((P + Q + R) as u32)]:,
    [(); P + Q + R + 1]:,
    [(); binomial(P + Q + R, 1)]:,
    Assert<{ 1 <= P + Q + R }>: IsTrue,
{
    type Output = KVec<1, P, Q, R>;

    #[inline]
    fn mul(self, rhs: KVec<1, P, Q, R>) -> KVec<1, P, Q, R> {
        &self * rhs
    }
}
