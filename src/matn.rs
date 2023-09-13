use super::combinatorics::binomial;
use super::kvec::KVec;
use super::util::{Assert, IsTrue};
use num_traits::{NumAssign, One};
use std::ops::{Add, Mul, Neg, Sub};

/// column-major N x N matrix
#[derive(Clone, Debug, PartialEq)]
pub struct MatN<F, const N: usize> {
    pub cols: [[F; N]; N],
}

impl<F, const N: usize> MatN<F, N>
where
    F: Copy + Clone + NumAssign + One + Neg<Output = F>,
{
    #[inline]
    pub const fn from_cols(cols: [[F; N]; N]) -> Self {
        Self { cols }
    }

    #[inline]
    pub fn unit() -> Self {
        let mut res = Self::from_cols([[F::zero(); N]; N]);
        for index in 0..N {
            res.cols[index][index] = F::one();
        }
        res
    }

    #[inline]
    pub fn row(&self, index: usize) -> [F; N] {
        self.cols.map(|col| col[index])
    }

    #[inline]
    pub fn rows(&self) -> [[F; N]; N] {
        let indices = core::array::from_fn(|index| index);
        indices.map(|index| self.row(index))
    }

    #[inline]
    pub fn transpose(&self) -> Self {
        Self::from_cols(self.rows())
    }

    fn dot(a: [F; N], b: [F; N]) -> F {
        a.into_iter()
            .zip(b.into_iter())
            .map(|(a, b)| a * b)
            .fold(F::zero(), |acc, x| acc + x)
    }

    /// M * v
    #[inline]
    pub fn mul_col(&self, other: [F; N]) -> [F; N] {
        self.rows().map(|row| Self::dot(row, other))
    }

    /// Self * other
    #[inline]
    pub fn mul_matn(&self, other: &Self) -> Self {
        let mut new_cols = [[F::zero(); N]; N];
        for index in 0..N {
            new_cols[index] = self.mul_col(other.cols[index]);
        }
        Self::from_cols(new_cols)
    }
}

impl<F, const N: usize> Add for MatN<F, N>
where
    F: Copy + Clone + NumAssign + One + Neg<Output = F>,
{
    type Output = MatN<F, N>;

    #[inline]
    fn add(mut self, rhs: Self) -> MatN<F, N> {
        for (col, rhs_col) in self.cols.iter_mut().zip(rhs.cols.into_iter()) {
            for (coef, rhs_coef) in col.iter_mut().zip(rhs_col.into_iter()) {
                *coef += rhs_coef;
            }
        }
        self
    }
}

impl<F, const N: usize> Sub for MatN<F, N>
where
    F: Copy + Clone + NumAssign + One + Neg<Output = F>,
{
    type Output = MatN<F, N>;

    #[inline]
    fn sub(mut self, rhs: Self) -> MatN<F, N> {
        for (col, rhs_col) in self.cols.iter_mut().zip(rhs.cols.into_iter()) {
            for (coef, rhs_coef) in col.iter_mut().zip(rhs_col.into_iter()) {
                *coef -= rhs_coef;
            }
        }
        self
    }
}

impl<F, const N: usize> Mul for &MatN<F, N>
where
    F: Copy + Clone + NumAssign + One + Neg<Output = F>,
{
    type Output = MatN<F, N>;

    #[inline]
    fn mul(self, rhs: Self) -> MatN<F, N> {
        self.mul_matn(rhs)
    }
}

impl<F, const N: usize> Mul<MatN<F, N>> for &MatN<F, N>
where
    F: Copy + Clone + NumAssign + One + Neg<Output = F>,
{
    type Output = MatN<F, N>;

    #[inline]
    fn mul(self, rhs: MatN<F, N>) -> MatN<F, N> {
        self.mul_matn(&rhs)
    }
}

impl<F, const N: usize> Mul for MatN<F, N>
where
    F: Copy + Clone + NumAssign + One + Neg<Output = F>,
{
    type Output = Self;

    #[inline]
    fn mul(self, rhs: Self) -> Self {
        self.mul_matn(&rhs)
    }
}

impl<F, const N: usize> Mul<&MatN<F, N>> for MatN<F, N>
where
    F: Copy + Clone + NumAssign + One + Neg<Output = F>,
{
    type Output = Self;

    #[inline]
    fn mul(self, rhs: &Self) -> Self {
        self.mul_matn(rhs)
    }
}

/// Matrix Vector multiplication
impl<F, const P: usize, const Q: usize, const R: usize> Mul<KVec<F, 1, P, Q, R>>
    for &MatN<F, { P + Q + R }>
where
    [(); 2_usize.pow((P + Q + R) as u32)]:,
    [(); P + Q + R + 1]:,
    [(); binomial(P + Q + R, 1)]:,
    Assert<{ 1 <= P + Q + R }>: IsTrue,
    F: Copy + Clone + NumAssign + Neg<Output = F>,
{
    type Output = KVec<F, 1, P, Q, R>;

    #[inline]
    fn mul(self, rhs: KVec<F, 1, P, Q, R>) -> KVec<F, 1, P, Q, R> {
        // Need to convert and fill coef arrays since the typechecker does not know that binomial(P + Q + R, 1) == P + Q + R.

        let mut coefs_const_gen_converted = [F::zero(); P + Q + R];
        for index in 0..binomial(P + Q + R, 1) {
            coefs_const_gen_converted[index] = rhs.coefs[index];
        }

        let res = self.mul_col(coefs_const_gen_converted);

        let mut res_const_gen_converted = [F::zero(); binomial(P + Q + R, 1)];
        for index in 0..binomial(P + Q + R, 1) {
            res_const_gen_converted[index] = res[index];
        }

        KVec::<F, 1, P, Q, R>::new(res_const_gen_converted)
    }
}

/// Matrix Vector multiplication
impl<F, const P: usize, const Q: usize, const R: usize> Mul<KVec<F, 1, P, Q, R>>
    for MatN<F, { P + Q + R }>
where
    [(); 2_usize.pow((P + Q + R) as u32)]:,
    [(); P + Q + R + 1]:,
    [(); binomial(P + Q + R, 1)]:,
    Assert<{ 1 <= P + Q + R }>: IsTrue,
    F: Copy + Clone + NumAssign + Neg<Output = F>,
{
    type Output = KVec<F, 1, P, Q, R>;

    #[inline]
    fn mul(self, rhs: KVec<F, 1, P, Q, R>) -> Self::Output {
        &self * rhs
    }
}
