use super::clif::{CayleyTable, Clif};
use super::combinatorics::binomial;
use super::util::{Assert, IsTrue};
use std::ops::{
    Add, AddAssign, Div, DivAssign, Mul, MulAssign, Neg, Rem, RemAssign, Sub, SubAssign,
};

type KBladeCoefs<const N: usize, const K: usize> = [f32; binomial(N, K)];

#[derive(Copy, Clone, Debug, PartialEq)]
pub struct KVec<const K: usize, const P: usize, const Q: usize, const R: usize>
where
    Assert<{ K <= P + Q + R }>: IsTrue,
    [(); binomial(P + Q + R, K)]:,
{
    pub coefs: KBladeCoefs<{ P + Q + R }, K>,
}

impl<const K: usize, const P: usize, const Q: usize, const R: usize> KVec<K, P, Q, R>
where
    Assert<{ K <= P + Q + R }>: IsTrue,
    [(); binomial(P + Q + R, K)]:,
{
    #[inline]
    pub const fn new(coefs: KBladeCoefs<{ P + Q + R }, K>) -> Self {
        Self { coefs }
    }

    #[inline]
    pub const fn from_value(value: f32) -> Self {
        Self::new([value; binomial(P + Q + R, K)])
    }

    #[inline]
    pub const fn zero() -> Self {
        Self::new([0.0; binomial(P + Q + R, K)])
    }

    #[inline]
    fn inner_product_core(&self, other: Self, table: &CayleyTable<{ P + Q + R }>) -> f32
    where
        [(); 2_usize.pow((P + Q + R) as u32)]:,
        [(); P + Q + R + 1]:,
    {
        let mut sum = 0.0;
        for index in 0..binomial(P + Q + R, K) {
            if let Some((sign, _)) = table[index][index] {
                let prod = self.coefs[index] * other.coefs[index];
                if sign > 0 {
                    sum += prod;
                } else {
                    sum -= prod;
                }
            }
        }
        sum
    }

    #[inline]
    pub fn dot(&self, other: Self) -> f32
    where
        [(); 2_usize.pow((P + Q + R) as u32)]:,
        [(); P + Q + R + 1]:,
    {
        self.inner_product_core(other, &Clif::<P, Q, R>::GPROD_CAYLEY_TABLE)
    }

    #[inline]
    pub fn antidot(&self, other: Self) -> f32
    where
        [(); 2_usize.pow((P + Q + R) as u32)]:,
        [(); P + Q + R + 1]:,
    {
        self.inner_product_core(other, &Clif::<P, Q, R>::ANTIGPROD_CAYLEY_TABLE)
    }

    #[inline]
    pub fn wedge<const K2: usize>(&self, other: KVec<K2, P, Q, R>) -> KVec<{ K + K2 }, P, Q, R>
    where
        Assert<{ K2 <= P + Q + R }>: IsTrue,
        Assert<{ K + K2 <= P + Q + R }>: IsTrue,
        [(); 2_usize.pow((P + Q + R) as u32)]:,
        [(); P + Q + R + 1]:,
        [(); binomial(P + Q + R, K2)]:,
        [(); binomial(P + Q + R, K + K2)]:,
    {
        let grade_offset_res: usize = Clif::<P, Q, R>::GRADE_OFFSETS[K + K2];
        let grade_offset_self: usize = Clif::<P, Q, R>::GRADE_OFFSETS[K];
        let grade_offset_other: usize = Clif::<P, Q, R>::GRADE_OFFSETS[K2];

        let mut res = [0.0; binomial(P + Q + R, K + K2)];

        for index_self in 0..binomial(P + Q + R, K) {
            for index_other in 0..binomial(P + Q + R, K2) {
                if let Some((sign, blade_index)) = Clif::<P, Q, R>::WEDGE_INDEX_TABLE
                    [index_self + grade_offset_self][index_other + grade_offset_other]
                {
                    let prod = self.coefs[index_self] * other.coefs[index_other];
                    if sign > 0 {
                        res[blade_index - grade_offset_res] += prod;
                    } else {
                        res[blade_index - grade_offset_res] -= prod;
                    }
                }
            }
        }

        KVec::<{ K + K2 }, P, Q, R>::new(res)
    }

    #[inline]
    pub fn antiwedge<const K2: usize>(
        &self,
        other: KVec<K2, P, Q, R>,
    ) -> KVec<{ ((P + Q + R) as i32 - (K + K2) as i32) as usize }, P, Q, R>
    where
        Assert<{ K2 <= P + Q + R }>: IsTrue,
        Assert<{ K + K2 <= P + Q + R }>: IsTrue,
        Assert<{ ((P + Q + R) as i32 - (K + K2) as i32) as usize <= P + Q + R }>: IsTrue,
        [(); 2_usize.pow((P + Q + R) as u32)]:,
        [(); P + Q + R + 1]:,
        [(); binomial(P + Q + R, K2)]:,
        [(); binomial(P + Q + R, ((P + Q + R) as i32 - (K + K2) as i32) as usize)]:,
    {
        let grade_offset_res: usize = Clif::<P, Q, R>::GRADE_OFFSETS[P + Q + R - K - K2];
        let grade_offset_self: usize = Clif::<P, Q, R>::GRADE_OFFSETS[K];
        let grade_offset_other: usize = Clif::<P, Q, R>::GRADE_OFFSETS[K2];

        let mut res = [0.0; binomial(P + Q + R, ((P + Q + R) as i32 - (K + K2) as i32) as usize)];

        for index_self in 0..binomial(P + Q + R, K) {
            for index_other in 0..binomial(P + Q + R, K2) {
                if let Some((sign, blade_index)) = Clif::<P, Q, R>::ANTIWEDGE_INDEX_TABLE
                    [index_self + grade_offset_self][index_other + grade_offset_other]
                {
                    let prod = self.coefs[index_self] * other.coefs[index_other];
                    if sign > 0 {
                        res[blade_index - grade_offset_res] += prod;
                    } else {
                        res[blade_index - grade_offset_res] -= prod;
                    }
                }
            }
        }

        KVec::<{ ((P + Q + R) as i32 - (K + K2) as i32) as usize }, P, Q, R>::new(res)
    }

    #[inline]
    pub fn lerp(self, other: Self, t: f32) -> Self {
        let mut res = [0.0; binomial(P + Q + R, K)];
        for index in 0..binomial(P + Q + R, K) {
            res[index] = (1.0 - t) * self.coefs[index] + t * other.coefs[index];
        }
        Self::new(res)
    }

    #[inline]
    pub fn norm_squared(&self) -> f32
    where
        [(); 2_usize.pow((P + Q + R) as u32)]:,
        [(); P + Q + R + 1]:,
    {
        self.dot(self.reverse())
    }

    #[inline]
    pub fn norm(&self) -> f32
    where
        [(); 2_usize.pow((P + Q + R) as u32)]:,
        [(); P + Q + R + 1]:,
    {
        self.norm_squared().sqrt()
    }

    #[inline]
    pub fn normalize(self) -> Self
    where
        [(); 2_usize.pow((P + Q + R) as u32)]:,
        [(); P + Q + R + 1]:,
    {
        let l = self.norm();
        if l < 1.0e-9 {
            return Self::new([0.0; binomial(P + Q + R, K)]);
        };
        self / l
    }

    #[inline]
    pub fn unit_squared(&self) -> f32
    where
        [(); 2_usize.pow((P + Q + R) as u32)]:,
        [(); P + Q + R + 1]:,
    {
        self.antidot(self.antireverse())
    }

    #[inline]
    pub fn unit(&self) -> f32
    where
        [(); 2_usize.pow((P + Q + R) as u32)]:,
        [(); P + Q + R + 1]:,
    {
        self.unit_squared().sqrt()
    }

    #[inline]
    pub fn unitize(self) -> Self
    where
        [(); 2_usize.pow((P + Q + R) as u32)]:,
        [(); P + Q + R + 1]:,
    {
        let u = self.unit();
        if u < 1.0e-9 {
            return Self::new([0.0; binomial(P + Q + R, K)]);
        };
        self / u
    }

    #[inline]
    fn reversion_core(&self, signs: &[i8; 2_usize.pow((P + Q + R) as u32)]) -> Self
    where
        [(); 2_usize.pow((P + Q + R) as u32)]:,
        [(); P + Q + R + 1]:,
    {
        let grade_offset: usize = Clif::<P, Q, R>::GRADE_OFFSETS[K];

        let mut res = self.coefs.clone();

        for index in 0..binomial(P + Q + R, K) {
            if signs[index + grade_offset] == -1 {
                res[index] = -res[index];
            }
        }
        Self::new(res)
    }

    #[inline]
    pub fn reverse(&self) -> Self
    where
        [(); 2_usize.pow((P + Q + R) as u32)]:,
        [(); P + Q + R + 1]:,
    {
        self.reversion_core(&Clif::<P, Q, R>::REVERSION_SIGNS)
    }

    #[inline]
    pub fn antireverse(&self) -> Self
    where
        [(); 2_usize.pow((P + Q + R) as u32)]:,
        [(); P + Q + R + 1]:,
    {
        self.reversion_core(&Clif::<P, Q, R>::ANTIREVERSION_SIGNS)
    }

    #[inline]
    fn dualization_core(
        &self,
        signs: &[i8; 2_usize.pow((P + Q + R) as u32)],
    ) -> KVec<{ P + Q + R - K }, P, Q, R>
    where
        [(); 2_usize.pow((P + Q + R) as u32)]:,
        [(); P + Q + R + 1]:,
        [(); binomial(P + Q + R, P + Q + R - K)]:,
        Assert<{ P + Q + R - K <= P + Q + R }>: IsTrue,
    {
        let grade_offset_self: usize = Clif::<P, Q, R>::GRADE_OFFSETS[K];
        let grade_offset_res: usize = Clif::<P, Q, R>::GRADE_OFFSETS[P + Q + R - K];

        let mut res = [0.0; binomial(P + Q + R, P + Q + R - K)];

        for index in 0..binomial(P + Q + R, K) {
            let dual_coef = self.coefs
                [Clif::<P, Q, R>::DUAL_INDICES[index + grade_offset_res] - grade_offset_self];
            if signs[index + grade_offset_res] == 1 {
                res[index] = dual_coef;
            } else {
                res[index] = -dual_coef;
            }
        }
        KVec::<{ P + Q + R - K }, P, Q, R>::new(res)
    }

    #[inline]
    pub fn left_complement(self) -> KVec<{ P + Q + R - K }, P, Q, R>
    where
        [(); 2_usize.pow((P + Q + R) as u32)]:,
        [(); P + Q + R + 1]:,
        [(); binomial(P + Q + R, P + Q + R - K)]:,
        Assert<{ P + Q + R - K <= P + Q + R }>: IsTrue,
    {
        self.dualization_core(&Clif::<P, Q, R>::LEFT_COMPLEMENT_SIGNS)
    }

    #[inline]
    pub fn right_complement(self) -> KVec<{ P + Q + R - K }, P, Q, R>
    where
        [(); 2_usize.pow((P + Q + R) as u32)]:,
        [(); P + Q + R + 1]:,
        [(); binomial(P + Q + R, P + Q + R - K)]:,
        Assert<{ P + Q + R - K <= P + Q + R }>: IsTrue,
    {
        self.dualization_core(&Clif::<P, Q, R>::RIGHT_COMPLEMENT_SIGNS)
    }

    #[inline]
    pub fn to_clif(self) -> Clif<P, Q, R>
    where
        [(); 2_usize.pow((P + Q + R) as u32)]:,
        [(); P + Q + R + 1]:,
    {
        let grade_offset: usize = Clif::<P, Q, R>::GRADE_OFFSETS[K];
        let mut clif = Clif::zero();

        for index in 0..binomial(P + Q + R, K) {
            clif.coefs[index + grade_offset] = self.coefs[index];
        }

        clif
    }

    #[inline]
    pub fn is_close(self, other: Self, eps: f32) -> bool {
        (self - other).coefs.into_iter().all(|val| val.abs() < eps)
    }

    #[inline]
    pub fn signum(self) -> Self {
        Self::new(self.coefs.map(|val| val.signum()))
    }
}

macro_rules! impl_operator_for_kvec {
    ($optrait:ident, $opfname:ident) => {
        impl<const K: usize, const P: usize, const Q: usize, const R: usize> $optrait
            for KVec<K, P, Q, R>
        where
            [(); binomial(P + Q + R, K)]:,
            Assert<{ K <= P + Q + R }>: IsTrue,
        {
            type Output = Self;

            #[inline]
            fn $opfname(self, rhs: Self) -> Self {
                let mut res = Self::zero();
                for index in 0..binomial(P + Q + R, K) {
                    res.coefs[index] = self.coefs[index].$opfname(rhs.coefs[index]);
                }
                res
            }
        }

        impl<const K: usize, const P: usize, const Q: usize, const R: usize> $optrait<f32>
            for KVec<K, P, Q, R>
        where
            [(); binomial(P + Q + R, K)]:,
            Assert<{ K <= P + Q + R }>: IsTrue,
        {
            type Output = Self;

            #[inline]
            fn $opfname(self, rhs: f32) -> Self {
                Self::new(self.coefs.map(|val| val.$opfname(rhs)))
            }
        }
    };
}

macro_rules! impl_assign_operator_for_kvec {
    ($optrait:ident, $opfname:ident) => {
        impl<const K: usize, const P: usize, const Q: usize, const R: usize> $optrait
            for KVec<K, P, Q, R>
        where
            [(); binomial(P + Q + R, K)]:,
            Assert<{ K <= P + Q + R }>: IsTrue,
        {
            #[inline]
            fn $opfname(&mut self, rhs: Self) {
                for index in 0..binomial(P + Q + R, K) {
                    self.coefs[index].$opfname(rhs.coefs[index]);
                }
            }
        }

        impl<const K: usize, const P: usize, const Q: usize, const R: usize> $optrait<f32>
            for KVec<K, P, Q, R>
        where
            [(); binomial(P + Q + R, K)]:,
            Assert<{ K <= P + Q + R }>: IsTrue,
        {
            #[inline]
            fn $opfname(&mut self, rhs: f32) {
                for index in 0..binomial(P + Q + R, K) {
                    self.coefs[index].$opfname(rhs);
                }
            }
        }
    };
}

impl_operator_for_kvec!(Add, add);
impl_operator_for_kvec!(Sub, sub);
impl_operator_for_kvec!(Div, div);
impl_operator_for_kvec!(Mul, mul);
impl_operator_for_kvec!(Rem, rem);

impl_assign_operator_for_kvec!(AddAssign, add_assign);
impl_assign_operator_for_kvec!(SubAssign, sub_assign);
impl_assign_operator_for_kvec!(DivAssign, div_assign);
impl_assign_operator_for_kvec!(MulAssign, mul_assign);
impl_assign_operator_for_kvec!(RemAssign, rem_assign);

impl<const K: usize, const P: usize, const Q: usize, const R: usize> Neg for KVec<K, P, Q, R>
where
    [(); binomial(P + Q + R, K)]:,
    Assert<{ K <= P + Q + R }>: IsTrue,
{
    type Output = Self;

    #[inline]
    fn neg(self) -> Self {
        Self::new(self.coefs.map(|val| -val))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_dot_product() {
        let vec1 = KVec::<1, 3, 0, 0>::new([1.0, 2.0, 3.0]);
        let vec2 = KVec::<1, 3, 0, 0>::new([4.0, 5.0, 6.0]);
        assert!(vec1.dot(vec2) == 1.0 * 4.0 + 2.0 * 5.0 + 3.0 * 6.0);
    }

    #[test]
    fn test_wedge_product() {
        let vec1 = KVec::<1, 3, 0, 0>::new([2.0, 0.0, 0.0]);
        let vec2 = KVec::<1, 3, 0, 0>::new([0.0, 2.0, 0.0]);
        let vec3 = KVec::<1, 3, 0, 0>::new([0.0, 0.0, 2.0]);
        let bivec1 = KVec::<2, 3, 0, 0>::new([0.0, 2.0, 2.0]);
        let bv12 = vec1.wedge(vec2);
        assert!(bv12.coefs == [4.0, 0.0, 0.0]);
        let bv13 = vec1.wedge(vec3);
        assert!(bv13.coefs == [0.0, 4.0, 0.0]);
        let bv32 = vec3.wedge(vec2);
        assert!(bv32.coefs == [0.0, 0.0, -4.0]);
        let a32 = vec1.antiwedge(bivec1);
        dbg!(a32.coefs);
    }

    #[test]
    fn test_complements() {
        let vec1 = KVec::<1, 3, 0, 1>::new([1.0, 2.0, 3.0, 4.0]);
        let vec2 = KVec::<2, 3, 0, 1>::new([5.0, 6.0, 7.0, 8.0, 9.0, 10.0]);
        let vec1_complement = vec1.left_complement();
        assert!(vec1_complement.coefs == [4.0, -3.0, 2.0, -1.0]);
        let vec2_complement = vec2.left_complement();
        assert!(vec2_complement.coefs == [9.0, 10.0, -8.0, -7.0, 5.0, 6.0]);
        let vec3_complement = KVec::<1, 3, 0, 0>::new([1.0, 2.0, 3.0]).left_complement();
        assert!(vec3_complement.coefs == [3.0, -2.0, 1.0]);
    }

    #[test]
    fn test_ops() {
        let vec1 = KVec::<1, 3, 0, 0>::new([1.0, 2.0, 3.0]);
        let vec2 = KVec::<1, 3, 0, 0>::new([4.0, 5.0, 6.0]);
        assert!((vec1 + vec2).coefs == [1.0 + 4.0, 2.0 + 5.0, 3.0 + 6.0]);
        assert!((vec1 * vec2).coefs == [1.0 * 4.0, 2.0 * 5.0, 3.0 * 6.0]);
        assert!((vec1 - vec2).coefs == [1.0 - 4.0, 2.0 - 5.0, 3.0 - 6.0]);
        assert!((vec1 / vec2).coefs == [1.0 / 4.0, 2.0 / 5.0, 3.0 / 6.0]);
        assert!((-vec1).coefs == [-1.0, -2.0, -3.0]);
    }
}
