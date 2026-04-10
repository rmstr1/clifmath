use super::clif::{CayleyTable, Clif, IndexTable};
use super::combinatorics::binomial;
use super::util::{Assert, IsTrue};
use crate::clif_even::ClifEven;
use num_traits::{NumAssignRef, NumRef, Pow, Signed};
#[cfg(feature = "serde")]
use serde::{Deserialize, Deserializer, Serialize, Serializer, de};
use std::convert::From;
use std::ops::{
    Add, AddAssign, Div, DivAssign, Mul, MulAssign, Neg, Rem, RemAssign, Sub, SubAssign,
};

type KBladeCoefs<F, const N: usize, const K: usize> = [F; binomial(N, K)];

#[derive(Copy, Clone, Debug, Hash, PartialEq, Eq, Ord, PartialOrd)]
pub struct KVec<F, const K: usize, const P: usize, const Q: usize, const R: usize>
where
    [(); binomial(P + Q + R, K)]:,
{
    pub coefs: KBladeCoefs<F, { P + Q + R }, K>,
}

impl<F, const K: usize, const P: usize, const Q: usize, const R: usize> KVec<F, K, P, Q, R>
where
    //Assert<{ K <= P + Q + R }>: IsTrue, // TODO: reintroduce this assertion at some point
    [(); binomial(P + Q + R, K)]:,
    [(); 2_usize.pow((P + Q + R) as u32)]:,
    [(); P + Q + R + 1]:,
    F: Clone + NumRef + NumAssignRef + Signed,
{
    // OFFSET of this grade's coefs in Clif coefs; e.g. GRADE_OFFSETS[0] == 0, GRADE_OFFSETS[1] == 1, GRADE_OFFSETS[2] == 1 + N, ...
    const GRADE_OFFSET: usize = Clif::<F, P, Q, R>::GRADE_OFFSETS[K];

    #[inline]
    pub const fn new(coefs: KBladeCoefs<F, { P + Q + R }, K>) -> Self {
        Self { coefs }
    }

    #[inline]
    pub fn splat(value: F) -> Self {
        Self::new(core::array::from_fn(|_| value.clone()))
    }

    #[inline]
    pub fn zero() -> Self {
        Self::new(core::array::from_fn(|_| F::zero()))
    }

    #[inline]
    pub fn one() -> Self {
        Self::new(core::array::from_fn(|_| F::one()))
    }

    pub fn convert_from<FFrom>(from: KVec<FFrom, K, P, Q, R>) -> Self
    where
        F: From<FFrom>,
    {
        Self::new(from.coefs.map(|coef| coef.into()))
    }

    pub fn convert_into<FInto>(self) -> KVec<FInto, K, P, Q, R>
    where
        FInto: Clone + NumRef + NumAssignRef + Signed + From<F>,
    {
        KVec::convert_from(self)
    }

    #[inline]
    fn index_table_product_core<const K2: usize, const RES_K: usize>(
        &self,
        other: KVec<F, K2, P, Q, R>,
        table: IndexTable<{ P + Q + R }>,
    ) -> KVec<F, RES_K, P, Q, R>
    where
        [(); binomial(P + Q + R, K2)]:,
        [(); binomial(P + Q + R, RES_K)]:,
    {
        let grade_offset_other: usize = KVec::<F, K2, P, Q, R>::GRADE_OFFSET;
        let grade_offset_res: usize = KVec::<F, RES_K, P, Q, R>::GRADE_OFFSET;

        let mut res = core::array::from_fn(|_| F::zero());

        for index_self in 0..binomial(P + Q + R, K) {
            for index_other in 0..binomial(P + Q + R, K2) {
                if let Some((sign, blade_index)) =
                    table[index_self + Self::GRADE_OFFSET][index_other + grade_offset_other]
                {
                    let prod = self.coefs[index_self].clone() * &other.coefs[index_other];
                    if sign > 0 {
                        res[blade_index - grade_offset_res] += prod;
                    } else {
                        res[blade_index - grade_offset_res] -= prod;
                    }
                }
            }
        }

        KVec::<F, RES_K, P, Q, R>::new(res)
    }

    #[inline]
    pub fn wedge<const K2: usize>(
        &self,
        other: KVec<F, K2, P, Q, R>,
    ) -> KVec<F, { K + K2 }, P, Q, R>
    where
        [(); binomial(P + Q + R, K2)]:,
        [(); binomial(P + Q + R, K + K2)]:,
    {
        self.index_table_product_core(other, Clif::<F, P, Q, R>::WEDGE_INDEX_TABLE)
    }

    // grade of result: antigrade of input == antigrade of outputs => grade = N - ((N - K) + (N - K2)) = K + K2 - N
    #[inline]
    pub fn antiwedge<const K2: usize>(
        &self,
        other: KVec<F, K2, P, Q, R>,
    ) -> KVec<F, { (K + K2) - (P + Q + R) }, P, Q, R>
    where
        [(); binomial(P + Q + R, K2)]:,
        [(); binomial(P + Q + R, (K + K2) - (P + Q + R))]:,
    {
        self.index_table_product_core(other, Clif::<F, P, Q, R>::ANTIWEDGE_INDEX_TABLE)
    }

    // TODO: Generalized inner product:
    // if a, b are k-vectors, then
    // a.dot(b) = a.gprod(b).grade_project((grade_a - grade_b).abs())
    #[inline]
    fn inner_product_core(&self, other: Self, table: &CayleyTable<{ P + Q + R }>) -> F {
        let mut sum = F::zero();
        for index in 0..binomial(P + Q + R, K) {
            if let Some((sign, _)) = table[index + Self::GRADE_OFFSET][index + Self::GRADE_OFFSET] {
                let prod = self.coefs[index].clone() * &other.coefs[index];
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
    pub fn dot(&self, other: Self) -> F {
        self.inner_product_core(other, &Clif::<F, P, Q, R>::GPROD_CAYLEY_TABLE)
    }

    #[inline]
    pub fn antidot(&self, other: Self) -> F {
        self.inner_product_core(other, &Clif::<F, P, Q, R>::ANTIGPROD_CAYLEY_TABLE)
    }

    #[inline]
    pub fn norm_squared(&self) -> F {
        self.dot(self.reverse())
    }

    // aka bulk norm
    #[inline]
    pub fn norm(&self) -> F
    where
        F: num_traits::Float,
    {
        self.norm_squared().sqrt()
    }

    // bulk normalize
    #[inline]
    pub fn normalize(self) -> Self
    where
        F: num_traits::Float,
    {
        let l = self.norm();
        if l < F::from(1.0e-9).unwrap() {
            return Self::new(core::array::from_fn(|_| F::zero()));
        };
        self / l
    }

    #[inline]
    pub fn unit_squared(&self) -> F {
        self.antidot(self.antireverse())
    }

    // aka weight norm
    #[inline]
    pub fn unit(&self) -> F
    where
        F: num_traits::Float,
    {
        self.unit_squared().sqrt()
    }

    // weight normalize
    #[inline]
    pub fn unitize(self) -> Self
    where
        F: num_traits::Float,
    {
        let u = self.unit();
        if u < F::from(1.0e-9).unwrap() {
            return Self::new(core::array::from_fn(|_| F::zero()));
        };
        self / u
    }

    #[inline]
    fn reversion_core(&self, signs: &[i8; 2_usize.pow((P + Q + R) as u32)]) -> Self {
        let mut res = self.coefs.clone();

        for index in 0..binomial(P + Q + R, K) {
            if signs[index + Self::GRADE_OFFSET] == -1 {
                res[index] = -res[index].clone();
            }
        }
        Self::new(res)
    }

    #[inline]
    pub fn reverse(&self) -> Self {
        self.reversion_core(&Clif::<F, P, Q, R>::REVERSION_SIGNS)
    }

    #[inline]
    pub fn antireverse(&self) -> Self {
        self.reversion_core(&Clif::<F, P, Q, R>::ANTIREVERSION_SIGNS)
    }

    #[inline]
    fn dualization_core(
        &self,
        signs: &[i8; 2_usize.pow((P + Q + R) as u32)],
    ) -> KVec<F, { P + Q + R - K }, P, Q, R>
    where
        [(); binomial(P + Q + R, P + Q + R - K)]:,
    {
        let grade_offset_res: usize = KVec::<F, { P + Q + R - K }, P, Q, R>::GRADE_OFFSET;

        let mut res = core::array::from_fn(|_| F::zero());

        for index in 0..binomial(P + Q + R, K) {
            let dual_coef = self.coefs
                [Clif::<F, P, Q, R>::DUAL_INDICES[index + grade_offset_res] - Self::GRADE_OFFSET]
                .clone();
            if signs[index + grade_offset_res] == 1 {
                res[index] = dual_coef;
            } else {
                res[index] = -dual_coef;
            }
        }
        KVec::<F, { P + Q + R - K }, P, Q, R>::new(res)
    }

    #[inline]
    pub fn left_complement(self) -> KVec<F, { P + Q + R - K }, P, Q, R>
    where
        [(); binomial(P + Q + R, P + Q + R - K)]:,
    {
        self.dualization_core(&Clif::<F, P, Q, R>::LEFT_COMPLEMENT_SIGNS)
    }

    #[inline]
    pub fn right_complement(self) -> KVec<F, { P + Q + R - K }, P, Q, R>
    where
        [(); binomial(P + Q + R, P + Q + R - K)]:,
    {
        self.dualization_core(&Clif::<F, P, Q, R>::RIGHT_COMPLEMENT_SIGNS)
    }

    #[inline]
    pub fn bulk(&self) -> Self {
        let mut res = core::array::from_fn(|_| F::zero());
        for index in 0..binomial(P + Q + R, K) {
            if Clif::<F, P, Q, R>::BULK_MASK[index + Self::GRADE_OFFSET] {
                res[index] = self.coefs[index].clone()
            }
        }
        Self::new(res)
    }

    #[inline]
    pub fn weight(&self) -> Self {
        let mut res = core::array::from_fn(|_| F::zero());
        for index in 0..binomial(P + Q + R, K) {
            if Clif::<F, P, Q, R>::WEIGHT_MASK[index + Self::GRADE_OFFSET] {
                res[index] = self.coefs[index].clone()
            }
        }
        Self::new(res)
    }

    #[inline]
    pub fn to_clif(&self) -> Clif<F, P, Q, R> {
        let mut clif = Clif::zero();

        for index in 0..binomial(P + Q + R, K) {
            clif.coefs[index + Self::GRADE_OFFSET] = self.coefs[index].clone();
        }

        clif
    }

    #[inline]
    pub fn lerp(&self, other: &Self, t: F) -> Self
    where
        F: num_traits::Float,
    {
        self.clone() * (F::one() - t) + other.clone() * t
    }

    #[inline]
    pub fn is_close(self, other: Self, eps: F) -> bool
    where
        F: num_traits::Signed + std::cmp::PartialOrd,
    {
        (self - other).coefs.into_iter().all(|val| val.abs() < eps)
    }

    #[inline]
    pub fn signum(self) -> Self
    where
        F: num_traits::Signed,
    {
        Self::new(self.coefs.map(|val| val.signum()))
    }

    #[inline]
    pub fn pow(self, exponent: F) -> Self
    where
        F: num_traits::Signed + Pow<F, Output = F>,
    {
        Self::new(self.coefs.map(|val| val.pow(exponent.clone())))
    }

    /// gprod of two even blades is part of the even subalgebra
    #[inline]
    pub fn gprod_even<const K2: usize>(&self, other: KVec<F, K2, P, Q, R>) -> ClifEven<F, P, Q, R>
    where
        [(); binomial(P + Q + R, K2)]:,
        [(); 2_usize.pow((P + Q + R) as u32)]:,
        [(); 2_usize.pow((P + Q + R - 1) as u32)]:,
        [(); P + Q + R + 1]:,
        Assert<{ (K % 2) == 0 }>: IsTrue,
        Assert<{ (K2 % 2) == 0 }>: IsTrue,
    {
        let grade_offset_other: usize = KVec::<F, K2, P, Q, R>::GRADE_OFFSET;

        let mut res = core::array::from_fn(|_| F::zero());

        for index_self in 0..binomial(P + Q + R, K) {
            for index_other in 0..binomial(P + Q + R, K2) {
                if let Some((sign, blade_index)) = Clif::<F, P, Q, R>::GPROD_INDEX_TABLE
                    [index_self + Self::GRADE_OFFSET][index_other + grade_offset_other]
                {
                    let res_index = ClifEven::<F, P, Q, R>::REVERSE_INDEX_MAPPING[blade_index];
                    let prod = self.coefs[index_self].clone() * &other.coefs[index_other];
                    if sign > 0 {
                        res[res_index] += prod;
                    } else {
                        res[res_index] -= prod;
                    }
                }
            }
        }

        ClifEven::new(res)
    }

    #[inline]
    pub fn antigprod_even<const K2: usize>(
        &self,
        other: KVec<F, K2, P, Q, R>,
    ) -> ClifEven<F, P, Q, R>
    where
        [(); binomial(P + Q + R, K2)]:,
        [(); 2_usize.pow((P + Q + R) as u32)]:,
        [(); 2_usize.pow((P + Q + R - 1) as u32)]:,
        [(); P + Q + R + 1]:,
        Assert<{ (K % 2) == 0 }>: IsTrue,
        Assert<{ (K2 % 2) == 0 }>: IsTrue,
        Assert<{ (P + Q + R) % 2 == 0 }>: IsTrue, // res is a even clif only if dimension of the underlying vector space is even.
    {
        let grade_offset_other: usize = KVec::<F, K2, P, Q, R>::GRADE_OFFSET;

        let mut res = core::array::from_fn(|_| F::zero());

        for index_self in 0..binomial(P + Q + R, K) {
            for index_other in 0..binomial(P + Q + R, K2) {
                if let Some((sign, blade_index)) = Clif::<F, P, Q, R>::ANTIGPROD_INDEX_TABLE
                    [index_self + Self::GRADE_OFFSET][index_other + grade_offset_other]
                {
                    let res_index = ClifEven::<F, P, Q, R>::REVERSE_INDEX_MAPPING[blade_index];
                    let prod = self.coefs[index_self].clone() * &other.coefs[index_other];
                    if sign > 0 {
                        res[res_index] += prod;
                    } else {
                        res[res_index] -= prod;
                    }
                }
            }
        }

        ClifEven::new(res)
    }
}

macro_rules! impl_elementwise_op_for_kvec {
    ($optrait:ident, $opfname:ident) => {
        impl<F, const K: usize, const P: usize, const Q: usize, const R: usize> $optrait<F>
            for KVec<F, K, P, Q, R>
        where
            [(); 2_usize.pow((P + Q + R) as u32)]:,
            [(); P + Q + R + 1]:,
            [(); binomial(P + Q + R, K)]:,
            F: Clone + NumRef + NumAssignRef + Signed,
        {
            type Output = Self;

            #[inline]
            fn $opfname(self, rhs: F) -> Self {
                Self::new(self.coefs.map(|val| val.$opfname(&rhs)))
            }
        }

        impl<F, const K: usize, const P: usize, const Q: usize, const R: usize> $optrait<&F>
            for KVec<F, K, P, Q, R>
        where
            [(); 2_usize.pow((P + Q + R) as u32)]:,
            [(); P + Q + R + 1]:,
            [(); binomial(P + Q + R, K)]:,
            F: Clone + NumRef + NumAssignRef + Signed,
        {
            type Output = Self;

            #[inline]
            fn $opfname(self, rhs: &F) -> Self {
                Self::new(self.coefs.map(|val| val.$opfname(rhs)))
            }
        }
    };
}

macro_rules! impl_op_for_kvec {
    ($optrait:ident, $opfname:ident, $rhs:ty) => {
        impl<F, const K: usize, const P: usize, const Q: usize, const R: usize> $optrait<$rhs>
            for KVec<F, K, P, Q, R>
        where
            [(); binomial(P + Q + R, K)]:,
            F: Clone + NumRef + NumAssignRef + Signed,
        {
            type Output = Self;

            #[inline]
            fn $opfname(mut self, rhs: $rhs) -> Self {
                for index in 0..binomial(P + Q + R, K) {
                    self.coefs[index] = self.coefs[index].clone().$opfname(&rhs.coefs[index]);
                }
                self
            }
        }
    };

    ($optrait:ident, $opfname:ident) => {
        impl_op_for_kvec!($optrait, $opfname, Self);
        impl_op_for_kvec!($optrait, $opfname, &Self);
    };
}

macro_rules! impl_assign_op_for_kvec {
    ($optrait:ident, $opfname:ident, $rhs:ty) => {
        // KVec (op) KVec
        impl<F, const K: usize, const P: usize, const Q: usize, const R: usize> $optrait<$rhs>
            for KVec<F, K, P, Q, R>
        where
            [(); binomial(P + Q + R, K)]:,
            F: Clone + NumRef + NumAssignRef + Signed,
        {
            #[inline]
            fn $opfname(&mut self, rhs: $rhs) {
                for index in 0..binomial(P + Q + R, K) {
                    self.coefs[index].$opfname(&rhs.coefs[index]);
                }
            }
        }
    };

    ($optrait:ident, $opfname:ident) => {
        impl_assign_op_for_kvec!($optrait, $opfname, Self);
        impl_assign_op_for_kvec!($optrait, $opfname, &Self);
    };
}

macro_rules! impl_elementwise_assign_op_for_kvec {
    ($optrait:ident, $opfname:ident) => {
        // KVec (op) KVec
        impl<F, const K: usize, const P: usize, const Q: usize, const R: usize> $optrait<F>
            for KVec<F, K, P, Q, R>
        where
            [(); binomial(P + Q + R, K)]:,
            F: Clone + NumRef + NumAssignRef + Signed,
        {
            #[inline]
            fn $opfname(&mut self, rhs: F) {
                for index in 0..binomial(P + Q + R, K) {
                    self.coefs[index].$opfname(&rhs);
                }
            }
        }

        impl<F, const K: usize, const P: usize, const Q: usize, const R: usize> $optrait<&F>
            for KVec<F, K, P, Q, R>
        where
            [(); binomial(P + Q + R, K)]:,
            F: Clone + NumRef + NumAssignRef + Signed,
        {
            #[inline]
            fn $opfname(&mut self, rhs: &F) {
                for index in 0..binomial(P + Q + R, K) {
                    self.coefs[index].$opfname(rhs);
                }
            }
        }
    };
}

impl_op_for_kvec!(Add, add);
impl_op_for_kvec!(Sub, sub);
impl_op_for_kvec!(Div, div);
impl_op_for_kvec!(Mul, mul);
impl_op_for_kvec!(Rem, rem);

impl_elementwise_op_for_kvec!(Add, add);
impl_elementwise_op_for_kvec!(Sub, sub);
impl_elementwise_op_for_kvec!(Div, div);
impl_elementwise_op_for_kvec!(Mul, mul);
impl_elementwise_op_for_kvec!(Rem, rem);

impl_assign_op_for_kvec!(AddAssign, add_assign);
impl_assign_op_for_kvec!(SubAssign, sub_assign);
impl_assign_op_for_kvec!(DivAssign, div_assign);
impl_assign_op_for_kvec!(MulAssign, mul_assign);
impl_assign_op_for_kvec!(RemAssign, rem_assign);

impl_elementwise_assign_op_for_kvec!(AddAssign, add_assign);
impl_elementwise_assign_op_for_kvec!(SubAssign, sub_assign);
impl_elementwise_assign_op_for_kvec!(DivAssign, div_assign);
impl_elementwise_assign_op_for_kvec!(MulAssign, mul_assign);
impl_elementwise_assign_op_for_kvec!(RemAssign, rem_assign);

impl<F, const K: usize, const P: usize, const Q: usize, const R: usize> Neg for KVec<F, K, P, Q, R>
where
    [(); binomial(P + Q + R, K)]:,
    F: Clone + NumRef + NumAssignRef + Signed,
{
    type Output = Self;

    #[inline]
    fn neg(self) -> Self {
        Self {
            coefs: self.coefs.map(|val| -val),
        }
    }
}

#[cfg(feature = "serde")]
impl<F, const K: usize, const P: usize, const Q: usize, const R: usize> Serialize
    for KVec<F, K, P, Q, R>
where
    [(); binomial(P + Q + R, K)]:,
    F: Serialize,
{
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        self.coefs.as_slice().serialize(serializer)
    }
}

#[cfg(feature = "serde")]
impl<'de, F, const K: usize, const P: usize, const Q: usize, const R: usize> Deserialize<'de>
    for KVec<F, K, P, Q, R>
where
    [(); binomial(P + Q + R, K)]:,
    F: Deserialize<'de>,
{
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: Deserializer<'de>,
    {
        let v = Vec::deserialize(deserializer)?; // TODO: slice deserialize??
        let coefs = v
            .try_into()
            .map_err(|_| de::Error::custom("Failed to convert slice to coefs array."))?;
        Ok(Self { coefs })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[cfg(feature = "serde")]
    use serde_json;

    #[test]
    fn test_dot_product() {
        let vec1 = KVec::<f32, 1, 3, 0, 0>::new([1.0, 2.0, 3.0]);
        let vec2 = KVec::<f32, 1, 3, 0, 0>::new([4.0, 5.0, 6.0]);
        assert!(vec1.dot(vec2) == 1.0 * 4.0 + 2.0 * 5.0 + 3.0 * 6.0);
    }

    #[test]
    fn test_wedge_product() {
        let vec1 = KVec::<f32, 1, 3, 0, 0>::new([2.0, 0.0, 0.0]);
        let vec2 = KVec::<f32, 1, 3, 0, 0>::new([0.0, 2.0, 0.0]);
        let vec3 = KVec::<f32, 1, 3, 0, 0>::new([0.0, 0.0, 2.0]);
        let bv12 = vec1.wedge(vec2);
        assert!(bv12.coefs == [2.0 * 2.0, 0.0, 0.0]);
        let bv13 = vec1.wedge(vec3);
        assert!(bv13.coefs == [0.0, 2.0 * 2.0, 0.0]);
        let bv32 = vec3.wedge(vec2);
        assert!(bv32.coefs == [0.0, 0.0, -2.0 * 2.0]);
    }

    #[test]
    fn test_antiwedge_product() {
        let vec1 = KVec::<f32, 1, 3, 0, 0>::new([2.0, 0.0, 0.0]);
        let vec2 = KVec::<f32, 1, 3, 0, 0>::new([0.0, 2.0, 0.0]);
        let bivec1 = KVec::<f32, 2, 3, 0, 0>::new([0.0, 2.0, 2.0]);
        let bv12 = vec1.wedge(vec2);

        let a32 = vec1.antiwedge(bivec1);
        assert!(a32.coefs == [2.0 * 2.0]);

        let a112 = bv12.antiwedge(bivec1);
        dbg!(a112);
        assert!(a112.coefs == [2.0 * 2.0 * 2.0, 2.0 * 2.0 * 2.0, 0.0]);
    }

    #[test]
    fn test_norm_unit_product() {
        let vec1 = KVec::<f32, 1, 3, 0, 1>::new([1.0, 2.0, 3.0, 4.0]);
        assert!(vec1.unit() == 4.0);
        assert!((vec1.norm() - 14.0_f32.sqrt()).abs() < f32::EPSILON);
    }

    #[test]
    fn test_complements() {
        let vec = KVec::<f32, 1, 3, 0, 1>::new([1.0, 2.0, 3.0, 4.0]);
        let bv = KVec::<f32, 2, 3, 0, 1>::new([5.0, 6.0, 7.0, 8.0, 9.0, 10.0]);

        let vec_complement = vec.left_complement();
        assert!(vec_complement.coefs == [4.0, -3.0, 2.0, -1.0]);
        let bv_complement = bv.left_complement();
        assert!(bv_complement.coefs == [9.0, 10.0, -8.0, -7.0, 5.0, 6.0]);

        let vec3_complement = KVec::<f32, 1, 3, 0, 0>::new([1.0, 2.0, 3.0]).left_complement();
        assert!(vec3_complement.coefs == [3.0, -2.0, 1.0]);
    }

    #[test]
    fn test_ops() {
        let vec1 = KVec::<f32, 1, 3, 0, 0>::new([1.0, 2.0, 3.0]);
        let vec2 = KVec::<f32, 1, 3, 0, 0>::new([4.0, 5.0, 6.0]);
        assert!((vec1 + vec2).coefs == [1.0 + 4.0, 2.0 + 5.0, 3.0 + 6.0]);
        assert!((vec1 * vec2).coefs == [1.0 * 4.0, 2.0 * 5.0, 3.0 * 6.0]);
        assert!((vec1 - vec2).coefs == [1.0 - 4.0, 2.0 - 5.0, 3.0 - 6.0]);
        assert!((vec1 / vec2).coefs == [1.0 / 4.0, 2.0 / 5.0, 3.0 / 6.0]);
        assert!((-vec1).coefs == [-1.0, -2.0, -3.0]);
    }

    #[test]
    fn test_motor_from_lines_antigprod() {
        let a = KVec::<f32, 1, 3, 0, 1>::new([0.0, 0.0, 0.0, 1.0]);
        let b = KVec::<f32, 1, 3, 0, 1>::new([0.0, 1.0, 0.0, 1.0]);
        let c = KVec::<f32, 1, 3, 0, 1>::new([-1.0, 0.0, 1.0, 1.0]);
        let d = KVec::<f32, 1, 3, 0, 1>::new([0.0, 0.0, 1.0, 1.0]);

        let v = KVec::<f32, 1, 3, 0, 1>::new([1.0, 1.0, 0.0, 1.0]);

        let line_a = a.wedge(b);
        let line_b = c.wedge(d);

        let motor = line_a.antigprod_even(line_b.antireverse()).unitize();

        dbg!(&motor);
        let tt = v.transform_by_unitized(&motor);

        let gt = motor.transform_kvec(v);

        assert!(gt.is_close(tt, 0.001));
    }

    #[test]
    fn test_bulk_and_weight_for_1vec() {
        let a = KVec::<f32, 1, 3, 0, 1>::new([1.0, 1.0, 1.0, 1.0]);
        assert_eq!(a.bulk(), KVec::<f32, 1, 3, 0, 1>::new([1.0, 1.0, 1.0, 0.0]));
        assert_eq!(
            a.weight(),
            KVec::<f32, 1, 3, 0, 1>::new([0.0, 0.0, 0.0, 1.0])
        );
    }

    #[cfg(feature = "serde")]
    #[test]
    fn test_serialize() {
        let a = KVec::<f32, 1, 3, 0, 1>::new([1.0, 2.0, 3.0, 4.0]);
        assert!(serde_json::to_string(&a).is_ok())
    }

    #[cfg(feature = "serde")]
    #[test]
    fn test_serialize_roundtip() {
        let a = KVec::<i32, 1, 3, 0, 1>::new([1, 2, 3, 4]);
        let a_serialized = serde_json::to_string(&a).unwrap();
        let a_roundtrip: KVec<i32, 1, 3, 0, 1> = serde_json::from_str(&a_serialized).unwrap();
        assert!(a == a_roundtrip)
    }
}
