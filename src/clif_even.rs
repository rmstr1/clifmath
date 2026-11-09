use super::blade_encoding::BladeEncoding;
use super::clif::{Blades, CayleyTable, Clif, Coefs};
use super::util::{Assert, IsTrue};
use super::{IS_EVEN, SUB_1, SUM_DIMS, TWO_POW_N};
use num_traits::{NumAssignRef, NumRef, Signed};
#[cfg(feature = "serde")]
use serde::{Deserialize, Deserializer, Serialize, Serializer, de};
use std::ops::{Add, Div, Mul, Sub};

pub type IndexMapping<const N: usize> = [usize; N];

pub type EvenBlades<const N: usize> = [BladeEncoding<N>; TWO_POW_N::<{ SUB_1::<N> }>];

pub type EvenCayleyTable<const N: usize> =
    [[Option<(i8, BladeEncoding<N>)>; TWO_POW_N::<{ SUB_1::<N> }>]; TWO_POW_N::<{ SUB_1::<N> }>];

pub type EvenIndexTable<const N: usize> =
    [[Option<(i8, usize)>; TWO_POW_N::<{ SUB_1::<N> }>]; TWO_POW_N::<{ SUB_1::<N> }>];

/// Even subalgebra of the clifford algebra with signature SUM_DIMS::<P, Q, R>
#[derive(Copy, Clone, Debug, Hash, PartialEq, Eq, Ord, PartialOrd)]
pub struct ClifEven<F, const P: usize, const Q: usize, const R: usize> {
    pub coefs: Coefs<F, { SUB_1::<{ SUM_DIMS::<P, Q, R> }> }>,
}

impl<F, const P: usize, const Q: usize, const R: usize> ClifEven<F, P, Q, R>
where
    F: Clone + NumRef + NumAssignRef + Signed,
{
    /// maps ClifEven coefs index to Clif coefs index
    pub const INDEX_MAPPING: IndexMapping<{ TWO_POW_N::<{ SUB_1::<{ SUM_DIMS::<P, Q, R> }> }> }> =
        even_index_mapping::<{ SUM_DIMS::<P, Q, R> }>(&Clif::<F, P, Q, R>::BLADES);

    /// maps Clif coefs index to ClifEven coefs index
    pub const REVERSE_INDEX_MAPPING: IndexMapping<{ TWO_POW_N::<{ SUM_DIMS::<P, Q, R> }> }> =
        reverse_even_index_mapping::<{ SUM_DIMS::<P, Q, R> }>(&Clif::<F, P, Q, R>::BLADES);

    pub const BLADES: EvenBlades<{ SUM_DIMS::<P, Q, R> }> =
        even_blades::<{ SUM_DIMS::<P, Q, R> }>(&Clif::<F, P, Q, R>::BLADES);

    pub const REVERSION_SIGNS: [i8; TWO_POW_N::<{ SUB_1::<{ SUM_DIMS::<P, Q, R> }> }>] =
        filtered_signs::<{ SUM_DIMS::<P, Q, R> }>(
            &Clif::<F, P, Q, R>::REVERSION_SIGNS,
            &Self::INDEX_MAPPING,
        );

    pub const GPROD_CAYLEY_TABLE: EvenCayleyTable<{ SUM_DIMS::<P, Q, R> }> =
        filtered_cayley_table::<{ SUM_DIMS::<P, Q, R> }>(
            &Clif::<F, P, Q, R>::GPROD_CAYLEY_TABLE,
            &Self::INDEX_MAPPING,
        );

    pub const GPROD_INDEX_TABLE: EvenIndexTable<{ SUM_DIMS::<P, Q, R> }> =
        filtered_index_table::<{ SUM_DIMS::<P, Q, R> }>(
            &Clif::<F, P, Q, R>::GPROD_CAYLEY_TABLE,
            &Self::INDEX_MAPPING,
            &Self::BLADES,
        );

    #[inline]
    pub const fn new(coefs: Coefs<F, { SUB_1::<{ SUM_DIMS::<P, Q, R> }> }>) -> Self {
        Self { coefs }
    }

    #[inline]
    pub fn zero() -> Self {
        Self::new(core::array::from_fn(|_| F::zero()))
    }

    #[inline]
    fn index_table_product_core(
        &self,
        other: &Self,
        index_table: &EvenIndexTable<{ SUM_DIMS::<P, Q, R> }>,
    ) -> Self {
        let mut res = core::array::from_fn(|_| F::zero());
        for index_self in 0..TWO_POW_N::<{ SUB_1::<{ SUM_DIMS::<P, Q, R> }> }> {
            for index_other in 0..TWO_POW_N::<{ SUB_1::<{ SUM_DIMS::<P, Q, R> }> }> {
                if let Some((sign, new_blade_index)) = index_table[index_self][index_other] {
                    let prod = self.coefs[index_self].clone() * &other.coefs[index_other];
                    if sign > 0 {
                        res[new_blade_index] += prod;
                    } else {
                        res[new_blade_index] -= prod;
                    }
                }
            }
        }
        Self::new(res)
    }

    #[inline]
    pub fn gprod(&self, other: &Self) -> Self {
        self.index_table_product_core(other, &Self::GPROD_INDEX_TABLE)
    }

    #[inline]
    fn inner_product_core(
        &self,
        other: &Self,
        table: &EvenCayleyTable<{ SUM_DIMS::<P, Q, R> }>,
    ) -> F {
        let mut res = F::zero();
        for index in 0..TWO_POW_N::<{ SUB_1::<{ SUM_DIMS::<P, Q, R> }> }> {
            if let Some((sign, _)) = table[index][index] {
                let prod = self.coefs[index].clone() * &other.coefs[index];
                if sign > 0 {
                    res += prod;
                } else {
                    res -= prod;
                }
            }
        }
        res
    }

    #[inline]
    pub fn dot(&self, other: &Self) -> F {
        self.inner_product_core(other, &Self::GPROD_CAYLEY_TABLE)
    }

    #[inline]
    fn reversion_core(
        &self,
        signs: &[i8; TWO_POW_N::<{ SUB_1::<{ SUM_DIMS::<P, Q, R> }> }>],
    ) -> Self {
        let mut res = self.coefs.clone();
        for index in 0..TWO_POW_N::<{ SUB_1::<{ SUM_DIMS::<P, Q, R> }> }> {
            if signs[index] == -1 {
                res[index] = -res[index].clone();
            }
        }
        Self::new(res)
    }

    #[inline]
    pub fn reverse(&self) -> Self {
        self.reversion_core(&Self::REVERSION_SIGNS)
    }

    #[inline]
    pub fn norm_squared(&self) -> F {
        self.dot(&self.reverse())
    }

    #[inline]
    pub fn norm(&self) -> F
    where
        F: num_traits::Float,
    {
        self.norm_squared().sqrt()
    }

    #[inline]
    pub fn normalize(&self) -> Self
    where
        F: num_traits::Float,
    {
        let u = self.norm();
        if u < F::from(1.0e-9).unwrap() {
            return Self::zero();
        };
        self.clone() / u
    }

    #[inline]
    pub fn lerp(&self, other: &Self, t: F) -> Self
    where
        F: num_traits::Float,
    {
        self.clone() * (F::one() - t) + other.clone() * t
    }

    #[inline]
    pub fn to_clif(&self) -> Clif<F, P, Q, R> {
        let mut clif = Clif::zero();

        for (coef, mapped_index) in self.coefs.iter().zip(Self::INDEX_MAPPING.iter()) {
            clif.coefs[*mapped_index] = coef.clone();
        }

        clif
    }
}

/// The antigprod for an even Clifford algebra is only even if the dimension of the underlying vector space is even (== number of grades in the clifford algebra is odd).
/// (Then the dual of ClifEven is also even)
/// Only then is the Even Clifford Algebra closed under the antigerometric product.
impl<F, const P: usize, const Q: usize, const R: usize> ClifEven<F, P, Q, R>
where
    Assert<{ IS_EVEN::<{ SUM_DIMS::<P, Q, R> }> }>: IsTrue,
    F: Clone + NumRef + NumAssignRef + Signed,
{
    pub const ANTIREVERSION_SIGNS: [i8; TWO_POW_N::<{ SUB_1::<{ SUM_DIMS::<P, Q, R> }> }>] =
        filtered_signs::<{ SUM_DIMS::<P, Q, R> }>(
            &Clif::<F, P, Q, R>::ANTIREVERSION_SIGNS,
            &Self::INDEX_MAPPING,
        );

    pub const ANTIGPROD_CAYLEY_TABLE: EvenCayleyTable<{ SUM_DIMS::<P, Q, R> }> =
        filtered_cayley_table::<{ SUM_DIMS::<P, Q, R> }>(
            &Clif::<F, P, Q, R>::ANTIGPROD_CAYLEY_TABLE,
            &Self::INDEX_MAPPING,
        );

    pub const ANTIGPROD_INDEX_TABLE: EvenIndexTable<{ SUM_DIMS::<P, Q, R> }> =
        filtered_index_table::<{ SUM_DIMS::<P, Q, R> }>(
            &Clif::<F, P, Q, R>::ANTIGPROD_CAYLEY_TABLE,
            &Self::INDEX_MAPPING,
            &Self::BLADES,
        );

    #[inline]
    pub fn antigprod(&self, other: &Self) -> Self {
        self.index_table_product_core(other, &Self::ANTIGPROD_INDEX_TABLE)
    }

    #[inline]
    pub fn antidot(&self, other: &Self) -> F {
        self.inner_product_core(other, &Self::ANTIGPROD_CAYLEY_TABLE)
    }

    #[inline]
    pub fn antireverse(&self) -> Self {
        self.reversion_core(&Self::ANTIREVERSION_SIGNS)
    }

    #[inline]
    pub fn unit_squared(&self) -> F {
        self.antidot(&self.antireverse())
    }

    #[inline]
    pub fn unit(&self) -> F
    where
        F: num_traits::Float,
    {
        self.unit_squared().sqrt()
    }

    #[inline]
    pub fn unitize(&self) -> Self
    where
        F: num_traits::Float,
    {
        let u = self.unit();
        if u < F::from(1.0e-9).unwrap() {
            return Self::zero();
        };
        self.clone() / u
    }
}

/// maps index of ClifEven<P, Q, R> coefs to index of Clif<P, Q, R> coefs
const fn even_index_mapping<const N: usize>(
    blades: &Blades<N>,
) -> IndexMapping<{ TWO_POW_N::<{ SUB_1::<N> }> }> {
    let mut res = [0; TWO_POW_N::<{ SUB_1::<N> }>];

    let mut index = 0;
    let mut res_index = 0;
    while index < TWO_POW_N::<N> {
        if blades[index].grade() % 2 == 0 {
            res[res_index] = index;
            res_index += 1;
        }
        index += 1;
    }
    res
}

/// maps index of Clif<P, Q, R> coefs to index of ClifEven<P, Q, R> coefs
const fn reverse_even_index_mapping<const N: usize>(
    blades: &Blades<N>,
) -> IndexMapping<{ TWO_POW_N::<N> }> {
    let mut res = [0; TWO_POW_N::<N>];

    let mut index = 0;
    let mut res_index = 0;
    while index < TWO_POW_N::<N> {
        if blades[index].grade() % 2 == 0 {
            res[index] = res_index;
            res_index += 1;
        } else {
            res[index] = TWO_POW_N::<N>; // add invalid index here
        }
        index += 1;
    }
    res
}

const fn even_blades<const N: usize>(blades: &Blades<N>) -> EvenBlades<N> {
    let mut res = [BladeEncoding::empty(); TWO_POW_N::<{ SUB_1::<N> }>];

    let mut index = 0;
    let mut res_index = 0;
    while index < TWO_POW_N::<N> {
        if blades[index].grade() % 2 == 0 {
            res[res_index] = blades[index];
            res_index += 1;
        }
        index += 1;
    }
    res
}

const fn filtered_signs<const N: usize>(
    signs: &[i8; TWO_POW_N::<N>],
    index_mapping: &IndexMapping<{ TWO_POW_N::<{ SUB_1::<N> }> }>,
) -> [i8; TWO_POW_N::<{ SUB_1::<N> }>] {
    let mut res = [0; TWO_POW_N::<{ SUB_1::<N> }>];

    let mut index = 0;
    while index < TWO_POW_N::<{ SUB_1::<N> }> {
        res[index] = signs[index_mapping[index]];
        index += 1;
    }

    res
}

/// returns the index of the combination in blades
const fn even_blade_to_index<const N: usize>(
    combination: &BladeEncoding<N>,
    blades: &EvenBlades<N>,
) -> usize {
    let mut index = 0;
    while index < TWO_POW_N::<{ SUB_1::<N> }> {
        if combination.is_equal(&blades[index]) {
            break;
        }
        index += 1;
    }
    index
}

const fn filtered_cayley_table<const N: usize>(
    cayley_table: &CayleyTable<N>,
    index_mapping: &IndexMapping<{ TWO_POW_N::<{ SUB_1::<N> }> }>,
) -> EvenCayleyTable<N> {
    let mut res = [[None; TWO_POW_N::<{ SUB_1::<N> }>]; TWO_POW_N::<{ SUB_1::<N> }>];

    let mut index_a = 0;
    while index_a < TWO_POW_N::<{ SUB_1::<N> }> {
        let mut index_b = 0;
        while index_b < TWO_POW_N::<{ SUB_1::<N> }> {
            if let Some((sig, blade)) = cayley_table[index_mapping[index_a]][index_mapping[index_b]]
            {
                res[index_a][index_b] = Some((sig, blade));
            }
            index_b += 1;
        }
        index_a += 1;
    }
    res
}

const fn filtered_index_table<const N: usize>(
    cayley_table: &CayleyTable<N>,
    index_mapping: &IndexMapping<{ TWO_POW_N::<{ SUB_1::<N> }> }>,
    even_blades: &EvenBlades<N>,
) -> EvenIndexTable<N> {
    let mut res = [[None; TWO_POW_N::<{ SUB_1::<N> }>]; TWO_POW_N::<{ SUB_1::<N> }>];

    let mut index_a = 0;
    while index_a < TWO_POW_N::<{ SUB_1::<N> }> {
        let mut index_b = 0;
        while index_b < TWO_POW_N::<{ SUB_1::<N> }> {
            if let Some((sig, blade)) = cayley_table[index_mapping[index_a]][index_mapping[index_b]]
            {
                res[index_a][index_b] = Some((sig, even_blade_to_index(&blade, even_blades)));
            }
            index_b += 1;
        }
        index_a += 1;
    }

    res
}

macro_rules! impl_op_for_clif_even {
    ($optrait:ident, $opfname:ident) => {
        impl<F, const P: usize, const Q: usize, const R: usize> $optrait for ClifEven<F, P, Q, R>
        where
            F: Clone + NumRef + NumAssignRef + Signed,
        {
            type Output = Self;

            #[inline]
            fn $opfname(mut self, rhs: Self) -> Self {
                for index in 0..TWO_POW_N::<{ SUB_1::<{ SUM_DIMS::<P, Q, R> }> }> {
                    self.coefs[index] = self.coefs[index].clone().$opfname(&rhs.coefs[index]);
                }
                self
            }
        }

        impl<F, const P: usize, const Q: usize, const R: usize> $optrait<F> for ClifEven<F, P, Q, R>
        where
            F: Clone + NumRef + NumAssignRef + Signed,
        {
            type Output = Self;

            #[inline]
            fn $opfname(self, rhs: F) -> Self {
                Self::new(self.coefs.map(|val| val.$opfname(&rhs)))
            }
        }
    };
}

impl_op_for_clif_even!(Add, add);
impl_op_for_clif_even!(Mul, mul);
impl_op_for_clif_even!(Sub, sub);
impl_op_for_clif_even!(Div, div);

#[cfg(feature = "serde")]
impl<F, const P: usize, const Q: usize, const R: usize> Serialize for ClifEven<F, P, Q, R>
where
    F: Clone + NumRef + NumAssignRef + Signed,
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
impl<'de, F, const P: usize, const Q: usize, const R: usize> Deserialize<'de>
    for ClifEven<F, P, Q, R>
where
    F: Clone + NumRef + NumAssignRef + Signed,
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
    use crate::util::display_table;

    #[test]
    fn test_tables() {
        println!("INDEX_MAPPING");
        println!("{:?}\n", ClifEven::<f32, 3, 0, 1>::INDEX_MAPPING);

        println!("BLADES");
        println!("{:?}\n", ClifEven::<f32, 3, 0, 1>::BLADES);

        println!("REVERSION_SIGNS");
        println!("{:?}\n", ClifEven::<f32, 3, 0, 1>::REVERSION_SIGNS);

        println!("ANTIREVERSION_SIGNS");
        println!("{:?}\n", ClifEven::<f32, 3, 0, 1>::ANTIREVERSION_SIGNS);

        println!("GPROD_CAYLEY_TABLE");
        display_table(&ClifEven::<f32, 3, 0, 1>::GPROD_CAYLEY_TABLE);

        println!("GPROD_INDEX_TABLE");
        display_table(&ClifEven::<f32, 3, 0, 1>::GPROD_INDEX_TABLE);

        println!("ANTIGPROD_CAYLEY_TABLE");
        display_table(&ClifEven::<f32, 3, 0, 1>::ANTIGPROD_CAYLEY_TABLE);

        println!("ANTIGPROD_INDEX_TABLE");
        display_table(&ClifEven::<f32, 3, 0, 1>::ANTIGPROD_INDEX_TABLE);

        let clif_even1 = ClifEven::<f32, 3, 0, 0>::new([2.0, 0.0, 1.0, 0.0]);
        let clif_even2 = ClifEven::<f32, 3, 0, 0>::new([2.0, 0.0, 0.0, 1.0]);
        let g = clif_even1.gprod(&clif_even2);
        println!("{:?}", g.coefs);
        println!("{:?}", g.to_clif().coefs);
    }
}
