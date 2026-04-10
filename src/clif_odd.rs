use super::blade_encoding::BladeEncoding;
use super::clif::{Blades, CayleyTable, Clif, Coefs};
use super::util::{Assert, IsTrue};
use num_traits::{NumAssignRef, NumRef, Signed};
use std::ops::{Add, Div, Mul, Sub};

pub type IndexMapping<const N: usize> = [usize; N];

pub type OddBlades<const N: usize> = [BladeEncoding<N>; 2_usize.pow((N - 1) as u32)];

pub type OddCayleyTable<const N: usize> =
    [[Option<(i8, BladeEncoding<N>)>; 2_usize.pow((N - 1) as u32)]; 2_usize.pow((N - 1) as u32)];

pub type OddIndexTable<const N: usize> =
    [[Option<(i8, usize)>; 2_usize.pow((N - 1) as u32)]; 2_usize.pow((N - 1) as u32)];

/// Odd subalgebra of the clifford algebra with signature P + Q + R
#[derive(Copy, Clone, Debug, Hash, PartialEq, Eq, Ord, PartialOrd)]
pub struct ClifOdd<F, const P: usize, const Q: usize, const R: usize>
where
    [(); 2_usize.pow((P + Q + R - 1) as u32)]:,
{
    pub coefs: Coefs<F, { P + Q + R - 1 }>,
}

impl<F, const P: usize, const Q: usize, const R: usize> ClifOdd<F, P, Q, R>
where
    [(); 2_usize.pow((P + Q + R) as u32)]:,
    [(); 2_usize.pow((P + Q + R - 1) as u32)]:,
    [(); P + Q + R + 1]:,
    F: Clone + NumRef + NumAssignRef + Signed,
{
    /// maps ClifOdd coefs index to Clif coefs index
    pub const INDEX_MAPPING: IndexMapping<{ 2_usize.pow((P + Q + R - 1) as u32) }> =
        odd_index_mapping::<{ P + Q + R }>(&Clif::<F, P, Q, R>::BLADES);

    /// maps Clif coefs index to ClifOdd coefs index
    pub const REVERSE_INDEX_MAPPING: IndexMapping<{ 2_usize.pow((P + Q + R) as u32) }> =
        reverse_odd_index_mapping::<{ P + Q + R }>(&Clif::<F, P, Q, R>::BLADES);

    pub const BLADES: OddBlades<{ P + Q + R }> =
        odd_blades::<{ P + Q + R }>(&Clif::<F, P, Q, R>::BLADES);

    pub const REVERSION_SIGNS: [i8; 2_usize.pow((P + Q + R - 1) as u32)] =
        filtered_signs::<{ P + Q + R }>(&Clif::<F, P, Q, R>::REVERSION_SIGNS, &Self::INDEX_MAPPING);

    pub const GPROD_CAYLEY_TABLE: OddCayleyTable<{ P + Q + R }> =
        filtered_cayley_table::<{ P + Q + R }>(
            &Clif::<F, P, Q, R>::GPROD_CAYLEY_TABLE,
            &Self::INDEX_MAPPING,
        );

    /*
    // TODO: gprod of FlifOdd results in ClifEven. TODO: create the IndexTable with that in mind...
    pub const GPROD_INDEX_TABLE: OddIndexTable<{ P + Q + R }> = filtered_index_table::<{ P + Q + R }>(
        &Clif::<F, P, Q, R>::GPROD_CAYLEY_TABLE,
        &Self::INDEX_MAPPING,
        &Self::BLADES,
    );*/

    #[inline]
    pub const fn new(coefs: Coefs<F, { P + Q + R - 1 }>) -> Self {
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
        index_table: &OddIndexTable<{ P + Q + R }>,
    ) -> Self {
        let mut res = core::array::from_fn(|_| F::zero());
        for index_self in 0..2_usize.pow((P + Q + R - 1) as u32) {
            for index_other in 0..2_usize.pow((P + Q + R - 1) as u32) {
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

    /*
    #[inline]
    pub fn gprod(&self, other: &Self) -> ClifEven<F, P, Q, R> {
        unimplemented!() // TODO: use indices from Clif; GPROD_INDEX_TABLE is wrong anyway
    }*/

    #[inline]
    fn inner_product_core(&self, other: &Self, table: &OddCayleyTable<{ P + Q + R }>) -> F {
        let mut res = F::zero();
        for index in 0..2_usize.pow((P + Q + R - 1) as u32) {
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
    fn reversion_core(&self, signs: &[i8; 2_usize.pow((P + Q + R - 1) as u32)]) -> Self {
        let mut res = self.coefs.clone();
        for index in 0..2_usize.pow((P + Q + R - 1) as u32) {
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

/// The antigprod for an odd Clifford algebra is only odd if the dimension of the underlying vector space is odd (== number of grades in the clifford algebra is even).
/// (Then the dual of ClifOdd is even)
/// Only then is the Odd Clifford Algebra closed under the antigerometric product.
impl<F, const P: usize, const Q: usize, const R: usize> ClifOdd<F, P, Q, R>
where
    [(); 2_usize.pow((P + Q + R) as u32)]:,
    [(); 2_usize.pow((P + Q + R - 1) as u32)]:,
    [(); P + Q + R + 1]:,
    Assert<{ (P + Q + R) % 2 == 1 }>: IsTrue,
    F: Clone + NumRef + NumAssignRef + Signed,
{
    pub const ANTIREVERSION_SIGNS: [i8; 2_usize.pow((P + Q + R - 1) as u32)] =
        filtered_signs::<{ P + Q + R }>(
            &Clif::<F, P, Q, R>::ANTIREVERSION_SIGNS,
            &Self::INDEX_MAPPING,
        );

    pub const ANTIGPROD_CAYLEY_TABLE: OddCayleyTable<{ P + Q + R }> =
        filtered_cayley_table::<{ P + Q + R }>(
            &Clif::<F, P, Q, R>::ANTIGPROD_CAYLEY_TABLE,
            &Self::INDEX_MAPPING,
        );

    pub const ANTIGPROD_INDEX_TABLE: OddIndexTable<{ P + Q + R }> =
        filtered_index_table::<{ P + Q + R }>(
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

/// maps index of ClifOdd<P, Q, R> coefs to index of Clif<P, Q, R> coefs
const fn odd_index_mapping<const N: usize>(
    blades: &Blades<N>,
) -> IndexMapping<{ 2_usize.pow((N - 1) as u32) }>
where
    [(); 2_usize.pow(N as u32)]:,
    [(); 2_usize.pow((N - 1) as u32)]:,
{
    let mut res = [0; 2_usize.pow((N - 1) as u32)];

    let mut index = 0;
    let mut res_index = 0;
    while index < 2_usize.pow(N as u32) {
        if blades[index].grade() % 2 == 1 {
            res[res_index] = index;
            res_index += 1;
        }
        index += 1;
    }
    res
}

/// maps index of Clif<P, Q, R> coefs to index of ClifOdd<P, Q, R> coefs
const fn reverse_odd_index_mapping<const N: usize>(
    blades: &Blades<N>,
) -> IndexMapping<{ 2_usize.pow(N as u32) }>
where
    [(); 2_usize.pow(N as u32)]:,
{
    let mut res = [0; 2_usize.pow(N as u32)];

    let mut index = 0;
    let mut res_index = 0;
    while index < 2_usize.pow(N as u32) {
        if blades[index].grade() % 2 == 1 {
            res[index] = res_index;
            res_index += 1;
        } else {
            res[index] = 2_usize.pow(N as u32); // add invalid index here
        }
        index += 1;
    }
    res
}

const fn odd_blades<const N: usize>(blades: &Blades<N>) -> OddBlades<N>
where
    [(); 2_usize.pow(N as u32)]:,
    [(); 2_usize.pow((N - 1) as u32)]:,
{
    let mut res = [BladeEncoding::empty(); 2_usize.pow((N - 1) as u32)];

    let mut index = 0;
    let mut res_index = 0;
    while index < 2_usize.pow(N as u32) {
        if blades[index].grade() % 2 == 1 {
            res[res_index] = blades[index];
            res_index += 1;
        }
        index += 1;
    }
    res
}

const fn filtered_signs<const N: usize>(
    signs: &[i8; 2_usize.pow(N as u32)],
    index_mapping: &IndexMapping<{ 2_usize.pow((N - 1) as u32) }>,
) -> [i8; 2_usize.pow((N - 1) as u32)]
where
    [(); 2_usize.pow(N as u32)]:,
    [(); 2_usize.pow((N - 1) as u32)]:,
{
    let mut res = [0; 2_usize.pow((N - 1) as u32)];

    let mut index = 0;
    while index < 2_usize.pow((N - 1) as u32) {
        res[index] = signs[index_mapping[index]];
        index += 1;
    }

    res
}

/// returns the index of the combination in blades
const fn odd_blade_to_index<const N: usize>(
    combination: &BladeEncoding<N>,
    blades: &OddBlades<N>,
) -> usize
where
    [(); 2_usize.pow((N - 1) as u32)]:,
{
    let mut index = 0;
    while index < 2_usize.pow((N - 1) as u32) {
        if combination.is_equal(&blades[index]) {
            break;
        }
        index += 1;
    }
    index
}

const fn filtered_cayley_table<const N: usize>(
    cayley_table: &CayleyTable<N>,
    index_mapping: &IndexMapping<{ 2_usize.pow((N - 1) as u32) }>,
) -> OddCayleyTable<N>
where
    [(); 2_usize.pow(N as u32)]:,
    [(); 2_usize.pow((N - 1) as u32)]:,
{
    let mut res = [[None; 2_usize.pow((N - 1) as u32)]; 2_usize.pow((N - 1) as u32)];

    let mut index_a = 0;
    while index_a < 2_usize.pow((N - 1) as u32) {
        let mut index_b = 0;
        while index_b < 2_usize.pow((N - 1) as u32) {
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
    index_mapping: &IndexMapping<{ 2_usize.pow((N - 1) as u32) }>,
    odd_blades: &OddBlades<N>,
) -> OddIndexTable<N>
where
    [(); 2_usize.pow(N as u32)]:,
    [(); 2_usize.pow((N - 1) as u32)]:,
{
    let mut res = [[None; 2_usize.pow((N - 1) as u32)]; 2_usize.pow((N - 1) as u32)];

    let mut index_a = 0;
    while index_a < 2_usize.pow((N - 1) as u32) {
        let mut index_b = 0;
        while index_b < 2_usize.pow((N - 1) as u32) {
            if let Some((sig, blade)) = cayley_table[index_mapping[index_a]][index_mapping[index_b]]
            {
                res[index_a][index_b] = Some((sig, odd_blade_to_index(&blade, odd_blades)));
            }
            index_b += 1;
        }
        index_a += 1;
    }

    res
}

macro_rules! impl_op_for_clif_odd {
    ($optrait:ident, $opfname:ident) => {
        impl<F, const P: usize, const Q: usize, const R: usize> $optrait for ClifOdd<F, P, Q, R>
        where
            [(); 2_usize.pow((P + Q + R) as u32)]:,
            [(); 2_usize.pow((P + Q + R - 1) as u32)]:,
            [(); P + Q + R + 1]:,
            F: Clone + NumRef + NumAssignRef + Signed,
        {
            type Output = Self;

            #[inline]
            fn $opfname(mut self, rhs: Self) -> Self {
                for index in 0..2_usize.pow((P + Q + R - 1) as u32) {
                    self.coefs[index] = self.coefs[index].clone().$opfname(&rhs.coefs[index]);
                }
                self
            }
        }

        impl<F, const P: usize, const Q: usize, const R: usize> $optrait<F> for ClifOdd<F, P, Q, R>
        where
            [(); 2_usize.pow((P + Q + R) as u32)]:,
            [(); 2_usize.pow((P + Q + R - 1) as u32)]:,
            [(); P + Q + R + 1]:,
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

impl_op_for_clif_odd!(Add, add);
impl_op_for_clif_odd!(Mul, mul);
impl_op_for_clif_odd!(Sub, sub);
impl_op_for_clif_odd!(Div, div);

#[cfg(test)]
mod tests {
    use super::*;
    use crate::util::display_table;

    #[test]
    fn test_tables() {
        println!("INDEX_MAPPING");
        println!("{:?}\n", ClifOdd::<f32, 2, 0, 1>::INDEX_MAPPING);

        println!("REVERSE_INDEX_MAPPING");
        println!("{:?}\n", ClifOdd::<f32, 2, 0, 1>::REVERSE_INDEX_MAPPING);

        println!("BLADES");
        println!("{:?}\n", ClifOdd::<f32, 2, 0, 1>::BLADES);

        println!("REVERSION_SIGNS");
        println!("{:?}\n", ClifOdd::<f32, 2, 0, 1>::REVERSION_SIGNS);

        println!("ANTIREVERSION_SIGNS");
        println!("{:?}\n", ClifOdd::<f32, 2, 0, 1>::ANTIREVERSION_SIGNS);

        println!("GPROD_CAYLEY_TABLE");
        display_table(&ClifOdd::<f32, 2, 0, 1>::GPROD_CAYLEY_TABLE);

        //println!("GPROD_INDEX_TABLE");
        //display_table(&ClifOdd::<f32, 2, 0, 1>::GPROD_INDEX_TABLE);

        println!("ANTIGPROD_CAYLEY_TABLE");
        display_table(&ClifOdd::<f32, 2, 0, 1>::ANTIGPROD_CAYLEY_TABLE);

        println!("ANTIGPROD_INDEX_TABLE");
        display_table(&ClifOdd::<f32, 2, 0, 1>::ANTIGPROD_INDEX_TABLE);
    }
}
