use super::blade_encoding::BladeEncoding;
use super::clif::*;
use super::util::{Assert, IsTrue};

pub type EvenBlades<const N: usize> = [BladeEncoding<N>; 2_usize.pow((N - 1) as u32)];

pub type EvenIndexTable<const N: usize> =
    [[Option<(i8, usize)>; 2_usize.pow((N - 1) as u32)]; 2_usize.pow((N - 1) as u32)];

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
    /// maps ClifEven coefs index to Clif coefs index
    pub const INDEX_MAPPING: [usize; 2_usize.pow((P + Q + R - 1) as u32)] =
        even_index_mapping::<{ P + Q + R }>(&Clif::<P, Q, R>::BLADES);

    pub const BLADES: EvenBlades<{ P + Q + R }> =
        even_blades::<{ P + Q + R }>(&Clif::<P, Q, R>::BLADES);

    pub const GPROD_INDEX_TABLE: EvenIndexTable<{ P + Q + R }> = even_index_table::<{ P + Q + R }>(
        &Clif::<P, Q, R>::GPROD_CAYLEY_TABLE,
        &Clif::<P, Q, R>::BLADES,
        &Self::BLADES,
    );

    #[inline]
    pub const fn new(coefs: Coefs<{ P + Q + R - 1 }>) -> Self {
        Self { coefs }
    }

    #[inline]
    pub const fn zero() -> Self {
        Self::new([0.0; 2_usize.pow((P + Q + R - 1) as u32)])
    }

    #[inline]
    fn index_table_product(
        &self,
        other: &Self,
        index_table: &EvenIndexTable<{ P + Q + R }>,
    ) -> Self {
        let mut res = [0.0; 2_usize.pow((P + Q + R - 1) as u32)];
        for index_self in 0..2_usize.pow((P + Q + R - 1) as u32) {
            for index_other in 0..2_usize.pow((P + Q + R - 1) as u32) {
                if let Some((sign, new_blade_index)) = index_table[index_self][index_other] {
                    let prod = self.coefs[index_self] * other.coefs[index_other];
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
        self.index_table_product(other, &Self::GPROD_INDEX_TABLE)
    }
}

/// The antigprod is only defined if the dimension of the underlying vector space is even (== number of grades in the clifford algebra is odd).
/// Only then is the Even Clifford Algebra closed under the antigerometric product.
impl<const P: usize, const Q: usize, const R: usize> ClifEven<P, Q, R>
where
    [(); 2_usize.pow((P + Q + R) as u32)]:,
    [(); 2_usize.pow((P + Q + R - 1) as u32)]:,
    [(); P + Q + R + 1]:,
    Assert<{ (P + Q + R) % 2 == 0 }>: IsTrue,
{
    pub const ANTIGPROD_INDEX_TABLE: EvenIndexTable<{ P + Q + R }> =
        even_index_table::<{ P + Q + R }>(
            &Clif::<P, Q, R>::ANTIGPROD_CAYLEY_TABLE,
            &Clif::<P, Q, R>::BLADES,
            &Self::BLADES,
        );

    #[inline]
    pub fn antigprod(&self, other: &Self) -> Self {
        self.index_table_product(other, &Self::ANTIGPROD_INDEX_TABLE)
    }
}

const fn even_index_mapping<const N: usize>(
    blades: &Blades<N>,
) -> [usize; 2_usize.pow((N - 1) as u32)]
where
    [(); 2_usize.pow(N as u32)]:,
    [(); 2_usize.pow((N - 1) as u32)]:,
{
    let mut res = [0; 2_usize.pow((N - 1) as u32)];

    let mut index = 0;
    let mut res_index = 0;
    while index < 2_usize.pow(N as u32) {
        if blades[index].grade() % 2 == 0 {
            res[res_index] = index;
            res_index += 1;
        }
        index += 1;
    }
    res
}

const fn even_blades<const N: usize>(blades: &Blades<N>) -> EvenBlades<N>
where
    [(); 2_usize.pow(N as u32)]:,
    [(); 2_usize.pow((N - 1) as u32)]:,
{
    let mut res = [BladeEncoding::empty(); 2_usize.pow((N - 1) as u32)];

    let mut index = 0;
    let mut res_index = 0;
    while index < 2_usize.pow(N as u32) {
        if blades[index].grade() % 2 == 0 {
            res[res_index] = blades[index];
            res_index += 1;
        }
        index += 1;
    }
    res
}

/// returns the index of the combination in blades
const fn even_blade_to_index_mapping<const N: usize>(
    combination: &BladeEncoding<N>,
    blades: &EvenBlades<N>,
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

const fn even_index_table<const N: usize>(
    cayley_table: &CayleyTable<N>,
    blades: &Blades<N>,
    even_blades: &EvenBlades<N>,
) -> EvenIndexTable<N>
where
    [(); 2_usize.pow(N as u32)]:,
    [(); 2_usize.pow((N - 1) as u32)]:,
{
    let mut res = [[None; 2_usize.pow((N - 1) as u32)]; 2_usize.pow((N - 1) as u32)];

    let mut index_a = 0;
    let mut res_index_a = 0;
    while index_a < 2_usize.pow(N as u32) {
        if blades[index_a].grade() % 2 == 0 {
            let mut index_b = 0;
            let mut res_index_b = 0;
            while index_b < 2_usize.pow(N as u32) {
                if blades[index_b].grade() % 2 == 0 {
                    if let Some((sig, blade)) = cayley_table[index_a][index_b] {
                        res[res_index_a][res_index_b] =
                            Some((sig, even_blade_to_index_mapping(&blade, even_blades)));
                    }
                    res_index_b += 1;
                }
                index_b += 1;
            }
            res_index_a += 1;
        }
        index_a += 1;
    }
    res
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::util::display_table;

    #[test]
    fn test_tables() {
        println!("INDEX_MAPPING");
        println!("{:?}\n", ClifEven::<3, 0, 1>::INDEX_MAPPING);

        println!("BLADES");
        println!("{:?}\n", ClifEven::<3, 0, 1>::BLADES);

        println!("GPROD_INDEX_TABLE");
        display_table(&ClifEven::<3, 0, 1>::GPROD_INDEX_TABLE);

        println!("ANTIGPROD_INDEX_TABLE");
        display_table(&ClifEven::<3, 0, 1>::ANTIGPROD_INDEX_TABLE);

        let clif_even1 = ClifEven::<3, 0, 0>::new([2.0, 0.0, 1.0, 0.0]);
        let clif_even2 = ClifEven::<3, 0, 0>::new([2.0, 0.0, 0.0, 1.0]);
        let g = clif_even1.gprod(&clif_even2);
        println!("{:?}", g.coefs);
    }
}
