use crate::combinatorics::*;

const fn signature<const N: usize>(p: usize, q: usize, r: usize) -> [i8; N] {
    let mut res = [0; N];
    let mut index = 0;
    while index < p {
        res[index] = 1;
        index += 1;
    }
    while index < p + q {
        res[index] = -1;
        index += 1;
    }
    while index < p + q + r {
        res[index] = 0;
        index += 1;
    }
    res
}

pub struct Clif<const P: usize, const Q: usize, const R: usize>
where
    [(); 2_usize.pow((P + Q + R) as u32)]:,
{
    pub coefs: Coefs<{ P + Q + R }>,
}

impl<const P: usize, const Q: usize, const R: usize> Clif<P, Q, R>
where
    [(); 2_usize.pow((P + Q + R) as u32)]:,
{
    pub const N: usize = P + Q + R;
    pub const DIM: usize = 2_usize.pow((P + Q + R) as u32);
    pub const SIGNATURE: [i8; P + Q + R] = signature(P, Q, R);
    pub const COMBINATIONS: Combinations<{ P + Q + R }> = generate_subsets::<{ P + Q + R }>();

    pub const GPROD_CAYLEY_TABLE: CayleyTable<{ P + Q + R }> = gprod_cayley_table(&Self::SIGNATURE);
    pub const GPROD_INDEX_TABLE: IndexTable<{ P + Q + R }> =
        index_table(&Self::GPROD_CAYLEY_TABLE, &Self::COMBINATIONS);
    pub const ANTIGPROD_CAYLEY_TABLE: CayleyTable<{ P + Q + R }> =
        dualize_table(&Self::GPROD_CAYLEY_TABLE);
    pub const ANTIGPROD_INDEX_TABLE: IndexTable<{ P + Q + R }> =
        index_table(&Self::ANTIGPROD_CAYLEY_TABLE, &Self::COMBINATIONS);

    pub const WEDGE_CAYLEY_TABLE: CayleyTable<{ P + Q + R }> =
        wedge_table_from_gprod_table(&Self::GPROD_CAYLEY_TABLE, &Self::COMBINATIONS);
    pub const WEDGE_INDEX_TABLE: IndexTable<{ P + Q + R }> =
        index_table(&Self::WEDGE_CAYLEY_TABLE, &Self::COMBINATIONS);
    pub const ANTIWEDGE_CAYLEY_TABLE: CayleyTable<{ P + Q + R }> =
        dualize_table(&Self::WEDGE_CAYLEY_TABLE);
    pub const ANTIWEDGE_INDEX_TABLE: IndexTable<{ P + Q + R }> =
        index_table(&Self::ANTIWEDGE_CAYLEY_TABLE, &Self::COMBINATIONS);

    #[inline]
    pub const fn new(coefs: Coefs<{ P + Q + R }>) -> Self {
        Self { coefs }
    }

    #[inline]
    pub const fn zero() -> Self {
        Self::new([0.0; 2_usize.pow((P + Q + R) as u32)])
    }

    #[inline]
    fn index_table_product(&self, other: &Self, index_table: &IndexTable<{ P + Q + R }>) -> Self {
        let mut res = [0.0; 2_usize.pow((P + Q + R) as u32)];
        for index_self in 0..2_usize.pow((P + Q + R) as u32) {
            for index_other in 0..2_usize.pow((P + Q + R) as u32) {
                if let Some((sign, new_blade_index)) = index_table[index_self][index_other] {
                    if sign > 0 {
                        res[new_blade_index] += self.coefs[index_self] * other.coefs[index_other];
                    } else {
                        res[new_blade_index] -= self.coefs[index_self] * other.coefs[index_other];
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

    #[inline]
    pub fn antigprod(&self, other: &Self) -> Self {
        self.index_table_product(other, &Self::ANTIGPROD_INDEX_TABLE)
    }

    #[inline]
    pub fn wedge(&self, other: &Self) -> Self {
        self.index_table_product(other, &Self::WEDGE_INDEX_TABLE)
    }

    #[inline]
    pub fn antiwedge(&self, other: &Self) -> Self {
        self.index_table_product(other, &Self::ANTIWEDGE_INDEX_TABLE)
    }
}

pub type Clif3 = Clif<3, 0, 0>;
pub type ProjectiveClif3 = Clif<3, 0, 1>;
pub type HyperbolicClif3 = Clif<3, 1, 0>;
