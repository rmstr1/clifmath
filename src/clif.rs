use crate::combinatorics::*;

const fn signature<const N: usize>(p: usize, q: usize, r: usize) -> [i8; N] {
    let mut ret = [0; N];
    let mut index = 0;
    while index < p {
        ret[index] = 1;
        index += 1;
    }
    while index < p + q {
        ret[index] = -1;
        index += 1;
    }
    while index < p + q + r {
        ret[index] = 0;
        index += 1;
    }
    ret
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
    pub const fn empty() -> Self {
        Self::new([0.0; 2_usize.pow((P + Q + R) as u32)])
    }

    #[inline]
    pub fn gprod(&self, other: &Self) -> Self {
        let mut ret = [0.0; 2_usize.pow((P + Q + R) as u32)];
        for index_self in 0..2_usize.pow((P + Q + R) as u32) {
            for index_other in 0..2_usize.pow((P + Q + R) as u32) {
                if let Some((sign, new_blade_index)) =
                    Self::GPROD_INDEX_TABLE[index_self][index_other]
                {
                    if sign > 0 {
                        ret[new_blade_index] += self.coefs[index_self] * other.coefs[index_other];
                    } else {
                        ret[new_blade_index] -= self.coefs[index_self] * other.coefs[index_other];
                    }
                }
            }
        }
        Self::new(ret)
    }

    #[inline]
    pub fn antigprod(&self, other: &Self) -> Self {
        let mut ret = [0.0; 2_usize.pow((P + Q + R) as u32)];
        for index_self in 0..2_usize.pow((P + Q + R) as u32) {
            for index_other in 0..2_usize.pow((P + Q + R) as u32) {
                if let Some((sign, new_blade_index)) =
                    Self::ANTIGPROD_INDEX_TABLE[index_self][index_other]
                {
                    if sign > 0 {
                        ret[new_blade_index] += self.coefs[index_self] * other.coefs[index_other];
                    } else {
                        ret[new_blade_index] -= self.coefs[index_self] * other.coefs[index_other];
                    }
                }
            }
        }
        Self::new(ret)
    }

    #[inline]
    pub fn wedge(&self, other: &Self) -> Self {
        let mut ret = [0.0; 2_usize.pow((P + Q + R) as u32)];
        for index_self in 0..2_usize.pow((P + Q + R) as u32) {
            for index_other in 0..2_usize.pow((P + Q + R) as u32) {
                if let Some((sign, new_blade_index)) =
                    Self::WEDGE_INDEX_TABLE[index_self][index_other]
                {
                    if sign > 0 {
                        ret[new_blade_index] += self.coefs[index_self] * other.coefs[index_other];
                    } else {
                        ret[new_blade_index] -= self.coefs[index_self] * other.coefs[index_other];
                    }
                }
            }
        }
        Self::new(ret)
    }

    #[inline]
    pub fn antiwedge(&self, other: &Self) -> Self {
        let mut ret = [0.0; 2_usize.pow((P + Q + R) as u32)];
        for index_self in 0..2_usize.pow((P + Q + R) as u32) {
            for index_other in 0..2_usize.pow((P + Q + R) as u32) {
                if let Some((sign, new_blade_index)) =
                    Self::ANTIWEDGE_INDEX_TABLE[index_self][index_other]
                {
                    if sign > 0 {
                        ret[new_blade_index] += self.coefs[index_self] * other.coefs[index_other];
                    } else {
                        ret[new_blade_index] -= self.coefs[index_self] * other.coefs[index_other];
                    }
                }
            }
        }
        Self::new(ret)
    }
}

pub type Clif3 = Clif<3, 0, 0>;
pub type ProjectiveClif3 = Clif<3, 0, 1>;
pub type HyperbolicClif3 = Clif<3, 1, 0>;
