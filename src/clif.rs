use crate::combinatorics::{
    compute_clifford_algebra_cayley_table, generate_subsets, index_table_from_combinations,
};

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
    [(); 2_usize.pow((P + Q + R) as u32)]: Sized,
{
    pub coefs: [f32; 2_usize.pow((P + Q + R) as u32)],
}

impl<const P: usize, const Q: usize, const R: usize> Clif<P, Q, R>
where
    [(); P + Q + R]: Sized,
    [(); 2_usize.pow((P + Q + R) as u32)]: Sized,
    [[(); 2_usize.pow((P + Q + R) as u32)]; 2_usize.pow((P + Q + R) as u32)]: Sized,
{
    pub const N: usize = P + Q + R;
    pub const SIGNATURE: [i8; P + Q + R] = signature(P, Q, R);
    pub const COMBINATIONS: [[bool; P + Q + R]; 2_usize.pow((P + Q + R) as u32)] =
        generate_subsets::<{ P + Q + R }>();
    pub const CAYLEY_TABLE: [[Option<(i8, [bool; P + Q + R])>; 2_usize.pow((P + Q + R) as u32)];
        2_usize.pow((P + Q + R) as u32)] = compute_clifford_algebra_cayley_table(&Self::SIGNATURE);
    pub const INDEX_TABLE: [[Option<(i8, usize)>; 2_usize.pow((P + Q + R) as u32)];
        2_usize.pow((P + Q + R) as u32)] =
        index_table_from_combinations(&Self::CAYLEY_TABLE, &Self::COMBINATIONS);

    #[inline]
    pub const fn new(coefs: [f32; 2_usize.pow((P + Q + R) as u32)]) -> Self {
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
                if let Some((sign, new_blade_index)) = Self::INDEX_TABLE[index_self][index_other] {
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
