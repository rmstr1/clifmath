use crate::combinatorics::compute_clifford_algebra_cayley_table;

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
    [f32; 2_usize.pow((P + Q + R) as u32)]: Sized,
{
    pub coefs: [f32; 2_usize.pow((P + Q + R) as u32)],
}

impl<const P: usize, const Q: usize, const R: usize> Clif<P, Q, R>
where
    [f32; 2_usize.pow((P + Q + R) as u32)]: Sized,
    [i8; P + Q + R]: Sized,
    [[Option<(i8, [bool; P + Q + R])>; 2_usize.pow((P + Q + R) as u32)];
        2_usize.pow((P + Q + R) as u32)]: Sized,
{
    pub const SIGNATURE: [i8; P + Q + R] = signature(P, Q, R);
    pub const CAYLEY_TABLE: [[Option<(i8, [bool; P + Q + R])>; 2_usize.pow((P + Q + R) as u32)];
        2_usize.pow((P + Q + R) as u32)] =
        compute_clifford_algebra_cayley_table::<{ P + Q + R }>(&Self::SIGNATURE);
    // TODO: mapping from blade encoding to basis index! or cayley table directly to index mapping??

    pub const fn new(coefs: [f32; 2_usize.pow((P + Q + R) as u32)]) -> Self {
        Self { coefs }
    }

    pub fn gprod(&self, other: &Self) -> Self {
        let mut ret = [0.0; 2_usize.pow((P + Q + R) as u32)];
        for index_self in 0..2_usize.pow((P + Q + R) as u32) {
            for index_other in 0..2_usize.pow((P + Q + R) as u32) {
                if let Some((sign, new_blade)) = Self::CAYLEY_TABLE[index_self][index_other] {
                    // TODO: impl blade_to_basis_mapping
                    //let index_new_blade = blade_to_basis_mapping(new_blade);
                    //if sign > 0 {
                    //    ret[index_new_blade] += self.coefs[index_self] * b.coefs[index_other];
                    //} else {
                    //    ret[index_new_blade] -= self.coefs[index_self] * b.coefs[index_other];
                    //}
                }
            }
        }
        Self::new(ret)
    }
}
