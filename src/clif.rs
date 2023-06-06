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
    pub basis: [f32; 2_usize.pow((P + Q + R) as u32)],
}

impl<const P: usize, const Q: usize, const R: usize> Clif<P, Q, R>
where
    [f32; 2_usize.pow((P + Q + R) as u32)]: Sized,
    [i8; P + Q + R]: Sized,
    [[Option<(i8, [bool; P + Q + R])>; 2_usize.pow((P + Q + R) as u32)];
        2_usize.pow((P + Q + R) as u32)]: Sized,
{
    pub const N: usize = P + Q + R;
    pub const SIGNATURE: [i8; P + Q + R] = signature(P, Q, R);
    pub const CAYLEY_TABLE: [[Option<(i8, [bool; P + Q + R])>; 2_usize.pow((P + Q + R) as u32)];
        2_usize.pow((P + Q + R) as u32)] =
        compute_clifford_algebra_cayley_table::<{ P + Q + R }>(&Self::SIGNATURE);
}
