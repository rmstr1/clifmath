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

/*struct Clif<const P: usize, const Q: usize, const R: usize> {
    basis: [f32; { 2_usize.pow(P as u32 + Q as u32 + R as u32) }],
}

impl<const P: usize, const Q: usize, const R: usize> Clif<P, Q, R> {
    const N: usize = (P + Q + R);
    const SIGNATURE: [i8; P + Q + R] = signature(P, Q, R);
}*/
