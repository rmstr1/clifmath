use super::blade_encoding::BladeEncoding;
use super::combinatorics::{binomial, generate_blades};
use super::{ClifEven, ClifOdd, KVec};
use num_traits::{NumAssignRef, NumRef, Signed};
use std::ops::{Add, Div, Mul, Sub};

pub type Coefs<F, const N: usize> = [F; 2_usize.pow((N) as u32)];

pub type Blades<const N: usize> = [BladeEncoding<N>; 2_usize.pow(N as u32)];

pub type CayleyTable<const N: usize> =
    [[Option<(i8, BladeEncoding<N>)>; 2_usize.pow((N) as u32)]; 2_usize.pow((N) as u32)];

pub type IndexTable<const N: usize> =
    [[Option<(i8, usize)>; 2_usize.pow((N) as u32)]; 2_usize.pow((N) as u32)];

/// Clifford Algebra with signature <P, Q, R>
#[derive(Copy, Clone, Debug, Hash, PartialEq, Eq, Ord, PartialOrd)]
pub struct Clif<F, const P: usize, const Q: usize, const R: usize>
where
    [(); 2_usize.pow((P + Q + R) as u32)]:,
{
    pub coefs: Coefs<F, { P + Q + R }>,
}

impl<F, const P: usize, const Q: usize, const R: usize> Clif<F, P, Q, R>
where
    [(); 2_usize.pow((P + Q + R) as u32)]:,
    [(); P + Q + R + 1]:,
    F: Clone + NumRef + NumAssignRef + Signed,
{
    pub const N: usize = P + Q + R;
    pub const DIM: usize = 2_usize.pow((P + Q + R) as u32);
    pub const SIGNATURE: [i8; P + Q + R] = signature(P, Q, R);
    pub const BLADES: Blades<{ P + Q + R }> = generate_blades::<{ P + Q + R }>();
    pub const GRADE_OFFSETS: [usize; P + Q + R + 1] = grade_offsets::<{ P + Q + R }>();

    pub const REVERSION_SIGNS: [i8; 2_usize.pow((P + Q + R) as u32)] =
        reversion_parities::<{ P + Q + R }>(&Self::BLADES);
    pub const ANTIREVERSION_SIGNS: [i8; 2_usize.pow((P + Q + R) as u32)] =
        antireversion_parities::<{ P + Q + R }>(&Self::BLADES);
    pub const LEFT_COMPLEMENT_SIGNS: [i8; 2_usize.pow((P + Q + R) as u32)] =
        left_complement_parities::<{ P + Q + R }>(&Self::BLADES);
    pub const RIGHT_COMPLEMENT_SIGNS: [i8; 2_usize.pow((P + Q + R) as u32)] =
        right_complement_parities::<{ P + Q + R }>(&Self::BLADES);
    pub const DUAL_INDICES: [usize; 2_usize.pow((P + Q + R) as u32)] =
        dual_indices::<{ P + Q + R }>(&Self::BLADES);
    pub const BULK_MASK: [bool; 2_usize.pow((P + Q + R) as u32)] =
        bulk_mask::<{ P + Q + R }>(&Self::BLADES, R);
    pub const WEIGHT_MASK: [bool; 2_usize.pow((P + Q + R) as u32)] =
        weight_mask::<{ P + Q + R }>(&Self::BLADES, R);

    pub const GPROD_CAYLEY_TABLE: CayleyTable<{ P + Q + R }> =
        gprod_cayley_table::<{ P + Q + R }>(&Self::SIGNATURE);
    pub const GPROD_INDEX_TABLE: IndexTable<{ P + Q + R }> =
        index_table::<{ P + Q + R }>(&Self::GPROD_CAYLEY_TABLE, &Self::BLADES);
    pub const ANTIGPROD_CAYLEY_TABLE: CayleyTable<{ P + Q + R }> =
        antigprod_cayley_table::<{ P + Q + R }>(&Self::SIGNATURE);
    pub const ANTIGPROD_INDEX_TABLE: IndexTable<{ P + Q + R }> =
        index_table::<{ P + Q + R }>(&Self::ANTIGPROD_CAYLEY_TABLE, &Self::BLADES);

    pub const WEDGE_CAYLEY_TABLE: CayleyTable<{ P + Q + R }> =
        wedge_table_from_gprod_table::<{ P + Q + R }>(&Self::GPROD_CAYLEY_TABLE, &Self::BLADES);
    pub const WEDGE_INDEX_TABLE: IndexTable<{ P + Q + R }> =
        index_table::<{ P + Q + R }>(&Self::WEDGE_CAYLEY_TABLE, &Self::BLADES);
    pub const ANTIWEDGE_CAYLEY_TABLE: CayleyTable<{ P + Q + R }> =
        antiwedge_table_from_antigprod_table::<{ P + Q + R }>(
            &Self::ANTIGPROD_CAYLEY_TABLE,
            &Self::BLADES,
        );
    pub const ANTIWEDGE_INDEX_TABLE: IndexTable<{ P + Q + R }> =
        index_table::<{ P + Q + R }>(&Self::ANTIWEDGE_CAYLEY_TABLE, &Self::BLADES);

    #[inline]
    pub const fn new(coefs: Coefs<F, { P + Q + R }>) -> Self {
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
        index_table: &IndexTable<{ P + Q + R }>,
    ) -> Self {
        let mut res = core::array::from_fn(|_| F::zero());
        for index_self in 0..2_usize.pow((P + Q + R) as u32) {
            for index_other in 0..2_usize.pow((P + Q + R) as u32) {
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
    pub fn antigprod(&self, other: &Self) -> Self {
        self.index_table_product_core(other, &Self::ANTIGPROD_INDEX_TABLE)
    }

    #[inline]
    pub fn wedge(&self, other: &Self) -> Self {
        self.index_table_product_core(other, &Self::WEDGE_INDEX_TABLE)
    }

    #[inline]
    pub fn antiwedge(&self, other: &Self) -> Self {
        self.index_table_product_core(other, &Self::ANTIWEDGE_INDEX_TABLE)
    }

    #[inline]
    fn inner_product_core(&self, other: &Self, table: &CayleyTable<{ P + Q + R }>) -> F {
        let mut res = F::zero();
        for index in 0..2_usize.pow((P + Q + R) as u32) {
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
    pub fn antidot(&self, other: &Self) -> F {
        self.inner_product_core(other, &Self::ANTIGPROD_CAYLEY_TABLE)
    }

    #[inline]
    fn reversion_core(&self, signs: &[i8; 2_usize.pow((P + Q + R) as u32)]) -> Self {
        let mut res = self.coefs.clone();
        for index in 0..2_usize.pow((P + Q + R) as u32) {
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
    pub fn antireverse(&self) -> Self {
        self.reversion_core(&Self::ANTIREVERSION_SIGNS)
    }

    #[inline]
    fn dualization_core(&self, signs: &[i8; 2_usize.pow((P + Q + R) as u32)]) -> Self {
        let mut res = core::array::from_fn(|_| F::zero());
        for index in 0..2_usize.pow((P + Q + R) as u32) {
            let dual_coef = self.coefs[Self::DUAL_INDICES[index]].clone();
            if signs[index] == 1 {
                res[index] = dual_coef;
            } else {
                res[index] = -dual_coef;
            }
        }
        Self::new(res)
    }

    #[inline]
    pub fn left_complement(&self) -> Self {
        self.dualization_core(&Self::LEFT_COMPLEMENT_SIGNS)
    }

    /// AKA Hodge dual
    /// This is in general not an involution; therefore the left complement differs e.g. in 4d projective (3, 0, 1) clif
    #[inline]
    pub fn right_complement(&self) -> Self {
        self.dualization_core(&Self::RIGHT_COMPLEMENT_SIGNS)
    }

    #[inline]
    pub fn lerp(&self, other: &Self, t: F) -> Self
    where
        F: num_traits::Float,
    {
        self.clone() * (F::one() - t) + other.clone() * t
    }

    #[inline]
    pub fn grade_project<const K: usize>(&self) -> KVec<F, K, P, Q, R>
    where
        [(); binomial(P + Q + R, K)]:,
    {
        let grade_offset = Self::GRADE_OFFSETS[K];
        let mut res = core::array::from_fn(|_| F::zero());
        let mut index = 0;
        while index < binomial(P + Q + R, K) {
            res[index] = self.coefs[index + grade_offset].clone();
            index += 1;
        }
        KVec::<F, K, P, Q, R>::new(res)
    }

    #[inline]
    pub fn project_to_clif_even(&self) -> ClifEven<F, P, Q, R>
    where
        [(); 2_usize.pow((P + Q + R - 1) as u32)]:,
    {
        let mut res = core::array::from_fn(|_| F::zero());

        for (coef, mapped_index) in res
            .iter_mut()
            .zip(ClifEven::<F, P, Q, R>::INDEX_MAPPING.iter())
        {
            *coef = self.coefs[*mapped_index].clone();
        }

        ClifEven::new(res)
    }

    #[inline]
    pub fn project_to_clif_odd(&self) -> ClifOdd<F, P, Q, R>
    where
        [(); 2_usize.pow((P + Q + R - 1) as u32)]:,
    {
        let mut res = core::array::from_fn(|_| F::zero());

        for (coef, mapped_index) in res
            .iter_mut()
            .zip(ClifOdd::<F, P, Q, R>::INDEX_MAPPING.iter())
        {
            *coef = self.coefs[*mapped_index].clone();
        }

        ClifOdd::new(res)
    }
}

macro_rules! impl_op_for_clif {
    ($optrait:ident, $opfname:ident) => {
        impl<F, const P: usize, const Q: usize, const R: usize> $optrait for Clif<F, P, Q, R>
        where
            [(); 2_usize.pow((P + Q + R) as u32)]:,
            [(); P + Q + R + 1]:,
            F: Clone + NumRef + NumAssignRef + Signed,
        {
            type Output = Self;

            #[inline]
            fn $opfname(mut self, rhs: Self) -> Self {
                for index in 0..2_usize.pow((P + Q + R) as u32) {
                    self.coefs[index] = self.coefs[index].clone().$opfname(&rhs.coefs[index]);
                }
                self
            }
        }

        impl<F, const P: usize, const Q: usize, const R: usize> $optrait<F> for Clif<F, P, Q, R>
        where
            [(); 2_usize.pow((P + Q + R) as u32)]:,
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

impl_op_for_clif!(Add, add);
impl_op_for_clif!(Mul, mul);
impl_op_for_clif!(Sub, sub);
impl_op_for_clif!(Div, div);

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

const fn grade_offsets<const N: usize>() -> [usize; N + 1] {
    let mut res = [0; N + 1];
    let mut cumsum = 0;
    let mut k = 0;
    while k <= N {
        res[k] = cumsum;
        cumsum += binomial(N, k);
        k += 1;
    }

    res
}

const fn reversion_parities<const N: usize>(blades: &Blades<N>) -> [i8; 2_usize.pow((N) as u32)] {
    let mut res = [0; 2_usize.pow((N) as u32)];
    let mut index = 0;
    while index < 2_usize.pow(N as u32) {
        res[index] = blades[index].reversion_parity();
        index += 1;
    }
    res
}

const fn antireversion_parities<const N: usize>(
    blades: &Blades<N>,
) -> [i8; 2_usize.pow((N) as u32)] {
    let mut res = [0; 2_usize.pow((N) as u32)];
    let mut index = 0;
    while index < 2_usize.pow(N as u32) {
        res[index] = blades[index].antireversion_parity();
        index += 1;
    }
    res
}

const fn left_complement_parities<const N: usize>(
    blades: &Blades<N>,
) -> [i8; 2_usize.pow((N) as u32)] {
    let mut res = [0; 2_usize.pow((N) as u32)];
    let mut index = 0;
    while index < 2_usize.pow(N as u32) {
        res[index] = blades[index].product_sorting_parity(&blades[index].not());
        index += 1;
    }
    res
}

const fn right_complement_parities<const N: usize>(
    blades: &Blades<N>,
) -> [i8; 2_usize.pow((N) as u32)] {
    let mut res = [0; 2_usize.pow((N) as u32)];
    let mut index = 0;
    while index < 2_usize.pow(N as u32) {
        res[index] = blades[index].not().product_sorting_parity(&blades[index]);
        index += 1;
    }
    res
}

const fn bulk_mask<const N: usize>(
    blades: &Blades<N>,
    r: usize,
) -> [bool; 2_usize.pow((N) as u32)] {
    let mut projective_blades_arr = [false; N];
    let mut index = 0;
    while index < N {
        if index >= N.saturating_sub(r) {
            projective_blades_arr[index] = true;
        }
        index += 1;
    }
    let projective_blades = BladeEncoding::new(projective_blades_arr);

    let mut res = [false; 2_usize.pow((N) as u32)];

    let mut index = 0;
    while index < 2_usize.pow(N as u32) {
        if blades[index].and(&projective_blades).all_false() {
            // no projective basis vector included in blades[index] => it is part of the bulk
            res[index] = true;
        }
        index += 1;
    }

    res
}

const fn weight_mask<const N: usize>(
    blades: &Blades<N>,
    r: usize,
) -> [bool; 2_usize.pow((N) as u32)] {
    let mut res = bulk_mask::<N>(blades, r);

    let mut index = 0;
    while index < 2_usize.pow(N as u32) {
        res[index] = !res[index];
        index += 1;
    }

    res
}

const fn gprod_cayley_table<const N: usize>(signature: &[i8; N]) -> CayleyTable<N>
where
    [(); 2_usize.pow((N) as u32)]:,
{
    let mut table = [[None; 2_usize.pow(N as u32)]; 2_usize.pow(N as u32)];

    let blades = generate_blades::<N>();

    let mut row = 0;
    while row < 2_usize.pow(N as u32) {
        let mut col = 0;
        while col < 2_usize.pow(N as u32) {
            table[row][col] = blades[row].gprod_unit_blades(&blades[col], signature);

            col += 1;
        }
        row += 1;
    }

    table
}

const fn antigprod_cayley_table<const N: usize>(signature: &[i8; N]) -> CayleyTable<N>
where
    [(); 2_usize.pow((N) as u32)]:,
{
    let mut table = [[None; 2_usize.pow(N as u32)]; 2_usize.pow(N as u32)];

    let blades = generate_blades::<N>();

    let mut row = 0;
    while row < 2_usize.pow(N as u32) {
        let mut col = 0;
        while col < 2_usize.pow(N as u32) {
            table[row][col] = if let Some((sign, blade)) =
                (blades[col].not()).gprod_unit_blades(&(blades[row].not()), signature)
            {
                Some((sign, blade.not()))
            } else {
                None
            };
            col += 1;
        }
        row += 1;
    }

    table
}

const fn wedge_table_from_gprod_table<const N: usize>(
    gprod_table: &CayleyTable<N>,
    blades: &Blades<N>,
) -> CayleyTable<N>
where
    [(); 2_usize.pow((N) as u32)]:,
{
    let size = 2_usize.pow(N as u32);
    let mut wedge_table = [[None; 2_usize.pow(N as u32)]; 2_usize.pow(N as u32)];

    let mut row = 0;
    while row < size {
        let mut col = 0;
        while col < size {
            wedge_table[row][col] = if blades[row].and(&blades[col]).all_false() {
                // same as the geometric product if the two bases dont contain any of the same basis vector
                gprod_table[row][col]
            } else {
                // None otherwise
                None
            };
            col += 1;
        }
        row += 1;
    }

    wedge_table
}

const fn antiwedge_table_from_antigprod_table<const N: usize>(
    gprod_table: &CayleyTable<N>,
    blades: &Blades<N>,
) -> CayleyTable<N>
where
    [(); 2_usize.pow((N) as u32)]:,
{
    let size = 2_usize.pow(N as u32);
    let mut wedge_table = [[None; 2_usize.pow(N as u32)]; 2_usize.pow(N as u32)];

    let mut row = 0;
    while row < size {
        let mut col = 0;
        while col < size {
            wedge_table[row][col] = if (blades[row].not()).and(&(blades[col].not())).all_false() {
                // same as the antigeometric product if the two inverse bases do contain any of the same basis vector
                gprod_table[row][col]
            } else {
                // None otherwise
                None
            };
            col += 1;
        }
        row += 1;
    }

    wedge_table
}

/// returns the index of the combination in blades
const fn blade_to_index<const N: usize>(combination: &BladeEncoding<N>, blades: &Blades<N>) -> usize
where
    [(); 2_usize.pow((N) as u32)]:,
{
    let mut index = 0;
    while index < 2_usize.pow(N as u32) {
        if combination.is_equal(&blades[index]) {
            break;
        }
        index += 1;
    }
    index
}

/// mapping from index to index of dual blade in blades
const fn dual_indices<const N: usize>(blades: &Blades<N>) -> [usize; 2_usize.pow(N as u32)] {
    let mut res = [0; 2_usize.pow(N as u32)];
    let mut index = 0;
    while index < 2_usize.pow(N as u32) {
        res[index] = blade_to_index(&blades[index].not(), &blades);
        index += 1;
    }
    res
}

const fn index_table<const N: usize>(
    input_table: &CayleyTable<N>,
    blades: &Blades<N>,
) -> IndexTable<N>
where
    [(); 2_usize.pow((N) as u32)]:,
{
    let mut res = [[None; 2_usize.pow(N as u32)]; 2_usize.pow(N as u32)];

    let mut index_a = 0;
    while index_a < 2_usize.pow(N as u32) {
        let mut index_b = 0;
        while index_b < 2_usize.pow(N as u32) {
            if let Some((sig, blade)) = input_table[index_a][index_b] {
                res[index_a][index_b] = Some((sig, blade_to_index(&blade, blades)));
            }
            index_b += 1;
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
    fn test_cayley_table() {
        println!("test clif:");
        let clif1 = Clif::<f32, 3, 0, 0>::new([0.0, 2.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
        let clif2 = Clif::<f32, 3, 0, 0>::new([0.0, 0.0, 2.0, 2.0, 0.0, 0.0, 0.0, 0.0]);
        let gp = clif2.grade_project::<1>();
        let res = clif1.gprod(&clif2);
        let d = clif1.dot(&clif2);
        println!("{:?}", clif1.coefs);
        println!("{:?}", clif2.coefs);
        println!("{:?}", res.coefs);
        println!("{:?}", gp.coefs);
        println!("{:?}", d);

        //let cl = Clif::<3, 0, 1>::zero();

        println!("N");
        println!("{}\n", Clif::<f32, 3, 0, 1>::N);
        println!("DIM");
        println!("{}\n", Clif::<f32, 3, 0, 1>::DIM);
        println!("SIGNATURE");
        println!("{:?}\n", Clif::<f32, 3, 0, 1>::SIGNATURE);
        println!("BLADES");
        println!("{:?}\n", Clif::<f32, 3, 0, 1>::BLADES);
        println!("GRADE_OFFSETS");
        println!("{:?}\n", Clif::<f32, 3, 0, 1>::GRADE_OFFSETS);
        println!("REVERSION_SIGNS");
        println!("{:?}\n", Clif::<f32, 3, 0, 1>::REVERSION_SIGNS);
        println!("ANTIREVERSION_SIGNS");
        println!("{:?}\n", Clif::<f32, 3, 0, 1>::ANTIREVERSION_SIGNS);
        println!("LEFT_COMPLEMENT_SIGNS");
        println!("{:?}\n", Clif::<f32, 3, 0, 1>::LEFT_COMPLEMENT_SIGNS);
        println!("RIGHT_COMPLEMENT_SIGNS");
        println!("{:?}\n", Clif::<f32, 3, 0, 1>::RIGHT_COMPLEMENT_SIGNS);
        println!("DUAL_INDICES");
        println!("{:?}\n", Clif::<f32, 3, 0, 1>::DUAL_INDICES);

        println!("gprod cayley table:");
        display_table(&Clif::<f32, 3, 0, 1>::GPROD_CAYLEY_TABLE);
        println!("");

        println!("anti gprod cayley table:");
        display_table(&Clif::<f32, 3, 0, 1>::ANTIGPROD_CAYLEY_TABLE);
        println!("");

        println!("wedge cayley table:");
        display_table(&Clif::<f32, 3, 0, 1>::WEDGE_CAYLEY_TABLE);
        println!("");

        println!("antiwedge cayley table:");
        display_table(&Clif::<f32, 3, 0, 1>::ANTIWEDGE_CAYLEY_TABLE);
        println!("");

        println!("gprod index table:");
        display_table(&Clif::<f32, 3, 0, 1>::GPROD_INDEX_TABLE);
        println!("");

        println!("");
        assert_eq!(true, true);
    }
}
