use crate::combinatorics::*;

pub type Coefs<const N: usize> = [f32; 2_usize.pow((N) as u32)];

pub type Combinations<const N: usize> = [[bool; N]; 2_usize.pow(N as u32)];

pub type CayleyTable<const N: usize> =
    [[Option<(i8, [bool; N])>; 2_usize.pow((N) as u32)]; 2_usize.pow((N) as u32)];

pub type IndexTable<const N: usize> =
    [[Option<(i8, usize)>; 2_usize.pow((N) as u32)]; 2_usize.pow((N) as u32)];

pub struct Clif<const P: usize, const Q: usize, const R: usize>
where
    [(); 2_usize.pow((P + Q + R) as u32)]:,
{
    pub coefs: Coefs<{ P + Q + R }>,
}

impl<const P: usize, const Q: usize, const R: usize> Clif<P, Q, R>
where
    [(); 2_usize.pow((P + Q + R) as u32)]:,
    [[(); 2_usize.pow((P + Q + R) as u32)]; 2_usize.pow((P + Q + R) as u32)]:,
{
    pub const N: usize = P + Q + R;
    pub const DIM: usize = 2_usize.pow((P + Q + R) as u32);
    pub const SIGNATURE: [i8; P + Q + R] = signature(P, Q, R);
    pub const COMBINATIONS: Combinations<{ P + Q + R }> = generate_subsets::<{ P + Q + R }>();

    pub const GPROD_CAYLEY_TABLE: CayleyTable<{ P + Q + R }> =
        gprod_cayley_table::<{ P + Q + R }>(&Self::SIGNATURE);
    pub const GPROD_INDEX_TABLE: IndexTable<{ P + Q + R }> =
        index_table::<{ P + Q + R }>(&Self::GPROD_CAYLEY_TABLE, &Self::COMBINATIONS);
    pub const ANTIGPROD_CAYLEY_TABLE: CayleyTable<{ P + Q + R }> =
        dualize_table::<{ P + Q + R }>(&Self::GPROD_CAYLEY_TABLE);
    pub const ANTIGPROD_INDEX_TABLE: IndexTable<{ P + Q + R }> =
        index_table::<{ P + Q + R }>(&Self::ANTIGPROD_CAYLEY_TABLE, &Self::COMBINATIONS);

    pub const WEDGE_CAYLEY_TABLE: CayleyTable<{ P + Q + R }> =
        wedge_table_from_gprod_table::<{ P + Q + R }>(
            &Self::GPROD_CAYLEY_TABLE,
            &Self::COMBINATIONS,
        );
    pub const WEDGE_INDEX_TABLE: IndexTable<{ P + Q + R }> =
        index_table::<{ P + Q + R }>(&Self::WEDGE_CAYLEY_TABLE, &Self::COMBINATIONS);
    pub const ANTIWEDGE_CAYLEY_TABLE: CayleyTable<{ P + Q + R }> =
        dualize_table::<{ P + Q + R }>(&Self::WEDGE_CAYLEY_TABLE);
    pub const ANTIWEDGE_INDEX_TABLE: IndexTable<{ P + Q + R }> =
        index_table::<{ P + Q + R }>(&Self::ANTIWEDGE_CAYLEY_TABLE, &Self::COMBINATIONS);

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

pub const fn gprod_cayley_table<const N: usize>(signature: &[i8; N]) -> CayleyTable<N>
where
    [(); 2_usize.pow((N) as u32)]:,
{
    let mut table = [[None; 2_usize.pow(N as u32)]; 2_usize.pow(N as u32)];

    let combinations = generate_subsets::<N>();

    let mut row = 0;
    while row < 2_usize.pow(N as u32) {
        let mut col = 0;
        while col < 2_usize.pow(N as u32) {
            table[row][col] = gprod_unit_blades(&combinations[row], &combinations[col], signature);

            col += 1;
        }
        row += 1;
    }

    table
}

pub const fn dualize_table<const N: usize>(table: &CayleyTable<N>) -> CayleyTable<N>
where
    [(); 2_usize.pow((N) as u32)]:,
{
    let size = 2_usize.pow(N as u32);
    let mut dualized = [[None; 2_usize.pow(N as u32)]; 2_usize.pow(N as u32)];

    let mut row = 0;
    while row < size {
        let mut col = 0;
        while col < size {
            dualized[row][col] = if let Some((sign, blade)) = table[size - 1 - col][size - 1 - row]
            {
                Some((sign, not(&blade)))
            } else {
                None
            };
            col += 1;
        }
        row += 1;
    }

    dualized
}

pub const fn wedge_table_from_gprod_table<const N: usize>(
    gprod_table: &CayleyTable<N>,
    combinations: &Combinations<N>,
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
            wedge_table[row][col] = if all_false(&and(&combinations[row], &combinations[col])) {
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

/// returns the index of the combination in combinations
pub const fn combination_index_mapping<const N: usize>(
    combination: &[bool; N],
    combinations: &[[bool; N]; 2_usize.pow(N as u32)],
) -> usize {
    let mut index = 0;
    while index < 2_usize.pow(N as u32) {
        if is_equal(combination, &combinations[index]) {
            break;
        }
        index += 1;
    }
    index
}

pub const fn index_table<const N: usize>(
    input_table: &CayleyTable<N>,
    combinations: &Combinations<N>,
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
                res[index_a][index_b] =
                    Some((sig, combination_index_mapping(&blade, combinations)));
            }
            index_b += 1;
        }
        index_a += 1;
    }
    res
}

// TODO: Cayley table from signature
// https://en.wikipedia.org/wiki/Cayley_table
// note: the Cayley table of a group is an example of a latin square.

/// Display blade given in one-hot encoding as string
pub fn display_blade<const K: usize>(blade: &[bool; K]) -> String {
    let d: String = blade
        .iter()
        .enumerate()
        .filter_map(|(index, present)| {
            if *present {
                Some(format!("e{}", index))
            } else {
                None
            }
        })
        .collect();
    if d.len() == 0 {
        "1".to_owned()
    } else {
        d
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cayley_table() {
        println!("test clif:");
        //let clif1 = Clif::<3, 0, 1>::zero();
        //let clif2 = Clif::<3, 0, 1>::zero();
        //let gporod = clif1.gprod(&clif2);
        //let cl = Clif::<3, 0, 1>::zero();

        println!("{}", Clif::<3, 0, 1>::N);
        println!("{}", Clif::<3, 0, 1>::DIM);
        println!("{:?}", Clif::<3, 0, 1>::SIGNATURE);
        println!("{:?}", Clif::<3, 0, 1>::COMBINATIONS);

        for row in Clif::<3, 0, 1>::GPROD_CAYLEY_TABLE {
            for entry in row {
                let display = if let Some((sign, blade)) = entry {
                    if sign > 0 {
                        " ".to_string() + &display_blade(&blade)
                    } else {
                        "-".to_string() + &display_blade(&blade)
                    }
                } else {
                    "0".to_string()
                };
                print!("{: >11} ", display);
            }
            println!("");
        }

        println!("");
        println!("test index table:");

        for row in Clif::<3, 0, 1>::GPROD_INDEX_TABLE {
            for entry in row {
                let display = if let Some((sign, blade_index)) = entry {
                    if sign > 0 {
                        " ".to_string() + &blade_index.to_string()
                    } else {
                        "-".to_string() + &blade_index.to_string()
                    }
                } else {
                    "0".to_string()
                };
                print!("{: >3}  ", display);
            }
            println!("");
        }

        println!("");
        assert_eq!(true, true);
    }
}
