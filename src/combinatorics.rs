pub const fn factorial(n: u64) -> u64 {
    match n {
        0 | 1 => 1,
        2..=20 => factorial(n - 1) * n,
        _ => panic!(),
    }
}

pub const fn binomial(n: usize, mut k: usize) -> usize {
    if k > n {
        return 0;
    };
    if (k == 0) || (k == n) {
        return 1;
    };
    if 2 * k > n {
        k = n - k
    };

    let mut b = n - k + 1;
    let mut f = b;

    let mut j = 2;
    while j <= k {
        f += 1;

        b *= f;
        b /= j;

        j += 1;
    }

    b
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

/// generate list of all combinations N oder k, in "cool-lex" order
/// Ruskey, F., Williams, A. (2005). Generating Combinations by Prefix Shifts. In: Wang, L. (eds) Computing and Combinatorics. COCOON 2005. Lecture Notes in Computer Science, vol 3595. Springer, Berlin, Heidelberg. https://doi.org/10.1007/11533719_58
/// TODO: remove N_OVER_K generic parameter when feature generic_const_exprs is stabilized
pub const fn generate_combinations<const N: usize, const K: usize>() -> [[bool; N]; binomial(N, K)]
{
    let mut ret = [[false; N]; binomial(N, K)];
    let mut state = [false; N];

    let mut index = 0;
    while index < K {
        state[index] = true;
        index += 1;
    }
    let mut x = 0;
    let mut y = 0;

    let mut index = 0;
    while index < binomial(N, K) {
        ret[index] = state;

        if x == 0 {
            x = 1;
            state[K] = true;
            state[0] = false;
        } else {
            if x >= N - 1 {
                // TODO: mark end of iteration
            } else {
                state[x] = false;
                x += 1;
                state[y] = true;
                y += 1;

                if !state[x] {
                    state[x] = true;
                    state[0] = false;
                    if y > 1 {
                        x = 1;
                    }
                    y = 0;
                }
            }
        }
        index += 1;
    }
    ret
}

/// returns array of one-hot encoded combinations of N elements in ascending length, and in "cool-lex" order for combinations of the same length;
/// TODO: lexicographical order
pub const fn generate_subsets<const N: usize>() -> [[bool; N]; 2_usize.pow(N as u32)] {
    let mut ret = [[false; N]; 2_usize.pow(N as u32)];

    let mut index = 0;
    let mut grade = 0;

    while grade <= N {
        let n_combinations_in_grade = binomial(N, grade);
        if grade <= N / 2 {
            let mut state = [false; N];
            let mut x = 0;
            let mut y = 0;

            // init first vector of grade
            let mut j = 0;
            while j < grade {
                state[j] = true;
                j += 1;
            }

            let mut subindex = 0;
            while subindex < n_combinations_in_grade {
                ret[index] = state;

                if x == 0 {
                    x = 1;
                    state[grade] = true;
                    state[0] = false;
                } else {
                    if x >= N - 1 {
                        // TODO: mark end of iteration
                    } else {
                        state[x] = false;
                        x += 1;
                        state[y] = true;
                        y += 1;

                        if !state[x] {
                            state[x] = true;
                            state[0] = false;
                            if y > 1 {
                                x = 1;
                            }
                            y = 0;
                        }
                    }
                }
                subindex += 1;
                index += 1;
            }
        } else {
            // for second half of the grades, invert the elements at inverse index;
            // then we naturally get the index of the anti-blade as TWO_POW_N - 1 - index
            // TODO: or revert order per-blade?
            // TODO: middle-grade anti-blade for even N?
            let mut subindex = 0;
            while subindex < n_combinations_in_grade {
                ret[index] = not(&ret[2_usize.pow(N as u32) - 1 - index]);

                subindex += 1;
                index += 1;
            }
        }

        grade += 1;
    }

    ret
}

/// Computes the sign and new blade for the geometric product between unit blades a and b,
/// where the blades are encoded by one-hot encoding of the basis vectors e1..eN
///
/// returns Some<(sign, new blade)> if the new blade has grade <= N and the sign is nonzero, None otherwise.
///
/// TODO: Use more performant variant of this without the checks?
pub const fn compute_unit_blade_geometric_product<const N: usize>(
    a: &[bool; N],
    b: &[bool; N],
    signature: &[i8; N],
) -> Option<(i8, [bool; N])> {
    let duplicate_basis_elements = and(a, b);
    let a_sub_b = sub(a, b); // non-dublicate basis vectors in a;
    let b_sub_a = sub(b, a); // non-dublicate basis vectors in b;

    let signature_sign = prod_masked(signature, &duplicate_basis_elements);
    if signature_sign == 0 {
        return None;
    }

    // count the permutations for a and b that are necessary to align the same basis vectors for the geometric product:
    // i.e. count the how often each e_i of a needs to be moved to the right to match the duplicate e_i of b,
    let a_permutations_count = sum_masked(&cumsum_from_right(&a_sub_b), &duplicate_basis_elements);
    // and count the how often each e_i of b needs to be moved to the left to match the duplicate e_i of a
    let b_permutations_count = sum_masked(
        &saturating_sub(&cumsum_from_left(&b), 1),
        &duplicate_basis_elements,
    );

    // and sum the permutations. if the number of permutations is odd, the sign is -1.
    let permutations_sign = (-1_i8).pow(a_permutations_count + b_permutations_count); // even permutations: +1, odd permutations: -1

    // count permutations to get new blade basis vector into canonical form
    // i.e. count hof many times each e_i of b needs to be moved to the left to get to its canonical position
    let sort_remaining_basis_vecrots_permutations_count =
        sum_masked(&cumsum_from_right(&a_sub_b), &b_sub_a);
    let sort_remaining_sign = (-1_i8).pow(sort_remaining_basis_vecrots_permutations_count);

    let sign = signature_sign * permutations_sign * sort_remaining_sign;

    let new_blade = or(&a_sub_b, &b_sub_a); // non-duplicate basis vectors

    Some((sign, new_blade))
}

const fn and<const N: usize>(a: &[bool; N], b: &[bool; N]) -> [bool; N] {
    let mut ret = [false; N];
    let mut index = 0;
    while index < N {
        ret[index] = a[index] && b[index];
        index += 1;
    }
    ret
}

const fn not<const N: usize>(a: &[bool; N]) -> [bool; N] {
    let mut ret = [false; N];
    let mut index = 0;
    while index < N {
        ret[index] = !a[index];
        index += 1;
    }
    ret
}

const fn or<const N: usize>(a: &[bool; N], b: &[bool; N]) -> [bool; N] {
    not(&and(&not(a), &not(b)))
}

const fn sub<const N: usize>(a: &[bool; N], b: &[bool; N]) -> [bool; N] {
    and(a, &not(b))
}

const fn cumsum_from_left<const N: usize>(a: &[bool; N]) -> [u32; N] {
    let mut ret = [0; N];
    let mut index = 0;
    let mut cumsum = 0;
    while index < N {
        cumsum += a[index] as u32;
        ret[index] = cumsum;
        index += 1;
    }
    ret
}

const fn cumsum_from_right<const N: usize>(a: &[bool; N]) -> [u32; N] {
    let mut ret = [0; N];
    let mut index = 0;
    let mut cumsum = 0;
    while index < N {
        cumsum += a[(N - 1) - index] as u32;
        ret[(N - 1) - index] = cumsum;
        index += 1;
    }
    ret
}

const fn saturating_sub<const N: usize>(a: &[u32; N], rhs: u32) -> [u32; N] {
    let mut ret = [0; N];
    let mut index = 0;
    while index < N {
        ret[index] = a[index].saturating_sub(rhs);
        index += 1;
    }
    ret
}

const fn sum_masked<const N: usize>(a: &[u32; N], mask: &[bool; N]) -> u32 {
    let mut sum = 0;
    let mut index = 0;
    while index < N {
        if mask[index] {
            sum += a[index];
        }
        index += 1;
    }
    sum
}

const fn prod_masked<const N: usize>(a: &[i8; N], mask: &[bool; N]) -> i8 {
    let mut prod = 1;
    let mut index = 0;
    while index < N {
        if mask[index] {
            prod *= a[index];
        }
        index += 1;
    }
    prod
}

const fn is_equal<const N: usize>(a: &[bool; N], b: &[bool; N]) -> bool {
    let mut index = 0;
    while index < N {
        if a[index] != b[index] {
            return false;
        }
        index += 1;
    }
    true
}

const fn all_false<const N: usize>(a: &[bool; N]) -> bool {
    is_equal(a, &[false; N])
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

pub type Coefs<const N: usize> = [f32; 2_usize.pow((N) as u32)];

pub type Combinations<const N: usize> = [[bool; N]; 2_usize.pow(N as u32)];

pub type CayleyTable<const N: usize> =
    [[Option<(i8, [bool; N])>; 2_usize.pow((N) as u32)]; 2_usize.pow((N) as u32)];

pub type IndexTable<const N: usize> =
    [[Option<(i8, usize)>; 2_usize.pow((N) as u32)]; 2_usize.pow((N) as u32)];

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
            table[row][col] = compute_unit_blade_geometric_product(
                &combinations[row],
                &combinations[col],
                signature,
            );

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

pub const fn index_table<const N: usize>(
    input_table: &CayleyTable<N>,
    combinations: &Combinations<N>,
) -> IndexTable<N>
where
    [(); 2_usize.pow((N) as u32)]:,
{
    let mut ret = [[None; 2_usize.pow(N as u32)]; 2_usize.pow(N as u32)];

    let mut index_a = 0;
    while index_a < 2_usize.pow(N as u32) {
        let mut index_b = 0;
        while index_b < 2_usize.pow(N as u32) {
            if let Some((sig, blade)) = input_table[index_a][index_b] {
                ret[index_a][index_b] =
                    Some((sig, combination_index_mapping(&blade, combinations)));
            }
            index_b += 1;
        }
        index_a += 1;
    }
    ret
}

#[cfg(test)]
mod tests {
    use super::*;

    //#[test]
    //fn test_combinations() {
    //    println!("test generate_combinations:");
    //    const N: usize = 5;
    //    const K: usize = 3;
    //
    //    let combinations = generate_combinations::<N, { binomial(N as u64, K as u64) as usize }>(K);
    //    for combination in combinations {
    //        println!("{}", display_blade(&combination));
    //    }
    //
    //    assert_eq!(true, true);
    //}

    //#[test]
    //fn test_subsets() {
    //    println!("test generate_subsets:");
    //    const N: usize = 4;
    //
    //    let combinations = generate_subsets::<N, { 2_usize.pow(N as u32) }>();
    //    for combination in combinations {
    //        //println!("{}", display_blade(&combination));
    //        print!("{: >10} ", display_blade(&combination));
    //    }
    //
    //    println!("");
    //    assert_eq!(true, true);
    //}

    #[test]
    fn test_cayley_table() {
        println!("test generate_subsets:");
        const N: usize = 4;
        let signature = [1, 1, 1, 0]; //[1; N]

        let combinations = generate_subsets::<N>();
        for combination in combinations {
            //println!("{}", display_blade(&combination));
            print!("{: >11} ", display_blade(&combination));
        }
        println!("");

        println!("test cayley table:");

        let table = gprod_cayley_table::<N>(&signature);

        if let Some((sign, blade)) = table[3][1] {
            print!("{: >3}", sign);
            print!("{: >3}  ", display_blade(&blade));
            println!("");
        }

        for row in table {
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
        let index_table = index_table(&table, &combinations);

        for row in index_table {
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
