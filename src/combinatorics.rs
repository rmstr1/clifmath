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

/// generate list of all combinations N oder k, in "cool-lex" order
/// Ruskey, F., Williams, A. (2005). Generating Combinations by Prefix Shifts. In: Wang, L. (eds) Computing and Combinatorics. COCOON 2005. Lecture Notes in Computer Science, vol 3595. Springer, Berlin, Heidelberg. https://doi.org/10.1007/11533719_58
/// TODO: remove N_OVER_K generic parameter when feature generic_const_exprs is stabilized
pub const fn generate_combinations<const N: usize, const K: usize>() -> [[bool; N]; binomial(N, K)]
{
    let mut res = [[false; N]; binomial(N, K)];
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
        res[index] = state;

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
    res
}

/// returns array of one-hot encoded combinations of N elements in ascending length, and in "cool-lex" order for combinations of the same length;
/// TODO: lexicographical order
pub const fn generate_subsets<const N: usize>() -> [[bool; N]; 2_usize.pow(N as u32)] {
    let mut res = [[false; N]; 2_usize.pow(N as u32)];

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
                res[index] = state;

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
                res[index] = not(&res[2_usize.pow(N as u32) - 1 - index]);

                subindex += 1;
                index += 1;
            }
        }

        grade += 1;
    }

    res
}

/// Computes the sign and new blade for the geometric product between unit blades a and b,
/// where the blades are encoded by one-hot encoding of the basis vectors e1..eN
///
/// returns Some<(sign, new blade)> if the new blade has grade <= N and the sign is nonzero, None otherwise.
///
/// TODO: Use more performant variant of this without the checks?
pub const fn gprod_unit_blades<const N: usize>(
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

pub const fn and<const N: usize>(a: &[bool; N], b: &[bool; N]) -> [bool; N] {
    let mut res = [false; N];
    let mut index = 0;
    while index < N {
        res[index] = a[index] && b[index];
        index += 1;
    }
    res
}

pub const fn not<const N: usize>(a: &[bool; N]) -> [bool; N] {
    let mut res = [false; N];
    let mut index = 0;
    while index < N {
        res[index] = !a[index];
        index += 1;
    }
    res
}

const fn or<const N: usize>(a: &[bool; N], b: &[bool; N]) -> [bool; N] {
    not(&and(&not(a), &not(b)))
}

const fn sub<const N: usize>(a: &[bool; N], b: &[bool; N]) -> [bool; N] {
    and(a, &not(b))
}

const fn cumsum_from_left<const N: usize>(a: &[bool; N]) -> [u32; N] {
    let mut res = [0; N];
    let mut index = 0;
    let mut cumsum = 0;
    while index < N {
        cumsum += a[index] as u32;
        res[index] = cumsum;
        index += 1;
    }
    res
}

const fn cumsum_from_right<const N: usize>(a: &[bool; N]) -> [u32; N] {
    let mut res = [0; N];
    let mut index = 0;
    let mut cumsum = 0;
    while index < N {
        cumsum += a[(N - 1) - index] as u32;
        res[(N - 1) - index] = cumsum;
        index += 1;
    }
    res
}

const fn saturating_sub<const N: usize>(a: &[u32; N], rhs: u32) -> [u32; N] {
    let mut res = [0; N];
    let mut index = 0;
    while index < N {
        res[index] = a[index].saturating_sub(rhs);
        index += 1;
    }
    res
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

pub const fn is_equal<const N: usize>(a: &[bool; N], b: &[bool; N]) -> bool {
    let mut index = 0;
    while index < N {
        if a[index] != b[index] {
            return false;
        }
        index += 1;
    }
    true
}

pub const fn all_false<const N: usize>(a: &[bool; N]) -> bool {
    is_equal(a, &[false; N])
}
