use super::blade_encoding::BladeEncoding;

/// Computes the binomial coefficient n over k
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

/// Computes the parity of reverting a permutation of n elements with neighbour-swaps.
/// i.e. returns 1 if the permutation can be reverted in an even number of neighbour-swaps,
/// -1 if it can be reverted in an odd number of neighbour-swaps.
pub(crate) const fn reversion_parity(n: usize) -> i8 {
    if ((n as i32 - 1) * n as i32 / 2) % 2 == 0 {
        1
    } else {
        -1
    }
}

/// Generates a list of all K-Blades of dimension N, in "cool-lex" order
/// Ruskey, F., Williams, A. (2005). Generating Blades by Prefix Shifts.
/// In: Wang, L. (eds) Computing and Combinatorics. COCOON 2005.
/// Lecture Notes in Computer Science, vol 3595. Springer, Berlin, Heidelberg.
/// https://doi.org/10.1007/11533719_58
pub(crate) const fn generate_combinations_cool_lex_order<const N: usize, const K: usize>(
) -> [BladeEncoding<N>; binomial(N, K)] {
    let mut res = [BladeEncoding::<N>::empty(); binomial(N, K)];
    let mut state = [false; N];

    let mut x = 0;
    let mut y = 0;

    let mut index = 0;
    while index < K {
        state[index] = true;
        index += 1;
    }

    let mut index = 0;
    while index < binomial(N, K) {
        res[index] = BladeEncoding::new(state);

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

/// returns array of K-Blades for a basis of dimension N (i.e. choose K of N basis vectors, for K = 0..=N)
/// ordered by ascending K, and in "cool-lex" order for combinations of the same K;
/// TODO: lexicographical order?
/// TODO: use insertion sort, u32::count_ones, u32::leading_zeroes to sort array lexicographically
pub(crate) const fn generate_blades<const N: usize>() -> [BladeEncoding<N>; 2_usize.pow(N as u32)] {
    let mut res = [BladeEncoding::<N>::empty(); 2_usize.pow(N as u32)];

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
                res[index] = BladeEncoding::new(state);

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
            // just invert the blade at the dual index;
            let mut subindex = 0;
            while subindex < n_combinations_in_grade {
                res[index] = res[2_usize.pow(N as u32) - 1 - index].not();

                subindex += 1;
                index += 1;
            }
        }

        grade += 1;
    }

    res
}
