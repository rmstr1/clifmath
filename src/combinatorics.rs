pub const fn factorial(n: u64) -> u64 {
    match n {
        0 | 1 => 1,
        2..=20 => factorial(n - 1) * n,
        _ => panic!(),
    }
}

pub const fn binomial(n: u64, k: u64) -> u64 {
    match (n, k) {
        (n, k) if n < k => panic!(),
        (_, k) if k == 0 => 1,
        (n, k) if k > (n / 2) => binomial(n, n - k),
        _ => n * binomial(n - 1, k - 1) / k,
    }
}

// TODO: Cayley table from signature
// https://en.wikipedia.org/wiki/Cayley_table
// note: the Cayley table of a group is an example of a latin square.

/// Display blade given in one-hot encoding as string
fn display_blade<const K: usize>(blade: &[bool; K]) -> String {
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

pub struct CombinationGenerator<const N: usize> {
    pub state: [bool; N],
    k: usize,
    x: usize,
    y: usize,
}

impl<const N: usize> CombinationGenerator<N> {
    pub const fn first(k: usize) -> Self {
        let mut initial_combination = [false; N];

        let mut index = 0;
        while index < k {
            initial_combination[index] = true;
            index += 1;
        }

        Self {
            k,
            state: initial_combination,
            x: 0,
            y: 0,
        }
    }

    // TODO: &mut cant be in const context
    pub fn next(&mut self) -> [bool; N] {
        let current_state = self.copy_state();
        if self.x == 0 {
            self.x = 1;
            self.state[self.k] = true;
            self.state[0] = false;
            return current_state;
        } else {
            if self.x >= N - 1 {
                return current_state;
                // TODO: mark end of iteration
            } else {
                self.state[self.x] = false;
                self.x += 1;
                self.state[self.y] = true;
                self.y += 1;

                if !self.state[self.x] {
                    self.state[self.x] = true;
                    self.state[0] = false;
                    if self.y > 1 {
                        self.x = 1;
                    }
                    self.y = 0;
                }

                return current_state;
            }
        }
    }

    pub const fn copy_state(&self) -> [bool; N] {
        let mut ret = [false; N];
        let mut index = 0;
        while index < N {
            ret[index] = self.state[index];
            index += 1;
        }
        ret
    }
}

/// returns array of one-hot encoded combinations of N elements in ascending number and (TODO: same-count order)
/// used for generating list of basis vector (ordered) combinations
/// e.g. [false, true, true] is e2e3,  [false, false, false] is 1, ...
///
/// TODO: check correctness
//const fn combinations<const N: usize, const N_OVER_K: usize>(k: usize) -> [[bool; N]; N_OVER_K] {
//    for i in range(N_OVER_K
//    ret
//}

/// returns array of one-hot encoded combinations of N elements in ascending number and (TODO: same-count order)
/// used for generating list of basis vector (ordered) combinations
/// e.g. [false, true, true] is e2e3,  [false, false, false] is 1, ...
///
/// TODO: check correctness
const fn subsets<const N: usize, const N_SQUARED: usize>() -> [[bool; N]; N_SQUARED] {
    let mut ret = [[false; N]; N_SQUARED];
    let mut index = 0;
    while index < N_SQUARED {
        //TODO::
        index += 1;
    }
    ret
}

/// Computes the sign and new blade for the geometric product between unit blades a and b,
/// where the blades are encoded by one-hot encoding of the basis vectors e1..eN
///
/// returns Some<(sign, new blade)> if the new blade has grade <= N and the sign is nonzero, None otherwise.
///
/// TODO: Use more oerformant variant of this without the checks?
pub const fn compute_unit_blade_geometric_product<const N: usize>(
    a: [bool; N],
    b: [bool; N],
    signature: &[i8; N],
) -> Option<(i8, [bool; N])> {
    if count_entries(a) + count_entries(b) > N {
        return None;
    }

    let duplicate_basis_elements = and(a, b);
    let a_sub_b = sub(a, b); // non-dublicate basis vectors in a;
    let b_sub_a = sub(b, a); // non-dublicate basis vectors in b;

    let signature_sign = prod_masked(signature, duplicate_basis_elements);
    if signature_sign == 0 {
        return None;
    }

    // count the permutations for a and b that are necessary to align the same basis vectors for the geometric product
    let a_permutations_count = sum_masked(&cumsum_from_left(a_sub_b), duplicate_basis_elements);
    let b_permutations_count = sum_masked(&cumsum_from_right(b_sub_a), duplicate_basis_elements);

    let permutations_sign = (-1_i8).pow(a_permutations_count + b_permutations_count); // even permutations: +1, odd permutations: -1

    // count permutations to get new blade basis vector into canonical form
    let new_blade_permutations_count = sum_masked(&cumsum_from_right(a_sub_b), b_sub_a);
    let new_blade_permutations_sign = (-1_i8).pow(new_blade_permutations_count);

    let sign = signature_sign * permutations_sign * new_blade_permutations_sign;

    let new_blade = and(a_sub_b, b_sub_a); // non-duplicate basis vectors

    Some((sign, new_blade))
}

const fn count_entries<const N: usize>(a: [bool; N]) -> usize {
    let mut index = 0;
    let mut count = 0;
    while index < N {
        count += a[index] as usize;
        index += 1;
    }
    count
}

const fn and<const N: usize>(a: [bool; N], b: [bool; N]) -> [bool; N] {
    let mut ret = [false; N];
    let mut index = 0;
    while index < N {
        ret[index] = a[index] && b[index];
        index += 1;
    }
    ret
}

const fn not<const N: usize>(a: [bool; N]) -> [bool; N] {
    let mut ret = [false; N];
    let mut index = 0;
    while index < N {
        ret[index] = !a[index];
        index += 1;
    }
    ret
}

const fn or<const N: usize>(a: [bool; N], b: [bool; N]) -> [bool; N] {
    not(and(not(a), not(b)))
}

const fn xor<const N: usize>(a: [bool; N], b: [bool; N]) -> [bool; N] {
    and(or(a, b), not(and(a, b)))
}

const fn sub<const N: usize>(a: [bool; N], b: [bool; N]) -> [bool; N] {
    and(a, not(b))
}

const fn cumsum_from_left<const N: usize>(a: [bool; N]) -> [u32; N] {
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

const fn cumsum_from_right<const N: usize>(a: [bool; N]) -> [u32; N] {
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

const fn sum_masked<const N: usize>(a: &[u32; N], mask: [bool; N]) -> u32 {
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

const fn prod_masked<const N: usize>(a: &[i8; N], mask: [bool; N]) -> i8 {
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

/*pub const fn compute_clifford_algebra_cayley_table_from_signature<const N: usize>(
    signature: &[i8; N],
) -> [[(i8, u16); N]; N] {
    let mut table = [[(0, 0); N]; N];
    let mut index_a = 0;
    let mut index_b = 0;

    let a = [0_u16; N * N]; // needs feature(generic_const_exprs)
    let b = [0_u16; N * N]; // needs feature(generic_const_exprs)

    while index_a < N {
        while index_b < N {
            // TODO
            index_b += 1;
        }
        index_a += 1
    }

    table
}*/

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_combinations() {
        const N: usize = 5;
        const K: usize = 3;
        let mut combination_generator = CombinationGenerator::<N>::first(K);

        let index = 0;
        for _ in 0..binomial(N as u64, K as u64) as usize {
            let combinantion = combination_generator.next();
            println!("{}", display_blade(&combinantion));
        }
        assert_eq!(true, true);
    }
}
