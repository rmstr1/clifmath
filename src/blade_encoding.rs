use super::combinatorics::reversion_parity;
use std::string::ToString;

#[derive(Copy, Clone, Debug)]
pub struct BladeEncoding<const N: usize> {
    pub encoding: [bool; N],
}

impl<const N: usize> BladeEncoding<N> {
    pub const fn new(encoding: [bool; N]) -> Self {
        Self { encoding }
    }

    pub const fn empty() -> Self {
        Self::new([false; N])
    }

    pub const fn and(&self, other: &Self) -> Self {
        let mut res = [false; N];
        let mut index = 0;
        while index < N {
            res[index] = self.encoding[index] && other.encoding[index];
            index += 1;
        }
        Self::new(res)
    }

    pub const fn not(&self) -> Self {
        let mut res = [false; N];
        let mut index = 0;
        while index < N {
            res[index] = !self.encoding[index];
            index += 1;
        }
        Self::new(res)
    }

    pub const fn or(&self, other: &Self) -> Self {
        self.not().and(&other.not()).not()
        //not(&and(&not(self), &not(other)))
    }

    pub const fn sub(&self, other: &Self) -> Self {
        self.and(&other.not())
    }

    pub const fn is_equal(&self, other: &Self) -> bool {
        let mut index = 0;
        while index < N {
            if self.encoding[index] != other.encoding[index] {
                return false;
            }
            index += 1;
        }
        true
    }

    pub const fn all_false(&self) -> bool {
        self.is_equal(&Self::new([false; N]))
    }

    const fn cumsum_from_left(&self) -> [u32; N] {
        let mut res = [0; N];
        let mut index = 0;
        let mut cumsum = 0;
        while index < N {
            cumsum += self.encoding[index] as u32;
            res[index] = cumsum;
            index += 1;
        }
        res
    }

    const fn cumsum_from_right(&self) -> [u32; N] {
        let mut res = [0; N];
        let mut index = 0;
        let mut cumsum = 0;
        while index < N {
            cumsum += self.encoding[(N - 1) - index] as u32;
            res[(N - 1) - index] = cumsum;
            index += 1;
        }
        res
    }

    /// Computes the sign and new blade for the geometric product between unit blades a and b,
    /// where the blades are encoded as a fixed-lenght byte array with the nth byte representing the nth basis vector
    ///
    /// returns Some<(sign, new blade)> if the new blade has grade <= N and the sign is nonzero, None otherwise.
    ///
    /// TODO: Use more performant variant of this without the checks?
    pub const fn gprod_unit_blades(&self, b: &Self, signature: &[i8; N]) -> Option<(i8, Self)> {
        let duplicate_basis_elements = self.and(b);
        let a_sub_b = self.sub(b); // non-dublicate basis vectors in self;
        let b_sub_a = b.sub(self); // non-dublicate basis vectors in b;

        let signature_sign = prod_masked(signature, &duplicate_basis_elements);
        if signature_sign == 0 {
            return None;
        }

        // count the permutations for a and b that are necessary to align the same basis vectors for the geometric product:
        // i.e. count the how often each e_i of a needs to be moved to the right to match the duplicate e_i of b,
        let a_permutations_count =
            sum_masked(&a_sub_b.cumsum_from_right(), &duplicate_basis_elements);
        // and count the how often each e_i of b needs to be moved to the left to match the duplicate e_i of a
        let b_permutations_count = sum_masked(
            &saturating_sub(&b.cumsum_from_left(), 1),
            &duplicate_basis_elements,
        );

        // and sum the permutations. if the number of permutations is odd, the sign is -1.
        let permutations_sign = (-1_i8).pow(a_permutations_count + b_permutations_count); // even permutations: +1, odd permutations: -1

        // count permutations to get new blade basis vector into canonical form
        // i.e. count hof many times each e_i of b needs to be moved to the left to get to its canonical position
        let sort_remaining_sign = self.product_sorting_parity(b);

        let sign = signature_sign * permutations_sign * sort_remaining_sign;

        let new_blade = a_sub_b.or(&b_sub_a); // non-duplicate basis vectors

        Some((sign, new_blade))
    }

    pub const fn grade(&self) -> usize {
        let mut index = 0;
        let mut sum = 0;
        while index < N {
            if self.encoding[index] {
                sum += 1;
            }
            index += 1;
        }
        sum
    }

    pub const fn antigrade(&self) -> usize {
        N - self.grade()
    }

    pub const fn reversion_parity(&self) -> i8 {
        reversion_parity(self.grade())
    }

    pub const fn antireversion_parity(&self) -> i8 {
        reversion_parity(self.antigrade())
    }

    pub const fn product_sorting_parity(&self, other: &Self) -> i8 {
        let a_sub_b = self.sub(other);
        let b_sub_a = other.sub(self);
        let permutations_count = sum_masked(&a_sub_b.cumsum_from_right(), &b_sub_a);
        (-1_i8).pow(permutations_count)
    }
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

const fn sum_masked<const N: usize>(a: &[u32; N], mask: &BladeEncoding<N>) -> u32 {
    let mut sum = 0;
    let mut index = 0;
    while index < N {
        if mask.encoding[index] {
            sum += a[index];
        }
        index += 1;
    }
    sum
}

const fn prod_masked<const N: usize>(a: &[i8; N], mask: &BladeEncoding<N>) -> i8 {
    let mut prod = 1;
    let mut index = 0;
    while index < N {
        if mask.encoding[index] {
            prod *= a[index];
        }
        index += 1;
    }
    prod
}

impl<const N: usize> ToString for BladeEncoding<N> {
    fn to_string(&self) -> String {
        let d: String = self
            .encoding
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
}
