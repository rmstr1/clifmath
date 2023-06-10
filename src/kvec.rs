use crate::clif::Clif;
use crate::combinatorics::binomial;

// --- Traits for constraining const generics
pub struct Assert<const COND: bool> {}

pub trait IsTrue {}

impl IsTrue for Assert<true> {}
// ---

type KBladeCoefs<const N: usize, const K: usize> = [f32; binomial(N, K)];

#[derive(Copy, Clone, Debug)]
pub struct KVec<const K: usize, const P: usize, const Q: usize, const R: usize>
where
    [(); binomial(P + Q + R, K)]:,
    Assert<{ K <= P + Q + R }>: IsTrue,
{
    pub coefs: KBladeCoefs<{ P + Q + R }, K>,
}

impl<const K: usize, const P: usize, const Q: usize, const R: usize> KVec<K, P, Q, R>
where
    [(); 2_usize.pow((P + Q + R) as u32)]:,
    [(); P + Q + R + 1]:,
    [(); binomial(P + Q + R, K)]:,
    Assert<{ K <= P + Q + R }>: IsTrue,
{
    #[inline]
    pub const fn new(coefs: KBladeCoefs<{ P + Q + R }, K>) -> Self {
        Self { coefs }
    }

    #[inline]
    pub const fn zero() -> Self {
        Self::new([0.0; binomial(P + Q + R, K)])
    }

    #[inline]
    pub fn dot(&self, other: Self) -> f32 {
        let mut sum = 0.0;
        for index in 0..binomial(P + Q + R, K) {
            if let Some((sign, _)) = Clif::<P, Q, R>::GPROD_CAYLEY_TABLE[index][index] {
                let prod = self.coefs[index] * other.coefs[index];
                if sign > 0 {
                    sum += prod;
                } else {
                    sum -= prod;
                }
            }
        }
        sum
    }

    #[inline]
    pub fn wedge<const K2: usize>(&self, other: KVec<K2, P, Q, R>) -> KVec<{ K + K2 }, P, Q, R>
    where
        [(); binomial(P + Q + R, K2)]:,
        [(); binomial(P + Q + R, K + K2)]:,
        Assert<{ K2 <= P + Q + R }>: IsTrue,
        Assert<{ K + K2 <= P + Q + R }>: IsTrue,
    {
        let grade_offset_res: usize = Clif::<P, Q, R>::GRADE_OFFSETS[K + K2];
        let grade_offset_self: usize = Clif::<P, Q, R>::GRADE_OFFSETS[K];
        let grade_offset_other: usize = Clif::<P, Q, R>::GRADE_OFFSETS[K2];

        let mut res = [0.0; binomial(P + Q + R, K + K2)];

        for index_self in 0..binomial(P + Q + R, K) {
            for index_other in 0..binomial(P + Q + R, K2) {
                if let Some((sign, blade_index)) = Clif::<P, Q, R>::WEDGE_INDEX_TABLE
                    [index_self + grade_offset_self][index_other + grade_offset_other]
                {
                    let prod = self.coefs[index_self] * other.coefs[index_other];
                    if sign > 0 {
                        res[blade_index - grade_offset_res] += prod;
                    } else {
                        res[blade_index - grade_offset_res] -= prod;
                    }
                }
            }
        }

        KVec::<{ K + K2 }, P, Q, R>::new(res)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_dot_product() {
        println!("test clif:");
        let vec1 = KVec::<1, 3, 0, 0>::new([1.0, 2.0, 3.0]);
        let vec2 = KVec::<1, 3, 0, 0>::new([4.0, 5.0, 6.0]);
        assert!(vec1.dot(vec2) == 1.0 * 4.0 + 2.0 * 5.0 + 3.0 * 6.0);
    }

    #[test]
    fn test_wedge_product() {
        println!("test clif:");
        let vec1 = KVec::<1, 3, 0, 0>::new([2.0, 0.0, 0.0]);
        let vec2 = KVec::<1, 3, 0, 0>::new([0.0, 2.0, 0.0]);
        let vec3 = KVec::<1, 3, 0, 0>::new([0.0, 0.0, 2.0]);
        let bv12 = vec1.wedge(vec2);
        assert!(bv12.coefs == [4.0, 0.0, 0.0]);
        let bv13 = vec1.wedge(vec3);
        assert!(bv13.coefs == [0.0, 4.0, 0.0]);
        let bv32 = vec3.wedge(vec2);
        assert!(bv32.coefs == [0.0, 0.0, -4.0]);
    }
}
