use crate::clif::Clif;
use crate::combinatorics::binomial;

type KBladeCoefs<const N: usize, const K: usize> = [f32; binomial(N, K)];

#[derive(Copy, Clone, Debug)]
pub struct KVec<const K: usize, const P: usize, const Q: usize, const R: usize>
where
    [(); binomial(P + Q + R, K)]:,
{
    pub coefs: KBladeCoefs<{ P + Q + R }, K>,
}

impl<const K: usize, const P: usize, const Q: usize, const R: usize> KVec<K, P, Q, R>
where
    [(); binomial(P + Q + R, K)]:,
    [(); 2_usize.pow((P + Q + R) as u32)]:,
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
}
