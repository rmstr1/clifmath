use super::{KVec, Motor4, Vec3};
use num_traits::{NumAssignRef, NumRef, Signed};

pub type Vec4<F> = KVec<F, 1, 4, 0, 0>;

#[inline]
pub fn vec4<F>(x: F, y: F, z: F, t: F) -> Vec4<F>
where
    F: Clone + NumRef + NumAssignRef + Signed,
{
    Vec4::new([x, y, z, t])
}
