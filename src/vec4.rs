use super::kvec::KVec;

pub type Vec4 = KVec<1, 4, 0, 0>;

#[inline]
pub fn vec4(x: f32, y: f32, z: f32, t: f32) -> Vec4 {
    Vec4::new([x, y, z, t])
}
