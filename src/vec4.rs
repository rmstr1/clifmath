use super::vecn::VecN;

pub type Vec4 = VecN<4>;

#[inline]
pub fn vec4(x: f32, y: f32, z: f32, t: f32) -> Vec4 {
    Vec4::new([x, y, z, t])
}
