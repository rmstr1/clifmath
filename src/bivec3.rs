use std::ops::Mul;

#[derive(Copy, Clone, Debug, Default, PartialEq)]
pub struct Bivec3 {
    pub x: f32, // magnitude of e2e3
    pub y: f32, // magnitude of e3e1
    pub z: f32, // magnitude of e1e2
}

#[inline]
pub const fn bivec3(x: f32, y: f32, z: f32) -> Bivec3 {
    Bivec3::new(x, y, z)
}

impl Bivec3 {
    #[inline]
    pub const fn new(x: f32, y: f32, z: f32) -> Bivec3 {
        Bivec3 { x, y, z }
    }
}

impl Mul<f32> for Bivec3 {
    type Output = Bivec3;

    #[inline]
    fn mul(self, rhs: f32) -> Bivec3 {
        Bivec3 {
            x: self.x * rhs,
            y: self.y * rhs,
            z: self.z * rhs,
        }
    }
}
