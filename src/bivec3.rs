use std::ops::Neg;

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
    pub const fn new(x: f32, y: f32, z: f32) -> Self {
        Self { x, y, z }
    }
}

impl Neg for Bivec3 {
    type Output = Self;

    #[inline]
    fn neg(self) -> Self {
        Self::new(self.x * -1.0, self.y * -1.0, self.z * -1.0)
    }
}
