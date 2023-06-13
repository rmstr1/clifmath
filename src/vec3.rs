use super::bivec3::{bivec3, Bivec3};
use super::kvec::KVec;
use super::rotor3::Rotor3;

pub type Vec3 = KVec<1, 3, 0, 0>;

#[inline]
pub const fn vec3(x: f32, y: f32, z: f32) -> Vec3 {
    Vec3::new([x, y, z])
}

impl Vec3 {
    #[inline]
    pub fn x(&self) -> f32 {
        self.coefs[0]
    }

    #[inline]
    pub fn y(&self) -> f32 {
        self.coefs[1]
    }

    #[inline]
    pub fn z(&self) -> f32 {
        self.coefs[2]
    }

    #[inline]
    pub fn cross(self, other: Self) -> Self {
        vec3(
            self.coefs[1] * other.coefs[2] - self.coefs[2] * other.coefs[1],
            self.coefs[2] * other.coefs[0] - self.coefs[0] * other.coefs[2],
            self.coefs[0] * other.coefs[1] - self.coefs[1] * other.coefs[0],
        )
    }

    /// Rodrigues' rotation formula
    /// axis: unit vector along rotation axiy
    /// theta: rotation angle in rad [0.0, TAU), right hand rule
    #[inline]
    pub fn rotate_around(self, axis: Self, theta: f32) -> Self {
        self * theta.cos()
            + axis.cross(self) * theta.sin()
            + axis * axis.dot(self) * (1.0 - theta.cos())
    }

    /// Rodrigues' rotation formula
    /// axis: unit vector along rotation axiy
    /// theta: rotation angle in rad [0.0, TAU), right hand rule
    #[inline]
    pub fn rotate_by(self, rotor: &Rotor3) -> Self {
        rotor.rotate_vec3(self)
    }
}
