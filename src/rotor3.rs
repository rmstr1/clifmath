use crate::bivec3::{bivec3, Bivec3};
use crate::mat3::Mat3;
use crate::vec3::{vec3, Vec3};
use std::ops::Mul;

//https://www.av8n.com/physics/rotations.htm

#[derive(Copy, Clone, Debug, Default, PartialEq)]
pub struct Rotor3 {
    s: f32,     // scalar part
    bv: Bivec3, // bivector part
}

#[inline]
pub const fn rotor3(s: f32, bv: Bivec3) -> Rotor3 {
    Rotor3::new(s, bv)
}

impl Rotor3 {
    #[inline]
    pub const fn new(s: f32, bv: Bivec3) -> Self {
        Self { s, bv }
    }

    /// axis: unit vector along rotation axis,
    /// theta: angle of rotation, [0, TAU), right hand rule
    #[inline]
    pub fn from_axis_and_theta(axis: Vec3, theta: f32) -> Self {
        let s = (theta / 2.0).cos();
        let v = axis * (theta / 2.0).sin();
        Self::new(s, bivec3(v.x, v.y, v.z))
    }

    #[inline]
    pub fn reverse(&self) -> Self {
        Rotor3 {
            s: self.s,
            bv: -self.bv,
        }
    }

    pub fn to_mat3(&self) -> Mat3 {
        let s = self.s.powi(2);
        let xx = self.bv.x.powi(2);
        let yy = self.bv.y.powi(2);
        let zz = self.bv.z.powi(2);

        let sx = self.s * self.bv.x;
        let sy = self.s * self.bv.y;
        let sz = self.s * self.bv.z;

        let xy = self.bv.x * self.bv.y;
        let yz = self.bv.y * self.bv.z;
        let zx = self.bv.z * self.bv.x;

        let col_x = vec3(s + xx - yy - zz, 2.0 * (sz + xy), -2.0 * (sy - zx));
        let col_y = vec3(-2.0 * (sz - xy), s - xx + yy - zz, 2.0 * (sx + yz));
        let col_z = vec3(2.0 * (sy + zx), -2.0 * (sx - yz), s - xx - yy + zz);

        Mat3::from_cols(col_x, col_y, col_z)
    }
}

/// composition of rotors
impl Mul for Rotor3 {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: Self) -> Self {
        Self {
            s: self.s * rhs.s - self.bv.x * rhs.bv.x - self.bv.y * rhs.bv.y - self.bv.z * rhs.bv.z,
            bv: bivec3(
                self.bv.x * rhs.s + self.s * rhs.bv.x + self.bv.y * rhs.bv.z - self.bv.z * rhs.bv.y,
                self.bv.y * rhs.s + self.s * rhs.bv.y - self.bv.x * rhs.bv.z + self.bv.z * rhs.bv.x,
                self.bv.z * rhs.s + self.s * rhs.bv.z + self.bv.x * rhs.bv.y - self.bv.y * rhs.bv.x,
            ),
        }
    }
}
