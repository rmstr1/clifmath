use crate::bivec3::{bivec3, Bivec3};
use crate::mat3::Mat3;
use crate::mat4::Mat4;
use crate::vec3::{vec3, Vec3};
use crate::vec4::vec4;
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

    /// plane: unit bivector defining the rotation plane,
    /// theta: angle of rotation, [0, TAU), right hand rule
    #[inline]
    pub fn from_plane_and_angle(plane: Bivec3, theta: f32) -> Self {
        Self::new((theta / 2.0).cos(), plane * (theta / 2.0).sin())
    }

    /// axis: unit vector along rotation axis,
    /// theta: angle of rotation, [0, TAU), right hand rule
    #[inline]
    pub fn from_axis_and_angle(axis: Vec3, theta: f32) -> Self {
        let v = axis * (theta / 2.0).sin();
        Self::new((theta / 2.0).cos(), bivec3(v.x, v.y, v.z))
    }

    #[inline]
    pub fn reverse(&self) -> Self {
        Rotor3 {
            s: self.s,
            bv: -self.bv,
        }
    }

    /// TODO: check correctness
    pub fn to_mat3(&self) -> Mat3 {
        let ss = self.s.powi(2);
        let aa = self.bv.yz.powi(2);
        let bb = self.bv.zx.powi(2);
        let cc = self.bv.xy.powi(2);

        let sa = self.s * self.bv.yz;
        let sb = self.s * self.bv.zx;
        let sc = self.s * self.bv.xy;

        let ab = self.bv.yz * self.bv.zx;
        let bc = self.bv.zx * self.bv.xy;
        let ca = self.bv.xy * self.bv.yz;

        let col_x = vec3(ss + aa - bb - cc, 2.0 * (sc + ab), -2.0 * (sb - ca));
        let col_y = vec3(-2.0 * (sc - ab), ss - aa + bb - cc, 2.0 * (sa + bc));
        let col_z = vec3(2.0 * (sb + ca), -2.0 * (sa - bc), ss - aa - bb + cc);

        Mat3::from_cols(col_x, col_y, col_z)
    }

    /// TODO: check correctness
    pub fn to_mat4(&self) -> Mat4 {
        let ss = self.s.powi(2);
        let aa = self.bv.yz.powi(2);
        let bb = self.bv.zx.powi(2);
        let cc = self.bv.xy.powi(2);

        let sa = self.s * self.bv.yz;
        let sb = self.s * self.bv.zx;
        let sc = self.s * self.bv.xy;

        let ab = self.bv.yz * self.bv.zx;
        let bc = self.bv.zx * self.bv.xy;
        let ca = self.bv.xy * self.bv.yz;

        let col_x = vec4(ss + aa - bb - cc, 2.0 * (sc + ab), -2.0 * (sb - ca), 0.0);
        let col_y = vec4(-2.0 * (sc - ab), ss - aa + bb - cc, 2.0 * (sa + bc), 0.0);
        let col_z = vec4(2.0 * (sb + ca), -2.0 * (sa - bc), ss - aa - bb + cc, 0.0);
        let col_t = vec4(0.0, 0.0, 0.0, 1.0);

        Mat4::from_cols([col_x, col_y, col_z, col_t])
    }

    /// Fast rotation without geometric product
    /// TODO: check correctness
    /// TODO: use bv, v wedge or commutator product instead of complement + cross product?
    #[inline]
    pub fn rotate_vec3(&self, other: Vec3) -> Vec3 {
        let v = self.bv.complement();
        let t = v.cross(other) * 2.0;
        other + t * self.s + v.cross(t)
    }
}

/// composition of rotors
impl Mul for Rotor3 {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: Self) -> Self {
        let (s_bvprod, bv_bvprod) = self.bv.g(rhs.bv);
        Self {
            s: self.s * rhs.s + s_bvprod,
            bv: self.bv * rhs.s + rhs.bv * self.s + bv_bvprod,
        }
    }
}
