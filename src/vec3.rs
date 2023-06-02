use super::bivec3::{bivec3, Bivec3};
use super::rotor3::Rotor3;
use std::ops::{Add, AddAssign, Div, Mul, Neg, Rem, RemAssign, Sub, SubAssign};

#[derive(Copy, Clone, Debug, Default, PartialEq)]
pub struct Vec3 {
    pub x: f32,
    pub y: f32,
    pub z: f32,
}

#[inline]
pub const fn vec3(x: f32, y: f32, z: f32) -> Vec3 {
    Vec3::new(x, y, z)
}

impl Vec3 {
    #[inline]
    pub const fn new(x: f32, y: f32, z: f32) -> Self {
        Self { x, y, z }
    }

    #[inline]
    pub fn dot(self, other: Self) -> f32 {
        self.x * other.x + self.y * other.y + self.z * other.z
    }

    #[inline]
    pub fn wedge(self, other: Self) -> Bivec3 {
        bivec3(
            self.y * other.z - other.y * self.z,
            self.z * other.x - other.z * self.x,
            self.x * other.y - other.x * self.y,
        )
    }

    // If the dimensions of the space are odd the sign does not change and th left and right complement are equal
    #[inline]
    pub fn complement(self) -> Bivec3 {
        Bivec3 {
            yz: self.x,
            zx: self.y,
            xy: self.z,
        }
    }

    //#[inline]
    //pub fn antiwedge(self, other: Self) -> Vec3 {
    //    vec3(0.0, 0.0, 0.0, 0.0)
    //}

    /// geometric product
    #[inline]
    pub fn g(self, other: Self) -> (f32, Bivec3) {
        (self.dot(other), self.wedge(other))
    }

    #[inline]
    pub fn length(self) -> f32 {
        self.dot(self).sqrt()
    }

    #[inline]
    pub fn length_squared(self) -> f32 {
        self.dot(self)
    }

    #[inline]
    pub fn normalize(self) -> Self {
        let l = self.length();
        if l < 1.0e-9 {
            return vec3(0.0, 0.0, 0.0);
        };
        self / l
    }

    #[inline]
    pub fn project_onto(self, other: Self) -> Self {
        let other_normalized = other.normalize();
        other_normalized * self.dot(other_normalized)
    }

    #[inline]
    pub fn reject_from(self, other: Self) -> Self {
        self - self.project_onto(other)
    }

    #[inline]
    pub fn cross(self, other: Self) -> Self {
        vec3(
            self.y * other.z - self.z * other.y,
            self.z * other.x - self.x * other.z,
            self.x * other.y - self.y * other.x,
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

    #[inline]
    pub fn lerp(self, other: Self, t: f32) -> Self {
        let x = (1.0 - t) * self.x + t * other.x;
        let y = (1.0 - t) * self.y + t * other.y;
        let z = (1.0 - t) * self.z + t * other.z;
        Self { x, y, z }
    }

    #[inline]
    pub fn is_close(self, other: Self, eps: f32) -> bool {
        (self.x - other.x).abs() < eps
            && (self.y - other.y).abs() < eps
            && (self.z - other.z).abs() < eps
    }

    #[inline]
    pub fn floor(self) -> Self {
        Self {
            x: self.x.floor(),
            y: self.y.floor(),
            z: self.z.floor(),
        }
    }

    #[inline]
    pub fn abs(self) -> Self {
        Self {
            x: self.x.abs(),
            y: self.y.abs(),
            z: self.z.abs(),
        }
    }

    #[inline]
    pub fn signum(self) -> Self {
        Self {
            x: self.x.signum(),
            y: self.y.signum(),
            z: self.z.signum(),
        }
    }
}

impl Add for Vec3 {
    type Output = Self;

    #[inline]
    fn add(self, rhs: Self) -> Self {
        Self {
            x: self.x + rhs.x,
            y: self.y + rhs.y,
            z: self.z + rhs.z,
        }
    }
}

impl AddAssign for Vec3 {
    #[inline]
    fn add_assign(&mut self, rhs: Self) {
        *self = Self {
            x: self.x + rhs.x,
            y: self.y + rhs.y,
            z: self.z + rhs.z,
        };
    }
}

impl Add<f32> for Vec3 {
    type Output = Self;

    #[inline]
    fn add(self, rhs: f32) -> Self {
        Self {
            x: self.x + rhs,
            y: self.y + rhs,
            z: self.z + rhs,
        }
    }
}

impl Sub for Vec3 {
    type Output = Self;

    #[inline]
    fn sub(self, rhs: Self) -> Self {
        Self {
            x: self.x - rhs.x,
            y: self.y - rhs.y,
            z: self.z - rhs.z,
        }
    }
}

impl SubAssign for Vec3 {
    #[inline]
    fn sub_assign(&mut self, rhs: Self) {
        *self = Self {
            x: self.x - rhs.x,
            y: self.y - rhs.y,
            z: self.z - rhs.z,
        };
    }
}

impl Sub<f32> for Vec3 {
    type Output = Self;

    #[inline]
    fn sub(self, rhs: f32) -> Self {
        Self {
            x: self.x - rhs,
            y: self.y - rhs,
            z: self.z - rhs,
        }
    }
}

impl Mul for Vec3 {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: Self) -> Self {
        Self {
            x: self.x * rhs.x,
            y: self.y * rhs.y,
            z: self.z * rhs.z,
        }
    }
}

impl Mul<f32> for Vec3 {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: f32) -> Self {
        Self {
            x: self.x * rhs,
            y: self.y * rhs,
            z: self.z * rhs,
        }
    }
}

impl Mul<&f32> for Vec3 {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: &f32) -> Self {
        Self {
            x: self.x * rhs,
            y: self.y * rhs,
            z: self.z * rhs,
        }
    }
}

impl Div for Vec3 {
    type Output = Self;

    #[inline]
    fn div(self, rhs: Self) -> Self {
        Self {
            x: self.x / rhs.x,
            y: self.y / rhs.y,
            z: self.z / rhs.z,
        }
    }
}

impl Div<f32> for Vec3 {
    type Output = Self;

    #[inline]
    fn div(self, rhs: f32) -> Self {
        Self {
            x: self.x / rhs,
            y: self.y / rhs,
            z: self.z / rhs,
        }
    }
}

impl Rem for Vec3 {
    type Output = Self;

    #[inline]
    fn rem(self, rhs: Self) -> Self {
        Self {
            x: self.x % rhs.x,
            y: self.y % rhs.y,
            z: self.z % rhs.z,
        }
    }
}

impl RemAssign for Vec3 {
    #[inline]
    fn rem_assign(&mut self, rhs: Self) {
        *self = Self {
            x: self.x % rhs.x,
            y: self.y % rhs.y,
            z: self.z % rhs.z,
        };
    }
}

impl Rem<f32> for Vec3 {
    type Output = Self;

    #[inline]
    fn rem(self, rhs: f32) -> Self {
        Self {
            x: self.x % rhs,
            y: self.y % rhs,
            z: self.z % rhs,
        }
    }
}

impl Neg for Vec3 {
    type Output = Self;

    #[inline]
    fn neg(self) -> Self {
        Self {
            x: self.x * -1.0,
            y: self.y * -1.0,
            z: self.z * -1.0,
        }
    }
}
