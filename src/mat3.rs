use std::ops::Mul;

use crate::vec3::{vec3, Vec3};

/// column-major 3 x 3 matrix based on Vec3
#[derive(Copy, Clone, Debug, Default, PartialEq)]
pub struct Mat3 {
    pub col_x: Vec3,
    pub col_y: Vec3,
    pub col_z: Vec3,
}

impl Mat3 {
    #[inline]
    pub const fn from_cols(col_x: Vec3, col_y: Vec3, col_z: Vec3) -> Self {
        Self {
            col_x,
            col_y,
            col_z,
        }
    }

    #[inline]
    pub const fn unit() -> Self {
        Self::from_cols(
            vec3(1.0, 0.0, 0.0),
            vec3(0.0, 1.0, 0.0),
            vec3(0.0, 0.0, 1.0),
        )
    }

    #[inline]
    pub const fn row_x(&self) -> Vec3 {
        vec3(self.col_x.x, self.col_y.x, self.col_z.x)
    }

    #[inline]
    pub const fn row_y(&self) -> Vec3 {
        vec3(self.col_x.y, self.col_y.y, self.col_z.y)
    }

    #[inline]
    pub const fn row_z(&self) -> Vec3 {
        vec3(self.col_x.z, self.col_y.z, self.col_z.z)
    }

    #[inline]
    pub const fn transpose(&self) -> Self {
        Self::from_cols(self.row_x(), self.row_y(), self.row_z())
    }

    /// M * v
    #[inline]
    pub fn mul_vec3(&self, other: Vec3) -> Vec3 {
        vec3(
            self.row_x().dot(other),
            self.row_y().dot(other),
            self.row_z().dot(other),
        )
    }

    /// Self * other
    #[inline]
    pub fn mul_mat3(&self, other: &Self) -> Self {
        Self::from_cols(
            self.mul_vec3(other.col_x),
            self.mul_vec3(other.col_y),
            self.mul_vec3(other.col_z),
        )
    }
}

impl Mul<&Self> for Mat3 {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: &Self) -> Self {
        self.mul_mat3(rhs)
    }
}

impl Mul<Self> for Mat3 {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: Self) -> Self {
        self.mul_mat3(&rhs)
    }
}

impl Mul<Vec3> for Mat3 {
    type Output = Vec3;

    #[inline]
    fn mul(self, rhs: Vec3) -> Vec3 {
        self.mul_vec3(rhs)
    }
}
