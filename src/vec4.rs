use super::kvec::KVec;
use super::motor4::Motor4;
use super::vec3::Vec3;

pub type Vec4 = KVec<f32, 1, 4, 0, 0>;

#[inline]
pub fn vec4(x: f32, y: f32, z: f32, t: f32) -> Vec4 {
    Vec4::new([x, y, z, t])
}

pub type ProjVec4 = KVec<f32, 1, 3, 0, 1>;

#[inline]
pub fn projvec4(x: f32, y: f32, z: f32, w: f32) -> Vec4 {
    Vec4::new([x, y, z, w])
}

impl ProjVec4 {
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
    pub fn w(&self) -> f32 {
        self.coefs[3]
    }

    #[inline]
    pub fn project_to_vec3(&self) -> Vec3 {
        Vec3::new([self.coefs[0], self.coefs[1], self.coefs[2]]) / self.coefs[3]
    }

    #[inline]
    pub fn transform_by(&self, motor: &Motor4) -> Self {
        motor.transform_projvec4(*self)
    }
}
