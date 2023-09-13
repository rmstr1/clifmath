use super::kvec::KVec;
use super::motor4::Motor4;
use super::rotor3::Rotor3;
use super::vec4::ProjVec4;
use num_traits::{NumAssign, Signed};

pub type Vec3<F> = KVec<F, 1, 3, 0, 0>;

#[inline]
pub const fn vec3<F>(x: F, y: F, z: F) -> Vec3<F>
where
    F: Copy + Clone + NumAssign + Signed,
{
    Vec3::new([x, y, z])
}

impl<F> Vec3<F>
where
    F: Copy + Clone + NumAssign + Signed,
{
    #[inline]
    pub fn x(&self) -> F {
        self.coefs[0]
    }

    #[inline]
    pub fn y(&self) -> F {
        self.coefs[1]
    }

    #[inline]
    pub fn z(&self) -> F {
        self.coefs[2]
    }

    #[inline]
    pub fn with_w(&self, w: F) -> ProjVec4<F> {
        ProjVec4::new([self.coefs[0], self.coefs[1], self.coefs[2], w])
    }

    #[inline]
    pub fn cross(self, other: Self) -> Self {
        vec3(
            self.coefs[1] * other.coefs[2] - self.coefs[2] * other.coefs[1],
            self.coefs[2] * other.coefs[0] - self.coefs[0] * other.coefs[2],
            self.coefs[0] * other.coefs[1] - self.coefs[1] * other.coefs[0],
        )
    }

    pub fn project_onto(self, other: Self) -> Self
    where
        F: num_traits::Float,
    {
        let other_normalized = other.normalize();
        other_normalized * self.dot(other_normalized)
    }

    pub fn reject_from(self, other: Self) -> Self
    where
        F: num_traits::Float,
    {
        self - self.project_onto(other)
    }

    // TODO: use Generalized inner product when implemented
    pub fn project_onto_bivec(self, other: KVec<F, 2, 3, 0, 0>) -> Self
    where
        F: num_traits::Float,
    {
        let other_normalized = other.normalize();
        self.to_clif()
            .gprod(&other_normalized.to_clif())
            .grade_project::<1>()
    }

    pub fn reject_from_bivec(self, other: KVec<F, 2, 3, 0, 0>) -> Self
    where
        F: num_traits::Float,
    {
        self - self.project_onto_bivec(other)
    }

    /// Rodrigues' rotation formula
    /// axis: unit vector along rotation axiy
    /// theta: rotation angle in rad [0.0, TAU), right hand rule
    #[inline]
    pub fn rotate_around(self, axis: Self, theta: F) -> Self
    where
        F: num_traits::Float,
    {
        self * theta.cos()
            + axis.cross(self) * theta.sin()
            + axis * axis.dot(self) * (F::one() - theta.cos())
    }

    /// Rodrigues' rotation formula
    /// axis: unit vector along rotation axiy
    /// theta: rotation angle in rad [0.0, TAU), right hand rule
    #[inline]
    pub fn rotate_by(self, rotor: &Rotor3<F>) -> Self
    where
        F: num_traits::Float,
    {
        rotor.rotate_vec3(self)
    }

    #[inline]
    pub fn transform_by(self, motor: &Motor4<F>) -> Self
    where
        F: num_traits::Float,
    {
        motor.transform_vec3(self)
    }
}
