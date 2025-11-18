use super::{KVec, Motor4, Vec3};
use num_traits::{NumAssignRef, NumRef, Signed};

pub type ProjVec4<F> = KVec<F, 1, 3, 0, 1>;

#[inline]
pub fn projvec4<F>(x: F, y: F, z: F, w: F) -> ProjVec4<F>
where
    F: Clone + NumRef + NumAssignRef + Signed,
{
    ProjVec4::new([x, y, z, w])
}

impl<F> ProjVec4<F>
where
    F: Clone + NumRef + NumAssignRef + Signed,
{
    #[inline]
    pub fn x(&self) -> &F {
        &self.coefs[0]
    }

    #[inline]
    pub fn y(&self) -> &F {
        &self.coefs[1]
    }

    #[inline]
    pub fn z(&self) -> &F {
        &self.coefs[2]
    }

    #[inline]
    pub fn w(&self) -> &F {
        &self.coefs[3]
    }

    #[inline]
    pub fn project_to_vec3(&self) -> Vec3<F> {
        Vec3::new([
            self.coefs[0].clone(),
            self.coefs[1].clone(),
            self.coefs[2].clone(),
        ]) / self.coefs[3].clone()
    }

    /// expects motor to be unitized.
    #[inline]
    pub fn transform_by_unitized(&self, unitized_motor: &Motor4<F>) -> Self
    where
        F: num_traits::Float,
    {
        unitized_motor.unitized_transform_projvec4(*self)
    }

    #[inline]
    pub fn project_onto_line(&self, other: KVec<F, 2, 3, 0, 1>) -> Self {
        other.antiwedge(self.wedge(other.weight().right_complement()))
    }

    #[inline]
    pub fn project_onto_plane(&self, other: KVec<F, 3, 3, 0, 1>) -> Self {
        other.antiwedge(self.wedge(other.weight().right_complement()))
    }
}
