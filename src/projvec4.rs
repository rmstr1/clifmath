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

    /// returns unnormalized Direction vector from self to other and weight; weight sign is applied to direction vector. vector from self to other is vec / weight.
    #[inline]
    pub fn direction_to(self, other: Self) -> (Vec3<F>, F) {
        let self_w = self.w().clone();
        let other_w = other.w().clone();
        let weight = self_w.clone() * other_w.clone();
        let direction = other * self_w - self * other_w;
        (
            Vec3::new([
                direction.x().clone(),
                direction.y().clone(),
                direction.z().clone(),
            ]) * weight.signum(),
            weight.abs(),
        )
    }

    #[inline]
    pub fn project_to_vec3(&self) -> Vec3<F> {
        Vec3::new([self.x().clone(), self.y().clone(), self.z().clone()]) / self.w().clone()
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

#[cfg(test)]
mod tests {
    use crate::vec3;

    #[test]
    fn test_direction_to() {
        let a = vec3(2, 1, 3).with_w(1);
        let b = vec3(1, 5, 1).with_w(1) * 2;
        let c = b * -1;
        let (dir_ab, _) = a.direction_to(b);
        let (dir_ac, _) = a.direction_to(c);
        assert_eq!(dir_ab, dir_ac)
    }
}
