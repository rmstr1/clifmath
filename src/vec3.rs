use super::{KVec, Motor4, ProjVec4, Rotor3, Vec2, vec2};
use num_traits::{NumAssignRef, NumRef, Signed};

pub type Vec3<F> = KVec<F, 1, 3, 0, 0>;

#[inline]
pub const fn vec3<F>(x: F, y: F, z: F) -> Vec3<F>
where
    F: Clone + NumRef + NumAssignRef + Signed,
{
    Vec3::new([x, y, z])
}

impl<F> Vec3<F>
where
    F: Clone + NumRef + NumAssignRef + Signed,
{
    #[inline]
    pub fn nx() -> Self {
        Self::new([F::one(), F::zero(), F::zero()])
    }

    #[inline]
    pub fn ny() -> Self {
        Self::new([F::zero(), F::one(), F::zero()])
    }

    #[inline]
    pub fn nz() -> Self {
        Self::new([F::zero(), F::zero(), F::one()])
    }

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
    pub fn xy(&self) -> Vec2<F> {
        vec2(self.x().clone(), self.y().clone())
    }

    #[inline]
    pub fn set_xy(&mut self, xy: Vec2<F>) {
        let [x, y] = xy.coefs;
        *self.x_mut() = x;
        *self.y_mut() = y;
    }

    #[inline]
    pub fn x_mut(&mut self) -> &mut F {
        &mut self.coefs[0]
    }

    #[inline]
    pub fn y_mut(&mut self) -> &mut F {
        &mut self.coefs[1]
    }

    #[inline]
    pub fn z_mut(&mut self) -> &mut F {
        &mut self.coefs[2]
    }

    #[inline]
    pub fn add_x(&mut self, x: F) {
        *self.x_mut() += x;
    }

    #[inline]
    pub fn add_y(&mut self, x: F) {
        *self.y_mut() += x;
    }

    #[inline]
    pub fn add_z(&mut self, x: F) {
        *self.z_mut() += x;
    }

    #[inline]
    pub fn add_xy(&mut self, xy: Vec2<F>) {
        let [x, y] = xy.coefs;
        *self.x_mut() += x;
        *self.y_mut() += y;
    }

    #[inline]
    pub fn scale_x(&mut self, x: F) {
        *self.x_mut() *= x;
    }

    #[inline]
    pub fn scale_y(&mut self, x: F) {
        *self.y_mut() *= x;
    }

    #[inline]
    pub fn scale_z(&mut self, x: F) {
        *self.z_mut() *= x;
    }

    #[inline]
    pub fn with_w(&self, w: F) -> ProjVec4<F> {
        let [x, y, z] = self.coefs.clone();
        ProjVec4::new([x, y, z, w])
    }

    #[inline]
    pub fn cross(self, other: Self) -> Self {
        self.wedge(other).right_complement() // right_complement == hodge star operator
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

    // TODO: use Generalized inner product when implemented?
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

    #[inline]
    pub fn rotate_by(self, rotor: &Rotor3<F>) -> Self
    where
        F: num_traits::Float,
    {
        rotor.rotate_vec3(self)
    }

    /// expects motor to be unitized.
    #[inline]
    pub fn transform_by_unitized(self, unitized_motor: &Motor4<F>) -> Self
    where
        F: num_traits::Float,
    {
        unitized_motor.transform_vec3(self)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cross() {
        let a = vec3(-13, 1, 17);
        let b = vec3(7, -3, 5);
        assert_eq!(
            a.cross(b),
            vec3(
                a.y() * b.z() - a.z() * b.y(),
                a.z() * b.x() - a.x() * b.z(),
                a.x() * b.y() - a.y() * b.x()
            )
        )
    }
}
