use super::{KVec, ProjVec3, Vec3};
use num_traits::{NumAssignRef, NumRef, Signed};

pub type Vec2<F> = KVec<F, 1, 2, 0, 0>;

#[inline]
pub const fn vec2<F>(x: F, y: F) -> Vec2<F>
where
    F: Clone + NumRef + NumAssignRef + Signed,
{
    Vec2::new([x, y])
}

impl<F> Vec2<F>
where
    F: Clone + NumRef + NumAssignRef + Signed,
{
    #[inline]
    pub fn nx() -> Self {
        Self::new([F::one(), F::zero()])
    }

    #[inline]
    pub fn ny() -> Self {
        Self::new([F::zero(), F::one()])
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
    pub fn x_mut(&mut self) -> &mut F {
        &mut self.coefs[0]
    }

    #[inline]
    pub fn y_mut(&mut self) -> &mut F {
        &mut self.coefs[1]
    }

    #[inline]
    pub fn add_x(&mut self, x: F) {
        self.coefs[0] += x;
    }

    #[inline]
    pub fn add_y(&mut self, x: F) {
        self.coefs[1] += x;
    }

    #[inline]
    pub fn scale_x(&mut self, x: F) {
        self.coefs[0] *= x;
    }

    #[inline]
    pub fn scale_y(&mut self, x: F) {
        self.coefs[1] *= x;
    }

    #[inline]
    pub fn map_min(&self, other: Self) -> Self
    where
        F: Ord,
    {
        Self::new([
            self.x().min(other.x()).clone(),
            self.y().min(other.y()).clone(),
        ])
    }

    #[inline]
    pub fn map_max(&self, other: Self) -> Self
    where
        F: Ord,
    {
        Self::new([
            self.x().max(other.x()).clone(),
            self.y().max(other.y()).clone(),
        ])
    }

    #[inline]
    pub fn with_z(&self, z: F) -> Vec3<F> {
        Vec3::new([self.coefs[0].clone(), self.coefs[1].clone(), z])
    }

    #[inline]
    pub fn with_w(&self, w: F) -> ProjVec3<F> {
        ProjVec3::new([self.coefs[0].clone(), self.coefs[1].clone(), w])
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

    /// rotate around origin by theta
    #[inline]
    pub fn rotate(self, theta: F) -> Self
    where
        F: num_traits::Float,
    {
        let [x, y] = self.coefs;
        Self::new([
            x * theta.cos() - y * theta.sin(),
            x * theta.sin() + y * theta.cos(),
        ])
    }

    /// rotate around point by theta
    #[inline]
    pub fn rotate_around(mut self, point: Self, theta: F) -> Self
    where
        F: num_traits::Float,
    {
        self -= point;
        self = self.rotate(theta);
        self += point;
        self
    }

    /// computes counterclockwise angle between self positive x-axis
    #[inline]
    pub fn atan2(&self) -> F
    where
        F: num_traits::Float,
    {
        F::atan2(*self.y(), *self.x())
    }

    #[inline]
    pub fn left_normal(&self) -> Self {
        Self::new([-self.y().clone(), self.x().clone()])
    }

    #[inline]
    pub fn right_normal(&self) -> Self {
        Self::new([self.y().clone(), -self.x().clone()])
    }
}
