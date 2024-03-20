use super::{KVec, Vec2};
use num_traits::{NumAssignRef, NumRef, Signed};

pub type ProjVec3<F> = KVec<F, 1, 2, 0, 1>;

#[inline]
pub fn projvec3<F>(x: F, y: F, w: F) -> ProjVec3<F>
where
    F: Clone + NumRef + NumAssignRef + Signed,
{
    ProjVec3::new([x, y, w])
}

impl<F> ProjVec3<F>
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
    pub fn w(&self) -> &F {
        &self.coefs[2]
    }

    #[inline]
    pub fn project_to_vec2(&self) -> Vec2<F> {
        Vec2::new([self.coefs[0].clone(), self.coefs[1].clone()]) / self.coefs[2].clone()
    }

    #[inline]
    pub fn project_onto_line(&self, other: KVec<F, 2, 2, 0, 1>) -> Self {
        other.antiwedge(self.wedge(other.weight().right_complement()))
    }
}
