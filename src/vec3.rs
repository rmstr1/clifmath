use super::kvec::KVec;
use super::motor4::Motor4;
use super::rotor3::Rotor3;
use super::vec2::Vec2;
use super::vec4::ProjVec4;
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
    pub fn with_w(&self, w: F) -> ProjVec4<F> {
        ProjVec4::new([
            self.coefs[0].clone(),
            self.coefs[1].clone(),
            self.coefs[2].clone(),
            w,
        ])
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
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::clif::Clif;
    use crate::util::display_table;

    #[test]
    fn test_asdf() {
        println!("Clif::<_, 2, 0, 1> gprod cayley table:");
        display_table(&Clif::<f32, 2, 0, 1>::GPROD_CAYLEY_TABLE);
        println!("");

        println!("Clif::<_, 2, 0, 1> anti gprod cayley table:");
        display_table(&Clif::<f32, 2, 0, 1>::ANTIGPROD_CAYLEY_TABLE);
        println!("");

        dbg!(projvec3(1.0, 1.0, 1.0));
        let c_v = projvec3(1.0, 1.0, 1.0).to_clif();
        let rot_center = projvec3(1.0, 0.0, 1.0).to_clif();

        let alpha = std::f64::consts::TAU * 0.25;

        // motor3 == ClifOdd<_, 2, 0, 1>;
        let mut motor3 = rot_center * (alpha / 2.0).sin();
        motor3.coefs[7] = (alpha / 2.0).cos();

        //motor3 = motor3.antigprod(&motor3);

        dbg!(motor3.antigprod(&c_v).antigprod(&motor3.antireverse()));

        //assert!(false)
    }
}
