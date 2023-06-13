use super::vec3::{vec3, Vec3};
use std::ops::{Add, Mul, Neg};

#[derive(Copy, Clone, Debug, Default, PartialEq)]
pub struct Bivec3 {
    pub yz: f32, // magnitude of e2e3
    pub zx: f32, // magnitude of e3e1
    pub xy: f32, // magnitude of e1e2
}

#[inline]
pub const fn bivec3(yz: f32, zx: f32, xy: f32) -> Bivec3 {
    Bivec3::new(yz, zx, xy)
}

impl Bivec3 {
    #[inline]
    pub const fn new(yz: f32, zx: f32, xy: f32) -> Self {
        Self { yz, zx, xy }
    }

    #[inline]
    pub fn dot(self, other: Bivec3) -> f32 {
        -self.yz * other.yz - self.zx * other.zx - self.xy * other.xy
    }

    #[inline]
    pub fn commutator(self, other: Bivec3) -> Self {
        Self {
            yz: -self.zx * other.xy + self.xy * other.zx,
            zx: self.yz * other.xy - self.xy * other.yz,
            xy: -self.yz * other.zx + self.zx * other.yz,
        }
    }

    /// https://rigidgeometricalgebra.org/wiki/index.php?title=Complements
    ///
    /// for basis elements::
    ///
    /// x ∧ right_complement(x) = 𝟙 | 𝟙 ... unit pseudoscalar, x ... basis elements (unit blade e1, e2e3, e1e2e3 ...)
    /// left_complement(x) ∧ x = 𝟙
    ///
    /// x ∨ right_complement(x) = 1 | 1 ... unit scalar, x ... basis elements (unit blade e1, e2e3, e1e2e3 ...)
    /// left_complement(x) ∨ x = 1
    ///
    ///
    /// e.g. the complement in Cl3 of e1 os e2e3
    /// If the dimensions of the space are odd the sign does not change and th left and right complement are equal
    #[inline]
    pub fn complement(self) -> Vec3 {
        vec3(self.yz, self.zx, self.xy)
    }

    // the wedge product for vectors in R3 is antisymmetric, therefore ei ^ ei = 0 and the wedge product of 4 unit vectors is always 0
    //#[inline]
    //pub fn wedge(self, other: Self) -> Bivec3 {
    //    bivec3(0.0, 0.0, 0.0, 0.0)
    //}

    #[inline]
    pub fn antiwedge(self, other: Self) -> Vec3 {
        self.complement()
            .wedge(other.complement())
            .right_complement() // TODO: left/right complement?
    }

    /// Computation of the geometric product in the standard basis:
    ///
    /// The standard basis og the glifford algebra is given by the exterior products of the basis vectors of V, up to the dimension of V
    ///
    /// e.g. (1, e1, e2, e3, e2∧e3, e3∧e1, e1∧e2, e1∧e2∧e3)
    ///
    /// and we usually write e1e2e3 for e1∧e2∧e3
    ///
    /// the geometric product of a and b is the tensor product ot the basis vectors, tensor product: ( for a in A {for b in B {a ⊗ b}} )
    /// simplified by the rules for the geometric product (i.e. . Cliff is a quotient algebra T(V) | I_Q of the tensor algebra T(V)):
    ///
    /// A ⊗ (B ⊗ C) = (A ⊗ B) ⊗ C (associativity)  | A, B, C are elements of the algebra (i.w. Multivectors)
    /// A ⊗ (B + C) = A ⊗ B + A ⊗ C ; (A + B) ⊗ C = A ⊗ C + B ⊗ C (distributive)
    /// aA ⊗ bB = ab (A ⊗ B)                         | a, b ... Scalars
    /// 1A = A1 = A                                   |the scalar 1 is the unit of Cl
    /// v ⊗ v = g(v, v) * 1;                         | v ... Vector; 1... unit Scalar, g(v, v) is the symmetric bilinear form defining the algebra (e.g. inner product (but g must not be a inner product?), euclidean metric)
    ///
    /// and the rules for the exterior product:
    /// e1 ∧ e2 = -(e2 ∧ e1) (alternating)        | => ei ∧ ei = 0
    /// (a * e1 ∧ b * e2) = ab * (e1 ∧ e2)        | where a, b are scalars of the field
    /// (incomplete)
    ///
    /// e.g.
    ///    a * e2 ∧ e3 ⊗ b * e2 ∧ e1
    /// = -a * e3 ∧ e2 ⊗ b * e2 ∧ e1
    /// = -ab * e3 ∧ (e2 ⊗ e2) ∧ e1
    /// = -ab * e3 ∧ (g(e2, e2) * 1) ∧ e1
    /// = -ab * e3 ∧ (1 * 1) ∧ e3             | (only in a Cl where g(e2, e2) = 1, e.g. in Cl<3, 0, 0>; could also be -1 or 0 in other Cl algebras)
    /// = -ab * e3 ∧ e1
    /// = ab * e1 ∧ e3
    ///
    /// g(e2, e2) can be 1, -1 or 0 => Cl(3, 0, 1) is Cl with 3 whectors where it is one, 0 where it is -1 and one where it is 0
    #[inline]
    pub fn g(self, other: Bivec3) -> (f32, Self) {
        (self.dot(other), self.commutator(other))
    }
}

impl Add<Self> for Bivec3 {
    type Output = Self;

    #[inline]
    fn add(self, rhs: Bivec3) -> Self {
        Self::new(self.yz + rhs.yz, self.zx + rhs.zx, self.xy + rhs.xy)
    }
}

impl Mul<f32> for Bivec3 {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: f32) -> Self {
        Self::new(self.yz * rhs, self.zx * rhs, self.xy * rhs)
    }
}

impl Neg for Bivec3 {
    type Output = Self;

    #[inline]
    fn neg(self) -> Self {
        Self::new(self.yz * -1.0, self.zx * -1.0, self.xy * -1.0)
    }
}
