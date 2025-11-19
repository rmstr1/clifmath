use super::combinatorics::binomial;
use super::{ClifOdd, KVec, ProjVec3, Vec2};
use num_traits::{Float, NumAssignRef, NumRef, Signed};

pub type Motor3<F> = ClifOdd<F, 2, 0, 1>;

impl<F> Motor3<F>
where
    F: Clone + NumRef + NumAssignRef + Signed,
{
    #[inline]
    pub fn identity() -> Self {
        Self::new([F::zero(), F::zero(), F::zero(), F::one()])
    }

    #[inline]
    pub fn from_vec_and_antiscalar(v: ProjVec3<F>, a: F) -> Self {
        let [x, y, z] = v.coefs;
        Self::new([x, y, z, a])
    }

    /// Motor corresponding to counterclockwise rotation around center by angle theta
    #[inline]
    pub fn from_center_and_angle(rotation_center: Vec2<F>, theta: F) -> Self
    where
        F: Float,
    {
        let theta_half = theta / F::from(2.0).unwrap();
        let v = rotation_center.with_w(F::one()) * (-theta_half.sin());
        let a = theta_half.cos();
        Self::from_vec_and_antiscalar(v, a)
    }

    /// Motor corresponding to translation by t
    #[inline]
    pub fn from_translation_vector(t: Vec2<F>) -> Self
    where
        F: Float,
    {
        let [x, y] = t.coefs;
        let right_normal = Vec2::new([y, -x]);
        let v = (right_normal / F::from(2.0).unwrap()).with_w(F::zero());
        Self::from_vec_and_antiscalar(v, F::one()) // TODO: need to unitize?
    }

    /// off-origin rotation that would transform unitized line l onto line k
    #[inline]
    pub fn from_unitized_lines(l: KVec<F, 2, 2, 0, 1>, k: KVec<F, 2, 2, 0, 1>) -> Self {
        (k + &l)
            .to_clif()
            .antigprod(&l.antireverse().to_clif())
            .project_to_clif_odd()
    }

    #[inline]
    pub fn v(&self) -> ProjVec3<F> {
        ProjVec3::new([
            self.coefs[0].clone(), // e0e1
            self.coefs[1].clone(), // e1e2
            self.coefs[2].clone(), // e0e2
        ])
    }

    #[inline]
    pub const fn a(&self) -> &F {
        &self.coefs[3]
    }

    // Motors compose via antigprod
    #[inline]
    pub fn after(&self, other: &Self) -> Self {
        self.antigprod(other)
    }

    pub fn transform_kvec<const K: usize>(&self, other: KVec<F, K, 2, 0, 1>) -> KVec<F, K, 2, 0, 1>
    where
        [(); binomial(2 + 0 + 1, K)]:,
        [(); 2_usize.pow((2 + 0 + 1) as u32)]:,
        [(); 2 + 0 + 1 + 1]:,
    {
        let motor_clif = self.to_clif();
        motor_clif
            .antigprod(&other.to_clif())
            .antigprod(&motor_clif.antireverse())
            .grade_project::<K>()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_motor3_identity() {
        let motor = Motor3::identity();

        let v = ProjVec3::new([3.0, 2.0, 1.0]);

        let v_transform = motor.transform_kvec(v);
        assert!(v.is_close(v_transform, 0.0000001));
    }

    #[test]
    fn test_motor3_from_center_and_angle() {
        let motor =
            Motor3::from_center_and_angle(Vec2::new([1.0, 1.0]), std::f64::consts::TAU / 4.0);

        let v = ProjVec3::new([2.0, 1.0, 1.0]);

        let v_transform = motor.transform_kvec(v);

        dbg!(v_transform);
        dbg!(v_transform.project_to_vec2());
        assert!(
            v_transform
                .project_to_vec2()
                .is_close(Vec2::new([1.0, 2.0]), 0.0001)
        );

        let identity = Motor3::identity();
        let motor_half = identity.lerp(&motor, 0.5);

        let v_transform_half = motor_half.transform_kvec(v);
        dbg!(v_transform_half);
        dbg!(v_transform_half.project_to_vec2());
        assert!(v_transform_half.project_to_vec2().is_close(
            Vec2::splat(1.0 + (std::f64::consts::TAU / 8.0).sin()),
            0.0001
        ));
    }

    #[test]
    fn test_motor3_from_unitized_lines() {
        let line_a = ProjVec3::new([0.0, 1.0, 1.0])
            .wedge(ProjVec3::new([0.0, 2.0, 1.0]))
            .unitize();

        let line_b = ProjVec3::new([1.0, 0.0, 1.0])
            .wedge(ProjVec3::new([1.0, 1.0, 1.0]))
            .unitize();

        let motor = Motor3::from_unitized_lines(line_a, line_b);

        let test_line = motor.transform_kvec(line_a);

        dbg!(line_b);
        dbg!(test_line.unitize());
        assert!(test_line.unitize().is_close(line_b, 0.0001));
    }

    #[test]
    fn test_motor3_from_translation_vector() {
        let motor = Motor3::from_translation_vector(Vec2::new([2.0, 1.0]));

        let v = ProjVec3::new([2.0, 4.0, 4.0]);

        let v_transform = motor.transform_kvec(v);

        dbg!(v_transform.project_to_vec2());
        assert!(
            v_transform
                .project_to_vec2()
                .is_close(Vec2::new([2.5, 2.0]), 0.0001)
        );

        let motor_id = Motor3::identity();
        let motor_lerped = motor_id.lerp(&motor, 0.5);

        let v_transform_2 = motor_lerped.transform_kvec(v);
        dbg!(v_transform_2.project_to_vec2());
        assert!(
            v_transform_2
                .project_to_vec2()
                .is_close(Vec2::new([1.5, 1.5]), 0.0001)
        );
    }
}
