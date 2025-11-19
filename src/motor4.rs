use super::clif_even::ClifEven;
use super::combinatorics::binomial;
use super::util::{Assert, IsTrue};
use super::{KVec, Mat4, ProjVec4, Vec3};
use num_traits::{NumAssignRef, NumRef, Signed};

pub type Motor4<F> = ClifEven<F, 3, 0, 1>;

impl<F> Motor4<F>
where
    F: Clone + NumRef + NumAssignRef + Signed,
{
    #[inline]
    pub fn identity() -> Self {
        let coefs = [
            F::zero(),
            F::zero(),
            F::zero(),
            F::zero(),
            F::zero(),
            F::zero(),
            F::zero(),
            F::one(),
        ];
        Self::new(coefs)
    }

    #[inline]
    pub fn from_scalar_and_bivec_and_antiscalar(s: F, bv: KVec<F, 2, 3, 0, 1>, a: F) -> Self {
        let coefs = [
            s,
            bv.coefs[0].clone(), // e0e1
            bv.coefs[1].clone(), // e1e2
            bv.coefs[2].clone(), // e0e2
            bv.coefs[3].clone(), // e1e3
            bv.coefs[4].clone(), // e2e3
            bv.coefs[5].clone(), // e0e3
            a,
        ];
        Self::new(coefs)
    }

    /// rotate by angle theta around unitized line, translate by d along line.
    /// expects input line to be unitized.
    #[inline]
    pub fn from_angle_and_unitized_line_and_distance(
        theta: F,
        unitized_line: KVec<F, 2, 3, 0, 1>,
        d: F,
    ) -> Self
    where
        F: num_traits::Float,
    {
        let half_angle = theta / F::from(2.0).unwrap();
        let half_distance = d / F::from(2.0).unwrap();
        let s = -half_distance * half_angle.sin();
        let a = half_angle.cos();
        let mut bv = unitized_line * half_angle.sin();
        // TODO: dont set coefs explicitly...
        bv.coefs[0] -= unitized_line.coefs[4] * half_distance * half_angle.cos(); // e0e1 - e2e3
        bv.coefs[2] += unitized_line.coefs[3] * half_distance * half_angle.cos(); // e0e2 + e1e3
        bv.coefs[1] -= unitized_line.coefs[5] * half_distance * half_angle.cos(); // e1e2 - e0e3
        Self::from_scalar_and_bivec_and_antiscalar(s, bv, a)
    }

    /// translate by t
    #[inline]
    pub fn from_translation_vector(t: KVec<F, 1, 3, 0, 0>) -> Self {
        let origin = ProjVec4::new([F::zero(), F::zero(), F::zero(), F::one()]);
        t.with_w(F::one() + F::one()) // center point between origin and t
            .to_clif()
            .antigprod(&origin.antireverse().to_clif())
            .project_to_clif_even()
    }

    /// translation from p to q
    #[inline]
    pub fn translation_from_p_to_q(p: ProjVec4<F>, q: ProjVec4<F>) -> Self {
        (p.clone() * q.w() + q * p.w())
            .to_clif()
            .antigprod(&p.antireverse().to_clif())
            .project_to_clif_even()
    }

    /// screw motion that would transform unitized line l onto unitized line k
    #[inline]
    pub fn from_unitized_lines(l: KVec<F, 2, 3, 0, 1>, k: KVec<F, 2, 3, 0, 1>) -> Self {
        (k + &l)
            .to_clif()
            .antigprod(&l.antireverse().to_clif())
            .project_to_clif_even()
    }

    /// screw motion that would rotate onto forward onto onto.
    #[inline]
    pub fn rotate_onto(v: Vec3<F>, onto: Vec3<F>) -> Self
    where
        F: num_traits::Float,
    {
        let v_unit = v.normalize();
        let onto_unit = onto.normalize();
        let theta = v_unit.dot(onto_unit).acos();
        Self::from_angle_and_axis(theta, v_unit.cross(onto_unit))
    }

    #[inline]
    pub fn rotate_towards(v: Vec3<F>, towards: Vec3<F>, theta_max: F) -> Self
    where
        F: num_traits::Float,
    {
        let v_unit = v.normalize();
        let towards_unit = towards.normalize();
        let theta = v_unit.dot(towards_unit).acos().min(theta_max);
        Self::from_angle_and_axis(theta, v_unit.cross(towards_unit))
    }

    /// Motor corresponding to rotation around axis through origin by theta
    /// Expects axis to be normalized
    #[inline]
    pub fn from_angle_and_axis(theta: F, axis: KVec<F, 1, 3, 0, 0>) -> Self
    where
        F: num_traits::Float,
    {
        let half_angle = theta / F::from(2.0).unwrap();
        // TODO: faster line from origin and axis
        let bv = ProjVec4::new([F::zero(), F::zero(), F::zero(), F::one()])
            .wedge(axis.with_w(F::one()))
            * half_angle.sin();
        Self::from_scalar_and_bivec_and_antiscalar(F::zero(), bv, half_angle.cos())
    }

    /// rotation by angle theta around line from p to y
    #[inline]
    pub fn from_angle_and_p_and_q_and_distance(theta: F, p: Vec3<F>, q: Vec3<F>, d: F) -> Self
    where
        F: num_traits::Float,
    {
        let line = p.with_w(F::one()).wedge(q.with_w(F::one())).unitize();
        Self::from_angle_and_unitized_line_and_distance(theta, line, d)
    }

    // Motors compose via antigprod
    #[inline]
    pub fn after(&self, other: &Self) -> Self {
        self.antigprod(other)
    }

    #[inline]
    pub const fn s(&self) -> &F {
        &self.coefs[0]
    }

    #[inline]
    pub fn bv(&self) -> KVec<F, 2, 3, 0, 1> {
        KVec::<F, 2, 3, 0, 1>::new([
            self.coefs[1].clone(), // e0e1
            self.coefs[2].clone(), // e1e2
            self.coefs[3].clone(), // e0e2
            self.coefs[4].clone(), // e1e3
            self.coefs[5].clone(), // e2e3
            self.coefs[6].clone(), // e0e3
        ])
    }

    #[inline]
    pub const fn a(&self) -> &F {
        &self.coefs[7]
    }

    /// Motor must be unitized.
    fn to_mat4_a_b(&self) -> (Mat4<F>, Mat4<F>)
    where
        F: num_traits::Float,
    {
        let s = self.s().clone();
        let bv = self.bv();
        let a = self.a().clone();

        // TODO: check sign of coefs
        let ux = bv.coefs[1]; // e1e2
        let uy = -bv.coefs[2]; // e0e2
        let uz = bv.coefs[0]; // e0e1
        let uw = s;

        let rx = -bv.coefs[5]; // e0e3
        let ry = -bv.coefs[3]; // e1e3
        let rz = -bv.coefs[4]; // e2e3
        let rw = a;

        let rxrx = rx.powi(2);
        let ryry = ry.powi(2);
        let rzrz = rz.powi(2);

        let rxry = rx * ry;
        let ryrz = ry * rz;
        let rzrx = rz * rx;

        let rxrw = rx * rw;
        let ryrw = ry * rw;
        let rzrw = rz * rw;

        let rxuy = rx * uy;
        let ryuz = ry * uz;
        let rzux = rz * ux;

        let rxuw = rx * uw;
        let ryuw = ry * uw;
        let rzuw = rz * uw;

        let uxry = ux * ry;
        let uyrz = uy * rz;
        let uzrx = uz * rx;

        let uxrw = ux * rw;
        let uyrw = uy * rw;
        let uzrw = uz * rw;

        let two = F::from(2.0).unwrap();

        let a_col_x = [
            F::one() - two * (ryry + rzrz),
            two * rxry,
            two * rzrx,
            F::zero(),
        ];
        let a_col_y = [
            two * rxry,
            F::one() - two * (rzrz + rxrx),
            two * ryrz,
            F::zero(),
        ];
        let a_col_z = [
            two * rzrx,
            two * ryrz,
            F::one() - two * (rxrx + ryry),
            F::zero(),
        ];
        let a_col_w = [
            two * (ryuz - uyrz),
            two * (rzux - uzrx),
            two * (rxuy - uxry),
            F::one(),
        ];

        let b_col_x = [F::zero(), two * rzrw, -two * ryrw, F::zero()];
        let b_col_y = [-two * rzrw, F::zero(), two * rxrw, F::zero()];
        let b_col_z = [two * ryrw, -two * rxrw, F::zero(), F::zero()];
        let b_col_w = [
            two * (uxrw - rxuw),
            two * (uyrw - ryuw),
            two * (uzrw - rzuw),
            F::zero(),
        ];

        (
            Mat4::from_cols([a_col_x, a_col_y, a_col_z, a_col_w]),
            Mat4::from_cols([b_col_x, b_col_y, b_col_z, b_col_w]),
        )
    }

    /// Motor must be unitized.
    pub fn unitized_to_mat4(&self) -> Mat4<F>
    where
        F: num_traits::Float,
    {
        let (a, b) = self.to_mat4_a_b();
        a + b
    }

    /// Motor must be unitized.
    pub fn unitized_to_mat4_inv(&self) -> Mat4<F>
    where
        F: num_traits::Float,
    {
        let (a, b) = self.to_mat4_a_b();
        a - b
    }

    #[inline]
    pub fn transform_vec3(&self, v: Vec3<F>) -> Vec3<F>
    where
        F: num_traits::Float,
    {
        let proj_v = v.with_w(F::one());
        self.unitized_transform_projvec4(proj_v).project_to_vec3()
    }

    /// NOTES: assumes self is unitized.
    pub fn transform_kvec<const K: usize>(&self, other: KVec<F, K, 3, 0, 1>) -> KVec<F, K, 3, 0, 1>
    where
        Assert<{ K <= 3 + 0 + 1 }>: IsTrue,
        [(); binomial(3 + 0 + 1, K)]:,
        [(); 2_usize.pow((3 + 0 + 1) as u32)]:,
        [(); 3 + 0 + 1 + 1]:,
    {
        let motor_clif = self.to_clif();
        motor_clif
            .antigprod(&other.to_clif())
            .antigprod(&motor_clif.antireverse())
            .grade_project::<K>()
    }

    // TODO: implement fast transformation without conversion to clif.
    /// NOTES: assumes self is unitized.
    #[inline]
    pub fn unitized_transform_projvec4(&self, v: ProjVec4<F>) -> ProjVec4<F>
    where
        F: num_traits::Float,
    {
        self.transform_kvec(v)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vec3;

    #[test]
    fn test_motor() {
        let p = KVec::<f32, 1, 3, 0, 0>::new([0.23, 1.0, -2.0]);
        let q = KVec::<f32, 1, 3, 0, 0>::new([1.0, 0.0, 3.0]);
        let motor =
            Motor4::from_angle_and_p_and_q_and_distance(std::f32::consts::TAU * 0.1444, p, q, 3.0);

        let v = Vec3::new([1.0, 1.0, 1.0]);

        let v_tmat = v.transform_by_unitized(&motor);

        // Transform with antigeometric product
        let v_tgeom = motor.transform_kvec(v.with_w(1.0)).project_to_vec3();

        dbg!(v_tmat);
        dbg!(v_tgeom);
        assert!(v_tmat.is_close(v_tgeom, 0.0001));
    }

    #[test]
    fn test_motor_identity() {
        let motor = Motor4::identity();

        let v = ProjVec4::new([3.0, 2.0, 1.0, 1.0]);

        let v_transform = motor.transform_kvec(v);

        assert!(v.is_close(v_transform, 0.0000001));
    }

    #[test]
    fn test_motor4_rotate() {
        let motor =
            Motor4::from_angle_and_axis(std::f64::consts::TAU * 0.5, Vec3::new([1.0, 1.0, 1.0]));

        let v = ProjVec4::new([1.0, 2.0, 3.0, 1.0]);

        let v_transform = motor.transform_kvec(v);

        dbg!(v_transform.project_to_vec3());
        assert!(
            v_transform
                .project_to_vec3()
                .is_close(Vec3::new([3.0, 2.0, 1.0]), 0.0001)
        );
    }

    #[test]
    fn test_motor4_from_unitized_lines() {
        let a = ProjVec4::new([0.0, 0.0, 0.0, 1.0]);
        let b = ProjVec4::new([0.0, 1.0, 0.0, 1.0]);
        let c = ProjVec4::new([1.0, 1.0, 0.0, 1.0]);

        let ab = a.wedge(b);
        let bc = b.wedge(c);

        let motor = Motor4::from_unitized_lines(ab, bc);

        let v = ProjVec4::new([1.0, 2.0, 3.0, 1.0]);

        let v_transform = motor.transform_kvec(v);

        dbg!(v_transform.project_to_vec3());
        assert!(
            v_transform
                .project_to_vec3()
                .is_close(Vec3::new([1.0, 0.0, 3.0]), 0.0001)
        );
    }

    #[test]
    fn test_motor4_translate() {
        let motor = Motor4::from_translation_vector(Vec3::new([1.0, 2.0, 3.0]));

        let v = ProjVec4::new([2.0, 4.0, 6.0, 4.0]);

        //let v_transform = motor.transform_kvec(v);
        let v_transform = v.transform_by_unitized(&motor.unitize());

        dbg!(motor);
        dbg!(v_transform.project_to_vec3());
        assert!(
            v_transform
                .project_to_vec3()
                .is_close(Vec3::new([1.5, 3.0, 4.5]), 0.0001)
        );

        let motor_id = Motor4::identity();
        let motor_lerped = motor_id.lerp(&motor.unitize(), 0.5);

        let v_transform_2 = motor_lerped.transform_kvec(v);
        dbg!(v_transform_2.project_to_vec3());
        assert!(
            v_transform_2
                .project_to_vec3()
                .is_close(Vec3::new([1.0, 2.0, 3.0]), 0.0001)
        );
    }

    #[test]
    fn test_motor4_rotate_onto() {
        let x = vec3(1.0, 0.0, 0.0);
        let y = vec3(0.0, 1.0, 0.0);
        let z = vec3(0.0, 0.0, 1.0);

        let rotor_xy = Motor4::rotate_onto(x, y);
        let rotor_yz = Motor4::rotate_onto(y, z);
        let rotor_zx = Motor4::rotate_onto(z, x);

        assert!(x.transform_by_unitized(&rotor_xy).is_close(y, 1.0e-3));
        assert!(y.transform_by_unitized(&rotor_yz).is_close(z, 1.0e-3));
        assert!(z.transform_by_unitized(&rotor_zx).is_close(x, 1.0e-3));
    }
}
