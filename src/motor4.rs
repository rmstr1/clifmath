use super::clif_even::ClifEven;
use super::kvec::KVec;
use super::mat4::Mat4;
use super::vec3::Vec3;
use super::vec4::ProjVec4;

pub type Motor4 = ClifEven<f32, 3, 0, 1>;

impl Motor4 {
    #[inline]
    pub const fn from_scalar_and_bivec_and_antiscalar(
        s: f32,
        bv: KVec<f32, 2, 3, 0, 1>,
        a: f32,
    ) -> Self {
        let coefs = [
            s,
            bv.coefs[0], // e0e1
            bv.coefs[1], // e1e2
            bv.coefs[2], // e0e2
            bv.coefs[3], // e1e3
            bv.coefs[4], // e2e3
            bv.coefs[5], // e0e3
            a,
        ];
        Self::new(coefs)
    }

    /// expects input line to be unitized.
    #[inline]
    pub fn from_angle_and_line_and_distance(
        theta: f32,
        line: KVec<f32, 2, 3, 0, 1>,
        d: f32,
    ) -> Self {
        let s = -(d / 2.0) * (theta / 2.0).sin();
        let a = (theta / 2.0).cos();
        let mut bv = line * (theta / 2.0).sin();
        bv.coefs[0] -= line.coefs[4] * (d / 2.0) * (theta / 2.0).cos(); // e0e1 - e2e3
        bv.coefs[2] += line.coefs[3] * (d / 2.0) * (theta / 2.0).cos(); // e0e2 + e1e3
        bv.coefs[1] -= line.coefs[5] * (d / 2.0) * (theta / 2.0).cos(); // e1e2 - e0e3
        Self::from_scalar_and_bivec_and_antiscalar(s, bv, a)
    }

    #[inline]
    pub fn from_angle_and_p_and_q_and_distance(theta: f32, p: Vec3, q: Vec3, d: f32) -> Self {
        let line = p.with_w(1.0).wedge(q.with_w(1.0)).unitize();
        Self::from_angle_and_line_and_distance(theta, line, d)
    }

    #[inline]
    pub const fn s(&self) -> f32 {
        self.coefs[0]
    }

    #[inline]
    pub const fn bv(&self) -> KVec<f32, 2, 3, 0, 1> {
        KVec::<f32, 2, 3, 0, 1>::new([
            self.coefs[1], // e0e1
            self.coefs[2], // e1e2
            self.coefs[3], // e0e2
            self.coefs[4], // e1e3
            self.coefs[5], // e2e3
            self.coefs[6], // e0e3
        ])
    }

    #[inline]
    pub const fn a(&self) -> f32 {
        self.coefs[7]
    }

    fn to_mat4_a_b(&self) -> (Mat4, Mat4) {
        let s = self.s();
        let bv = self.bv();
        let a = self.a();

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

        let a_col_x = [1.0 - 2.0 * (ryry + rzrz), 2.0 * rxry, 2.0 * rzrx, 0.0];
        let a_col_y = [2.0 * rxry, 1.0 - 2.0 * (rzrz + rxrx), 2.0 * ryrz, 0.0];
        let a_col_z = [2.0 * rzrx, 2.0 * ryrz, 1.0 - 2.0 * (rxrx + ryry), 0.0];
        let a_col_w = [
            2.0 * (ryuz - uyrz),
            2.0 * (rzux - uzrx),
            2.0 * (rxuy - uxry),
            1.0,
        ];

        let b_col_x = [0.0, 2.0 * rzrw, -2.0 * ryrw, 0.0];
        let b_col_y = [-2.0 * rzrw, 0.0, 2.0 * rxrw, 0.0];
        let b_col_z = [2.0 * ryrw, -2.0 * rxrw, 0.0, 0.0];
        let b_col_w = [
            2.0 * (uxrw - rxuw),
            2.0 * (uyrw - ryuw),
            2.0 * (uzrw - rzuw),
            0.0,
        ];

        (
            Mat4::from_cols([a_col_x, a_col_y, a_col_z, a_col_w]),
            Mat4::from_cols([b_col_x, b_col_y, b_col_z, b_col_w]),
        )
    }

    pub fn to_mat4(&self) -> Mat4 {
        let (a, b) = self.to_mat4_a_b();
        a + b
    }

    pub fn to_mat4_inv(&self) -> Mat4 {
        let (a, b) = self.to_mat4_a_b();
        a - b
    }

    pub fn lerp(&self, other: &Self, t: f32) -> Self {
        (self.clone() * (1.0 - t) + other.clone() * t).unitize()
    }

    #[inline]
    pub fn transform_vec3(&self, v: Vec3) -> Vec3 {
        let proj_v = v.with_w(1.0);
        self.transform_projvec4(proj_v).project_to_vec3()
    }

    // TODO: implement fast transformation without conversion to matrix.
    #[inline]
    pub fn transform_projvec4(&self, v: ProjVec4) -> ProjVec4 {
        let rotmat = self.to_mat4();
        rotmat * v
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_motor() {
        let p = KVec::<f32, 1, 3, 0, 0>::new([0.23, 1.0, -2.0]);
        let q = KVec::<f32, 1, 3, 0, 0>::new([1.0, 0.0, 3.0]);
        let motor =
            Motor4::from_angle_and_p_and_q_and_distance(std::f32::consts::TAU * 0.1444, p, q, 3.0);

        let v = Vec3::new([1.0, 1.0, 1.0]);

        let v_tmat = v.transform_by(&motor);

        // Transform with antigeometric product
        let vc = v.with_w(1.0).to_clif();
        let mc = motor.to_clif();
        let mc_arev = mc.antireverse();

        let v_tgeom = mc
            .antigprod(&vc)
            .antigprod(&mc_arev)
            .grade_project::<1>()
            .project_to_vec3();

        dbg!(v_tmat);
        dbg!(v_tgeom);
        assert!((v_tmat.x() - v_tgeom.x()).abs() < 0.0001);
        assert!((v_tmat.y() - v_tgeom.y()).abs() < 0.0001);
        assert!((v_tmat.z() - v_tgeom.z()).abs() < 0.0001);
    }
}
