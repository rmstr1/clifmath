use super::clif_even::ClifEven;
use super::kvec::KVec;
use super::mat3::Mat3;
use super::mat4::Mat4;
use super::vec4::ProjVec4;

pub type Motor4 = ClifEven<3, 0, 1>;

impl Motor4 {
    #[inline]
    pub const fn from_scalar_and_bivec_and_antiscalar(
        s: f32,
        bv: KVec<2, 3, 0, 1>,
        a: f32,
    ) -> Self {
        let coefs = [
            s,
            bv.coefs[0],
            bv.coefs[1],
            bv.coefs[2],
            bv.coefs[3],
            bv.coefs[4],
            bv.coefs[5],
            a,
        ];
        Self::new(coefs)
    }

    #[inline]
    pub fn from_angle_and_line_and_distance(theta: f32, line: KVec<2, 3, 0, 1>, d: f32) -> Self {
        let s = (d / 2.0) * (theta / 2.0).sin();
        let a = (theta / 2.0).cos();
        let mut bv = line * (theta / 2.0).sin();
        bv.coefs[2] *= (d / 2.0) * (theta / 2.0).cos(); // e0e3
        bv.coefs[4] *= (d / 2.0) * (theta / 2.0).cos(); // e1e3
        bv.coefs[5] *= (d / 2.0) * (theta / 2.0).cos(); // e2e3
        Self::from_scalar_and_bivec_and_antiscalar(s, bv, a)
    }

    #[inline]
    pub const fn s(&self) -> f32 {
        self.coefs[0]
    }

    #[inline]
    pub const fn bv(&self) -> KVec<2, 3, 0, 1> {
        KVec::<2, 3, 0, 1>::new([
            self.coefs[1],
            self.coefs[2],
            self.coefs[3],
            self.coefs[4],
            self.coefs[5],
            self.coefs[6],
        ])
    }

    #[inline]
    pub const fn a(&self) -> f32 {
        self.coefs[7]
    }

    pub fn to_mat4(&self) -> Mat4 {
        let s = self.s();
        let bv = self.bv();
        let a = self.a();

        let ux = bv.coefs[0]; // e0e1
        let uy = bv.coefs[1]; // e0e2
        let uz = bv.coefs[3]; // e1e2
        let uw = s;

        let rx = bv.coefs[2]; // e0e3
        let ry = bv.coefs[4]; // e1e3
        let rz = bv.coefs[5]; // e2e3
        let rw = a;

        unimplemented!();

        //Mat4::from_cols([col_x, col_y, col_z, col_t])
    }

    /// Fast rotation calculation without geometric product
    //#[inline]
    //pub fn rotate_vec3(&self, other: Vec3) -> Vec3 {
    //    unimplemented!()
    //
    //}

    /// Fast rotation calculation without geometric product
    #[inline]
    pub fn rotate_procvec4(&self, v: ProjVec4) -> ProjVec4 {
        unimplemented!()
    }
}
