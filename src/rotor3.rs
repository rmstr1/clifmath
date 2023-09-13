use super::clif_even::ClifEven;
use super::kvec::KVec;
use super::mat3::Mat3;
use super::mat4::Mat4;
use super::vec3::Vec3;

pub type Rotor3 = ClifEven<f32, 3, 0, 0>;

impl Rotor3 {
    #[inline]
    pub const fn from_scalar_and_bivec(s: f32, bv: KVec<f32, 2, 3, 0, 0>) -> Self {
        let coefs = [
            s,
            bv.coefs[0], // e0e1
            bv.coefs[1], // e0e2
            bv.coefs[2], // e1e2
        ];
        Self::new(coefs)
    }

    /// plane: unit bivector defining the rotation plane,
    /// theta: angle of rotation, [0, TAU), right hand rule
    #[inline]
    pub fn from_angle_and_plane(theta: f32, plane: KVec<f32, 2, 3, 0, 0>) -> Self {
        // use (-theta) in the formula so rotation in positive theta direction
        // correspods to rotation in positive direction of the plane bivector orientation
        Self::from_scalar_and_bivec((-theta / 2.0).cos(), plane * (-theta / 2.0).sin())
    }

    /// axis: unit vector defining the axis of rotation,
    /// theta: angle of rotation, [0, TAU), right hand rule
    #[inline]
    pub fn from_angle_and_axis(theta: f32, axis: Vec3) -> Self {
        Self::from_angle_and_plane(theta, axis.left_complement())
    }

    #[inline]
    pub fn rotate_onto(v: Vec3, onto: Vec3) -> Self {
        let v_unit = v.normalize();
        let onto_unit = onto.normalize();
        let theta = v_unit.dot(onto_unit).acos();
        Self::from_angle_and_plane(theta, v_unit.wedge(onto_unit))
    }

    #[inline]
    pub fn rotate_towards(v: Vec3, towards: Vec3, theta_max: f32) -> Self {
        let v_unit = v.normalize();
        let towards_unit = towards.normalize();
        let theta = v_unit.dot(towards_unit).acos().min(theta_max);
        Self::from_angle_and_plane(theta, v_unit.wedge(towards_unit))
    }

    #[inline]
    pub const fn s(&self) -> f32 {
        self.coefs[0]
    }

    #[inline]
    pub const fn bv(&self) -> KVec<f32, 2, 3, 0, 0> {
        KVec::<f32, 2, 3, 0, 0>::new([
            self.coefs[1], // e0e1
            self.coefs[2], // e0e2
            self.coefs[3], // e1e2
        ])
    }

    pub fn to_mat3(&self) -> Mat3 {
        let w = self.coefs[0];
        let x = -self.coefs[3]; // e1e2
        let y = self.coefs[2]; // e0e2
        let z = -self.coefs[1]; // e0e1

        let ww = w.powi(2);
        let xx = x.powi(2);
        let yy = y.powi(2);
        let zz = z.powi(2);

        let wx = w * x;
        let wy = w * y;
        let wz = w * z;

        let xy = x * y;
        let yz = y * z;
        let xz = x * z;

        let col_x = [ww + xx - yy - zz, 2.0 * (wz + xy), -2.0 * (wy - xz)];
        let col_y = [-2.0 * (wz - xy), ww + yy - zz - xx, 2.0 * (wx + yz)];
        let col_z = [2.0 * (wy + xz), -2.0 * (wx - yz), ww + zz - yy - xx];

        Mat3::from_cols([col_x, col_y, col_z])
    }

    pub fn to_mat4(&self) -> Mat4 {
        self.to_mat3().to_mat4()
    }

    /// Uses the geometric product of the clifford algebta to rotate a vector to rotate vec3
    #[inline]
    pub fn rotate_vec3_slow(&self, v: Vec3) -> Vec3 {
        self.to_clif()
            .gprod(&v.to_clif())
            .gprod(&self.to_clif().reverse())
            .grade_project::<1>()
    }

    /// Fast rotation calculation without geometric product
    #[inline]
    pub fn rotate_vec3(&self, v: Vec3) -> Vec3 {
        let ax = -self.bv().left_complement();
        let t = ax.cross(v) * 2.0;
        v + t * self.s() + ax.cross(t)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vec3::vec3;

    #[test]
    fn test_rotor3() {
        let vec = vec3(1.0, 2.0, 3.0);
        let rotor_xy = Rotor3::rotate_onto(vec3(1.0, 0.0, 0.0), vec3(0.0, 1.0, 0.0));
        let rotor_yz = Rotor3::rotate_onto(vec3(0.0, 1.0, 0.0), vec3(0.0, 0.0, 1.0));
        let rotor_zx = Rotor3::rotate_onto(vec3(0.0, 0.0, 1.0), vec3(1.0, 0.0, 0.0));

        assert!(vec
            .rotate_by(&rotor_xy)
            .is_close(vec3(-2.0, 1.0, 3.0), 1.0e-3));
        assert!(vec
            .rotate_by(&rotor_yz)
            .is_close(vec3(1.0, -3.0, 2.0), 1.0e-3));
        assert!(vec
            .rotate_by(&rotor_zx)
            .is_close(vec3(3.0, 2.0, -1.0), 1.0e-3));
    }

    #[test]
    fn test_rotor3_matrix() {
        let vec = vec3(1.0, 2.0, 3.0);
        let rotor_xy = Rotor3::rotate_onto(vec3(1.0, 0.0, 0.0), vec3(0.0, 1.0, 0.0));
        let rotor_yz = Rotor3::rotate_onto(vec3(0.0, 1.0, 0.0), vec3(0.0, 0.0, 1.0));
        let rotor_zx = Rotor3::rotate_onto(vec3(0.0, 0.0, 1.0), vec3(1.0, 0.0, 0.0));

        assert!(vec
            .rotate_by(&rotor_xy)
            .is_close(rotor_xy.to_mat3() * vec, 1.0e-3));
        assert!(vec
            .rotate_by(&rotor_yz)
            .is_close(rotor_yz.to_mat3() * vec, 1.0e-3));
        assert!(vec
            .rotate_by(&rotor_zx)
            .is_close(rotor_zx.to_mat3() * vec, 1.0e-3));
    }

    /*#[test]
    fn test_rotor3_bv_and_axis_rotation() {
        let vec = vec3(1.0, 2.0, 3.0);
        let rotor_xy = Rotor3::rotate_onto(vec3(1.0, 0.0, 0.0), vec3(0.0, 1.0, 0.0));
        let axis_xy = vec3(1.0, 1.0, 0.0).normalize();
        let rotor_yz = Rotor3::rotate_onto(vec3(0.0, 1.0, 0.0), vec3(0.0, 0.0, 1.0));
        let axis_yz = vec3(0.0, 1.0, 1.0).normalize();
        let rotor_zx = Rotor3::rotate_onto(vec3(0.0, 0.0, 1.0), vec3(1.0, 0.0, 0.0));
        let axis_zx = vec3(1.0, 0.0, 1.0).normalize();

        dbg!(
            vec.rotate_by(&rotor_xy),
            vec.rotate_around(axis_xy, std::f32::consts::TAU / 4.0)
        );
        dbg!(
            vec.rotate_by(&rotor_yz),
            vec.rotate_around(axis_yz, std::f32::consts::TAU / 4.0)
        );
        dbg!(
            vec.rotate_by(&rotor_zx),
            vec.rotate_around(axis_zx, std::f32::consts::TAU / 4.0)
        );

        assert!(vec.rotate_by(&rotor_xy).is_close(
            vec.rotate_around(axis_xy, std::f32::consts::TAU / 4.0),
            1.0e-3
        ));
        assert!(vec.rotate_by(&rotor_yz).is_close(
            vec.rotate_around(axis_yz, std::f32::consts::TAU / 4.0),
            1.0e-3
        ));
        assert!(vec.rotate_by(&rotor_zx).is_close(
            vec.rotate_around(axis_zx, std::f32::consts::TAU / 4.0),
            1.0e-3
        ));
    }*/
}
