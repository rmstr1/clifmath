use super::clif_even::ClifEven;
use super::kvec::KVec;
use super::mat3::Mat3;
use super::mat4::Mat4;
use super::vec3::Vec3;
use num_traits::{NumAssignRef, NumRef, Signed};

pub type Rotor3<F> = ClifEven<F, 3, 0, 0>;

impl<F> Rotor3<F>
where
    F: Clone + NumRef + NumAssignRef + Signed,
{
    #[inline]
    pub fn from_scalar_and_bivec(s: F, bv: KVec<F, 2, 3, 0, 0>) -> Self {
        let coefs = [
            s,
            bv.coefs[0].clone(), // e0e1
            bv.coefs[1].clone(), // e0e2
            bv.coefs[2].clone(), // e1e2
        ];
        Self::new(coefs)
    }

    /// plane: unit bivector defining the rotation plane,
    /// theta: angle of rotation, [0, TAU), right hand rule
    #[inline]
    pub fn from_angle_and_plane(theta: F, plane: KVec<F, 2, 3, 0, 0>) -> Self
    where
        F: num_traits::Float,
    {
        // use (-theta) in the formula so rotation in positive theta direction
        // correspods to rotation in positive direction of the plane bivector orientation
        let one_half = F::one() / F::from(2.0).unwrap();
        Self::from_scalar_and_bivec((-theta * one_half).cos(), plane * (-theta * one_half).sin())
    }

    /// axis: unit vector defining the axis of rotation,
    /// theta: angle of rotation, [0, TAU), right hand rule
    #[inline]
    pub fn from_angle_and_axis(theta: F, axis: Vec3<F>) -> Self
    where
        F: num_traits::Float,
    {
        Self::from_angle_and_plane(theta, axis.left_complement())
    }

    #[inline]
    pub fn rotate_onto(v: Vec3<F>, onto: Vec3<F>) -> Self
    where
        F: num_traits::Float,
    {
        let v_unit = v.normalize();
        let onto_unit = onto.normalize();
        let theta = v_unit.dot(onto_unit).acos();
        Self::from_angle_and_plane(theta, v_unit.wedge(onto_unit))
    }

    #[inline]
    pub fn rotate_towards(v: Vec3<F>, towards: Vec3<F>, theta_max: F) -> Self
    where
        F: num_traits::Float,
    {
        let v_unit = v.normalize();
        let towards_unit = towards.normalize();
        let theta = v_unit.dot(towards_unit).acos().min(theta_max);
        Self::from_angle_and_plane(theta, v_unit.wedge(towards_unit))
    }

    #[inline]
    pub const fn s(&self) -> &F {
        &self.coefs[0]
    }

    #[inline]
    pub fn bv(&self) -> KVec<F, 2, 3, 0, 0> {
        KVec::<F, 2, 3, 0, 0>::new([
            self.coefs[1].clone(), // e0e1
            self.coefs[2].clone(), // e0e2
            self.coefs[3].clone(), // e1e2
        ])
    }

    pub fn to_mat3(&self) -> Mat3<F>
    where
        F: num_traits::Float,
    {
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

        let two = F::from(2.0).unwrap();

        let col_x = [ww + xx - yy - zz, two * (wz + xy), -two * (wy - xz)];
        let col_y = [-two * (wz - xy), ww + yy - zz - xx, two * (wx + yz)];
        let col_z = [two * (wy + xz), -two * (wx - yz), ww + zz - yy - xx];

        Mat3::from_cols([col_x, col_y, col_z])
    }

    pub fn to_mat4(&self) -> Mat4<F>
    where
        F: num_traits::Float,
    {
        self.to_mat3().to_mat4()
    }

    /// Uses the geometric product of the clifford algebta to rotate a vector to rotate vec3
    #[inline]
    pub fn rotate_vec3_slow(&self, v: Vec3<F>) -> Vec3<F> {
        self.to_clif()
            .gprod(&v.to_clif())
            .gprod(&self.to_clif().reverse())
            .grade_project::<1>()
    }

    /// Fast rotation calculation without geometric product
    #[inline]
    pub fn rotate_vec3(&self, v: Vec3<F>) -> Vec3<F>
    where
        F: num_traits::Float,
    {
        let ax = -self.bv().left_complement();
        let t = ax.cross(v) * F::from(2.0).unwrap();
        v + t * self.s().clone() + ax.cross(t)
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
            vec.rotate_around(axis_xy, std::F::consts::TAU / 4.0)
        );
        dbg!(
            vec.rotate_by(&rotor_yz),
            vec.rotate_around(axis_yz, std::F::consts::TAU / 4.0)
        );
        dbg!(
            vec.rotate_by(&rotor_zx),
            vec.rotate_around(axis_zx, std::F::consts::TAU / 4.0)
        );

        assert!(vec.rotate_by(&rotor_xy).is_close(
            vec.rotate_around(axis_xy, std::F::consts::TAU / 4.0),
            1.0e-3
        ));
        assert!(vec.rotate_by(&rotor_yz).is_close(
            vec.rotate_around(axis_yz, std::F::consts::TAU / 4.0),
            1.0e-3
        ));
        assert!(vec.rotate_by(&rotor_zx).is_close(
            vec.rotate_around(axis_zx, std::F::consts::TAU / 4.0),
            1.0e-3
        ));
    }*/
}
