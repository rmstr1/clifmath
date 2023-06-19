use super::clif_even::ClifEven;
use super::kvec::KVec;
use super::mat3::Mat3;
use super::mat4::Mat4;
use super::vec3::Vec3;

pub type Rotor3 = ClifEven<3, 0, 0>;

impl Rotor3 {
    #[inline]
    pub const fn from_scalar_and_bivec(s: f32, bv: KVec<2, 3, 0, 0>) -> Self {
        let coefs = [s, bv.coefs[0], bv.coefs[1], bv.coefs[2]];
        Self::new(coefs)
    }

    /// plane: unit bivector defining the rotation plane,
    /// theta: angle of rotation, [0, TAU), right hand rule
    #[inline]
    pub fn from_angle_and_plane(theta: f32, plane: KVec<2, 3, 0, 0>) -> Self {
        Self::from_scalar_and_bivec((theta / 2.0).cos(), plane * (theta / 2.0).sin())
    }

    /// axis: unit vector defining the axis of rotation,
    /// theta: angle of rotation, [0, TAU), right hand rule
    #[inline]
    pub fn from_angle_and_axis(theta: f32, axis: Vec3) -> Self {
        Self::from_angle_and_plane(theta, axis.left_complement())
    }

    #[inline]
    pub fn look_at(v: Vec3, look_at: Vec3) -> Self {
        let v_unit = v.normalize();
        let look_at_unit = look_at.normalize();
        let theta = v_unit.dot(look_at_unit).acos();
        Self::from_angle_and_plane(theta, v_unit.wedge(look_at_unit))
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
    pub const fn bv(&self) -> KVec<2, 3, 0, 0> {
        KVec::<2, 3, 0, 0>::new([self.coefs[1], self.coefs[2], self.coefs[3]])
    }

    pub fn to_mat3(&self) -> Mat3 {
        let s = self.coefs[0];
        let xy = self.coefs[1];
        let zx = -self.coefs[2];
        let yz = self.coefs[3];

        let ss = s.powi(2);
        let aa = xy.powi(2);
        let bb = zx.powi(2);
        let cc = yz.powi(2);

        let sa = s * xy;
        let sb = s * zx;
        let sc = s * yz;

        let ab = xy * zx;
        let bc = zx * yz;
        let ca = yz * xy;

        let col_x = [ss + aa - bb - cc, 2.0 * (sc + ab), -2.0 * (sb - ca)];
        let col_y = [-2.0 * (sc - ab), ss - aa + bb - cc, 2.0 * (sa + bc)];
        let col_z = [2.0 * (sb + ca), -2.0 * (sa - bc), ss - aa - bb + cc];

        Mat3::from_cols([col_x, col_y, col_z])
    }

    pub fn to_mat4(&self) -> Mat4 {
        self.to_mat3().to_mat4()
    }

    /// Fast rotation calculation without geometric product
    /// TODO: use bv, v wedge or commutator product instead of complement + cross product?
    #[inline]
    pub fn rotate_vec3(&self, v: Vec3) -> Vec3 {
        let ax = self.bv().left_complement();
        let t = ax.cross(v) * 2.0;
        v + t * self.s() + ax.cross(t)
    }
}
