use super::matn::MatN;
use super::vec3::Vec3;
use num_traits::{NumAssignRef, NumRef, Signed};

pub type Mat4<F> = MatN<F, 4>;

impl<F> Mat4<F>
where
    F: Copy + Clone + NumRef + NumAssignRef + Signed,
{
    pub fn translation(vec: Vec3<F>) -> Self {
        Self::from_cols([
            [F::one(), F::zero(), F::zero(), F::zero()],
            [F::zero(), F::one(), F::zero(), F::zero()],
            [F::zero(), F::zero(), F::one(), F::zero()],
            [vec.coefs[0], vec.coefs[1], vec.coefs[2], F::one()],
        ])
    }

    pub fn scale(vec: Vec3<F>) -> Self {
        Self::from_cols([
            [vec.coefs[0], F::zero(), F::zero(), F::zero()],
            [F::zero(), vec.coefs[1], F::zero(), F::zero()],
            [F::zero(), F::zero(), vec.coefs[2], F::zero()],
            [F::zero(), F::zero(), F::zero(), F::one()],
        ])
    }

    /// Generate the view matrix from camera parameters,
    /// assuming a right handed coordinate system with the camera looking into the -z direction in view-space.
    ///
    /// position: camera position in world space;
    /// camera_forward: camera forward vector in world space;
    /// global_up: clobal up direction in world space;
    /// NOTE: Forward and up vector must not be colinear.
    ///
    /// v' (in view space) = M * v (in world space)
    pub fn view_transform(position: Vec3<F>, camera_forward: Vec3<F>, global_up: Vec3<F>) -> Self
    where
        F: num_traits::Float,
    {
        let forward = -camera_forward;
        let up = global_up.reject_from(forward).normalize();
        let right = up.cross(forward);
        Self::from_cols([
            right.with_w(F::zero()).coefs,
            up.with_w(F::zero()).coefs,
            forward.with_w(F::zero()).coefs,
            [
                right.dot(-position),
                up.dot(-position),
                forward.dot(-position),
                F::one(),
            ],
        ])
    }

    /// fov_y_rad: vertical field of view in radiants [0, TAU)
    /// aspect: viewport aspect ratio (width / height)
    /// n: distance to near clipping plane
    /// f: distance to far clipping plane
    pub fn perspective(fov_y_rad: F, aspect: F, n: F, f: F) -> Self
    where
        F: num_traits::Float,
    {
        let two = F::from(2.0).unwrap();
        let focal_length = F::one() / (fov_y_rad / two).tan();
        Self::from_cols([
            [focal_length / aspect, F::zero(), F::zero(), F::zero()],
            [F::zero(), focal_length, F::zero(), F::zero()],
            [F::zero(), F::zero(), -(f + n) / (f - n), -F::one()],
            [F::zero(), F::zero(), -two * f * n / (f - n), F::zero()],
        ])
    }

    /// r: distance to right clipping plane (= -distance to left clipping plane)
    /// t: distance to top clipping plane (= -distance to bottom clipping plane)
    /// n: distance to near clipping plane
    /// f: distance to far clipping plane
    pub fn orthographic(right: F, top: F, n: F, f: F) -> Self
    where
        F: num_traits::Float,
    {
        let two = F::from(2.0).unwrap();
        Self::from_cols([
            [F::one() / right, F::zero(), F::zero(), F::zero()],
            [F::zero(), F::one() / top, F::zero(), F::zero()],
            [F::zero(), F::zero(), -two / (f - n), F::zero()],
            [F::zero(), F::zero(), -(f + n) / (f - n), F::one()],
        ])
    }

    #[inline]
    pub fn to_array_col_major(&self) -> [F; 4 * 4] {
        let mut res = [F::zero(); 4 * 4];
        for col_index in 0..4 {
            for row_index in 0..4 {
                res[col_index * 4 + row_index] = self.cols[col_index][row_index]
            }
        }
        res
    }
}
