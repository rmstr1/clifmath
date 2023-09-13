use super::matn::MatN;
use super::vec3::Vec3;

pub type Mat4 = MatN<f32, 4>;

impl Mat4 {
    pub const fn translation(vec: Vec3) -> Self {
        Self::from_cols([
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
            [vec.coefs[0], vec.coefs[1], vec.coefs[2], 1.0],
        ])
    }

    pub const fn scale(vec: Vec3) -> Self {
        Self::from_cols([
            [vec.coefs[0], 0.0, 0.0, 0.0],
            [0.0, vec.coefs[1], 0.0, 0.0],
            [0.0, 0.0, vec.coefs[2], 0.0],
            [0.0, 0.0, 0.0, 1.0],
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
    pub fn view_transform(position: Vec3, camera_forward: Vec3, global_up: Vec3) -> Self {
        let forward = -camera_forward;
        let up = global_up.reject_from(forward).normalize();
        let right = up.cross(forward);
        Self::from_cols([
            right.with_w(0.0).coefs,
            up.with_w(0.0).coefs,
            forward.with_w(0.0).coefs,
            [
                right.dot(-position),
                up.dot(-position),
                forward.dot(-position),
                1.0,
            ],
        ])
    }

    /// fov_y_rad: vertical field of view in radiants [0, TAU)
    /// aspect: viewport aspect ratio (width / height)
    /// n: distance to near clipping plane
    /// f: distance to far clipping plane
    pub fn perspective(fov_y_rad: f32, aspect: f32, n: f32, f: f32) -> Self {
        let focal_length = 1.0 / (fov_y_rad / 2.0).tan();
        Self::from_cols([
            [focal_length / aspect, 0.0, 0.0, 0.0],
            [0.0, focal_length, 0.0, 0.0],
            [0.0, 0.0, -(f + n) / (f - n), -1.0],
            [0.0, 0.0, -2.0 * f * n / (f - n), 0.0],
        ])
    }

    /// r: distance to right clipping plane (= -distance to left clipping plane)
    /// t: distance to top clipping plane (= -distance to bottom clipping plane)
    /// n: distance to near clipping plane
    /// f: distance to far clipping plane
    pub fn orthographic(right: f32, top: f32, n: f32, f: f32) -> Self {
        Self::from_cols([
            [1.0 / right, 0.0, 0.0, 0.0],
            [0.0, 1.0 / top, 0.0, 0.0],
            [0.0, 0.0, -2.0 / (f - n), 0.0],
            [0.0, 0.0, -(f + n) / (f - n), 1.0],
        ])
    }

    #[inline]
    pub fn to_array_col_major(&self) -> [f32; 4 * 4] {
        let mut res = [0.0; 4 * 4];
        for col_index in 0..4 {
            for row_index in 0..4 {
                res[col_index * 4 + row_index] = self.cols[col_index][row_index]
            }
        }
        res
    }
}
