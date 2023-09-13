use super::mat4::Mat4;
use super::matn::MatN;

/// column-major 3 x 3 matrix based on Vec3
pub type Mat3 = MatN<f32, 3>;

impl Mat3 {
    pub const fn to_mat4(self) -> Mat4 {
        Mat4::from_cols([
            [self.cols[0][0], self.cols[0][1], self.cols[0][2], 0.0],
            [self.cols[1][0], self.cols[1][1], self.cols[1][2], 0.0],
            [self.cols[2][0], self.cols[2][1], self.cols[2][2], 0.0],
            [0.0, 0.0, 0.0, 1.0],
        ])
    }
}
