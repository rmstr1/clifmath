use super::mat4::Mat4;
use super::matn::MatN;
use num_traits::{NumAssignRef, NumRef, Signed};

/// column-major 3 x 3 matrix based on Vec3
pub type Mat3<F> = MatN<F, 3>;

impl<F> Mat3<F>
where
    F: Copy + Clone + NumRef + NumAssignRef + Signed,
{
    pub fn to_mat4(self) -> Mat4<F> {
        Mat4::from_cols([
            [self.cols[0][0], self.cols[0][1], self.cols[0][2], F::zero()],
            [self.cols[1][0], self.cols[1][1], self.cols[1][2], F::zero()],
            [self.cols[2][0], self.cols[2][1], self.cols[2][2], F::zero()],
            [F::zero(), F::zero(), F::zero(), F::one()],
        ])
    }
}
