use std::ops::{Add, Mul, Neg};

#[derive(Copy, Clone, Debug, Default, PartialEq)]
pub struct Bivec3 {
    pub yz: f32, // magnitude of e2e3
    pub zx: f32, // magnitude of e3e1
    pub xy: f32, // magnitude of e1e2
}

#[inline]
pub const fn bivec3(yz: f32, zx: f32, xy: f32) -> Bivec3 {
    Bivec3::new(yz, zx, xy)
}

impl Bivec3 {
    #[inline]
    pub const fn new(yz: f32, zx: f32, xy: f32) -> Self {
        Self { yz, zx, xy }
    }

    #[inline]
    pub fn g(self, other: Bivec3) -> (f32, Self) {
        let s = -self.yz * other.yz - self.zx * other.zx - self.xy * other.xy;
        let bv = Self {
            yz: -self.zx * other.xy + self.xy * other.zx,
            zx: self.yz * other.xy - self.xy * other.yz,
            xy: -self.yz * other.zx + self.zx * other.yz,
        };
        (s, bv)
    }
}

impl Add<Self> for Bivec3 {
    type Output = Self;

    #[inline]
    fn add(self, rhs: Bivec3) -> Self {
        Self::new(self.yz + rhs.yz, self.zx + rhs.zx, self.xy + rhs.xy)
    }
}

impl Mul<f32> for Bivec3 {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: f32) -> Self {
        Self::new(self.yz * rhs, self.zx * rhs, self.xy * rhs)
    }
}

impl Neg for Bivec3 {
    type Output = Self;

    #[inline]
    fn neg(self) -> Self {
        Self::new(self.yz * -1.0, self.zx * -1.0, self.xy * -1.0)
    }
}
