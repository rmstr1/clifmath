/// Traits for constraining const generics
pub struct Assert<const COND: bool> {}

/// Traits for constraining const generics
pub trait IsTrue {}

impl IsTrue for Assert<true> {}
