//! A Generic Clifford Algebra Library.
//!
//! GLOSSARY:
//!
//! - F ... numerical type of coefficients ("Field")
//! - P ... number of dimensions with positive signature (e_i * e_i = 1)
//! - Q ... number of dimensions with negative signature (e_i * e_i = -1)
//! - R ... number of dimensions with zero signature (e_i * e_i = 0)
//! - N ... = P + Q + R = dimension of underlying vector space
//! - K ... as in K-Vector, i.e. 1-Vector, BiVector, TriVector, ...
//! - CAYLEY_TABLE ... 2D Array, where entries [i][j] are the sign and blade encoding of the product of the ith and jth Clif/ClifEven basis blade
//! - INDEX_TABLE ... 2D Array, where entries [i][j] are the sign and resulting basis blade index of the product of the ith and jth Clif/ClifEven basis blade

#![feature(generic_const_exprs)]
#![allow(long_running_const_eval)]

pub mod blade_encoding;
mod clif;
mod clif_even;
mod clif_odd;
pub mod combinatorics;
mod kvec;
mod mat3;
mod mat4;
mod matn;
mod motor3;
mod motor4;
mod projvec3;
mod projvec4;
mod rotor3;
pub mod util;
mod vec2;
mod vec3;
mod vec4;

pub use crate::clif::Clif;
pub use crate::clif_even::ClifEven;
pub use crate::clif_odd::ClifOdd;
pub use crate::kvec::KVec;
pub use crate::mat3::Mat3;
pub use crate::mat4::Mat4;
pub use crate::matn::MatN;
pub use crate::motor3::Motor3;
pub use crate::motor4::Motor4;
pub use crate::projvec3::{ProjVec3, projvec3};
pub use crate::projvec4::{ProjVec4, projvec4};
pub use crate::rotor3::Rotor3;
pub use crate::vec2::{Vec2, vec2};
pub use crate::vec3::{Vec3, vec3};
pub use crate::vec4::{Vec4, vec4};

// re-exports
pub mod external {
    pub use num_traits;
    #[cfg(feature = "serde")]
    use serde::{Deserialize, Deserializer, Serialize, Serializer, de};
}

/*
TODO: unitize and normalize: divide only basis elements participating in norm calculation?
TODO: even subalgebra dual => even subalgebra for N%2 == 0; odd subalgebra for N % 2 != 0
= dual rotation / motor (rotation around axis given by line / translation by vector given by line)
TODO: saturating sub for KVec wedge and antiwedge dimensions? == return 0Vec if dim saturates??
TODO: remove copy trait bound so we can use BigInt?
TODO: dot, wedge, add, mul: take other as ref??
TODO: a motor / flector is an element of the dual of an Even Subalgebra (= Even Subalgebra iff number of grades in the clifford algebra is odd (Vector space dimension is even); Odd Subalgebra otherwise)
TODO: conformal GA, PARAVECTRORS; conformal GA with paravectors; multiple projective subspaces in confromal ga (e.g. Clie 2 1 u has eo = e0 + e2 or eo = e1 + e2, ...)

journals:
https://www.springer.com/journal/6

papers:
https://arxiv.org/pdf/2107.03771.pdf
*/
