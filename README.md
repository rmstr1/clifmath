# clifmath

A generic Clifford Algebra library for Rust.

## Requirements

This library relies on unstable compile-time generic features and requires a Rust nightly toolchain.

To use this library, enable the following features in your crate root:

```rust
#![feature(
    gca_min_const_items,
    gca_const_items,
    gca_macroless_args,
    generic_const_items
)]
```

## Usage

`clifmath` represents $k$-vectors using the type `KVec<F, K, P, Q, R>`, where:
- `F`: Scalar type (e.g., `f32`, `f64`, `i32`, `BigInt`)
- `K`: Grade of the $k$-vector ($0$ = scalar, $1$ = vector, $2$ = bivector, etc.)
- `P, Q, R`: Metric signature $(p, q, r)$ of the Clifford algebra $\text{Cl}(p, q, r)$

```rust
/// Example Usage

#![feature(
    gca_min_const_items,
    gca_const_items,
    gca_macroless_args,
    generic_const_items
)]

use clifmath::Vec3;

fn main() {
        let v1 = Vec3::new([1.0, 0.0, 0.0]);
        let v2 = Vec3::new([0.0, 2.0, 0.0]);
        let v3 = Vec3::new([0.0, 0.0, 3.0]);

        // Inner (dot) product
        let dot: f32 = v1.dot(v2); // 0.0

        // Exterior (wedge) product
        let plane = v1.wedge(v2); // Bivector
        let volume = plane.wedge(v3); // Trivector/Pseudoscalar

        // Hodge dual (left/right complement)
        let dual = v1.left_complement(); // Bivector

        // Geometric product of even-grade blades returns a Rotor in the even subalgebra
        let rotor_1 = plane.gprod_even(dual).normalize(); // The normalized geometric product of two bbivectors is a rotor (A nromalized element of the even subalgebra) that rotates elemets by twice the angle between the planes. 
        let rotor_2 = plane.gprod_even(v3.left_complement()).normalize();
        let rotor = rotor_1.gprod(&rotor_2); // Premultiply rotors; First apply rotor_2, then rotor1

        let rotated = v3.rotate_by(&rotor); // apply rotor to v3

        let rotation_matrix = rotor.to_mat3(); // Calculate the 3*3 rotation matrix from the rotor
}
```

## License

Licensed under the [MIT License](LICENSE).