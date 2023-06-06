// ops: -C opt-level=3
const SIGNATURE: [i8; 4] = [1, 1, -1, 0];

pub fn dot1(a: [f32; 4], b: [f32; 4]) -> f32 {
    a.into_iter()
        .zip(b.into_iter())
        .zip(SIGNATURE.iter())
        .filter_map(|((a, b), sign)| {
            if sign < &0 {
                Some(a * b)
            } else if sign > &0 {
                Some(-(a * b))
            } else {
                None
            }
        })
        .sum()
}

const OPTSIGNATURE: [Option<bool>; 4] = [Some(true), Some(true), Some(false), None];

pub fn dotopt(a: [f32; 4], b: [f32; 4]) -> f32 {
    a.into_iter()
        .zip(b.into_iter())
        .zip(OPTSIGNATURE.iter())
        .filter_map(
            |((a, b), sign)| match sign {
                Some(true) => Some(a * b),
                Some(false) => Some(-a * b),
                None => None,
            }, //if sign < &0 {Some(a * b)} else if sign > &0 {Some(-(a * b))} else {None}
        )
        .sum()
}

pub fn dot2(a: [f32; 4], b: [f32; 4]) -> f32 {
    let mut sum = 0.0;
    let mut index = 0;
    while index < 4 {
        let a = a[index];
        let b = b[index];
        let sign = SIGNATURE[index];
        if sign < 0 {
            sum += a * b
        } else if sign > 0 {
            sum -= a * b
        }
        index += 1;
    }
    sum
}

pub fn dot3(a: [f32; 4], b: [f32; 4]) -> f32 {
    let mut sum = 0.0;
    let mut index = 0;
    while index < 4 {
        let a = a[index];
        let b = b[index];
        let sign = SIGNATURE[index];
        sum += (sign as f32) * (a * b);
        index += 1;
    }
    sum
}

pub fn basedot(a: [f32; 4], b: [f32; 4]) -> f32 {
    a[0] * b[0] + a[1] * b[1] - a[2] * b[2]
}
