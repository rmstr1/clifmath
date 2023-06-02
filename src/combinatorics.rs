pub const fn factorial(n: u64) -> u64 {
    match n {
        0 | 1 => 1,
        2..=20 => factorial(n - 1) * n,
        _ => panic!(),
    }
}

pub const fn binomial(n: u64, k: u64) -> u64 {
    match (n, k) {
        (n, k) if n > k => panic!(),
        (_, k) if k == 0 => 1,
        (n, k) if k > (n / 2) => binomial(n, n - k),
        _ => n * binomial(n - 1, k - 1) / k,
    }
}

// TODO: Cayley table from signature
// https://en.wikipedia.org/wiki/Cayley_table
// note: the Cayley table of a group is an example of a latin square.
