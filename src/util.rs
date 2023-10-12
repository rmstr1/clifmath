/// Trait for constraining const generics
pub struct Assert<const COND: bool> {}

/// Trait for constraining const generics
pub trait IsTrue {}

impl IsTrue for Assert<true> {}

#[cfg(test)]
pub fn display_table<T, const N: usize>(table: &[[Option<(i8, T)>; N]; N])
where
    T: std::string::ToString,
{
    for row in table {
        for entry in row {
            let display = if let Some((sign, blade)) = entry {
                if sign > &0 {
                    " ".to_string() + &blade.to_string()
                } else {
                    "-".to_string() + &blade.to_string()
                }
            } else {
                "_".to_string()
            };
            print!("{: >11} ", display);
        }
        println!("");
    }
}
