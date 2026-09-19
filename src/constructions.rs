use crate::cli::{save_candidate, Config};
use crate::engine::{exact_gaps, gap, random_set, set_size};
use rand::{rngs::StdRng, SeedableRng};

pub const NAMES: [&str; 5] = ["clustered", "spaced", "powers", "squares", "random"];

pub fn generate(name: &str, p: usize, seed: u64) -> Vec<usize> {
    let n = set_size(p);
    let mut a = match name {
        "clustered" => (0..n).collect(),
        "spaced" => (0..n).map(|k| k * p / n).collect(),
        "powers" => {
            let mut x = 1;
            (0..n)
                .map(|_| {
                    let point = (x + p - 1) % p;
                    x = 2 * x % p;
                    point
                })
                .collect()
        }
        "squares" => (0..n).map(|k| k * k % p).collect(),
        "random" => random_set(p, n, &mut StdRng::seed_from_u64(seed)),
        _ => unreachable!("construction name must be validated"),
    };
    a.sort_unstable();
    a.dedup();
    a
}

pub fn run_for_prime(p: usize, cfg: &Config) -> Result<(), String> {
    let n = set_size(p);
    println!("CONSTRUCTION COMPARISON: lower G(A) is better.");
    println!("Every n-point set has ceil((p-n)/n) <= G(A) <= p-n.");
    println!(
        "Here these bounds are {} <= G(A) <= {}.",
        (p - n).div_ceil(n),
        p - n
    );
    let names = if cfg.construction == "all" {
        NAMES.to_vec()
    } else {
        vec![cfg.construction.as_str()]
    };
    for name in names {
        let a = generate(name, p, cfg.seed);
        println!("\nCONSTRUCTION: {}\nA = {:?}", name, a);
        if a.len() != n {
            let message = format!("{} yields {} distinct points, but {} are required. Repeated points are not counted twice.", name, a.len(), n);
            if cfg.construction != "all" {
                return Err(message);
            }
            println!("Skipped: {}", message);
            continue;
        }
        if let Some(path) = &cfg.save {
            let path = path.replace("{p}", &p.to_string());
            save_candidate(&path, p, &a)?;
            println!("Candidate saved to {} before verification.", path);
        }
        let original_gap = gap(&a, 1, p, &mut Vec::with_capacity(n));
        // Exact scan rather than inferring G from how the set looks at d=1.
        let gaps = exact_gaps(&a, p);
        let g = *gaps.iter().max().unwrap();
        let witness = gaps.iter().position(|&value| value == g).unwrap() + 1;
        println!(
            "gap at d=1 = {}\nexact G(A) = {}\nG(A)/sqrt(p) = {:.6}\nexample worst multiplier = {}",
            original_gap,
            g,
            g as f64 / (p as f64).sqrt(),
            witness
        );
        if name == "clustered" {
            println!("Consecutive points leave p-n empty positions; they attain the largest possible G(A).");
        } else if name == "spaced" {
            println!("Although evenly spaced at d=1, multiplication by n={} makes a consecutive cyclic block, so G(A)=p-n.", n);
        }
    }
    println!("These are explicit examples, not a proof of the smallest possible G(A).");
    Ok(())
}
