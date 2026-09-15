use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rayon::prelude::*;

use std::collections::HashMap;
use std::env;
use std::sync::{
    atomic::{AtomicUsize, Ordering},
    Arc, Mutex,
};
use std::time::Instant;


// ============================================================
// BASIC FUNCTIONS
// ============================================================

fn is_prime(p: usize) -> bool {
    if p < 2 {
        return false;
    }

    if p % 2 == 0 {
        return p == 2;
    }

    let mut q = 3;

    while q * q <= p {
        if p % q == 0 {
            return false;
        }

        q += 2;
    }

    true
}


// ============================================================
// BINOMIAL COEFFICIENT
// ============================================================

fn binom(n: usize, k: usize) -> usize {
    if k > n {
        return 0;
    }

    let k = k.min(n - k);

    let mut result = 1usize;

    for i in 1..=k {
        result = result * (n - k + i) / i;
    }

    result
}


// ============================================================
// GAP CALCULATION
// ============================================================

/*
    For a subset S of F_p:

        S = {x_1, ..., x_n}

    sorted cyclically, the gaps are

        x_{i+1} - x_i - 1

    and the wrap-around gap

        p - x_n + x_1 - 1.

    The largest of these is gap(S).

    This is considerably faster than constructing a p-element
    Boolean array when n << p.
*/

fn gap_dilate(a: &[usize], d: usize, p: usize) -> usize {
    let mut values = Vec::with_capacity(a.len());

    for &x in a {
        values.push((d * x) % p);
    }

    values.sort_unstable();

    let mut best = 0usize;

    for i in 0..values.len() - 1 {
        let gap = values[i + 1] - values[i] - 1;

        if gap > best {
            best = gap;
        }
    }

    // Cyclic wrap-around gap.
    let wrap = p - values[values.len() - 1] + values[0] - 1;

    if wrap > best {
        best = wrap;
    }

    best
}


fn all_dilate_gaps(a: &[usize], p: usize) -> Vec<usize> {
    (1..p)
        .map(|d| gap_dilate(a, d, p))
        .collect()
}


/*
    Green #32 quantity:

        G(A) = max_{d != 0} gap(dA)
*/

fn g(a: &[usize], p: usize) -> usize {
    (1..p)
        .map(|d| gap_dilate(a, d, p))
        .max()
        .unwrap_or(0)
}


fn worst_dilations(a: &[usize], p: usize) -> (usize, Vec<usize>) {
    let mut maximum = 0usize;
    let mut worst = Vec::new();

    for d in 1..p {
        let gap = gap_dilate(a, d, p);

        if gap > maximum {
            maximum = gap;
            worst.clear();
            worst.push(d);
        } else if gap == maximum {
            worst.push(d);
        }
    }

    (maximum, worst)
}


// ============================================================
// ADDITIVE ENERGY
// ============================================================

/*
    E(A) =
        #{(a,b,c,d) in A^4 :
          a+b = c+d mod p}

    We calculate

        E(A) = sum_x r(x)^2
*/

fn additive_energy(a: &[usize], p: usize) -> u64 {
    let mut counts = vec![0u64; p];

    for &x in a {
        for &y in a {
            counts[(x + y) % p] += 1;
        }
    }

    counts
        .iter()
        .map(|x| x * x)
        .sum()
}


// ============================================================
// SUMSET / DIFFERENCE SET
// ============================================================

fn sumset_size(a: &[usize], p: usize) -> usize {
    let mut present = vec![false; p];

    for &x in a {
        for &y in a {
            present[(x + y) % p] = true;
        }
    }

    present.iter().filter(|&&x| x).count()
}


fn difference_set_size(a: &[usize], p: usize) -> usize {
    let mut present = vec![false; p];

    for &x in a {
        for &y in a {
            present[(x + p - y) % p] = true;
        }
    }

    present.iter().filter(|&&x| x).count()
}


// ============================================================
// STATISTICS
// ============================================================

fn print_statistics(a: &[usize], p: usize) {
    let mut a = a.to_vec();

    a.sort_unstable();

    let n = a.len();

    let (maximum_gap, worst) = worst_dilations(&a, p);

    let energy = additive_energy(&a, p);

    let sum_size = sumset_size(&a, p);

    let difference_size = difference_set_size(&a, p);

    println!();
    println!("=================================================================");
    println!("RESULT");
    println!("=================================================================");

    println!("p                 = {}", p);
    println!("n                 = {}", n);
    println!("A                 = {:?}", a);

    println!();

    println!("G(A)              = {}", maximum_gap);

    println!(
        "G(A)/sqrt(p)      = {:.6}",
        maximum_gap as f64 / (p as f64).sqrt()
    );

    println!(
        "G(A)/(p/n)        = {:.6}",
        maximum_gap as f64 / (p as f64 / n as f64)
    );

    println!();

    println!("worst dilations   = {:?}", worst);

    println!();

    println!("E(A)              = {}", energy);

    println!(
        "E(A)/n^3          = {:.6}",
        energy as f64 / (n as f64).powi(3)
    );

    println!();

    println!("|A+A|             = {}", sum_size);

    println!("|A-A|             = {}", difference_size);

    println!("=================================================================");
}


// ============================================================
// GAP DISTRIBUTION
// ============================================================

fn print_gap_distribution(a: &[usize], p: usize) {
    let gaps = all_dilate_gaps(a, p);

    let mut distribution: HashMap<usize, usize> = HashMap::new();

    for gap in &gaps {
        *distribution.entry(*gap).or_insert(0) += 1;
    }

    let mut keys: Vec<usize> =
        distribution.keys().copied().collect();

    keys.sort_unstable();

    println!();
    println!("=================================================================");
    println!("DILATE GAP DISTRIBUTION");
    println!("=================================================================");

    for gap in keys {
        println!(
            "gap = {:3} : {:3} dilates",
            gap,
            distribution[&gap]
        );
    }

    let minimum = gaps.iter().min().unwrap();
    let maximum = gaps.iter().max().unwrap();

    let mean =
        gaps.iter().sum::<usize>() as f64 /
        gaps.len() as f64;

    println!();

    println!("minimum gap = {}", minimum);
    println!("maximum gap = {}", maximum);
    println!("mean gap    = {:.3}", mean);

    println!("=================================================================");
}


// ============================================================
// RANDOM SETS
// ============================================================

fn random_set(
    p: usize,
    n: usize,
    rng: &mut StdRng,
) -> Vec<usize> {
    /*
        Partial Fisher-Yates shuffle.

        This avoids creating a HashSet and repeatedly sampling
        duplicate values.
    */

    let mut values: Vec<usize> =
        (0..p).collect();

    for i in 0..n {
        let j = rng.gen_range(i..p);

        values.swap(i, j);
    }

    values.truncate(n);

    values.sort_unstable();

    values
}


// ============================================================
// MUTATION
// ============================================================

fn mutate(
    a: &[usize],
    p: usize,
    rng: &mut StdRng,
) -> Vec<usize> {
    let mut result = a.to_vec();

    let remove_index =
        rng.gen_range(0..result.len());

    loop {
        let new_value =
            rng.gen_range(0..p);

        if !result.contains(&new_value) {
            result[remove_index] = new_value;
            break;
        }
    }

    result.sort_unstable();

    result
}


// ============================================================
// EXHAUSTIVE SEARCH
// ============================================================

/*
    Translation does not change G(A).

    Therefore every translation class has a representative
    containing 0.

    Instead of generating all C(p,n) sets and canonicalizing
    them afterward, we directly enumerate

        {0} U B

    where

        B subset {1,...,p-1}

    and |B| = n-1.

    Thus the number of sets searched is

        C(p-1,n-1).

    This is exactly the number of translation classes.
*/

fn exhaustive_sets(
    p: usize,
    n: usize,
) -> Vec<Vec<usize>> {
    fn recurse(
        start: usize,
        need: usize,
        p: usize,
        current: &mut Vec<usize>,
        output: &mut Vec<Vec<usize>>,
    ) {
        if need == 0 {
            output.push(current.clone());
            return;
        }

        for x in start..=(p - need) {
            current.push(x);

            recurse(
                x + 1,
                need - 1,
                p,
                current,
                output,
            );

            current.pop();
        }
    }

    let mut output = Vec::new();

    let mut current = vec![0];

    recurse(
        1,
        n - 1,
        p,
        &mut current,
        &mut output,
    );

    output
}


fn exhaustive_search(
    p: usize,
    n: usize,
    keep: usize,
) {
    let total =
        binom(p - 1, n - 1);

    println!(
        "Searching C({},{}) = {} translation-canonical sets...",
        p - 1,
        n - 1,
        total
    );

    println!(
        "(Every set has been translated so that 0 is in A.)"
    );

    let sets =
        exhaustive_sets(p, n);

    let checked =
        AtomicUsize::new(0);

    /*
        Shared list containing the best sets found so far.
    */

    let best =
        Arc::new(
            Mutex::new(
                Vec::<(usize, Vec<usize>)>::new()
            )
        );

    let start =
        Instant::now();

    sets.into_par_iter().for_each(|a| {
        let score =
            g(&a, p);

        let count =
            checked.fetch_add(
                1,
                Ordering::Relaxed
            ) + 1;

        {
            let mut best_lock =
                best.lock().unwrap();

            /*
                Keep the best `keep` sets.
            */

            best_lock.push(
                (score, a)
            );

            best_lock.sort_by_key(
                |x| x.0
            );

            if best_lock.len() > keep {
                best_lock.truncate(keep);
            }
        }

        if count % 10_000 == 0 {
            println!(
                "checked {} canonical sets",
                count
            );
        }
    });

    let elapsed =
        start.elapsed().as_secs_f64();

    println!();

    println!(
        "elapsed = {:.3} seconds",
        elapsed
    );

    let mut results =
        best.lock().unwrap().clone();

    results.sort_by_key(
        |x| x.0
    );

    println!();

    println!("BEST SETS");

    println!("-----------------------------------------------------------------");

    for (rank, (score, a))
        in results.iter().enumerate()
    {
        println!();

        println!(
            "#{}: G(A)={}",
            rank + 1,
            score
        );

        print_statistics(
            a,
            p
        );

        if rank == 0 {
            print_gap_distribution(
                a,
                p
            );
        }
    }
}


// ============================================================
// HILL CLIMBING / SIMULATED ANNEALING
// ============================================================

fn hill_climb(
    p: usize,
    n: usize,
    steps: usize,
    restarts: usize,
    seed: u64,
) {
    let mut global_best:
        Option<(usize, Vec<usize>)> = None;

    for restart in 0..restarts {
        let mut rng =
            StdRng::seed_from_u64(
                seed + restart as u64
            );

        let mut a =
            random_set(
                p,
                n,
                &mut rng
            );

        let mut score =
            g(&a, p);

        let mut temperature =
            (0.1 * score as f64)
                .max(1.0);

        for _step in 0..steps {
            let b =
                mutate(
                    &a,
                    p,
                    &mut rng
                );

            let new_score =
                g(&b, p);

            let delta =
                new_score as f64 -
                score as f64;

            let accept =
                if delta <= 0.0 {
                    true
                } else {
                    let probability =
                        (-delta /
                            temperature.max(1e-9))
                            .exp();

                    rng.gen::<f64>() <
                        probability
                };

            if accept {
                a = b;
                score = new_score;
            }

            temperature *= 0.9995;

            let is_better =
                match &global_best {
                    None => true,

                    Some((best_score, _)) =>
                        score < *best_score,
                };

            if is_better {
                global_best =
                    Some(
                        (score, a.clone())
                    );

                println!();

                println!("NEW BEST");

                println!(
                    "G = {}",
                    score
                );

                println!(
                    "G/sqrt(p) = {:.6}",
                    score as f64 /
                    (p as f64).sqrt()
                );

                println!(
                    "A = {:?}",
                    a
                );
            }
        }
    }

    if let Some((_, a)) =
        global_best
    {
        println!();

        println!(
            "BEST RANDOM RESULT"
        );

        print_statistics(
            &a,
            p
        );

        print_gap_distribution(
            &a,
            p
        );
    }
}


// ============================================================
// POWERS-OF-TWO SET
// ============================================================

fn powers_two_set(
    p: usize,
    n: usize,
) -> Vec<usize> {
    /*
        Candidate:

            {0,1,3,7,15,...}

        i.e.

            {2^k - 1 mod p}.
    */

    let mut result =
        Vec::new();

    let mut x = 1usize;

    for _ in 0..n {
        result.push(
            (x + p - 1) % p
        );

        x =
            (x * 2) % p;
    }

    result.sort_unstable();

    result.dedup();

    result
}


// ============================================================
// POWERS EXPERIMENT
// ============================================================

fn powers_experiment() {
    let primes = [
        17,
        31,
        37,
        41,
        43,
        47,
        53,
        61,
        71,
        73,
        101,
        127,
        151,
        179,
        197,
        251,
        307,
        401,
        503,
    ];

    println!();

    println!(
        "======================================================================="
    );

    println!(
        "POWERS-OF-TWO EXPERIMENT"
    );

    println!(
        "======================================================================="
    );

    println!(
        "{:>6}{:>6}{:>8}{:>14}{:>14}{:>12}",
        "p",
        "n",
        "G",
        "G/sqrt(p)",
        "G/(p/n)",
        "E/n^3"
    );

    println!(
        "-----------------------------------------------------------------------"
    );

    for &p in &primes {
        if !is_prime(p) {
            continue;
        }

        let n =
            (p as f64).sqrt()
            as usize;

        let a =
            powers_two_set(
                p,
                n
            );

        let gap =
            g(&a, p);

        let e =
            additive_energy(
                &a,
                p
            );

        println!(
            "{:6}{:6}{:8}{:14.4}{:14.4}{:12.4}",
            p,
            n,
            gap,
            gap as f64 /
                (p as f64).sqrt(),

            gap as f64 /
                (p as f64 / n as f64),

            e as f64 /
                (n as f64).powi(3)
        );
    }
}


// ============================================================
// ENERGY EXPERIMENT
// ============================================================

fn energy_experiment(
    p: usize,
    samples: usize,
    seed: u64,
) {
    let n =
        (p as f64).sqrt()
        as usize;

    let mut rng =
        StdRng::seed_from_u64(
            seed
        );

    let mut records:
        Vec<(u64, usize, Vec<usize>)>
        = Vec::with_capacity(samples);

    println!();

    println!(
        "Generating {} random sets for p={}, n={}",
        samples,
        p,
        n
    );

    for _ in 0..samples {
        let a =
            random_set(
                p,
                n,
                &mut rng
            );

        let gap =
            g(&a, p);

        let e =
            additive_energy(
                &a,
                p
            );

        records.push(
            (e, gap, a)
        );
    }

    // --------------------------------------------------------
    // LOWEST ENERGY
    // --------------------------------------------------------

    records.sort_by_key(
        |x| x.0
    );

    println!();

    println!(
        "======================================================================="
    );

    println!(
        "LOWEST-ENERGY SETS"
    );

    println!(
        "======================================================================="
    );

    for (e, gap, a)
        in records.iter().take(20)
    {
        println!(
            "E={:5}   G={:3}   E/n^3={:.4}   A={:?}",
            e,
            gap,
            *e as f64 /
                (n as f64).powi(3),
            a
        );
    }

    // --------------------------------------------------------
    // SMALLEST G
    // --------------------------------------------------------

    records.sort_by_key(
        |x| x.1
    );

    println!();

    println!(
        "======================================================================="
    );

    println!(
        "SMALLEST-G SETS"
    );

    println!(
        "======================================================================="
    );

    for (e, gap, a)
        in records.iter().take(20)
    {
        println!(
            "E={:5}   G={:3}   E/n^3={:.4}   A={:?}",
            e,
            gap,
            *e as f64 /
                (n as f64).powi(3),
            a
        );
    }

    // --------------------------------------------------------
    // CORRELATION
    // --------------------------------------------------------

    let energies:
        Vec<f64> =
        records
            .iter()
            .map(|x| x.0 as f64)
            .collect();

    let gaps:
        Vec<f64> =
        records
            .iter()
            .map(|x| x.1 as f64)
            .collect();

    let mean_energy =
        energies.iter().sum::<f64>()
        / energies.len() as f64;

    let mean_gap =
        gaps.iter().sum::<f64>()
        / gaps.len() as f64;

    let numerator =
        energies
            .iter()
            .zip(gaps.iter())
            .map(|(x, y)| {
                (x - mean_energy) *
                (y - mean_gap)
            })
            .sum::<f64>();

    let denominator_x =
        energies
            .iter()
            .map(|x| {
                (x - mean_energy).powi(2)
            })
            .sum::<f64>()
            .sqrt();

    let denominator_y =
        gaps
            .iter()
            .map(|y| {
                (y - mean_gap).powi(2)
            })
            .sum::<f64>()
            .sqrt();

    let correlation =
        numerator /
        (denominator_x * denominator_y);

    println!();

    println!(
        "Correlation between E(A) and G(A): {:.4}",
        correlation
    );
}


// ============================================================
// COMMAND LINE
// ============================================================

fn print_help() {
    println!(
        r#"
GREEN #32 EXPERIMENT

Usage:

    cargo run --release -- --p 37 --method exhaustive

Methods:

    exhaustive
        Exact search over translation-canonical sets.

    random
        Simulated annealing / hill climbing.

    energy
        Random sets and additive-energy experiment.

    powers
        Powers-of-two candidate experiment.

Options:

    --p N
        Prime modulus.

    --method METHOD
        exhaustive | random | energy | powers

    --steps N
        Number of simulated-annealing steps per restart.

    --restarts N
        Number of random restarts.

    --samples N
        Number of random sets for energy experiment.

    --seed N
        Random seed.

Examples:

    cargo run --release -- --p 31 --method exhaustive

    cargo run --release -- --p 37 --method exhaustive

    cargo run --release -- --p 53 --method exhaustive

    cargo run --release -- --p 101 --method random

    cargo run --release -- --p 101 --method random --steps 20000 --restarts 100

    cargo run --release -- --p 101 --method energy --samples 100000

    cargo run --release -- --method powers
"#
    );
}


// ============================================================
// MAIN
// ============================================================

fn main() {
    let args: Vec<String> =
        env::args().collect();

    let mut p = 37usize;

    let mut method =
        "exhaustive".to_string();

    let mut steps =
        5000usize;

    let mut restarts =
        50usize;

    let mut samples =
        10000usize;

    let mut seed =
        12345u64;

    let mut i = 1;

    while i < args.len() {
        match args[i].as_str() {
            "--p" => {
                p =
                    args[i + 1]
                        .parse()
                        .expect("Invalid p");

                i += 2;
            }

            "--method" => {
                method =
                    args[i + 1].clone();

                i += 2;
            }

            "--steps" => {
                steps =
                    args[i + 1]
                        .parse()
                        .expect("Invalid steps");

                i += 2;
            }

            "--restarts" => {
                restarts =
                    args[i + 1]
                        .parse()
                        .expect("Invalid restarts");

                i += 2;
            }

            "--samples" => {
                samples =
                    args[i + 1]
                        .parse()
                        .expect("Invalid samples");

                i += 2;
            }

            "--seed" => {
                seed =
                    args[i + 1]
                        .parse()
                        .expect("Invalid seed");

                i += 2;
            }

            "--help" | "-h" => {
                print_help();
                return;
            }

            unknown => {
                eprintln!(
                    "Unknown argument: {}",
                    unknown
                );

                eprintln!(
                    "Use --help for usage."
                );

                return;
            }
        }
    }

    // --------------------------------------------------------
    // POWERS EXPERIMENT
    // --------------------------------------------------------

    if method == "powers" {
        powers_experiment();
        return;
    }

    // --------------------------------------------------------
    // PRIME CHECK
    // --------------------------------------------------------

    if !is_prime(p) {
        panic!(
            "{} is not prime.",
            p
        );
    }

    let n =
        (p as f64).sqrt()
        as usize;

    println!();

    println!(
        "================================================================="
    );

    println!(
        "GREEN #32"
    );

    println!(
        "================================================================="
    );

    println!(
        "p = {}",
        p
    );

    println!(
        "n = floor(sqrt(p)) = {}",
        n
    );

    // --------------------------------------------------------
    // METHOD
    // --------------------------------------------------------

    match method.as_str() {
        "exhaustive" => {
            exhaustive_search(
                p,
                n,
                10
            );
        }

        "random" => {
            hill_climb(
                p,
                n,
                steps,
                restarts,
                seed
            );
        }

        "energy" => {
            energy_experiment(
                p,
                samples,
                seed
            );
        }

        _ => {
            panic!(
                "Unknown method '{}'. Use exhaustive, random, energy, or powers.",
                method
            );
        }
    }
}
