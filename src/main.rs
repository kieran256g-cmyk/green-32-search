mod cli;
mod constructions;
mod engine;
#[cfg(test)]
mod tests;

use engine::*;
use rand::{rngs::StdRng, SeedableRng};
use rayon::prelude::*;
use std::time::Instant;

fn powers() {
    println!("POWERS-OF-TWO EXPERIMENT\np requested_n actual_n G G/sqrt(p) G/(p/n) E/n^3");
    for p in [
        17, 31, 37, 41, 43, 47, 53, 61, 71, 73, 101, 127, 151, 179, 197, 251, 307, 401, 503,
    ] {
        let requested = set_size(p);
        let mut a = Vec::new();
        let mut x = 1;
        for _ in 0..requested {
            a.push((x + p - 1) % p);
            x = x * 2 % p;
        }
        a.sort_unstable();
        a.dedup();
        let n = a.len();
        let g = Scorer::new(p, None, 0)
            .score(&a, p, &mut 1, &mut Vec::new())
            .unwrap();
        println!(
            "{} {} {} {} {:.6} {:.6} {:.6}",
            p,
            requested,
            n,
            g,
            g as f64 / (p as f64).sqrt(),
            g as f64 * n as f64 / p as f64,
            energy(&a, p) as f64 / (n as f64).powi(3)
        );
    }
    println!(
        "When actual_n differs from requested_n, that row is not a set of the requested size."
    );
}

fn energy_experiment(p: usize, samples: usize, seed: u64) {
    let n = set_size(p);
    let mut records: Vec<_> = (0..samples)
        .into_par_iter()
        .map(|i| {
            let mut rng = StdRng::seed_from_u64(seed.wrapping_add(i as u64));
            let a = random_set(p, n, &mut rng);
            let g = Scorer::new(p, None, 0)
                .score(&a, p, &mut 1, &mut Vec::with_capacity(n))
                .unwrap();
            (energy(&a, p), g, a)
        })
        .collect();
    records.sort_unstable();
    println!("LOWEST-ENERGY SETS");
    for (e, g, a) in records.iter().take(20) {
        println!(
            "E={} G={} E/n^3={:.6} A={:?}",
            e,
            g,
            *e as f64 / (n as f64).powi(3),
            a
        );
    }
    records.sort_by(|a, b| (a.1, a.0, &a.2).cmp(&(b.1, b.0, &b.2)));
    println!("SMALLEST-G SETS (among {} independent samples)", samples);
    for (e, g, a) in records.iter().take(20) {
        println!(
            "E={} G={} E/n^3={:.6} A={:?}",
            e,
            g,
            *e as f64 / (n as f64).powi(3),
            a
        );
    }
    let mean_e = records.iter().map(|r| r.0 as f64).sum::<f64>() / samples as f64;
    let mean_g = records.iter().map(|r| r.1 as f64).sum::<f64>() / samples as f64;
    let mut covariance = 0.0;
    let mut ve = 0.0;
    let mut vg = 0.0;
    for (e, g, _) in &records {
        let x = *e as f64 - mean_e;
        let y = *g as f64 - mean_g;
        covariance += x * y;
        ve += x * x;
        vg += y * y;
    }
    if ve == 0.0 || vg == 0.0 {
        println!("Correlation undefined: at least one quantity has zero variance.");
    } else {
        println!(
            "Correlation between E(A) and G(A): {:.4}",
            covariance / (ve * vg).sqrt()
        );
    }
}

fn run() -> Result<(), String> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let Some(cfg) = cli::Config::parse(&args)? else {
        print!("{}", cli::HELP);
        return Ok(());
    };
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(cfg.threads)
        .build()
        .map_err(|e| e.to_string())?;
    pool.install(|| {
        let started = Instant::now();
        if cfg.method == "verify" {
            let path = cfg.input.as_ref().unwrap();
            let text = std::fs::read_to_string(path).map_err(|e| format!("Could not read {}: {}",path,e))?;
            let (p,a) = cli::parse_candidate(&text)?;
            report(&a,p);
            if let Some(path) = &cfg.save { cli::save_candidate(path,p,&a)?; }
        } else {
            let p = cfg.p; let n = set_size(p);
            println!("GREEN #32\np = {}\nn = floor(sqrt(p)) = {}\nthreads = {}",p,n,cfg.threads);
            match cfg.method.as_str() {
                "random" => {
                    let scorer = Scorer::new(p,cfg.dilations,cfg.seed);
                    println!("Scoring {} distinct dilation pairs per completed candidate",scorer.count());
                    if scorer.exact() { println!("Mode: EXACT scores, heuristic search over sets."); }
                    else { println!("Mode: SAMPLED. The sampled maximum is only a LOWER BOUND on G(A).\nThe fixed sample can be overfit; use full verification for a valid G(A)."); }
                    let (score,a) = search(&scorer,n,cfg.steps,cfg.restarts,cfg.seed);
                    if let Some(path) = &cfg.save { cli::save_candidate(path,p,&a)?; println!("Candidate saved to {}",path); }
                    if !scorer.exact() {
                        println!("\nSAMPLED SEARCH RESULT (NOT EXACT G(A))\nA = {:?}\nsampled maximum = {}\nsampled maximum/sqrt(p) = {:.6}",a,score,score as f64/(p as f64).sqrt());
                    }
                    if scorer.exact() || cfg.verify { report(&a,p); }
                    else { println!("Exact G(A) remains unknown. Save with --save FILE, then use --method verify --input FILE."); }
                }
                "exhaustive" => {
                    println!("Searching {} sets containing zero, streamed without storing all candidates.",binom(p-1,n-1).unwrap());
                    let best = exhaustive(p,n);
                    println!("EXHAUSTIVE MINIMUM G(A) = {}",best[0].0);
                    for (i,(g,a)) in best.iter().enumerate() { println!("#{} G(A)={} A={:?}",i+1,g,a); }
                    if let Some(path) = &cfg.save { cli::save_candidate(path,p,&best[0].1)?; }
                    report(&best[0].1,p);
                }
                "powers" => powers(),
                "construct" => constructions::run(&cfg)?,
                "energy" => energy_experiment(p,cfg.samples,cfg.seed),
                _ => unreachable!(),
            }
        }
        eprintln!("Elapsed total: {:.3} seconds",started.elapsed().as_secs_f64());
        Ok(())
    })
}

fn main() {
    if let Err(error) = run() {
        eprintln!("Error: {}", error);
        std::process::exit(1);
    }
}
