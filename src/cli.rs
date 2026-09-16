use crate::engine::{binom, is_prime, set_size};
use std::fs;

pub const HELP: &str = r#"Green #32 search (Rust)

Usage: cargo run --release -- --p 151 --method random

Methods:
  exhaustive  Exact minimum over all floor(sqrt(p))-sets; small primes only.
  random      Simulated annealing; exact scores unless --dilations is supplied.
  construct   Compare explicit constructions for the chosen prime.
  verify      Fully check a saved candidate from --input FILE.
  energy      Independent random sets with exact gaps and additive energy.
  powers      Fixed table of powers-of-two examples (actual set sizes shown).

Options:
  --p N             Prime, default 37, maximum 100000000 on 64-bit systems.
  --method NAME     Default exhaustive.
  --steps N         Steps per random restart, default 5000.
  --restarts N      Independent random restarts, default 50.
  --seed N          Random seed, default 12345.
  --samples N       Number of sets for energy, default 10000.
  --threads N       Worker threads, default at most 4.
  --dilations N     Random method: fixed random sample of N dilation pairs.
                    A sampled maximum is a LOWER BOUND on G(A), not exact G(A).
  --verify          Random method: fully verify the final candidate (can be slow).
  --construction X  Construct method: all (default), clustered, spaced,
                    powers, squares, or random.
  --save FILE       Save a candidate. For construct, select one construction.
  --input FILE      Candidate for verify; p is read from this file.
  --help            Show this help.

Compare constructions:
  cargo run --release -- --p 151 --method construct
Save one construction:
  cargo run --release -- --p 151 --method construct --construction squares --save squares.txt
Large-prime trial:
  cargo run --release -- --p 1000003 --method random --dilations 128 --steps 200 --restarts 4 --save candidate.txt
Full verification, separately:
  cargo run --release -- --method verify --input candidate.txt

Sampled search can overfit the sampled multipliers. Only full verification
can determine G(A). Even a verified candidate does not prove a global minimum.
"#;

pub struct Config {
    pub p: usize,
    pub method: String,
    pub steps: usize,
    pub restarts: usize,
    pub samples: usize,
    pub seed: u64,
    pub threads: usize,
    pub dilations: Option<usize>,
    pub verify: bool,
    pub save: Option<String>,
    pub input: Option<String>,
    pub construction: String,
}

pub fn validate_prime(p: usize) -> Result<(), String> {
    if p > 100_000_000 || p.checked_mul(p).is_none() {
        return Err("p is outside the supported arithmetic/memory range (maximum 100000000 on 64-bit systems).".into());
    }
    if !is_prime(p) {
        return Err(format!("{} is not prime.", p));
    }
    Ok(())
}

impl Config {
    pub fn parse(args: &[String]) -> Result<Option<Self>, String> {
        let mut cfg = Self {
            p: 37,
            method: "exhaustive".into(),
            steps: 5000,
            restarts: 50,
            samples: 10000,
            seed: 12345,
            threads: std::thread::available_parallelism().map_or(1, |n| n.get().min(4)),
            dilations: None,
            verify: false,
            save: None,
            input: None,
            construction: "all".into(),
        };
        let mut i = 0;
        let mut explicit_p = false;
        let mut explicit_construction = false;
        while i < args.len() {
            let name = args[i].as_str();
            if name == "--help" || name == "-h" {
                return Ok(None);
            }
            if name == "--verify" {
                cfg.verify = true;
                i += 1;
                continue;
            }
            if ![
                "--p",
                "--method",
                "--steps",
                "--restarts",
                "--samples",
                "--seed",
                "--threads",
                "--dilations",
                "--save",
                "--input",
                "--construction",
            ]
            .contains(&name)
            {
                return Err(format!("Unknown option: {}", name));
            }
            let value = args
                .get(i + 1)
                .filter(|s| !s.starts_with("--"))
                .ok_or_else(|| format!("Missing value after {}", name))?;
            let number = || {
                value
                    .parse::<usize>()
                    .map_err(|_| format!("Invalid number for {}: {}", name, value))
            };
            match name {
                "--p" => {
                    cfg.p = number()?;
                    explicit_p = true;
                }
                "--method" => cfg.method = value.clone(),
                "--steps" => cfg.steps = number()?,
                "--restarts" => cfg.restarts = number()?,
                "--samples" => cfg.samples = number()?,
                "--seed" => cfg.seed = value.parse().map_err(|_| "Invalid seed".to_string())?,
                "--threads" => cfg.threads = number()?,
                "--dilations" => cfg.dilations = Some(number()?),
                "--save" => cfg.save = Some(value.clone()),
                "--input" => cfg.input = Some(value.clone()),
                "--construction" => {
                    cfg.construction = value.clone();
                    explicit_construction = true;
                }
                _ => unreachable!(),
            }
            i += 2;
        }
        if ![
            "exhaustive",
            "random",
            "verify",
            "energy",
            "powers",
            "construct",
        ]
        .contains(&cfg.method.as_str())
        {
            return Err("Unknown method. Use --help.".into());
        }
        if cfg.threads == 0
            || cfg.threads > 256
            || cfg.restarts == 0
            || cfg.samples == 0
            || cfg.dilations == Some(0)
        {
            return Err(
                "Threads must be 1..256; restarts, samples, and dilations must be positive.".into(),
            );
        }
        if cfg.method != "random" && (cfg.dilations.is_some() || cfg.verify) {
            return Err("--dilations and --verify apply only to --method random.".into());
        }
        if cfg.method == "verify" {
            if cfg.input.is_none() {
                return Err("Use --method verify --input FILE.".into());
            }
            if explicit_p {
                return Err("For verification, p comes from the input file; omit --p.".into());
            }
        } else {
            if cfg.input.is_some() {
                return Err("--input applies only to --method verify.".into());
            }
            validate_prime(cfg.p)?;
        }
        if cfg.method == "powers" && explicit_p {
            return Err("The powers method uses a fixed prime table; omit --p.".into());
        }
        if explicit_construction && cfg.method != "construct" {
            return Err("--construction applies only to --method construct.".into());
        }
        if !["all", "clustered", "spaced", "powers", "squares", "random"]
            .contains(&cfg.construction.as_str())
        {
            return Err("Unknown construction. Use --help.".into());
        }
        if cfg.method == "construct" && cfg.construction == "all" && cfg.save.is_some() {
            return Err("Select one --construction when using --save.".into());
        }
        if cfg.save.is_some() && ["powers", "energy"].contains(&cfg.method.as_str()) {
            return Err(
                "--save applies to random, exhaustive, verify, or a single construction.".into(),
            );
        }
        if cfg.method == "exhaustive"
            && binom(cfg.p - 1, set_size(cfg.p) - 1).is_none_or(|n| n > 100_000_000)
        {
            return Err("Exhaustive search exceeds 100 million sets. Use --method random; for large primes also use --dilations 128.".into());
        }
        Ok(Some(cfg))
    }
}

pub fn save_candidate(path: &str, p: usize, a: &[usize]) -> Result<(), String> {
    // Simple text format, independent of search strategy or score. Scores must be
    // recalculated; the file never asserts that sampled scores were verified.
    let text = format!(
        "{}\n{}\n",
        p,
        a.iter().map(usize::to_string).collect::<Vec<_>>().join(" ")
    );
    fs::write(path, text).map_err(|e| format!("Could not save {}: {}", path, e))
}

pub fn parse_candidate(text: &str) -> Result<(usize, Vec<usize>), String> {
    let mut values = text.split_whitespace();
    let p = values
        .next()
        .ok_or("Candidate file is empty")?
        .parse::<usize>()
        .map_err(|_| "Invalid prime in candidate")?;
    validate_prime(p)?;
    let mut a = values
        .map(|v| {
            v.parse::<usize>()
                .map_err(|_| "Invalid point in candidate".to_string())
        })
        .collect::<Result<Vec<_>, _>>()?;
    a.sort_unstable();
    if a.len() != set_size(p) || a.iter().any(|&x| x >= p) || a.windows(2).any(|w| w[0] == w[1]) {
        return Err(
            "Candidate must contain exactly floor(sqrt(p)) distinct points in 0..p.".into(),
        );
    }
    Ok((p, a))
}
