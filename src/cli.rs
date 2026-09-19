use crate::engine::{binom, half, is_prime, set_size};
use std::fs;

pub const HELP: &str = r#"Green #32 search (Rust)

Usage: cargo run --release -- --p 151 --method random

Methods:
  exhaustive  Exact minimum over all floor(sqrt(p))-sets; small primes only.
  random      Simulated annealing; exact scores unless --dilations is supplied.
  repair      Exact-score all one-point replacements of --input candidate.
  construct   Compare explicit constructions for the chosen prime.
  verify      Fully check a saved candidate from --input FILE.
  energy      Independent random sets with exact gaps and additive energy.
  powers      Fixed table of powers-of-two examples (actual set sizes shown).

Options:
  --p N             Prime, default 37, maximum 100000000 on 64-bit systems.
  --p-min N         First prime to run, inclusive. Use with --p-max.
  --p-max N         Last prime to run, inclusive. Use with --p-min.
  --prime-range A:B Run each prime in the inclusive range A..B.
  --method NAME     Default exhaustive.
  --steps N         Steps per random restart, default 5000.
  --restarts N      Independent random restarts, default 50.
  --seed N          Random seed, default 12345.
  --samples N       Number of sets for energy, default 10000.
  --threads N       Worker threads, default at most 4.
  --dilations N     Random method: fixed random sample of N dilation pairs.
                    A sampled maximum is a LOWER BOUND on G(A), not exact G(A).
  --verify          Random method: fully verify the final candidate (can be slow).
  --adversarial-rounds N
                    Random sampled method: search, exact-verify, add newly
                    discovered worst dilation pairs, and repeat up to N rounds.
  --adversarial-tolerance N
                    Stop adversarial search when exact G(A) is at most sampled
                    maximum plus N, default 0.
  --repair-top N    Repair method: number of exact one-point replacements to
                    report, default 10.
  --construction X  Construct method: all (default), clustered, spaced,
                    powers, squares, or random.
  --save FILE       Save a candidate. For construct, select one construction.
                    With a prime range, FILE must contain {p}.
  --input FILE      Candidate for verify; p is read from this file.
  --help            Show this help.

Compare constructions:
  cargo run --release -- --p 151 --method construct
Save one construction:
  cargo run --release -- --p 151 --method construct --construction squares --save squares.txt
Large-prime trial:
  cargo run --release -- --p 1000003 --method random --dilations 128 --steps 200 --restarts 4 --save candidate.txt
Adversarial sampled loop:
  cargo run --release -- --p 1000003 --method random --dilations 128 --adversarial-rounds 4 --save candidate.txt
Full verification, separately:
  cargo run --release -- --method verify --input candidate.txt
One-point local repair:
  cargo run --release -- --method repair --input candidate.txt --save repaired.txt
Prime range:
  cargo run --release -- --p-min 17 --p-max 53 --method exhaustive

Sampled search can overfit the sampled multipliers. Only full verification
can determine G(A). Even a verified candidate does not prove a global minimum.
"#;

pub struct Config {
    pub p: usize,
    pub p_min: Option<usize>,
    pub p_max: Option<usize>,
    pub method: String,
    pub steps: usize,
    pub restarts: usize,
    pub samples: usize,
    pub seed: u64,
    pub threads: usize,
    pub dilations: Option<usize>,
    pub verify: bool,
    pub adversarial_rounds: usize,
    pub adversarial_tolerance: usize,
    pub repair_top: usize,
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
            p_min: None,
            p_max: None,
            method: "exhaustive".into(),
            steps: 5000,
            restarts: 50,
            samples: 10000,
            seed: 12345,
            threads: std::thread::available_parallelism().map_or(1, |n| n.get().min(4)),
            dilations: None,
            verify: false,
            adversarial_rounds: 0,
            adversarial_tolerance: 0,
            repair_top: 10,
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
                "--p-min",
                "--p-max",
                "--prime-range",
                "--method",
                "--steps",
                "--restarts",
                "--samples",
                "--seed",
                "--threads",
                "--dilations",
                "--adversarial-rounds",
                "--adversarial-tolerance",
                "--repair-top",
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
                "--p-min" => cfg.p_min = Some(number()?),
                "--p-max" => cfg.p_max = Some(number()?),
                "--prime-range" => {
                    let (lo, hi) = value
                        .split_once(':')
                        .or_else(|| value.split_once(".."))
                        .ok_or("Use --prime-range MIN:MAX.")?;
                    cfg.p_min = Some(
                        lo.parse()
                            .map_err(|_| format!("Invalid prime range: {}", value))?,
                    );
                    cfg.p_max = Some(
                        hi.parse()
                            .map_err(|_| format!("Invalid prime range: {}", value))?,
                    );
                }
                "--method" => cfg.method = value.clone(),
                "--steps" => cfg.steps = number()?,
                "--restarts" => cfg.restarts = number()?,
                "--samples" => cfg.samples = number()?,
                "--seed" => cfg.seed = value.parse().map_err(|_| "Invalid seed".to_string())?,
                "--threads" => cfg.threads = number()?,
                "--dilations" => cfg.dilations = Some(number()?),
                "--adversarial-rounds" => cfg.adversarial_rounds = number()?,
                "--adversarial-tolerance" => cfg.adversarial_tolerance = number()?,
                "--repair-top" => cfg.repair_top = number()?,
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
            "repair",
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
            || cfg.repair_top == 0
        {
            return Err(
                "Threads must be 1..256; restarts, samples, dilations, and repair-top must be positive.".into(),
            );
        }
        if cfg.method != "random"
            && (cfg.dilations.is_some() || cfg.verify || cfg.adversarial_rounds > 0)
        {
            return Err(
                "--dilations, --verify, and --adversarial-rounds apply only to --method random."
                    .into(),
            );
        }
        if cfg.method != "random" && cfg.adversarial_tolerance > 0 {
            return Err("--adversarial-tolerance applies only to --method random.".into());
        }
        if cfg.adversarial_rounds > 0 && cfg.dilations.is_none() {
            return Err("--adversarial-rounds requires sampled search with --dilations N.".into());
        }
        if cfg.method != "repair" && cfg.repair_top != 10 {
            return Err("--repair-top applies only to --method repair.".into());
        }
        let range_requested = cfg.p_min.is_some() || cfg.p_max.is_some();
        if range_requested {
            if explicit_p {
                return Err("Use either --p or a prime range, not both.".into());
            }
            let Some(lo) = cfg.p_min else {
                return Err("Use --p-min with --p-max.".into());
            };
            let Some(hi) = cfg.p_max else {
                return Err("Use --p-max with --p-min.".into());
            };
            if lo > hi {
                return Err("Prime range must have p-min <= p-max.".into());
            }
            if hi > 100_000_000 || hi.checked_mul(hi).is_none() {
                return Err("Prime range is outside the supported arithmetic/memory range (maximum 100000000 on 64-bit systems).".into());
            }
            if ["verify", "repair", "powers"].contains(&cfg.method.as_str()) {
                return Err("--p-min/--p-max do not apply to verify, repair, or powers.".into());
            }
            for p in lo..=hi {
                if is_prime(p) {
                    validate_prime(p)?;
                }
            }
            if cfg.save.as_ref().is_some_and(|path| !path.contains("{p}")) {
                return Err("With a prime range, --save FILE must contain {p}.".into());
            }
        }
        if cfg.adversarial_rounds > 0 {
            let count = cfg.dilations.unwrap();
            for p in cfg.primes()? {
                if count >= half(p) {
                    return Err(
                        "--adversarial-rounds requires --dilations smaller than the number of dilation pairs."
                            .into(),
                    );
                }
            }
        }
        if cfg.method == "verify" || cfg.method == "repair" {
            if cfg.input.is_none() {
                return Err(format!("Use --method {} --input FILE.", cfg.method));
            }
            if explicit_p {
                return Err(
                    "For input-based methods, p comes from the input file; omit --p.".into(),
                );
            }
        } else {
            if cfg.input.is_some() {
                return Err("--input applies only to --method verify or --method repair.".into());
            }
            if !range_requested {
                validate_prime(cfg.p)?;
            }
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
                "--save applies to random, exhaustive, repair, verify, or a single construction."
                    .into(),
            );
        }
        if cfg.method == "exhaustive" {
            for p in cfg.primes()? {
                if binom(p - 1, set_size(p) - 1).is_none_or(|n| n > 100_000_000) {
                    return Err("Exhaustive search exceeds 100 million sets. Use --method random; for large primes also use --dilations 128.".into());
                }
            }
        }
        Ok(Some(cfg))
    }

    pub fn primes(&self) -> Result<Vec<usize>, String> {
        if let (Some(lo), Some(hi)) = (self.p_min, self.p_max) {
            let primes: Vec<_> = (lo..=hi).filter(|&p| is_prime(p)).collect();
            if primes.is_empty() {
                return Err("Prime range contains no primes.".into());
            }
            Ok(primes)
        } else {
            Ok(vec![self.p])
        }
    }

    pub fn save_path_for(&self, p: usize) -> Option<String> {
        self.save
            .as_ref()
            .map(|path| path.replace("{p}", &p.to_string()))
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
