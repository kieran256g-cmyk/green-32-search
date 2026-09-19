use rand::{rngs::StdRng, seq::index, Rng, SeedableRng};
use rayon::prelude::*;
use std::collections::BTreeMap;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

pub fn is_prime(p: usize) -> bool {
    if p < 2 {
        return false;
    }
    if p % 2 == 0 {
        return p == 2;
    }
    let mut d = 3;
    while d <= p / d {
        if p % d == 0 {
            return false;
        }
        d += 2;
    }
    true
}

pub fn set_size(p: usize) -> usize {
    let mut n = (p as f64).sqrt() as usize;
    while n > p / n {
        n -= 1;
    }
    while n < p / (n + 1) {
        n += 1;
    }
    n
}

// CLI limits p so products and sums fit in usize, including on 32-bit hosts.
pub fn gap(a: &[usize], d: usize, p: usize, scratch: &mut Vec<usize>) -> usize {
    scratch.clear();
    scratch.extend(a.iter().map(|&x| d * x % p));
    scratch.sort_unstable();
    scratch
        .windows(2)
        .map(|w| w[1] - w[0] - 1)
        .max()
        .unwrap_or(0)
        .max(p - scratch[scratch.len() - 1] + scratch[0] - 1)
}

pub fn half(p: usize) -> usize {
    if p == 2 {
        1
    } else {
        (p - 1) / 2
    }
}

#[derive(Clone)]
pub struct Scorer {
    pub p: usize,
    // None means all representatives 1..=half(p), with no O(p) allocation.
    pub dilations: Option<Vec<usize>>,
}

impl Scorer {
    pub fn new(p: usize, count: Option<usize>, seed: u64) -> Self {
        let dilations = count.filter(|&count| count < half(p)).map(|count| {
            let mut rng = StdRng::seed_from_u64(seed ^ 0x6a09e667f3bcc909);
            index::sample(&mut rng, half(p), count)
                .into_vec()
                .into_iter()
                .map(|d| d + 1)
                .collect()
        });
        Self { p, dilations }
    }

    pub fn exact(&self) -> bool {
        self.dilations.is_none()
    }
    pub fn count(&self) -> usize {
        self.dilations.as_ref().map_or(half(self.p), Vec::len)
    }

    // Return an exact score over this scorer's domain, or None when a witness
    // already exceeds the cutoff. A partial score is never returned as exact.
    pub fn score(
        &self,
        a: &[usize],
        cutoff: usize,
        hot: &mut usize,
        scratch: &mut Vec<usize>,
    ) -> Option<usize> {
        let mut best = gap(a, *hot, self.p, scratch);
        if best > cutoff {
            return None;
        }
        let mut visit = |d| {
            let value = gap(a, d, self.p, scratch);
            if value > best {
                best = value;
                *hot = d;
            }
            value <= cutoff
        };
        if let Some(ds) = &self.dilations {
            for &d in ds {
                if !visit(d) {
                    return None;
                }
            }
        } else {
            for d in 1..=half(self.p) {
                if !visit(d) {
                    return None;
                }
            }
        }
        Some(best)
    }

    pub fn initial_hot(&self) -> usize {
        self.dilations.as_ref().map_or(1, |ds| ds[0])
    }
}

pub fn random_set(p: usize, n: usize, rng: &mut StdRng) -> Vec<usize> {
    let mut a = index::sample(rng, p, n).into_vec();
    a.sort_unstable();
    a
}

// Conservative cutoff: the extra rounding upwards only does more work.
// The original annealing acceptance test is still applied to completed scores.
pub(crate) fn acceptance_cutoff(score: usize, temperature: f64, u: f64, p: usize) -> usize {
    if u == 0.0 {
        return p;
    }
    (score as f64 - temperature * u.ln()).ceil().min(p as f64) as usize
}

pub fn search(
    scorer: &Scorer,
    n: usize,
    steps: usize,
    restarts: usize,
    seed: u64,
) -> (usize, Vec<usize>) {
    let best = Mutex::new(None::<(usize, Vec<usize>)>);
    let completed = AtomicUsize::new(0);
    let started = Instant::now();
    (0..restarts).into_par_iter().for_each(|restart| {
        let mut rng = StdRng::seed_from_u64(seed.wrapping_add(restart as u64));
        let mut a = random_set(scorer.p, n, &mut rng);
        let mut scratch = Vec::with_capacity(n);
        let mut hot = scorer.initial_hot();
        let mut score = scorer.score(&a, scorer.p, &mut hot, &mut scratch).unwrap();
        let mut local_best = (score, a.clone());
        let mut temperature = (0.1 * score as f64).max(1.0);
        let mut progress = Instant::now();
        for step in 0..steps {
            let position = rng.gen_range(0..n);
            let old = a[position];
            let replacement = loop {
                let x = rng.gen_range(0..scorer.p);
                if !a.contains(&x) {
                    break x;
                }
            };
            a[position] = replacement;
            let u = rng.gen::<f64>();
            let t = temperature.max(1e-9);
            let cutoff = acceptance_cutoff(score, t, u, scorer.p);
            let proposal = scorer.score(&a, cutoff, &mut hot, &mut scratch);
            let accept =
                proposal.is_some_and(|s| s <= score || u < (-(s as f64 - score as f64) / t).exp());
            if accept {
                score = proposal.unwrap();
                if score < local_best.0 {
                    local_best = (score, a.clone());
                }
            } else {
                a[position] = old;
            }
            temperature *= 0.9995;
            if progress.elapsed().as_secs() >= 5 {
                eprintln!(
                    "restart {}: step {}/{}, best {} = {}",
                    restart + 1,
                    step + 1,
                    steps,
                    if scorer.exact() {
                        "G(A)"
                    } else {
                        "sampled maximum"
                    },
                    local_best.0
                );
                progress = Instant::now();
            }
        }
        local_best.1.sort_unstable();
        let mut lock = best.lock().unwrap();
        if lock.as_ref().is_none_or(|b| local_best < *b) {
            *lock = Some(local_best);
        }
        let done = completed.fetch_add(1, Ordering::Relaxed) + 1;
        eprintln!(
            "Completed restart {}/{} ({:.1}s). Best {} = {}",
            done,
            restarts,
            started.elapsed().as_secs_f64(),
            if scorer.exact() {
                "G(A)"
            } else {
                "sampled maximum"
            },
            lock.as_ref().unwrap().0
        );
    });
    best.into_inner().unwrap().unwrap()
}

pub fn exact_gaps(a: &[usize], p: usize) -> Vec<usize> {
    let count = half(p);
    eprintln!(
        "Checking all {} distinct dilation pairs for this candidate...",
        count
    );
    let started = Instant::now();
    let completed = AtomicUsize::new(0);
    // Bounded parallel chunks avoid an allocation per multiplier and give progress.
    let chunk = 4096;
    let parts: Vec<Vec<usize>> = (0..count.div_ceil(chunk))
        .into_par_iter()
        .map(|part| {
            let start = 1 + part * chunk;
            let end = (start + chunk).min(count + 1);
            let mut scratch = Vec::with_capacity(a.len());
            let result = (start..end).map(|d| gap(a, d, p, &mut scratch)).collect();
            let done = completed.fetch_add(end - start, Ordering::Relaxed) + end - start;
            if count > chunk {
                eprintln!(
                    "Verified {}/{} pairs ({:.1}s)",
                    done,
                    count,
                    started.elapsed().as_secs_f64()
                );
            }
            result
        })
        .collect();
    parts.into_iter().flatten().collect()
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ExactSummary {
    pub maximum: usize,
    pub worst_representatives: Vec<usize>,
    pub worst_dilations: Vec<usize>,
}

pub fn exact_summary(a: &[usize], p: usize) -> ExactSummary {
    let gaps = exact_gaps(a, p);
    let maximum = *gaps.iter().max().unwrap();
    let mut worst_representatives = Vec::new();
    let mut worst_dilations = Vec::new();
    for (i, &value) in gaps.iter().enumerate() {
        if value == maximum {
            let d = i + 1;
            worst_representatives.push(d);
            worst_dilations.push(d);
            if p != 2 {
                worst_dilations.push(p - d);
            }
        }
    }
    worst_dilations.sort_unstable();
    ExactSummary {
        maximum,
        worst_representatives,
        worst_dilations,
    }
}

#[derive(Clone, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub struct RepairResult {
    pub score: usize,
    pub removed: usize,
    pub added: usize,
    pub set: Vec<usize>,
}

pub fn one_point_repair(a: &[usize], p: usize, keep: usize) -> Vec<RepairResult> {
    let n = a.len();
    let scorer = Scorer::new(p, None, 0);
    let mut present = vec![false; p];
    for &x in a {
        present[x] = true;
    }
    let mut best = Vec::<RepairResult>::new();
    let mut threshold = p;
    let total = n * (p - n);
    let mut checked = 0usize;
    let started = Instant::now();
    let mut scratch = Vec::with_capacity(n);
    let mut candidate = a.to_vec();
    for remove_index in 0..n {
        let removed = a[remove_index];
        present[removed] = false;
        for added in 0..p {
            if added == removed || present[added] {
                continue;
            }
            candidate[remove_index] = added;
            let mut hot = scorer.initial_hot();
            if let Some(score) = scorer.score(&candidate, threshold, &mut hot, &mut scratch) {
                let mut set = candidate.clone();
                set.sort_unstable();
                let result = RepairResult {
                    score,
                    removed,
                    added,
                    set,
                };
                best.push(result);
                best.sort_unstable();
                best.truncate(keep);
                if best.len() == keep {
                    threshold = best.last().unwrap().score;
                }
            }
            checked += 1;
            if checked % 100_000 == 0 {
                eprintln!(
                    "checked {}/{} one-point replacements ({:.1}s)",
                    checked,
                    total,
                    started.elapsed().as_secs_f64()
                );
            }
        }
        present[removed] = true;
        candidate[remove_index] = removed;
    }
    best
}

pub fn energy(a: &[usize], p: usize) -> u64 {
    let mut counts = vec![0u64; p];
    for &x in a {
        for &y in a {
            counts[(x + y) % p] += 1;
        }
    }
    counts.iter().map(|x| x * x).sum()
}

pub fn report(a: &[usize], p: usize) {
    let gaps = exact_gaps(a, p);
    let maximum = *gaps.iter().max().unwrap();
    let minimum = *gaps.iter().min().unwrap();
    let mut worst = Vec::new();
    let mut distribution = BTreeMap::new();
    for (i, &value) in gaps.iter().enumerate() {
        let d = i + 1;
        let weight = if p == 2 { 1 } else { 2 };
        *distribution.entry(value).or_insert(0usize) += weight;
        if value == maximum {
            worst.push(d);
            if p != 2 {
                worst.push(p - d);
            }
        }
    }
    worst.sort_unstable();
    println!(
        "\nEXACT RESULT FOR THIS SET\np = {}\nn = {}\nA = {:?}",
        p,
        a.len(),
        a
    );
    println!(
        "G(A) = {}\nG(A)/sqrt(p) = {:.6}\nG(A)/(p/n) = {:.6}",
        maximum,
        maximum as f64 / (p as f64).sqrt(),
        maximum as f64 * a.len() as f64 / p as f64
    );
    println!("worst dilations = {:?}", worst);
    let e = energy(a, p);
    println!(
        "E(A) = {}\nE(A)/n^3 = {:.6}",
        e,
        e as f64 / (a.len() as f64).powi(3)
    );
    let mut sums = vec![false; p];
    let mut diffs = vec![false; p];
    for &x in a {
        for &y in a {
            sums[(x + y) % p] = true;
            diffs[(x + p - y) % p] = true;
        }
    }
    println!(
        "|A+A| = {}\n|A-A| = {}",
        sums.iter().filter(|&&v| v).count(),
        diffs.iter().filter(|&&v| v).count()
    );
    println!("\nDILATE GAP DISTRIBUTION");
    for (value, count) in distribution {
        println!("gap = {} : {} dilates", value, count);
    }
    println!(
        "minimum gap = {}\nmaximum gap = {}\nmean gap = {:.3}",
        minimum,
        maximum,
        gaps.iter().map(|&g| g as f64).sum::<f64>() / gaps.len() as f64
    );
    println!("Exact G(A) verifies this candidate; it does not prove optimality over all sets.");
}

pub fn binom(n: usize, k: usize) -> Option<u128> {
    if k > n {
        return Some(0);
    }
    let mut result = 1u128;
    for i in 1..=k.min(n - k) {
        result = result.checked_mul((n - i + 1) as u128)? / i as u128;
    }
    Some(result)
}

// Stream all n-subsets containing zero. These cover all translation classes,
// but are NOT unique canonical representatives.
pub struct Sets {
    p: usize,
    current: Option<Vec<usize>>,
}
impl Sets {
    pub fn new(p: usize, n: usize) -> Self {
        Self {
            p,
            current: Some((0..n).collect()),
        }
    }
}
impl Iterator for Sets {
    type Item = Vec<usize>;
    fn next(&mut self) -> Option<Self::Item> {
        let a = self.current.as_mut()?;
        let out = a.clone();
        let n = a.len();
        if let Some(i) = (1..n).rev().find(|&i| a[i] < self.p - n + i) {
            a[i] += 1;
            for j in i + 1..n {
                a[j] = a[j - 1] + 1;
            }
        } else {
            self.current = None;
        }
        Some(out)
    }
}

pub fn exhaustive(p: usize, n: usize) -> Vec<(usize, Vec<usize>)> {
    let threshold = AtomicUsize::new(p);
    let checked = AtomicUsize::new(0);
    let best = Mutex::new(Vec::<(usize, Vec<usize>)>::new());
    let scorer = Scorer::new(p, None, 0);
    Sets::new(p, n).par_bridge().for_each_init(
        || (Vec::with_capacity(n), 1),
        |(scratch, hot), a| {
            if let Some(score) = scorer.score(&a, threshold.load(Ordering::Relaxed), hot, scratch) {
                let mut lock = best.lock().unwrap();
                lock.push((score, a));
                lock.sort_unstable();
                lock.truncate(10);
                if lock.len() == 10 {
                    threshold.store(lock.last().unwrap().0, Ordering::Relaxed);
                }
            }
            let count = checked.fetch_add(1, Ordering::Relaxed) + 1;
            if count % 1_000_000 == 0 {
                eprintln!("checked {} sets containing zero", count);
            }
        },
    );
    best.into_inner().unwrap()
}
