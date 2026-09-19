# Green #32 Search

Rust experiments on cyclic gaps of dilated subsets of a prime field. G(A) is the largest empty gap across all nonzero multipliers. The search tries to make G(A) small.

## Setup

Use Rust 1.82 or newer. Open the whole repository folder containing Cargo.toml in VS Code and open its terminal. Update your clone to the latest version first. Copy one command at a time; Markdown backticks are not commands.

## Exact scores for smaller primes

```powershell
cargo run --release -- --p 151 --method random --steps 20000 --restarts 100 --seed 67890
```

This searches sets heuristically but checks accepted candidates exactly. Its final G(A) is exact for that set, not a proof of the minimum over all sets.

For a small prime, use exhaustive search:

```powershell
cargo run --release -- --p 53 --method exhaustive
```

This determines the minimum by enumerating subsets containing zero. These cover all translation classes but are not unique representatives. Candidates are streamed instead of all being stored in memory. Searches above 100 million candidates are rejected with guidance to use random search.

To run the same method across a range, use either `--p-min/--p-max` or
`--prime-range MIN:MAX`:

```powershell
cargo run --release -- --p-min 17 --p-max 53 --method exhaustive
```

Only primes in the inclusive range are run. Single-prime behavior is unchanged.
When saving during a range run, put `{p}` in the output filename so each prime
gets its own file:

```powershell
cargo run --release -- --prime-range 17:53 --method exhaustive --save best-{p}.txt
```

## Large primes: search, save, then verify

Start with a short run at 1,000,003:

```powershell
cargo run --release -- --p 1000003 --method random --dilations 128 --steps 200 --restarts 4 --seed 12345 --save candidate-1000003.txt
```

Or at 10,000,019:

```powershell
cargo run --release -- --p 10000019 --method random --dilations 128 --steps 200 --restarts 4 --seed 12345 --save candidate-10000019.txt
```

These optimize a fixed random sample of 128 dilation pairs. **The sampled maximum is only a lower bound on G(A).** The search can overfit those multipliers and miss larger gaps elsewhere. A sampled result does not establish a counterexample to a universal gap guarantee.

Fully verify the saved candidate:

```powershell
cargo run --release -- --method verify --input candidate-1000003.txt
```

Change the filename to check the other candidate. Verification checks all dilation pairs and prints **EXACT RESULT FOR THIS SET** with full statistics. It displays progress and may take time. Alternatively, add `--verify` to the search command; the candidate is saved before verification begins, so it remains available if verification is interrupted. Search progress is not a resumable checkpoint.

Candidate files contain p on the first line and the distinct points on the second. They store no unverified score. Reusing a `--save` filename overwrites it.

## Targeted one-point repair

Given an existing candidate, the repair method tries every true one-point move:
remove one current point and add one residue not currently in the set. Every
move is scored exactly against all dilation pairs, and only the best few results
are retained in memory.

```powershell
cargo run --release -- --method repair --input candidate-97.txt --repair-top 20 --save repaired-97.txt
```

This is meant for situations like a verified bad gap at `d=23`: the moved point
does not have to be one of the two endpoints of that gap. Any point may move, and
the exact score decides whether the global maximum improves. `--save` writes the
best strict improvement; if no one-point replacement improves exact G(A), nothing
new is saved.

For example, the supplied p=97 candidate
`{5,22,30,35,42,73,74,77,82}` verifies to exact `G(A)=39` with worst dilations
`23` and `74` under this program's empty-residue convention.

## Adversarial sampled search

Sampled random search can now run as a cutting-plane loop:

```powershell
cargo run --release -- --p 1000003 --method random --dilations 128 --steps 200 --restarts 4 --adversarial-rounds 4 --save candidate-1000003.txt
```

Each round searches using the current active sampled dilation pairs. The round's
sampled maximum is still only a lower bound, and is printed as such. Before the
expensive exact verification pass begins, the current candidate is saved when
`--save` is supplied. Exact verification then finds the real G(A) and all worst
dilation pairs. If verification discovers a materially worse unseen pair, that
pair's representative is added to the active sampled set and the next round is
forced to optimize against it. The loop stops when exact G(A) is within
`--adversarial-tolerance` of the sampled lower bound, when no new worst pair is
found, or when `--adversarial-rounds` is exhausted.

Use `--adversarial-tolerance N` to define "materially worse"; the default is 0.
The loop reports the best exact candidate seen, but it still does not prove a
global minimum over all sets.

## Compare explicit constructions

```powershell
cargo run --release -- --p 151 --method construct
```

This compares five constructions with exact scores: a consecutive interval,
evenly spaced points `floor(k*p/n)`, powers of two `2^k-1`, squares `k^2`,
and a seeded random set. Here `k` ranges from zero through `n-1`.
If powers repeat and produce fewer than n distinct points, that example is
explicitly skipped. Full scans of several large constructions can take time.

Save a specific construction for later checks:

```powershell
cargo run --release -- --p 151 --method construct --construction squares --save squares.txt
```

The comparison prints the gap at multiplier 1, exact G(A), and a multiplier
that attains G(A). Smaller G(A) is the search objective. For any n-point set,
`ceil((p-n)/n) <= G(A) <= p-n`. The upper bound `p-n` occurs when a dilation
puts all points in one consecutive cyclic block. A consecutive interval is
therefore a worst-case construction. The evenly spaced example also has
G(A)=p-n: multiplying `floor(k*p/n)` by n produces a consecutive block modulo p.

## Other experiments

```powershell
cargo run --release -- --p 151 --method energy --samples 10000
```

```powershell
cargo run --release -- --method powers
```

The powers experiment uses a fixed prime table. It reports requested and actual set sizes because modular powers can repeat. Ratios now use the actual size.

```powershell
cargo run --release -- --help
```

## Optimizations

- Check one representative of each pair d, p-d: reflection preserves gap lengths.
- Reuse sorting buffers and try a previously large-gap multiplier first.
- Reject candidates early only when a witnessed gap exceeds a conservative acceptance cutoff. Partial exact scans never return approximate scores as exact.
- Exact one-point repair streams mutations and keeps only the requested top results.
- Adversarial sampled search preserves the lower-bound invariant: sampled round scores are never presented as exact G(A).
- Run independent seeded restarts in parallel, with at most four threads by default. Use `--threads N` to change this.
- Sample starting sets without constructing a p-element array.
- Stream exhaustive candidates and resolve ties deterministically.

The same seed is reproducible within this version across thread counts. It may not reproduce the original program's trajectory because sampling and random-number consumption changed.

Except for explicitly marked powers rows, set size is floor(sqrt(p)). The arithmetic limit is p <= 100,000,000 on 64-bit systems, and lower on 32-bit systems. This does not make every workload below that limit practical. Full verification/statistics use O(p) memory. Sampled search uses O(sqrt(p) + sampled pairs) memory per worker.

## Checks

```powershell
cargo test --release
```

Tests compare with an independent circle-walking calculation, verify small exhaustive minima and earlier candidate scores, check pruning and sampling bounds, and validate inputs and parallel reproducibility. See [validation notes](docs/validation.md) for measured runs and limitations.
