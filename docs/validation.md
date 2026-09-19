# Validation and performance

## Correctness checks

The Rust test suite checks the optimized gap calculation against an independent
occupancy-bitmap implementation that walks twice around the circle. It covers
every nonempty subset for p = 2, 3, 5, 7, and 11, all nonzero multipliers, and
every relevant rejection cutoff. Other tests check:

- Symmetry between d and p-d and exact scoring on a sampled domain.
- Small exhaustive searches against brute-force reference minima and tie order.
- Previously reported candidate scores: 9 at p=17, 22 at p=53, 26 at p=61,
  and 43 at p=151.
- Annealing cutoffs never rejecting a move the acceptance rule would accept.
- Reproducibility across one and four worker threads, including seed wrap-around.
- Zero-step searches, invalid input, and independent additive-energy counts.
- Construction sizes and the exact G(A)=p-n of clustered and evenly spaced sets.
- The repeated-powers case at p=127, which has 7 distinct points rather than 11.

Commands:

```text
cargo test --release
cargo clippy --all-targets -- -D warnings
cargo fmt --check
```

All 12 tests passed, along with Clippy with warnings denied and the release
build. Command-line smoke checks covered construction comparison at p=151,
saving the squares construction and verifying it separately (both gave G=82),
and exhaustive search at p=53 (minimum G=22 across all 20,358,520 subsets
containing zero).

## Measured runs

These are individual local Windows measurements, not cross-machine guarantees.
Both search executables were release builds. The benchmark used p=151,
20,000 steps, 100 restarts, seed 12345, and four threads for the new version.

| Implementation | Elapsed time |
| --- | ---: |
| Original Rust random search | 29.905 s |
| Optimized Rust random search | 1.010 s |

That workload was about 30 times faster locally. Both attempted two million
mutations, but they did not follow identical random trajectories because the
sampling and random-number consumption changed. Search quality is not implied
by a timing comparison.

Large-prime trials used 128 sampled dilation pairs, 200 steps, four restarts,
seed 12345, and four worker threads. Each saved candidate was subsequently
fully verified:

| p | n | Sampled maximum | Exact G(A) | Search time | Full verification and statistics |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1,000,003 | 1,000 | 9,894 | 19,841 | 0.249 s | 1.159 s |
| 10,000,019 | 3,162 | 35,933 | 71,057 | 0.790 s | 36.111 s |

The candidate for p=1,000,003 was also independently evaluated using the
original gap function over every multiplier 1 through p-1. It returned 19,841,
matching the optimized half-domain scan.

These results demonstrate why sampled scores must not be described as exact
G(A): the unchecked multipliers can produce substantially larger gaps. Full
verification proves the value for a candidate, not that it minimizes G(A)
over all possible sets. The short sampled runs are smoke tests, not claims
of strong constructions or solutions to the asymptotic mathematical problem.
