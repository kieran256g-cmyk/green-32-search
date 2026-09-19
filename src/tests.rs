use super::{cli, engine::*};
use rand::{rngs::StdRng, SeedableRng};

#[test]
fn constructions_have_valid_points_and_expected_clustering() {
    for p in [2, 3, 17, 53, 127, 151] {
        let n = set_size(p);
        for name in super::constructions::NAMES {
            let a = super::constructions::generate(name, p, 12345);
            assert!(a.iter().all(|&x| x < p));
            assert!(a.windows(2).all(|w| w[0] < w[1]));
            if name != "powers" {
                assert_eq!(a.len(), n);
            }
            if name == "clustered" || name == "spaced" {
                assert_eq!(reference_g(&a, p), p - n);
            }
            if name == "spaced" {
                assert_eq!(reference_gap(&a, n, p), p - n);
                assert_eq!(reference_gap(&a, 1, p), (p - n).div_ceil(n));
            }
        }
    }
    assert_eq!(super::constructions::generate("powers", 127, 0).len(), 7);
}

#[test]
fn construction_options_are_validated() {
    for text in [
        "--construction squares",
        "--method construct --construction invalid",
        "--method construct --save a.txt",
    ] {
        assert!(cli::Config::parse(
            &text
                .split_whitespace()
                .map(str::to_string)
                .collect::<Vec<_>>()
        )
        .is_err());
    }
    let args = "--method construct --p 151 --construction squares --save squares.txt";
    let cfg = cli::Config::parse(
        &args
            .split_whitespace()
            .map(str::to_string)
            .collect::<Vec<_>>(),
    )
    .unwrap()
    .unwrap();
    assert_eq!(cfg.construction, "squares");
    assert_eq!(cfg.p, 151);
}

#[test]
fn prime_ranges_and_new_modes_are_validated() {
    let cfg = cli::Config::parse(
        &"--p-min 17 --p-max 23 --method exhaustive"
            .split_whitespace()
            .map(str::to_string)
            .collect::<Vec<_>>(),
    )
    .unwrap()
    .unwrap();
    assert_eq!(cfg.primes().unwrap(), vec![17, 19, 23]);

    let cfg = cli::Config::parse(
        &"--prime-range 17:23 --method random --dilations 3 --adversarial-rounds 2 --save out-{p}.txt"
            .split_whitespace()
            .map(str::to_string)
            .collect::<Vec<_>>(),
    )
    .unwrap()
    .unwrap();
    assert_eq!(cfg.primes().unwrap(), vec![17, 19, 23]);
    assert_eq!(cfg.save_path_for(19).unwrap(), "out-19.txt");

    for text in [
        "--p 17 --p-min 17 --p-max 23",
        "--p-min 17",
        "--p-min 23 --p-max 17",
        "--p-min 18 --p-max 18",
        "--p-min 17 --p-max 23 --method verify --input a.txt",
        "--p-min 17 --p-max 23 --method repair --input a.txt",
        "--p-min 17 --p-max 23 --method exhaustive --save same.txt",
        "--method random --adversarial-rounds 2",
        "--p 17 --method random --dilations 8 --adversarial-rounds 2",
        "--method repair --repair-top 0 --input a.txt",
        "--method exhaustive --repair-top 2",
    ] {
        assert!(
            cli::Config::parse(
                &text
                    .split_whitespace()
                    .map(str::to_string)
                    .collect::<Vec<_>>()
            )
            .is_err(),
            "accepted {}",
            text
        );
    }
}

// Independent oracle: walk the circle twice using an occupancy bitmap instead
// of sorting differences. Includes the cyclic wrap-around gap.
fn reference_gap(a: &[usize], d: usize, p: usize) -> usize {
    let mut occupied = vec![false; p];
    for &x in a {
        occupied[d * x % p] = true;
    }
    let mut run = 0;
    let mut best = 0;
    for i in 0..2 * p {
        if occupied[i % p] {
            run = 0;
        } else {
            run += 1;
            best = best.max(run);
        }
    }
    best
}
fn reference_g(a: &[usize], p: usize) -> usize {
    (1..p).map(|d| reference_gap(a, d, p)).max().unwrap()
}

#[test]
fn gap_symmetry_and_cutoffs_match_independent_oracle() {
    for p in [2, 3, 5, 7, 11] {
        for mask in 1usize..1usize << p {
            let a: Vec<_> = (0..p).filter(|i| mask & (1 << i) != 0).collect();
            let mut scratch = Vec::new();
            for d in 1..p {
                let expected = reference_gap(&a, d, p);
                assert_eq!(gap(&a, d, p, &mut scratch), expected);
                assert_eq!(gap(&a, p - d, p, &mut scratch), expected);
            }
            let expected = reference_g(&a, p);
            let scorer = Scorer::new(p, None, 0);
            let mut hot = scorer.initial_hot();
            for cutoff in 0..=p {
                assert_eq!(
                    scorer.score(&a, cutoff, &mut hot, &mut scratch),
                    if expected <= cutoff {
                        Some(expected)
                    } else {
                        None
                    }
                );
            }
        }
    }
}

#[test]
fn sampled_scores_are_domain_exact_and_lower_bounds() {
    let mut rng = StdRng::seed_from_u64(17);
    for p in [7, 17, 53, 151] {
        for count in [1, 2, 5, 1000] {
            let scorer = Scorer::new(p, Some(count), 9);
            for _ in 0..20 {
                let a = random_set(p, set_size(p), &mut rng);
                let expected = scorer.dilations.as_ref().map_or_else(
                    || reference_g(&a, p),
                    |ds| ds.iter().map(|&d| reference_gap(&a, d, p)).max().unwrap(),
                );
                let mut hot = scorer.initial_hot();
                let mut scratch = Vec::new();
                assert_eq!(scorer.score(&a, p, &mut hot, &mut scratch), Some(expected));
                assert!(expected <= reference_g(&a, p));
                assert_eq!(
                    scorer.score(&a, expected.saturating_sub(1), &mut hot, &mut scratch),
                    None
                );
            }
        }
    }
}

#[test]
fn enumeration_is_complete_and_exhaustive_results_match_oracle() {
    for p in [2, 3, 5, 7, 11, 17] {
        let n = set_size(p);
        let sets: Vec<_> = Sets::new(p, n).collect();
        assert_eq!(sets.len() as u128, binom(p - 1, n - 1).unwrap());
        assert!(sets.windows(2).all(|w| w[0] < w[1]));
        assert!(sets.iter().all(|a| a.len() == n
            && a[0] == 0
            && a.windows(2).all(|w| w[0] < w[1])
            && a[n - 1] < p));
        let mut expected: Vec<_> = sets.into_iter().map(|a| (reference_g(&a, p), a)).collect();
        expected.sort_unstable();
        expected.truncate(10);
        assert_eq!(exhaustive(p, n), expected);
    }
}

#[test]
fn previously_reported_candidates_have_same_exact_gaps() {
    for (p, a, expected) in [
        (17, vec![0, 4, 6, 7], 9),
        (53, vec![13, 15, 17, 18, 21, 28, 43], 22),
        (61, vec![0, 3, 15, 28, 38, 42, 46], 26),
        (
            151,
            vec![2, 31, 50, 69, 82, 83, 95, 108, 111, 118, 138, 142],
            43,
        ),
    ] {
        assert_eq!(reference_g(&a, p), expected);
        assert_eq!(*exact_gaps(&a, p).iter().max().unwrap(), expected);
    }
}

#[test]
fn supplied_p97_candidate_has_worst_gap_at_plus_minus_23() {
    let p = 97;
    let a = vec![5, 22, 30, 35, 42, 73, 74, 77, 82];
    let summary = exact_summary(&a, p);
    assert_eq!(summary.maximum, 39);
    assert_eq!(summary.worst_dilations, vec![23, 74]);
    assert_eq!(summary.worst_representatives, vec![23]);
}

#[test]
fn one_point_repair_streams_exact_improvements() {
    let p = 17;
    let a = vec![0, 1, 2, 3];
    let current = exact_summary(&a, p).maximum;
    assert_eq!(current, 13);
    let repaired = one_point_repair(&a, p, 5);
    assert_eq!(repaired.len(), 5);
    assert!(repaired[0].score < current);
    assert!(repaired.windows(2).all(|w| w[0] <= w[1]));
    assert!(repaired
        .iter()
        .all(|r| r.removed != r.added && r.set.len() == set_size(p)));
    assert_eq!(
        repaired[0].score,
        Scorer::new(p, None, 0)
            .score(&repaired[0].set, p, &mut 1, &mut Vec::new())
            .unwrap()
    );
}

#[test]
fn energy_matches_counting_all_quadruples() {
    let a = vec![0, 1, 3];
    let p = 7;
    let mut expected = 0;
    for &x in &a {
        for &y in &a {
            for &z in &a {
                for &w in &a {
                    if (x + y) % p == (z + w) % p {
                        expected += 1;
                    }
                }
            }
        }
    }
    assert_eq!(energy(&a, p), expected);
}

#[test]
fn seeded_search_is_reproducible_across_thread_counts_and_has_valid_score() {
    for scorer in [Scorer::new(53, None, 1), Scorer::new(53, Some(5), 1)] {
        let run = |threads| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| search(&scorer, 7, 100, 4, u64::MAX))
        };
        let one = run(1);
        let four = run(4);
        assert_eq!(one, four);
        assert_eq!(
            scorer.score(&one.1, 53, &mut scorer.initial_hot(), &mut Vec::new()),
            Some(one.0)
        );
        assert_eq!(one.1.len(), 7);
        assert!(one.1.windows(2).all(|w| w[0] < w[1]));
    }
}

#[test]
fn zero_steps_still_returns_an_evaluated_starting_set() {
    let scorer = Scorer::new(17, None, 3);
    let (g, a) = search(&scorer, 4, 0, 1, 3);
    assert_eq!(g, reference_g(&a, 17));
}

#[test]
fn invalid_cli_and_candidate_inputs_are_rejected() {
    for args in [
        "--p",
        "--p 4",
        "--p -1",
        "--p 1000000000000000",
        "--bogus",
        "--method huh",
        "--threads 0",
        "--restarts 0",
        "--samples 0",
        "--method random --dilations 0",
        "--dilations 4",
        "--method verify",
        "--method verify --input a --p 17",
        "--p 1000003",
        "--method powers --p 53",
    ] {
        let args: Vec<_> = args.split_whitespace().map(str::to_string).collect();
        assert!(
            cli::Config::parse(&args).is_err(),
            "accepted {}",
            args.join(" ")
        );
    }
    for text in [
        "",
        "4 0 1",
        "17 0 1 2",
        "17 0 1 2 17",
        "17 0 1 1 3",
        "17 0 x 2 3",
    ] {
        assert!(cli::parse_candidate(text).is_err());
    }
    assert_eq!(
        cli::parse_candidate("17\n7 0 6 4\n").unwrap(),
        (17, vec![0, 4, 6, 7])
    );
    assert_eq!(cli::parse_candidate("2\n1\n").unwrap(), (2, vec![1]));
}

#[test]
fn integer_sizes_primes_and_overflow_guards() {
    for p in 2usize..10000 {
        let n = set_size(p);
        assert!(n * n <= p && (n + 1) * (n + 1) > p);
    }
    for p in [1009, 2003, 1_000_003, 10_000_019] {
        assert!(is_prime(p));
    }
    for p in [0, 1, 4, 9, 1000001] {
        assert!(!is_prime(p));
    }
    assert_eq!(binom(60, 6), Some(50_063_860));
    assert!(binom(1000000, 999).is_none());
}

#[test]
fn pruning_never_rejects_a_move_that_annealing_would_accept() {
    for score in 0..53 {
        for t in [1e-9, 0.01, 1.0, 10.0, 100.0] {
            for u in [0.0, 1e-15, 0.1, 0.5, 0.9, 1.0 - f64::EPSILON] {
                let cutoff = acceptance_cutoff(score, t, u, 53);
                for proposal in 0..53 {
                    let accept =
                        proposal <= score || u < (-(proposal as f64 - score as f64) / t).exp();
                    assert!(!accept || proposal <= cutoff);
                }
            }
        }
    }
}
