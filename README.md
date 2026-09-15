# Green #32 Search

Rust experiments on cyclic gaps of dilated subsets of a finite prime field. Includes exhaustive search, simulated annealing, a powers-of-two experiment, and additive-energy statistics.

## Easy Windows launch

1. On the repository's main page, choose **Code → Download ZIP**.
2. Extract the whole ZIP.
3. Open the extracted folder and double-click **Run.bat**.

The launcher builds the program, runs a small exhaustive search with `p=17`, and keeps the window open so you can read the results. The first run may take a few minutes and needs internet access to download dependencies.

Rust and its Windows build tools must already be installed. If Cargo is missing, the launcher displays setup instructions.

## Run

Install the Rust toolchain, then run:

```sh
cargo run --release -- --help
cargo run --release -- --p 17 --method exhaustive
cargo run --release -- --p 37 --method random --steps 5000 --restarts 50 --seed 12345
cargo run --release -- --method powers
cargo run --release -- --p 37 --method energy --samples 10000
```

The set size is floor(sqrt(p)). Exhaustive search stores all subsets containing zero in memory, so use small primes.

## Source

Based on the supplied Rust program. Unsupported `{: ,}`-style thousands separators (written without the space in the source) were replaced with standard `{}` formatting so Rust can compile the program. Search algorithms are otherwise preserved.

The exhaustive search enumerates all subsets containing zero; these cover translation classes but are not unique representatives of those classes.