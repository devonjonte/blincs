# Contributing to BLINCS (`BLINCS-48-X`)

This repository follows the Servil Software Factory Manual ([Chapter 1: Philosophy, Strategy, Style](https://github.com/servil-software-factory/.github/blob/main/manual/01-philosophy.md) and [Chapter 2: Causal Testing](https://github.com/servil-software-factory/.github/blob/main/manual/02-causal-testing.md)).

## Required Checks

### 1. Rust Teaching Reference (`reference/`) & Causal Testing

```sh
cd reference
cargo fmt -- --check
cargo clippy --all-targets --locked -- -D warnings
RUSTDOCFLAGS="-D warnings" cargo doc --no-deps --locked
cargo test --release --locked
cd ..
python3 tools/test_causal_check.py --runner cargo-test
python3 tools/causal_check.py --subdir reference --runner cargo-test --base origin/main
```

For bug fixes or behavior changes to `reference/`, write your regression test against the public API so `tools/causal_check.py` verifies `BASE + test_diff` fails at runtime (`RED`) and passes on `HEAD` (`GREEN`). Add a `Causal-Mode:` commit trailer when a commit is not a standard bug fix (`fix`, `api`, `perf`, or `refactor`).

### 2. Deterministic All-Orbits Certifier (`tools/upors_cert.rs`)

```sh
rustc --edition 2024 -O -D warnings tools/upors_cert.rs -o /tmp/upors_cert
/tmp/upors_cert --fast
rm -f /tmp/upors_cert
```

### 3. Lean 4 Formalization (`formal/`)

```sh
cd formal
lake build
```

All 37 theorems checked by `.github/workflows/ci.yml` must depend only on Lean's core axiom allowlist (`propext`, `Classical.choice`, `Quot.sound`) with zero `sorry` and zero `native_decide`.

## Conventions

- Keep `reference/` strictly `#![forbid(unsafe_code)]`, single-threaded (`blake3-servil-core = "=0.11.0"` only), and readable beside `SPEC.md`.
- Keep all terminology consistent with `SPEC.md`: **signet** (`Signet`), **signet ID** (`SignetId`), and **imprint** (`Imprint`).
- Record both SHA-256 and BLAKE3 whenever publishing or updating checked-in artifact or vector digests.
