# BLINCS (`BLINCS-48-X`)

> **Pre-1.0 — Experimental & Unsupported.** This repository is under active development (draft `0.6.0`); wire formats, parameters, and context strings may still change incompatibly before 1.0. Written primarily by an AI assistant at the direction of this repository's owner; **no independent human cryptographic review or security audit has been performed**. Do not rely on BLINCS to protect production assets.

**BLINCS** is a stateless hash-based signature algorithm based on BLAKE3 and SPHINCS. This repository is the **specification, teaching reference implementation, exhaustive deterministic certifier, Lean 4 formalization, and cryptography paper** for **`BLINCS-48-X`** (`13+7×5` stretched power-of-two `WOTS+C` hypertree + single height-11 single-digest `U-PORS` Octopus tree, **`3,990`-byte** imprints, lifetime budget $q_s \le 2^{48}$).

- For the **optimized Rust implementation** (`19,584`-chain single-threaded SIMD super-wave signing, `#![no_std]` zero-alloc verifier + `27.1 KiB` zero-import WASM target, lock-free local randomness state), see [`servil-software-factory/signet`](https://github.com/servil-software-factory/signet).
- For **Git commit/tag imprinting** built on `signet`, see [`servil-software-factory/git-signet`](https://github.com/servil-software-factory/git-signet).

---

## Key Properties of `BLINCS-48-X`

- **Size:** **`3,990`-byte `Imprint`** (`5,320` B Base64 — **49.2% smaller than `SLH-DSA-128s`** [`7,856 B`] and **4.28× smaller than `SLH-DSA-128f`** [`17,088 B`]), `32`-byte `SignetId`, `32`-byte seed, and an optional `256 KiB` cached top tree (`h_top = 13`, `8,192` leaves; or `16 KiB` depth-10 partial cut at `+1.08%` ideal fixed compressions with byte-for-byte identical signatures). For fair size comparison at $q_s = 2^{64}$, [`paper/blincs.pdf`](paper/blincs.pdf) (§8.1) also lists wire-byte-only projections (`BLINCS-64-EQ` `4,924 B`, `-37.3%`; `BLINCS-64-S` `4,585 B`, `-41.6%`), while all specifications, proofs, formalization, and implementations focus strictly on flagship `BLINCS-48-X`.
- **100% pure stateless ($q_s \le 2^{48}$):** zero synchronized one-time signing state; signing keys can be copied across machines, restored from backups, or run in short-lived processes without XMSS/LMS state-reuse hazards. **Do not imprint more than `2^48` things with one signet.**
- **Zero-coding-table stretched power-of-two `WOTS+C` hypertree (`13 + 7×5 = 48`, `d = 6`):** one uniform OTS primitive across all six layers — `n = 21` chains of length `w - 1 = 63` (`w = 64 = 2^6`), `z = 2` zero bits, stretched upper-half constant sum `S = 823` (`|L_823(21, 64)| = 65,868,772,542,465,275,835,144,922,687,451,616 ≈ 2^{115.665}`), direct 6-bit unpacking (`2 + 21 × 6 = 128` bits exact, zero digit-range check, zero division, zero dynamic programming, zero coding lookup tables), `3`-byte `u24` LE counter (`u24` overflow `< 2^{-4,685}` per key, `< 2^{-4,636}` globally across all `< 2^{49}` physical keys), and exact constant `500` verification steps per layer.
- **Zero-coding-table single-digest `U-PORS` Octopus few-time signature (`A = 11, k = 9, m_max = 45`):** one height-11 binary Merkle tree (`2,048` leaves) whose leaves use `n = 3` equal-length chains of length `23` (`a + b + c = 42`, `C = 376` codewords with 24-row arithmetic scan — `0 B` coding tables), exact `64`-byte single-block BLAKE3 leaf hashing (`16 + 3 × 16 = 64 B`), Octopus path merging capped at `45` authentication nodes with canonical trailing zero-padding, and **single-digest disjoint-field `FEW_SELECT`** (7 tweak kinds total; zero `FEW_CODE` oracle, zero BLAKE3 XOF mode: 9 distinct 11-bit leaf draws in `H_sel[0..13]`, byte-aligned 48-bit `leaf_addr` in `H_sel[13..19]`, and unbiased 104-bit base-`376` codewords in `H_sel[19..32]`).
- **Zero-Monte-Carlo, exact-`BigInt` all-orbits `U-PORS` certification (`tools/upors_cert.rs`, `tools/verify_orbit_sample.py`):** conditioning honest signatures on `sibs(S) <= 45` breaks negative association and induces `30.35×` adjacent-sibling clustering. Our standalone certifier (compiled in CI with `-C overflow-checks=yes`) proves all-integer 3-term upper and lower envelopes `l_3(t) <= q_C(t) <= u_3(t) <= (1149/1000)*q_C(t)` for all $t \ge 0$, enumerates **all `1,614,132` `Aut(T_11)`-orbits** (partitioning all `|F| = 180,700,154,447,569,471,488` subsets, with an independent canonical-signature and orbit-stabilizer `2^asym` completeness proof across all `1,059,448` height-10 sub-orbits, exact per-orbit histogram invariants, and an independent arbitrary-precision Python spot-check on complete `T_11` orbits), and certifies outward-rounded bounds in exact `BigInt` rational interval arithmetic (zero `f64` reliance in final bounds), proving conservative single-raw-candidate upper-envelope bound `>= 131.7076` bits (`P <= 2.2493e-40`, conditional cap-valid lower bound `>= 118.49` bits derived from `u_3`) and exact two-sided sandwiches on both distinct/code-valid `E` (`Unc in [127.9743, 128.0239] b`, `Cap in [131.7076, 133.5111] b`) and actual raw single-digest `P_raw = alpha * E` (`Unc in [127.9997, 128.0493] b`, `Cap in [131.7330, 133.5365] b`, proved true capping separation `>= +3.6837` bits) at $(h, q_s) = (48, 2^{48})$ and $(64, 2^{64})$. In the ideal-interface ROM+PRF theorem (`paper/blincs.pdf` §5), the whole-scheme bound `~2.0765x + x^2` (`x = Q_H/2^{128}`) reaches advantage `1/2` around `2^{125.8}` whole-input queries. Classical single-user design target (`128`-bit); QROM, multi-user, and physical CRQC security proofs remain open.
- **Fast constant-work verification, matched-cache benchmarks & design ablations:** **`3,355 + m` short-message compressions** to verify (**`3,400`** at `m = 45`; `50.2 µs` at `7.52 IPC` on 1 Apple M6 core, zero heap allocations — `30.5×–39.2×` faster than `FAEST-EM-128s`/`FAEST-128s` on the same Apple M6; `8.96 ms` warm sign with measured `p99/mean = 1.065×` / `97.2 ms` uncached / `88.23 ms` keygen); bare-metal QEMU ARM Cortex-M33 emulation measures `988 B` observed path verification stack watermark and `653.2` Thumb-2 instructions/compression for a hand-written Thumb-2+FPU `CHAIN` kernel (modeled `~14.7 ms` verify and `~4.73 s` mean / `~5.15 s` p99 warm sign at `160 MHz` with `16 KiB` partial cut; physical Cortex-M33 silicon has not been measured). [`paper/blincs.pdf`](paper/blincs.pdf) (§8.2) also documents controlled design ablations — including a `4,051 B` uncapped 5-layer control and a `3,894 B` `n=20, w=64, z=8` `WOTS+C` point.
- **Single-pass salted content hashing:** streams arbitrarily large messages in a single pass under a fresh per-imprint salt `e` drawn before `(ctx, M)` is committed, while keeping hedged post-hash randomizer `R = Keyed(K_R, e || h_msg || framed_ctx)[..16]` resilient if the salt draw repeats.

---

## Repository Contents

| Path | Description |
|---|---|
| [`SPEC.md`](SPEC.md) | Normative byte-level specification of `BLINCS-48-X` (draft `0.6.0`), including fail-closed exhaustion rules, salt-commitment rule (§7), and §12 startup self-test guidance |
| [`DESIGN.md`](DESIGN.md) | Design-space rationale, all-orbits rational-interval `U-PORS` bounds, cross-architecture co-design (Apple M6 + QEMU Cortex-M33), and adopted vs. declined techniques |
| [`paper/blincs.pdf`](paper/blincs.pdf) | Cryptography technical report (`paper/blincs.tex`, `blincs.bib`): failure of negative association under Octopus capping, exact-`BigInt` all-`1,614,132`-orbits certification, 4-game single-user classical ROM+PRF EUF-CMA proof with adaptive marked-history coupling, Lean 4 formalization boundary, Apple M6 (incl. `SLH-DSA` & `FAEST`) + QEMU Cortex-M33 co-design, and physical CRQC collision-cost analysis (Bernstein, SHARCS 2009) |
| [`tools/upors_cert.rs`](tools/upors_cert.rs) | Standalone zero-dependency Rust certifier: exact 256-bit integer proof of `u_3(t) >= q_C(t)` ($\forall t \ge 0$), small-tree brute-force & trinomial $r=2$ checks, exact discrete grinding `p99 = 87,378`, exhaustive enumeration of all `1,614,132` `Aut(T_11)`-orbits, and zero-`f64` exact `BigInt` rational-interval certification (`--fast` mode runs in `< 2 s` in CI) |
| [`reference/`](reference/) | Teaching-clarity Rust reference implementation (`#![forbid(unsafe_code)]`, strictly single-threaded `blake3-servil-core = "=0.11.0"`, `self_test()`, matching all 5 canonical `3,990 B` vectors byte-for-byte) |
| [`formal/`](formal/) | Spec-exact declarative **Lean 4.36.0** formalization (`Blincs/{Params,Tweaks,Wots,Merkle,Scheme,Reduction}.lean`) — **38 theorems verified against a strict CI allowlist (`propext`, `Classical.choice`, `Quot.sound` only; zero `sorry`, zero `native_decide`)**, proving `encodeTweak_injective`, `tweak_fields_no_wrap`, full `WOTS+C` bijection, `sliceCount_eq_spernerIE`, `uporsDigit_eq_specHexUnrank` (24-row spec equivalence on all 376 codewords), `octopusClimbAux_sibs_consumed`, `uporsExtract_fst_eq_zero` (secret-independent root collapse), `decodeImprint_encodeImprint`, `signNormative_sound` (all 6 layer minimalities + `ctr_ft` minimality), `blincs_forgery_dichotomy` (with bounded coordinates `p < 2^(h-level)`, strict sub-endpoint `uporsDigit < 23`, `exactOctopusSibs <= 45` & single-digest `extractUporsCodes`), and `rng_failure_hedged_fallback` |
| [`test_vectors/`](test_vectors/) | Canonical `3,990`-byte reference imprint + 4 boundary vectors (with SHA-256 & BLAKE3 digests), independently cross-verified in pure Python & TypeScript |
| [`CONTRIBUTING.md`](CONTRIBUTING.md) | Servil Software Factory Manual Ch. 1–2 practices, Causal Testing (`tools/causal_check.py`), and required checks |
| [`docs/history/manifesto.md`](docs/history/manifesto.md) | Original strategy note that launched the BLINCS project |

---

## Verification Commands

### Rust Teaching Reference Implementation & Fast Certifier Check
```sh
cd reference
cargo fmt -- --check
cargo clippy --all-targets --locked -- -D warnings
RUSTDOCFLAGS="-D warnings" cargo doc --no-deps --locked
cargo test --release --locked

cd ..
rustc --edition 2024 -O -C overflow-checks=yes -D warnings tools/upors_cert.rs -o /tmp/upors_cert
/tmp/upors_cert --fast               # ~1.4s exact rational certification on archived all-orbits sums
python3 tools/verify_orbit_sample.py # independent multiprecision Python check on complete T_11 orbits
/tmp/upors_cert                      # ~11 min full recomputation over all 1,614,132 Aut(T_11)-orbits
```

### Lean 4 Formalization (Pinned `leanprover/lean4:v4.36.0`)
```sh
cd formal
lake build
```

### LaTeX Paper (Tectonic)
```sh
cd paper
tectonic -X compile blincs.tex
```

---

## Credits and Thanks

Builds on **BLAKE3** (O'Connor, Aumasson, Neves, Wilcox-O'Hearn) and **SPHINCS / SPHINCS+ / FIPS 205 SLH-DSA** (Bernstein, Hopwood, Hülsing, Kölbl, Lange, Niederhagen, Papachristodoulou, Rijneveld, Schneider, Schwabe, Wilcox-O'Hearn, Kudinov, and the NIST SLH-DSA team), as well as the constant-sum, upper-hypercube, Octopus, and few-time signature literature cited in [`paper/blincs.pdf`](paper/blincs.pdf) and [`DESIGN.md`](DESIGN.md). Thanks to [Project 11](https://research.projecteleven.com/) — especially **Conor Deegan**, **Alessandro Baiocchi**, **Matteo Vena**, and **Matteo Vicari** — for early specification feedback and constrained-device design inspiration.

---

## License

Dual-licensed at your option under any of **MIT**, **Apache-2.0**, or **TGPPL-1.0** (`LICENSE-MIT`, `LICENSE-APACHE`, `LICENSE-TGPPL`), plus **`BOSL-1.0`** (`LICENSE-BOSL.txt`) for any non-code / documentation material as applicable.
