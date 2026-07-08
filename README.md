# hqcr

[![CI](https://github.com/damesca/hqcr/actions/workflows/rust.yml/badge.svg)](https://github.com/damesca/hqcr/actions/workflows/rust.yml)
[![License: MIT OR Apache-2.0](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue)](LICENSE-APACHE)

A pure-Rust implementation of **HQC (Hamming Quasi-Cyclic)**, the code-based
post-quantum KEM selected by NIST in March 2025. Includes both the IND-CPA
public-key encryption scheme (HQC-PKE) and the IND-CCA2 key-encapsulation
mechanism (HQC-KEM) for all three parameter sets: **HQC-128 / HQC-192 / HQC-256**.

## ⚠️ Status — not production-ready

This crate was written as a **learning exercise** to understand the internals of **HQC** and the optimizations involved.

**Do not use it to protect anything real.** In particular:

- It has **not** received an independent security review.
- The implementation was developed **with the assistance of AI tools**.

On **correctness**, though, it is in good shape. It is **validated against the
official NIST KAT (Known Answer Test) vectors**. See [Running the tests](#running-the-tests).

## What is HQC?

HQC is a code-based IND-CCA2 KEM whose security reduces to the **Quasi-Cyclic
Syndrome Decoding** problem, a variant of the NP-complete Syndrome Decoding
problem. All arithmetic lives in the ring `R = F₂[X]/(Xⁿ − 1)` with `n` a
primitive prime. Messages are protected by a concatenated **Reed-Solomon ∘
Reed-Muller** code, and IND-CCA2 security comes from the salted FO transform
with implicit rejection (`SFO⊥_m`) layered over the IND-CPA PKE.

```mermaid
sequenceDiagram
    participant A as Alice (receiver)
    participant B as Bob (sender)
    A->>A: keygen() → (ek, dk)
    A->>B: ek (public key, 2–7 kB)
    B->>B: encaps(ek) → (K, c)
    B->>A: c (ciphertext, 4–14 kB)
    A->>A: decaps(dk, c) → K
    note over A,B: Both hold the same K (32 B) — never transmitted
```

- **Spec:** [HQC specifications, 22/08/2025](https://pqc-hqc.org/doc/hqc_specifications_2025_08_22.pdf)
- **Paper:** Aguilar-Melchor et al., *Efficient Encryption from Random
  Quasi-Cyclic Codes*, IEEE Trans. Inf. Theory 64(5), 2018 (arXiv:1612.05572)
- **HQC internals:** [`docs/HQC.md`](docs/HQC.md) — concise walkthrough of the algebra, QCSD hard problem, PKE/KEM structure, and parameters
- **FO transform:** [`docs/FO.md`](docs/FO.md) — how the Fujisaki-Okamoto transform works and the SFO⊥_m variant used here

## Code structure

Single crate, bottom-up module layering. Each module depends only on the ones
above it.

```
src/
├── lib.rs              Crate root: module wiring + public re-exports
├── params.rs           HqcParams trait + Hqc128 / Hqc192 / Hqc256 constants
│
├── gf.rs               GF(2^8) arithmetic (branch-free, table-free) for Reed-Solomon
│
├── poly/
│   ├── mod.rs          Poly<P>: bit-packed ring element [u64; N_WORDS], XOR add
│   ├── mul.rs          Quasi-cyclic multiplication (sparse×dense, dense CT)
│   └── sampling.rs     Two fixed-weight samplers (rejection for x/y, Barrett
│                       "mod" for r1/r2/e) + uniform, from a SHAKE256 XOF
│
├── codes/
│   ├── mod.rs          C.Encode / C.Decode (the RS ∘ RM concatenation)
│   ├── reed_muller.rs  RM(1,7), duplicated; FHT-based decoder
│   └── reed_solomon.rs Shortened RS over GF(2^8); Berlekamp–Massey + CT root finding
│
├── parsing.rs          Wire-format (de)serialization of keys and ciphertexts
├── hash.rs             Keccak roles: G, H, J, the I seed-split, and the XOF
├── pke.rs              HQC-PKE: Keygen / Encrypt / Decrypt (IND-CPA)
└── kem.rs              HQC-KEM: Keygen / Encaps / Decaps (IND-CCA2, SFO⊥_m)
```

## Design notes

The organizing principle behind the implementation is **where secret data
flows**: public-only operations take the fastest straightforward algorithm,
while secret-dependent ones take a **constant-time** variant (identical
instruction trace and memory-access pattern regardless of the secret), even at a
performance cost. The features below follow from that split.

> Constant-time is *implementation intent*, not independently audited fact — see
> the status note near the top and [`docs/SECURITY-AUDIT.md`](docs/SECURITY-AUDIT.md).

What's implemented:

- **Ring multiplication in two modes** — a fast `O(ω·N_words)` sparse×dense
  multiply for the public keygen/encrypt paths, and a constant-time limb-level
  **Karatsuba** dense×dense multiply for the secret-key decrypt path.
- **Optional hardware carry-less multiply** — the default build is **100%
  safe Rust** (zero `unsafe`), using a branch-free portable Karatsuba leaf.
  Opting in with `RUSTFLAGS="-C target-feature=+pclmulqdq"` swaps that leaf for a
  single `pclmulqdq` instruction — the crate's *only* `unsafe`, one block — for a
  **3–4× decaps speedup** (see [Benchmark results](#benchmark-results)). The
  choice is yours: keep it `unsafe`-free, or trade one audited block for speed.
- **Branch-free, table-free GF(2⁸)** — carry-less `gf_mul` + fixed reduction and
  an `a²⁵⁴` addition-chain `gf_inv`; no secret-indexed table lookups.
- **Two role-specific fixed-weight samplers** — a rejection sampler for the
  secret `x, y` (matches the reference; not constant-time by design), and a
  constant-time Barrett multiply-shift sampler for the ephemeral `r1, r2, e`.
- **Constant-time Reed-Solomon decoder** — full syndrome computation →
  constant-time **Berlekamp–Massey** → branchless full-scan root finding with
  inline **Forney** correction (no Chien-search position leak) → single validity
  bit.
- **Constant-time Reed-Muller decoder** — **Fast Hadamard Transform** with an
  argmax that scans all 128 positions without early exit.
- **Constant-time KEM decapsulation** — always re-encrypts, compares with
  `ConstantTimeEq`, and selects the real vs. implicit-rejection key branchlessly
  (`SFO⊥_m`).
- **Zeroization enforced at compile time** — secret types derive `ZeroizeOnDrop`
  (guarded by a build-time assertion); seeds, `σ`, `θ`, `m'`, and RS-decode
  buffers are `Zeroizing`.
- **Compact keys, no heap for ring elements** — the decapsulation key is just the
  32-byte `seed_KEM`; `Poly<P>` is a fixed stack array.
- **Three parameter sets, always compiled** — generic over the `HqcParams`
  trait; `Hqc128 / Hqc192 / Hqc256` are zero-sized markers, no runtime dispatch.

For the rationale behind each choice — *why* each optimization and constant-time
measure lives where it does — see [**Implementation notes** in `docs/HQC.md`](docs/HQC.md#10-implementation-notes-this-crate).

## Building

### Default (portable, no `unsafe`)

The default build uses the portable Karatsuba + software carry-less multiply
leaf. Works on every target:

```bash
cargo build --release
cargo test
```

### With hardware `pclmulqdq` (x86-64, recommended on modern CPUs)

Enables the `pclmulqdq` carry-less multiply instruction as the Karatsuba leaf
— the only `unsafe` in the crate. Available on any x86-64 CPU since ~2010
(Intel Westmere / AMD Bulldozer and later).

```bash
# bash / Linux / macOS
RUSTFLAGS="-C target-feature=+pclmulqdq" cargo build --release

# PowerShell / Windows
$env:RUSTFLAGS="-C target-feature=+pclmulqdq"; cargo build --release
```

### Native CPU (all supported features, including `pclmulqdq`)

Lets the compiler use every instruction your current CPU supports. Produces a
binary that may not run on older machines:

```bash
# bash
RUSTFLAGS="-C target-cpu=native" cargo build --release

# PowerShell
$env:RUSTFLAGS="-C target-cpu=native"; cargo build --release
```

### Summary

| Build command | Karatsuba | Leaf multiply | `unsafe` |
|:---|:---:|:---:|:---:|
| `cargo build --release` | ✅ | portable (software) | none |
| `… -C target-feature=+pclmulqdq` | ✅ | `pclmulqdq` (hardware) | 1 block |
| `… -C target-cpu=native` | ✅ | `pclmulqdq` if available | 1 block |

## Usage

The KEM lives in the `hqcr::kem` module and is generic over a parameter set.

### Encapsulate / decapsulate (with your own RNG)

The `keygen` / `encaps` entry points take any `rand_core::{RngCore + CryptoRng}`
source. The shared secret `K` produced by `encaps` matches the one recovered by
`decaps`.

```rust
use hqcr::Hqc128;
use hqcr::kem;

fn main() {
    // Bring your own cryptographically secure RNG (e.g. `rand::rngs::OsRng`,
    // which implements RngCore + CryptoRng).
    let mut rng = /* OsRng */ unimplemented!();

    // Keygen: public encapsulation key + secret decapsulation key.
    let (ek, dk) = kem::keygen::<Hqc128, _>(&mut rng);

    // Encapsulate against the public key → (shared secret, ciphertext).
    let (k_sender, ciphertext) = kem::encaps::<Hqc128, _>(&mut rng, &ek);

    // Decapsulate with the secret key → shared secret.
    let k_receiver = kem::decaps::<Hqc128>(&dk, &ciphertext);

    assert_eq!(k_sender, k_receiver); // both are [u8; 32]
}
```

### Deterministic API (reproducible, for tests / KAT)

Every operation also has a deterministic variant that takes the randomness
explicitly — handy for reproducibility and used by the KAT harness.

```rust
use hqcr::{Hqc256, SEED_BYTES, SALT_BYTES};
use hqcr::kem;

// Keygen from a fixed 32-byte seed_KEM.
let seed_kem = [0x42u8; SEED_BYTES];
let (ek, dk) = kem::keygen_from_seed::<Hqc256>(&seed_kem);

// Encaps from a fixed message (K bytes) and salt (16 bytes).
let m = [0x11u8; 32];            // Hqc256::K == 32
let salt = [0x22u8; SALT_BYTES];
let (k, ct) = kem::encaps_deterministic::<Hqc256>(&ek, &m, &salt);

assert_eq!(kem::decaps::<Hqc256>(&dk, &ct), k);
```

### Serialization

```rust
use hqcr::Hqc192;
use hqcr::kem;
use hqcr::pke::EncryptionKey;

let seed = [7u8; hqcr::SEED_BYTES];
let (ek, dk) = kem::keygen_from_seed::<Hqc192>(&seed);

// Public key ↔ bytes (ekKEM wire format: seed_ek ‖ s).
let ek_bytes = ek.to_bytes();
let ek_again = EncryptionKey::<Hqc192>::from_bytes(&ek_bytes).unwrap();

// Secret key is the compressed 32-byte seed_KEM; everything re-derives from it.
let dk_bytes = dk.to_bytes();                                  // Zeroizing<[u8; 32]>
let dk_again = kem::DecapsulationKey::<Hqc192>::from_bytes(&dk_bytes[..]).unwrap();
```

### Lower-level PKE

If you want the IND-CPA layer directly, `hqcr::pke` exposes `keygen`, `encrypt`,
and `decrypt`. Note this layer is **not** CCA-secure on its own — use the KEM
for anything other than experimentation.

## Running the tests

### Unit tests

Cover the GF(2^8) arithmetic, both code layers (Reed-Muller, Reed-Solomon),
polynomial multiplication, the samplers, and the PKE / KEM round-trips
(including implicit rejection and malformed-ciphertext handling) for all three
parameter sets.

```bash
cargo test
```

The KAT and intermediate-values harnesses below are gated behind the `kat`
feature, so plain `cargo test` skips them.

### Known Answer Tests (KAT) — byte-for-byte validation

`tests/kat.rs` re-seeds the 2025 HQC KAT PRNG (a SHAKE256 XOF — *not* the legacy
AES-CTR DRBG) with each official `.req` seed, runs `keygen → encaps → decaps`,
writes a sibling `*.our.rsp`, and **asserts every `pk` / `sk` / `ct` / `ss`
matches the official `.rsp` byte-for-byte** for HQC-128 / 192 / 256. On a
mismatch it reports the count, field, and first differing offset.

```bash
cargo test --features kat --test kat -- --nocapture
```

The official vectors live in `tests/hqc-{1,3,5}/PQCkemKAT_*.rsp` and are the
assertion oracle — they are never overwritten.

### Intermediate-values trace

`tests/intermediate.rs` regenerates the reference `intermediates_values`
step-by-step trace (every keygen / encaps / decaps intermediate for count 0) and
writes `intermediates_values.our` alongside the official file.

```bash
cargo test --features kat --test intermediate -- --nocapture
```

It matches the reference `tests/hqc-{1,3,5}/intermediates_values` byte-for-byte;
to confirm, diff the two (they should be identical):

```bash
diff tests/hqc-1/intermediates_values tests/hqc-1/intermediates_values.our
```

### Benchmarks

See [Benchmark results](#benchmark-results) for the run commands and the
measured numbers together.

## Sampler distribution analysis

An example binary generates empirical frequency distributions for the three
polynomial samplers and writes a self-contained HTML report you can open in any
browser.

```bash
cargo run --release --example sampler_distribution                 # HQC-128, 20 000 trials
cargo run --release --example sampler_distribution -- 192 50000    # HQC-192, 50 000 trials
cargo run --release --example sampler_distribution -- 256 20000    # HQC-256, 20 000 trials
```

Output: `sampler_distribution_<param>.html` in the current directory. Each
sampler card shows:

- **Per-position frequency curve** — should be flat at `weight/N` (green
  reference line); any positional bias appears as a slope or spike.
- **Histogram of per-position set-counts** — should match a
  `Binomial(trials, weight/N)` bell curve (orange overlay).
- **χ²/dof** — goodness-of-fit against the ideal flat distribution; values
  near 1.0 indicate an unbiased sampler.

`sample_fixed_weight` (secret x/y), `sample_fixed_weight_mod` (ephemeral
r1/r2/e), and `sample_uniform` (public h, each bit ~ Bernoulli(1/2)) should
all read χ²/dof ≈ 1.0. The `mod` sampler may show a barely visible excess at
the very lowest positions (its backward duplicate-resolution step maps
collisions to small indices), but it is too small to see at typical trial
counts.

## Benchmark results

Criterion measurements (100 samples). Times shown as `estimate ± half-CI`.
The ± value is half the width of Criterion's confidence interval, not the
standard deviation.

**Hardware**: i7-13620H 2.40 GHz processor, 16 GB RAM

Criterion benchmarks cover the ring-multiplication hot path (both modes) and the
full KEM operations, across all three parameter sets:

```bash
cargo bench                              # everything
cargo bench --bench bench -- poly_mul    # just the multiplication group
cargo bench --bench bench -- kem         # just keygen / encaps / decaps
```

The `poly_mul` group reports `sparse_dense` (Mode A, the keygen / encrypt path)
and `dense_ct` (Mode B, the constant-time decrypt path) per parameter set. The
`kem` group times `keygen` / `encaps` / `decaps`. HTML reports land in
`target/criterion/`.

### Portable build (`cargo bench`)

Software carry-less multiply leaf (no `pclmulqdq`).

| Operation | HQC-128 | HQC-192 | HQC-256 |
|:--|--:|--:|--:|
| `keygen` | 31.4 µs ± 0.4 µs | 68.0 µs ± 0.2 µs | 124 µs ± 1.5 µs |
| `encaps` | 0.532 ms ± 0.002 ms | 1.524 ms ± 0.007 ms | 3.023 ms ± 0.010 ms |
| `decaps` | 2.399 ms ± 0.012 ms | 7.001 ms ± 0.025 ms | 16.97 ms ± 0.09 ms |

`decaps` dominates because it runs a full `PKE.Decrypt` (the dense×dense
ring multiply) followed by a re-encryption check (`PKE.Encrypt`). `encaps`
runs only `PKE.Encrypt` (sparse×dense, much cheaper). `keygen` performs two
sparse×dense multiplies plus the RMRS encode.

### With `pclmulqdq` (`RUSTFLAGS="-C target-feature=+pclmulqdq" cargo bench`)

Hardware carry-less multiply leaf via the `pclmulqdq` instruction (see
[Building](#building)):

```bash
# bash
RUSTFLAGS="-C target-feature=+pclmulqdq" cargo bench --bench bench -- poly_mul

# PowerShell
$env:RUSTFLAGS="-C target-feature=+pclmulqdq"; cargo bench --bench bench -- poly_mul
```

Criterion compares against the previous run automatically, so run once without
the flag (portable baseline) then once with it to see the speedup on
`dense_ct/hqc128|192|256`.

| Operation | HQC-128 | HQC-192 | HQC-256 |
|:--|--:|--:|--:|
| `keygen` | 31.4 µs ± 0.2 µs | 68.5 µs ± 0.4 µs | 124.9 µs ± 0.7 µs |
| `encaps` | 0.530 ms ± 0.002 ms | 1.539 ms ± 0.008 ms | 3.040 ms ± 0.016 ms |
| `decaps` | 0.774 ms ± 0.003 ms | 2.118 ms ± 0.013 ms | 4.379 ms ± 0.022 ms |

`keygen` and `encaps` are unchanged — they use the sparse×dense multiply
(Mode A), which does not call the carry-less leaf. The entire gain is on
`decaps`, which calls the dense×dense constant-time multiply (Mode B) twice:

| | HQC-128 | HQC-192 | HQC-256 |
|:--|--:|--:|--:|
| `decaps` portable | 2.399 ms | 7.001 ms | 16.97 ms |
| `decaps` pclmulqdq | 0.774 ms | 2.118 ms | 4.379 ms |
| **speedup** | **3.1×** | **3.3×** | **3.9×** |

## License

Licensed under either of [**MIT**](LICENSE-MIT) or [**Apache-2.0**](LICENSE-APACHE) at your option.
