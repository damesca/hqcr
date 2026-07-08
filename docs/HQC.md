# HQC — Hamming Quasi-Cyclic

> Succinct reference for this Rust implementation, based on the official
> specifications (v22/08/2025, `pqc-hqc.org`) and the foundational paper
> [AGM+2018]. Parameter names and sizes follow the spec convention used
> (**`n1` = outer RS length, `n2` = inner RM length**).

---

## 1. In one sentence

HQC is an ElGamal-like probabilistic encryption scheme over a ring of cyclic
binary polynomials, made IND-CCA2 via the Fujisaki-Okamoto transform. Its
security reduces to the **Quasi-Cyclic Syndrome Decoding (QCSD)** problem — a
structured variant of an NP-complete coding problem — and its decryption noise
is kept correctable by an error-correcting code.

Selected by NIST on **11 March 2025** as the code-based KEM to complement the
lattice-based ML-KEM (Kyber). Final FIPS expected ~2027.

---

## 2. The underlying algebra

### The ring R

All arithmetic lives in

$$\mathcal{R} = \mathbb{F}_2[X]/(X^n - 1)$$

where `n` is a **primitive prime** — chosen so that $(X^n-1)/(X-1)$ is
irreducible over $\mathbb{F}_2$. Hence $X^n - 1$ has exactly **two** irreducible
factors, which blocks algebraic attacks that would exploit a richer
factorization.

- Elements are degree-`< n` binary polynomials, i.e. vectors of $\mathbb{F}_2^n$
  (bit-packed as `[u64; N_WORDS]` here).
- **Addition** = bitwise XOR (no carries, no reduction).
- **Multiplication** = cyclic convolution mod $X^n - 1$:
  $w_k = \sum_{i+j \equiv k \,(\mathrm{mod}\ n)} u_i v_j$.

Multiplication by a fixed `v` equals a matrix-vector product with the
**circulant matrix** `rot(v)`. This is why HQC keys are compact: a quasi-cyclic
matrix is fully described by a single ring element of `n` bits, instead of the
$O(n^2)$ bits a random parity-check matrix would need.

### Fixed-weight vectors

$\mathcal{R}_\omega = \{v \in \mathcal{R} : \mathrm{wt}(v) = \omega\}$, the
sparse vectors of exact Hamming weight `ω`. The product of two sparse vectors
has bounded weight ($\mathrm{wt}(a\cdot b) \le \mathrm{wt}(a)\,\mathrm{wt}(b)$),
which is the lever that keeps decryption noise correctable.

---

## 3. The hard problem: QCSD

### Syndrome Decoding (the root)

Given a random $H \in \mathbb{F}_2^{(n-k)\times n}$ and a syndrome `y`, find a
low-weight `x` with $Hx^\top = y^\top$. This is **NP-complete**
(Berlekamp–McEliece–van Tilborg, 1978) and the best known attacks are
**Information Set Decoding (ISD)** variants (Prange → Stern/Dumer → MMT → BJMM),
exponential in `n`.

### The quasi-cyclic variant HQC uses

HQC relies on **2-DQCSD-P** (decisional, with a parity condition; HQC-256 adds
truncation → **3-DQCSD-PT**): distinguish $(H, y)$ where `H` is quasi-cyclic
(`rot`-structured) and `x` is sparse, from uniform. The QC structure shrinks
keys but only gives the attacker a sublinear advantage, which the parameter
sizing absorbs with margin. The parity condition kills trivial syndrome-parity
distinguishers at a cost of ≤ 1 bit.

---

## 4. HQC-PKE (IND-CPA)

ElGamal-like, with syndrome decoding playing the role of the trapdoor.

```
Secret key:  (x, y) ∈ R_ω × R_ω         // sparse, exact weight ω
Public key:  (h, s),  s = x + h·y,  h uniform in R

Encrypt(m; θ):                          // (r1, r2, e) ← R_ω sampled from θ
    u = r1 + h·r2                       // masked session value
    v = C.Encode(m) + s·r2 + e          // masked message

Decrypt(u, v):
    v - u·y = C.Encode(m) + (x·r2 + r1·y + e)
            = C.Encode(m) + err
    m = C.Decode(C.Encode(m) + err)     // succeeds iff wt(err) ≤ correction cap
```

By the public-key relation, $(h, s)$ is indistinguishable from uniform under
2-DQCSD-P. Decryption succeeds only when the noise
$err = x\cdot r_2 + r_1\cdot y + e$ stays within the code's correction
capacity; otherwise it fails. The **Decryption Failure Rate (DFR)** is required
$\le 2^{-\lambda}$ — both for correctness and because a high DFR is itself an
attack vector (chosen-ciphertext / reaction attacks on the secret key).

---

## 5. The RMRS concatenated code

The distinctive engineering piece of HQC: a **concatenated Reed-Muller ∘
Reed-Solomon** code recovers `m'` from `m' + err`.

- **Outer — shortened Reed-Solomon over GF(2⁸)** (`[46/56/90, k, …]`): corrects
  up to `δ` *symbol* errors via Berlekamp-Massey + Chien search. Uses the
  primitive polynomial `0x11D`.
- **Inner — Reed-Muller RM(1,7) = [128, 8, 64]**, duplicated 3× or 5× to
  [384] / [640]: each 8-bit RS symbol → one RM codeword; decoded with the
  **Fast Hadamard Transform** (argmax of the Walsh-Hadamard spectrum).

```
Encode:  m → RS.Encode → n1 symbols → RM.Encode each → concat (n1·n2 bits)
                                                        embedded in R, last ℓ bits truncated
Decode:  split into n1 blocks → FHT-decode each (RM) → RS.Decode (corrects symbol errors)
```

Concatenation gives much stronger effective correction than either code alone:
RM cleans up bit-errors inside a symbol, and RS recovers whole symbols even when
some RM blocks decode wrong.

---

## 6. HQC-KEM (IND-CCA2)

The IND-CPA PKE is lifted to an IND-CCA2 KEM with the **salted FO transform
with implicit rejection (SFO⊥_m)** introduced in the 2025 spec.

```
Keygen:   seed_KEM ←$ ; (seed_dk, seed_ek) = SHA3-512(seed_KEM)
          (ek, dk_PKE) = PKE.Keygen(seed_dk, seed_ek)
          dk = (ek, dk_PKE, σ, seed_KEM)         // compressed form: just seed_KEM (32 B)

Encaps(ek):
          m ←$ (k bytes) ; salt ←$ (16 bytes)
          (θ, K) = G(m, H(ek), salt)             // G = SHAKE256, H = SHA3-256
          c_PKE = PKE.Encrypt(ek, m; θ)
          return (K, c = c_PKE || salt)

Decaps(dk, c):
          m'   = PKE.Decrypt(dk_PKE, c_PKE)       // may fail
          (θ',K') = G(m' or 0, H(ek), salt)       // always called (constant-time)
          c'   = PKE.Encrypt(ek, m'; θ')          // re-encryption check
          valid = (m' ≠ ⊥) AND (c' == c_PKE)      // constant-time
          return valid ? K' : J(σ, c)             // implicit rejection
```

Two particularities worth highlighting:

- **Re-encryption** makes the ciphertext deterministic given `(m, ek)`; any
  tampering yields `c' ≠ c_PKE` and is detected — see [`FO.md`](FO.md).
- **Implicit rejection**: on failure, return a pseudorandom key `J(σ, c)`
  instead of an error, so the decapsulation oracle never reveals whether
  decryption succeeded.
- **Salt** (`salt` fed into `G`) randomizes encapsulation against multi-target
  attacks — the addition that distinguishes HQC's SFO⊥_m from Kyber's FO⊥.

The decryption-side selection (`valid ? K' : J`), the ciphertext comparison,
and the RM argmax / RS Chien search must all be **constant-time** — secret
material flows through them.

---

## 7. Parameters (spec 2025 — repo-authoritative)

| | HQC-128 | HQC-192 | HQC-256 |
|:--|:--:|:--:|:--:|
| NIST level | 1 | 3 | 5 |
| `n` (primitive prime) | 17 669 | 35 851 | 57 637 |
| `n1` (RS length, outer) | 46 | 56 | 90 |
| `n2` (RM length, inner) | 384 | 640 | 640 |
| `k` (message bytes) | 16 | 24 | 32 |
| `ω` (secret weight) | 66 | 100 | 131 |
| `ωr = ωe` (ephemeral weight) | 75 | 114 | 149 |
| `δ` (RS correction) | 15 | 16 | 29 |
| RM multiplicity | 3 | 5 | 5 |
| DFR target | < 2⁻¹²⁸ | < 2⁻¹⁹² | < 2⁻²⁵⁶ |
| public key `|ek|` | 2 241 B | 4 514 B | 7 237 B |
| ciphertext `|c|` | 4 433 B | 8 978 B | 14 421 B |
| secret key `|dk|` (compressed) | 32 B | 32 B | 32 B |
| shared key `|K|` | 32 B | 32 B | 32 B |

The secret key is just a 32-byte seed: `(x, y)` are regenerated on demand.
Compared to ML-KEM, HQC has larger ciphertexts but a tiny private key and an
**orthogonal** security base (coding theory vs. lattices) — the reason NIST
selected it as a hedge.

---

## 8. Main particularities at a glance

- **Compact keys from quasi-cyclicity**: a full circulant matrix collapses to
  one `n`-bit ring element.
- **Noise budget, not a trapdoor**: correctness rests on bounding the weight of
  sparse-vector products, decoded by RMRS — there is no algebraic trapdoor.
- **Two distinct samplers**: rejection sampling for the secret `(x, y)`; a
  constant-time Barrett (`mod`) sampler for the ephemeral `(r1, r2, e)` — the
  latter exists precisely to close the 2022 timing-attack class.
- **DFR is a security parameter**, not just a quality metric.
- **Conservative, transparent security**: best attack is ISD on the QC instance
  plus a sublinear structural factor, absorbed by parameter sizing.

---

## 9. References

- **[AGM+2018]** Aguilar-Melchor, Blazy, Deneuville, Gaborit, Zémor. *Efficient
  Encryption from Random Quasi-Cyclic Codes.* IEEE Trans. Inf. Theory 64(5),
  2018. arXiv:1612.05572. — the foundational paper.
- **[HQC-Spec-2025]** *Hamming Quasi-Cyclic (HQC), specifications v22/08/2025.*
  https://pqc-hqc.org — authoritative spec (SFO⊥_m, current parameters & DFR).
- **[HHK17]** Hofheinz, Hövelmanns, Kiltz. *A Modular Analysis of the
  Fujisaki-Okamoto Transformation.* TCC 2017.
- **[FS09]** Finiasz, Sendrier. *Security Bounds for the Design of Code-Based
  Cryptosystems.* ASIACRYPT 2009. — ISD complexity used for parameter sizing.

See also [`FO.md`](FO.md) for the FO transform in detail.

---

## 10. Implementation notes (this crate)

This section documents the concrete engineering decisions in `hqcr` — the
optimizations, the algorithms chosen, and *why each one lives where it does*. It
is the long-form companion to the **Design notes** summary in the
[README](../README.md#design-notes).

> ⚠️ The constant-time properties described here are **implementation intent**,
> not independently audited fact. The crate has had no external side-channel
> review. The internal audit log is [`SECURITY-AUDIT.md`](SECURITY-AUDIT.md).

### 10.0 The organizing principle: public vs. secret data paths

Nearly every choice below follows one rule: **an operation is written for
constant time if and only if a secret flows through it.**

- Operations that touch only *public* values — a public-key component, an error
  position drawn from a public XOF, a public loop counter — take the fastest
  direct algorithm, branches and data-dependent memory accesses included. They
  leak nothing secret because there is nothing secret to leak.
- Operations that touch a *secret* — the private key `y`, the decoded plaintext,
  the ephemeral randomness `(r1, r2, e)` — take a **constant-time** variant whose
  instruction trace and memory-access pattern are identical regardless of the
  secret value, even when that is measurably slower.

This is why, for example, there are *two* fixed-weight samplers and *two*
polynomial-multiply routines: the pairs differ only in whether their operands are
secret.

### 10.1 Ring multiplication — two modes (`poly/mul.rs`)

Multiplication in `R = F₂[X]/(Xⁿ − 1)` is the performance hot spot, so it has two
implementations selected by operand secrecy:

- **Mode A — `mul_sparse_dense` (`O(ω·N_words)`).** One operand is a low-weight
  vector (weight `ω` or `ωr`). The routine iterates the *set-bit positions* of
  the sparse operand and XOR-adds a shifted copy of the dense operand per set
  bit. Used in **keygen** (`h·y`) and **encrypt** (`h·r2`, `s·r2`). Branching on
  the sparse positions is safe here: in these paths those positions come from a
  **public** XOF, so their timing reveals nothing secret. Taking the linear-time
  path is a pure win.
- **Mode B — `mul_dense_ct` (`≈O(N^log₂3) = O(N^1.585)`).** Both operands are
  treated as arbitrary dense elements. Used **only in decrypt** to compute `u·y`,
  where `y` is the secret key. It must not branch or index memory on `y`'s bits,
  so it computes the full `2N`-bit product with **limb-level Karatsuba** and
  visits every limb unconditionally.

**Why Karatsuba only in Mode B.** Karatsuba lowers an `O(N²)` dense product to
`O(N^1.585)`, but it cannot beat Mode A's `O(ω·N)` — when one operand is sparse,
the rotate-and-accumulate baseline is already linear in `N`. So Karatsuba is
applied exactly where it helps: the dense×dense decrypt path.

**Karatsuba structure.** The split is at the **limb** boundary `h = ⌈n/2⌉` (not
the bit level), so every sub-operand stays word-aligned and recombination needs
no sub-word shifts. It recurses with the classic three-multiply identity
`A·B = z0 + (z1 − z0 − z2)·βʰ + z2·β²ʰ` (over GF(2), subtraction is XOR),
bottoming out below `KARATSUBA_THRESHOLD` limbs in a schoolbook loop of carry-less
word multiplies. The recursion uses a single caller-provided scratch arena, so
there is no per-level heap allocation.

**Non-wrapping accumulate, single fold.** Both modes accumulate shifted operands
into a **double-width** buffer at their *true* integer bit positions `p + rot`
(no modular wrap during accumulation), then reduce mod `Xⁿ − 1` in one pass:
`result_bit[t] = acc_bit[t] ⊕ acc_bit[t+N]`. Reducing *during* accumulation (the
tempting `% N_words` wrap) silently reduces modulo `X^(N_words·64) − 1 ≠ Xⁿ − 1`
and misplaces any bit with `p + rot ≥ N_words·64`. Folding once at the end is both
correct and simpler to reason about. Mode B relies on the crate-wide `Poly`
invariant that bits ≥ N are zero, so the symmetric full-limb product equals the
product in `R`.

### 10.2 Hardware carry-less leaf (`clmul64`, `poly/mul.rs`)

The Karatsuba base case multiplies two 64-bit words carry-lessly over GF(2)[X]
(`64×64 → 128` bits). This leaf has two implementations chosen at **compile
time**:

- **`pclmulqdq` path** (`#[cfg(target_feature = "pclmulqdq")]`) — one
  `_mm_clmulepi64_si128` instruction. This is the **only `unsafe` block in the
  crate**, guarded by the target feature so the intrinsic is guaranteed present.
  Enable it with `RUSTFLAGS="-C target-feature=+pclmulqdq"` (or `-C
  target-cpu=native`).
- **Portable fallback** — a branch-free mask loop over all 64 bits, always
  compiled on every other target. It is constant-time (it branches only on the
  public loop counter, never on operand bits).

`pclmulqdq` has data-independent latency, so Mode B stays constant-time either
way. Empirically this leaf is the whole story for decrypt performance: it yields a
**3–4× decaps speedup** (see the README benchmark tables). Keygen and encaps are
unaffected because they use Mode A, which never calls the leaf.

### 10.3 GF(2⁸) arithmetic — branch-free and table-free (`gf.rs`)

Reed-Solomon works over GF(2⁸) with primitive polynomial `0x11D`. The arithmetic
is **branch-free and table-free** on every path that a secret can reach:

- **`gf_mul`** — carry-less multiply of the two bytes followed by a fixed
  reduction (`gf_reduce`) that clears bits 14..8 top-down with masked XORs. No
  value-dependent branch; zero falls out naturally.
- **`gf_inv`** — `a⁻¹ = a²⁵⁴` via the fixed addition chain
  `2,3,4,7,11,15,30,60,120,127,254` of squarings/multiplies. Same instructions
  for every input; `gf_inv(0) = 0` is a branchless sentinel matching the
  reference.
- **`gf_div = gf_mul(a, gf_inv(b))`**, also branch-free.

**Why table-free.** The RS decoder feeds these functions the *secret-derived*
decoded codeword. Classic `log`/`antilog` table lookups indexed by those values
leak through **cache timing**. The precomputed tables still exist but are used
**only on public-index paths** — building the generator polynomial, and syndrome
evaluation indexed by public loop counters (`α^j = GF_EXP[j]`). They are never
indexed by a secret. An exhaustive test (`gf_mul`/`gf_inv` over all 256×256
inputs) pins the branch-free versions to the original table results.

### 10.4 Two fixed-weight samplers, chosen by role (`poly/sampling.rs`)

The reference deliberately uses different fixed-weight routines for the secret and
the ephemeral vectors, and so does this crate — picking the wrong one is a KAT
mismatch:

- **`sample_fixed_weight`** (reference `vect_sample_fixed_weight1`) — for the
  **secret** `x, y` in keygen. Draws 24-bit big-endian candidates in
  `3·weight`-byte batches, **rejects** any value ≥ `⌊2²⁴/N⌋·N`, reduces survivors
  mod N, and redraws on a duplicate. It is **rejection-based and therefore not
  constant-time**: its running time and XOF consumption depend on the drawn
  values. This is an **accepted, documented** trade-off — it runs once per keygen,
  and reproducing the reference's exact rejection behaviour is *required* for KAT
  byte-equality, so the timing property is inherent, not a free choice.
- **`sample_fixed_weight_mod`** (reference `vect_sample_fixed_weight2`) — for the
  **ephemeral** `r1, r2, e` in encrypt. Consumes exactly `4·weight` bytes,
  computes `support[i] = i + ((rand_i·(N−i)) >> 32)` (a fixed-point multiply-shift
  that maps uniformly into `[i, N)`), then resolves duplicates with a **backward**
  pass. It is fully **constant-time**: fixed-length loops, duplicate detection via
  `subtle::ConstantTimeEq`, duplicate resolution via `ConditionallySelectable`,
  and a branchless bit-set that ORs a masked bit into every word (no
  data-dependent store address).

**Why the split matters for security.** The ephemeral vectors are the ones an
attacker can probe across many encapsulations; a variable-time sampler there is
the 2022 HQC timing-attack surface. Making `sample_fixed_weight_mod` constant-time
closes that line. The secret `x, y` are sampled once and never re-drawn under
attacker control, so the reference accepts variable timing there. The empirical
uniformity of both samplers can be inspected with the `sampler_distribution`
example (χ²/dof ≈ 1.0).

### 10.5 Reed-Solomon decoder — one fixed pipeline (`codes/reed_solomon.rs`)

The outer code is a shortened RS over GF(2⁸) (`[46/56/90, k, ·]`). The decoder
runs the **same fixed sequence for every input** — no syndrome fast path, no
early exit, no secret-dependent branch or memory address — because in decaps it
processes secret-derived data:

1. **Syndromes** `S_j = received(α^j)`, `j = 1..2δ`, always computed in full; the
   "any error" flag is OR-accumulated branchlessly (never used as a fast-path
   gate).
2. **Berlekamp–Massey** (constant-time) computes the error-locator σ(x). It is a
   direct port of the reference `compute_elp`: every conditional update is
   **mask-merged** rather than branched, both loops run to **public** bounds, and
   the one run-time predicate ("did the register length grow?") is combined under
   a `black_box` fence so LLVM cannot re-derive a data-dependent branch from the
   masked merges (the C reference uses `volatile` for the same reason). `deg σ`
   (the error count) is returned explicitly rather than read from a secret-length
   structure.
3. **Forney** — Ω(x) = S·σ mod x²ᐟ and the formal derivative σ′(x), both over
   public loop bounds.
4. **Branchless full-scan root finding.** Instead of a classic Chien search that
   `push`es error positions into a variable-length vector (which leaks the
   positions through both control flow and allocation size), the decoder scans
   **every** position `i ∈ [0, n1)`, tests `σ(α⁻ⁱ) == 0` with `ct_eq`, computes
   the Forney value, and XORs a **masked** correction into `corrected[i]`. The
   store index `i` is always the public loop counter, never an error position.
5. **Validity** = corrected word has zero syndromes ∧ `deg σ ≤ δ` ∧ (#roots ==
   deg σ), folded to a single bit. That bit drives the lone `Some`/`None` branch
   and is exactly the `Choice` that `kem::decaps` consumes.

All secret-derived heap buffers (syndromes, σ, Ω, σ′, the corrected word) are
`Zeroizing` and fixed-size (no reallocation that could leave stale plaintext).
The constant-time BM is cross-checked against a straightforward branch-based
reference implementation for every correctable error count.

### 10.6 Reed-Muller decoder — FHT with constant-time argmax (`codes/reed_muller.rs`)

The inner code is RM(1,7) = [128, 8, 64], duplicated ×3 or ×5. Decoding uses the
**Fast Hadamard Transform**: apply the (duplicated) transform, then the decoded
byte is the `argmax` of `|F̂|` over the 128 spectrum positions. Because the
decoded symbol is secret, the argmax **scans all 128 positions with no early
exit**, updating the running best via `conditional_select` (magnitude, index, and
sign all merged branchlessly).

### 10.7 KEM decapsulation — constant-time SFO⊥_m (`kem.rs`)

Decaps must not reveal, through timing *or* the returned key, whether decryption
succeeded (§6). The implementation therefore:

- **always** runs `G` and the **re-encryption** check, feeding an all-zero message
  on decode failure (the crypto never branches on `m' = ⊥`);
- compares the re-encrypted `c'` to `c` with `subtle::ConstantTimeEq`;
- folds decode-success into a `subtle::Choice` (`valid = decode_ok ∧
  reencrypt_ok`);
- selects the real key `K'` vs. the implicit-rejection key `K̄ = J(H(ek), σ, c)`
  with a constant-time `ConditionallySelectable` select.

The only public-data branch is the up-front ciphertext-**length** check (a
wrong-length ciphertext carries no secret and is rejected to `J(H(ek), σ, c)`).

### 10.8 Zeroization, enforced at compile time

- `Poly<P>` and the decryption key derive `ZeroizeOnDrop`; a `#[cfg(test)]`
  compile-time guard asserts this and **fails to build** if any secret type ever
  loses the derive. Because `ZeroizeOnDrop` brings a `Drop` impl — which Rust
  forbids alongside `Copy` — this also guarantees these types can never silently
  become `Copy` (the bitwise-copy defeater).
- Seeds, `σ`, `θ`, and the recovered `m'` are wrapped in `Zeroizing`.
- All secret RS/codec heap buffers are `Zeroizing`; the RM decoder uses stack
  arrays only.

### 10.9 Other structural choices

- **No heap for ring elements.** `Poly<P>` is a fixed `[u64; MAX_N_WORDS]` stack
  array. This keeps zeroization simple, avoids allocator noise in the hot paths,
  and (crucially) avoids reallocation that could leave stale secret copies in
  freed memory.
- **Compact secret key.** The decapsulation key is just the 32-byte `seed_KEM`;
  `(x, y)` and σ are re-derived on demand (§7).
- **Three parameter sets, always compiled.** Generic code is parameterized over
  the `HqcParams` trait; `Hqc128 / Hqc192 / Hqc256` are zero-sized type markers
  carrying the compile-time constants — no runtime dispatch, no feature gating of
  the parameter sets.
- **Correctness oracle.** All of the above is validated byte-for-byte against the
  official NIST KAT vectors for all three parameter sets, plus a step-by-step
  `intermediates_values` trace — see the README's *Running the tests*.
