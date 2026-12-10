# Bilateral Access Control System (MoniPoly & PS Signature)

This repository contains the official C++ implementation and experimental benchmark for the paper:
**"A Secure Bilateral Access Control System with Fine-grained Policy and Constant-size Proof"**.

It provides a three-scheme comparison:
- **Scheme A (Main)**: MoniPoly (`system_mine/`, `--commit=moni`)
- **Scheme B (Ablation)**: Pedersen commitment (`system_mine/`, `--commit=ped`)
- **Scheme C (Baseline)**: CRO-ABME (`system_compare/cro-abme-bn254/`), a C++/MIRACL port based on Huang & Si (IEEE IoT-J 2024).

## 1. Dependencies
- Linux x86_64, `g++` (C++17), `make`
- **MIRACL**: Not distributed here due to AGPLv3. Download from [MIRACL GitHub](https://github.com/miracl/MIRACL), extract it as `./MIRACL-master/`, and run `./build_miracl.sh`.

## 2. Build & Quick Start
```bash
# 0) Build MIRACL
./build_miracl.sh

# 1) Interactive Mode (Scheme A / B)
make -C system_mine
./system_mine/main --commit=moni
./system_mine/main --commit=ped

# 2) Non-interactive Benchmark (Scheme A / B)
./system_mine/main --bench --commit=moni --attrs 10 --reps 5
./system_mine/main --bench --commit=ped  --attrs 10 --reps 5

# 3) Clean-build check and the official-primitive guard
make -C system_mine clean && make -C system_mine   # 7 translation units, -Wall, zero warnings
make -C system_mine check-official                 # G4 guard (G4-3 is skipped when MIRACL sources are absent)

# 4) Scheme C (Baseline)
make -C system_compare/cro-abme-bn254
./system_compare/cro-abme-bn254/cro-abme-bn254 --attrs 10 --reps 5
```

The `--bench` driver reports last, mean, and median values per stage.
When reporting results, state which statistic is used and fix `BA_SEED`.
For reproducibility, also record the MIRACL commit or tag used for the build.

## 3. Scheme A at a Glance (constant in `n`; the presentation part is constant-size)

> Size convention: everything below is **constant in the attribute count `n`**. The attribute-side proof
> π_M grows with the policy — the clause count and each clause's threshold — not with `n`.

### Issuance — the only online step, once per session, **blind** and **policy-free**
- Attribute set `A = {a_1..a_n}`; the session opening `o ∉ A` is sampled on the prover side (a
  self-check: the issuer no longer sees it — see the honest-prover note below). Issuance never receives
  the policy `P` and builds no π_M, so the same session can later be presented against any policy — the
  paper's stage split, with the `o ∉ policy sets` guard enforced by Prove (the stage that knows `P`).
- `f(x′) = ∏(x′ + a_i)·(x′ + o)` and `f♯(x′) = x′·f(x′)`: the extra factor `x′` is a **dummy root**
  (`0` is never an attribute, so it can never satisfy a clause) that keeps the PS message keys at
  `x′^1 … x′^{n+2}`. The plaintext encodings of the clause sets deliberately do not carry it.
- The commitment consists of one G1 element and one G2 element; no per-attribute
  commitments are used:
  `C = g1^{f♯(x′)}` (over the KZG SRS; also `MoniProof.commitment`) and `C̃ = g2^{f♯(x′)}`.
- Published key view: `Y2[j] = Ỹ_j` for `j = 0 … n+2` (the SRS holds `maxAttrs+3` entries, so `Y2` has
  `n+3` elements). `Y2[0] = Ỹ_0 = g2` is published for completeness and is never used as a message key;
  the PS messages stay 1-based (`f♯_j` ↔ `x′^j` ↔ `Y2[j]`, `j = 1 … n+2`).
- **Blind coefficient signing**: the user sends only `C' = C·g1^t` (`t ← Zq*`); the issuer answers
  `σ₁ = g1^u`, `σ₂' = σ₁^x·(C')^u`; the user unblinds `σ₂ = σ₂'·σ₁^{−t}`, which is a PS credential on the
  `n+2` messages `f♯_1 … f♯_{n+2}`. At the protocol level, the issuer learns
  neither `A` nor `o` and cannot link two issuance requests because `C'` is
  uniformly blinded; external identifiers are out of scope. Only issuance is `O(n)`.

### Presentation — offline, π_M is built here (`O(n)` once), credential part `O(1)`
- `MoniProof` (π_M): `C` plus the two **hidden-witness predicates** of MoniPoly, one per policy clause —
  an Intersection clause proves `|A ∩ set| ≥ l` as *ANY* (the witness set `I` is never transmitted), a
  Difference clause proves `|set \ A| ≥ l̄` as *NANY* (neither `D` nor the remainder `ϱ` is transmitted).
  Size depends on the clause thresholds, not on `n`. π_M is **re-randomised on every presentation**
  (fresh witness randomiser `r`, fresh Σ commitments), so the same `(A, o, P)` never reproduces the same
  bytes: this is what keeps a clause unlinkable across presentations.
- `MoniPresentation` (**288 B**): `σ′ = PSRandomize(σ) = (σ₁′, σ₂′)`, the single G2 element `C̃`, and one
  Fiat–Shamir challenge `c = H("BA-PRES-v10", P, C, C̃, σ₁′, σ₂′, π_M)`.
  `P` is absorbed explicitly by `hashPolicy` — clause count, then per clause `(type, threshold, |set|,
  set…)`, i.e. the *statement only*: no witness, no commitment — so prover and
  verifier re-derive it identically from their own `Policy`, and `c` binds the policy on its own rathe
  than only through π_M. A presentation is therefore **policy-bound**: a different `required` changes `c`
  and is rejected at check 3. Check 5 still runs (it compares the clause structure of π_M with
  `required` field by field) as defence in depth. The Σ responses (`{ι̂_j}_{j=0..l}` for ANY,
  `{δ̂_{i,0}, δ̂_{i,1}}` for NANY) live inside π_M and are driven by a second, inner challenge
  `e = H("BA-MP-v1", first-move values)`. No proof of possession, no presentation context.

### Verification — five checks, O(1) in `n`
1. consistency `e(C, g2) == e(g1, C̃)`, i.e. `C̃ = g2^{log_{g1} C}` — ties the commitment that every
   clause proof talks about to the coefficient vector the credential authenticates,
2. credential equation `e(X̃ + C̃, σ₁′) == e(g2, σ₂′)`,
3. the challenge `c` re-derived over the transcript,
4. the two hidden-witness predicates on `C` (ANY: `e(W·W′, Y₂⁻¹·∏Ỹ^{ι̂}) = e(g₂, (C·commit(A′))^e)`;
   NANY: chain + coprimality + `e(D_l̄, W·W′) = e(g₂, C·commit(A′)·R⁻¹)`),
5. public structure of the clause proofs matches the required policy.

Total: `4 + 2·#clauses` pairing terms in `2 + #clauses` multi-pairing calls (6 / 3 for a single clause,
10 / 5 for the 3-clause policy below) — independent of `n`.

### Measured cost (3-clause AND policy: intersection |set|=2 t=1, difference |set|=2 t=1, intersection |set|=1 t=1)

| `n` | ③ issuance (online, once, per side) | ④ presentation (per side) | ⑤ verification (per side) | π (per side) |
|----:|:-----------------------------------:|:-------------------------:|:-------------------------:|:------------:|
| 4   | n+8 = 12 G1, n+2 = 6 G2, 2 pairings | 3n+12 = 24 G1, 8 G2, 2 pairings | 10 pairings, 10 G1, 7 G2 | 1744 B |
| 8   | n+8 = 16 G1, n+2 = 10 G2, 2 pairings | 3n+12 = 36 G1, 8 G2, 2 pairings | 10 pairings, 10 G1, 7 G2 | 1744 B |
| 16  | n+8 = 24 G1, n+2 = 18 G2, 2 pairings | 3n+12 = 60 G1, 8 G2, 2 pairings | 10 pairings, 10 G1, 7 G2 | 1744 B |
| 32  | n+8 = 40 G1, n+2 = 34 G2, 2 pairings | 3n+12 = 108 G1, 8 G2, 2 pairings | 10 pairings, 10 G1, 7 G2 | 1744 B |

The 2 pairings in ③ and in ④ are the two blind round-trip self-checks
(`e(X̃ + C̃, σ₁) == e(g2, σ₂)` before and after unblinding, `MONI_SOK_NO_SELFCHECK` removes them).
③ = `n+3` G1 for `C` + 1 blinding + 1 unblinding + 3 for the blind PS round trip, and `n+2` G2 for `C̃` —
it touches no clause. ④ = 2 G1 for `PSRandomize` + `3n+4` G1 of per-clause witness work + 6 G1 of
hidden-witness quotients for this policy (`W′` per clause, plus `R`, `D_i`, `W_i`, `R_i`), and 8 G2 fo
the Σ commitments (two `Y₂`, one `D_l̄`, one `Y_i` — two multiplications each). The clause work is
*conserved*: `issueG1 + proveG1 = 4n+20`, i.e. the total prover work only moved from ③ (online) to ④
(offline), plus the hidden-witness material.

π = 288 B presentation (`2·G1` σ′ + `G2` `C̃` + `Zq` `c`) + 1456 B attribute side for the policy above:

- Intersection clause: `W`, `W′` (2·G1) + `Y₂` (G2) + `{ι̂_j}` ((l+1)·Zq) + the public set;
- Difference clause: `W`, `W′`, `R` (3·G1) + `D_1..D_{l̄-1}` ((l̄−1)·G1) + `D_l̄` (G2) +
  `{W_i}`, `{R_i}` (2l̄·G1) + `{Y_i}` (l̄·G2) + `{δ̂}` (2l̄·Zq) + the public set.

Therefore π is constant in `n`, and grows only with the clause count, the thresholds and |A′|.
Reproduce with `./system_mine/main --bench --commit=moni --attrs N --reps 5`.

### Trust boundary and limitations (please read before citing)
- **Honest-prover assumption at issuance**: the issuer signs the single point `C'` without a
  well-formedness proof, so a malicious user can obtain a credential on an arbitrary point. Since `o` is
  sampled on the prover side and the issuer never sees `P`, the "`−o` aligned with a policy value"
  forgery is rejected only by the prover-side checks (`MoniIssuerSampleOpening` keeps `o ∉ A`; the
  `o ∉ policy sets` test lives in `ProveSetRelation`, i.e. at presentation), not by the issuer.
- **What the issuer learns**: nothing but `C' = C·g1^t`, which is uniformly blinded ⇒ attribute-hiding
  and unlinkable issuance requests.
- **What the verifier learns (leakage-relative ZK)**: the proof is *leakage-relative* zero-knowledge and
  the leakage is exactly `Leak(A, P) = (P, Sat(A, P))` — the policy statement and its outcome. **Neithe
  witness set is transmitted**: an Intersection clause hides `I` (MoniPoly ANY: only the blinded encoding
  `{ι_j} = r·Enc(I)` and the response `ι̂_j = ι̃_j + e·r·i_j` appear), and a Difference clause hides `D`
  and the remainder `ϱ` (MoniPoly NANY). The verifier never learns `A`, `o`, `f♯`, `ϱ` or the original
  `σ`; it receives only a re-randomized `σ′`. π is constant in `n` and grows only with the clause count
  and the thresholds.
- **Known open issues in this build**: (i) the Difference identity does not force `f_D | F_{A′}`, so a
  Difference clause is not yet a *sound* statement about `A′`; (ii) `R = a0^{ϱ(x′)}` is a deterministic
  function of `(A, clause)`, so Difference clauses are linkable across presentations of the same user,
  while the Intersection side is fully re-randomised. Both are being addressed before submission.
- **The credential is an attribute-only bearer credential**: no `pk_U`, no proof of possession, no
  `sid`/nonce/ciphertext, and no `role` / `epoch` / `label` binding — a presentation is transferable.
  Every presentation of one session is linkable through `C` and `C̃` (only `σ` is re-randomised); a
  fresh `o` per session keeps sessions unlinkable.
- The credential proves that the *policy relation holds for `C`*; it does **not** prove that `A` is a
  set of genuinely held attributes.
- No per-proof state and no freshness window are kept: a captured presentation stays valid; bind a
  session / transport token if strict single use is required.
- Clauses compose with logical **AND** only.

## License & Acknowledgements

- Core code is licensed under the MIT License (see LICENSE file).
- Scheme C (`system_compare/cro-abme-bn254/`) is a C++/MIRACL port based on the algorithm by Huang & Si (IEEE IoT-J 2024, DOI: 10.1109/JIOT.2024.3513326). The original Python implementation is not redistributed. This is an independent reimplementation of the published algorithm, not a redistribution of the original code.
- MIRACL is a third-party library (AGPLv3) and is not included in this repository.
