# Proof of three conjectures of Tang on 6-colored generalized Frobenius partitions

Let cφ₆(n) be the number of 6-colored generalized Frobenius partitions of n. Tang conjectured four infinite families of congruences modulo powers of 3 (Contrib. Discrete Math. 20 (2025), (1.23)–(1.26)). Chen and Yin proved (1.23) (J. Number Theory 2026, [arXiv:2504.04983](https://arxiv.org/abs/2504.04983)).

This repository contains a **computer-assisted proof of the remaining three, (1.24)–(1.26), for all α ≥ 1**, and shows that **all three moduli are best possible**:

```
cφ₆(3^(2α+1) n + (7·3^(2α)+1)/4)  ≡ 0                                     (mod 3^(α+4))
cφ₆(3^(2α+2) n + (3^(2α+3)+1)/4)  ≡ 3·cφ₆(3^(2α) n + (3^(2α+1)+1)/4)       (mod 3^(α+4))
cφ₆(3^(2α+3) n + (7·3^(2α+2)+1)/4) ≡ 3·cφ₆(3^(2α+1) n + (7·3^(2α)+1)/4)     (mod 3^(α+6))
```

**Status:** preprint, not yet peer reviewed. Comments and corrections are very welcome.

Paper: [`paper/tang_conjectures.pdf`](paper/tang_conjectures.pdf)

## Short standalone proof

The folder [`analytic-proof/`](analytic-proof/) contains a short (7-page) proof of all four of Tang's conjectures (1.23)–(1.26), with all four moduli best possible. It needs no orbit computation. Everything follows from the single congruence

```
cφ₆(3^(2α+2) n + (3^(2α+3)+1)/4)  ≡  21 · cφ₆(3^(2α) n + (3^(2α+1)+1)/4)      (mod 3^(α+7))
```

together with two known congruences for α = 1. The explicit inputs are checked by a pure-Python script (`analytic-proof/verify_tables.py`, a few seconds).

## Verify it yourself (about 3 minutes, any laptop)

```bash
git clone https://github.com/bahumanyarg11/tang-cphi6-conjectures && cd tang-cphi6-conjectures
./reproduce.sh
```

Requirements: Python ≥ 3.10, `numpy` and `python-flint`. All arithmetic is exact (integers and FLINT), with no floating point anywhere in the proof.

## How the proof works

1. **Twisted operator.** The (1.24) progression is the *middle* residue class inside the Chen–Yin progression 3^(2α)n + λ. A new eta quotient A′ = A·η₃³/(η₆η₉η₁₈) on Γ₀(36) extracts it (Lemma 3.2), using 9 new fundamental relations.
2. **Reformulation.** Each conjecture becomes finitely many 3-adic congruences between the coefficients d_n of Chen–Yin's functions L_{2α} (Lemma 4.1). The key hidden fact is d₁ ≡ 7d₀ and d₂ ≡ 6d₀ (mod 3^(α+4)).
3. **Finite-state reduction.** In lattice coordinates adapted to Chen–Yin's valuation bounds, only 24 coefficients matter modulo 3⁵ (slack lemma). The step map depends on α only through residues that are constant for α ≥ 27 (periodicity lemma).
4. **Certificate.** The resulting orbit is eventually periodic (preperiod 26, period 81). All three congruences, their sharpness and the invariant are verified at every state.

| file | role |
|---|---|
| `orbit_proof.py` | the certificate (step 4); `--sharpen` runs the negative control |
| `verify_identities.py` | rigorous valence-formula proofs of all 27 base identities (bound B ≤ 12); see `docs/IDENTITY_PROOFS.md` |
| `machine.py`, `etalib.py`, `branch.py` | exact q-series of eta quotients, U₃, t-expansions, the recurrences |
| `cphi6.py`, `check.py`, `crosscheck.py`, `repro.py` | independent numerical checks: cφ₆(n) mod 3¹⁴ for n < 4·10⁶; reproduction of Chen–Yin's identities |
| `findA.py`, `gen_appendix.py` | search for the twisting eta quotient; LaTeX of the new relations |

**Assumed results.** Chen–Yin, Lemma 4.8 and Lemma 4.6 (for k ≥ −1), together with their recurrence lemmas 3.5 and 4.1–4.4. Everything else is proved in the paper or verified exactly by the code.

**Controls.**
- Raising any modulus by one power of 3 makes the certificate fail.
- The computed states agree with raw cφ₆ data.
- The congruences hold directly on the data for small α.

## AI assistance

The computations, the certificate program and parts of the argument were developed with the assistance of AI-based tools. The author takes full responsibility for the content. Every claim is checkable by running the code.

## Citation

```
R G Bahumanya, Proof of three conjectures of Tang on 6-colored generalized Frobenius partitions,
preprint (2026), https://github.com/bahumanyarg11/tang-cphi6-conjectures
```

## License

Code: MIT (see `LICENSE`). Paper: CC BY 4.0.
