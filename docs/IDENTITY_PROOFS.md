# Rigorous proofs of the 27 fundamental relations on Γ₀(12)

**Result.** All 27 relations

  U₃(X · u · yᵐ · tᵏ) = v · y^(3m+a) · P_{op,m,k}(t),  op ∈ {A, B, A′}, m ∈ {0,1,2}, k ∈ {−1,0,1},

are **proven**. Here (X, u, v, a) = (A, p₁, p₀, 8), (B, p₀, p₁, 0), (A′, p₁, p₁, 7), and P_{op,m,k} is the Laurent polynomial returned by `machine.base_relation(op, m, k)`.

- The proof is a valence-formula (Sturm-type) argument on X₀(12).
- The largest bound needed is **B = 12**: twelve q-coefficients past the leading one.
- Each identity was checked on at least B+1 coefficients, and in practice on about 300 more.

Script: `verify_identities.py`. Run it as `python3 verify_identities.py [--details] [--no-numeric]`; it takes about 15 s.

- It uses exact integer arithmetic (python-flint).
- Its q-series code is independent of `etalib.py`. The only external input is the coefficient dicts P from `machine.base_relation`.

Notation: η_n = η(nτ), q = e^{2πiτ}. Throughout:

- t = η₁₂⁴η₂²/(η₆²η₄⁴)
- y = η₄³η₃/(η₁₂η₁³)
- p₀ = η₁₂⁴η₃¹²η₂⁸/(η₆⁸η₄¹²η₁⁴)
- p₁ = η₁₂²η₃⁶η₂⁴/(η₆⁴η₄⁶η₁²)
- A = η₉⁹η₄²η₂⁵/(η₃₆²η₁₈⁵η₁⁹)
- B = η₉η₂²/(η₁₈²η₁)
- A′ = A·η₃³/(η₆η₉η₁₈)

---

## 1. Standard facts used

**(F1) Newman's criterion** (Gordon–Hughes–Newman; Ono, *The Web of Modularity*, Thm 1.64). Let f = ∏_{δ|N} η_δ^{r_δ}. Suppose:

- Σ r_δ = 0;
- Σ δ r_δ ≡ 0 (mod 24);
- Σ (N/δ) r_δ ≡ 0 (mod 24);
- ∏ δ^{r_δ} is a rational square.

Then f is a modular function on Γ₀(N) with trivial character. It is holomorphic and non-vanishing on ℍ.

**(F2) Ligozat's formula** (Ligozat 1975; Ono, Thm 1.65). For c/d with d | N and gcd(c, d) = 1, the order of such an f at the cusp c/d, in the local uniformizer q^{1/w}, is

  ord_{c/d}(f) = (N/24) Σ_δ gcd(d,δ)² r_δ / (gcd(d, N/d) · d · δ).

The width is w = N/gcd(d², N). The order depends only on d.

**(F3) Valence formula.** Let g ≢ 0 be a modular function on Γ₀(N) that is meromorphic at the cusps. Then

  Σ_{z ∈ Γ₀(N)\ℍ} ord_z(g)/e_z + Σ_{cusps s} ord_s(g) = 0,

with ord_s taken in local uniformizers. If g is holomorphic on ℍ, this gives **Σ_s ord_s(g) ≤ 0**.

Γ₀(12) contains −I, so all of its cusps are regular. Hence ord_s(g) is an integer.

---

## 2. Lemmas for U₃

Let M_λ = [[1, λ], [0, 3]], so that U₃f(τ) = (1/3) Σ_{λ=0}^{2} f(M_λ τ).

**Lemma 1 (level lowering).** If f is a modular function on Γ₀(36), then U₃f is a modular function on Γ₀(12).

*Proof* (as in Atkin–Lehner, Math. Ann. 185 (1970), Lemma 7).

1. Take γ = [[a,b],[c,d]] ∈ Γ₀(12). Then M_λγ = [[a+λc, b+λd], [3c, 3d]].
2. Since 3 | c, we have ad ≡ 1 (mod 3). So μ :≡ d(b+λd) (mod 3) is a bijection of ℤ/3.
3. With this μ, M_λγ = γ′M_μ, where γ′ = [[a+λc, (b+λd−(a+λc)μ)/3], [3c, d−cμ]].
4. γ′ is an integer matrix of determinant 1 with lower-left entry 3c ≡ 0 (mod 36). So γ′ ∈ Γ₀(36).
5. Hence U₃f|γ = (1/3) Σ_μ f|γ′M_μ = U₃f. ∎

**Lemma 2 (leading exponent of η∘M).** Let M be an integer matrix with first column (p, s) and det M = n > 0, and let f = ∏ η_δ^{r_δ} with Σ r_δ = 0. Then

  f(Mτ) = C · q^{e} · (1 + Σ_{j≥1} b_j q^{j/h}),  with C ≠ 0, h ∈ ℕ, and
  **e = Σ_δ r_δ gcd(δp, s)² / (24 δ n)**.

*Proof.*

1. diag(δ, 1)·M has first column (δp, s) and determinant δn.
2. Hermite reduction writes diag(δ, 1)·M = γ_δ·[[α_δ, β_δ], [0, δn/α_δ]], with γ_δ ∈ SL₂(ℤ) and α_δ = gcd(δp, s).
3. Then η(δMτ) = ε_δ · j(γ_δ, z_δ)^{1/2} · η(z_δ), where z_δ = (α_δτ+β_δ)/(δn/α_δ) and ε_δ is a root of unity.
4. η(z_δ) has leading exponent α_δ²/(24δn).
5. The bottom row of diag(δ,1)·M does not depend on δ. Therefore j(γ_δ, z_δ) = (bottom row of M applied to τ)/(δn/α_δ).
6. The product ∏_δ j(γ_δ, z_δ)^{r_δ/2} is therefore a constant, because Σ r_δ = 0.
7. Leading coefficients multiply, so they cannot cancel. ∎

**Lemma U (orders of U₃f at the cusps of Γ₀(12)).** Let f = ∏ η_δ^{r_δ} satisfy (F1) for N = 36. Let 1/c (c | 12) be a cusp of Γ₀(12) with width w₁₂(c) = 12/gcd(c², 12), and put γ_c = [[1,0],[c,1]]. Then

  ord_{1/c}(U₃f) ≥ ⌈ w₁₂(c) · min_{λ∈{0,1,2}} e_λ(c) ⌉,  where  e_λ(c) = Σ_δ r_δ gcd(δ(1+λc), 3c)² / (72 δ).

*Proof.*

1. U₃f(γ_cτ) = (1/3) Σ_λ f(M_λγ_cτ).
2. M_λγ_c = [[1+λc, λ], [3c, 3]] has first column (1+λc, 3c) and determinant 3.
3. By Lemma 2, the λ-th summand is a series in fractional powers of q with leading exponent e_λ(c). So the sum has q-order ≥ min_λ e_λ(c).
4. By Lemma 1, U₃f(γ_cτ) is a Laurent series in q^{1/w₁₂(c)}. Its order in that uniformizer is w₁₂(c) times its q-order, and it is an integer, which gives the ceiling.
5. The bound does not depend on the choice of γ_c. Replacing γ_c by gγ_cTʲ with g ∈ Γ₀(12) only permutes the summands (proof of Lemma 1) and translates τ. ∎

This is the U_m/eta-quotient cusp bound of Radu's algorithm, specialised to m = 3 and κ = 1. See C.-S. Radu, *An algorithmic approach to Ramanujan's congruences*, Ramanujan J. 20 (2009), and *An algorithmic approach to Ramanujan–Kolberg identities*, J. Symbolic Comput. 68 (2015) 225–253. Paule–Radu use the same idea. I did not check the exact lemma numbers in those papers offline, so the self-contained proof above is the one relied on.

The script computes each e_λ(c) by two routes and asserts that they agree:

- Route 1 is Lemma 2 directly.
- Route 2 is the Hermite form M_λγ_c = γ_λ·[[α, β], [0, 3/α]], then Ligozat's formula for f at the cusp γ_λ(∞) of Γ₀(36), divided by its width and multiplied by α/(3/α).

---

## 3. The Sturm-type criterion

Write the identity as G := U₃(f) − Σ_j c_j · v·y^{3m+a}·t^j = 0, where f = X·u·yᵐ·tᵏ and P = Σ c_j t^j.

- **Modularity.** All 27 f satisfy (F1) on Γ₀(36), and every v·y^e·t^j satisfies (F1) on Γ₀(12); the script asserts this. By Lemma 1, G is a modular function on Γ₀(12), holomorphic on ℍ.
- **Cusp bounds.** For each cusp s, the lower bound is L_s := min( Lemma-U bound for U₃f at s, min_{j ∈ supp P} ord_s(v y^e t^j) ) ≤ ord_s(G). The orders ord_s(v y^e t^j) are exact Ligozat values.
- **Proposition.** Let B := −Σ_{s≠∞} L_s. If the q-expansion of G has no non-zero coefficient at exponents ≤ B, then G ≡ 0.
  *Proof.* Suppose G ≢ 0. By (F3), ord_∞(G) ≤ −Σ_{s≠∞} ord_s(G) ≤ B. The cusp ∞ has width 1 on Γ₀(12), so this contradicts the hypothesis. ∎

Dividing by the unit v·y^e, i.e. working with H = G/(v y^e), gives the same B, because Σ_s ord_s(v y^e) = 0.

---

## 4. Cusp-order tables (Ligozat; local uniformizers)

**Cusps of Γ₀(12)**

| cusp | 1/1 (=0) | 1/2 | 1/3 | 1/4 | 1/6 | 1/12 (=∞) |
|---|---|---|---|---|---|---|
| width | 12 | 3 | 4 | 3 | 1 | 1 |
| t | 0 | 0 | 0 | −1 | 0 | +1 |
| y | −1 | 0 | 0 | +1 | 0 | 0 |
| p₀ | 0 | 0 | +4 | −4 | 0 | 0 |
| p₁ | 0 | 0 | +2 | −2 | 0 | 0 |

t is a Hauptmodul: a simple zero at ∞, a simple pole at 1/4, and finite non-zero values elsewhere (t(0) = 1/3, t(1/3) = −1).

Consequently, for P with exponent range [k_min, k_max]:

- ord_{1/4} P(t) = −k_max exactly;
- ord_∞ P(t) = k_min exactly;
- ord_s P(t) ≥ 0 at the cusps 1/1, 1/2, 1/3 and 1/6.

**Cusps of Γ₀(36)** (12 cusps; "×2" marks two cusps with that denominator)

| | 1/1 | 1/2 | 1/3 ×2 | 1/4 | 1/6 ×2 | 1/9 | 1/12 ×2 | 1/18 | 1/36 |
|---|---|---|---|---|---|---|---|---|---|
| A | −8 | +1 | 0 | +3 | 0 | +8 | 0 | −1 | −3 |
| B | 0 | +1 | 0 | +1 | 0 | 0 | 0 | −1 | −1 |
| A′ | −7 | +1 | +1 | +3 | 0 | +7 | 0 | −2 | −4 |

As a check, each row sums to 0 when weighted by the multiplicities.

**Example of Lemma U**, for f = A·p₁ (op A, m = k = 0):

| cusp 1/c | w₁₂ | (e₀, e₁, e₂) | bound ⌈w·min e⌉ |
|---|---|---|---|
| 1/1 | 12 | (1/6, 1/6, −2/3) | −8 |
| 1/2 | 3 | (0, 1/3, 0) | 0 |
| 1/3 | 4 | (5/6, 5/6, 5/6) | 4 |
| 1/4 | 3 | (0, 0, −1) | −3 |
| 1/6 | 1 | (−1/3, −1/3, −1/3) | 0 |
| ∞ | 1 | (−1, −1, −1) | −1 |

---

## 5. Per-identity bounds

L_s is the lower bound for ord_s(G) at the five cusps s ≠ ∞, and B = −Σ L_s. "checked" is the number of q-coefficients of G verified to be exactly 0, running from its lowest possible exponent up to B + 300.

| op | m | k | exponents of P | L₁ | L_{1/2} | L_{1/3} | L_{1/4} | L_{1/6} | **B** | checked | status |
|---|---|---|---|---|---|---|---|---|---|---|---|
| A | 0 | −1 | −1..5 | −8 | 0 | 4 | −1 | 0 | 5 | 307 | PROVEN |
| A | 0 | 0 | −1..7 | −8 | 0 | 4 | −3 | 0 | 7 | 309 | PROVEN |
| A | 0 | 1 | 0..10 | −8 | 0 | 4 | −6 | 0 | 10 | 311 | PROVEN |
| A | 1 | −1 | −1..8 | −11 | 0 | 4 | −1 | 0 | 8 | 310 | PROVEN |
| A | 1 | 0 | −1..7 | −11 | 0 | 4 | 0 | 0 | 7 | 309 | PROVEN |
| A | 1 | 1 | 0..10 | −11 | 0 | 4 | −3 | 0 | 10 | 311 | PROVEN |
| A | 2 | −1 | −1..11 | −14 | 0 | 4 | −1 | 0 | 11 | 313 | PROVEN |
| A | 2 | 0 | −1..10 | −14 | 0 | 4 | 0 | 0 | 10 | 312 | PROVEN |
| A | 2 | 1 | 0..10 | −14 | 0 | 4 | 0 | 0 | 10 | 311 | PROVEN |
| B | 0 | −1 | 0..6 | 0 | 0 | 2 | −8 | 0 | 6 | 307 | PROVEN |
| B | 0 | 0 | 0..9 | 0 | 0 | 2 | −11 | 0 | 9 | 310 | PROVEN |
| B | 0 | 1 | 0..12 | 0 | 0 | 2 | −14 | 0 | 12 | 313 | PROVEN |
| B | 1 | −1 | 0..6 | −3 | 0 | 2 | −5 | 0 | 6 | 307 | PROVEN |
| B | 1 | 0 | 0..9 | −3 | 0 | 2 | −8 | 0 | 9 | 310 | PROVEN |
| B | 1 | 1 | 0..12 | −3 | 0 | 2 | −11 | 0 | 12 | 313 | PROVEN |
| B | 2 | −1 | 0..6 | −6 | 0 | 2 | −2 | 0 | 6 | 307 | PROVEN |
| B | 2 | 0 | 0..9 | −6 | 0 | 2 | −5 | 0 | 9 | 310 | PROVEN |
| B | 2 | 1 | 0..12 | −6 | 0 | 2 | −8 | 0 | 12 | 313 | PROVEN |
| A′ | 0 | −1 | −1..6 | −7 | 0 | 2 | −1 | 0 | 6 | 308 | PROVEN |
| A′ | 0 | 0 | −1..8 | −7 | 0 | 2 | −3 | 0 | 8 | 310 | PROVEN |
| A′ | 0 | 1 | −1..11 | −7 | 0 | 2 | −6 | 0 | 11 | 313 | PROVEN |
| A′ | 1 | −1 | −1..9 | −10 | 0 | 2 | −1 | 0 | 9 | 311 | PROVEN |
| A′ | 1 | 0 | −1..8 | −10 | 0 | 2 | 0 | 0 | 8 | 310 | PROVEN |
| A′ | 1 | 1 | −1..11 | −10 | 0 | 2 | −3 | 0 | 11 | 313 | PROVEN |
| A′ | 2 | −1 | −1..12 | −13 | 0 | 2 | −1 | 0 | 12 | 314 | PROVEN |
| A′ | 2 | 0 | −1..11 | −13 | 0 | 2 | 0 | 0 | 11 | 313 | PROVEN |
| A′ | 2 | 1 | −1..11 | −13 | 0 | 2 | 0 | 0 | 11 | 313 | PROVEN |

In all 27 cases B = k_max, the top exponent of P, so every bound is at most 12. The reason: at each s ≠ ∞ the Lemma-U bound is never weaker than the right-hand side's own order. So L_s = ord_s(v y^e t^{k_max}) at the cusps where that term is the minimum, and B = −Σ_{s≠∞} ord_s(v y^e t^{k_max}) = ord_∞(v y^e t^{k_max}) = k_max. No valence argument for an identity of this shape can give a smaller bound.

`--details` prints, for each identity:

- the eta exponents of f;
- the Lemma-U bounds at all six cusps;
- ord_s(v y^{3m+a});
- the exact order of the right-hand side at 1/4 and at ∞ (exact because ord t ≠ 0 there).

**At both of those cusps, the Lemma-U bound equals the exact order in all 27 cases.** So the lemma is never contradicted, and it is sharp there.

---

## 6. Validation of the machinery

Section 1 of the script's output covers the following.

1. **Known identities proven by the same code.**
   - y(1−3t) = 1, p₀ = (1+t)⁴ and p₁ = (1+t)² (Chen–Yin Group I).
   - U₃(t) = 3t³ − 2t and U₃(1/t) = t (Chen–Yin Lemma 3.2: a₂ = −3U₃(t) and a₁ = 3tU₃(1/t); a₀ = −t is the product formula proved in the paper).
   - L₀ = t⁻¹ + 27 + 3t + 9t² on Γ₀(24), with L₀ = E₁ + 24 + 4E₂ as in Def. 2.3. E₁, the constant 24 and E₂ are re-derived from Baruah–Sarmah's generating function.
   - Chen–Yin (3.2), L₁ = U_A(L₀) = y⁸p₀(36t⁻¹ + … − 3⁸t⁷), which has four U₃-terms.
   - Chen–Yin Lemma 3.4 (the cubic for y_λ) follows from Lemma 3.2 and y = 1/(1−3t). This is checked by exact algebra in sympy. With it, the t- and y-recurrences of Chen–Yin's Lemma 3.5 (and `machine.G_T`, `G_Y`) rest only on proven facts.
2. **False identities are rejected.** Five perturbations of each of the 27 relations give 135 false identities. The perturbations are: top coefficient +1, bottom coefficient +1, middle coefficient +3¹⁰, adding t^{k_max+1}, and adding 3²⁰t^{k_max+1}.
   - Every one gives FAIL: a non-zero coefficient at an exponent ≤ its bound B. A non-zero first coefficient *beyond* B would contradict the valence formula, and the script flags that case as INCONSISTENT.
   - Sharpness: adding t^{k_max+1} raises B by 1, and the first non-zero coefficient lands exactly at q^B. For example, op A with m = k = 0 has B = 8 and the first discrepancy at q⁸. So the bound cannot be lowered.
3. **Independent numerics** with mpmath at 60 digits (not part of the proof).
   - (a) For every δ | 36, every cusp 1/c of Γ₀(12) and every λ, the slope of log|η(δM_λγ_c iY)/η(M_λγ_c iY)| at Y = 400 matches the Lemma-2 exponent to within 6·10⁻⁵⁸. By linearity this validates e_λ(c) for every weight-0 eta quotient of level 36.
   - (b) All 27 identities hold at 6 points of ℍ to a relative error of 2·10⁻⁵⁸, with U₃ evaluated from its definition (1/3)Σ_λ f((τ+λ)/3).

---

## 7. Caveats

- **What is proven.** The proof certifies the P's exactly as `machine.base_relation` returns them. The check is exact integer arithmetic on independently computed q-series, so any wrong coefficient in P would give FAIL.
  - These P's agree with the coefficients the script was given. I did not separately re-type Chen–Yin's printed Appendix (Groups II and III) and compare it coefficient by coefficient. `machine.py` does reproduce their printed examples U_A(p₁t²) and U_B(p₀y³t⁻¹).
- **Citations.** Lemma U is proved in full above. The attribution to Radu (2009/2015) is for context only; I could not check the exact lemma numbers.
- **Other ingredients.** The Γ₀(24) L₀ check and Lemma 3.4 are side validations. The congruence proof itself needs:
  - the 27 relations;
  - Group I;
  - Lemma 3.2 (a₀, a₁, a₂);
  - Lemma 3.4.

  All of these are now proven by `verify_identities.py`. The extension to all m ≥ 0 and k ∈ ℤ is Chen–Yin's recurrence argument (Lemma 3.5 and Lemmas 4.1–4.4), which is not re-proved here.
