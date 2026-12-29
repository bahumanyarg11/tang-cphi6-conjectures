# A short proof of Tang's conjectures on 6-colored generalized Frobenius partitions

Paper: [`tang_analytic.pdf`](tang_analytic.pdf) (7 pages; source [`tang_analytic.tex`](tang_analytic.tex)).

**Main result.** For all α ≥ 1 and n ≥ 0, with λ₂α = (3^(2α+1)+1)/4,

```
cφ₆(3^(2α+2) n + λ_(2α+2))  ≡  21 · cφ₆(3^(2α) n + λ_(2α))      (mod 3^(α+7))
```

Taking n → 3n+1 gives the same congruence for the progressions 3^(2α+1) n + (7·3^(2α)+1)/4. Together with the known congruences cφ₆(9n+7) ≡ 0 (mod 3³) (Hirschhorn) and cφ₆(27n+16) ≡ 0 (mod 3⁵) (Gu–Wang–Xia), this implies all four of Tang's conjectures (1.23)–(1.26) and shows that **all four moduli are best possible**.

The proof works in the localization framework of Chen and Yin. It uses six of their fundamental relations and one table of thirty residues modulo 81. No search or enumeration is involved.

## Check the explicit numbers

```bash
python3 verify_tables.py
```

The script uses pure Python 3 with integer arithmetic only and no packages, and runs in about 5 seconds. It recomputes:

- the identities as q-series;
- the valuation bounds;
- the coefficients of R₁;
- the table, once from the six relations and once independently from the generating function.

It also tests the main theorem and its corollaries against the generating function for α ≤ 3.
