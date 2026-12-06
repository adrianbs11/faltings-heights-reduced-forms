# Faltings heights of CM elliptic curves and reduced binary quadratic forms

SageMath code for the paper

> Adrian Barquero-Sanchez, *Faltings heights of CM elliptic curves and reduced binary quadratic forms* (2026).

The scripts reproduce every number, table and computed figure in the paper. All the
quantities that the paper states as bounds are computed in interval arithmetic, so the
printed values are certified.

## Requirements and usage

You only need [SageMath](https://www.sagemath.org/); no other package is used. Run the
scripts from this folder with

```
sage -python tables.py          # Tables 1 and 2, and the LaTeX rows of Table 2
sage -python constants.py       # the constants stated in the paper
sage -python survey.py          # all 5000 discriminants -10^4 <= Delta <= -3: statistics,
                                #   checks of Theorems 1.1, 1.2 and Corollary 1.3, Figure 1 data
sage -python crosscheck.py      # heights against the Chowla-Selberg formula, |Delta| <= 2000
```

`survey.py` and `crosscheck.py` take optional arguments (see the top of each file), for
instance `sage -python crosscheck.py 500 200` checks the discriminants with
`|Delta| <= 500` at 200 bits of precision. `survey.py` writes its output to the folder
`output/`. To redraw Figure 1, copy `output/fig_intro.dat` into `figures/` and run
`pdflatex fig_intro.tex` there.

The functions are in `faltings_heights.py` and can also be used interactively:

```
sage: from faltings_heights import *
sage: R = RealIntervalField(200)
sage: height(-163, R)              # certified enclosure of h_F(E_{-163})
sage: bounds(-23, 0, R)            # the interval [T_0 - eps_0, T_0 + eps_0] of Theorem 1.1
sage: reduced_forms(-23)
[(1, 1, 6), (2, -1, 3), (2, 1, 3)]
```

## What is computed, and how

Equation, section and theorem numbers refer to the current version of the paper.

**Normalization.** The Faltings height `h_F` is normalized as in Deligne's Bourbaki
talk (Section 2.1 of the paper), so that `h_F(E) >= h_F(E_{-3}) = -0.7487524855...` for
every elliptic curve.

**Reduced forms.** For a discriminant `Delta < 0` (that is, `Delta = 0, 1 mod 4`), the
function `reduced_forms(Delta)` lists the primitive forms `[a, b, c]` with
`b^2 - 4ac = Delta`, `|b| <= a <= c`, and `b >= 0` whenever `|b| = a` or `a = c`.
Since such forms satisfy `|Delta| >= 3a^2`, it suffices to let `a` run up to
`sqrt(|Delta|/3)` and `b` over the integers of the parity of `Delta` in `(-a, a]`. The
class number `h(Delta)` is the length of this list.

**The bounds of Theorem 1.1.** For `N >= 0`, with `r_a = exp(-pi sqrt|Delta| / a)`,

```
T_N(Delta)   = (1/h) sum_{[a,b,c]} ( pi sqrt|Delta| / (12a) + (1/2) log a - S_N(a,b) )
               - (1/4) log|Delta| - (1/2) log(2 pi),
S_N(a,b)     = sum_{m=1}^{N} log(1 - 2 r_a^m cos(pi m b / a) + r_a^{2m}),
eps_N(Delta) = (2/h) sum_{[a,b,c]} r_a^{N+1} / ((1 - r_a)(1 - r_a^{N+1})),
```

and Theorem 1.1 states that `|h_F(E_Delta) - T_N(Delta)| <= eps_N(Delta) <= eta_N`. The
function `approximations(Delta, Ns, R)` computes `T_N` and `eps_N` for several values of
`N` in a single pass over the reduced forms.

**Interval arithmetic.** All these functions work in `R = RealIntervalField(prec)`.
Each arithmetic operation and each evaluation of `exp`, `log`, `cos` and `sqrt` then
returns an interval that is guaranteed to contain the exact result. Consequently the
computed interval `[T_N - eps_N, T_N + eps_N]` (function `bounds`) contains the exact
one, and therefore, by Theorem 1.1, the height. When these bounds are printed, the lower
endpoint is rounded down and the upper endpoint is rounded up, using exact rational
arithmetic, so the printed bounds remain valid.

**Heights.** The function `height(Delta, R)` returns the interval of Theorem 1.1 for an
`N` so large that `eps_N(Delta) < 2^-(prec+8)` (function `auto_N`). This is the period
formula of Proposition 2.1, truncated after `N` factors of the eta product, together
with a rigorous bound for the omitted factors. The result is therefore a certified
enclosure of `h_F(E_Delta)` whose width is close to the working precision. Heights are
printed rounded to the nearest decimal only when both endpoints of the enclosure round
to the same value; otherwise `round_nearest` raises an error and asks for more precision.

**Independent check.** The function `height_chowla_selberg(Delta, prec)` computes the
height without the eta function. For a fundamental discriminant `D`, the
Chowla-Selberg formula (1.1) combined with Lerch's formula for `L'(1, chi_D)` gives

```
h_F(E_D) = (1/4) log|D| - (w / (4 h(D))) sum_{a=1}^{|D|-1} chi_D(a) log Gamma(a/|D|),
```

where `chi_D` is the Kronecker symbol and `w` is the number of roots of unity in
`Q(sqrt D)`. For `Delta = D f^2` the correction (1.2) of Nakkajima and Taguchi is
added. This is computed in floating point (`RealField(prec)`), and `crosscheck.py`
compares it with the certified enclosure from the reduced forms.

## Files

| File | Contents |
| --- | --- |
| `faltings_heights.py` | reduced forms, `T_N`, `eps_N`, `eta_N`, certified heights, the Chowla-Selberg check, rounding |
| `tables.py` | Tables 1 and 2 of the paper |
| `constants.py` | `r_0`, `eta_N`, `C_N`, the constants of Corollaries 1.3 and 1.4 and of Lemma 3.2 |
| `survey.py` | all discriminants with `|Delta| <= 10^4`: statistics, checks, data of Figure 1 |
| `crosscheck.py` | comparison with the Chowla-Selberg formula |
| `figures/fig_intro.tex` | the LaTeX source of Figure 1 |

## License

MIT; see `LICENSE`.
