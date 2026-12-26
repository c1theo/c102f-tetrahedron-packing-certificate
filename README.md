# Certified Upper Bound $C_{102f} \le 367393107/1000000000$ for Translative Packings of Regular Tetrahedra in $\mathbb{R}^3$

**Author:** Theo Coleman (BespokeWorks AI Ltd)
**Date:** 26 December 2026
**License:** MIT

This repository contains an exact integer Cohn-Elkies certificate and **two algorithmically orthogonal, AST-audited, zero-float, zero-`/` (`ast.Div`), zero-`assert` pure Python 3 standard-library verifiers** proving:

$$
C_{102f} = \delta_T(T) \le \frac{367393107}{1000000000} = 0.367393107
$$

for arbitrary (unrestricted, possibly non-periodic) translative packings of regular tetrahedra in $\mathbb{R}^3$, with immediate exact corollary for translative packings of regular cuboctahedra:

$$
\delta_T(K_{\mathrm{co}}) = \frac{5}{2} C_{102f} \le \frac{367393107}{400000000} = 0.9184827675.
$$

## Headline Improvements

| Witness | Degree ($D$) | Gaussian Scale $\alpha$ | Certified Upper Bound | Gap to $18/49$ | Chart 2 Leaves |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Groemer-Hoylman lower bound | - | - | $18/49 \approx 0.367346939$ | $0$ | - |
| `[DGOV2017]` (SDP) | - | $1$ | $0.374568355$ | $+7.221 \times 10^{-3}$ | - |
| `[Hou2026-102f]` (Lean 4 / Palomar) | $30$ ($15$) | $1$ | $0.367565074$ | $+2.181 \times 10^{-4}$ | $1$ |
| `[Tir2026-102f]` (zero-float Python) | $34$ ($17$) | $1$ | $0.367419733$ | $+7.279 \times 10^{-5}$ | $2$ |
| **This work (`[Col2026-102f]`)** | **$30$ ($15$)** | **$(8/9)^2 = 64/81$** | **$0.367393107$** | **$+4.617 \times 10^{-5}$** | **$1$ (zero splits)** |

- **Beats `[Tir2026-102f]` by $-2.6626 \times 10^{-5}$** (closing **$36.58\%$** of the remaining gap to $18/49$) at **lower degree** ($30$ vs $34$, $342$ Gram rows vs $477$, $208\,\text{KB}$ certificate vs $296\,\text{KB}$).
- **Beats Palomar-verified `[Hou2026-102f]` by $-1.71967 \times 10^{-4}$** (closing **$78.84\%$** of its gap to $18/49$, $4.7\times$ closer at the exact same degree $30$) via the primal-dual self-balanced rational-square Gaussian scale $\alpha = (8/9)^2 = 64/81$ and integer Hermite scale $\beta = 6$.
- **Breaks the $0.9185$ barrier** for translative packings of regular cuboctahedra ($\delta_T(K_{\mathrm{co}}) \le 0.9184827675$, vs lattice optimum $45/49 \approx 0.918367347$).

## Algorithmic Orthogonality of `V1` and `V2`

Both verifiers run under isolated no-site optimize mode (`python -B -O -I -S`), use zero third-party packages, contain zero floating-point literals, zero `ast.Div` (`/`) nodes, zero `assert` statements, and zero shared top-level function definitions outside `main`:

| Verification Stage | `verify_c102f_v1.py` (`V1`) | `verify_c102f_v2.py` (`V2`, ZERO `fractions` import) |
| :--- | :--- | :--- |
| Stdlib imports | `fractions, itertools, json, math, sys` | `json, math, sys` only |
| 10-block $B_3$ PD check | Scaled integer Cholesky + residual diagonal dominance using `R_lower` | Fraction-free symmetric Bareiss / Sylvester leading principal minors on raw `W_upper` (**ignores `R_lower`**) |
| $Q(v) \mapsto P(\sqrt{2\alpha}\,x)$ | 1D physicists' Hermite product linearization + exact Hermite eigen-signs | Direct 3D monomial expansion of $Q$ + probabilists' Hermite Fourier transform $v^{2m} \mapsto (-1)^m \mathrm{He}_{2m}(\sqrt{2\alpha}\,x)$ |
| Chart 1 ($x_1 \ge 2$) | Exact midpoint de Casteljau tree traversal from root Bernstein tensor | Explicit dyadic leaf boxes + exact integer volume conservation + direct affine-to-Bernstein shift from `F1_mono` |
| Chart 2 ($\Omega_2$ simplex) | Nested Horner in $(Z_1, Z_2, Z_3, S_9)$ + edge-bisection de Casteljau | Direct linear-form multiplication + exact determinant volume sum (`det3_abs == 36`) |
| $\pi_{\mathrm{lo}} < \pi$ bound | Machin 2-term identity (`Fraction`, 70 terms) | Stormer 4-term identity (pure `int` floor/ceil arithmetic, 85 digits) |

## Quick Reproduction

Requires Python 3.10+ standard library only (no pip installs needed for `V1`, `V2`, `audit_verifiers_ast.py`, or `test_negative_controls.py`; `mpmath` is optional for `crosscheck_mpmath_80.py`):

```bash
# 1. Static AST audit (zero floats, zero ast.Div, zero assert, zero shared defs)
python -B audit_verifiers_ast.py

# 2. Primary independent zero-float verifier (V1)
python -B -O -I -S verify_c102f_v1.py c102f_certificate.json

# 3. Secondary algorithmically orthogonal zero-float verifier (V2, zero fractions)
python -B -O -I -S verify_c102f_v2.py c102f_certificate.json

# 4. 22 hostile negative controls under python -B -O -I -S
python -B test_negative_controls.py c102f_certificate.json

# 5. Optional 85-digit mpmath cross-check (eigenvalues, exact bound, 3D Poisson summation)
python -B crosscheck_mpmath_80.py c102f_certificate.json
```

## Files in This Repository

- `c102f_certificate.json`: Exact integer $D = 15$ (degree 30), $\alpha = (8/9)^2$, $\beta = 6$ Cohn-Elkies certificate (`10` $B_3$ Gram blocks, `2,344` Chart 1 leaves, `1` zero-split Chart 2 leaf).
- `verify_c102f_v1.py`: Primary standalone zero-float pure-stdlib verifier (`V1`).
- `verify_c102f_v2.py`: Secondary algorithmically orthogonal zero-float pure-stdlib verifier (`V2`, zero `fractions`, ignores `R_lower`).
- `audit_verifiers_ast.py`: Static AST, hygiene, and orthogonality auditor for `V1` and `V2`.
- `test_negative_controls.py`: `22`-mutation hostile negative control suite under `python -B -O -I -S`.
- `crosscheck_mpmath_80.py`: Independent 85-digit `mpmath` eigenvalue, exact-bound, 3D Poisson summation (`rel_err = 2.385e-31`), and kissing-point cross-check.
- `PROOF.md`: Self-contained mathematical derivation and verification summary.
- `SHA256SUMS.txt`: Cryptographic SHA-256 manifest of all files.
- `CITATION.cff` and `LICENSE`: Citation metadata and MIT license.
