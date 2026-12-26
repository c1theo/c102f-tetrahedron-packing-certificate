# Proof of $C_{102f} \le 367393107/1000000000$ via Self-Balanced Scale Cohn-Elkies Certification

**Author:** Theo Coleman (BespokeWorks AI Ltd)
**Date:** 26 December 2026
**Target Constant:** $C_{102f} = \delta_T(T)$ (translative packing density of regular tetrahedra in $\mathbb{R}^3$)

---

## 1. Theorem Statement

Let $T \subset \mathbb{R}^3$ be the solid regular tetrahedron

$$
T := \operatorname{conv}\bigl\{(1, 1, 1),\ (1, -1, -1),\ (-1, 1, -1),\ (-1, -1, 1)\bigr\},
$$

which has edge length $2\sqrt{2}$ and volume $\operatorname{vol}(T) = 8/3$. Its difference body $T - T$ is the regular cuboctahedron of side length $2\sqrt{2}$,

$$
T - T = \bigl\{x \in \mathbb{R}^3 : |x_1| \le 2,\ |x_2| \le 2,\ |x_3| \le 2,\ |x_1| + |x_2| + |x_3| \le 4\bigr\},
$$

with $\operatorname{vol}(T - T) = 20\,\operatorname{vol}(T) = 160/3$.

**Theorem 1 (Translative Packing Upper Bound).** For every arbitrary (unrestricted, possibly non-periodic) translative packing $X + T$ in $\mathbb{R}^3$ whose open translates $x + \operatorname{int}(T)$ ($x \in X$) are pairwise disjoint,

$$
C_{102f} = \delta_T(T) \le \frac{367393107}{1000000000} = 0.367393107.
$$

**Corollary 2 (Regular Cuboctahedron Translative Packing).** Because non-overlapping translates of $T$ correspond bijectively to non-overlapping translates of $K_{\mathrm{co}} = \frac{1}{2}(T - T)$ with $\operatorname{vol}(K_{\mathrm{co}}) = \frac{5}{2}\operatorname{vol}(T)$,

$$
\delta_T(K_{\mathrm{co}}) = \frac{5}{2} C_{102f} \le \frac{367393107}{400000000} = 0.9184827675,
$$

breaking the $0.9185$ barrier and lying within $0.0001154206$ of the optimal lattice density $45/49 = 0.9183673469\ldots$.

Relative to the Groemer-Hoylman lattice lower bound $18/49 = 0.3673469387755\ldots$ (conjectured exact by Talata and Zong), this bound:

- Improves the prior degree-34 ($D = 17$, scale $s = 1$) unrefereed record `[Tir2026-102f]` ($367419733/10^9 = 0.367419733$) by $-26626/10^9 = -2.6626 \times 10^{-5}$, closing $36.58\%$ of the remaining gap to $18/49$ while using a **lower polynomial degree** ($30$, $D = 15$, $342$ Gram rows vs $477$) and a **single zero-split leaf** on Chart 2.
- Improves the Palomar-verified Lean 4 degree-30 ($D = 15$, scale $s = 1$) record `[Hou2026-102f]` ($367565074/10^9 = 0.367565074$) by $-171967/10^9 = -1.71967 \times 10^{-4}$, closing $78.84\%$ of its gap to $18/49$ ($4.7\times$ closer at the exact same degree $30$).

---

## 2. Cohn-Elkies Linear Programming Framework and Self-Balanced Rational-Square Scale

By the Cohn-Elkies theorem (Cohn and Elkies 2003; Dostert, Guzman, de Oliveira Filho, and Vallentin 2017; formalized for arbitrary unrestricted translative packings in `[Hou2026-102f]`), if a Schwartz function $f : \mathbb{R}^3 \to \mathbb{R}$ with Fourier transform $\hat{f}(\xi) = \int_{\mathbb{R}^3} f(x) e^{-2\pi i \langle x, \xi \rangle}\,dx$ satisfies:

1. $f(0) > 0$ and $\hat{f}(0) > 0$,
2. $\hat{f}(\xi) \ge 0$ for all $\xi \in \mathbb{R}^3$,
3. $f(x) \le 0$ for all $x \in \mathbb{R}^3 \setminus \operatorname{int}(T - T)$,

then every translative packing of $T$ in $\mathbb{R}^3$ has upper density at most

$$
C_{102f} \le \operatorname{vol}(T)\,\frac{f(0)}{\hat{f}(0)} = \frac{8}{3}\,\frac{f(0)}{\hat{f}(0)}.
$$

### 2.1 Self-Balanced Rational-Square Scale $\alpha = (8/9)^2 = 64/81$

Consider the $B_3$-invariant polynomial-Gaussian family at scale $\alpha > 0$ and odd half-degree $D = 15$ (degree $2D = 30$):

$$
f(x) = P(\sqrt{2\alpha}\,x)\,e^{-\alpha \|x\|^2},
\qquad
\hat{f}(\xi) = \left(\frac{\pi}{\alpha}\right)^{3/2} Q\!\left(\sqrt{\frac{2}{\alpha}}\,\pi \xi\right) e^{-\pi^2 \|\xi\|^2 / \alpha}.
$$

In the physicists' Hermite basis $H_n$ (scaled by an exact integer $\beta = 6$ via $\psi_n(z) = \beta^{-n} H_n(z)$ for conditioning), the 1D Fourier eigenrelation

$$
\int_{-\infty}^{\infty} H_n(\sqrt{2\alpha}\,x)\,e^{-\alpha x^2} e^{-2\pi i x \xi}\,dx
= (-i)^n \sqrt{\frac{\pi}{\alpha}}\, H_n\!\left(\sqrt{\frac{2}{\alpha}}\,\pi \xi\right) e^{-\pi^2 \xi^2 / \alpha}
$$

maps every even-index 3D Hermite term $\psi_{2u}(\sqrt{2\alpha}\,x_1)\psi_{2v}(\sqrt{2\alpha}\,x_2)\psi_{2w}(\sqrt{2\alpha}\,x_3)$ to $(-1)^{u+v+w}$ times the corresponding Fourier-side Hermite term. Consequently:

- $Q(v)$ is a $B_3$-invariant sum of squares of degree-$D$ polynomials in $v = \sqrt{2/\alpha}\,\pi\xi$, guaranteeing $\hat{f}(\xi) \ge 0$ everywhere on $\mathbb{R}^3$.
- Because the top homogeneous degree-$2D$ part satisfies $P_{2D}(x) = (-1)^D Q_{2D}(x)$, choosing **odd** $D = 15$ forces $P_{2D}(x) = -Q_{2D}(x) < 0$ for all $x \ne 0$, creating a strict negative barrier at infinity.
- At the Groemer-Hoylman lattice $\Lambda_{\mathrm{GH}}$ (minimum primal vector squared norm $\|x_{\min}\|^2 = 38/9 \approx 4.222$, dual minimum squared norm $\|\xi_{\min}\|^2 \approx 0.266$), the standard choice $\alpha = 1$ puts primal and dual Gaussian exponents out of balance ($\alpha \|x_{\min}\|^2 \approx 4.22$ vs $\pi^2 \|\xi_{\min}\|^2 / \alpha \approx 2.63$). Choosing the **rational square**

$$
\alpha = \left(\frac{a}{b}\right)^2 = \left(\frac{8}{9}\right)^2 = \frac{64}{81}
$$

balances both exponents simultaneously ($\alpha \|x_{\min}\|^2 \approx 3.336$ and $\pi^2 \|\xi_{\min}\|^2 / \alpha \approx 3.33$) while keeping $\alpha^{3/2} = (a/b)^3 = (8/9)^3 \in \mathbb{Q}$ and every coefficient of $P(\sqrt{2\alpha}\,x) \in \mathbb{Q}[x_1^2, x_2^2, x_3^2]$ **strictly rational with zero square roots**.

The Cohn-Elkies density bound simplifies to the exact rational-times-$\pi^{-3/2}$ expression

$$
C_{102f} \le \frac{8}{3}\,\left(\frac{a}{b}\right)^3 \frac{P(0)}{Q(0)\,\pi^{3/2}}
= \frac{8}{3}\cdot\frac{512}{729}\cdot\frac{P(0)}{Q(0)\,\pi^{3/2}}.
$$

Squaring both positive sides with a rigorous rational lower bound $0 < \pi_{\mathrm{lo}} < \pi$ gives the purely integer inequality verified by both checkers:

$$
\bigl(8\,a^3\,P_0\,T_{\mathrm{den}}\bigr)^2 < \bigl(3\,b^3\,Q_0\,T_{\mathrm{num}}\bigr)^2\,\pi_{\mathrm{lo}}^3.
$$

---

## 3. Exact $B_3$-Invariant SOS Reduction (10 Integer-Basis Blocks)

Because $T - T$ is invariant under the hyperoctahedral group $B_3 = (\mathbb{Z}/2\mathbb{Z})^3 \rtimes S_3$ of order $48$, the space of degree-$\le D$ ($D = 15$) polynomials splits orthogonally under the sign subgroup $(\mathbb{Z}/2\mathbb{Z})^3$ and the permutation subgroup $S_3$ into $10$ irreducible symmetry blocks (for $D = 15$, total dimension $342$ rows):

| Block ID | Name | Dimension $m_r$ | Parity $(p_1, p_2, p_3)$ | $S_3$ Irrep |
| :--- | :--- | :---: | :--- | :--- |
| 0 | `EEE_triv` | 20 | even, even, even | trivial |
| 1 | `EEE_sign` | 5 | even, even, even | alternating |
| 2 | `EEE_std` | 23 | even, even, even | 2D standard (1 component) |
| 3 | `OOO_triv` | 15 | odd, odd, odd | trivial |
| 4 | `OOO_sign` | 4 | odd, odd, odd | alternating |
| 5 | `OOO_std` | 19 | odd, odd, odd | 2D standard (1 component) |
| 6 | `EOO_sym` | 65 | even, odd, odd | symmetric in $(2,3)$ |
| 7 | `EOO_anti` | 55 | even, odd, odd | antisymmetric in $(2,3)$ |
| 8 | `OEE_sym` | 73 | odd, even, even | symmetric in $(2,3)$ |
| 9 | `OEE_anti` | 63 | odd, even, even | antisymmetric in $(2,3)$ |

Every basis element $d_{r, i}(v)$ has exact small integer coefficients in $\{\pm 1, \pm 2\}$ (absorbing the $B_3$ normalization factors into the scaled Gram matrices $W_r$), so

$$
Q(v) = \frac{1}{6 S_G} \sum_{\sigma \in S_3} \sum_{r=0}^{9} d_r(\sigma v)^\top W_r\, d_r(\sigma v),
\qquad S_G = 10^{11}.
$$

Each symmetric integer matrix $W_r \in \mathbb{Z}^{m_r \times m_r}$ is proved strictly positive definite ($W_r \succ 0$) by two completely independent exact integer methods:

- **Verifier V1 (`verify_c102f_v1.py`):** Exact integer scaled Cholesky residual diagonal dominance: given $R_r$ lower-triangular integer witness with $S_C = 10^6$, define $E_r = S_C^2 W_r - R_r R_r^\top$ and verify $E_{ii} > \sum_{j \ne i} |E_{ij}|$ for all $i$. By Gershgorin's circle theorem, $E_r \succ 0$, hence $S_C^2 W_r = R_r R_r^\top + E_r \succ 0$. (Certified global minimum diagonal-dominance margin across all 342 rows: `421,920,355,530,177 > 0`.)
- **Verifier V2 (`verify_c102f_v2.py`):** Completely ignores `R_lower` and runs exact fraction-free symmetric Bareiss elimination directly on $W_r$, certifying that every exact leading principal minor $\Delta_1, \ldots, \Delta_{m_r}$ is strictly positive (Sylvester's criterion).

---

## 4. Two-Chart Exhaustive Negativity Proof on $\mathbb{R}^3 \setminus \operatorname{int}(T - T)$

By $B_3$ symmetry, it suffices to prove $P(\sqrt{2\alpha}\,x) < 0$ on the fundamental cone

$$
\Omega = \bigl\{(x_1, x_2, x_3) \in \mathbb{R}^3 : x_1 \ge x_2 \ge x_3 \ge 0,\ \text{and } x_1 \ge 2 \text{ or } x_1 + x_2 + x_3 \ge 4\bigr\}.
$$

We partition $\Omega = \Omega_1 \cup \Omega_2$ into two exact algebraic charts:

### 4.1 Chart 1: Unbounded Exterior $\Omega_1 = \{x_1 \ge 2,\ x_1 \ge x_2 \ge x_3 \ge 0\}$

With $z_i = x_i^2$, substitute the exact rational compactification

$$
u = 1 - \frac{4}{z_1} \in [0, 1],
\qquad
v = \frac{z_2}{z_1} \in [0, 1],
\qquad
w = \frac{z_3}{z_2} \in [0, 1],
$$

so $z_1 = \frac{4}{1 - u}$, $z_2 = \frac{4v}{1 - u}$, $z_3 = \frac{4vw}{1 - u}$, and multiplying $P_Z(z_1, z_2, z_3)$ by $(1 - u)^D > 0$ (for $u \in [0, 1)$) produces the exact integer polynomial

$$
F_1(u, v, w) = (1 - u)^D P_Z\!\left(\frac{4}{1 - u}, \frac{4v}{1 - u}, \frac{4vw}{1 - u}\right)
= \sum_{i+j+k \le D} C_{ijk}\, 4^{i+j+k}\, (1 - u)^{D - i - j - k}\, v^{j+k}\, w^k
$$

of coordinatewise degree $(D, D, D) = (15, 15, 15)$ on $[0, 1]^3$. Because the tensor-product Bernstein polynomials $B_{p,D}(u) B_{q,D}(v) B_{r,D}(w)$ are nonnegative and sum to $1$ on every dyadic subbox, strictly negative Bernstein coefficients on all leaves of a complete dyadic partition of $[0, 1]^3$ prove $F_1(u, v, w) < 0$ everywhere on $[0, 1]^3$, hence $P_Z(z_1, z_2, z_3) < 0$ for all $x \in \Omega_1$.

- **Certificate:** `2,344` leaves (`max depth 24`).
- **V1:** Exact midpoint de Casteljau tree traversal from the root tensor Bernstein array.
- **V2:** Zero de Casteljau; parses explicit dyadic boxes, verifies exact integer volume conservation $\sum \operatorname{vol}(B) = 1$, and directly transforms `F1_mono` into each leaf's local Bernstein basis via exact integer affine-to-Bernstein matrices.

### 4.2 Chart 2: Bounded Polytope $\Omega_2 = \{2 \ge x_1 \ge x_2 \ge x_3 \ge 0,\ x_1 + x_2 + x_3 \ge 4\}$

$\Omega_2$ is the exact 3-simplex with the four vertices

$$
V_0 = (2, 2, 2),\qquad V_1 = (2, 2, 0),\qquad V_2 = (2, 1, 1),\qquad V_3 = \left(\tfrac{4}{3}, \tfrac{4}{3}, \tfrac{4}{3}\right).
$$

Parametrizing $x = \sum_{m=0}^3 \lambda_m V_m$ with $\lambda \in \Delta_3$ ($\lambda_m \ge 0$, $\sum \lambda_m = 1$) and clearing the denominator $3$ via $3 x_j = L_j(\lambda)$ and $S(\lambda) = \lambda_0 + \lambda_1 + \lambda_2 + \lambda_3$ yields the homogeneous degree-$2D$ ($= 30$) polynomial

$$
F_2(\lambda) = 9^D P_Z(x_1^2, x_2^2, x_3^2)
= \sum_{i+j+k \le D} C_{ijk}\, L_1(\lambda)^{2i}\, L_2(\lambda)^{2j}\, L_3(\lambda)^{2k}\, \bigl(9 S(\lambda)^2\bigr)^{D - i - j - k}.
$$

Every multinomial coefficient $a_{i_0, i_1, i_2, i_3}$ of $F_2(\lambda)$ has the exact same sign as the corresponding simplicial Bernstein coefficient $B_{i_0, i_1, i_2, i_3} = \frac{i_0! i_1! i_2! i_3!}{(2D)!} a_{i_0, i_1, i_2, i_3}$.

- **Certificate:** **1 single zero-split leaf** (`chart2_tree = [-1]`). All $\binom{30 + 3}{3} = 5{,}456$ simplicial Bernstein coefficients on the unsplit root simplex $\Omega_2$ are strictly negative.
- **V1:** Nested Horner evaluation in $(Z_1, Z_2, Z_3, S_9)$ with multinomial factorial scaling and edge-bisection de Casteljau walker.
- **V2:** Direct linear-form multiplication $(c_{x_1}, c_{x_2}, c_{x_3}, c_{\mathrm{one}})$ on explicit integer leaf simplices plus exact determinant volume conservation (`det3_abs(3 * V_root) == 36`).

---

## 5. Independent Verification, Cross-Checks, and Controls

| Check | Result | Details |
| :--- | :--- | :--- |
| **AST Audit (`audit_verifiers_ast.py`)** | `PASS` | `V1` (`fractions, itertools, json, math, sys`) and `V2` (`json, math, sys`, `0` `fractions`): `0` floats, `0` `ast.Div`, `0` `assert`, `0` banned calls, `0` shared top-level defs outside `main`, `CR=0`, `0` em/en dashes |
| **Verifier V1 (`python -B -O -I -S`)** | `PASS` | `C_102f <= 367393107/1000000000`, `10/10` PD blocks (`min_DD_margin = 421920355530177`), Chart 1 `2,344` leaves, Chart 2 `1` leaf (`0` splits) |
| **Verifier V2 (`python -B -O -I -S`)** | `PASS` | `C_102f <= 367393107/1000000000`, `10/10` Sylvester-Bareiss PD (ignores `R_lower`), Chart 1 `2,344` direct-shift leaves, Chart 2 `1` direct-simplex leaf |
| **85-Digit `mpmath` Cross-Check** | `PASS` | `10/10` PD (`min_ev = 1.0597851464e-8`), exact bound `0.367393105403101549689564200846` (slack `1.597e-9`), 3D Poisson summation on $2\mathbb{Z}^3$ (`direct SOS f_hat` vs `monomial f`): **`rel_err = 2.385228e-31`**, `6/6` GH kissing/boundary points strictly negative |
| **Hostile Negative Controls** | `22/22 PASS` | Under `python -B -O -I -S`: `#01-#21` rejected by BOTH `V1` and `V2` (incl. `target_num - 2 = 367393105`); `#22` (`R_lower`-only corruption) rejected by `V1` while `V2` independently passes |
| **Positive Control Replay** | `PASS` | Unmodified `[Tir2026-102f]` (`verify_102f.py` SHA-256 `067f16311ec87699c6cf3afd848f3a6b3e981df7a1fc179ec5e7f95df16d6226`, `certificate.json` SHA-256 `22e38eb2c18849aae3498ece1a8e84595251ba6f096f2fcaeacaa655043fa1f9`) replayed under `python -B -O -I -S`: `PASS` in `99.7s` (`0.367419732378 <= 367419733/10^9`, `1,019` Chart 1 leaves, `2` Chart 2 leaves, `15/15` NC) |

---

## References

- [CE2003] H. Cohn and N. Elkies, *New upper bounds on sphere packings I*, Annals of Mathematics **157** (2003), 689-714.
- [DGOV2017] M. Dostert, C. Guzman, F. M. de Oliveira Filho, and F. Vallentin, *New upper bounds for the density of translative packings of three-dimensional convex bodies with tetrahedral symmetry*, Discrete & Computational Geometry **58** (2017), 449-481.
- [Gro1962] H. Groemer, *Uber die dichteste gitterformige Lagerung kongruenter Tetraeder*, Monatshefte fur Mathematik **66** (1962), 12-15.
- [Hou2026-102f] A. Houlberg, *A Formally Verified Upper Bound $\delta_T(T) \le 367565074/1000000000$ for the 3D Translative Packing Density of the Regular Tetrahedron in Lean 4*, Palomar Registry `PALOMAR-2026-12-22-000166 v1` (22 Dec 2026).
- [Hoy1970] D. J. Hoylman, *The densest lattice packing of tetrahedra*, Bulletin of the American Mathematical Society **76** (1970), 135-137.
- [Tir2026-102f] N. Tiruviluamala, *Degree 34 zero-float Cohn-Elkies upper bound $C_{102f} \le 367419733/1000000000$ for translative packing of regular tetrahedra* (25 Dec 2026).
