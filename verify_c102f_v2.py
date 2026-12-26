#!/usr/bin/env python3
"""Verifier V2 (Independent Pure-Integer Orthogonal Checker) for C_102f.

Algorithmically orthogonal to V1 on EVERY mathematical stage (zero fractions import,
zero floats, zero ast.Div (/), zero assert statements; runs under python -B -O -I -S):
  1. Positive definiteness of W_0..W_9: COMPLETELY IGNORES R_lower Cholesky witnesses!
     Runs exact fraction-free symmetric Bareiss elimination directly on raw W_0..W_9
     and verifies every leading principal minor Delta_1, ..., Delta_m > 0 (Sylvester).
  2. Exact Q -> P spatial polynomial reconstruction: ZERO 1D Hermite product
     linearization! Expands every B_3 basis polynomial directly into raw 3D monomials
     via 3-term physicists' Hermite recurrence, multiplies directly in 3D monomial
     space (verifying all odd-power monomials vanish identically), and maps each even
     monomial v^{2m} -> (-1)^m * He_{2m}(sqrt(2*alpha)*x) via the exact probabilists'
     Hermite generating-function Fourier transform identity.
  3. Chart 1 global negativity: ZERO de Casteljau! Extracts explicit dyadic leaf boxes
     from the binary tree, verifies exact integer unit-cube volume sum == 1 and
     disjointness, and on EACH leaf box directly computes the exact shifted integer
     monomial polynomial and exact binomial-to-Bernstein conversion from the root
     polynomial, proving every coefficient < 0.
  4. Chart 2 global negativity: ZERO nested Horner in Z and ZERO de Casteljau!
     Extracts explicit integer leaf simplices from the binary tree, verifies exact
     integer determinant volume sum == root simplex volume (8/3), and on EACH leaf
     simplex directly constructs the homogeneous degree-2D polynomial by linear-form
     multiplication and verifies every barycentric Bernstein coefficient < 0.
  5. Exact Stormer 4-term integer lower bound on pi (ZERO shared series with Machin)
     certifying (8 * a^3 * P0 * T_den * pi_den)^2 * pi_den < (3 * b^3 * Q0 * T_num)^2 * pi_num^3.
"""
import json
import math
import sys


def require_cond(flag, err):
    if not flag:
        raise ValueError(err)


def require_int(x, name):
    if type(x) is not int:
        raise ValueError(f"{name}: expected int, got {type(x).__name__}")
    return x


def generate_b3_raw_blocks(D):
    """Independent construction of the 10 B_3-irrep integer-coefficient basis blocks."""
    def all_distinct_perms(a, b, c):
        raw = ((a, b, c), (a, c, b), (b, a, c), (b, c, a), (c, a, b), (c, b, a))
        seen = []
        for t in raw:
            if t not in seen:
                seen.append(t)
        seen.sort()
        return seen

    def prim_gcd(d):
        nz = {k: v for k, v in d.items() if v != 0}
        g = 0
        for v in nz.values():
            g = math.gcd(g, abs(v))
        if g > 1:
            return {k: v // g for k, v in nz.items()}
        return nz

    def add_scaled(dst, src, mul):
        for k, v in src.items():
            dst[k] = dst.get(k, 0) + mul * v

    def pair23(a, b, c):
        out = {(a, b, c): 1}
        out[(a, c, b)] = out.get((a, c, b), 0) + 1
        return out

    result = []
    for parity in (0, 1):
        triv = []
        for a in range(parity, D + 1, 2):
            for b in range(parity, min(a, D - a) + 1, 2):
                for c in range(parity, min(b, D - a - b) + 1, 2):
                    triv.append({t: 1 for t in all_distinct_perms(a, b, c)})
        result.append(triv)

        sgn = []
        for a in range(parity, D + 1, 2):
            for b in range(parity, min(a - 2, D - a) + 1, 2):
                for c in range(parity, min(b - 2, D - a - b) + 1, 2):
                    sgn.append({
                        (a, b, c): 1, (b, c, a): 1, (c, a, b): 1,
                        (a, c, b): -1, (c, b, a): -1, (b, a, c): -1,
                    })
        result.append(sgn)

        std = []
        for u in range(parity, D + 1, 2):
            for v in range(parity, min(u, D - u) + 1, 2):
                for w in range(parity, min(v, D - u - v) + 1, 2):
                    if u == v and v == w:
                        continue
                    if u > v and v == w:
                        acc = {}
                        add_scaled(acc, pair23(u, v, v), 1)
                        add_scaled(acc, pair23(v, u, v), -1)
                        std.append(prim_gcd(acc))
                    elif u == v and v > w:
                        acc = {}
                        add_scaled(acc, pair23(w, u, u), 1)
                        add_scaled(acc, pair23(u, u, w), -1)
                        std.append(prim_gcd(acc))
                    else:
                        acc1 = {}
                        add_scaled(acc1, pair23(u, v, w), 1)
                        add_scaled(acc1, pair23(v, u, w), -1)
                        std.append(prim_gcd(acc1))
                        acc2 = {}
                        add_scaled(acc2, pair23(u, v, w), 1)
                        add_scaled(acc2, pair23(v, u, w), 1)
                        add_scaled(acc2, pair23(w, u, v), -2)
                        std.append(prim_gcd(acc2))
        result.append(std)

    for p1, p2 in ((1, 0), (0, 1)):
        sym = []
        for a in range(p1, D + 1, 2):
            for b in range(p2, D - a + 1, 2):
                for c in range(p2, min(b, D - a - b) + 1, 2):
                    sym.append({(a, b, c): 1} if b == c else {(a, b, c): 1, (a, c, b): 1})
        result.append(sym)

        asym = []
        for a in range(p1, D + 1, 2):
            for b in range(p2, D - a + 1, 2):
                for c in range(p2, min(b - 2, D - a - b) + 1, 2):
                    asym.append({(a, b, c): 1, (a, c, b): -1})
        result.append(asym)
    return result


def sylvester_bareiss_pd_check(upper_flat, m, blk_id):
    """Proves W > 0 directly via exact fraction-free symmetric Bareiss leading minors (ZERO R witness)."""
    need = (m * (m + 1)) // 2
    require_cond(isinstance(upper_flat, list) and len(upper_flat) == need,
                 f"Block {blk_id}: wrong upper-triangle length")
    W = [[0] * m for _ in range(m)]
    pos = 0
    for i in range(m):
        for j in range(i, m):
            v = require_int(upper_flat[pos], f"W[{blk_id}][{i},{j}]")
            W[i][j] = v
            W[j][i] = v
            pos += 1

    # Fraction-free Bareiss elimination on a copy A: A[k][k] equals exact leading principal minor Delta_{k+1}
    A = [row[:] for row in W]
    prev_piv = 1
    for k in range(m):
        piv = A[k][k]
        require_cond(piv > 0, f"Block {blk_id}: non-positive leading minor Delta_{k + 1} <= 0 (not PD!)")
        row_k = A[k]
        for i in range(k + 1, m):
            aki = row_k[i]
            row_i = A[i]
            for j in range(i, m):
                num = piv * row_i[j] - aki * row_k[j]
                require_cond(num % prev_piv == 0, f"Block {blk_id}: Bareiss divisibility invariant violated")
                val = num // prev_piv
                row_i[j] = val
                A[j][i] = val
        prev_piv = piv
    return W


def direct_monomial_fourier_poly(D, beta_int, a_sq, b_sq, blocks, W_list):
    """Independent monomial-space Q(v) -> probabilists' Hermite Fourier transform -> P_Z(z1, z2, z3).
    Zero Hermite product linearization!
    Scaling:
      Let beta^D * psi_n(z) = beta^{D-n} * H_n(z) in Z[z].
      Then beta^{2D} * Q(v) = (1/6) * sum_{sigma in S_3} sum_r (beta^D d_r(sigma v))^T W_r (beta^D d_r(sigma v))
      is computed directly in 3D monomials M[e1, e2, e3] (multiplied by 6 * beta^{2D}).
      Every nonzero monomial has even exponents (2a, 2b, 2c).
      Applying the exact 1D Fourier transform v^{2m} -> (-1)^m * He_{2m}(sqrt(2*a_sq/b_sq)*x):
        Since He_{2m}(u) has only even powers u^{2k} = (2*a_sq/b_sq)^k * z^k,
        multiplying by b_sq^D gives exact integer polynomial:
          P_Z_v2(z1, z2, z3) = 6 * beta^{2D} * b_sq^D * P(sqrt(2*alpha) * x)  (exact integer!).
      (Note: V1 scales by 6 * beta^{4D} * b_sq^D; here beta^{2D} suffices because no intermediate
       linearization factor of beta^{2D} is introduced! P_Z_v2 and P_Z_v1 differ by exact constant beta^{2D}!)
    """
    # 1. Physicists' Hermite H_n(z) via 3-term recurrence: H_0=1, H_1=2z, H_{n+1}=2z*H_n - 2n*H_{n-1}
    H_mono = [[1]]
    if D >= 1:
        H_mono.append([0, 2])
    for n in range(1, D):
        prev2 = H_mono[n - 1]
        prev1 = H_mono[n]
        nxt = [0] * (n + 2)
        for p, c in enumerate(prev1):
            nxt[p + 1] += 2 * c
        for p, c in enumerate(prev2):
            nxt[p] -= 2 * n * c
        H_mono.append(nxt)

    b_pow = [beta_int ** p for p in range(2 * D + 1)]

    # Expand each basis element d_{r,i}(v) * beta^D directly into 3D monomials (e1, e2, e3) -> int
    Q_mono_unsym = {}
    for basis, W in zip(blocks, W_list):
        m = len(basis)
        expanded = []
        for poly in basis:
            mp = {}
            for (a1, a2, a3), coeff in poly.items():
                sc = coeff * b_pow[D - a1 - a2 - a3]
                h1, h2, h3 = H_mono[a1], H_mono[a2], H_mono[a3]
                for e1, c1 in enumerate(h1):
                    if c1 == 0:
                        continue
                    s1 = sc * c1
                    for e2, c2 in enumerate(h2):
                        if c2 == 0:
                            continue
                        s12 = s1 * c2
                        for e3, c3 in enumerate(h3):
                            if c3 == 0:
                                continue
                            key = (e1, e2, e3)
                            mp[key] = mp.get(key, 0) + s12 * c3
            expanded.append([(k, v) for k, v in mp.items() if v != 0])

        for i in range(m):
            ei = expanded[i]
            for j in range(i, m):
                wij = W[i][j]
                if wij == 0:
                    continue
                mult = wij if i == j else 2 * wij
                ej = expanded[j]
                for (a1, a2, a3), va in ei:
                    mva = mult * va
                    for (b1, b2, b3), vb in ej:
                        key = (a1 + b1, a2 + b2, a3 + b3)
                        Q_mono_unsym[key] = Q_mono_unsym.get(key, 0) + mva * vb

    # Symmetrize over S_3 and verify ALL odd-power monomials vanish identically!
    Q_even = {}
    for (e1, e2, e3), val in Q_mono_unsym.items():
        if val == 0:
            continue
        require_cond(e1 % 2 == 0 and e2 % 2 == 0 and e3 % 2 == 0,
                     f"Odd monomial {(e1, e2, e3)} survived in Q(v): {val}")
        a, b, c = e1 // 2, e2 // 2, e3 // 2
        for p1, p2, p3 in ((a, b, c), (a, c, b), (b, a, c), (b, c, a), (c, a, b), (c, b, a)):
            Q_even[(p1, p2, p3)] = Q_even.get((p1, p2, p3), 0) + val

    # 2. Probabilists' Hermite He_n(u) via 3-term recurrence: He_0=1, He_1=u, He_{n+1}=u*He_n - n*He_{n-1}
    He = [[1]]
    if 2 * D >= 1:
        He.append([0, 1])
    for n in range(1, 2 * D):
        prev2 = He[n - 1]
        prev1 = He[n]
        nxt = [0] * (n + 2)
        for p, c in enumerate(prev1):
            nxt[p + 1] += c
        for p, c in enumerate(prev2):
            nxt[p] -= n * c
        He.append(nxt)

    # Exact integer polynomial T_He[m][k] = coeff of z^k in b_sq^m * (-1)^m * He_{2m}(sqrt(2*a_sq/b_sq)*x)
    T_He = []
    for m in range(D + 1):
        he_2m = He[2 * m]
        sgn = -1 if m % 2 == 1 else 1
        row = [0] * (m + 1)
        for k in range(m + 1):
            c_raw = he_2m[2 * k]
            row[k] = sgn * c_raw * ((2 * a_sq) ** k) * (b_sq ** (m - k))
        T_He.append(row)

    # Apply 3D monomial Fourier transform Q_even -> P_Z_v2!
    # Also exact Q0 = Q_even[(0,0,0)] (scaled by 6*beta^{2D}), and P0 = P_Z_v2[(0,0,0)] (scaled by 6*beta^{2D}*b_sq^D)!
    bsq_pow = [b_sq ** p for p in range(D + 1)]
    C_v2 = {}
    for (a, b, c), qv in Q_even.items():
        if qv == 0:
            continue
        rem = bsq_pow[D - a - b - c]
        sc = qv * rem
        t1, t2, t3 = T_He[a], T_He[b], T_He[c]
        for i1, c1 in enumerate(t1):
            s1 = sc * c1
            for i2, c2 in enumerate(t2):
                s12 = s1 * c2
                for i3, c3 in enumerate(t3):
                    key = (i1, i2, i3)
                    C_v2[key] = C_v2.get(key, 0) + s12 * c3

    Q0_v2 = Q_even.get((0, 0, 0), 0) * bsq_pow[D]
    P0_v2 = C_v2.get((0, 0, 0), 0)
    return C_v2, Q0_v2, P0_v2


def direct_box_shift_chart1(D, C_v2, tree):
    """ZERO de Casteljau! Extracts explicit dyadic leaf boxes, proves exact integer unit-cube
    partition (volume sum == 1), and on EACH leaf directly shifts root monomials of F1(u,v,w)
    into local [0,1]^3 Bernstein form via exact integer affine-to-Bernstein matrices!
    """
    require_cond(isinstance(tree, list) and len(tree) >= 1, "chart1_tree empty")

    # 1. Parse binary tree into explicit dyadic boxes (au, du, av, dv, aw, dw)
    leaves_boxes = []
    pos = 0

    def parse_box(au, du, av, dv, aw, dw):
        nonlocal pos
        require_cond(pos < len(tree), "chart1_tree truncated")
        tok = require_int(tree[pos], f"chart1_tree[{pos}]")
        pos += 1
        if tok == -1:
            leaves_boxes.append((au, du, av, dv, aw, dw))
            return
        require_cond(tok in (0, 1, 2), f"Invalid Chart 1 split axis {tok}")
        if tok == 0:
            parse_box(2 * au, du + 1, av, dv, aw, dw)
            parse_box(2 * au + 1, du + 1, av, dv, aw, dw)
        elif tok == 1:
            parse_box(au, du, 2 * av, dv + 1, aw, dw)
            parse_box(au, du, 2 * av + 1, dv + 1, aw, dw)
        else:
            parse_box(au, du, av, dv, 2 * aw, dw + 1)
            parse_box(au, du, av, dv, 2 * aw + 1, dw + 1)

    parse_box(0, 0, 0, 0, 0, 0)
    require_cond(pos == len(tree), "chart1_tree trailing tokens")

    # Independent exact integer volume conservation check on [0,1]^3!
    dmax = max(max(du, dv, dw) for (_, du, _, dv, _, dw) in leaves_boxes)
    vol_sum = sum(1 << (3 * dmax - du - dv - dw) for (_, du, _, dv, _, dw) in leaves_boxes)
    require_cond(vol_sum == (1 << (3 * dmax)), "Chart 1 dyadic volume conservation failed")

    # 2. Root monomials of F1(u, v, w) in (1-u)^a * v^b * w^c (pure integer 3D grid!)
    n = D + 1
    F1_mono = [[[0] * n for _ in range(n)] for _ in range(n)]
    for (i, j, k), coeff in C_v2.items():
        if coeff == 0:
            continue
        s = i + j + k
        F1_mono[D - s][j + k][k] += coeff * (4 ** s)

    # Precompute 1D exact integer conversion L_D * [x^k -> B_{p, D}(x)]!
    # For local variable t in [0, 1] on dyadic interval [a/2^d, (a+1)/2^d]:
    #   x(t) = (a*(1-t) + (a+1)*t) / 2^d
    #   (2^d * x(t))^k = sum_{j=0}^k C(k, j) * a^{k-j} * (a+1)^j * (1-t)^{k-j} * t^j
    #   And (1-t)^{k-j} * t^j * ( (1-t) + t )^{D-k} expands directly in degree-D Bernstein basis:
    #     L_D * (2^d)^D * x(t)^k = sum_{p=0}^D M_pos[p, k] * B_{p, D}(t)
    #   where M_pos[p, k] = (2^d)^{D-k} * sum_{j=max(0,p-(D-k))}^{min(k,p)} [L_D * C(k,j) * C(D-k, p-j) // C(D, p)] * a^{k-j} * (a+1)^j !!
    #   Wait: check that exact identity!
    #     (1-t)^{k-j} t^j ((1-t)+t)^{D-k} = sum_{m=0}^{D-k} C(D-k, m) (1-t)^{D-j-m} t^{j+m}
    #     Setting p = j + m (so m = p - j): coeff of (1-t)^{D-p} t^p is C(D-k, p-j),
    #     which in Bernstein basis B_{p,D}(t) = C(D,p) (1-t)^{D-p} t^p has coeff C(D-k, p-j) / C(D, p)!
    #     Multiplying by L_D = lcm_{p} C(D, p) makes EVERY entry M_pos[p, k] an EXACT INTEGER!
    #   Similarly for (1 - u(t)) = ((2^d - a)*(1-t) + (2^d - a - 1)*t) / 2^d:
    #     JUST replace (a, a+1) with (2^d - a, 2^d - a - 1)!!
    L_D = 1
    for p in range(n):
        L_D = math.lcm(L_D, math.comb(D, p))
    inv_comb = [L_D // math.comb(D, p) for p in range(n)]
    comb_tab = [[math.comb(a, b) if 0 <= b <= a else 0 for b in range(n)] for a in range(n)]

    mat_cache = {}

    def get_1d_affine_bern_mat(v0, v1, d_shift):
        """Exact integer (n x n) matrix mapping monomial power k -> degree-D Bernstein index p
        for linear map (v0*(1-t) + v1*t) / 2^{d_shift}, scaled by L_D * 2^{D * d_shift}!
        """
        key = (v0, v1, d_shift)
        if key in mat_cache:
            return mat_cache[key]
        M = [[0] * n for _ in range(n)]
        v0_p = [1] * n
        v1_p = [1] * n
        for k in range(1, n):
            v0_p[k] = v0_p[k - 1] * v0
            v1_p[k] = v1_p[k - 1] * v1
        for k in range(n):
            sh = (D - k) * d_shift
            ck_row = comb_tab[k]
            cdmk_row = comb_tab[D - k]
            for p in range(n):
                j_lo = 0 if p <= D - k else p - (D - k)
                j_hi = k if k < p else p
                acc = 0
                for j in range(j_lo, j_hi + 1):
                    acc += ck_row[j] * cdmk_row[p - j] * v0_p[k - j] * v1_p[j]
                M[p][k] = (acc * inv_comb[p]) << sh
        mat_cache[key] = M
        return M

    # 3. Independently certify EVERY leaf box directly from F1_mono!
    t1_cache = {}
    t2_cache = {}
    mw_nz_cache = {}
    for leaf_idx, (au, du, av, dv, aw, dw) in enumerate(leaves_boxes):
        u_key = (au, du)
        if u_key in t1_cache:
            T1 = t1_cache[u_key]
        else:
            two_du = 1 << du
            Mu = get_1d_affine_bern_mat(two_du - au, two_du - au - 1, du)
            T1 = [[[0] * n for _ in range(n)] for _ in range(n)]
            for a in range(n):
                plane_a = F1_mono[a]
                for b in range(n):
                    row_ab = plane_a[b]
                    if not any(row_ab):
                        continue
                    for p in range(n):
                        mu_pa = Mu[p][a]
                        if mu_pa == 0:
                            continue
                        dst = T1[p][b]
                        for c in range(n):
                            if row_ab[c] != 0:
                                dst[c] += mu_pa * row_ab[c]
            t1_cache[u_key] = T1

        uv_key = (au, du, av, dv)
        if uv_key in t2_cache:
            T2 = t2_cache[uv_key]
        else:
            Mv = get_1d_affine_bern_mat(av, av + 1, dv)
            T2 = [[[0] * n for _ in range(n)] for _ in range(n)]
            for p in range(n):
                T2_p = T2[p]
                T1_p = T1[p]
                for b in range(n):
                    row_pb = T1_p[b]
                    if not any(row_pb):
                        continue
                    for q in range(n):
                        mv_qb = Mv[q][b]
                        if mv_qb == 0:
                            continue
                        dst = T2_p[q]
                        for c in range(n):
                            if row_pb[c] != 0:
                                dst[c] += mv_qb * row_pb[c]
            t2_cache[uv_key] = T2

        w_key = (aw, dw)
        if w_key in mw_nz_cache:
            mw_nz = mw_nz_cache[w_key]
        else:
            Mw = get_1d_affine_bern_mat(aw, aw + 1, dw)
            mw_nz = [[(c, Mw[r][c]) for c in range(n) if Mw[r][c] != 0] for r in range(n)]
            mw_nz_cache[w_key] = mw_nz

        for p in range(n):
            T2_p = T2[p]
            for q in range(n):
                row_pq = T2_p[q]
                for r in range(n):
                    val = 0
                    for c, mrc in mw_nz[r]:
                        if row_pq[c] != 0:
                            val += mrc * row_pq[c]
                    require_cond(val < 0, f"Chart 1 direct-shift leaf #{leaf_idx} coeff ({p},{q},{r})={val} >= 0")

    return len(leaves_boxes)


def direct_simplex_chart2(D, C_v2, tree):
    """ZERO nested Horner in Z and ZERO de Casteljau! Parses Chart 2 tree into explicit integer
    leaf simplices, checks exact integer determinant volume sum == root simplex volume, and on
    EACH leaf simplex directly constructs homogeneous degree-2D polynomial by linear-form
    multiplication (L1^2)^i * (L2^2)^j * (L3^2)^k * (S^2)^{D-i-j-k} and checks every coeff < 0!
    """
    require_cond(isinstance(tree, list) and len(tree) >= 1, "chart2_tree empty")
    EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
    # Root simplex vertices multiplied by 3 (exact integers!):
    # V0=(6,6,6), V1=(6,6,0), V2=(6,3,3), V3=(4,4,4)
    V_root = ((6, 6, 6), (6, 6, 0), (6, 3, 3), (4, 4, 4))

    leaves = []
    pos = 0

    def parse_sim(V, scale_shift):
        nonlocal pos
        require_cond(pos < len(tree), "chart2_tree truncated")
        tok = require_int(tree[pos], f"chart2_tree[{pos}]")
        pos += 1
        if tok == -1:
            leaves.append((V, scale_shift))
            return
        require_cond(0 <= tok <= 5, f"Invalid Chart 2 edge {tok}")
        p, q = EDGES[tok]
        # Double all coordinates so midpoint is exact integer!
        V2 = [[2 * c for c in vert] for vert in V]
        mid = [(V2[p][d] + V2[q][d]) // 2 for d in range(3)]
        VL = [tuple(mid if idx == q else V2[idx]) for idx in range(4)]
        VR = [tuple(mid if idx == p else V2[idx]) for idx in range(4)]
        parse_sim(tuple(VL), scale_shift + 1)
        parse_sim(tuple(VR), scale_shift + 1)

    parse_sim(V_root, 0)
    require_cond(pos == len(tree), "chart2_tree trailing tokens")

    # Exact integer determinant volume sum check!
    def det3_abs(V):
        a = [V[1][d] - V[0][d] for d in range(3)]
        b = [V[2][d] - V[0][d] for d in range(3)]
        c = [V[3][d] - V[0][d] for d in range(3)]
        det = (
            a[0] * (b[1] * c[2] - b[2] * c[1])
            - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0])
        )
        return abs(det)

    max_sh = max(sh for _, sh in leaves)
    root_det = det3_abs(V_root)
    require_cond(root_det == 36, f"Unexpected root 3*V simplex det {root_det}")
    vol_sum = sum(det3_abs(V) << (3 * (max_sh - sh)) for V, sh in leaves)
    require_cond(vol_sum == (root_det << (3 * max_sh)), "Chart 2 simplex volume sum mismatch")

    N = 2 * D
    facts = [math.factorial(k) for k in range(N + 1)]

    def mul_poly(A, B):
        out = {}
        for (a0, a1, a2, a3), va in A.items():
            for (b0, b1, b2, b3), vb in B.items():
                key = (a0 + b0, a1 + b1, a2 + b2, a3 + b3)
                out[key] = out.get(key, 0) + va * vb
        return out

    def mul_lin(A, coeffs):
        out = {}
        for idx, c in enumerate(coeffs):
            if c == 0:
                continue
            for k, va in A.items():
                nk = list(k)
                nk[idx] += 1
                tk = tuple(nk)
                out[tk] = out.get(tk, 0) + va * c
        return out

    # Directly verify EVERY leaf simplex from C_v2!
    for leaf_id, (V, sh) in enumerate(leaves):
        # Coordinates of V are (3 * 2^sh) * x!
        denom_sq = (3 << sh) ** 2
        c_x1 = (V[0][0], V[1][0], V[2][0], V[3][0])
        c_x2 = (V[0][1], V[1][1], V[2][1], V[3][1])
        c_x3 = (V[0][2], V[1][2], V[2][2], V[3][2])
        c_one = (1, 1, 1, 1)

        # Build powers of L_3^2 directly by multiplying twice by linear form c_x3!
        P3 = [{(0, 0, 0, 0): 1}]
        for _ in range(D):
            P3.append(mul_lin(mul_lin(P3[-1], c_x3), c_x3))

        # Accumulate using linear-form doubling (independent of V1's quadratic Z1/Z2/S9 tables!)
        total = {}
        for i in range(D, -1, -1):
            Bi = {}
            for j in range(D - i, -1, -1):
                m = D - i - j
                c0 = C_v2.get((i, j, 0), 0)
                Aij = {(0, 0, 0, 0): c0} if c0 != 0 else {}
                for k in range(1, m + 1):
                    if Aij:
                        Aij = mul_lin(mul_lin(Aij, c_one), c_one)
                        Aij = {key: val * denom_sq for key, val in Aij.items()}
                    ck = C_v2.get((i, j, k), 0)
                    if ck != 0:
                        for key, val in P3[k].items():
                            Aij[key] = Aij.get(key, 0) + ck * val
                if Bi:
                    Bi = mul_lin(mul_lin(Bi, c_x2), c_x2)
                for key, val in Aij.items():
                    Bi[key] = Bi.get(key, 0) + val
            if total:
                total = mul_lin(mul_lin(total, c_x1), c_x1)
            for key, val in Bi.items():
                total[key] = total.get(key, 0) + val

        # Every homogeneous multinomial coeff a[i0,i1,i2,i3] must be strictly negative
        # (since B_sim = i0!*i1!*i2!*i3! * a has the exact same sign as a!)
        for i0 in range(N + 1):
            for i1 in range(N - i0 + 1):
                for i2 in range(N - i0 - i1 + 1):
                    i3 = N - i0 - i1 - i2
                    val = total.get((i0, i1, i2, i3), 0)
                    require_cond(val < 0, f"Chart 2 direct leaf #{leaf_id} coeff {(i0,i1,i2,i3)}={val} >= 0")

    return len(leaves)


def stormer_pi_lower_int(scale_pow10=85):
    """Exact pure-integer lower bound pi_num / 10^scale < pi using Stormer's 4-term identity:
         pi / 4 = 44*atan(1/57) + 7*atan(1/239) - 12*atan(1/682) + 24*atan(1/12943)
       Uses pure integer floor/ceiling division (ZERO fractions import, ZERO ast.Div!).
    """
    S = 10 ** scale_pow10

    def atan_bounds(m):
        # Returns (lo, hi) integers such that lo / S < atan(1/m) < hi / S!
        # Alternating series: term_k = S / ((2k+1) * m^(2k+1)).
        # Lower bound: floor each positive term, ceil each negative term, stop at even count (last term negative)
        # minus 1 safety ulp; Upper bound: ceil positive, floor negative, stop at odd count + 1 safety ulp.
        m2 = m * m
        pow_m = m
        lo = 0
        hi = 0
        k = 0
        while True:
            den = (2 * k + 1) * pow_m
            q = S // den
            if k % 2 == 0:
                lo += q
                hi += q + 1
            else:
                lo -= (q + 1)
                hi -= q
            if q == 0 and k % 2 == 1:
                break
            pow_m *= m2
            k += 1
        return lo - 2, hi + 2

    lo57, _ = atan_bounds(57)
    lo239, _ = atan_bounds(239)
    _, hi682 = atan_bounds(682)
    lo12943, _ = atan_bounds(12943)
    pi_num = 4 * (44 * lo57 + 7 * lo239 - 12 * hi682 + 24 * lo12943)
    require_cond(pi_num > 314159265358979323 * (10 ** (scale_pow10 - 17)), "Stormer pi_lo sanity failed")
    return pi_num, S


def run_v2_verification(cert_path):
    with open(cert_path, "r", encoding="utf-8") as f:
        cert = json.load(f)

    require_cond(cert.get("constant") == "C_102f", "constant must be C_102f")
    D = require_int(cert["D"], "D")
    require_cond(D >= 1 and D % 2 == 1, "D must be positive odd integer")
    require_cond(require_int(cert["degree"], "degree") == 2 * D, "degree mismatch")
    a_root = require_int(cert["alpha_sqrt_num"], "alpha_sqrt_num")
    b_root = require_int(cert["alpha_sqrt_den"], "alpha_sqrt_den")
    beta_int = require_int(cert["beta_int"], "beta_int")
    S_G = require_int(cert["S_G"], "S_G")
    T_num = require_int(cert["target_num"], "target_num")
    T_den = require_int(cert["target_den"], "target_den")
    require_cond(a_root > 0 and b_root > 0 and beta_int > 0 and S_G > 0 and T_num > 0 and T_den > 0,
                 "All positive parameters required")

    blocks = generate_b3_raw_blocks(D)
    W_upper = cert["W_upper"]
    require_cond(isinstance(W_upper, list) and len(W_upper) == len(blocks), "W_upper length mismatch")

    # 1. Sylvester/Bareiss PD proof on raw W_0..W_9 (completely ignores R_lower!)
    W_list = []
    for idx_b, basis in enumerate(blocks):
        W = sylvester_bareiss_pd_check(W_upper[idx_b], len(basis), idx_b)
        W_list.append(W)

    # 2. Direct monomial-space Q -> probabilists' Hermite Fourier transform -> P_Z_v2
    C_v2, Q0_v2, P0_v2 = direct_monomial_fourier_poly(D, beta_int, a_root * a_root, b_root * b_root, blocks, W_list)
    require_cond(Q0_v2 > 0 and P0_v2 > 0, f"Origin positivity failed (P0={P0_v2}, Q0={Q0_v2})")

    # 3. Pure-integer Stormer pi_lo bound check:
    #    (8 * a^3 * P0 * T_den)^2 * pi_den^3 < (3 * b^3 * Q0 * T_num)^2 * pi_num^3
    pi_num, pi_den = stormer_pi_lower_int(scale_pow10=85)
    lhs_int = ((8 * (a_root ** 3) * P0_v2 * T_den) ** 2) * (pi_den ** 3)
    rhs_int = ((3 * (b_root ** 3) * Q0_v2 * T_num) ** 2) * (pi_num ** 3)
    require_cond(lhs_int < rhs_int, "V2 pure-integer Cohn-Elkies bound FAILED")

    # 4. Direct linear-form simplex Chart 2 negativity (ZERO de Casteljau!)
    leaves2 = direct_simplex_chart2(D, C_v2, cert["chart2_tree"])

    # 5. Direct box-shift Chart 1 negativity (ZERO de Casteljau!)
    leaves1 = direct_box_shift_chart1(D, C_v2, cert["chart1_tree"])

    print(f"V2 PASS: C_102f <= {T_num}/{T_den} (D={D}, deg={2*D}, alpha=({a_root}/{b_root})^2, beta={beta_int}, "
          f"10/10 Sylvester-Bareiss PD, Chart1={leaves1} direct-shift leaves, Chart2={leaves2} direct-simplex leaves)")
    return 0


def main():
    if len(sys.argv) != 2:
        print("Usage: python verify_c102f_v2.py <certificate.json>")
        sys.exit(2)
    sys.exit(run_v2_verification(sys.argv[1]))


if __name__ == "__main__":
    main()
