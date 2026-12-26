#!/usr/bin/env python3
"""Verifier V1 (Primary Exact Zero-Float Pure-Python Stdlib Checker) for C_102f.

Proves the Cohn-Elkies translative packing density upper bound for regular tetrahedra
in R^3 (and corollary delta_T(K_co) = (5/2) * C_102f for regular cuboctahedra):
  1. Strict positive definiteness of all 10 B_3-irrep Gram blocks W_0..W_9 via exact
     integer Cholesky witnesses R_r and exact integer diagonal dominance of the
     symmetric residual E_r = S_C^2 * W_r - R_r * R_r^T (Gershgorin circle theorem).
  2. Exact 1D physicists' Hermite product linearization H_a * H_b -> H_{a+b-2r}
     constructing Q(v) identically from W_0..W_9 (zero SOS residual) and spatial
     polynomial P(sqrt(2*alpha)*x) via exact Fourier sign flip (-1)^(u+v+w),
     using exact rational-square Gaussian scale alpha = (a/b)^2 and integer beta.
  3. Exact integer midpoint de Casteljau tensor-Bernstein binary tree proving
     F1(u,v,w) = (1-u)^D * P < 0 on all of Chart 1: {x1 >= 2, x1 >= x2 >= x3 >= 0}.
  4. Exact integer nested-Horner + midpoint de Casteljau 3-simplex barycentric
     Bernstein tree proving F2(lambda) < 0 on all of Chart 2:
     conv{(2,2,2), (2,2,0), (2,1,1), (4/3,4/3,4/3)}.
  5. Exact Machin rational lower bound pi_lo < pi (80+ digits) certifying the final
     target inequality (8 * a^3 * P(0) * D_tar)^2 < (3 * b^3 * Q(0) * N_tar)^2 * pi_lo^3.

Zero floats, zero ast.Div (/), zero assert statements; runs under python -B -O -I -S.
"""
import json
import math
import sys
from fractions import Fraction
from itertools import permutations


def check_true(cond, msg):
    if not cond:
        raise ValueError(msg)


def check_exact_int(val, label):
    if type(val) is not int:
        raise ValueError(f"{label} must be exact int, got {type(val).__name__}")
    return val


def build_b3_integer_basis(D):
    """Exact integer-coefficient 10-block B_3-irrep basis of degree <= D (zero square roots)."""
    blocks = []
    for p in (0, 1):
        b_triv = []
        for a in range(p, D + 1, 2):
            for b in range(p, min(a, D - a) + 1, 2):
                for c in range(p, min(b, D - a - b) + 1, 2):
                    perms = sorted(set(permutations((a, b, c))))
                    b_triv.append({t: 1 for t in perms})
        blocks.append((f"p{p}_triv", b_triv))

        b_sign = []
        for a in range(p, D + 1, 2):
            for b in range(p, min(a - 2, D - a) + 1, 2):
                for c in range(p, min(b - 2, D - a - b) + 1, 2):
                    b_sign.append({
                        (a, b, c): 1, (b, c, a): 1, (c, a, b): 1,
                        (a, c, b): -1, (c, b, a): -1, (b, a, c): -1,
                    })
        blocks.append((f"p{p}_sign", b_sign))

        b_std = []
        for u in range(p, D + 1, 2):
            for v in range(p, min(u, D - u) + 1, 2):
                for w in range(p, min(v, D - u - v) + 1, 2):
                    if u == v == w:
                        continue

                    def sym23(x, y, z):
                        out = {}
                        out[(x, y, z)] = out.get((x, y, z), 0) + 1
                        out[(x, z, y)] = out.get((x, z, y), 0) + 1
                        return out

                    def reduce_gcd(poly):
                        cleaned = {k: val for k, val in poly.items() if val != 0}
                        g = 0
                        for val in cleaned.values():
                            g = math.gcd(g, abs(val))
                        if g > 1:
                            cleaned = {k: val // g for k, val in cleaned.items()}
                        return cleaned

                    if u > v and v == w:
                        d0 = {}
                        for k, val in sym23(u, v, v).items():
                            d0[k] = d0.get(k, 0) + val
                        for k, val in sym23(v, u, v).items():
                            d0[k] = d0.get(k, 0) - val
                        b_std.append(reduce_gcd(d0))
                    elif u == v and v > w:
                        d0 = {}
                        for k, val in sym23(w, u, u).items():
                            d0[k] = d0.get(k, 0) + val
                        for k, val in sym23(u, u, w).items():
                            d0[k] = d0.get(k, 0) - val
                        b_std.append(reduce_gcd(d0))
                    else:
                        d1 = {}
                        for k, val in sym23(u, v, w).items():
                            d1[k] = d1.get(k, 0) + val
                        for k, val in sym23(v, u, w).items():
                            d1[k] = d1.get(k, 0) - val
                        b_std.append(reduce_gcd(d1))
                        d2 = {}
                        for k, val in sym23(u, v, w).items():
                            d2[k] = d2.get(k, 0) + val
                        for k, val in sym23(v, u, w).items():
                            d2[k] = d2.get(k, 0) + val
                        for k, val in sym23(w, u, v).items():
                            d2[k] = d2.get(k, 0) - 2 * val
                        b_std.append(reduce_gcd(d2))
        blocks.append((f"p{p}_std", b_std))

    for name, p1, p2 in (("odd1", 1, 0), ("odd2", 0, 1)):
        b_sym = []
        for a in range(p1, D + 1, 2):
            for b in range(p2, D - a + 1, 2):
                for c in range(p2, min(b, D - a - b) + 1, 2):
                    if b == c:
                        b_sym.append({(a, b, c): 1})
                    else:
                        b_sym.append({(a, b, c): 1, (a, c, b): 1})
        blocks.append((f"{name}_sym", b_sym))

        b_asym = []
        for a in range(p1, D + 1, 2):
            for b in range(p2, D - a + 1, 2):
                for c in range(p2, min(b - 2, D - a - b) + 1, 2):
                    b_asym.append({(a, b, c): 1, (a, c, b): -1})
        blocks.append((f"{name}_asym", b_asym))
    return blocks


def unpack_symmetric_upper(upper_flat, m, label):
    expected = (m * (m + 1)) // 2
    check_true(isinstance(upper_flat, list) and len(upper_flat) == expected,
               f"{label}: expected {expected} upper-triangle entries, got {len(upper_flat) if isinstance(upper_flat, list) else type(upper_flat)}")
    mat = [[0] * m for _ in range(m)]
    pos = 0
    for i in range(m):
        for j in range(i, m):
            v = check_exact_int(upper_flat[pos], f"{label}[{i},{j}]")
            mat[i][j] = v
            mat[j][i] = v
            pos += 1
    return mat


def unpack_lower_tri(lower_flat, m, label):
    expected = (m * (m + 1)) // 2
    check_true(isinstance(lower_flat, list) and len(lower_flat) == expected,
               f"{label}: expected {expected} lower-triangle entries")
    mat = [[0] * m for _ in range(m)]
    pos = 0
    for i in range(m):
        for j in range(i + 1):
            mat[i][j] = check_exact_int(lower_flat[pos], f"{label}[{i},{j}]")
            pos += 1
    return mat


def verify_pd_cholesky_dd(W, R, S_C, label):
    """Prove W > 0 via E = S_C^2 * W - R * R^T strictly diagonally dominant (Gershgorin)."""
    m = len(W)
    S_C2 = S_C * S_C
    min_margin = None
    for i in range(m):
        diag_i = S_C2 * W[i][i] - sum(R[i][k] * R[i][k] for k in range(i + 1))
        off_i = 0
        for j in range(m):
            if j == i:
                continue
            lim = i + 1 if i < j else j + 1
            e_ij = S_C2 * W[i][j] - sum(R[i][k] * R[j][k] for k in range(lim))
            off_i += abs(e_ij)
        margin = diag_i - off_i
        check_true(margin > 0, f"{label} row {i}: residual DD failed (margin={margin})")
        if min_margin is None or margin < min_margin:
            min_margin = margin
    return min_margin


def hermite_linearize_gram_to_P(D, beta_int, a_sq, b_sq, blocks, W_list):
    """Exact 1D Hermite product linearization -> exact integer P_Z(z1, z2, z3) + exact (P0, Q0)."""
    b2 = beta_int * beta_int
    L1 = {}
    for a in range(D + 1):
        for b in range(D + 1):
            if (a + b) % 2 != 0:
                continue
            s_top = (a + b) // 2
            terms = []
            for r in range(min(a, b) + 1):
                c_num = (1 << r) * math.factorial(r) * math.comb(a, r) * math.comb(b, r)
                terms.append((s_top - r, c_num, r))
            L1[(a, b)] = terms

    b2_pow = [b2 ** p for p in range(D + 1)]
    q_int = {}
    for (_, basis), W in zip(blocks, W_list):
        m = len(basis)
        items = [list(poly.items()) for poly in basis]
        for i in range(m):
            it_i = items[i]
            for j in range(i, m):
                wij = W[i][j]
                if wij == 0:
                    continue
                mult = wij if i == j else 2 * wij
                it_j = items[j]
                for (a1, a2, a3), ca in it_i:
                    for (b1, b2_i, b3), cb in it_j:
                        cc = mult * ca * cb
                        for k1, v1, r1 in L1[(a1, b1)]:
                            c1 = cc * v1
                            for k2, v2, r2 in L1[(a2, b2_i)]:
                                c12 = c1 * v2
                                r12 = r1 + r2
                                for k3, v3, r3 in L1[(a3, b3)]:
                                    rtot = r12 + r3
                                    val = c12 * v3 * b2_pow[D - rtot]
                                    if k1 >= k2:
                                        key = (k1, k2, k3) if k2 >= k3 else ((k1, k3, k2) if k1 >= k3 else (k3, k1, k2))
                                    else:
                                        key = (k2, k1, k3) if k1 >= k3 else ((k2, k3, k1) if k2 >= k3 else (k3, k2, k1))
                                    q_int[key] = q_int.get(key, 0) + val

    # Exact 1D even Hermite H_{2k}(sqrt(2*a_sq/b_sq)*x) * b_sq^k in z = x^2
    H2_poly = []
    for k in range(D + 1):
        n = 2 * k
        nf = math.factorial(n)
        row = [0] * (k + 1)
        for m in range(k + 1):
            r = k - m
            c_raw = nf // (math.factorial(r) * math.factorial(2 * m))
            if r % 2 == 1:
                c_raw = -c_raw
            row[m] = c_raw * ((8 * a_sq) ** m) * (b_sq ** (k - m))
        H2_poly.append(row)

    H2_zero = []
    for k in range(D + 1):
        val = math.factorial(2 * k) // math.factorial(k)
        H2_zero.append(-val if k % 2 == 1 else val)

    bsq_pow = [b_sq ** p for p in range(D + 1)]
    Q0_num = 0
    P0_num = 0
    C = {}
    for (u, v, w), qv in q_int.items():
        if qv == 0:
            continue
        deg_s = u + v + w
        sgn = 1 if deg_s % 2 == 0 else -1
        z_term = qv * H2_zero[u] * H2_zero[v] * H2_zero[w] * b2_pow[D - deg_s]
        Q0_num += z_term
        P0_num += sgn * z_term
        scale_rem = sgn * qv * b2_pow[D - deg_s] * bsq_pow[D - deg_s]
        for p1, p2, p3 in ((u, v, w), (u, w, v), (v, u, w), (v, w, u), (w, u, v), (w, v, u)):
            h1, h2, h3 = H2_poly[p1], H2_poly[p2], H2_poly[p3]
            for i1, c1 in enumerate(h1):
                sc1 = scale_rem * c1
                for i2, c2 in enumerate(h2):
                    sc12 = sc1 * c2
                    for i3, c3 in enumerate(h3):
                        key = (i1, i2, i3)
                        C[key] = C.get(key, 0) + sc12 * c3
    return C, Q0_num, P0_num


def verify_chart1_decasteljau(D, C, tree):
    """Exact integer midpoint de Casteljau tensor Bernstein verification of F1 < 0 on [0,1]^3."""
    check_true(isinstance(tree, list) and len(tree) >= 1, "chart1_tree must be non-empty list")
    L_D = 1
    for j in range(D + 1):
        L_D = math.lcm(L_D, math.comb(D, j))
    M_1mu = [[(L_D * math.comb(D - p, a)) // math.comb(D, a) if p <= D - a else 0 for p in range(D + 1)] for a in range(D + 1)]
    M_v = [[(L_D * math.comb(q, b)) // math.comb(D, b) if q >= b else 0 for q in range(D + 1)] for b in range(D + 1)]

    mono = {}
    for (i, j, k), coeff in C.items():
        if coeff == 0:
            continue
        s = i + j + k
        mono[(D - s, j + k, k)] = mono.get((D - s, j + k, k), 0) + coeff * (4 ** s)

    T1 = {}
    for (a, b, c), val in mono.items():
        row = M_1mu[a]
        for p in range(D - a + 1):
            T1[(p, b, c)] = T1.get((p, b, c), 0) + val * row[p]
    T2 = {}
    for (p, b, c), val in T1.items():
        row = M_v[b]
        for q in range(b, D + 1):
            T2[(p, q, c)] = T2.get((p, q, c), 0) + val * row[q]
    n = D + 1
    B_root = [[[0] * n for _ in range(n)] for _ in range(n)]
    for (p, q, c), val in T2.items():
        row = M_v[c]
        dst = B_root[p][q]
        for r in range(c, n):
            dst[r] += val * row[r]

    def dc_1d(arr):
        cur = list(arr)
        left = [cur[0] << D]
        right = [0] * n
        right[D] = cur[D] << D
        for step in range(1, n):
            cur = [cur[t] + cur[t + 1] for t in range(n - step)]
            sh = D - step
            left.append(cur[0] << sh)
            right[D - step] = cur[-1] << sh
        return left, right

    def split_axis(B, ax):
        L = [[[0] * n for _ in range(n)] for _ in range(n)]
        R = [[[0] * n for _ in range(n)] for _ in range(n)]
        if ax == 0:
            for q in range(n):
                for r in range(n):
                    lv, rv = dc_1d([B[p][q][r] for p in range(n)])
                    for p in range(n):
                        L[p][q][r] = lv[p]
                        R[p][q][r] = rv[p]
        elif ax == 1:
            for p in range(n):
                for r in range(n):
                    lv, rv = dc_1d([B[p][q][r] for q in range(n)])
                    for q in range(n):
                        L[p][q][r] = lv[q]
                        R[p][q][r] = rv[q]
        else:
            for p in range(n):
                for q in range(n):
                    lv, rv = dc_1d(B[p][q])
                    L[p][q] = lv
                    R[p][q] = rv
        return L, R

    idx = 0
    leaves = 0

    def walk(B):
        nonlocal idx, leaves
        check_true(idx < len(tree), "chart1_tree truncated before closing all branches")
        tok = check_exact_int(tree[idx], f"chart1_tree[{idx}]")
        idx += 1
        if tok == -1:
            mx = max(max(max(row) for row in plane) for plane in B)
            check_true(mx < 0, f"Chart 1 leaf #{leaves} NOT strictly negative (max={mx})")
            leaves += 1
            return
        check_true(tok in (0, 1, 2), f"Invalid Chart 1 split token {tok}")
        BL, BR = split_axis(B, tok)
        walk(BL)
        walk(BR)

    walk(B_root)
    check_true(idx == len(tree), f"chart1_tree has trailing tokens ({idx} != {len(tree)})")
    return leaves


def verify_chart2_simplex_decasteljau(D, C, tree):
    """Exact integer nested-Horner + 3-simplex barycentric de Casteljau verification of F2 < 0."""
    check_true(isinstance(tree, list) and len(tree) >= 1, "chart2_tree must be non-empty list")
    N = 2 * D

    def poly_mul(A, B):
        out = {}
        for (a0, a1, a2, a3), va in A.items():
            for (b0, b1, b2, b3), vb in B.items():
                key = (a0 + b0, a1 + b1, a2 + b2, a3 + b3)
                out[key] = out.get(key, 0) + va * vb
        return out

    def lin(c0, c1, c2, c3):
        out = {}
        for pos, val in enumerate((c0, c1, c2, c3)):
            if val != 0:
                t = [0, 0, 0, 0]
                t[pos] = 1
                out[tuple(t)] = val
        return out

    L_one = {(1, 0, 0, 0): 1, (0, 1, 0, 0): 1, (0, 0, 1, 0): 1, (0, 0, 0, 1): 1}
    S9 = {k: 9 * v for k, v in poly_mul(L_one, L_one).items()}
    Z1 = poly_mul(lin(6, 6, 6, 4), lin(6, 6, 6, 4))
    Z2 = poly_mul(lin(6, 6, 3, 4), lin(6, 6, 3, 4))
    Z3 = poly_mul(lin(6, 0, 3, 4), lin(6, 0, 3, 4))

    Z3_pow = [{(0, 0, 0, 0): 1}]
    for _ in range(D):
        Z3_pow.append(poly_mul(Z3_pow[-1], Z3))

    total = {}
    for i in range(D, -1, -1):
        B_i = {}
        for j in range(D - i, -1, -1):
            m = D - i - j
            c0_k = C.get((i, j, 0), 0)
            A_ij = {(0, 0, 0, 0): c0_k} if c0_k != 0 else {}
            for k in range(1, m + 1):
                if A_ij:
                    A_ij = poly_mul(A_ij, S9)
                ck = C.get((i, j, k), 0)
                if ck != 0:
                    for key, val in Z3_pow[k].items():
                        A_ij[key] = A_ij.get(key, 0) + ck * val
            if B_i:
                B_i = poly_mul(B_i, Z2)
            for key, val in A_ij.items():
                B_i[key] = B_i.get(key, 0) + val
        if total:
            total = poly_mul(total, Z1)
        for key, val in B_i.items():
            total[key] = total.get(key, 0) + val

    facts = [math.factorial(k) for k in range(N + 1)]
    B_root = {}
    for i0 in range(N + 1):
        for i1 in range(N - i0 + 1):
            for i2 in range(N - i0 - i1 + 1):
                i3 = N - i0 - i1 - i2
                key = (i0, i1, i2, i3)
                B_root[key] = facts[i0] * facts[i1] * facts[i2] * facts[i3] * total.get(key, 0)

    EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))

    def split_edge(B_sim, p, q):
        others = [idx_o for idx_o in range(4) if idx_o != p and idx_o != q]
        r, s = others[0], others[1]
        L_sim, R_sim = {}, {}
        for ir in range(N + 1):
            for is_ in range(N - ir + 1):
                k = N - ir - is_
                arr = [0] * (k + 1)
                idx_tpl = [0, 0, 0, 0]
                idx_tpl[r] = ir
                idx_tpl[s] = is_
                for t in range(k + 1):
                    idx_tpl[p] = k - t
                    idx_tpl[q] = t
                    arr[t] = B_sim[tuple(idx_tpl)]
                cur = arr
                sh_base = N - k
                left_1d = [cur[0] << N]
                right_1d = [0] * (k + 1)
                right_1d[k] = cur[k] << N
                for step in range(1, k + 1):
                    cur = [cur[t] + cur[t + 1] for t in range(k + 1 - step)]
                    sh = sh_base + (k - step)
                    left_1d.append(cur[0] << sh)
                    right_1d[k - step] = cur[-1] << sh
                for t in range(k + 1):
                    idx_tpl[p] = k - t
                    idx_tpl[q] = t
                    key = tuple(idx_tpl)
                    L_sim[key] = left_1d[t]
                    R_sim[key] = right_1d[t]
        return L_sim, R_sim

    idx = 0
    leaves = 0

    def walk(B_sim):
        nonlocal idx, leaves
        check_true(idx < len(tree), "chart2_tree truncated")
        tok = check_exact_int(tree[idx], f"chart2_tree[{idx}]")
        idx += 1
        if tok == -1:
            mx = max(B_sim.values())
            check_true(mx < 0, f"Chart 2 leaf #{leaves} NOT strictly negative (max={mx})")
            leaves += 1
            return
        check_true(0 <= tok <= 5, f"Invalid Chart 2 edge token {tok}")
        p, q = EDGES[tok]
        BL, BR = split_edge(B_sim, p, q)
        walk(BL)
        walk(BR)

    walk(B_root)
    check_true(idx == len(tree), f"chart2_tree has trailing tokens ({idx} != {len(tree)})")
    return leaves


def machin_pi_lower_bound(terms=70):
    """Exact rational lower bound pi_lo < pi via Machin's identity:
         pi / 4 = 4 * arctan(1/5) - arctan(1/239).
       For alternating Leibniz series of arctan(1/m) (m >= 2):
         - Stopping after an EVEN number of terms (last term negative) gives a STRICT LOWER BOUND!
         - Stopping after an ODD number of terms (last term positive) gives a STRICT UPPER BOUND!
       Hence 4 * atan_lo(1/5) - atan_hi(1/239) < pi / 4 strictly!
    """
    def atan_series(m, n_terms):
        total = Fraction(0, 1)
        m2 = m * m
        pow_m = m
        for k in range(n_terms):
            denom = (2 * k + 1) * pow_m
            if k % 2 == 0:
                total += Fraction(1, denom)
            else:
                total -= Fraction(1, denom)
            pow_m *= m2
        return total

    # Even term count for 1/5 -> strict lower bound; odd term count for 1/239 -> strict upper bound!
    n_even = terms if terms % 2 == 0 else terms + 1
    n_odd = n_even + 1
    pi_lo = 4 * (4 * atan_series(5, n_even) - atan_series(239, n_odd))
    check_true(pi_lo > Fraction(314159265358979323, 10**17), "Machin pi_lo sanity check failed")
    return pi_lo


def verify_certificate(cert_path):
    with open(cert_path, "r", encoding="utf-8") as f:
        cert = json.load(f)

    check_true(cert.get("constant") == "C_102f", "constant must be C_102f")
    D = check_exact_int(cert["D"], "D")
    check_true(D >= 1 and D % 2 == 1, f"D must be positive odd integer, got {D}")
    check_true(check_exact_int(cert["degree"], "degree") == 2 * D, "degree must equal 2*D")
    a_root = check_exact_int(cert["alpha_sqrt_num"], "alpha_sqrt_num")
    b_root = check_exact_int(cert["alpha_sqrt_den"], "alpha_sqrt_den")
    beta_int = check_exact_int(cert["beta_int"], "beta_int")
    S_G = check_exact_int(cert["S_G"], "S_G")
    S_C = check_exact_int(cert["S_C"], "S_C")
    T_num = check_exact_int(cert["target_num"], "target_num")
    T_den = check_exact_int(cert["target_den"], "target_den")
    check_true(a_root > 0 and b_root > 0 and beta_int > 0 and S_G > 0 and S_C > 0 and T_num > 0 and T_den > 0,
               "All scale and target parameters must be strictly positive integers")

    blocks = build_b3_integer_basis(D)
    W_upper = cert["W_upper"]
    R_lower = cert["R_lower"]
    check_true(isinstance(W_upper, list) and len(W_upper) == len(blocks), "W_upper block count mismatch")
    check_true(isinstance(R_lower, list) and len(R_lower) == len(blocks), "R_lower block count mismatch")

    W_list = []
    min_dd_margin = None
    for idx_b, (bname, basis) in enumerate(blocks):
        m = len(basis)
        W = unpack_symmetric_upper(W_upper[idx_b], m, f"W[{bname}]")
        R = unpack_lower_tri(R_lower[idx_b], m, f"R[{bname}]")
        margin = verify_pd_cholesky_dd(W, R, S_C, f"Block[{bname}]")
        if min_dd_margin is None or margin < min_dd_margin:
            min_dd_margin = margin
        W_list.append(W)

    a_sq = a_root * a_root
    b_sq = b_root * b_root
    C, Q0_num, P0_num = hermite_linearize_gram_to_P(D, beta_int, a_sq, b_sq, blocks, W_list)
    check_true(Q0_num > 0 and P0_num > 0, f"Origin values must be strictly positive (P0={P0_num}, Q0={Q0_num})")

    # Exact Cohn-Elkies bound inequality:
    #   C_102f <= (8/3) * (a/b)^3 * (P0/Q0) / pi^(3/2) < T_num / T_den
    # Squaring both positive sides with pi_lo < pi:
    #   (8 * a^3 * P0 * T_den)^2 < (3 * b^3 * Q0 * T_num)^2 * pi_lo^3
    pi_lo = machin_pi_lower_bound(terms=70)
    lhs_frac = Fraction((8 * (a_root ** 3) * P0_num * T_den) ** 2, 1)
    rhs_frac = Fraction((3 * (b_root ** 3) * Q0_num * T_num) ** 2, 1) * (pi_lo ** 3)
    check_true(lhs_frac < rhs_frac, "Certified Cohn-Elkies bound FAILED target inequality")

    leaves2 = verify_chart2_simplex_decasteljau(D, C, cert["chart2_tree"])
    leaves1 = verify_chart1_decasteljau(D, C, cert["chart1_tree"])

    print(f"V1 PASS: C_102f <= {T_num}/{T_den} (D={D}, deg={2*D}, alpha=({a_root}/{b_root})^2, beta={beta_int}, "
          f"10/10 PD blocks min_DD_margin={min_dd_margin}, Chart1={leaves1} leaves, Chart2={leaves2} leaves)")
    return 0


def main():
    if len(sys.argv) != 2:
        print("Usage: python verify_c102f_v1.py <certificate.json>")
        sys.exit(2)
    sys.exit(verify_certificate(sys.argv[1]))


if __name__ == "__main__":
    main()
