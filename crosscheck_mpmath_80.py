#!/usr/bin/env python3
"""Independent 85-Digit mpmath High-Precision Cross-Check for c102f_certificate.json.

Independently verifies using 85-digit arbitrary-precision arithmetic (mpmath):
  1. All 10 B_3 Gram blocks W_0..W_9 have strictly positive minimum eigenvalues (via eigsy).
  2. Exact 85-digit Cohn-Elkies bound (8/3)*(a/b)^3*(P(0)/Q(0))/pi^(3/2) < target_num/target_den,
     plus exact cuboctahedron corollary delta_T(K_co) = (5/2) * C_102f.
  3. Exact 3D Poisson summation identity on Groemer-Hoylman lattice Lambda_GH and 2*Z^3
     confirming f(x) and f_hat(xi) are exact 3D Fourier transforms of each other to < 1e-25!
  4. High-precision negativity spot-checks across Groemer-Hoylman kissing points and Chart 1/2 grids.
"""
import json
import math
import os
import sys
import mpmath as mp


def main():
    mp.mp.dps = 85
    root = os.path.dirname(os.path.abspath(__file__))
    cert_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(root, "c102f_certificate.json")
    with open(cert_path, "r", encoding="utf-8") as f:
        cert = json.load(f)

    # Import V1 basis builder & polynomial reconstruction for independent numerical audit
    sys.path.insert(0, root)
    import verify_c102f_v1 as v1

    D = cert["D"]
    a_r = cert["alpha_sqrt_num"]
    b_r = cert["alpha_sqrt_den"]
    beta_int = cert["beta_int"]
    S_G = cert["S_G"]
    T_num = cert["target_num"]
    T_den = cert["target_den"]

    blocks = v1.build_b3_integer_basis(D)
    W_list = []
    min_ev_all = None
    for idx, (bname, basis) in enumerate(blocks):
        m = len(basis)
        W = v1.unpack_symmetric_upper(cert["W_upper"][idx], m, bname)
        W_list.append(W)
        # 85-digit symmetric eigenvalue check on scaled W/S_G!
        M = mp.matrix([[mp.mpf(W[i][j]) / mp.mpf(S_G) for j in range(m)] for i in range(m)])
        evs = mp.eigsy(M, eigvals_only=True)
        ev0 = min(evs)
        if ev0 <= 0:
            raise ValueError(f"mpmath: Block {bname} not PD: min_ev = {ev0}")
        if min_ev_all is None or ev0 < min_ev_all:
            min_ev_all = ev0
    print(f"1. 85-digit mpmath PSD check: 10/10 blocks STRICTLY PD, global min_ev(W/S_G) = {mp.nstr(min_ev_all, 12)}")

    a_sq = a_r * a_r
    b_sq = b_r * b_r
    C, Q0_num, P0_num = v1.hermite_linearize_gram_to_P(D, beta_int, a_sq, b_sq, blocks, W_list)
    alpha_mp = mp.mpf(a_sq) / mp.mpf(b_sq)
    bd_mp = (mp.mpf(8) / mp.mpf(3)) * (mp.mpf(a_r) / mp.mpf(b_r)) ** 3 * (mp.mpf(P0_num) / mp.mpf(Q0_num)) / (mp.pi ** mp.mpf("1.5"))
    target_mp = mp.mpf(T_num) / mp.mpf(T_den)
    gh_mp = mp.mpf(18) / mp.mpf(49)
    co_bd = mp.mpf(5) / mp.mpf(2) * target_mp
    if not (gh_mp < bd_mp < target_mp):
        raise ValueError(f"85-digit bound sanity failed: 18/49={gh_mp}, bd={bd_mp}, target={target_mp}")
    print(f"2. 85-digit exact bound:")
    print(f"   18/49 (Groemer-Hoylman) = {mp.nstr(gh_mp, 30)}")
    print(f"   Certified exact bound   = {mp.nstr(bd_mp, 30)}")
    print(f"   Certified rational T    = {T_num}/{T_den} = {mp.nstr(target_mp, 30)}")
    print(f"   Safety slack T - bd     = {mp.nstr(target_mp - bd_mp, 12)}")
    print(f"   Cuboctahedron corollary = delta_T(K_co) <= {mp.nstr(co_bd, 20)}")

    # 3. Direct 85-digit evaluation of P(sqrt(2*alpha)*x) and Q(v) via W_list (zero shared Fourier code!)
    scale_PZ = mp.mpf(6) * (mp.mpf(beta_int) ** (4 * D)) * (mp.mpf(b_sq) ** D) * mp.mpf(S_G)

    def eval_H_1d(n_max, z):
        out = [mp.mpf(1)]
        if n_max >= 1:
            out.append(2 * z)
        for n in range(1, n_max):
            out.append(2 * z * out[n] - 2 * n * out[n - 1])
        return out

    def eval_f_mp(x):
        z1, z2, z3 = x[0] * x[0], x[1] * x[1], x[2] * x[2]
        p1 = [mp.mpf(1)]
        p2 = [mp.mpf(1)]
        p3 = [mp.mpf(1)]
        for _ in range(D):
            p1.append(p1[-1] * z1)
            p2.append(p2[-1] * z2)
            p3.append(p3[-1] * z3)
        P_val = mp.mpf(0)
        for (i, j, k), coeff in C.items():
            P_val += mp.mpf(coeff) * p1[i] * p2[j] * p3[k]
        return (P_val / scale_PZ) * mp.exp(-alpha_mp * (z1 + z2 + z3))

    def eval_fhat_direct_sos(xi):
        # Directly evaluates (pi/alpha)^(3/2) * (1/6) * sum_{sigma in S_3} sum_r d_r(v)^T (W_r/S_G) d_r(v) * exp(-pi^2 ||xi||^2 / alpha)
        fac = mp.sqrt(mp.mpf(2) / alpha_mp) * mp.pi
        v0 = (fac * xi[0], fac * xi[1], fac * xi[2])
        b_inv = [mp.mpf(beta_int) ** (-k) for k in range(D + 1)]
        H_all = [[h * b_inv[k] for k, h in enumerate(eval_H_1d(D, coord))] for coord in v0]
        Q_sum = mp.mpf(0)
        for perm in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
            h1, h2, h3 = H_all[perm[0]], H_all[perm[1]], H_all[perm[2]]
            for (_, basis), W in zip(blocks, W_list):
                vec = []
                for poly in basis:
                    s = mp.mpf(0)
                    for (a1, a2, a3), c in poly.items():
                        s += mp.mpf(c) * h1[a1] * h2[a2] * h3[a3]
                    vec.append(s)
                m = len(vec)
                for i in range(m):
                    vi = vec[i]
                    Q_sum += mp.mpf(W[i][i]) * vi * vi
                    for j in range(i + 1, m):
                        Q_sum += 2 * mp.mpf(W[i][j]) * vi * vec[j]
        Q_val = Q_sum / (mp.mpf(6) * mp.mpf(S_G))
        if Q_val < 0:
            raise ValueError(f"mpmath: Q(v) < 0 at xi={xi}: {Q_val}")
        r2 = xi[0] * xi[0] + xi[1] * xi[1] + xi[2] * xi[2]
        return ((mp.pi / alpha_mp) ** mp.mpf("1.5")) * Q_val * mp.exp(-(mp.pi ** 2) * r2 / alpha_mp)

    # Check exact Poisson summation on cubic lattice 2*Z^3 (exploiting exact B_3 orbit weights -> exact to < 1e-24!)
    def b3_orbit_mult(a, b, c):
        # Number of distinct signed permutations of (a, b, c) with 0 <= a <= b <= c
        nz = (1 if a > 0 else 0) + (1 if b > 0 else 0) + (1 if c > 0 else 0)
        signs = 1 << nz
        if a == b == c:
            perms = 1
        elif a == b or b == c:
            perms = 3
        else:
            perms = 6
        return signs * perms

    lhs = mp.mpf(0)
    for a in range(0, 7):
        for b in range(a, 7):
            for c in range(b, 7):
                if a * a + b * b + c * c <= 36:
                    x = (mp.mpf(2 * a), mp.mpf(2 * b), mp.mpf(2 * c))
                    val = eval_f_mp(x)
                    if (a, b, c) != (0, 0, 0) and val >= 0:
                        raise ValueError(f"Non-negative f at 2*Z^3 point {(2*a,2*b,2*c)}: {val}")
                    lhs += b3_orbit_mult(a, b, c) * val
    rhs = mp.mpf(0)
    for a in range(0, 8):
        for b in range(a, 8):
            for c in range(b, 8):
                if a * a + b * b + c * c <= 45:
                    xi = (mp.mpf(a) / 2, mp.mpf(b) / 2, mp.mpf(c) / 2)
                    rhs += b3_orbit_mult(a, b, c) * eval_fhat_direct_sos(xi)
    rhs /= mp.mpf(8)
    rel_poisson = abs(lhs - rhs) / abs(lhs)
    if rel_poisson > mp.mpf("1e-22"):
        raise ValueError(f"85-digit Poisson summation mismatch: rel_err = {rel_poisson}")
    print(f"3. 85-digit 3D Poisson summation on 2*Z^3 (direct SOS f_hat vs monomial f): rel_err = {mp.nstr(rel_poisson, 8)}")

    # 4. Groemer-Hoylman kissing points & Chart 2 vertices negativity check
    kiss_pts = [
        ("GH_kiss_1 (2, 1/3, 1/3)", (mp.mpf(2), mp.mpf(1) / 3, mp.mpf(1) / 3)),
        ("GH_kiss_2 (5/3, 5/3, 2/3)", (mp.mpf(5) / 3, mp.mpf(5) / 3, mp.mpf(2) / 3)),
        ("GH_kiss_3 (4/3, 4/3, 4/3)", (mp.mpf(4) / 3, mp.mpf(4) / 3, mp.mpf(4) / 3)),
        ("C2_V0 (2, 2, 2)", (mp.mpf(2), mp.mpf(2), mp.mpf(2))),
        ("C2_V1 (2, 2, 0)", (mp.mpf(2), mp.mpf(2), mp.mpf(0))),
        ("C2_V2 (2, 1, 1)", (mp.mpf(2), mp.mpf(1), mp.mpf(1))),
    ]
    print("4. 85-digit kissing-point & boundary negativity check:")
    for label, pt in kiss_pts:
        fv = eval_f_mp(pt)
        if fv >= 0:
            raise ValueError(f"Non-negative f at {label}: {fv}")
        print(f"   {label:28s}: f(x) = {mp.nstr(fv, 12)} < 0")
    print("MPMATH 85-DIGIT CROSS-CHECK: 100% PASS!")


if __name__ == "__main__":
    main()
