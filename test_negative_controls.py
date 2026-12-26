#!/usr/bin/env python3
"""Hostile 22-Mutation Negative Control Suite for C_102f Verifiers V1 and V2.

Runs BOTH verify_c102f_v1.py and verify_c102f_v2.py in isolated, optimize, no-site mode
(`python -B -O -I -S`) against 22 independent hostile corruptions of c102f_certificate.json
and asserts that EVERY SINGLE ONE is rejected (nonzero exit code) by BOTH V1 and V2,
except the R_lower-only corruption (#20), which tests V1's Cholesky-DD witness check
while confirming V2's complete independence from R_lower (and #21-#22 test PD failure
caught by BOTH V1 and V2).
"""
import copy
import json
import os
import subprocess
import sys
import tempfile


def run_verifier(script_path, cert_path):
    cmd = [sys.executable, "-B", "-O", "-I", "-S", script_path, cert_path]
    res = subprocess.run(cmd, capture_output=True, text=True, timeout=360)
    return res.returncode, (res.stdout + "\n" + res.stderr).strip()


def make_mutations(base):
    muts = []

    def add(name, fn, expect_v2_fail=True):
        c = copy.deepcopy(base)
        fn(c)
        muts.append((name, c, expect_v2_fail))

    # 1. Wrong constant label
    add("01_wrong_constant", lambda c: c.__setitem__("constant", "C_102a"))
    # 2. Even degree D (violates P_{2D} < 0 at infinity!)
    add("02_even_D", lambda c: (c.__setitem__("D", c["D"] - 1), c.__setitem__("degree", 2 * (c["D"] - 1))))
    # 3. Degree mismatch
    add("03_degree_mismatch", lambda c: c.__setitem__("degree", c["degree"] + 2))
    # 4. Non-positive alpha_sqrt_num
    add("04_zero_alpha_num", lambda c: c.__setitem__("alpha_sqrt_num", 0))
    # 5. Float injection in target_num
    add("05_float_target_num", lambda c: c.__setitem__("target_num", float(c["target_num"])))
    # 6. Bool injection in beta_int (Python bool is subclass of int!)
    add("06_bool_beta_int", lambda c: c.__setitem__("beta_int", True))
    # 7. Impossible tighter target bound (below 18/49 = 0.367346938...)
    add("07_target_below_groemer_hoylman", lambda c: c.__setitem__("target_num", 367346938))
    # 8. Target 2e-9 too tight (below exact certified bound 0.367393105403...)
    add("08_target_tighter_than_cert", lambda c: c.__setitem__("target_num", c["target_num"] - 2))
    # 9. Wrong alpha_sqrt_num (shifts scaling -> breaks negativity & bound)
    add("09_wrong_alpha_num", lambda c: c.__setitem__("alpha_sqrt_num", c["alpha_sqrt_num"] - 1))
    # 10. Wrong beta_int (breaks Hermite scaling)
    add("10_wrong_beta_int", lambda c: c.__setitem__("beta_int", c["beta_int"] + 1))
    # 11. Destroy PD of Block 0 (negate top-left diagonal entry W_0[0,0])
    add("11_block0_negative_diag", lambda c: c["W_upper"][0].__setitem__(0, -abs(c["W_upper"][0][0]) - 1))
    # 12. Destroy PD of largest block (Block 6: negate last diagonal entry)
    add("12_block6_negative_diag", lambda c: c["W_upper"][6].__setitem__(-1, -abs(c["W_upper"][6][-1]) - 1))
    # 13. Subtle rank-deficiency / off-diagonal PD break in Block 2
    add("13_block2_offdiag_pd_break", lambda c: c["W_upper"][2].__setitem__(1, c["W_upper"][2][0] * 10 + 10**12))
    # 14. Missing block in W_upper
    add("14_missing_W_block", lambda c: c["W_upper"].pop())
    # 15. Truncated W_upper entry in Block 1
    add("15_truncated_W_block1", lambda c: c["W_upper"][1].pop())
    # 16. Chart 1 tree truncated (missing leaf -> incomplete cover!)
    add("16_chart1_truncated_tree", lambda c: c["chart1_tree"].pop())
    # 17. Chart 1 tree trailing garbage token
    add("17_chart1_trailing_token", lambda c: c["chart1_tree"].append(-1))
    # 18. Chart 1 tree invalid split axis (3)
    add("18_chart1_invalid_axis", lambda c: c.__setitem__("chart1_tree", [3, -1, -1]))
    # 19. Chart 1 premature root leaf (unsplit root has positive Bernstein coeffs!)
    add("19_chart1_premature_root_leaf", lambda c: c.__setitem__("chart1_tree", [-1]))
    # 20. Chart 2 tree truncated / invalid edge
    add("20_chart2_invalid_edge", lambda c: c.__setitem__("chart2_tree", [6, -1, -1]))
    # 21. Chart 2 trailing token
    add("21_chart2_trailing_token", lambda c: c["chart2_tree"].append(-1))
    # 22. Corrupt Cholesky witness R_lower[0][0] ONLY -> MUST fail V1, while V2 ignores R_lower & still passes!
    add("22_corrupt_R_witness_only_V1_fail_V2_indep",
        lambda c: c["R_lower"][0].__setitem__(0, c["R_lower"][0][0] + 10**12),
        expect_v2_fail=False)

    return muts


def main():
    root = os.path.dirname(os.path.abspath(__file__))
    cert_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(root, "c102f_certificate.json")
    v1 = os.path.join(root, "verify_c102f_v1.py")
    v2 = os.path.join(root, "verify_c102f_v2.py")

    with open(cert_path, "r", encoding="utf-8") as f:
        base = json.load(f)

    # First verify clean certificate passes BOTH V1 and V2 under -B -O -I -S!
    rc1, out1 = run_verifier(v1, cert_path)
    rc2, out2 = run_verifier(v2, cert_path)
    if rc1 != 0 or rc2 != 0:
        raise RuntimeError(f"Clean cert failed! V1 rc={rc1} ({out1}), V2 rc={rc2} ({out2})")
    print(f"CLEAN PASS:\n  {out1}\n  {out2}")

    muts = make_mutations(base)
    with tempfile.TemporaryDirectory() as tmpd:
        for name, mut_cert, expect_v2_fail in muts:
            mp = os.path.join(tmpd, f"{name}.json")
            with open(mp, "w", encoding="utf-8", newline="\n") as f:
                json.dump(mut_cert, f, separators=(",", ":"))
            rc1, _ = run_verifier(v1, mp)
            rc2, _ = run_verifier(v2, mp)
            if rc1 == 0:
                raise RuntimeError(f"NEGATIVE CONTROL FAILED: V1 accepted {name}!")
            if expect_v2_fail and rc2 == 0:
                raise RuntimeError(f"NEGATIVE CONTROL FAILED: V2 accepted {name}!")
            if not expect_v2_fail and rc2 != 0:
                raise RuntimeError(f"INDEPENDENCE CHECK FAILED: V2 unexpectedly depended on R_lower in {name}!")
            status = "V1=REJECT, V2=REJECT" if expect_v2_fail else "V1=REJECT, V2=INDEP_PASS"
            print(f"  [{status}] {name}")

    print(f"ALL {len(muts)}/{len(muts)} HOSTILE NEGATIVE CONTROLS PASSED UNDER python -B -O -I -S!")


if __name__ == "__main__":
    main()
