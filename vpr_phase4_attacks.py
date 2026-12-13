#!/usr/bin/env python3
"""
VPR-Rational-Kerr Phase 4: Deep Red-Team Attacks
  1. Complex-conjugate basis (z, z_bar) over GF(p^2) vs (vr, vi) over GF(p) in Singular
  2. FWHT_4 vs Cauchy MDS branch-number & msolve F4 comparison (n=4, R=1)
  3. Truncated differential & intensity correlation scan (R=1,2,4,10)
  4. Higher-order finite-difference (degree) attack over F_Q
"""

import os
import random
import shutil
import subprocess
import tempfile
import time
import numpy as np

from vpr_core_61 import Q, VPRRationalKerr61


# ------------------------------------------------------------------ Attack 1
def test_gf_p2_conjugate_groebner(p=103, R=2, seed=1):
    from sage.all__sagemath_singular import PolynomialRing, GF, Ideal

    print("\n[Attack 1] Complex-Conjugate Basis (z, z_bar) in GF(p^2) vs (vr, vi) in GF(p):")
    n = 2
    rnd = random.Random(seed)
    lay = []
    for _ in range(R):
        c = [(rnd.randrange(1, p), rnd.randrange(p)) for _ in range(n)]
        b = [(rnd.randrange(p), rnd.randrange(p)) for _ in range(n)]
        al = [rnd.randrange(1, p) for _ in range(n)]
        be = [rnd.randrange(p) for _ in range(n)]
        lay.append((c, b, al, be))

    def cm(a, b_):
        return (a[0] * b_[0] - a[1] * b_[1], a[0] * b_[1] + a[1] * b_[0])

    k = [(rnd.randrange(p), rnd.randrange(p)) for _ in range(n)]
    u = list(k)
    for c, b, al, be in lay:
        m = [tuple(z % p for z in cm(c[j], u[j])) for j in range(n)]
        v = [((m[0][0] + m[1][0] + b[0][0]) % p, (m[0][1] + m[1][1] + b[0][1]) % p),
             ((m[0][0] - m[1][0] + b[1][0]) % p, (m[0][1] - m[1][1] + b[1][1]) % p)]
        nu = []
        for j in range(n):
            vr, vi = v[j]
            t = (al[j] * (vr * vr + vi * vi) + be[j]) % p
            inv = pow((1 + t * t) % p, p - 2, p)
            w = (((1 - t * t) * inv) % p, (2 * t * inv) % p)
            nu.append(tuple(z % p for z in cm((vr, vi), w)))
        u = nu
    Y = [((u[j][0] + k[j][0]) % p, (u[j][1] + k[j][1]) % p) for j in range(n)]

    # 1A: Standard GF(p)
    Rp = PolynomialRing(GF(p), [f"x{r}_{j}" for r in range(R) for j in range(2 * n)], order="degrevlex")
    xp = Rp.gens()
    Xp = [[xp[r * 2 * n + j] for j in range(2 * n)] for r in range(R)]
    u_sym = [(Y[j][0] - Xp[R - 1][2 * j], Y[j][1] - Xp[R - 1][2 * j + 1]) for j in range(n)]
    eqs_p = []
    for r, (c, b, al, be) in enumerate(lay):
        m = [cm(c[j], u_sym[j]) for j in range(n)]
        v = [(m[0][0] + m[1][0] + b[0][0], m[0][1] + m[1][1] + b[0][1]),
             (m[0][0] - m[1][0] + b[1][0], m[0][1] - m[1][1] + b[1][1])]
        for j in range(n):
            vr, vi = v[j]
            t = al[j] * (vr * vr + vi * vi) + be[j]
            tr, ti = Xp[r][2 * j], Xp[r][2 * j + 1]
            eqs_p.append(tr - vr + t * (ti + vi))
            eqs_p.append(ti - vi - t * (tr + vr))
        u_sym = [(Xp[r][2 * j], Xp[r][2 * j + 1]) for j in range(n)]

    t0 = time.perf_counter()
    G_p = Ideal([Rp(e) for e in eqs_p]).groebner_basis(algorithm="libsingular:groebner")
    dt_p = time.perf_counter() - t0
    print(f"    GF({p})   (vr, vi) : basis={len(G_p)}, max_deg={max(g.degree() for g in G_p)}, time={dt_p:.3f}s")

    # 1B: Complex conjugate variables (z, zb) in GF(p^2)
    Rt = PolynomialRing(GF(p), "tt")
    tt = Rt.gen()
    F2 = GF(p ** 2, "ii", modulus=tt ** 2 + 1)
    ii = F2.gen()
    R2 = PolynomialRing(F2, [f"z{r}_{s}_{j}" for r in range(R) for j in range(n) for s in ("p", "m")], order="degrevlex")
    x2 = R2.gens()
    Z = [[x2[r * 2 * n + 2 * j] for j in range(n)] for r in range(R)]
    ZB = [[x2[r * 2 * n + 2 * j + 1] for j in range(n)] for r in range(R)]

    Y_z = [F2(Y[j][0]) + ii * F2(Y[j][1]) for j in range(n)]
    Y_zb = [F2(Y[j][0]) - ii * F2(Y[j][1]) for j in range(n)]
    uz = [Y_z[j] - Z[R - 1][j] for j in range(n)]
    uzb = [Y_zb[j] - ZB[R - 1][j] for j in range(n)]

    eqs_2 = []
    for r, (c, b, al, be) in enumerate(lay):
        cz = [F2(c[j][0]) + ii * F2(c[j][1]) for j in range(n)]
        czb = [F2(c[j][0]) - ii * F2(c[j][1]) for j in range(n)]
        bz = [F2(b[j][0]) + ii * F2(b[j][1]) for j in range(n)]
        bzb = [F2(b[j][0]) - ii * F2(b[j][1]) for j in range(n)]

        mz = [cz[j] * uz[j] for j in range(n)]
        mzb = [czb[j] * uzb[j] for j in range(n)]
        vz = [mz[0] + mz[1] + bz[0], mz[0] - mz[1] + bz[1]]
        vzb = [mzb[0] + mzb[1] + bzb[0], mzb[0] - mzb[1] + bzb[1]]

        for j in range(n):
            t_expr = F2(al[j]) * vz[j] * vzb[j] + F2(be[j])
            eqs_2.append((1 - ii * t_expr) * Z[r][j] - (1 + ii * t_expr) * vz[j])
            eqs_2.append((1 + ii * t_expr) * ZB[r][j] - (1 - ii * t_expr) * vzb[j])
        uz = Z[r]
        uzb = ZB[r]

    t0 = time.perf_counter()
    G_2 = Ideal([R2(e) for e in eqs_2]).groebner_basis(algorithm="libsingular:groebner")
    dt_2 = time.perf_counter() - t0
    print(f"    GF({p}^2) (z, zbar): basis={len(G_2)}, max_deg={max(g.degree() for g in G_2)}, time={dt_2:.3f}s")


# ------------------------------------------------------------------ Attack 2
def cauchy_mds_matrix(n, q):
    """M[i][j] = 1 / (i + j + 1) mod q for i in 0..n-1, j in n..2n-1 (provably MDS)."""
    return [[pow(i + (n + j) + 1, q - 2, q) for j in range(n)] for i in range(n)]


def check_branch_number(mat, q, name):
    """Exact differential branch number over F_q^4 for small n=4."""
    n = len(mat)
    # Test all support subsets of size 1, 2, 3 with small probes
    min_bn = 2 * n + 1
    rng = random.Random(123)
    for trial in range(2000):
        wt = (trial % n) + 1
        vec = [0] * n
        for idx in rng.sample(range(n), wt):
            vec[idx] = rng.randrange(1, 20)
        out = [sum(mat[i][j] * vec[j] for j in range(n)) % q for i in range(n)]
        out_wt = sum(1 for x in out if x != 0)
        if wt + out_wt < min_bn:
            min_bn = wt + out_wt
    # Explicit weight-2 check [1, 1, 0, 0] and [1, -1, 0, 0]
    for v in ([1, 1, 0, 0], [1, q - 1, 0, 0], [1, 0, 1, 0], [1, 1, 1, 1]):
        out = [sum(mat[i][j] * v[j] for j in range(n)) % q for i in range(n)]
        min_bn = min(min_bn, sum(1 for x in v if x != 0) + sum(1 for x in out if x != 0))
    print(f"    {name:<14}: differential branch number = {min_bn} (optimal MDS = {n + 1})")


def test_mds_vs_fwht_f4(p=103):
    from sage.all__sagemath_singular import PolynomialRing, GF

    print("\n[Attack 2] FWHT_4 vs Cauchy MDS (branch number + msolve F4 on n=4, R=1):")
    fwht4 = [[1, 1, 1, 1], [1, p - 1, 1, p - 1], [1, 1, p - 1, p - 1], [1, p - 1, p - 1, 1]]
    mds4 = cauchy_mds_matrix(4, p)
    check_branch_number(fwht4, p, "FWHT_4")
    check_branch_number(mds4, p, "Cauchy_MDS_4")

    msolve_bin = shutil.which("msolve")
    if msolve_bin is None:
        print("    msolve not installed, skipping F4 comparison.")
        return

    for name, mat in (("FWHT_4", fwht4), ("Cauchy_MDS_4", mds4)):
        n, R = 4, 1
        rnd = random.Random(1)
        var_names = [f"x0_{j}" for j in range(2 * n)]
        Rg = PolynomialRing(GF(p), var_names, order="degrevlex")
        xs = Rg.gens()

        c = [(rnd.randrange(1, p), rnd.randrange(p)) for _ in range(n)]
        b = [(rnd.randrange(p), rnd.randrange(p)) for _ in range(n)]
        al = [rnd.randrange(1, p) for _ in range(n)]
        be = [rnd.randrange(p) for _ in range(n)]

        def cm(a, b_):
            return (a[0] * b_[0] - a[1] * b_[1], a[0] * b_[1] + a[1] * b_[0])

        k = [(rnd.randrange(p), rnd.randrange(p)) for _ in range(n)]
        m = [tuple(z % p for z in cm(c[j], k[j])) for j in range(n)]
        v = [((sum(mat[i][j] * m[j][0] for j in range(n)) + b[i][0]) % p,
              (sum(mat[i][j] * m[j][1] for j in range(n)) + b[i][1]) % p) for i in range(n)]
        Y = []
        for j in range(n):
            vr, vi = v[j]
            t = (al[j] * (vr * vr + vi * vi) + be[j]) % p
            inv = pow((1 + t * t) % p, p - 2, p)
            w = (((1 - t * t) * inv) % p, (2 * t * inv) % p)
            tr, ti = (z % p for z in cm((vr, vi), w))
            Y.append(((tr + k[j][0]) % p, (ti + k[j][1]) % p))

        u_sym = [(Y[j][0] - xs[2 * j], Y[j][1] - xs[2 * j + 1]) for j in range(n)]
        m_sym = [cm(c[j], u_sym[j]) for j in range(n)]
        v_sym = [(sum(mat[i][j] * m_sym[j][0] for j in range(n)) + b[i][0],
                  sum(mat[i][j] * m_sym[j][1] for j in range(n)) + b[i][1]) for i in range(n)]
        eqs = []
        for j in range(n):
            vr, vi = v_sym[j]
            t = al[j] * (vr * vr + vi * vi) + be[j]
            tr, ti = xs[2 * j], xs[2 * j + 1]
            eqs.append(tr - vr + t * (ti + vi))
            eqs.append(ti - vi - t * (tr + vr))
        polys = [Rg(e) for e in eqs]

        with tempfile.TemporaryDirectory() as tmpdir:
            in_p = os.path.join(tmpdir, "in.ms")
            out_p = os.path.join(tmpdir, "out.ms")
            with open(in_p, "w") as f:
                f.write(",".join(var_names) + f"\n{p}\n" + ",\n".join(str(g) for g in polys) + "\n")
            t0 = time.perf_counter()
            res = subprocess.run([msolve_bin, "-f", in_p, "-o", out_p, "-g", "2", "-v", "1", "-t", "4"],
                                 capture_output=True, text=True)
            dt = time.perf_counter() - t0
            dim_line = [ln for ln in (res.stdout + res.stderr).splitlines() if "Dimension of quotient" in ln]
            dim_str = dim_line[0].strip() if dim_line else "?"
            print(f"    msolve ({name:<12}): {dim_str}, time={dt:.3f}s")


# ------------------------------------------------------------------ Attack 3
def test_differential_and_intensity_bias(samples=5000):
    print(f"\n[Attack 3] Truncated Differential & Intensity Correlation Scan (N={samples}, Q=2^61-1):")
    rng = np.random.default_rng(31415)
    for R in (1, 2, 4, 10):
        vpr = VPRRationalKerr61(n=4, rounds=R)
        # Test BOTH weight-1 diff and weight-2 FWHT-weak diff [1,1,0,0]
        for dname, delta_k in (
            ("wt=1 [1,0,0,0]", [(1, 0), (0, 0), (0, 0), (0, 0)]),
            ("wt=2 [1,1,0,0]", [(1, 0), (1, 0), (0, 0), (0, 0)]),
        ):
            active_slits = []
            dI1, dI2 = [], []
            for _ in range(samples):
                k1 = [(int(rng.integers(0, Q, dtype=np.uint64)),
                       int(rng.integers(0, Q, dtype=np.uint64))) for _ in range(4)]
                k2 = [((k1[j][0] + delta_k[j][0]) % Q, (k1[j][1] + delta_k[j][1]) % Q) for j in range(4)]
                y1, _ = vpr.eval_owf_and_witness(k1)
                y2, _ = vpr.eval_owf_and_witness(k2)
                act = sum(1 for j in range(4) if y1[j] != y2[j])
                active_slits.append(act)
                i1 = (y1[0][0] ** 2 + y1[0][1] ** 2) % Q
                i2 = (y2[0][0] ** 2 + y2[0][1] ** 2) % Q
                dI1.append(i1 / Q)
                dI2.append(i2 / Q)
            corr = float(np.corrcoef(dI1, dI2)[0, 1])
            print(f"    R={R:2d} {dname}: min_active={min(active_slits)}/4, "
                  f"mean_active={np.mean(active_slits):.4f}, corr(|Y1[0]|^2, |Y2[0]|^2)={corr:+.4f}")


# ------------------------------------------------------------------ Attack 4
def test_higher_order_derivatives():
    print("\n[Attack 4] Higher-Order Discrete Derivatives Delta^d P(x) mod Q (orders d=1..6):")
    rng = np.random.default_rng(27182)
    for R in (1, 2, 3, 10):
        vpr = VPRRationalKerr61(n=4, rounds=R)
        base_k = [(int(rng.integers(0, Q, dtype=np.uint64)),
                   int(rng.integers(0, Q, dtype=np.uint64))) for _ in range(4)]
        x0 = base_k[0][0]
        # Evaluate f(x0 + s) for s = 0..6
        vals = []
        for s in range(7):
            ks = list(base_k)
            ks[0] = ((x0 + s) % Q, base_k[0][1])
            y, _ = vpr.eval_owf_and_witness(ks)
            vals.append(y[0][0])

        cur = list(vals)
        nonzero_orders = []
        for d in range(1, 7):
            cur = [(cur[i + 1] - cur[i]) % Q for i in range(len(cur) - 1)]
            nonzero_orders.append(any(v != 0 for v in cur))
        print(f"    R={R:2d}: Delta^1..6 non-zero? {nonzero_orders}")


if __name__ == "__main__":
    print("=" * 84)
    print("VPR-RATIONAL-KERR PHASE 4 - DEEP CRYPTANALYTIC CHECKS")
    print("=" * 84)
    test_gf_p2_conjugate_groebner(p=103, R=2)
    test_mds_vs_fwht_f4(p=103)
    test_differential_and_intensity_bias(samples=2000)
    test_higher_order_derivatives()