#!/usr/bin/env python3
"""
VPR-Rational-Kerr F4 (msolve) Scaling Benchmark for n=2 vs n=4 slits.
Streams msolve -g 2 -v 2 output live so every F4 Macaulay matrix degree is visible.
"""

import argparse
import os
import random
import shutil
import subprocess
import tempfile
import time
from sage.all__sagemath_singular import PolynomialRing, GF


def cm(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def fwht_pairs(vec, p=None):
    a = list(vec)
    n = len(a)
    h = 1
    while h < n:
        for i in range(0, n, h * 2):
            for j in range(i, i + h):
                xr, xi = a[j]
                yr, yi = a[j + h]
                if p is None:
                    a[j] = (xr + yr, xi + yi)
                    a[j + h] = (xr - yr, xi - yi)
                else:
                    a[j] = ((xr + yr) % p, (xi + yi) % p)
                    a[j + h] = ((xr - yr) % p, (xi - yi) % p)
        h *= 2
    return a


def run_case(p, n, R, seed=1, threads=4, tmax=300):
    msolve_bin = shutil.which("msolve")
    if msolve_bin is None:
        raise RuntimeError("msolve binary not found on PATH")

    assert (n & (n - 1)) == 0
    rnd = random.Random(seed)
    var_names = [f"x{r}_{j}" for r in range(R) for j in range(2 * n)]
    Rg = PolynomialRing(GF(p), var_names, order="degrevlex")
    xs = Rg.gens()
    X = [[xs[r * 2 * n + j] for j in range(2 * n)] for r in range(R)]

    lay = []
    for _ in range(R):
        c = [(rnd.randrange(1, p), rnd.randrange(p)) for _ in range(n)]
        b = [(rnd.randrange(p), rnd.randrange(p)) for _ in range(n)]
        al = [rnd.randrange(1, p) for _ in range(n)]
        be = [rnd.randrange(p) for _ in range(n)]
        lay.append((c, b, al, be))

    # Numeric forward pass
    k = [(rnd.randrange(p), rnd.randrange(p)) for _ in range(n)]
    u = list(k)
    x_true = []
    for c, b, al, be in lay:
        m = [tuple(z % p for z in cm(c[j], u[j])) for j in range(n)]
        v = fwht_pairs(m, p=p)
        v = [((v[j][0] + b[j][0]) % p, (v[j][1] + b[j][1]) % p) for j in range(n)]
        nu = []
        for j in range(n):
            vr, vi = v[j]
            t_val = (al[j] * (vr * vr + vi * vi) + be[j]) % p
            inv = pow((1 + t_val * t_val) % p, p - 2, p)
            w = (((1 - t_val * t_val) * inv) % p, (2 * t_val * inv) % p)
            tr, ti = (z % p for z in cm((vr, vi), w))
            x_true.extend([tr, ti])
            nu.append((tr, ti))
        u = nu

    Y = [((u[j][0] + k[j][0]) % p, (u[j][1] + k[j][1]) % p) for j in range(n)]

    # Symbolic system
    last = X[R - 1]
    u_sym = [(Y[j][0] - last[2 * j], Y[j][1] - last[2 * j + 1]) for j in range(n)]
    eqs = []
    for r, (c, b, al, be) in enumerate(lay):
        m = [cm(c[j], u_sym[j]) for j in range(n)]
        v = fwht_pairs(m, p=None)
        v = [(v[j][0] + b[j][0], v[j][1] + b[j][1]) for j in range(n)]
        for j in range(n):
            vr, vi = v[j]
            t_expr = al[j] * (vr * vr + vi * vi) + be[j]
            tr, ti = X[r][2 * j], X[r][2 * j + 1]
            eqs.append(tr - vr + t_expr * (ti + vi))
            eqs.append(ti - vi - t_expr * (tr + vr))
        u_sym = [(X[r][2 * j], X[r][2 * j + 1]) for j in range(n)]

    polys = [Rg(e) for e in eqs]
    assert all(g(*x_true) == 0 for g in polys), "Planted solution mismatch!"

    print("\n" + "=" * 90)
    print(f"CASE: n={n} slits, R={R} rounds, vars={len(var_names)}, p={p}")
    print("=" * 90, flush=True)

    with tempfile.TemporaryDirectory() as tmpdir:
        in_path = os.path.join(tmpdir, "in.ms")
        out_path = os.path.join(tmpdir, "out.ms")
        with open(in_path, "w") as f:
            f.write(",".join(var_names) + "\n")
            f.write(f"{p}\n")
            f.write(",\n".join(str(g) for g in polys) + "\n")

        t0 = time.perf_counter()
        try:
            subprocess.run(
                [msolve_bin, "-f", in_path, "-o", out_path, "-g", "2", "-v", "2", "-t", str(threads)],
                timeout=tmax, check=True
            )
            print(f"--> FINISHED in {time.perf_counter() - t0:.2f}s", flush=True)
        except subprocess.TimeoutExpired:
            print(f"--> TIMEOUT > {tmax}s", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--p", type=int, default=103)
    ap.add_argument("--tmax", type=int, default=300)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    run_case(args.p, n=2, R=2, seed=args.seed, threads=args.threads, tmax=args.tmax)
    run_case(args.p, n=4, R=1, seed=args.seed, threads=args.threads, tmax=args.tmax)
    run_case(args.p, n=4, R=2, seed=args.seed, threads=args.threads, tmax=args.tmax)