#!/usr/bin/env python3
"""
VPR-Rational-Kerr Groebner-Basis Benchmark (n=2 slits)

Compares:
  - Formulations : 'cubic' (4*R vars, deg 3) vs 'quad' (6*R vars with auxiliary t, deg 2)
  - Extra eqs    : False vs True (explicit quadratic intensity conservation)
  - Solvers      : Singular 'groebner', Singular 'slimgb', and external F4 'msolve' (if installed)

Each (R, formulation, extra, solver) case runs in an isolated subprocess so timeouts
never corrupt Singular's C basering state.
"""

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
import time
import random


def build_and_solve_worker(p, R, formulation, extra, algo, seed, threads):
    from sage.all__sagemath_singular import PolynomialRing, GF, Ideal

    rnd = random.Random(seed)
    n = 2

    var_names = [f"x{r}_{j}" for r in range(R) for j in range(2 * n)]
    if formulation == "quad":
        var_names += [f"t{r}_{j}" for r in range(R) for j in range(n)]

    Rg = PolynomialRing(GF(p), var_names, order="degrevlex")
    xs = Rg.gens()
    X = [[xs[r * 2 * n + j] for j in range(2 * n)] for r in range(R)]
    T = []
    if formulation == "quad":
        offset = R * 2 * n
        T = [[xs[offset + r * n + j] for j in range(n)] for r in range(R)]

    # Public round parameters
    lay = []
    for _ in range(R):
        c = [(rnd.randrange(1, p), rnd.randrange(p)) for _ in range(n)]
        b = [(rnd.randrange(p), rnd.randrange(p)) for _ in range(n)]
        al = [rnd.randrange(1, p) for _ in range(n)]
        be = [rnd.randrange(p) for _ in range(n)]
        lay.append((c, b, al, be))

    def cm(a, b_):
        return (a[0] * b_[0] - a[1] * b_[1], a[0] * b_[1] + a[1] * b_[0])

    # Numeric forward pass (also records true witness for sanity check)
    k = [(rnd.randrange(p), rnd.randrange(p)) for _ in range(n)]
    u = [(a % p, b_ % p) for a, b_ in k]
    x_true = []
    t_true = []
    for c, b, al, be in lay:
        m = [tuple(z % p for z in cm(c[j], u[j])) for j in range(n)]
        v = [
            ((m[0][0] + m[1][0] + b[0][0]) % p, (m[0][1] + m[1][1] + b[0][1]) % p),
            ((m[0][0] - m[1][0] + b[1][0]) % p, (m[0][1] - m[1][1] + b[1][1]) % p),
        ]
        nu = []
        for j in range(n):
            vr, vi = v[j]
            t_val = (al[j] * (vr * vr + vi * vi) + be[j]) % p
            t_true.append(t_val)
            inv = pow((1 + t_val * t_val) % p, p - 2, p)
            w = (((1 - t_val * t_val) * inv) % p, (2 * t_val * inv) % p)
            tr, ti = (z % p for z in cm((vr, vi), w))
            x_true.extend([tr, ti])
            nu.append((tr, ti))
        u = nu

    Y = [((u[j][0] + k[j][0]) % p, (u[j][1] + k[j][1]) % p) for j in range(n)]
    true_pt = x_true + (t_true if formulation == "quad" else [])

    # Build symbolic polynomial system
    last = X[R - 1]
    u_sym = [(Y[j][0] - last[2 * j], Y[j][1] - last[2 * j + 1]) for j in range(n)]
    eqs = []
    for r, (c, b, al, be) in enumerate(lay):
        m = [cm(c[j], u_sym[j]) for j in range(n)]
        v = [
            (m[0][0] + m[1][0] + b[0][0], m[0][1] + m[1][1] + b[0][1]),
            (m[0][0] - m[1][0] + b[1][0], m[0][1] - m[1][1] + b[1][1]),
        ]
        for j in range(n):
            vr, vi = v[j]
            tr, ti = X[r][2 * j], X[r][2 * j + 1]
            if formulation == "cubic":
                t_expr = al[j] * (vr * vr + vi * vi) + be[j]
                eqs.append(tr - vr + t_expr * (ti + vi))
                eqs.append(ti - vi - t_expr * (tr + vr))
            else:
                t_var = T[r][j]
                eqs.append(t_var - al[j] * (vr * vr + vi * vi) - be[j])
                eqs.append(tr - vr + t_var * (ti + vi))
                eqs.append(ti - vi - t_var * (tr + vr))
            if extra:
                eqs.append(tr * tr + ti * ti - (vr * vr + vi * vi))
        u_sym = [(X[r][2 * j], X[r][2 * j + 1]) for j in range(n)]

    polys = [Rg(e) for e in eqs]
    for g in polys:
        if g(*true_pt) != 0:
            raise AssertionError("Bug in symbolic system: planted root failed!")

    if algo == "msolve":
        msolve_bin = shutil.which("msolve")
        if msolve_bin is None:
            print("SKIP (msolve binary not installed)")
            return
        with tempfile.TemporaryDirectory() as tmpdir:
            in_path = os.path.join(tmpdir, "in.ms")
            out_path = os.path.join(tmpdir, "out.ms")
            with open(in_path, "w") as f:
                f.write(",".join(var_names) + "\n")
                f.write(f"{p}\n")
                f.write(",\n".join(str(g) for g in polys) + "\n")
            t0 = time.perf_counter()
            res = subprocess.run(
                [msolve_bin, "-f", in_path, "-o", out_path, "-t", str(threads)],
                capture_output=True, text=True
            )
            dt = time.perf_counter() - t0
            if res.returncode != 0:
                print(f"ERROR (rc={res.returncode}): {res.stderr.strip()}")
                return
            with open(out_path) as f:
                txt = f.read().strip()
            dim0 = not txt.startswith("[-1]") and not txt.startswith("[1,")
            print(f"SOLVED (msolve F4) dim0={dim0} out_bytes={len(txt)} time={dt:.2f}s")
        return

    # Singular backends: 'groebner' or 'slimgb'
    I = Ideal(polys)
    t0 = time.perf_counter()
    G = I.groebner_basis(algorithm=f"libsingular:{algo}")
    dt = time.perf_counter() - t0

    max_deg = max(g.degree() for g in G)
    # Fast dim=0 check via pure-power leading monomials (avoids calling Singular 'std')
    pure_vars = set()
    for g in G:
        exps = g.lm().exponents()[0]
        nz = [idx for idx, e in enumerate(exps) if e > 0]
        if len(nz) == 1:
            pure_vars.add(nz[0])
    dim0 = (len(pure_vars) == len(xs))
    root_ok = all(g(*true_pt) == 0 for g in G)
    print(f"basis={len(G)} max_deg={max_deg} dim0={dim0} root_ok={root_ok} time={dt:.2f}s")


def main():
    ap = argparse.ArgumentParser(description="VPR Groebner Benchmark")
    ap.add_argument("--p", type=int, default=103)
    ap.add_argument("--rounds", default="1,2,3")
    ap.add_argument("--forms", default="cubic,quad")
    ap.add_argument("--extras", default="0,1")
    ap.add_argument("--algos", default="groebner,slimgb,msolve")
    ap.add_argument("--tmax", type=int, default=120, help="Timeout per case in seconds")
    ap.add_argument("--threads", type=int, default=4, help="Threads for msolve")
    ap.add_argument("--seed", type=int, default=1)
    # Internal worker flags
    ap.add_argument("--worker", action="store_true")
    ap.add_argument("--form", default="cubic")
    ap.add_argument("--extra", type=int, default=0)
    ap.add_argument("--algo", default="slimgb")
    ap.add_argument("--R", type=int, default=1)
    args = ap.parse_args()

    if args.worker:
        build_and_solve_worker(
            args.p, args.R, args.form, bool(args.extra),
            args.algo, args.seed, args.threads
        )
        return

    rounds = [int(x) for x in args.rounds.split(",") if x.strip()]
    forms = [x.strip() for x in args.forms.split(",") if x.strip()]
    extras = [int(x) for x in args.extras.split(",") if x.strip()]
    algos = [x.strip() for x in args.algos.split(",") if x.strip()]

    has_msolve = shutil.which("msolve") is not None
    print("=" * 96)
    print(f"VPR-RATIONAL-KERR GROEBNER BENCHMARK (p={args.p}, tmax={args.tmax}s, msolve={'YES' if has_msolve else 'NO'})")
    print("=" * 96)

    for R in rounds:
        for form in forms:
            nvars = (4 if form == "cubic" else 6) * R
            for ex in extras:
                for algo in algos:
                    if algo == "msolve" and not has_msolve:
                        continue
                    label = f"R={R} form={form:<5} vars={nvars:<2} extra={bool(ex)!s:<5} algo={algo:<8}"
                    cmd = [
                        sys.executable, __file__, "--worker",
                        "--p", str(args.p), "--R", str(R),
                        "--form", form, "--extra", str(ex),
                        "--algo", algo, "--seed", str(args.seed),
                        "--threads", str(args.threads),
                    ]
                    try:
                        res = subprocess.run(cmd, timeout=args.tmax, capture_output=True, text=True)
                        if res.returncode == 0:
                            print(f"{label} -> {res.stdout.strip()}", flush=True)
                        else:
                            err = res.stderr.strip().splitlines()[-1] if res.stderr.strip() else "error"
                            print(f"{label} -> FAIL ({err})", flush=True)
                    except subprocess.TimeoutExpired:
                        print(f"{label} -> TIMEOUT >{args.tmax}s", flush=True)


if __name__ == "__main__":
    main()