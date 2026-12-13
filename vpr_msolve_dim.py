#!/usr/bin/env python3
"""
Quotient dimension (number of solutions) of the VPR-Rational-Kerr OWF system over F_p for given (n, R), via msolve (F4, -g 2).
Usage:  python3 vpr_msolve_dim.py --p 103 --cases 2:1,2:2,3:1,3:2 --tmax 300
Needs: msolve in PATH and sagemath-singular (same environment as vpr_groebner_*.py).
"""
import argparse, os, random, shutil, subprocess, tempfile, time
from vpr_core_61 import cauchy_mds_matrix


def build(n, R, p, seed=1):
    from sage.all__sagemath_singular import PolynomialRing, GF
    rnd = random.Random(seed)
    var_names = [f"x{r}_{j}" for r in range(R) for j in range(2 * n)]
    Rg = PolynomialRing(GF(p), var_names, order="degrevlex")
    xs = Rg.gens()
    X = [[xs[r * 2 * n + j] for j in range(2 * n)] for r in range(R)]
    mat = cauchy_mds_matrix(n, p)
    lay = [([(rnd.randrange(1, p), rnd.randrange(p)) for _ in range(n)],
            [(rnd.randrange(p), rnd.randrange(p)) for _ in range(n)],
            [rnd.randrange(1, p) for _ in range(n)],
            [rnd.randrange(p) for _ in range(n)]) for _ in range(R)]

    def cm(a, b_):
        return (a[0] * b_[0] - a[1] * b_[1], a[0] * b_[1] + a[1] * b_[0])

    k = [(rnd.randrange(p), rnd.randrange(p)) for _ in range(n)]
    u = list(k)
    for c, b, al, be in lay:
        m = [tuple(z % p for z in cm(c[j], u[j])) for j in range(n)]
        v = [((sum(mat[i][j] * m[j][0] for j in range(n)) + b[i][0]) % p,
              (sum(mat[i][j] * m[j][1] for j in range(n)) + b[i][1]) % p) for i in range(n)]
        nu = []
        for j in range(n):
            vr, vi = v[j]
            t = (al[j] * (vr * vr + vi * vi) + be[j]) % p
            inv = pow((1 + t * t) % p, p - 2, p)
            w = (((1 - t * t) * inv) % p, (2 * t * inv) % p)
            nu.append(tuple(z % p for z in cm((vr, vi), w)))
        u = nu
    Y = [((u[j][0] + k[j][0]) % p, (u[j][1] + k[j][1]) % p) for j in range(n)]

    u_sym = [(Y[j][0] - X[R - 1][2 * j], Y[j][1] - X[R - 1][2 * j + 1]) for j in range(n)]
    eqs = []
    for r, (c, b, al, be) in enumerate(lay):
        m_sym = [cm(c[j], u_sym[j]) for j in range(n)]
        v_sym = [(sum(mat[i][j] * m_sym[j][0] for j in range(n)) + b[i][0],
                  sum(mat[i][j] * m_sym[j][1] for j in range(n)) + b[i][1]) for i in range(n)]
        for j in range(n):
            vr, vi = v_sym[j]
            t = al[j] * (vr * vr + vi * vi) + be[j]
            tr, ti = X[r][2 * j], X[r][2 * j + 1]
            eqs.append(tr - vr + t * (ti + vi))
            eqs.append(ti - vi - t * (tr + vr))
        u_sym = [(X[r][2 * j], X[r][2 * j + 1]) for j in range(n)]
    return var_names, [Rg(e) for e in eqs]


def run(var_names, polys, p, tmax):
    exe = shutil.which("msolve")
    with tempfile.TemporaryDirectory() as d:
        inp, out = os.path.join(d, "in.ms"), os.path.join(d, "out.ms")
        with open(inp, "w") as f:
            f.write(",".join(var_names) + f"\n{p}\n" + ",\n".join(str(g) for g in polys) + "\n")
        t0 = time.perf_counter()
        try:
            res = subprocess.run([exe, "-f", inp, "-o", out, "-g", "2", "-v", "1", "-t", "4"],
                                 capture_output=True, text=True, timeout=tmax)
        except subprocess.TimeoutExpired:
            return None, time.perf_counter() - t0
        dt = time.perf_counter() - t0
        for ln in (res.stdout + res.stderr).splitlines():
            if "Dimension of quotient" in ln:
                return int(ln.split(":")[1].split(",")[0]), dt
        return -1, dt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--p", type=int, default=103)
    ap.add_argument("--cases", default="2:1,2:2,3:1,3:2")
    ap.add_argument("--tmax", type=int, default=300)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    if shutil.which("msolve") is None:
        raise SystemExit("msolve not found in PATH")
    prev = {}
    for case in a.cases.split(","):
        n, R = map(int, case.split(":"))
        vn, ps = build(n, R, a.p, a.seed)
        dim, dt = run(vn, ps, a.p, a.tmax)
        if dim is None:
            print(f"n={n} R={R} vars={2*n*R}: TIMEOUT > {a.tmax}s", flush=True); continue
        ratio = f"  x{dim/prev[n]:.1f} vs R-1" if n in prev and dim > 0 else ""
        print(f"n={n} R={R} vars={2*n*R}: dim={dim}  time={dt:.2f}s{ratio}", flush=True)
        if dim > 0: prev[n] = dim


if __name__ == "__main__":
    main()