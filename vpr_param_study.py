#!/usr/bin/env python3
"""
VPR parameter study (points 1 & 2).
 A. Exact growth of the univariate RATIONAL degree of the Kerr permutation along a random line
    k(x) = a + b x  over a toy prime p = 3 (mod 4): recursion + exact polynomial check (gcd-reduced).
 B. Signature-size model vs. the real VPRSignatureScheme.signature_size().
 C. Table: (n, R) -> state bits, degree bits, constraints L, signature bytes; Poseidon-like x^17 model.
Usage: python3 vpr_param_study.py [--deep] [--e2e n,R]
"""
import argparse, math, random, time
import numpy as np

P = 1000003
assert P % 4 == 3 and all(P % d for d in range(2, 1001))
LOG2Q = 61

# ---------------- polynomial helpers over F_P (int64, ascending coefficients) ----------------
def ptrim(a):
    a = np.asarray(a, dtype=np.int64)
    nz = np.nonzero(a)[0]
    return a[:nz[-1] + 1] if len(nz) else np.zeros(1, dtype=np.int64)
def pdeg(a):
    a = ptrim(a); return -1 if (len(a) == 1 and a[0] == 0) else len(a) - 1
def padd(a, b):
    n = max(len(a), len(b)); r = np.zeros(n, dtype=np.int64); r[:len(a)] += a; r[:len(b)] += b
    return ptrim(r % P)
def psub(a, b):
    n = max(len(a), len(b)); r = np.zeros(n, dtype=np.int64); r[:len(a)] += a; r[:len(b)] -= b
    return ptrim(r % P)
def pscale(a, s): return ptrim((a * (int(s) % P)) % P)
def pmul(a, b): return ptrim(np.convolve(a, b) % P)
def pmod(a, b):
    a = ptrim(a).copy(); b = ptrim(b); db = len(b) - 1; inv = pow(int(b[-1]), P - 2, P)
    while pdeg(a) >= db:
        coef = (int(a[-1]) * inv) % P; sh = len(a) - 1 - db
        a[sh:sh + db + 1] = (a[sh:sh + db + 1] - coef * b) % P
        a = ptrim(a)
    return a
def pdivexact(a, g):
    a = ptrim(a).copy(); g = ptrim(g); dg = len(g) - 1; inv = pow(int(g[-1]), P - 2, P)
    if dg == 0: return ptrim((a * inv) % P)
    q = np.zeros(max(len(a) - dg, 1), dtype=np.int64)
    while pdeg(a) >= dg:
        coef = (int(a[-1]) * inv) % P; sh = len(a) - 1 - dg
        q[sh] = coef; a[sh:sh + dg + 1] = (a[sh:sh + dg + 1] - coef * g) % P; a = ptrim(a)
    assert pdeg(a) < 0, "inexact division"
    return ptrim(q)
def pgcd(a, b):
    a, b = ptrim(a), ptrim(b)
    while pdeg(b) >= 0:
        a, b = b, pmod(a, b)
    return a

# ---------------- exact rational Kerr rounds ----------------
def cauchy(n): return [[pow(i + n + j + 1, P - 2, P) for j in range(n)] for i in range(n)]

def exact_degrees(n, R, seed=1):
    rnd = random.Random(seed); M = cauchy(n)
    slits = []
    for _ in range(n):
        slits.append((np.array([rnd.randrange(P), rnd.randrange(1, P)], dtype=np.int64),
                      np.array([rnd.randrange(P), rnd.randrange(1, P)], dtype=np.int64),
                      np.array([1], dtype=np.int64)))
    for r in range(R):
        c = [(rnd.randrange(1, P), rnd.randrange(P)) for _ in range(n)]
        b = [(rnd.randrange(P), rnd.randrange(P)) for _ in range(n)]
        al = [rnd.randrange(1, P) for _ in range(n)]; be = [rnd.randrange(P) for _ in range(n)]
        sc = [(padd(pscale(Nr, c[j][0]), pscale(Ni, P - c[j][1])),
               padd(pscale(Ni, c[j][0]), pscale(Nr, c[j][1])), E) for j, (Nr, Ni, E) in enumerate(slits)]
        Dv = np.array([1], dtype=np.int64)
        for _, _, E in sc: Dv = pmul(Dv, E)
        cof = []
        for j in range(n):
            cj = np.array([1], dtype=np.int64)
            for k in range(n):
                if k != j: cj = pmul(cj, sc[k][2])
            cof.append(cj)
        Nv = []
        for i in range(n):
            re = np.zeros(1, dtype=np.int64); im = np.zeros(1, dtype=np.int64)
            for j in range(n):
                re = padd(re, pscale(pmul(sc[j][0], cof[j]), M[i][j]))
                im = padd(im, pscale(pmul(sc[j][1], cof[j]), M[i][j]))
            Nv.append((padd(re, pscale(Dv, b[i][0])), padd(im, pscale(Dv, b[i][1]))))
        Dv2 = pmul(Dv, Dv); Dv4 = pmul(Dv2, Dv2); out = []
        for j in range(n):
            re, im = Nv[j]
            T = padd(pscale(padd(pmul(re, re), pmul(im, im)), al[j]), pscale(Dv2, be[j]))
            T2 = pmul(T, T); A = psub(Dv4, T2); B = pscale(pmul(T, Dv2), 2)
            out.append((psub(pmul(re, A), pmul(im, B)), padd(pmul(re, B), pmul(im, A)), pmul(Dv, padd(Dv4, T2))))
        slits = []
        for (Nr, Ni, E) in out:                      # exact reduction of the rational function after each round
            g = pgcd(pgcd(E, Nr), Ni)
            slits.append((pdivexact(Nr, g), pdivexact(Ni, g), pdivexact(E, g)) if pdeg(g) > 0 else (Nr, Ni, E))
    res = []
    for (Nr, Ni, E) in (slits[0], slits[-1]):
        g = pgcd(pgcd(E, Nr), Ni)
        res.append((pdeg(Nr) - pdeg(g), pdeg(Ni) - pdeg(g), pdeg(E) - pdeg(g), pdeg(g)))
    return res

def predict(n, R):
    """(denominator degree e_R, numerator degree nu_R) assuming no cancellation."""
    e, nu = 0, 1
    for _ in range(R):
        nv = nu + (n - 1) * e; m = max(n * e, nv)
        e, nu = n * e + 4 * m, nv + 4 * m
    return e, nu

def predict_reduced(n, R):
    """Empirical law fitted on exact data (n=2,3,4): e_{r+1} = (2n+1) e_r + 4n, e_1 = 4  =>  e_R = 6 (2n+1)^(R-1) - 2; num = den+1."""
    e = 6 * (2 * n + 1) ** (R - 1) - 2
    return e, e + 1

def deg_bits(n, R):
    e, nu = predict_reduced(n, R); return math.log2(max(e, nu))

def rmin(n, bits=LOG2Q):
    R = 1
    while deg_bits(n, R) < bits: R += 1
    return R

# ---------------- signature size model (tau=11, depth 12) ----------------
def sig_bytes(L, tau=11, depth=12):
    m = L + 12
    return 16 + 32 + (tau - 1) * m * 8 + L * 8 + 2 * 3 * 24 + 2 * 24 + tau * (depth * 16 + 32)

def poseidon_like(t, d=17, RF=8):
    """x^d power-map design, d=17 is the smallest odd power permutation of F_Q, Q=2^61-1 (cost 5 mults)."""
    need = math.ceil(LOG2Q / math.log2(d)) + math.ceil(math.log(t, d)) + 1
    RP = max(0, math.ceil(1.075 * (need - RF)))
    sboxes = RF * t + RP
    return RF, RP, t + 5 * sboxes

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--deep", action="store_true"); ap.add_argument("--e2e", default="")
    args = ap.parse_args()

    print("A. Exact rational-degree growth (toy prime p=%d), reduced numerators/denominator, slits 0 and n-1" % P)
    plan = {2: 5, 3: 4, 4: 4}
    if args.deep: plan = {2: 6, 3: 5, 4: 5}
    for n, Rmax in plan.items():
        for R in range(1, Rmax + 1):
            t0 = time.time(); ex = exact_degrees(n, R); e, nu = predict_reduced(n, R); en, nn = predict(n, R)
            ok = all(d[2] == e and d[0] == nu and d[1] == nu and d[3] == 0 for d in ex)
            print(f"   n={n} R={R}: unreduced bound=({en},{nn})  fitted law=({e},{nu})  exact={[(d[2], d[0], d[1]) for d in ex]} common-factor-degree={[d[3] for d in ex]}  match={ok}  [{time.time()-t0:.1f}s]")

    print("\nB. Signature-size model check vs. real code")
    try:
        import vpr_vole_sig as S
        for n, R in ((4, 12), (3, 16), (2, 20)):
            sc = S.VPRSignatureScheme(n=n, rounds=R)
            print(f"   n={n} R={R}: L={sc.L}  code={sc.signature_size()}  model={sig_bytes(sc.L)}  match={sc.signature_size()==sig_bytes(sc.L)}")
    except Exception as ex:
        print("   (vpr_vole_sig not importable here:", ex, ")")

    print("\nC. Design table. degree-bits = log2 of max(num,den) degree of the OWF core P along a line; target >= 61 (field size)")
    print("   Kerr:  n  R  state-bits  deg-bits   L=3nR  sig-bytes")
    for n in (2, 3, 4):
        for R in sorted({rmin(n) , rmin(n) + 2}):
            print(f"          {n}  {R:2d}   {122*n:4d}      {deg_bits(n,R):6.1f}   {3*n*R:4d}    {sig_bytes(3*n*R):6d}")
    print(f"   Current v1.0: n=4 R=12: deg-bits={deg_bits(4,12):.1f}, L=144, sig={sig_bytes(144)}")
    print("   Per-round growth (deg-bits): " + ", ".join(f"n={n}: {deg_bits(n,30)-deg_bits(n,29):.2f}" for n in (2, 3, 4)))
    print("   Power-map x^17 (Poseidon-like, R_F=8, 5 mults/S-box, Poseidon-style interpolation bound + 7.5% on R_P):")
    print("          t  state-bits  R_F R_P    L     sig-bytes")
    for t in (4, 6, 8):
        RF, RP, L = poseidon_like(t)
        print(f"          {t}   {61*t:4d}       {RF}  {RP:2d}   {L:4d}    {sig_bytes(L):6d}")

    if args.e2e:
        n, R = map(int, args.e2e.split(","))
        import vpr_vole_sig as S
        sc = S.VPRSignatureScheme(n=n, rounds=R); sk, pk = sc.keygen()
        t0 = time.perf_counter(); sig = sc.sign(sk, pk, b"param-study"); ts = time.perf_counter() - t0
        t0 = time.perf_counter(); ok = sc.verify(pk, b"param-study", sig); tv = time.perf_counter() - t0
        print(f"\nE2E n={n} R={R}: L={sc.L} sig={len(sig)} B verify={ok} sign={ts*1e3:.0f} ms verify={tv*1e3:.0f} ms")

if __name__ == "__main__":
    main()
