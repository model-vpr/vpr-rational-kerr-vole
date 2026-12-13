#!/usr/bin/env python3
"""
VPR-Rational-Kerr Core v1.0 over Q = 2^61 - 1 (Mersenne prime, Q % 4 == 3)
  - Optimal Cauchy MDS 4x4 linear mixing (differential branch number = 5)
  - Rational Cayley-Kerr self-phase modulation over F_Q[i]
  - F_{Q^3} extension-field arithmetic for VOLE-in-the-Head (|F_{Q^3}| ~ 2^183)
  - Symbolic R1CS quadratic constraint builder (L = 3*n*R, M = 3*n*R)
"""

import hashlib
import secrets
import time
import numpy as np

Q = (1 << 61) - 1  # 2305843009213693951, prime, Q % 4 == 3, Q % 3 == 1


def find_noncube(q=Q):
    e = (q - 1) // 3
    c = 2
    while True:
        if pow(c, e, q) != 1:
            return c
        c += 1


C3 = find_noncube(Q)


def cauchy_mds_matrix(n, q=Q):
    """Provably MDS matrix over F_q: M[i][j] = 1 / (i + n + j + 1) mod q."""
    return [[pow(i + n + j + 1, q - 2, q) for j in range(n)] for i in range(n)]


# ---- Extension field F_{Q^3} = F_Q[X] / (X^3 - C3) ----
def ext_add(a, b):
    return ((a[0] + b[0]) % Q, (a[1] + b[1]) % Q, (a[2] + b[2]) % Q)


def ext_sub(a, b):
    return ((a[0] - b[0]) % Q, (a[1] - b[1]) % Q, (a[2] - b[2]) % Q)


def ext_mul(a, b):
    a0, a1, a2 = a
    b0, b1, b2 = b
    t0 = (a0 * b0 + C3 * (a1 * b2 + a2 * b1)) % Q
    t1 = (a0 * b1 + a1 * b0 + C3 * (a2 * b2)) % Q
    t2 = (a0 * b2 + a1 * b1 + a2 * b0) % Q
    return (t0, t1, t2)


def ext_scale(s, a):
    s %= Q
    return ((s * a[0]) % Q, (s * a[1]) % Q, (s * a[2]) % Q)


# ---- Symbolic Affine Linear Form over F_Q^L ----
class LinExpr:
    __slots__ = ("const", "coeffs")

    def __init__(self, const=0, coeffs=None):
        self.const = const % Q
        self.coeffs = {} if coeffs is None else {k: v % Q for k, v in coeffs.items() if v % Q != 0}

    @classmethod
    def var(cls, idx, coeff=1):
        return cls(0, {idx: coeff})

    def __add__(self, other):
        if isinstance(other, int):
            return LinExpr(self.const + other, self.coeffs)
        out = dict(self.coeffs)
        for k, v in other.coeffs.items():
            nv = (out.get(k, 0) + v) % Q
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
        return LinExpr(self.const + other.const, out)

    def __sub__(self, other):
        if isinstance(other, int):
            return LinExpr(self.const - other, self.coeffs)
        out = dict(self.coeffs)
        for k, v in other.coeffs.items():
            nv = (out.get(k, 0) - v) % Q
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
        return LinExpr(self.const - other.const, out)

    def scale(self, s):
        s %= Q
        if s == 0:
            return LinExpr(0, {})
        return LinExpr((self.const * s) % Q, {k: (v * s) % Q for k, v in self.coeffs.items()})

    def eval_scalar(self, w):
        acc = self.const
        for idx, c in self.coeffs.items():
            acc = (acc + c * w[idx]) % Q
        return acc

    def eval_vole_V(self, V):
        v0 = v1 = v2 = 0
        for idx, c in self.coeffs.items():
            V_i = V[idx]
            v0 += c * V_i[0]
            v1 += c * V_i[1]
            v2 += c * V_i[2]
        return (v0 % Q, v1 % Q, v2 % Q)

    def eval_vole_Q(self, Q_vec, delta):
        q0 = self.const * delta[0]
        q1 = self.const * delta[1]
        q2 = self.const * delta[2]
        for idx, c in self.coeffs.items():
            Qi = Q_vec[idx]
            q0 += c * Qi[0]
            q1 += c * Qi[1]
            q2 += c * Qi[2]
        return (q0 % Q, q1 % Q, q2 % Q)


def _derive_field_elems(seed_bytes, label, count):
    """Unbiased rejection sampling of count elements in [0, Q) from SHAKE256."""
    xof = hashlib.shake_256(label + seed_bytes).digest(8 * (count + 8))
    out = []
    pos = 0
    mask = (1 << 61) - 1
    while len(out) < count:
        if pos + 8 > len(xof):
            xof += hashlib.shake_256(label + seed_bytes + pos.to_bytes(4, "little")).digest(8 * 16)
        val = int.from_bytes(xof[pos:pos + 8], "little") & mask
        pos += 8
        if val < Q:
            out.append(val)
    return out


class VPRRationalKerr61:
    def __init__(self, n=4, rounds=12, domain_seed=b"VPR-RATIONAL-KERR-61-V1.0"):
        self.q = Q
        self.n = n
        self.rounds = rounds
        self.domain_seed = domain_seed
        self.mds = cauchy_mds_matrix(n, Q)

        # Nothing-up-my-sleeve public round constants derived from domain_seed
        elems = _derive_field_elems(domain_seed, b"CONST", rounds * n * 6)
        idx = 0
        self.layers = []
        for _ in range(rounds):
            c = []
            for _ in range(n):
                re = elems[idx] or 1
                im = elems[idx + 1]
                idx += 2
                c.append((re, im))
            b = []
            for _ in range(n):
                b.append((elems[idx], elems[idx + 1]))
                idx += 2
            alpha = []
            beta = []
            for _ in range(n):
                alpha.append(elems[idx] or 1)
                beta.append(elems[idx + 1])
                idx += 2
            self.layers.append(dict(c=c, b=b, alpha=alpha, beta=beta))

    @staticmethod
    def cmul(z1, z2):
        return ((z1[0] * z2[0] - z1[1] * z2[1]) % Q,
                (z1[0] * z2[1] + z1[1] * z2[0]) % Q)

    @staticmethod
    def cadd(z1, z2):
        return ((z1[0] + z2[0]) % Q, (z1[1] + z2[1]) % Q)

    @staticmethod
    def cayley_unit(t):
        t %= Q
        den = pow((1 + t * t) % Q, Q - 2, Q)
        return (((1 - t * t) * den) % Q, ((2 * t) * den) % Q)

    def mds_mix(self, vec):
        n = self.n
        mds = self.mds
        return [
            (sum(mds[i][j] * vec[j][0] for j in range(n)) % Q,
             sum(mds[i][j] * vec[j][1] for j in range(n)) % Q)
            for i in range(n)
        ]

    def eval_owf_and_witness(self, key_wave):
        n, R = self.n, self.rounds
        u = [(z[0] % Q, z[1] % Q) for z in key_wave]
        iks_all = []
        tvs_prefix = []

        for r, L_lay in enumerate(self.layers):
            u = [self.cmul(L_lay["c"][j], u[j]) for j in range(n)]
            v = self.mds_mix(u)
            v = [self.cadd(v[j], L_lay["b"][j]) for j in range(n)]
            out = []
            for j in range(n):
                vr, vi = v[j]
                ik = (vr * vr + vi * vi) % Q
                iks_all.append(ik)
                t = (L_lay["alpha"][j] * ik + L_lay["beta"][j]) % Q
                tv = self.cmul(v[j], self.cayley_unit(t))
                out.append(tv)
                if r < R - 1:
                    tvs_prefix.extend(tv)
            u = out

        y_pub = [self.cadd(u[j], key_wave[j]) for j in range(n)]
        k_flat = [val for pair in key_wave for val in pair]
        w = k_flat + iks_all + tvs_prefix
        return y_pub, w

    @property
    def witness_len(self):
        return 3 * self.n * self.rounds

    @property
    def num_constraints(self):
        return 3 * self.n * self.rounds

    def build_r1cs(self, y_pub):
        n, R = self.n, self.rounds
        mds = self.mds
        off_ik = 2 * n
        off_tv = 2 * n + n * R

        def l_cmul(c_const, expr_pair):
            cr, ci = c_const
            er, ei = expr_pair
            return (er.scale(cr) - ei.scale(ci), er.scale(ci) + ei.scale(cr))

        def l_mds_mix(vec):
            out = []
            for i in range(n):
                er = LinExpr(0)
                ei = LinExpr(0)
                for j in range(n):
                    s = mds[i][j]
                    er = er + vec[j][0].scale(s)
                    ei = ei + vec[j][1].scale(s)
                out.append((er, ei))
            return out

        k_sym = [(LinExpr.var(2 * j), LinExpr.var(2 * j + 1)) for j in range(n)]
        u = list(k_sym)
        constraints = []

        for r, L_lay in enumerate(self.layers):
            u = [l_cmul(L_lay["c"][j], u[j]) for j in range(n)]
            v = l_mds_mix(u)
            v = [(v[j][0] + L_lay["b"][j][0], v[j][1] + L_lay["b"][j][1]) for j in range(n)]

            next_u = []
            for j in range(n):
                vr, vi = v[j]
                ik = LinExpr.var(off_ik + r * n + j)
                if r < R - 1:
                    base = off_tv + r * 2 * n + 2 * j
                    tr, ti = LinExpr.var(base), LinExpr.var(base + 1)
                else:
                    tr = LinExpr(y_pub[j][0]) - k_sym[j][0]
                    ti = LinExpr(y_pub[j][1]) - k_sym[j][1]

                t_expr = ik.scale(L_lay["alpha"][j]) + L_lay["beta"][j]
                constraints.append(([(vr, vr), (vi, vi)], ik.scale(-1)))
                constraints.append(([(t_expr, ti + vi)], tr - vr))
                constraints.append(([(t_expr.scale(-1), tr + vr)], ti - vi))
                next_u.append((tr, ti))
            u = next_u

        return constraints


if __name__ == "__main__":
    vpr = VPRRationalKerr61(n=4, rounds=12)
    rng = secrets.SystemRandom()
    sk = [(rng.randrange(Q), rng.randrange(Q)) for _ in range(vpr.n)]
    t0 = time.perf_counter()
    pk, w = vpr.eval_owf_and_witness(sk)
    r1cs = vpr.build_r1cs(pk)
    for pairs, C in r1cs:
        val = (sum(A.eval_scalar(w) * B.eval_scalar(w) for A, B in pairs) + C.eval_scalar(w)) % Q
        assert val == 0
    dt = (time.perf_counter() - t0) * 1000
    print(f"VPR61 v1.0 self-test OK: Cauchy MDS, R=12, C3={C3}, L={vpr.witness_len}, M={vpr.num_constraints} ({dt:.2f} ms)")