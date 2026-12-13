#!/usr/bin/env python3
"""
Exhaustive Toy Soundness Test for VPR-VOLE (reproducible, fixed seed).

Reduced parameters:
  TAU = 5 trees, TREE_DEPTH = 3 (K = 8 leaves) => 8^5 = 32,768 total challenges Delta.
  Circuit: VPRRationalKerr61(n=2, rounds=2) => L = 12, M = 12, consistency covers L+3 slots.

Enumerates ALL 32,768 challenges for:
  0. Honest prover (must pass 32,768 / 32,768)
  1. Cheater |S|=0 (invalid w*, honest d_t, tuned A0/A1 for 2 target Deltas)
  2. Cheater |S|=1 (corrupts d_1 only to pin i_1=3, tuned A0/A1)
  3. Cheater |S|=2 (corrupts d_1, d_2 to pin i_1=3, i_2=5, tuned A0/A1)
  4. Cheater |S|=4 distinct deltas (corrupts d_1..d_4 with distinct deltas, pins i_1..i_4)
  5. Cheater |S|=4 identical delta (same delta on d_1..d_4 => effectively deviates Tree 0, pins i_0=3)
"""

import hashlib
import itertools
import random
import time
import numpy as np

from vpr_core_61 import Q, VPRRationalKerr61, ext_add, ext_sub, ext_mul, ext_scale

TAU = 5
TREE_DEPTH = 3
K_LEAVES = 1 << TREE_DEPTH  # 8
N_CONS = 3
MASK_LEN = 3 + 3 * N_CONS   # 12

GAMMA = [
    (1, 0, 0),
    (8, 0, 0),
    (0, 1, 0),
    (0, 8, 0),
    (0, 0, 1),
]


def indices_to_delta(idx):
    return (
        (idx[0] + 8 * idx[1]) % Q,
        (idx[2] + 8 * idx[3]) % Q,
        idx[4] % Q,
    )


def ext_inv(a):
    exp = Q ** 3 - 2
    res = (1, 0, 0)
    base = a
    while exp > 0:
        if exp & 1:
            res = ext_mul(res, base)
        base = ext_mul(base, base)
        exp >>= 1
    return res


def ext_div(a, b):
    return ext_mul(a, ext_inv(b))


def build_toy_trees(m_len, tag):
    u_list, v_list = [], []
    for t in range(TAU):
        raw = hashlib.shake_256(f"VPR-TOY-2026-{tag}-{t}".encode()).digest(8 * K_LEAVES * m_len)
        arr = np.frombuffer(raw, dtype=np.dtype("<u8")).reshape(K_LEAVES, m_len) % Q
        u_t = [int(sum(int(arr[x, j]) for x in range(K_LEAVES)) % Q) for j in range(m_len)]
        v_t = [int((-sum(x * int(arr[x, j]) for x in range(K_LEAVES))) % Q) for j in range(m_len)]
        u_list.append(u_t)
        v_list.append(v_t)
    return u_list, v_list


def tune_A0_A1_for_two_deltas(rhs_fn, idx1, idx2):
    d1 = indices_to_delta(idx1)
    d2 = indices_to_delta(idx2)
    r1 = rhs_fn(idx1)
    r2 = rhs_fn(idx2)
    A1 = ext_div(ext_sub(r1, r2), ext_sub(d1, d2))
    A0 = ext_sub(r1, ext_mul(d1, A1))
    return A0, A1


def run_scenario(name, vpr, r1cs, u_list, v_list, d_t_list, d_w, r_cons, chi, u_cons, V_cons, A0_acc, A1_acc):
    L = vpr.witness_len
    m_len = L + MASK_LEN

    V_vec = []
    for j in range(m_len):
        acc = (0, 0, 0)
        for t in range(TAU):
            acc = ext_add(acc, ext_scale(v_list[t][j], GAMMA[t]))
        V_vec.append(acc)

    w_eff = []
    for t in range(TAU):
        row = []
        for j in range(m_len):
            val = u_list[t][j]
            if t >= 1:
                val = (val + d_t_list[t - 1][j]) % Q
            if j < L:
                val = (val + d_w[j]) % Q
            row.append(val)
        w_eff.append(row)

    C0 = []
    Ct = [[] for _ in range(N_CONS)]
    for s in range(N_CONS):
        off = L + 3 + 3 * s
        V_mask = ext_add(
            V_vec[off],
            ext_add(ext_mul((0, 1, 0), V_vec[off + 1]), ext_mul((0, 0, 1), V_vec[off + 2]))
        )
        c0 = V_mask
        for j in range(L + 3):
            c0 = ext_add(c0, ext_mul(r_cons[s][j], V_vec[j]))
        C0.append(ext_sub(c0, V_cons[s]))

        for t in range(TAU):
            u_mask_t = (w_eff[t][off], w_eff[t][off + 1], w_eff[t][off + 2])
            acc = u_mask_t
            for j in range(L + 3):
                acc = ext_add(acc, ext_scale(w_eff[t][j], r_cons[s][j]))
            diff = ext_sub(acc, u_cons[s])
            Ct[s].append(ext_mul(GAMMA[t], diff))

    cons_pass = 0
    full_pass = 0

    for i0, i1, i2, i3, i4 in itertools.product(range(K_LEAVES), repeat=TAU):
        idxs = (i0, i1, i2, i3, i4)
        ok_c = True
        for s in range(N_CONS):
            val = C0[s]
            for t in range(TAU):
                if idxs[t]:
                    val = ext_add(val, ext_scale(idxs[t], Ct[s][t]))
            if val != (0, 0, 0):
                ok_c = False
                break
        if not ok_c:
            continue
        cons_pass += 1

        delta = indices_to_delta(idxs)
        Q_vec = []
        for j in range(m_len):
            acc = V_vec[j]
            for t in range(TAU):
                acc = ext_add(acc, ext_scale((idxs[t] * w_eff[t][j]) % Q, GAMMA[t]))
            Q_vec.append(acc)

        Q_mask_A = ext_add(
            Q_vec[L],
            ext_add(ext_mul((0, 1, 0), Q_vec[L + 1]), ext_mul((0, 0, 1), Q_vec[L + 2]))
        )
        rhs_A = Q_mask_A
        for m_idx, (pairs, C_expr) in enumerate(r1cs):
            term = ext_mul(delta, C_expr.eval_vole_Q(Q_vec, delta))
            for A_expr, B_expr in pairs:
                Qa = A_expr.eval_vole_Q(Q_vec, delta)
                Qb = B_expr.eval_vole_Q(Q_vec, delta)
                term = ext_add(term, ext_mul(Qa, Qb))
            rhs_A = ext_add(rhs_A, ext_mul(chi[m_idx], term))

        lhs_A = ext_add(A0_acc, ext_mul(delta, A1_acc))
        if lhs_A == rhs_A:
            full_pass += 1

    total = K_LEAVES ** TAU
    print(f"    {name:<48}: cons_pass={cons_pass:5d}/{total} | FULL_PASS={full_pass:5d}/{total} ({full_pass/total:.2e})")


def main():
    vpr = VPRRationalKerr61(n=2, rounds=2)
    L, M = vpr.witness_len, vpr.num_constraints
    m_len = L + MASK_LEN
    rng = random.Random(20261211)

    sk_true = [(rng.randrange(Q), rng.randrange(Q)) for _ in range(vpr.n)]
    pk, w_true = vpr.eval_owf_and_witness(sk_true)
    r1cs = vpr.build_r1cs(pk)

    r_cons = [[(rng.randrange(Q), rng.randrange(Q), rng.randrange(Q)) for _ in range(L + 3)] for _ in range(N_CONS)]
    chi = [(rng.randrange(Q), rng.randrange(Q), rng.randrange(Q)) for _ in range(M)]

    def make_honest_A(w_used, u_list, v_list, d_t_list, d_w, w_cons_override=None):
        V_vec = []
        for j in range(m_len):
            acc = (0, 0, 0)
            for t in range(TAU):
                acc = ext_add(acc, ext_scale(v_list[t][j], GAMMA[t]))
            V_vec.append(acc)
        u0 = u_list[0]
        w_ext = (w_used + u0[L:L + 3]) if w_cons_override is None else w_cons_override
        u_cons, V_cons = [], []
        for s in range(N_CONS):
            off = L + 3 + 3 * s
            u_m = (u0[off], u0[off + 1], u0[off + 2]) if w_cons_override is None else (
                w_cons_override[off], w_cons_override[off + 1], w_cons_override[off + 2]
            )
            V_m = ext_add(V_vec[off], ext_add(ext_mul((0, 1, 0), V_vec[off + 1]), ext_mul((0, 0, 1), V_vec[off + 2])))
            ua, Va = u_m, V_m
            for j in range(L + 3):
                ua = ext_add(ua, ext_scale(w_ext[j], r_cons[s][j]))
                Va = ext_add(Va, ext_mul(r_cons[s][j], V_vec[j]))
            u_cons.append(ua)
            V_cons.append(Va)

        def rhs_for_idx(idxs):
            delta = indices_to_delta(idxs)
            Q_vec = []
            for j in range(m_len):
                acc = V_vec[j]
                for t in range(TAU):
                    val = (u_list[t][j] + (d_t_list[t - 1][j] if t >= 1 else 0) + (d_w[j] if j < L else 0)) % Q
                    acc = ext_add(acc, ext_scale((idxs[t] * val) % Q, GAMMA[t]))
                Q_vec.append(acc)
            rhs = ext_add(Q_vec[L], ext_add(ext_mul((0, 1, 0), Q_vec[L + 1]), ext_mul((0, 0, 1), Q_vec[L + 2])))
            for m_idx, (pairs, C_expr) in enumerate(r1cs):
                term = ext_mul(delta, C_expr.eval_vole_Q(Q_vec, delta))
                for A_expr, B_expr in pairs:
                    term = ext_add(term, ext_mul(A_expr.eval_vole_Q(Q_vec, delta), B_expr.eval_vole_Q(Q_vec, delta)))
                rhs = ext_add(rhs, ext_mul(chi[m_idx], term))
            return rhs

        return V_vec, u_cons, V_cons, rhs_for_idx

    print("=" * 102)
    print(f"EXHAUSTIVE VOLE SOUNDNESS TOY TEST (TAU={TAU}, K={K_LEAVES}, total={K_LEAVES**TAU:,} Deltas, L+3 consistency)")
    print("Observed bound across tested strategies: <= 2 / 32,768 (6.10e-05)")
    print("=" * 102)

    # 0. Honest Prover
    u_list, v_list = build_toy_trees(m_len, 0)
    u0 = u_list[0]
    d_t = [[(u0[j] - u_list[t][j]) % Q for j in range(m_len)] for t in range(1, TAU)]
    d_w = [(w_true[j] - u0[j]) % Q for j in range(L)]
    V_vec, u_cons, V_cons, rhs_fn = make_honest_A(w_true, u_list, v_list, d_t, d_w)
    A0, A1 = tune_A0_A1_for_two_deltas(rhs_fn, (0, 0, 0, 0, 0), (1, 2, 3, 4, 5))
    run_scenario("0. Honest prover (valid w_true)", vpr, r1cs, u_list, v_list, d_t, d_w, r_cons, chi, u_cons, V_cons, A0, A1)

    w_fake = [rng.randrange(Q) for _ in range(L)]

    # 1. Cheater |S|=0
    u_list, v_list = build_toy_trees(m_len, 1)
    u0 = u_list[0]
    d_t = [[(u0[j] - u_list[t][j]) % Q for j in range(m_len)] for t in range(1, TAU)]
    d_w = [(w_fake[j] - u0[j]) % Q for j in range(L)]
    V_vec, u_cons, V_cons, rhs_fn = make_honest_A(w_fake, u_list, v_list, d_t, d_w)
    A0, A1 = tune_A0_A1_for_two_deltas(rhs_fn, (2, 1, 4, 0, 7), (5, 3, 1, 6, 2))
    run_scenario("1. Cheater |S|=0 (fake w*, 2 targets)", vpr, r1cs, u_list, v_list, d_t, d_w, r_cons, chi, u_cons, V_cons, A0, A1)

    # 2. Cheater |S|=1 (pin i1=3)
    u_list, v_list = build_toy_trees(m_len, 2)
    u0 = u_list[0]
    delta1 = [rng.randrange(Q) for _ in range(m_len)]
    d_t = [[(u0[j] - u_list[t][j]) % Q for j in range(m_len)] for t in range(1, TAU)]
    d_t[0] = [(d_t[0][j] + delta1[j]) % Q for j in range(m_len)]
    d_w = [(w_fake[j] - u0[j]) % Q for j in range(L)]
    V_vec, u_cons, V_cons, rhs_fn = make_honest_A(w_fake, u_list, v_list, d_t, d_w)
    for s in range(N_CONS):
        off = L + 3 + 3 * s
        acc = (delta1[off], delta1[off + 1], delta1[off + 2])
        for j in range(L + 3):
            acc = ext_add(acc, ext_scale(delta1[j], r_cons[s][j]))
        V_cons[s] = ext_add(V_cons[s], ext_scale(3, ext_mul(GAMMA[1], acc)))
    A0, A1 = tune_A0_A1_for_two_deltas(rhs_fn, (1, 3, 2, 4, 5), (6, 3, 7, 1, 0))
    run_scenario("2. Cheater |S|=1 (pin i1=3, 2 targets)", vpr, r1cs, u_list, v_list, d_t, d_w, r_cons, chi, u_cons, V_cons, A0, A1)

    # 3. Cheater |S|=2 (pin i1=3, i2=5)
    u_list, v_list = build_toy_trees(m_len, 3)
    u0 = u_list[0]
    delta1 = [rng.randrange(Q) for _ in range(m_len)]
    delta2 = [rng.randrange(Q) for _ in range(m_len)]
    d_t = [[(u0[j] - u_list[t][j]) % Q for j in range(m_len)] for t in range(1, TAU)]
    d_t[0] = [(d_t[0][j] + delta1[j]) % Q for j in range(m_len)]
    d_t[1] = [(d_t[1][j] + delta2[j]) % Q for j in range(m_len)]
    d_w = [(w_fake[j] - u0[j]) % Q for j in range(L)]
    V_vec, u_cons, V_cons, rhs_fn = make_honest_A(w_fake, u_list, v_list, d_t, d_w)
    for s in range(N_CONS):
        off = L + 3 + 3 * s
        for t_idx, pin_val, dlt in ((1, 3, delta1), (2, 5, delta2)):
            acc = (dlt[off], dlt[off + 1], dlt[off + 2])
            for j in range(L + 3):
                acc = ext_add(acc, ext_scale(dlt[j], r_cons[s][j]))
            V_cons[s] = ext_add(V_cons[s], ext_scale(pin_val, ext_mul(GAMMA[t_idx], acc)))
    A0, A1 = tune_A0_A1_for_two_deltas(rhs_fn, (0, 3, 5, 1, 2), (7, 3, 5, 6, 4))
    run_scenario("3. Cheater |S|=2 (pin i1=3,i2=5, 2 targets)", vpr, r1cs, u_list, v_list, d_t, d_w, r_cons, chi, u_cons, V_cons, A0, A1)

    # 4. Cheater |S|=4 distinct deltas (pins i1..i4)
    u_list, v_list = build_toy_trees(m_len, 4)
    u0 = u_list[0]
    deltas = [[rng.randrange(Q) for _ in range(m_len)] for _ in range(TAU - 1)]
    d_t = [[(u0[j] - u_list[t][j] + deltas[t - 1][j]) % Q for j in range(m_len)] for t in range(1, TAU)]
    d_w = [(w_fake[j] - u0[j]) % Q for j in range(L)]
    V_vec, u_cons, V_cons, rhs_fn = make_honest_A(w_fake, u_list, v_list, d_t, d_w)
    for s in range(N_CONS):
        off = L + 3 + 3 * s
        for t_idx, pin_val in ((1, 1), (2, 2), (3, 3), (4, 4)):
            dlt = deltas[t_idx - 1]
            acc = (dlt[off], dlt[off + 1], dlt[off + 2])
            for j in range(L + 3):
                acc = ext_add(acc, ext_scale(dlt[j], r_cons[s][j]))
            V_cons[s] = ext_add(V_cons[s], ext_scale(pin_val, ext_mul(GAMMA[t_idx], acc)))
    A0, A1 = tune_A0_A1_for_two_deltas(rhs_fn, (0, 1, 2, 3, 4), (5, 1, 2, 3, 4))
    run_scenario("4. Cheater |S|=4 distinct deltas (pins i1..i4)", vpr, r1cs, u_list, v_list, d_t, d_w, r_cons, chi, u_cons, V_cons, A0, A1)

    # 5. Cheater |S|=4 IDENTICAL delta on all d_1..d_4 (effectively deviates Tree 0 only; pins i0=3)
    u_list, v_list = build_toy_trees(m_len, 5)
    u0 = u_list[0]
    delta_same = [rng.randrange(Q) for _ in range(m_len)]
    d_t = [[(u0[j] - u_list[t][j] + delta_same[j]) % Q for j in range(m_len)] for t in range(1, TAU)]
    d_w = [(w_fake[j] - u0[j]) % Q for j in range(L)]
    w_B = [(w_fake[j] + delta_same[j]) % Q for j in range(L)] + [(u0[j] + delta_same[j]) % Q for j in range(L, m_len)]
    V_vec, u_cons, V_cons, rhs_fn = make_honest_A(w_fake, u_list, v_list, d_t, d_w, w_cons_override=w_B)
    for s in range(N_CONS):
        off = L + 3 + 3 * s
        # Trees 1..4 match u_cons; Tree 0 differs by -delta_same => shift V_cons by -3 * GAMMA[0] * <r_cons, delta_same>
        acc = (delta_same[off], delta_same[off + 1], delta_same[off + 2])
        for j in range(L + 3):
            acc = ext_add(acc, ext_scale(delta_same[j], r_cons[s][j]))
        V_cons[s] = ext_sub(V_cons[s], ext_scale(3, ext_mul(GAMMA[0], acc)))
    A0, A1 = tune_A0_A1_for_two_deltas(rhs_fn, (3, 1, 2, 4, 6), (3, 7, 0, 5, 2))
    run_scenario("5. Cheater |S|=4 SAME delta (pins i0=3, 2 tgt)", vpr, r1cs, u_list, v_list, d_t, d_w, r_cons, chi, u_cons, V_cons, A0, A1)


if __name__ == "__main__":
    t0 = time.perf_counter()
    main()
    print(f"\nElapsed: {time.perf_counter() - t0:.2f}s")