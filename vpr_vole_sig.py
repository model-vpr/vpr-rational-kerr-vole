#!/usr/bin/env python3
"""
VPR-VOLE-Signature v1.0 (VOLE-in-the-Head over F_{2^61 - 1} / F_{Q^3})

Polished reference implementation with:
  - Optimal Cauchy MDS 4x4 + R=12 Rational Cayley-Kerr rounds (144 R1CS mults)
  - Deterministic keygen_from_seed() + encode_sk / decode_sk / encode_pk / decode_pk
  - Comprehensive KAT & section-by-section tamper suite (--kat)
  - Open Cryptographic Challenge exporter (--challenge)
  - Practical CLI (--keygen, --sign, --verify)
"""

import argparse
import hashlib
import json
import secrets
import struct
import sys
import time
import numpy as np

from vpr_core_61 import (
    Q, C3, VPRRationalKerr61, _derive_field_elems,
    ext_add, ext_mul, ext_scale
)

TAU = 11
TREE_DEPTH = 12
K_LEAVES = 1 << TREE_DEPTH
N_CONS = 3
MASK_LEN = 3 + 3 * N_CONS


def pack_q_list(lst):
    return struct.pack(f"<{len(lst)}Q", *[x % Q for x in lst])


def unpack_q_list(buf, off, count):
    end = off + 8 * count
    vals = list(struct.unpack(f"<{count}Q", buf[off:end]))
    if any(x >= Q for x in vals):
        raise ValueError("non-canonical field element")
    return vals, end


def pack_ext_list(lst):
    return pack_q_list([v for e in lst for v in e])


def unpack_ext_list(buf, off, count):
    vals, end = unpack_q_list(buf, off, 3 * count)
    return [(vals[3 * i], vals[3 * i + 1], vals[3 * i + 2]) for i in range(count)], end


_LO_MASK = np.uint64((1 << 30) - 1)
_MID_MASK = np.uint64((1 << 31) - 1)
_IDX_COL = np.arange(K_LEAVES, dtype=np.uint64)[:, None]


def sum_mod_q_rows(mat):
    a = mat
    while a.shape[0] > 1:
        a = a.reshape(-1, 2, a.shape[1]).sum(axis=1, dtype=np.uint64) % Q
    return [int(x) for x in a[0]]


def weighted_sum_mod_q(mat):
    lo = mat & _LO_MASK
    hi = mat >> np.uint64(30)
    p1 = _IDX_COL * lo
    p2 = _IDX_COL * hi
    p2_hi = p2 >> np.uint64(31)
    p2_lo = (p2 & _MID_MASK) << np.uint64(30)
    prod = (p1 + p2_hi + p2_lo) % Q
    return sum_mod_q_rows(prod)


def expand_ggm_tree(root_seed, tree_id, salt):
    tree = [None] * (2 * K_LEAVES)
    tree[1] = root_seed
    b2 = hashlib.blake2b
    pack = struct.pack
    for idx in range(1, K_LEAVES):
        out = b2(tree[idx], digest_size=32, salt=salt, person=pack("<BHI", 0x47, tree_id, idx)).digest()
        tree[2 * idx] = out[:16]
        tree[2 * idx + 1] = out[16:]
    return tree


def open_ggm_path(tree, hide_idx):
    path = []
    pos = K_LEAVES + hide_idx
    for _ in range(TREE_DEPTH):
        path.append(tree[pos ^ 1])
        pos >>= 1
    return b"".join(path)


def rebuild_ggm_leaves(path_bytes, hide_idx, tree_id, salt):
    rec = [None] * (2 * K_LEAVES)
    pos = K_LEAVES + hide_idx
    for lvl in range(TREE_DEPTH):
        rec[pos ^ 1] = path_bytes[16 * lvl: 16 * (lvl + 1)]
        pos >>= 1
    b2 = hashlib.blake2b
    pack = struct.pack
    for idx in range(1, K_LEAVES):
        s = rec[idx]
        if s is not None:
            out = b2(s, digest_size=32, salt=salt, person=pack("<BHI", 0x47, tree_id, idx)).digest()
            rec[2 * idx] = out[:16]
            rec[2 * idx + 1] = out[16:]
    return rec[K_LEAVES:]


def expand_leaves(leaf_seeds, m_len, salt, tree_id):
    n_bytes = 8 * m_len
    shake = hashlib.shake_128
    coms = []
    buf = bytearray(len(leaf_seeds) * n_bytes)
    zero_block = b"\x00" * n_bytes
    for idx, s in enumerate(leaf_seeds):
        if s is None:
            coms.append(None)
            buf[idx * n_bytes: (idx + 1) * n_bytes] = zero_block
        else:
            raw = shake(b"VPR-LEAF" + salt + struct.pack("<HH", tree_id, idx) + s).digest(32 + n_bytes)
            coms.append(raw[:32])
            buf[idx * n_bytes: (idx + 1) * n_bytes] = raw[32:]
    arr = np.frombuffer(buf, dtype=np.dtype("<u8")).reshape(len(leaf_seeds), m_len) % Q
    return coms, arr


GAMMA = []
for t in range(TAU):
    if t < 4:
        GAMMA.append(((1 << (12 * t)) % Q, 0, 0))
    elif t < 8:
        GAMMA.append((0, (1 << (12 * (t - 4))) % Q, 0))
    else:
        GAMMA.append((0, 0, (1 << (12 * (t - 8))) % Q))


def indices_to_delta(indices):
    d0 = d1 = d2 = 0
    for t, idx in enumerate(indices):
        if t < 4:
            d0 += idx << (12 * t)
        elif t < 8:
            d1 += idx << (12 * (t - 4))
        else:
            d2 += idx << (12 * (t - 8))
    return (d0 % Q, d1 % Q, d2 % Q)


def derive_r_cons(h1, L):
    total_ext = N_CONS * (L + 3)
    raw = hashlib.shake_256(b"VPR-FS1-R" + h1).digest(24 * total_ext)
    vals = np.frombuffer(raw, dtype=np.dtype("<u8")) % Q
    exts = [(int(vals[3 * i]), int(vals[3 * i + 1]), int(vals[3 * i + 2]))
            for i in range(total_ext)]
    return [exts[s * (L + 3): (s + 1) * (L + 3)] for s in range(N_CONS)]


def derive_chi(h1b, M):
    raw = hashlib.shake_256(b"VPR-FS1-CHI" + h1b).digest(24 * M)
    vals = np.frombuffer(raw, dtype=np.dtype("<u8")) % Q
    return [(int(vals[3 * i]), int(vals[3 * i + 1]), int(vals[3 * i + 2]))
            for i in range(M)]


def derive_fs2_indices(h2):
    raw = hashlib.shake_256(b"VPR-FS2" + h2).digest(2 * TAU)
    return [int.from_bytes(raw[2 * t: 2 * t + 2], "little") & (K_LEAVES - 1) for t in range(TAU)]


class VPRSignatureScheme:
    def __init__(self, n=4, rounds=12):
        self.vpr = VPRRationalKerr61(n=n, rounds=rounds)
        self.L = self.vpr.witness_len
        self.M = self.vpr.num_constraints
        self.m_len = self.L + MASK_LEN

    def keygen_from_seed(self, seed_bytes):
        elems = _derive_field_elems(seed_bytes, b"VPR-KEYGEN", 2 * self.vpr.n)
        sk = [(elems[2 * j], elems[2 * j + 1]) for j in range(self.vpr.n)]
        pk, _ = self.vpr.eval_owf_and_witness(sk)
        return sk, pk

    def keygen(self):
        sk = [(secrets.randbelow(Q), secrets.randbelow(Q)) for _ in range(self.vpr.n)]
        pk, _ = self.vpr.eval_owf_and_witness(sk)
        return sk, pk

    def encode_key(self, key_wave):
        return pack_q_list([v for pair in key_wave for v in pair])

    def decode_key(self, key_bytes):
        if len(key_bytes) != 16 * self.vpr.n:
            raise ValueError("Invalid key byte length")
        vals, _ = unpack_q_list(key_bytes, 0, 2 * self.vpr.n)
        return [(vals[2 * j], vals[2 * j + 1]) for j in range(self.vpr.n)]

    def signature_size(self):
        return (
            16 + 32
            + (TAU - 1) * self.m_len * 8
            + self.L * 8
            + 2 * N_CONS * 24
            + 2 * 24
            + TAU * (TREE_DEPTH * 16 + 32)
        )

    def sign(self, sk, pk, msg_bytes):
        L, M, m_len = self.L, self.M, self.m_len
        _, w = self.vpr.eval_owf_and_witness(sk)
        r1cs = self.vpr.build_r1cs(pk)

        rng = secrets.SystemRandom()
        salt = rng.randbytes(16)
        trees, all_coms, u_list, v_list = [], [], [], []
        for t in range(TAU):
            root = rng.randbytes(16)
            tree = expand_ggm_tree(root, t, salt)
            coms, arr = expand_leaves(tree[K_LEAVES:], m_len, salt, t)
            u_t = sum_mod_q_rows(arr)
            wx = weighted_sum_mod_q(arr)
            v_t = [(-val) % Q for val in wx]
            trees.append(tree)
            all_coms.append(coms)
            u_list.append(u_t)
            v_list.append(v_t)

        u0 = u_list[0]
        d_t_list = [[(u0[j] - u_list[t][j]) % Q for j in range(m_len)] for t in range(1, TAU)]
        d_w = [(w[j] - u0[j]) % Q for j in range(L)]

        V_vec = []
        for j in range(m_len):
            acc = (0, 0, 0)
            for t in range(TAU):
                acc = ext_add(acc, ext_scale(v_list[t][j], GAMMA[t]))
            V_vec.append(acc)

        h_com_hasher = hashlib.sha256(b"VPR-COM")
        for t in range(TAU):
            for c in all_coms[t]:
                h_com_hasher.update(c)
        h_com = h_com_hasher.digest()

        h1_hasher = hashlib.sha256(b"VPR-H1")
        h1_hasher.update(salt)
        h1_hasher.update(msg_bytes)
        h1_hasher.update(self.encode_key(pk))
        h1_hasher.update(h_com)
        for dt in d_t_list:
            h1_hasher.update(pack_q_list(dt))
        h1_hasher.update(pack_q_list(d_w))
        h1 = h1_hasher.digest()

        r_cons = derive_r_cons(h1, L)

        u_cons, V_cons = [], []
        for s in range(N_CONS):
            off = L + 3 + 3 * s
            u_mask = (u0[off], u0[off + 1], u0[off + 2])
            V_mask = ext_add(
                V_vec[off],
                ext_add(
                    ext_mul((0, 1, 0), V_vec[off + 1]),
                    ext_mul((0, 0, 1), V_vec[off + 2])
                )
            )
            u_acc = u_mask
            V_acc = V_mask
            for j in range(L + 3):
                wj = w[j] if j < L else u0[j]
                u_acc = ext_add(u_acc, ext_scale(wj, r_cons[s][j]))
                V_acc = ext_add(V_acc, ext_mul(r_cons[s][j], V_vec[j]))
            u_cons.append(u_acc)
            V_cons.append(V_acc)

        h1b_hasher = hashlib.sha256(b"VPR-H1B")
        h1b_hasher.update(h1)
        h1b_hasher.update(pack_ext_list(u_cons))
        h1b_hasher.update(pack_ext_list(V_cons))
        h1b = h1b_hasher.digest()
        chi = derive_chi(h1b, M)

        u_mask_A = (u0[L], u0[L + 1], u0[L + 2])
        V_mask_A = ext_add(
            V_vec[L],
            ext_add(
                ext_mul((0, 1, 0), V_vec[L + 1]),
                ext_mul((0, 0, 1), V_vec[L + 2])
            )
        )
        A0_acc = V_mask_A
        A1_acc = u_mask_A

        for m_idx, (pairs, C_expr) in enumerate(r1cs):
            a0_m = (0, 0, 0)
            a1_m = C_expr.eval_vole_V(V_vec)
            for A_expr, B_expr in pairs:
                a_val = A_expr.eval_scalar(w)
                b_val = B_expr.eval_scalar(w)
                Va = A_expr.eval_vole_V(V_vec)
                Vb = B_expr.eval_vole_V(V_vec)
                a0_m = ext_add(a0_m, ext_mul(Va, Vb))
                a1_m = ext_add(a1_m, ext_add(ext_scale(a_val, Vb), ext_scale(b_val, Va)))
            A0_acc = ext_add(A0_acc, ext_mul(chi[m_idx], a0_m))
            A1_acc = ext_add(A1_acc, ext_mul(chi[m_idx], a1_m))

        h2_hasher = hashlib.sha256(b"VPR-H2")
        h2_hasher.update(h1b)
        h2_hasher.update(pack_ext_list([A0_acc, A1_acc]))
        h2 = h2_hasher.digest()

        indices = derive_fs2_indices(h2)

        parts = [salt, h2]
        for dt in d_t_list:
            parts.append(pack_q_list(dt))
        parts.append(pack_q_list(d_w))
        parts.append(pack_ext_list(u_cons))
        parts.append(pack_ext_list(V_cons))
        parts.append(pack_ext_list([A0_acc, A1_acc]))
        for t in range(TAU):
            parts.append(open_ggm_path(trees[t], indices[t]))
            parts.append(all_coms[t][indices[t]])
        return b"".join(parts)

    def verify(self, pk, msg_bytes, sig_bytes):
        L, M, m_len = self.L, self.M, self.m_len
        if len(sig_bytes) != self.signature_size():
            return False

        try:
            salt = sig_bytes[0:16]
            off = 16
            h2_claimed = sig_bytes[off:off + 32]; off += 32
            d_t_list = []
            for _ in range(TAU - 1):
                dt, off = unpack_q_list(sig_bytes, off, m_len)
                d_t_list.append(dt)
            d_w, off = unpack_q_list(sig_bytes, off, L)
            u_cons, off = unpack_ext_list(sig_bytes, off, N_CONS)
            V_cons, off = unpack_ext_list(sig_bytes, off, N_CONS)
            A_pair, off = unpack_ext_list(sig_bytes, off, 2)
        except (ValueError, struct.error):
            return False
        A0_acc, A1_acc = A_pair

        indices = derive_fs2_indices(h2_claimed)
        delta = indices_to_delta(indices)

        h_com_hasher = hashlib.sha256(b"VPR-COM")
        q_adj_list = []
        for t in range(TAU):
            path_bytes = sig_bytes[off:off + TREE_DEPTH * 16]; off += TREE_DEPTH * 16
            hidden_com = sig_bytes[off:off + 32]; off += 32

            leaves = rebuild_ggm_leaves(path_bytes, indices[t], t, salt)
            coms, arr = expand_leaves(leaves, m_len, salt, t)
            coms[indices[t]] = hidden_com
            for c in coms:
                h_com_hasher.update(c)

            sum_r = sum_mod_q_rows(arr)
            sum_xr = weighted_sum_mod_q(arr)
            it = indices[t]
            q_t = [(it * sum_r[j] - sum_xr[j]) % Q for j in range(m_len)]
            if t >= 1:
                dt = d_t_list[t - 1]
                q_t = [(q_t[j] + it * dt[j]) % Q for j in range(m_len)]
            q_adj_list.append(q_t)

        h_com = h_com_hasher.digest()

        h1_hasher = hashlib.sha256(b"VPR-H1")
        h1_hasher.update(salt)
        h1_hasher.update(msg_bytes)
        h1_hasher.update(self.encode_key(pk))
        h1_hasher.update(h_com)
        for dt in d_t_list:
            h1_hasher.update(pack_q_list(dt))
        h1_hasher.update(pack_q_list(d_w))
        h1 = h1_hasher.digest()

        h1b_hasher = hashlib.sha256(b"VPR-H1B")
        h1b_hasher.update(h1)
        h1b_hasher.update(pack_ext_list(u_cons))
        h1b_hasher.update(pack_ext_list(V_cons))
        h1b = h1b_hasher.digest()

        h2_hasher = hashlib.sha256(b"VPR-H2")
        h2_hasher.update(h1b)
        h2_hasher.update(pack_ext_list([A0_acc, A1_acc]))
        if h2_hasher.digest() != h2_claimed:
            return False

        r_cons = derive_r_cons(h1, L)
        chi = derive_chi(h1b, M)

        Q_vec = []
        for j in range(m_len):
            acc = (0, 0, 0)
            for t in range(TAU):
                acc = ext_add(acc, ext_scale(q_adj_list[t][j], GAMMA[t]))
            if j < L:
                acc = ext_add(acc, ext_scale(d_w[j], delta))
            Q_vec.append(acc)

        for s in range(N_CONS):
            off_m = L + 3 + 3 * s
            Q_mask = ext_add(
                Q_vec[off_m],
                ext_add(
                    ext_mul((0, 1, 0), Q_vec[off_m + 1]),
                    ext_mul((0, 0, 1), Q_vec[off_m + 2])
                )
            )
            lhs = Q_mask
            for j in range(L + 3):
                lhs = ext_add(lhs, ext_mul(r_cons[s][j], Q_vec[j]))
            rhs = ext_add(V_cons[s], ext_mul(delta, u_cons[s]))
            if lhs != rhs:
                return False

        Q_mask_A = ext_add(
            Q_vec[L],
            ext_add(
                ext_mul((0, 1, 0), Q_vec[L + 1]),
                ext_mul((0, 0, 1), Q_vec[L + 2])
            )
        )
        r1cs = self.vpr.build_r1cs(pk)
        rhs_A = Q_mask_A
        for m_idx, (pairs, C_expr) in enumerate(r1cs):
            term = ext_mul(delta, C_expr.eval_vole_Q(Q_vec, delta))
            for A_expr, B_expr in pairs:
                Qa = A_expr.eval_vole_Q(Q_vec, delta)
                Qb = B_expr.eval_vole_Q(Q_vec, delta)
                term = ext_add(term, ext_mul(Qa, Qb))
            rhs_A = ext_add(rhs_A, ext_mul(chi[m_idx], term))

        lhs_A = ext_add(A0_acc, ext_mul(delta, A1_acc))
        return lhs_A == rhs_A


# ---- KAT & Section-by-Section Tamper Suite ----
def run_kat_suite():
    scheme = VPRSignatureScheme(n=4, rounds=12)
    print("=" * 78)
    print(f"VPR-VOLE v1.0 KAT & TAMPER SUITE (Cauchy MDS, n=4, R=12, Q=2^61-1)")
    print("=" * 78)

    seed = hashlib.sha256(b"VPR-KAT-SEED-01").digest()
    sk, pk = scheme.keygen_from_seed(seed)
    pk_bytes = scheme.encode_key(pk)
    sk_bytes = scheme.encode_key(sk)
    assert scheme.decode_key(pk_bytes) == pk
    assert scheme.decode_key(sk_bytes) == sk

    t0 = time.perf_counter()
    msg_std = b"VPR-VOLE v1.0 Reference Test Vector"
    sig = scheme.sign(sk, pk, msg_std)
    t_sign = (time.perf_counter() - t0) * 1000
    t0 = time.perf_counter()
    assert scheme.verify(pk, msg_std, sig)
    t_ver = (time.perf_counter() - t0) * 1000

    print(f"Public key      : {len(pk_bytes)} bytes | Secret key: {len(sk_bytes)} bytes")
    print(f"Signature       : {len(sig):,} bytes ({len(sig)/1024:.2f} KB)")
    print(f"Sign / Verify   : {t_sign:.1f} ms / {t_ver:.1f} ms")
    print(f"pk hex (KAT)    : {pk_bytes.hex()[:32]}...")

    # Edge cases: empty message and 1 MB message
    for label, m in (("empty msg", b""), ("1MB msg", b"\xab" * (1 << 20))):
        s_m = scheme.sign(sk, pk, m)
        assert scheme.verify(pk, m, s_m), f"Failed on {label}"
    print("Edge cases      : empty msg OK, 1MB msg OK")

    # Section-by-section 1-bit tamper test
    m_len, L = scheme.m_len, scheme.L
    off_h2 = 16
    off_dt = 48
    off_dw = off_dt + (TAU - 1) * m_len * 8
    off_ucons = off_dw + L * 8
    off_vcons = off_ucons + N_CONS * 24
    off_a = off_vcons + N_CONS * 24
    off_path = off_a + 48
    off_com = off_path + TREE_DEPTH * 16

    sections = [
        ("salt_per_sig", 5),
        ("h2_challenge", off_h2 + 5),
        ("d_t_correction", off_dt + 100),
        ("d_w_witness", off_dw + 40),
        ("u_cons", off_ucons + 10),
        ("V_cons", off_vcons + 10),
        ("A0_A1_batch", off_a + 10),
        ("ggm_path", off_path + 30),
        ("hidden_com", off_com + 5),
    ]
    for name, pos in sections:
        bad = bytearray(sig)
        bad[pos] ^= 0x01
        assert not scheme.verify(pk, msg_std, bytes(bad)), f"Accepted tampered {name}!"
    for mname, mpos in (("d_t+Q", off_dt), ("d_w+Q", off_dw), ("u_cons+Q", off_ucons), ("A0+Q", off_a)):
        bad_q = bytearray(sig)
        val = int.from_bytes(bad_q[mpos:mpos + 8], "little")
        bad_q[mpos:mpos + 8] = (val + Q).to_bytes(8, "little")
        assert not scheme.verify(pk, msg_std, bytes(bad_q)), f"Accepted non-canonical {mname}!"
    assert not scheme.verify(pk, msg_std + b"!", sig)
    assert not scheme.verify(scheme.keygen()[1], msg_std, sig)
    print(f"Tamper suite    : {len(sections)}/9 sections + 4 non-canonical (+Q) + msg + pk rejected (100% PASS)")


def export_challenge(pk_file=None):
    scheme = VPRSignatureScheme(n=4, rounds=12)
    if pk_file:
        pk_bytes = open(pk_file, "rb").read()
        scheme.decode_key(pk_bytes)
    else:
        sk, pk = scheme.keygen()
        pk_bytes = scheme.encode_key(pk)
        sk_fname = f"challenge_secret_{pk_bytes.hex()[:8]}.key"
        with open(sk_fname, "wb") as fh:
            fh.write(scheme.encode_key(sk))
        print(f"[info] Secret key saved privately to {sk_fname} (DO NOT PUBLISH!)", file=sys.stderr)
    challenge = {
        "scheme": "VPR-Rational-Kerr-OWF v1.0",
        "field_Q": Q,
        "Q_hex": hex(Q),
        "extension_cubic_X3_minus": C3,
        "n_slits": 4,
        "rounds": 12,
        "linear_layer": "Cauchy_MDS_4 (M[i][j] = 1/(i+n+j+1) mod Q)",
        "domain_seed_ascii": "VPR-RATIONAL-KERR-61-V1.0",
        "challenge_pk_hex": pk_bytes.hex(),
        "goal": "Find sk in F_Q^{4x2} such that eval_owf_and_witness(sk)[0] == decode_key(challenge_pk_hex)",
    }
    print(json.dumps(challenge, indent=2))


def main():
    ap = argparse.ArgumentParser(description="VPR-VOLE v1.0 Post-Quantum Signature Prototype")
    ap.add_argument("--kat", action="store_true", help="Run KAT & tamper test suite")
    ap.add_argument("--challenge", action="store_true", help="Print Open Mathematical Challenge JSON")
    ap.add_argument("--pk-file", default="", help="Existing public key file for --challenge")
    ap.add_argument("--keygen", nargs=2, metavar=("SK_FILE", "PK_FILE"))
    ap.add_argument("--sign", nargs=3, metavar=("SK_FILE", "PK_FILE", "MSG_FILE"))
    ap.add_argument("--out", default="sig.bin", help="Output signature file for --sign")
    ap.add_argument("--verify", nargs=3, metavar=("PK_FILE", "MSG_FILE", "SIG_FILE"))
    args = ap.parse_args()

    scheme = VPRSignatureScheme(n=4, rounds=12)
    if args.kat:
        run_kat_suite()
    elif args.challenge:
        export_challenge(args.pk_file or None)
    elif args.keygen:
        sk, pk = scheme.keygen()
        open(args.keygen[0], "wb").write(scheme.encode_key(sk))
        open(args.keygen[1], "wb").write(scheme.encode_key(pk))
        print(f"Keys written: {args.keygen[0]} ({len(scheme.encode_key(sk))} B), {args.keygen[1]} ({len(scheme.encode_key(pk))} B)")
    elif args.sign:
        sk = scheme.decode_key(open(args.sign[0], "rb").read())
        pk = scheme.decode_key(open(args.sign[1], "rb").read())
        msg = open(args.sign[2], "rb").read()
        sig = scheme.sign(sk, pk, msg)
        open(args.out, "wb").write(sig)
        print(f"Signature written: {args.out} ({len(sig):,} B)")
    elif args.verify:
        pk = scheme.decode_key(open(args.verify[0], "rb").read())
        msg = open(args.verify[1], "rb").read()
        sig = open(args.verify[2], "rb").read()
        ok = scheme.verify(pk, msg, sig)
        print(f"Verification: {'VALID' if ok else 'INVALID'}")
    else:
        run_kat_suite()


if __name__ == "__main__":
    main()