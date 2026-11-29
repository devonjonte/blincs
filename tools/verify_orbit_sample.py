#!/usr/bin/env python3
"""Independent arbitrary-precision spot-check of tools/upors_cert.rs on complete T_11 orbits.

Compiles tools/upors_cert.rs with `-C overflow-checks=yes`, dumps 3 diverse complete T_11
orbits (0, 1, and 4 sibling pairs, computed with sibling-pair dedup and F256 arithmetic),
recomputes every orbit's exact 512-entry intersection histogram J(A) and exact rational
moments M_1..M_4 from scratch in textbook Python arbitrary-precision integer arithmetic
(zero F256 fixed point, zero prefix-sum optimization, zero sibling-pair deduplication),
and verifies:
  1. Bit-exact equality of all 512 histogram entries J(A),
  2. Exact histogram invariants sum J(A) == |F|, J([9]) == 1, sum_{A ni i} J(A) == 9|F|/2048,
  3. Exact rational moments M_1..M_4 agree with upors_cert.rs within the proved
     per-orbit F256 error bound 340_122_240 * 2^-256 (< 2^-227.5).
"""

import ast
import os
import subprocess
import sys
import tempfile

H = 11
L = 1 << H
K = 9
M_MAX = 45
N2 = 1 << K
PROVED_ERR_NUM = 340_122_240  # * 2^-256


def build_f_py():
    # f[h][k][s] = number of k-subsets of [2^h] with exact Octopus sibling count s.
    f = [[[0] * (M_MAX + 1) for _ in range(K + 1)] for _ in range(H + 1)]
    f[0][0][0] = 1
    f[0][1][0] = 1
    for h in range(H):
        prev = f[h]
        cur = f[h + 1]
        cur[0][0] = 1
        for kl in range(K + 1):
            for sl in range(M_MAX + 1):
                vl = prev[kl][sl]
                if not vl:
                    continue
                for kr in range(K - kl + 1):
                    for sr in range(M_MAX + 1):
                        vr = prev[kr][sr]
                        if not vr:
                            continue
                        if kl == 0 and kr == 0:
                            continue
                        s = sl + sr + (1 if (kl == 0 or kr == 0) else 0)
                        if s <= M_MAX:
                            cur[kl + kr][s] += vl * vr
    return f


def solve_dp_textbook(f, h, lo, hi, leaves):
    """Textbook recursive exact intersection DP with zero prefix-sum optimization."""
    active = [(i, x) for i, x in enumerate(leaves) if lo <= x < hi]
    if not active:
        return None
    if h == 0:
        # Single target leaf at index active[0][0]
        res = {}
        res[(0, 0, 0)] = 1
        res[(1, 1, 0)] = 1
        return res
    mid = (lo + hi) // 2
    l_idx = [i for i, x in active if x < mid]
    r_idx = [i for i, x in active if x >= mid]
    nl = len(l_idx)
    nr = len(r_idx)
    dl = solve_dp_textbook(f, h - 1, lo, mid, leaves)
    dr = solve_dp_textbook(f, h - 1, mid, hi, leaves)

    def get_dict(d, fh):
        if d is not None:
            return d
        out = {}
        for k in range(K + 1):
            for s in range(M_MAX + 1):
                v = fh[k][s]
                if v:
                    out[(0, k, s)] = v
        return out

    ld = get_dict(dl, f[h - 1])
    rd = get_dict(dr, f[h - 1])
    out = {}
    for (ml, kl, sl), vl in ld.items():
        for (mr, kr, sr), vr in rd.items():
            kt = kl + kr
            if kt > K:
                continue
            if kl == 0 and kr == 0:
                st = 0
            else:
                st = sl + sr + (1 if (kl == 0 or kr == 0) else 0)
            if st > M_MAX:
                continue
            mt = ml | (mr << nl)
            key = (mt, kt, st)
            out[key] = out.get(key, 0) + vl * vr
    return out


def exact_moments_python(jc, total_f):
    """Exact rational M_1..M_4 using Python arbitrary-precision integers (NO F256, NO sym dedup)."""
    # Exact 9-axis Kronecker transform with exact integer scaling by 100^9:
    # z_0 = 100/100, z_1 = 79/100, z_2 = 20/100
    cur = list(jc)
    for axis in range(K):
        stride = 1 << (K - 1 - axis)
        blocks = len(cur) // (2 * stride)
        nxt = [0] * (blocks * 3 * stride)
        for b in range(blocks):
            ib = b * 2 * stride
            ob = b * 3 * stride
            for o in range(stride):
                p0 = cur[ib + o]
                p1 = cur[ib + stride + o]
                nxt[ob + o] = 100 * p0 + 100 * p1
                nxt[ob + stride + o] = 100 * p0 + 79 * p1
                nxt[ob + 2 * stride + o] = 100 * p0 + 20 * p1
        cur = nxt
    den_g = total_f * (100 ** K)
    # Exact c_j = c_num_j / 5546^9:
    c_vals = [5546, -7495, 1949]
    den_c = 5546 ** K
    sums = [0, 0, 0, 0, 0]  # scaled by den_c * den_g^k
    for j in range(1, 3 ** K):
        t = j
        c_num = 1
        for _ in range(K):
            c_num *= c_vals[t % 3]
            t //= 3
        u_num = den_g - cur[j]  # u_j = u_num / den_g
        u_pow = u_num
        for k in range(1, 5):
            sums[k] += c_num * u_pow
            u_pow *= u_num
    return sums, den_c, den_g


def main():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    cert_rs = os.path.join(root, "tools", "upors_cert.rs")
    with tempfile.TemporaryDirectory(prefix="upors-sample-") as td:
        bin_path = os.path.join(td, "upors_cert")
        subprocess.run(
            ["rustc", "--edition", "2024", "-O", "-C", "overflow-checks=yes", "-D", "warnings", cert_rs, "-o", bin_path],
            check=True,
        )
        out = subprocess.check_output([bin_path, "--dump-sample"], text=True)

    f = build_f_py()
    total_f = sum(f[H][K])
    assert total_f == 180_700_154_447_569_471_488

    lines = [l.strip() for l in out.splitlines() if l.startswith("ORBIT ") or l.startswith("JC ")]
    assert len(lines) == 6, f"expected 3 orbit pairs, got {len(lines)}"
    pow2_256 = 1 << 256

    for idx in range(0, len(lines), 2):
        hdr = lines[idx]
        jc_line = lines[idx + 1]
        # Parse leaves=[...] pmask=... m1=... m2=... m3=... m4=...
        l_start = hdr.index("leaves=[") + len("leaves=")
        l_end = hdr.index("]", l_start) + 1
        leaves = ast.literal_eval(hdr[l_start:l_end])
        rust_m = {}
        for tok in hdr[l_end:].split():
            if tok.startswith("m") and "=" in tok:
                k_s, val_s = tok.split("=", 1)
                k = int(k_s[1:])
                sign = -1 if val_s.startswith("-") else 1
                rust_m[k] = sign * int(val_s[1:], 16)
        rust_jc = [int(x) for x in jc_line[3:].split(",")]
        assert len(rust_jc) == N2

        dp = solve_dp_textbook(f, H, 0, L, leaves)
        py_jc = [0] * N2
        for (m, k, _s), v in dp.items():
            if k == K:
                py_jc[m] += v
        assert py_jc == rust_jc, f"histogram mismatch for leaves={leaves}"
        assert sum(py_jc) == total_f
        assert py_jc[N2 - 1] == 1
        for i in range(K):
            marg = sum(py_jc[m] for m in range(N2) if (m >> i) & 1)
            assert marg * L == K * total_f

        sums, den_c, den_g = exact_moments_python(py_jc, total_f)
        for k in range(1, 5):
            # Rust value represents M_k^rust = (16 * rust_m[k]) / 2^256
            # Exact Python value is M_k^exact = sums[k] / (den_c * den_g^k)
            # Check |M_k^rust - M_k^exact| <= PROVED_ERR_NUM / 2^256:
            # <=> |16 * rust_m[k] * den_c * den_g^k - sums[k] * 2^256| <= PROVED_ERR_NUM * den_c * den_g^k
            den_k = den_c * (den_g ** k)
            diff = abs(16 * rust_m[k] * den_k - sums[k] * pow2_256)
            bound = PROVED_ERR_NUM * den_k
            assert diff <= bound, f"orbit {leaves} k={k}: diff exceeds proved error bound!"
        print(f"  PASS orbit {leaves}: exact 512-entry J(A) match + exact rational M_1..M_4 within proved 2^-227.5 bound!")
    print("INDEPENDENT MULTIPRECISION ORBIT VERIFICATION PASSED (3/3 complete T_11 orbits, zero F256/sym-dedup).")


if __name__ == "__main__":
    main()
