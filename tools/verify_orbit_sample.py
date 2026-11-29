#!/usr/bin/env python3
"""Independent arbitrary-precision verification of tools/upors_cert.rs.

Performs two completely independent checks using only Python built-in arbitrary-precision
integers (zero F256 fixed point, zero prefix-sum optimization, zero sibling-pair dedup,
zero custom Rust BigUint/Taylor-log code; explicit `require()` checks immune to `python3 -O`):

Part A — Complete T_11 orbit verification (5 pinned test subsets, incl. m=45 & m=46 boundaries):
  1. Compiles tools/upors_cert.rs with `-C overflow-checks=yes -D warnings` and runs `--dump-sample`
     (which exercises BOTH full height-11 DP and the production fast prefix-sum root merges
     `merge_root_single` and `merge_root_prefix`).
  2. Verifies exact Octopus sibling counts on Python-pinned inputs: 18, 36, 29, 45 (accepted)
     and 46 (rejected by cap m_max = 45).
  3. Recomputes all 512 histogram entries J(A) via textbook recursive DP and asserts bit-exact
     equality + exact combinatorial invariants (sum J(A) == |F|, J([9]) == 1, marginals 9|F|/2048).
  4. Verifies BOTH early and late exact rational moments (M_1, M_2, M_3, M_4, M_10, M_20, M_44)
     agree with upors_cert.rs within the proved per-orbit F256 error bound 340_122_240 * 2^-256.

Part B — Independent library-integer reconstruction of Table 2 and the two-sided sandwich:
  1. Parses the archived 448-bit S_1..S_44 accumulators directly from tools/upors_cert.rs
     (and computes exact uncapped moments directly in Python for both u_3 and l_3).
  2. Independently verifies the direct byte-layout r=1 identity P_raw(1) = (9! * g) / 2^203
     and verifies every displayed Table 2 and two-sided sandwich bit bound using ONLY outward-
     rounded exact integer powers: 2^r * (N << n)^10000 <= D^10000 (for UB) and >= (for LB).
"""

import ast
import math
import os
import re
import subprocess
import sys
import tempfile

H = 11
L = 1 << H
K = 9
M_MAX = 45
N2 = 1 << K
K_POW = 44
PROVED_ERR_NUM = 340_122_240  # * 2^-256
CHECK_MOMENTS = (1, 2, 3, 4, 10, 20, 44)

# Python-pinned test inputs (accepted orbits spanning 0/1/2/4 sibling pairs + m=45 boundary, plus m=46 rejected):
PINNED_ACCEPTED = [
    ([1024, 1026, 1028, 1030, 1032, 1034, 1036, 1038, 1040], 18),  # 0 pairs, merge_root_single
    ([0, 1, 4, 12, 20, 64, 128, 1024, 1026], 36),                  # 1 pair,  merge_root_prefix
    ([0, 1, 2, 3, 64, 65, 1024, 1025, 1536], 29),                  # 4 pairs, merge_root_prefix
    ([0, 1, 16, 64, 128, 512, 1024, 1088, 1089], 45),              # 2 pairs, exact m=45 boundary
]
PINNED_REJECTED = ([0, 2, 16, 64, 128, 512, 1024, 1088, 1089], 46)  # exact m=46 boundary


def require(cond, msg):
    """Explicit failure guard that cannot be stripped by `python3 -O`."""
    if not cond:
        raise SystemExit(f"VERIFICATION FAILED: {msg}")


def octopus_sibs_py(leaves):
    s = set(leaves)
    require(len(s) == K, f"expected {K} distinct leaves, got {leaves}")
    sibs = 0
    for _ in range(H):
        nxt = set()
        for x in s:
            if (x ^ 1) not in s:
                sibs += 1
            nxt.add(x >> 1)
        s = nxt
    return sibs


def build_f_py():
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
                        if not vr or (kl == 0 and kr == 0):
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
        return {(0, 0, 0): 1, (1, 1, 0): 1}
    mid = (lo + hi) // 2
    nl = sum(1 for _, x in active if x < mid)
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
            st = 0 if (kl == 0 and kr == 0) else (sl + sr + (1 if (kl == 0 or kr == 0) else 0))
            if st > M_MAX:
                continue
            key = (ml | (mr << nl), kt, st)
            out[key] = out.get(key, 0) + vl * vr
    return out


def exact_moments_python(jc, total_f, ks, c_vals=(5546, -7495, 1949), den_c_1=5546, z_nums=(100, 79, 20), z_den=100):
    """Exact rational M_k for k in `ks` using Python arbitrary-precision integers (NO F256, NO sym dedup)."""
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
                nxt[ob + o] = z_den * p0 + z_nums[0] * p1
                nxt[ob + stride + o] = z_den * p0 + z_nums[1] * p1
                nxt[ob + 2 * stride + o] = z_den * p0 + z_nums[2] * p1
        cur = nxt
    den_g = total_f * (z_den ** K)
    den_c = den_c_1 ** K
    sums = {k: 0 for k in ks}
    for j in range(1, 3 ** K):
        t = j
        c_num = 1
        for _ in range(K):
            c_num *= c_vals[t % 3]
            t //= 3
        u_num = den_g - cur[j]
        for k in ks:
            sums[k] += c_num * pow(u_num, k)
    return sums, den_c, den_g


def parse_archived_cap_s(cert_rs_path):
    """Parse exact signed 448-bit ARCHIVED_CAP_S[1..=44] directly from tools/upors_cert.rs."""
    txt = open(cert_rs_path, encoding="utf-8").read()
    m = re.search(r"const ARCHIVED_CAP_S:.*?=\s*\[(.*?)\];", txt, re.S)
    require(m is not None, "could not find ARCHIVED_CAP_S in tools/upors_cert.rs")
    rows = re.findall(r"\[([^\]]+)\]", m.group(1))
    require(len(rows) == K_POW + 1, f"expected {K_POW + 1} archived rows, got {len(rows)}")
    out = []
    for row in rows:
        limbs = [int(tok.strip().removesuffix("u64"), 0) for tok in row.split(",") if tok.strip()]
        require(len(limbs) == 7, f"expected 7 u64 limbs, got {len(limbs)}")
        val = 0
        for i, w in enumerate(limbs):
            val |= w << (64 * i)
        # Signed 448-bit two's complement:
        if val >= (1 << 447):
            val -= (1 << 448)
        out.append(val)
    return out


def eval_rational_from_s(s_vals, denom_c, weight_scale, h, q, l1_bound, is_ub):
    """Exact Python rational evaluation of the 44-term binomial moment sum + error + Leibniz tail."""
    require(q * 81 < ((K_POW + 2) * L) * (1 << h), f"Leibniz precondition failed at h={h}, q={q}")
    err_num = PROVED_ERR_NUM * weight_scale
    shift_base = 11 * (K_POW + 1)
    total = 0
    b_k = 1
    k_lim = min(K_POW, q)
    for k in range(1, k_lim + 1):
        b_k = (b_k * (q - (k - 1))) // k
        signed_16s = (-s_vals[k] if (k % 2 == 1) else s_vals[k]) << 4
        adj = signed_16s + (err_num if is_ub else -err_num)
        total += (adj * b_k) << ((K_POW + 1 - k) * h + shift_base)
    if q > K_POW:
        b_rem = (b_k * (q - K_POW)) // (K_POW + 1)
        rem = (l1_bound * weight_scale * b_rem * (81 ** (K_POW + 1))) << 256
        total += rem if is_ub else -rem
    require(total > 0, f"rational bound non-positive at h={h}, q={q}, is_ub={is_ub}")
    den = denom_c << (256 + (K_POW + 1) * h + shift_base)
    return total, den


def prove_bits_lb_int(num, den, b_10000):
    """Prove num/den <= 2^(-b_10000 / 10000) strictly using pure Python integer powers.

    Uses outward 220-bit truncation (A_hi >= A/2^s, B_lo <= B/2^s) so:
      (A_hi^10000) << r <= B_lo^10000  ==>  (A^10000) << r <= B^10000  <==>  num/den <= 2^(-b/10000).
    """
    n, r = divmod(b_10000, 10_000)
    a = num << n
    b = den
    s = max(0, max(a.bit_length(), b.bit_length()) - 220)
    a_hi = (a >> s) + 1
    b_lo = b >> s
    require(b_lo > 0 and ((a_hi ** 10_000) << r) <= (b_lo ** 10_000),
            f"LB proof failed for -log2(num/den) >= {b_10000/10000:.4f}")


def prove_bits_ub_int(num, den, b_10000):
    """Prove num/den >= 2^(-b_10000 / 10000) strictly using pure Python integer powers.

    Uses outward 220-bit truncation (A_lo <= A/2^s, B_hi >= B/2^s) so:
      (A_lo^10000) << r >= B_hi^10000  ==>  (A^10000) << r >= B^10000  <==>  num/den >= 2^(-b/10000).
    """
    n, r = divmod(b_10000, 10_000)
    a = num << n
    b = den
    s = max(0, max(a.bit_length(), b.bit_length()) - 220)
    a_lo = a >> s
    b_hi = (b >> s) + 1
    require(a_lo > 0 and ((a_lo ** 10_000) << r) >= (b_hi ** 10_000),
            f"UB proof failed for -log2(num/den) <= {b_10000/10000:.4f}")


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
    total_all = math.comb(L, K)
    require(total_f == 180_700_154_447_569_471_488, f"|F| mismatch: {total_f}")

    # Part A: verify pinned rejected m=46 boundary + 4 accepted orbits (incl. m=45 + merge_root_single/prefix)
    rej_lines = [l.strip() for l in out.splitlines() if l.startswith("REJECTED ")]
    require(len(rej_lines) == 1, f"expected 1 REJECTED line, got {len(rej_lines)}")
    rej_l_start = rej_lines[0].index("leaves=[") + len("leaves=")
    rej_l_end = rej_lines[0].index("]", rej_l_start) + 1
    rej_leaves = ast.literal_eval(rej_lines[0][rej_l_start:rej_l_end])
    require(rej_leaves == PINNED_REJECTED[0], f"rejected boundary mismatch: {rej_leaves}")
    rej_sibs = octopus_sibs_py(rej_leaves)
    require(rej_sibs == PINNED_REJECTED[1] and rej_sibs > M_MAX, f"rejected sibs={rej_sibs}")

    lines = [l.strip() for l in out.splitlines() if l.startswith("ORBIT ") or l.startswith("JC ")]
    require(len(lines) == 2 * len(PINNED_ACCEPTED), f"expected {len(PINNED_ACCEPTED)} orbit pairs, got {len(lines)//2}")
    pow2_256 = 1 << 256

    for orbit_idx, (exp_leaves, exp_sibs) in enumerate(PINNED_ACCEPTED):
        hdr = lines[2 * orbit_idx]
        jc_line = lines[2 * orbit_idx + 1]
        l_start = hdr.index("leaves=[") + len("leaves=")
        l_end = hdr.index("]", l_start) + 1
        leaves = ast.literal_eval(hdr[l_start:l_end])
        require(leaves == exp_leaves, f"orbit {orbit_idx} leaves {leaves} != pinned {exp_leaves}")
        py_sibs = octopus_sibs_py(leaves)
        require(py_sibs == exp_sibs and py_sibs <= M_MAX, f"orbit {orbit_idx} sibs {py_sibs} != {exp_sibs}")

        rust_m = {}
        for tok in hdr[l_end:].split():
            if tok.startswith("m") and "=" in tok:
                k_s, val_s = tok.split("=", 1)
                k = int(k_s[1:])
                sign = -1 if val_s.startswith("-") else 1
                rust_m[k] = sign * int(val_s[1:], 16)
        rust_jc = [int(x) for x in jc_line[3:].split(",")]
        require(len(rust_jc) == N2, f"expected {N2} histogram entries")

        dp = solve_dp_textbook(f, H, 0, L, leaves)
        py_jc = [0] * N2
        for (m, k, _s), v in dp.items():
            if k == K:
                py_jc[m] += v
        require(py_jc == rust_jc, f"histogram mismatch for leaves={leaves}")
        require(sum(py_jc) == total_f, "histogram sum != |F|")
        require(py_jc[N2 - 1] == 1, "J([9]) != 1")
        for i in range(K):
            marg = sum(py_jc[m] for m in range(N2) if (m >> i) & 1)
            require(marg * L == K * total_f, f"marginal {i} mismatch")

        sums, den_c, den_g = exact_moments_python(py_jc, total_f, CHECK_MOMENTS)
        for k in CHECK_MOMENTS:
            require(k in rust_m, f"missing m{k} in Rust dump")
            den_k = den_c * (den_g ** k)
            diff = abs(16 * rust_m[k] * den_k - sums[k] * pow2_256)
            require(diff <= PROVED_ERR_NUM * den_k, f"moment M_{k} error exceeded proved bound on leaves={leaves}")
        print(f"  [PASS] Orbit leaves={leaves} (sibs={py_sibs}): 512/512 hist exact, M_{list(CHECK_MOMENTS)} within 2^-227.5")
    print(f"  [PASS] Boundary rejection leaves={rej_leaves} (sibs={rej_sibs} > {M_MAX})")

    # Part B: independent pure-Python reconstruction of Table 2 + two-sided sandwich + direct raw r=1 check
    cap_s = parse_archived_cap_s(cert_rs)
    code_mod = 376 ** 9
    g_quot = (1 << 104) // code_mod
    require(g_quot == 135_029_588, f"g_quot mismatch: {g_quot}")
    code_limit = g_quot * code_mod
    alpha_num = math.factorial(9) * total_all * code_limit
    alpha_den = 1 << 203

    # Direct byte-layout r=1 raw check: P_raw(1) = (9! * g) / 2^203
    raw_r1_n = math.factorial(9) * g_quot
    raw_r1_d = 1 << 203
    cap_r1_lb_n, cap_r1_lb_d = eval_rational_from_s(cap_s, total_all, total_f, 0, 1, 7700, is_ub=False)
    cap_r1_ub_n, cap_r1_ub_d = eval_rational_from_s(cap_s, total_all, total_f, 0, 1, 7700, is_ub=True)
    require(cap_r1_lb_n * alpha_num * raw_r1_d <= raw_r1_n * cap_r1_lb_d * alpha_den, "raw r=1 LB failed")
    require(cap_r1_ub_n * alpha_num * raw_r1_d >= raw_r1_n * cap_r1_ub_d * alpha_den, "raw r=1 UB failed")

    # Verify all 7 Table 2 Cap+Cap lower bounds via pure Python integer powers (ZERO custom Rust log code!):
    for h_bits, q_exact, exp_cb in [
        (48, 1 << 46, 141_7220),
        (48, 1 << 47, 137_1012),
        (48, 1 << 48, 131_7076),
        (48, 1 << 49, 125_3590),
        (48, 1 << 50, 117_8522),
        (48, 1 << 51, 108_9894),
        (64, 1 << 64, 131_7076),
    ]:
        cn, cd = eval_rational_from_s(cap_s, total_all, total_f, h_bits, q_exact, 7700, is_ub=True)
        prove_bits_lb_int(cn, cd, exp_cb)

    # Verify full two-sided sandwich at (h=48, q=2^48) for BOTH E and P_raw = alpha * E:
    # Uncapped exact moments in pure Python (exact rational -> direct binomial sum, zero F256!)
    uncap_jc = [math.comb(L - K, K - m.bit_count()) for m in range(N2)]
    all_ks = tuple(range(1, K_POW + 1))
    u3_sums, u3_dc, u3_dg = exact_moments_python(uncap_jc, total_all, all_ks)
    l3_sums, l3_dc, l3_dg = exact_moments_python(
        uncap_jc, total_all, all_ks,
        c_vals=(155_382, -195_647, 40_265), den_c_1=178_600,  # 87/100=155382/178600, -195647/178600, 8053/35720=40265/178600
        z_nums=(25, 20, 1), z_den=25,                        # 1, 4/5, 1/25
    )

    def eval_exact_uncap(sums_d, dc, dg, l1_b, is_ub):
        q = 1 << 48
        h = 48
        # Common denominator: dc * dg^K_POW * 2^(h*(K_POW+1)) * 2048^(K_POW+1)
        shift_h = h * (K_POW + 1)
        shift_rem = 11 * (K_POW + 1)
        den = (dc * (dg ** K_POW)) << (shift_h + shift_rem)
        total = 0
        b_k = 1
        for k in range(1, K_POW + 1):
            b_k = (b_k * (q - (k - 1))) // k
            sign = -1 if (k % 2 == 1) else 1
            term = sign * sums_d[k] * (dg ** (K_POW - k)) * b_k
            total += term << ((K_POW + 1 - k) * h + shift_rem)
        b_rem = (b_k * (q - K_POW)) // (K_POW + 1)
        rem = l1_b * dc * (dg ** K_POW) * b_rem * (81 ** (K_POW + 1))
        total += rem if is_ub else -rem
        require(total > 0, "exact uncapped bound non-positive")
        return total, den

    uub_n, uub_d = eval_exact_uncap(u3_sums, u3_dc, u3_dg, 7700, is_ub=True)
    ulb_n, ulb_d = eval_exact_uncap(l3_sums, l3_dc, l3_dg, 1600, is_ub=False)
    cub_n, cub_d = eval_rational_from_s(cap_s, total_all, total_f, 48, 1 << 48, 7700, is_ub=True)
    clb_n, clb_d = eval_rational_from_s(cap_s, total_all, total_f, 48, 1 << 48, 7700, is_ub=False)
    cap_lb_n = clb_n * (1000 ** 9)
    cap_lb_d = clb_d * (1149 ** 9)

    prove_bits_lb_int(uub_n, uub_d, 127_9743)
    prove_bits_ub_int(ulb_n, ulb_d, 128_0239)
    prove_bits_lb_int(cub_n, cub_d, 131_7076)
    prove_bits_ub_int(cap_lb_n, cap_lb_d, 133_5111)
    prove_bits_lb_int(uub_n * alpha_num, uub_d * alpha_den, 127_9997)
    prove_bits_ub_int(ulb_n * alpha_num, ulb_d * alpha_den, 128_0493)
    prove_bits_lb_int(cub_n * alpha_num, cub_d * alpha_den, 131_7330)
    prove_bits_ub_int(cap_lb_n * alpha_num, cap_lb_d * alpha_den, 133_5365)

    print("  [PASS] Independent Python integer-power proofs: all 7 Table 2 rows, direct r=1 raw=(9!*g)/2^203,")
    print("         and full two-sided sandwich E_unc [127.9743,128.0239], E_cap [131.7076,133.5111],")
    print("         P_raw,unc [127.9997,128.0493], P_raw,cap [131.7330,133.5365] verified (ZERO custom log code)!")
    print("PASS: independent Python arbitrary-precision orbit + Table 2 + sandwich verification succeeded.")


if __name__ == "__main__":
    main()
