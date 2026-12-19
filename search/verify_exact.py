#!/usr/bin/env python3
"""
Independent exact-rational (fractions.Fraction) verifier for Prellberg's
discrete wavefront theorem (arXiv:2612.12629, Theorems 1-2 & Lemma 5).
"""
from fractions import Fraction

PI_LO = Fraction(314159265, 100000000)  # 3.14159265 < pi

PRELLBERG_6x6 = [
    [0, 27, 28, 23, 22, 19],
    [27, 31, 14, 12, 12, 21],
    [28, 14, 5, 8, 10, 15],
    [23, 12, 8, 7, 8, 12],
    [22, 12, 10, 8, 7, 10],
    [19, 21, 15, 12, 10, 9],
]

RECORD_12x12 = [
    [0, 0, 0, 265, 336, 359, 336, 318, 303, 260, 149, 67],
    [0, 0, 215, 390, 305, 205, 185, 204, 200, 228, 260, 199],
    [0, 215, 390, 391, 201, 141, 127, 119, 134, 148, 193, 326],
    [265, 390, 391, 184, 120, 98, 95, 94, 98, 123, 152, 269],
    [336, 305, 201, 120, 81, 71, 67, 74, 82, 113, 129, 216],
    [359, 205, 141, 98, 71, 66, 64, 68, 80, 109, 110, 176],
    [336, 185, 127, 95, 67, 64, 61, 65, 80, 98, 93, 147],
    [318, 204, 119, 94, 74, 68, 65, 71, 84, 89, 82, 124],
    [303, 200, 134, 98, 82, 80, 80, 84, 89, 90, 76, 107],
    [260, 228, 148, 123, 113, 109, 98, 89, 90, 91, 80, 98],
    [149, 260, 193, 152, 129, 110, 93, 82, 76, 80, 72, 93],
    [67, 199, 326, 269, 216, 176, 147, 124, 107, 98, 93, 86],
]

RECORD_16x16 = [
    [0, 0, 0, 0, 2334, 3164, 3652, 3750, 3557, 3311, 3127, 2922, 2541, 1916, 1095, 550],
    [0, 0, 0, 1186, 3707, 3229, 3093, 2538, 2337, 2587, 2668, 2632, 2645, 2533, 1669, 1077],
    [0, 0, 652, 3855, 3908, 3521, 2125, 1574, 1665, 1498, 1591, 1750, 1850, 2343, 2959, 2575],
    [0, 1186, 3855, 3906, 3911, 2447, 1548, 1342, 1210, 1228, 1160, 1232, 1381, 1634, 2233, 3520],
    [2334, 3707, 3908, 3911, 2349, 1453, 1160, 1058, 980, 973, 1008, 1030, 1172, 1478, 1796, 3060],
    [3164, 3229, 3521, 2447, 1453, 989, 843, 730, 752, 741, 808, 883, 1046, 1385, 1561, 2503],
    [3652, 3093, 2125, 1548, 1160, 843, 717, 684, 670, 691, 743, 838, 1030, 1302, 1350, 2121],
    [3750, 2538, 1574, 1342, 1058, 730, 684, 636, 627, 654, 680, 824, 1005, 1187, 1178, 1802],
    [3557, 2337, 1665, 1210, 980, 752, 670, 627, 598, 630, 680, 828, 936, 1066, 1028, 1572],
    [3311, 2587, 1498, 1228, 973, 741, 691, 654, 630, 619, 723, 831, 871, 947, 929, 1381],
    [3127, 2668, 1591, 1160, 1008, 808, 743, 680, 680, 723, 792, 871, 857, 885, 837, 1223],
    [2922, 2632, 1750, 1232, 1030, 883, 838, 824, 828, 831, 871, 897, 883, 889, 784, 1094],
    [2541, 2645, 1850, 1381, 1172, 1046, 1030, 1005, 936, 871, 857, 883, 856, 886, 759, 1008],
    [1916, 2533, 2343, 1634, 1478, 1385, 1302, 1187, 1066, 947, 885, 889, 886, 873, 819, 955],
    [1095, 1669, 2959, 2233, 1796, 1561, 1350, 1178, 1028, 929, 837, 784, 759, 819, 756, 915],
    [550, 1077, 2575, 3520, 3060, 2503, 2121, 1802, 1572, 1381, 1223, 1094, 1008, 955, 915, 839],
]

def _require(cond, msg):
    """Runtime check that cannot be disabled by python3 -O / PYTHONOPTIMIZE."""
    if not cond:
        raise RuntimeError(f"Verification failed: {msg}")


def verify_certificate(name, h, d_scale, j_num, j_den, s_num, s_den, target_num, target_den):
    K = len(h)
    _require(K > 0 and d_scale > 0, "K and d_scale must be positive")
    _require(j_den > 0 and s_num > 0 and s_den > 0 and target_den > 0, "Denominators and s_num must be positive")
    _require(all(len(row) == K for row in h), "Not square")
    _require(all(h[i][j] >= 0 for i in range(K) for j in range(K)), "Negative entry")
    _require(all(h[i][j] == h[j][i] for i in range(K) for j in range(K)), "Not symmetric")

    total = sum(h[i][j] for i in range(K) for j in range(K))
    b_max = max(h[i][j] for i in range(K) for j in range(K))
    S_B = Fraction(total, K * K * d_scale)
    rho_max = Fraction(b_max, d_scale)

    max_row = max(sum(h[i][j] for j in range(K)) for i in range(K))
    max_col = max(sum(h[i][j] for i in range(K)) for j in range(K))
    max_d11 = max(
        sum(h[i][i + c] for i in range(K) if 0 <= i + c < K)
        for c in range(-(K - 1), K)
    )
    max_d1m1 = max(
        sum(h[i][c - i] for i in range(K) if 0 <= c - i < K)
        for c in range(0, 2 * K - 1)
    )
    A1 = Fraction(max(max_row, max_col, max_d11, max_d1m1), K * d_scale)

    J_star = Fraction(j_num, j_den)
    s = Fraction(s_num, s_den)
    target = Fraction(target_num, target_den)

    _require(s * A1 < 2, f"s * A1 = {float(s*A1)} >= 2")
    _require(s * rho_max / 2 < 2, f"s * rho_max / 2 = {float(s*rho_max/2)} >= 2")
    _require(3 * s * s * J_star < PI_LO * PI_LO, "3*s^2*J* >= pi_lo^2")
    _require(s * S_B > target, f"s * S_B = {float(s*S_B)} <= {float(target)}")

    H = int(s * rho_max) + 1
    _require(s * rho_max / (H + 1) < 1, f"s * rho_max / (H+1) = {float(s*rho_max/(H+1))} >= 1")

    print(f"=== {name} ===")
    print(f"  K={K}, D={d_scale}, sum={total}, S(B)={S_B} ({float(S_B):.10f})")
    print(f"  b_max={b_max}, rho_max={rho_max} ({float(rho_max):.6f})")
    print(f"  h=1 maxima (row, col, d11, d1m1) = ({max_row}, {max_col}, {max_d11}, {max_d1m1}) => A1 = {A1} ({float(A1):.10f})")
    print(f"  J* = {J_star} ({float(J_star):.12f})")
    print(f"  Rational scaling s = {s} ({float(s):.12f})")
    print(f"  CHECK 1 (h=1 lines):  s * A1 = {float(s * A1):.10f} < 2   [PASS]")
    print(f"  CHECK 2 (h>=2 lines): s * rho_max / 2 = {float(s * rho_max / 2):.10f} < 2   [PASS]")
    print(f"  CHECK 3 (wavefront):  3 * s^2 * J* / pi_lo^2 = {float(3 * s * s * J_star / (PI_LO * PI_LO)):.12f} < 1   [PASS]")
    print(f"  CHECK 4 (H cutoff):   H = {H}, s * rho_max / (H+1) = {float(s * rho_max / (H+1)):.6f} < 1   [PASS]")
    print(f"  CHECK 5 (bound):      s * S(B) = {s * S_B} ({float(s * S_B):.12f}) > {target} ({float(target)})   [PASS]")

def ray_py(h, q, m, x, y, d, a, n, r, s):
    k = len(h)
    if r: x = m - x - d
    if s: y = m - y - d
    b = a + 1
    cx = 0 if r else m
    cy = 0 if s else m
    w = n * (cx - x - d) + (b if s else a) * (cy - y - d)
    start = x + (2 * n * w // (n * n + b * b) if w > 0 else 0)
    total = 0
    for i in range(start // q, k):
        L = max(start, i * q)
        R = (i + 1) * q
        old = 0
        row = h[k - 1 - i if r else i]
        for j in range(y // q, k + 1):
            v = 0 if j == k else row[k - 1 - j if s else j]
            c = v - old
            old = v
            if j == y // q:
                cut = L
            elif c > 0:
                cut = x + (n * (j * q - y - d)) // b
            elif a > 0:
                cut = x + d + (n * (j * q - y) + a - 1) // a
            else:
                cut = m
            clamped = max(L, min(R, cut))
            total += c * (R - clamped)
    return total

def eval_box_py(h, q, x, y, d, n):
    k = len(h)
    m = k * q
    cap = max(max(r) for r in h) * m
    v = 0
    for t in (0, 1):
        xx, yy = (y, x) if t == 1 else (x, y)
        for s in (False, True):
            for a in range(n):
                z = min(cap, ray_py(h, q, m, xx, yy, d, a, n, False, s) + ray_py(h, q, m, xx, yy, d, a, n, True, not s))
                v += z * z
    return v

if __name__ == "__main__":
    verify_certificate(
        "Prellberg 6x6 (arXiv:2612.12629)",
        PRELLBERG_6x6, 10,
        12678736196647, 3865470566400,
        100150344, 100000000,
        15050371, 10000000
    )
    verify_certificate(
        "Intermediate Record 12x12",
        RECORD_12x12, 100,
        1267874197961642, 386547056640000,
        100150321, 100000000,
        15263882, 10000000
    )
    verify_certificate(
        "16x16 unwarped quadratic wavefront (Dec 19, 2026)",
        RECORD_16x16, 1000,
        225399873985759140, 68719476736000000,
        100150317, 100000000,
        15297374, 10000000
    )
    print("\n=== Depth-0 exact-int spotcheck ===")
    for name, h, q in [
        ("Prellberg 6x6", PRELLBERG_6x6, 32768),
        ("Record 12x12", RECORD_12x12, 16384),
        ("Record 16x16", RECORD_16x16, 16384),
    ]:
        k = len(h)
        vals = [eval_box_py(h, q, i*q, j*q, q, 16) for i in range(k) for j in range(i, k)]
        print(f"  {name} depth-0 ({len(vals)} boxes): maxV={max(vals)}, checksum={sum(vals)}")
