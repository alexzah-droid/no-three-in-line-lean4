#!/usr/bin/env python3
"""Check rational data and depth zero. --audit also runs the external Rust trees."""
import argparse
import json
from pathlib import Path
import re
import subprocess
import time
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

def require(condition, message):
    if not condition:
        raise ValueError(message)


def pi_lower_bound():
    # Machin's identity. Truncate the first alternating series below and the second above.
    def atan(q, terms):
        return sum(Fraction((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(terms))
    return 16*atan(5, 8) - 4*atan(239, 3)


def verify_certificate(name, h, d_scale, j_num, j_den, s_num, s_den, target_num, target_den):
    K = len(h)
    require(K > 0 and all(len(row) == K for row in h), "empty or nonsquare")
    require(all(type(x) is int and x > 0 for x in
                (d_scale, j_num, j_den, s_num, s_den, target_num, target_den)), "invalid parameters")
    require(all(type(w) is int for row in h for w in row), "nonintegral weight")
    require(0 < PI_LO < pi_lower_bound(), "invalid pi approximation")
    require(all(h[i][j] >= 0 for i in range(K) for j in range(K)), "Negative entry")
    require(all(h[i][j] == h[j][i] for i in range(K) for j in range(K)), "Not symmetric")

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

    require(s * A1 < 2, f"s * A1 = {float(s*A1)} >= 2")
    require(s * rho_max / 2 < 2, f"s * rho_max / 2 = {float(s*rho_max/2)} >= 2")
    require(3 * s * s * J_star < PI_LO * PI_LO, "3*s^2*J* >= pi_lo^2")
    require(s * S_B > target, f"s * S_B = {float(s*S_B)} <= {float(target)}")

    H = int(s * rho_max) + 1
    require(s * rho_max / (H + 1) < 1, f"line cutoff failed at H={H}")

    print(f"=== {name} (arithmetic at supplied J*) ===")
    print(f"  K={K}, D={d_scale}, sum={total}, S(B)={S_B} ({float(S_B):.10f})")
    print(f"  b_max={b_max}, rho_max={rho_max} ({float(rho_max):.6f})")
    print(f"  h=1 maxima (row, col, d11, d1m1) = ({max_row}, {max_col}, {max_d11}, {max_d1m1}) => A1 = {A1} ({float(A1):.10f})")
    upper = -(-J_star * 10**10 // 1)
    print(f"  J* = {J_star} <= {upper // 10**10}.{upper % 10**10:010d}")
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

ROOT = Path(__file__).resolve().parents[1]
EXPORT = ROOT / 'search' / 'certificates.txt'
LEAN = ROOT / '.lake' / 'build' / 'bin' / 'verify-wavefront'
# Rust mode, independent weights, D, Q, depth, peak, denominator, scale and target numerators, nodes.
CASES = (
    ("prellberg", PRELLBERG_6x6, 10, 32768, 11, 12678736196647, 3865470566400, 100150344, 15050371, 60572),
    ("check12", RECORD_12x12, 100, 16384, 8, 1267874197961642, 386547056640000, 100150321, 15263882, 145682),
    ("verify16", RECORD_16x16, 1000, 16384, 8, 225399873985759140, 68719476736000000, 100150317, 15297374, 207236),
)


def check_inputs(data):
    lines = data.splitlines()
    require(len(lines) == len(CASES), "wrong number of cases")
    for line, case in zip(lines, CASES):
        mode, h, d, q, depth, num, den, scale, target, _ = case
        k = len(h)
        expected = [k,d,q,16,depth,328,100,num,den,scale,10**8,314159265,10**8,target,10**7]
        expected.extend(w for row in h for w in row)
        require(list(map(int, line.split())) == expected, f"{mode}: export mismatch")
        require(den == (d*k*q)**2 and q % (1 << depth) == 0, f"{mode}: invalid grid")


def check_result(case, output):
    mode, h, d, q, depth, num, den, scale, _, nodes = case
    records = re.findall(r"^PASS K=(\d+) tested=(\d+) leaves=(\d+) unresolved=(\d+) peak=(\d+)/(\d+)$",
                         output, re.MULTILINE)
    require(len(records) == 1, f"{mode}: missing or duplicate result")
    k, tested, leaves, unresolved, peak, divisor = map(int, records[0])
    require(k == len(h) and tested == nodes and 0 < leaves <= tested and unresolved == 0,
            f"{mode}: incomplete or unexpected tree")
    require(divisor == (d*k*q)**2 and peak*den == num*divisor, f"{mode}: peak mismatch")
    stats = re.findall(r"^depths=(\[[0-9, ]+\]) elapsed=[0-9]+\.[0-9]+s\n"
                       r"accepted=(\[[0-9, ]+\]) diagonal=(\[[0-9, ]+\]) scaled_mass=(\d+)/(\d+)$",
                       output, re.MULTILINE)
    require(len(stats) == 1, f"{mode}: missing or duplicate tree details")
    per_depth, accepted, diagonal = map(json.loads, stats[0][:3])
    require(all(len(a) == depth+1 for a in (per_depth, accepted, diagonal)),
            f"{mode}: wrong number of levels")
    require(sum(per_depth) == tested and sum(accepted) == leaves,
            f"{mode}: counter mismatch")
    # Reconstruct the parents from the bottom up. Each diagonal split
    # supplies two diagonal children and one off-diagonal child.
    children = diag_children = area = 0
    for i in range(depth, -1, -1):
        split_diag, rem = divmod(diag_children, 2)
        split_off, extra = divmod(children - 3*split_diag, 4)
        require(not rem and not extra and split_off >= 0 and diagonal[i] <= accepted[i],
                f"{mode}: invalid subdivision at depth {i}")
        require(per_depth[i] == accepted[i] + split_diag + split_off,
                f"{mode}: missing nodes at depth {i}")
        children, diag_children = per_depth[i], diagonal[i] + split_diag
        area += (2*accepted[i] - diagonal[i]) * (q >> i)**2
    require((children, diag_children, area) == (k*(k+1)//2, k, (k*q)**2),
            f"{mode}: incomplete coverage")
    a, b = map(int, stats[0][3:])
    require(b > 0 and Fraction(a,b) == Fraction(scale*sum(map(sum,h)), 10**8*d*k*k),
            f"{mode}: scaled mass mismatch")


def command(args, cwd=ROOT):
    print("+", *args, flush=True)
    start = time.monotonic()
    result = subprocess.run(args, cwd=cwd, text=True, stdout=subprocess.PIPE, check=True)
    print(f"wall time {time.monotonic()-start:.3f}s", flush=True)
    return result.stdout


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true", help="compare Lean export and run Rust replays")
    audit = parser.parse_args().audit
    data = EXPORT.read_text()
    check_inputs(data)
    if audit:
        require(command([str(LEAN), "export"]) == data, "rebuild Lean and compare its export")
    spots = []
    for mode, h, d, q, depth, num, den, scale, target, _ in CASES:
        k = len(h)
        verify_certificate(f"{k}x{k}", h, d, num, den, scale, 10**8, target, 10**7)
        vals = [eval_box_py(h, q, i*q, j*q, q, 16) for i in range(k) for j in range(i,k)]
        spots.append(f"{k}x{k} depth-0 ({len(vals)} boxes): maxV={max(vals)}, checksum={sum(vals)}")
    print(*spots, sep="\n", flush=True)
    if audit:
        rust = ["cargo", "run", "--release", "--"]
        for lines in (command([str(LEAN), "spotcheck"]), command(rust+["spotcheck"], ROOT/"search")):
            require(lines.splitlines() == spots, "depth-0 mismatch")
        for case in CASES:
            result = command(rust+[case[0]], ROOT/"search")
            check_result(case, result)
            print(result, end="", flush=True)
        print("PASS all three trees matched the Lean export and the rational checks")


if __name__ == "__main__":
    main()
