#!/usr/bin/env python3
"""Verify all reported Table 1/Table 2 circuits and Ascon 17g/23g NG15/NG45 area and delay metrics."""
from fractions import Fraction

# Exact standard-cell parameters from Supplementary Table S1 (Rasoolzadeh, ToSC 2022)
# (name, fan_in, ng15_delay_mps, ng15_area_qge, sym_type)
GATES = [
    ("INV",   1, 1580, 3, "none"),
    ("NAND2", 2, 2031, 4, "sym2"),
    ("AND2",  2, 3580, 6, "sym2"),
    ("NOR2",  2, 2554, 4, "sym2"),
    ("OR2",   2, 3644, 6, "sym2"),
    ("XNOR2", 2, 6788, 9, "sym2"),
    ("XOR2",  2, 5268, 9, "sym2"),
    ("NAND3", 3, 2361, 6, "sym3"),
    ("AND3",  3, 5496, 8, "sym3"),
    ("NOR3",  3, 3788, 6, "sym3"),
    ("OR3",   3, 5862, 8, "sym3"),
    ("OAI21", 3, 2830, 6, "ao21"),
    ("AOI21", 3, 3394, 6, "ao21"),
    ("NAND4", 4, 4659, 7, "sym4"),
    ("AND4",  4, 7125, 9, "sym4"),
    ("NOR4",  4, 5250, 7, "sym4"),
    ("OR4",   4, 7683, 9, "sym4"),
    ("OAI22", 4, 3776, 7, "ao22"),
    ("AOI22", 4, 4070, 7, "ao22"),
]
FANIN = {g[0]: g[1] for g in GATES}
NG15_AREA = {g[0]: Fraction(g[3], 4) for g in GATES}
NG15_DELAY = {g[0]: g[2] / 1000.0 for g in GATES}
NG45_AREA = {
    "INV": Fraction(2, 3),   "NAND2": Fraction(1, 1), "NOR2": Fraction(1, 1),
    "AND2": Fraction(4, 3),  "OR2": Fraction(4, 3),   "XOR2": Fraction(2, 1),
    "XNOR2": Fraction(2, 1), "NAND3": Fraction(4, 3), "NOR3": Fraction(4, 3),
    "AND3": Fraction(5, 3),  "OR3": Fraction(5, 3),   "OAI21": Fraction(4, 3),
    "AOI21": Fraction(4, 3), "NAND4": Fraction(5, 3), "NOR4": Fraction(5, 3),
    "AND4": Fraction(2, 1),  "OR4": Fraction(2, 1),   "OAI22": Fraction(5, 3),
    "AOI22": Fraction(5, 3),
}
NG45_DELAY = {
    "INV": 22.048,   "NAND2": 27.886, "NOR2": 40.650,  "AND2": 40.171,
    "OR2": 56.414,   "XOR2": 73.019,  "XNOR2": 57.604, "NAND3": 34.767,
    "NOR3": 61.543,  "AND3": 51.869,  "OR3": 85.840,   "OAI21": 32.651,
    "AOI21": 51.619, "NAND4": 44.487, "NOR4": 91.313,  "AND4": 65.492,
    "OR4": 118.592,  "OAI22": 54.596, "AOI22": 57.255,
}


def eval_gate(name, bits):
    if name == "INV":   return 1 ^ bits[0]
    if name == "NAND2": return 1 ^ (bits[0] & bits[1])
    if name == "AND2":  return bits[0] & bits[1]
    if name == "NOR2":  return 1 ^ (bits[0] | bits[1])
    if name == "OR2":   return bits[0] | bits[1]
    if name == "XOR2":  return bits[0] ^ bits[1]
    if name == "XNOR2": return 1 ^ (bits[0] ^ bits[1])
    if name == "NAND3": return 1 ^ (bits[0] & bits[1] & bits[2])
    if name == "AND3":  return bits[0] & bits[1] & bits[2]
    if name == "NOR3":  return 1 ^ (bits[0] | bits[1] | bits[2])
    if name == "OR3":   return bits[0] | bits[1] | bits[2]
    if name == "OAI21": return 1 ^ ((bits[0] | bits[1]) & bits[2])
    if name == "AOI21": return 1 ^ ((bits[0] & bits[1]) | bits[2])
    if name == "NAND4": return 1 ^ (bits[0] & bits[1] & bits[2] & bits[3])
    if name == "AND4":  return bits[0] & bits[1] & bits[2] & bits[3]
    if name == "NOR4":  return 1 ^ (bits[0] | bits[1] | bits[2] | bits[3])
    if name == "OR4":   return bits[0] | bits[1] | bits[2] | bits[3]
    if name == "OAI22": return 1 ^ ((bits[0] | bits[1]) & (bits[2] | bits[3]))
    if name == "AOI22": return 1 ^ ((bits[0] & bits[1]) | (bits[2] & bits[3]))
    raise ValueError(name)


def gf8_nb_inv_table():
    def mul8(a, b):
        a0, a1, a2 = a & 1, (a >> 1) & 1, (a >> 2) & 1
        b0, b1, b2 = b & 1, (b >> 1) & 1, (b >> 2) & 1
        r0 = (a0 ^ a1) & (b0 ^ b1)
        r1 = (a1 ^ a2) & (b1 ^ b2)
        r2 = (a2 ^ a0) & (b2 ^ b0)
        return (r0 ^ r1 ^ (a0 & b0)) | ((r1 ^ r2 ^ (a1 & b1)) << 1) | ((r2 ^ r0 ^ (a2 & b2)) << 2)
    tbl = [0] * 8
    for x in range(1, 8):
        for y in range(1, 8):
            if mul8(x, y) == 7:
                tbl[x] = y
                break
    return tbl


def gf16_nb_inv_table():
    def mul2(a, b):
        a0, a1 = a & 1, (a >> 1) & 1
        b0, b1 = b & 1, (b >> 1) & 1
        ps = (a0 ^ a1) & (b0 ^ b1)
        return (((a1 & b1) ^ ps) << 1) | ((a0 & b0) ^ ps)
    tbl = [0] * 16
    for x in range(16):
        b, a = x & 3, (x >> 2) & 3
        c = a ^ b
        nu_c2 = (c & 2) | ((c ^ (c >> 1)) & 1)
        d = mul2(a, b) ^ nu_c2
        e = ((d & 1) << 1) | ((d >> 1) & 1)
        tbl[x] = (mul2(e, b) << 2) | mul2(e, a)
    return tbl


def analyze_sbox_fast(n, sbox):
    N = 1 << n
    u_max = 0
    for a in range(1, N):
        cnt = [0] * N
        for x in range(N):
            cnt[sbox[x] ^ sbox[x ^ a]] += 1
        m = max(cnt)
        if m > u_max:
            u_max = m
    w_max = 0
    for b in range(1, N):
        arr = [1 if (bin(b & sbox[x]).count("1") & 1) == 0 else -1 for x in range(N)]
        h = 1
        while h < N:
            for i in range(0, N, h * 2):
                for j in range(i, i + h):
                    u_v, v_v = arr[j], arr[j + h]
                    arr[j] = u_v + v_v
                    arr[j + h] = u_v - v_v
            h *= 2
        for a in range(1, N):
            val = abs(arr[a])
            if val > w_max:
                w_max = val
    nl_val = (N - w_max) // 2

    def mdeg(tt_list):
        a = list(tt_list)
        for i in range(n):
            step = 1 << i
            for j in range(0, N, 2 * step):
                for k in range(step):
                    a[j + step + k] ^= a[j + k]
        return max((bin(u).count("1") for u in range(N) if a[u]), default=0)

    c_degs = [mdeg([(sbox[x] >> bit) & 1 for x in range(N)]) for bit in range(n)]
    comp_degs = [mdeg([(bin(b & sbox[x]).count("1") & 1) for x in range(N)]) for b in range(1, N)]
    return u_max, nl_val, max(c_degs), min(comp_degs)


def boomerang_uniformity(n, sbox):
    N = 1 << n
    inv = [0] * N
    for x, y in enumerate(sbox):
        inv[y] = x
    best = 0
    for a in range(1, N):
        for b in range(1, N):
            cnt = sum(1 for x in range(N) if (inv[sbox[x] ^ b] ^ inv[sbox[x ^ a] ^ b]) == a)
            if cnt > best:
                best = cnt
    return best


def simulate_circuit(n, gates, outputs):
    N = 1 << n
    wire_tt = {f"x_{i}": [(x >> i) & 1 for x in range(N)] for i in range(n)}
    wire_lat = {f"x_{i}": 0.0 for i in range(n)}
    wire_dep = {f"x_{i}": 0 for i in range(n)}
    ng15_area = Fraction(0, 1)
    for gid, op, ins in gates:
        assert len(ins) == FANIN[op]
        wire_tt[gid] = [eval_gate(op, [wire_tt[w][x] for w in ins]) for x in range(N)]
        wire_lat[gid] = max(wire_lat[w] for w in ins) + NG15_DELAY[op]
        wire_dep[gid] = max(wire_dep[w] for w in ins) + 1
        ng15_area += NG15_AREA[op]
    sbox = [sum((1 << j) for j, ow in enumerate(outputs) if wire_tt[ow][x]) for x in range(N)]
    lat_ps = max(wire_lat[ow] for ow in outputs)
    depth = max(wire_dep[ow] for ow in outputs)
    return sbox, ng15_area, lat_ps, depth



def check_table2_circuits():
    print("[Check 1] 29 non-dominated circuits (Table 2 & Supplement IV)")
    ref8 = gf8_nb_inv_table()
    ref16 = gf16_nb_inv_table()
    assert ref8 == [0, 3, 6, 1, 5, 4, 2, 7]
    assert ref16 == [0, 12, 8, 4, 3, 10, 7, 6, 2, 13, 5, 14, 1, 9, 11, 15]

    circuits = [
        # (name, n, gates, outputs, exp_map, exp_ng15_area, exp_ng15_delay, exp_depth, (U, NL, dmax, dmin, beta, FP, OFP))
        ("Opt3_4g", 3, [
            ("t_0", "NOR2", ("x_0", "x_1")),
            ("t_1", "OAI22", ("x_0", "t_0", "x_1", "x_2")),
            ("t_2", "OAI22", ("x_0", "x_2", "x_1", "t_1")),
            ("t_3", "OAI22", ("x_0", "t_1", "x_2", "t_0")),
        ], ["t_3", "t_1", "t_2"], [6, 3, 7, 1, 5, 4, 2, 0], Fraction(25, 4), 10.106, 3, (2, 2, 2, 2, 2, 0, 1)),
        ("Opt3_5g_A", 3, [
            ("t_0", "NAND2", ("x_0", "x_1")),
            ("t_1", "AOI22", ("x_0", "x_2", "x_1", "t_0")),
            ("t_2", "NAND2", ("x_2", "t_0")),
            ("t_3", "OAI21", ("x_1", "t_2", "t_0")),
            ("t_4", "OAI21", ("x_0", "x_1", "t_2")),
        ], ["t_3", "t_4", "t_1"], [6, 4, 0, 5, 7, 3, 2, 1], Fraction(27, 4), 6.892, 3, (2, 2, 2, 2, 2, 0, 0)),
        ("Opt3_5g_T", 3, [
            ("t_0", "NOR2", ("x_0", "x_1")),
            ("t_1", "OAI22", ("x_0", "t_0", "x_1", "x_2")),
            ("t_2", "NAND2", ("x_0", "x_1")),
            ("t_3", "AOI22", ("x_0", "x_2", "x_1", "t_2")),
            ("t_4", "OAI21", ("x_2", "t_0", "t_2")),
        ], ["t_3", "t_1", "t_4"], [3, 7, 6, 5, 1, 0, 2, 4], Fraction(28, 4), 6.330, 2, (2, 2, 2, 2, 2, 0, 0)),
        ("Opt3_6g_A", 3, [
            ("t_0", "INV", ("x_0",)),
            ("t_1", "NAND2", ("x_1", "x_2")),
            ("t_2", "NOR2", ("x_1", "x_2")),
            ("t_3", "OAI21", ("x_2", "t_0", "t_1")),
            ("t_4", "AOI21", ("x_0", "t_1", "t_2")),
            ("t_5", "AOI21", ("x_1", "t_0", "t_2")),
        ], ["t_3", "t_4", "t_5"], [0, 1, 2, 5, 6, 4, 3, 7], Fraction(29, 4), 5.948, 2, (2, 2, 2, 2, 2, 4, 0)),
        ("Opt3_6g_T", 3, [
            ("t_0", "NAND2", ("x_0", "x_1")),
            ("t_1", "OAI21", ("x_0", "x_2", "t_0")),
            ("t_2", "OAI21", ("x_1", "x_2", "x_0")),
            ("t_3", "NAND2", ("x_1", "x_2")),
            ("t_4", "OAI21", ("x_0", "x_1", "t_3")),
            ("t_5", "NAND2", ("t_2", "t_3")),
        ], ["t_1", "t_4", "t_5"], [3, 0, 1, 5, 2, 4, 6, 7], Fraction(30, 4), 4.861, 2, (2, 2, 2, 2, 2, 2, 0)),
        ("Inv3_8g_A", 3, [
            ("t_0", "INV", ("x_0",)),
            ("t_1", "NAND2", ("x_1", "t_0")),
            ("t_2", "NOR2", ("x_2", "t_0")),
            ("t_3", "NAND2", ("x_2", "t_1")),
            ("t_4", "OAI21", ("x_2", "t_1", "t_3")),
            ("t_5", "NOR2", ("x_1", "t_2")),
            ("t_6", "AOI21", ("x_1", "t_2", "t_5")),
            ("t_7", "OAI22", ("x_0", "t_3", "t_0", "t_5")),
        ], ["t_7", "t_6", "t_4"], ref8, Fraction(38, 4), 10.464, 4, (2, 2, 2, 2, 2, 2, 0)),
        ("Inv3_8g_M_1", 3, [
            ("t_0", "INV", ("x_1",)),
            ("t_1", "NOR2", ("x_0", "t_0")),
            ("t_2", "NOR2", ("x_2", "t_1")),
            ("t_3", "AOI21", ("x_2", "t_1", "t_2")),
            ("t_4", "NAND2", ("x_2", "t_0")),
            ("t_5", "OAI21", ("x_0", "x_1", "t_4")),
            ("t_6", "AOI21", ("x_1", "t_2", "t_5")),
            ("t_7", "OAI22", ("x_0", "t_4", "t_1", "t_5")),
        ], ["t_7", "t_6", "t_3"], ref8, Fraction(40, 4), 10.217, 4, (2, 2, 2, 2, 2, 2, 0)),
        ("Inv3_8g_M_2", 3, [
            ("t_0", "INV", ("x_0",)),
            ("t_1", "NOR2", ("x_2", "t_0")),
            ("t_2", "XOR2", ("x_1", "t_1")),
            ("t_3", "NAND2", ("x_1", "t_0")),
            ("t_4", "NOR2", ("x_1", "t_0")),
            ("t_5", "NAND2", ("x_2", "t_3")),
            ("t_6", "OAI21", ("x_2", "t_3", "t_5")),
            ("t_7", "OAI22", ("x_2", "t_0", "t_4", "t_5")),
        ], ["t_7", "t_2", "t_6"], ref8, Fraction(41, 4), 9.418, 4, (2, 2, 2, 2, 2, 2, 0)),
        ("Inv3_9g_M_1", 3, [
            ("t_0", "NAND2", ("x_1", "x_2")),
            ("t_1", "NAND2", ("x_2", "t_0")),
            ("t_2", "NOR2", ("x_0", "t_0")),
            ("t_3", "NAND2", ("x_0", "t_1")),
            ("t_4", "OAI21", ("x_0", "t_1", "t_3")),
            ("t_5", "NAND2", ("x_0", "t_0")),
            ("t_6", "NAND2", ("x_1", "t_5")),
            ("t_7", "OAI21", ("x_1", "t_3", "t_6")),
            ("t_8", "OAI21", ("t_2", "t_6", "t_1")),
        ], ["t_4", "t_7", "t_8"], ref8, Fraction(42, 4), 8.923, 4, (2, 2, 2, 2, 2, 2, 0)),
        ("Inv3_9g_M_2", 3, [
            ("t_0", "INV", ("x_0",)),
            ("t_1", "NAND2", ("x_1", "t_0")),
            ("t_2", "NAND2", ("x_2", "t_1")),
            ("t_3", "OAI21", ("x_2", "t_1", "t_2")),
            ("t_4", "NOR2", ("x_1", "x_2")),
            ("t_5", "OAI21", ("x_1", "t_4", "x_0")),
            ("t_6", "NOR2", ("x_2", "t_4")),
            ("t_7", "OAI21", ("t_5", "t_6", "t_1")),
            ("t_8", "OAI21", ("x_0", "t_2", "t_5")),
        ], ["t_8", "t_7", "t_3"], ref8, Fraction(43, 4), 8.472, 4, (2, 2, 2, 2, 2, 2, 0)),
        ("Inv3_9g_M_3", 3, [
            ("t_0", "INV", ("x_1",)),
            ("t_1", "INV", ("x_0",)),
            ("t_2", "OAI21", ("x_2", "t_1", "x_1")),
            ("t_3", "OAI21", ("x_0", "t_0", "x_2")),
            ("t_4", "OAI21", ("x_2", "t_2", "t_3")),
            ("t_5", "INV", ("x_2",)),
            ("t_6", "OAI21", ("x_1", "t_5", "x_0")),
            ("t_7", "OAI21", ("x_1", "t_6", "t_2")),
            ("t_8", "OAI21", ("x_0", "t_3", "t_6")),
        ], ["t_8", "t_7", "t_4"], ref8, Fraction(45, 4), 7.240, 3, (2, 2, 2, 2, 2, 2, 0)),
        ("Inv3_9g_T", 3, [
            ("t_0", "NAND2", ("x_0", "x_1")),
            ("t_1", "NAND2", ("x_0", "x_2")),
            ("t_2", "NAND2", ("x_1", "x_2")),
            ("t_3", "NAND3", ("x_1", "t_0", "t_2")),
            ("t_4", "NAND3", ("x_2", "t_1", "t_2")),
            ("t_5", "NAND3", ("x_0", "t_0", "t_1")),
            ("t_6", "NAND3", ("t_2", "t_3", "t_5")),
            ("t_7", "NAND3", ("t_0", "t_4", "t_5")),
            ("t_8", "NAND3", ("t_1", "t_3", "t_4")),
        ], ["t_7", "t_6", "t_8"], ref8, Fraction(48, 4), 6.753, 3, (2, 2, 2, 2, 2, 2, 0)),
        ("Opt4_6g_A", 4, [
            ("t_0", "NAND2", ("x_0", "x_1")),
            ("t_1", "AOI22", ("x_0", "t_0", "x_1", "x_3")),
            ("t_2", "OAI22", ("x_0", "x_3", "x_1", "t_1")),
            ("t_3", "OAI22", ("x_1", "x_3", "x_2", "t_2")),
            ("t_4", "AOI22", ("x_0", "x_1", "x_2", "t_2")),
            ("t_5", "AOI22", ("x_2", "t_0", "t_2", "t_3")),
        ], ["t_1", "t_5", "t_3", "t_4"], [13, 12, 11, 7, 5, 4, 1, 3, 15, 10, 14, 6, 9, 0, 8, 2], Fraction(39, 4), 17.723, 5, (4, 4, 3, 2, 16, 0, 0)),
        ("Opt4_7g_a", 4, [
            ("t_0", "NOR2", ("x_0", "x_1")),
            ("t_1", "AOI21", ("x_1", "x_3", "t_0")),
            ("t_2", "AOI21", ("x_1", "x_2", "x_3")),
            ("t_3", "OAI22", ("x_0", "t_0", "x_1", "x_2")),
            ("t_4", "NOR2", ("t_0", "t_2")),
            ("t_5", "OAI21", ("x_3", "t_2", "x_2")),
            ("t_6", "OAI22", ("x_0", "x_3", "t_0", "t_5")),
        ], ["t_3", "t_6", "t_1", "t_4"], [3, 5, 7, 4, 2, 6, 15, 12, 1, 13, 9, 8, 0, 14, 11, 10], Fraction(40, 4), 10.000, 3, (4, 4, 3, 2, 16, 0, 0)),
        ("Opt4_7g_m", 4, [
            ("t_0", "NAND2", ("x_0", "x_1")),
            ("t_1", "AOI22", ("x_0", "t_0", "x_1", "x_2")),
            ("t_2", "OAI21", ("x_1", "x_3", "t_0")),
            ("t_3", "OAI21", ("x_1", "t_2", "t_0")),
            ("t_4", "NOR2", ("x_0", "x_3")),
            ("t_5", "OAI22", ("x_1", "x_2", "t_2", "t_4")),
            ("t_6", "OAI22", ("x_2", "t_2", "x_3", "t_4")),
        ], ["t_1", "t_3", "t_5", "t_6"], [5, 12, 9, 11, 1, 8, 0, 10, 15, 14, 13, 3, 7, 6, 4, 2], Fraction(41, 4), 8.637, 3, (4, 4, 3, 2, 16, 0, 0)),
        ("Opt4_8g_a", 4, [
            ("t_0", "NAND2", ("x_0", "x_1")),
            ("t_1", "NOR2", ("x_1", "x_3")),
            ("t_2", "OAI21", ("x_1", "t_1", "t_0")),
            ("t_3", "OAI22", ("x_0", "t_1", "x_2", "t_0")),
            ("t_4", "NAND2", ("x_2", "t_0")),
            ("t_5", "INV", ("x_0",)),
            ("t_6", "OAI22", ("x_3", "t_5", "t_1", "t_4")),
            ("t_7", "OAI22", ("x_1", "x_2", "x_3", "t_1")),
        ], ["t_3", "t_2", "t_6", "t_7"], [8, 12, 9, 15, 0, 4, 13, 14, 11, 10, 1, 3, 7, 6, 5, 2], Fraction(42, 4), 7.838, 3, (4, 4, 3, 2, 16, 0, 0)),
        ("Opt4_8g_m_1", 4, [
            ("t_0", "INV", ("x_0",)),
            ("t_1", "OAI22", ("x_0", "x_3", "x_2", "t_0")),
            ("t_2", "NAND2", ("x_2", "t_0")),
            ("t_3", "OAI21", ("x_3", "t_0", "x_1")),
            ("t_4", "AOI21", ("x_0", "x_1", "x_3")),
            ("t_5", "NAND2", ("t_2", "t_3")),
            ("t_6", "AOI22", ("x_1", "x_2", "t_2", "t_4")),
            ("t_7", "OAI21", ("x_1", "t_0", "t_2")),
        ], ["t_1", "t_5", "t_6", "t_7"], [1, 9, 3, 5, 15, 8, 11, 0, 4, 13, 6, 7, 14, 12, 10, 2], Fraction(43, 4), 7.681, 3, (4, 4, 3, 2, 16, 0, 0)),
        ("Opt4_8g_m_2", 4, [
            ("t_0", "NAND2", ("x_0", "x_1")),
            ("t_1", "OAI21", ("x_0", "x_2", "x_3")),
            ("t_2", "NAND2", ("x_1", "x_2")),
            ("t_3", "OAI21", ("x_1", "x_2", "t_0")),
            ("t_4", "AOI22", ("x_0", "t_0", "x_3", "t_2")),
            ("t_5", "NAND2", ("t_1", "t_2")),
            ("t_6", "AOI21", ("x_0", "x_2", "x_1")),
            ("t_7", "OAI22", ("x_0", "x_2", "t_1", "t_6")),
        ], ["t_4", "t_5", "t_7", "t_3"], [13, 8, 5, 9, 1, 0, 3, 11, 12, 10, 4, 14, 2, 6, 7, 15], Fraction(44, 4), 7.170, 2, (4, 4, 3, 2, 10, 1, 0)),
        ("Opt4_9g_a", 4, [
            ("t_0", "INV", ("x_0",)),
            ("t_1", "NAND2", ("x_3", "t_0")),
            ("t_2", "NAND2", ("x_1", "x_3")),
            ("t_3", "NAND2", ("x_2", "t_2")),
            ("t_4", "OAI21", ("x_1", "t_0", "t_2")),
            ("t_5", "NOR2", ("x_0", "x_1")),
            ("t_6", "OAI22", ("x_2", "t_2", "x_3", "t_5")),
            ("t_7", "OAI22", ("x_0", "t_5", "x_1", "x_2")),
            ("t_8", "OAI21", ("t_3", "t_5", "t_1")),
        ], ["t_4", "t_6", "t_7", "t_8"], [4, 7, 6, 2, 0, 11, 14, 10, 12, 5, 15, 3, 8, 9, 13, 1], Fraction(45, 4), 6.892, 3, (4, 4, 3, 2, 16, 0, 0)),
        ("Opt4_9g_m_1", 4, [
            ("t_0", "NOR2", ("x_0", "x_1")),
            ("t_1", "NAND2", ("x_0", "x_1")),
            ("t_2", "INV", ("x_1",)),
            ("t_3", "AOI21", ("x_1", "x_3", "t_0")),
            ("t_4", "AOI22", ("x_2", "t_1", "x_3", "t_2")),
            ("t_5", "OAI21", ("x_1", "x_3", "x_2")),
            ("t_6", "OAI22", ("x_0", "x_3", "t_0", "t_5")),
            ("t_7", "OAI21", ("x_0", "x_3", "x_2")),
            ("t_8", "NAND2", ("t_1", "t_7")),
        ], ["t_3", "t_6", "t_4", "t_8"], [6, 5, 7, 13, 2, 9, 3, 15, 0, 1, 4, 12, 8, 11, 10, 14], Fraction(47, 4), 6.606, 2, (4, 4, 3, 2, 10, 0, 0)),
        ("Opt4_9g_m_2", 4, [
            ("t_0", "NAND2", ("x_0", "x_1")),
            ("t_1", "OR2", ("x_0", "x_3")),
            ("t_2", "NAND2", ("x_1", "x_3")),
            ("t_3", "AOI22", ("x_0", "t_0", "x_2", "t_2")),
            ("t_4", "OAI21", ("x_1", "x_3", "t_0")),
            ("t_5", "OAI21", ("x_0", "x_3", "x_2")),
            ("t_6", "NAND2", ("t_2", "t_5")),
            ("t_7", "AOI21", ("x_0", "x_3", "x_1")),
            ("t_8", "OAI21", ("t_5", "t_7", "t_1")),
        ], ["t_3", "t_6", "t_4", "t_8"], [13, 4, 9, 5, 12, 6, 8, 14, 1, 0, 3, 7, 2, 10, 11, 15], Fraction(49, 4), 6.474, 2, (4, 4, 3, 2, 10, 1, 0)),
        ("Opt4_9g_t", 4, [
            ("t_0", "NAND2", ("x_0", "x_1")),
            ("t_1", "NOR2", ("x_2", "x_3")),
            ("t_2", "OAI22", ("x_1", "t_1", "x_3", "t_0")),
            ("t_3", "AND2", ("x_1", "x_3")),
            ("t_4", "OAI22", ("x_0", "x_2", "x_3", "t_1")),
            ("t_5", "NAND3", ("x_0", "x_1", "x_2")),
            ("t_6", "OAI21", ("x_2", "t_3", "t_5")),
            ("t_7", "AOI21", ("x_0", "x_2", "x_1")),
            ("t_8", "OAI21", ("t_3", "t_7", "t_0")),
        ], ["t_2", "t_8", "t_6", "t_4"], [12, 4, 14, 7, 9, 11, 10, 15, 13, 5, 8, 2, 1, 3, 0, 6], Fraction(52, 4), 6.410, 2, (4, 4, 3, 2, 16, 0, 0)),
        ("Inv4_10g_a", 4, [
            ("t_0", "INV", ("x_3",)),
            ("t_1", "OAI22", ("x_1", "t_0", "x_2", "x_3")),
            ("t_2", "AOI21", ("x_0", "t_1", "x_2")),
            ("t_3", "OAI22", ("x_0", "t_1", "t_0", "t_2")),
            ("t_4", "OAI22", ("t_0", "t_3", "t_1", "t_2")),
            ("t_5", "OAI21", ("x_0", "t_0", "x_1")),
            ("t_6", "AOI22", ("x_2", "t_5", "t_1", "t_2")),
            ("t_7", "OAI21", ("x_3", "t_5", "x_0")),
            ("t_8", "INV", ("x_1",)),
            ("t_9", "OAI21", ("t_6", "t_8", "t_7")),
        ], ["t_3", "t_4", "t_6", "t_9"], ref16, Fraction(58, 4), 16.302, 5, (4, 4, 3, 3, 6, 2, 2)),
        ("Inv4_10g_m_1", 4, [
            ("t_0", "INV", ("x_1",)),
            ("t_1", "OAI21", ("x_2", "t_0", "x_3")),
            ("t_2", "OAI22", ("x_1", "t_1", "x_2", "x_3")),
            ("t_3", "NOR2", ("x_0", "x_2")),
            ("t_4", "OAI22", ("x_0", "t_1", "x_1", "t_3")),
            ("t_5", "AOI22", ("x_0", "t_1", "t_2", "t_3")),
            ("t_6", "OAI21", ("x_3", "t_4", "x_0")),
            ("t_7", "OAI22", ("x_2", "t_3", "t_2", "t_4")),
            ("t_8", "OAI21", ("t_0", "t_7", "t_6")),
            ("t_9", "OAI22", ("t_1", "t_5", "t_2", "t_3")),
        ], ["t_5", "t_9", "t_7", "t_8"], ref16, Fraction(60, 4), 16.032, 5, (4, 4, 3, 3, 6, 2, 2)),
        ("Inv4_10g_m_2", 4, [
            ("t_0", "NAND2", ("x_1", "x_3")),
            ("t_1", "OAI21", ("x_2", "t_0", "x_3")),
            ("t_2", "AOI21", ("x_2", "t_0", "x_0")),
            ("t_3", "AOI22", ("x_2", "t_1", "x_3", "t_2")),
            ("t_4", "AOI22", ("x_0", "t_1", "t_0", "t_2")),
            ("t_5", "AOI22", ("t_0", "t_3", "t_1", "t_2")),
            ("t_6", "INV", ("x_1",)),
            ("t_7", "OAI22", ("x_0", "x_1", "x_3", "t_6")),
            ("t_8", "OAI22", ("x_2", "t_7", "t_2", "t_6")),
            ("t_9", "OAI22", ("t_2", "t_7", "t_6", "t_8")),
        ], ["t_4", "t_5", "t_8", "t_9"], ref16, Fraction(61, 4), 13.565, 4, (4, 4, 3, 3, 6, 2, 2)),
        ("Inv4_10g_t", 4, [
            ("t_0", "OAI22", ("x_0", "x_2", "x_1", "x_3")),
            ("t_1", "OAI22", ("x_0", "x_1", "x_3", "t_0")),
            ("t_2", "AOI21", ("x_3", "t_0", "t_1")),
            ("t_3", "AOI21", ("x_1", "x_3", "x_2")),
            ("t_4", "OAI22", ("x_2", "t_3", "x_3", "t_0")),
            ("t_5", "OAI22", ("x_0", "t_3", "t_0", "t_4")),
            ("t_6", "OAI22", ("x_0", "t_4", "x_1", "t_3")),
            ("t_7", "INV", ("t_6",)),
            ("t_8", "OAI22", ("x_1", "t_0", "x_2", "x_3")),
            ("t_9", "AOI21", ("t_0", "t_4", "t_8")),
        ], ["t_5", "t_9", "t_7", "t_2"], ref16, Fraction(63, 4), 12.908, 4, (4, 4, 3, 3, 6, 2, 2)),
        ("Inv4_11g_m", 4, [
            ("t_0", "OAI22", ("x_0", "x_2", "x_1", "x_3")),
            ("t_1", "OAI22", ("x_0", "x_1", "x_3", "t_0")),
            ("t_2", "AOI21", ("x_3", "t_0", "t_1")),
            ("t_3", "OAI22", ("x_1", "t_0", "x_2", "x_3")),
            ("t_4", "AOI21", ("x_1", "t_0", "t_3")),
            ("t_5", "INV", ("x_3",)),
            ("t_6", "OAI21", ("x_0", "t_5", "x_1")),
            ("t_7", "OAI21", ("x_0", "x_1", "t_6")),
            ("t_8", "OAI22", ("x_2", "t_7", "t_0", "t_6")),
            ("t_9", "INV", ("x_2",)),
            ("t_10", "AOI22", ("x_0", "t_5", "t_7", "t_9")),
        ], ["t_10", "t_4", "t_8", "t_2"], ref16, Fraction(65, 4), 11.310, 4, (4, 4, 3, 3, 6, 2, 2)),
        ("Inv4_12g_m", 4, [
            ("t_0", "NAND2", ("x_1", "x_3")),
            ("t_1", "OAI21", ("x_0", "t_0", "x_1")),
            ("t_2", "OAI21", ("x_2", "t_0", "x_3")),
            ("t_3", "NOR2", ("x_0", "x_2")),
            ("t_4", "AOI22", ("x_0", "t_2", "t_0", "t_3")),
            ("t_5", "AOI22", ("x_2", "t_1", "t_0", "t_3")),
            ("t_6", "XOR2", ("t_0", "t_3")),
            ("t_7", "NAND2", ("x_2", "t_2")),
            ("t_8", "NOR2", ("x_0", "x_1")),
            ("t_9", "INV", ("x_3",)),
            ("t_10", "OAI21", ("t_6", "t_9", "t_7")),
            ("t_11", "AOI21", ("x_1", "t_6", "t_8")),
        ], ["t_4", "t_10", "t_5", "t_11"], ref16, Fraction(66, 4), 11.216, 4, (4, 4, 3, 3, 6, 2, 2)),
        ("Inv4_12g_t", 4, [
            ("t_0", "NOR2", ("x_0", "x_2")),
            ("t_1", "INV", ("x_3",)),
            ("t_2", "INV", ("x_1",)),
            ("t_3", "INV", ("t_0",)),
            ("t_4", "OAI22", ("x_1", "t_1", "x_2", "x_3")),
            ("t_5", "OAI21", ("x_2", "t_2", "x_3")),
            ("t_6", "OAI22", ("x_0", "t_4", "t_0", "t_5")),
            ("t_7", "OAI22", ("x_0", "x_1", "x_3", "t_2")),
            ("t_8", "OAI21", ("x_0", "t_1", "x_1")),
            ("t_9", "OAI22", ("t_0", "t_7", "t_3", "t_8")),
            ("t_10", "OAI22", ("t_0", "t_4", "t_3", "t_5")),
            ("t_11", "OAI22", ("x_2", "t_7", "t_0", "t_8")),
        ], ["t_6", "t_10", "t_11", "t_9"], ref16, Fraction(67, 4), 9.132, 3, (4, 4, 3, 3, 6, 2, 2)),
    ]

    assert len(circuits) == 29
    for name, n, gates, outs, exp_map, exp_a15, exp_lat, exp_dep, exp_m in circuits:
        sb, a15, lat, dep = simulate_circuit(n, gates, outs)
        assert sb == exp_map, f"{name} mapping table mismatch"
        u, nl, dmax, dmin = analyze_sbox_fast(n, sb)
        beta = boomerang_uniformity(n, sb)
        fp = sum(1 for x in range(1 << n) if sb[x] == x)
        ofp = sum(1 for x in range(1 << n) if sb[x] == (x ^ ((1 << n) - 1)))
        assert (u, nl, dmax, dmin, beta, fp, ofp) == exp_m, f"{name} metrics mismatch"
        assert a15 == exp_a15 and abs(lat - exp_lat) < 1e-9 and dep == exp_dep
        print(f"  {name:12s} ({len(gates):2d}g): NG15={float(a15):5.2f} GE / {lat:6.3f} ps (D={dep}), beta={beta:2d}, FP/OFP={fp}/{ofp} [PASS]")
    return circuits


def check_table1_results(t2_circuits):
    print("\n[Check 2] 15 additional Table 1 circuits (all 32 Table 1 area/delay values)")
    ref8 = gf8_nb_inv_table()
    ref16 = gf16_nb_inv_table()

    results = [
        ("Opt3_7g_A", 3, [
            ("t_0", "NOR2", ("x_0", "x_1")),
            ("t_1", "AOI21", ("x_1", "x_2", "t_0")),
            ("t_2", "NAND2", ("x_0", "x_1")),
            ("t_3", "OAI21", ("x_0", "x_2", "t_2")),
            ("t_4", "INV", ("t_0",)),
            ("t_5", "NAND2", ("x_2", "t_4")),
            ("t_6", "NAND2", ("t_2", "t_5")),
        ], ["t_3", "t_1", "t_6"], [1, 2, 3, 7, 0, 6, 4, 5], Fraction(31, 4), 8.196, 4, (2, 2, 2, 2, 2, 0, 0)),
        ("Opt3_7g_T", 3, [
            ("t_0", "NAND2", ("x_0", "x_1")),
            ("t_1", "NAND2", ("x_0", "x_2")),
            ("t_2", "OAI21", ("x_0", "x_2", "t_0")),
            ("t_3", "NAND2", ("x_1", "x_2")),
            ("t_4", "NAND3", ("t_0", "t_1", "t_3")),
            ("t_5", "NAND2", ("x_0", "x_2")),
            ("t_6", "OAI21", ("x_1", "x_2", "t_5")),
        ], ["t_2", "t_4", "t_6"], [5, 4, 1, 3, 0, 6, 2, 7], Fraction(34, 4), 4.861, 2, (2, 2, 2, 2, 2, 2, 0)),
        ("Inv3_7g_A", 3, [
            ("t_0", "INV", ("x_0",)),
            ("t_1", "OAI21", ("x_2", "t_0", "x_1")),
            ("t_2", "OAI21", ("x_0", "t_1", "x_2")),
            ("t_3", "OAI21", ("x_2", "t_1", "t_2")),
            ("t_4", "OAI21", ("x_1", "t_2", "x_0")),
            ("t_5", "OAI21", ("x_1", "t_4", "t_1")),
            ("t_6", "OAI21", ("x_0", "t_2", "t_4")),
        ], ["t_6", "t_5", "t_3"], ref8, Fraction(39, 4), 12.900, 5, (2, 2, 2, 2, 2, 2, 0)),
        ("Inv3_7g_T", 3, [
            ("t_0", "OAI21", ("x_0", "x_2", "x_1")),
            ("t_1", "AOI21", ("x_0", "t_0", "x_2")),
            ("t_2", "OAI21", ("x_1", "x_2", "t_0")),
            ("t_3", "AOI22", ("x_2", "t_0", "t_1", "t_2")),
            ("t_4", "XOR2", ("x_0", "x_1")),
            ("t_5", "OAI21", ("t_1", "t_4", "t_2")),
            ("t_6", "AOI22", ("x_2", "t_4", "t_0", "t_1")),
        ], ["t_6", "t_3", "t_5"], ref8, Fraction(47, 4), 10.294, 3, (2, 2, 2, 2, 2, 2, 0)),
        ("Inv3_8g_T", 3, [
            ("t_0", "OAI21", ("x_0", "x_2", "x_1")),
            ("t_1", "OAI21", ("x_2", "t_0", "x_1")),
            ("t_2", "OAI21", ("x_0", "t_0", "x_2")),
            ("t_3", "NAND2", ("x_0", "x_2")),
            ("t_4", "OAI21", ("x_1", "t_3", "x_0")),
            ("t_5", "OAI21", ("x_2", "t_1", "t_2")),
            ("t_6", "OAI21", ("x_1", "t_4", "t_1")),
            ("t_7", "OAI21", ("x_0", "t_2", "t_4")),
        ], ["t_7", "t_6", "t_5"], ref8, Fraction(46, 4), 8.490, 3, (2, 2, 2, 2, 2, 2, 0)),
        ("Inv3_9g_A", 3, [
            ("t_0", "INV", ("x_1",)),
            ("t_1", "INV", ("x_1",)),
            ("t_2", "NAND2", ("x_2", "t_0")),
            ("t_3", "NAND2", ("x_0", "t_2")),
            ("t_4", "OAI21", ("x_0", "t_2", "t_3")),
            ("t_5", "NOR2", ("x_0", "t_0")),
            ("t_6", "NOR2", ("x_2", "t_5")),
            ("t_7", "AOI21", ("x_2", "t_5", "t_6")),
            ("t_8", "OAI22", ("x_1", "t_3", "t_1", "t_6")),
        ], ["t_4", "t_8", "t_7"], ref8, Fraction(41, 4), 10.464, 4, (2, 2, 2, 2, 2, 2, 0)),
        ("Inv3_10g_a", 3, [
            ("t_0", "INV", ("x_0",)),
            ("t_1", "NAND2", ("x_1", "t_0")),
            ("t_2", "NOR2", ("x_2", "t_0")),
            ("t_3", "NAND2", ("x_2", "t_1")),
            ("t_4", "NAND2", ("x_1", "t_2")),
            ("t_5", "OAI21", ("x_2", "t_1", "t_3")),
            ("t_6", "NOR2", ("x_1", "t_2")),
            ("t_7", "INV", ("t_4",)),
            ("t_8", "NOR2", ("t_6", "t_7")),
            ("t_9", "OAI22", ("x_0", "t_3", "t_0", "t_6")),
        ], ["t_9", "t_8", "t_5"], ref8, Fraction(43, 4), 10.464, 5, (2, 2, 2, 2, 2, 2, 0)),
        ("Inv3_10g_T", 3, [
            ("t_0", "NAND2", ("x_0", "x_1")),
            ("t_1", "NAND2", ("x_0", "x_2")),
            ("t_2", "NAND2", ("x_1", "x_2")),
            ("t_3", "NAND3", ("x_2", "t_1", "t_2")),
            ("t_4", "NAND3", ("x_0", "t_0", "t_1")),
            ("t_5", "NAND3", ("x_1", "t_0", "t_2")),
            ("t_6", "NAND3", ("t_0", "t_3", "t_4")),
            ("t_7", "NAND3", ("t_1", "t_3", "t_5")),
            ("t_8", "NAND3", ("x_0", "t_0", "t_1")),
            ("t_9", "NAND3", ("t_2", "t_5", "t_8")),
        ], ["t_6", "t_9", "t_7"], ref8, Fraction(54, 4), 6.753, 3, (2, 2, 2, 2, 2, 2, 0)),
        ("Opt4_6g_T", 4, [
            ("t_0", "OAI21", ("x_2", "x_0", "x_1")),
            ("t_1", "AOI21", ("x_2", "x_0", "x_3")),
            ("t_2", "AOI22", ("x_1", "x_3", "x_2", "t_0")),
            ("t_3", "XNOR2", ("t_0", "t_1")),
            ("t_4", "OAI22", ("x_1", "x_2", "x_0", "t_2")),
            ("t_5", "AOI22", ("x_3", "x_2", "x_0", "t_2")),
        ], ["t_3", "t_4", "t_5", "t_2"], [15, 11, 13, 8, 7, 4, 12, 9, 14, 10, 6, 5, 2, 0, 3, 1], Fraction(42, 4), 10.970, 3, (4, 4, 3, 2, 16, 0, 2)),
        ("Opt4_7g_T", 4, [
            ("t_0", "NOR2", ("x_0", "x_1")),
            ("t_1", "AND2", ("x_0", "x_3")),
            ("t_2", "AOI21", ("x_0", "x_2", "t_0")),
            ("t_3", "OAI22", ("x_0", "x_3", "x_1", "t_0")),
            ("t_4", "AOI22", ("x_0", "x_2", "x_1", "x_3")),
            ("t_5", "OAI22", ("x_0", "x_1", "x_2", "t_1")),
            ("t_6", "OAI22", ("x_1", "x_2", "t_1", "t_4")),
        ], ["t_6", "t_2", "t_5", "t_3"], [13, 15, 14, 6, 12, 9, 10, 1, 5, 11, 7, 2, 4, 8, 3, 0], Fraction(44, 4), 7.846, 2, (4, 4, 3, 2, 16, 0, 1)),
        ("Opt4_8g_t", 4, [
            ("t_0", "INV", ("x_0",)),
            ("t_1", "OAI21", ("x_0", "x_3", "x_1")),
            ("t_2", "AOI22", ("x_0", "x_3", "x_2", "t_1")),
            ("t_3", "NOR2", ("x_0", "x_3")),
            ("t_4", "OAI22", ("x_1", "x_3", "t_0", "t_1")),
            ("t_5", "OAI21", ("x_0", "x_2", "x_3")),
            ("t_6", "AOI22", ("x_0", "x_2", "x_1", "t_5")),
            ("t_7", "OAI22", ("x_2", "t_3", "t_0", "t_5")),
        ], ["t_2", "t_4", "t_6", "t_7"], [7, 15, 1, 11, 6, 2, 0, 3, 13, 12, 9, 14, 4, 8, 5, 10], Fraction(47, 4), 6.900, 2, (4, 4, 3, 2, 16, 0, 0)),
        ("Inv4_9g_a", 4, [
            ("t_0", "INV", ("x_3",)),
            ("t_1", "AOI22", ("x_1", "x_3", "x_2", "t_0")),
            ("t_2", "AOI21", ("x_0", "t_1", "x_2")),
            ("t_3", "OAI22", ("x_0", "t_1", "t_0", "t_2")),
            ("t_4", "OAI22", ("t_0", "t_3", "t_1", "t_2")),
            ("t_5", "OAI21", ("x_0", "t_0", "x_1")),
            ("t_6", "AOI22", ("x_2", "t_5", "t_1", "t_2")),
            ("t_7", "OAI22", ("x_0", "t_6", "t_0", "t_5")),
            ("t_8", "XNOR2", ("x_1", "t_7")),
        ], ["t_3", "t_4", "t_6", "t_8"], ref16, Fraction(59, 4), 23.678, 6, (4, 4, 3, 3, 6, 2, 2)),
        ("Inv4_11g_a", 4, [
            ("t_0", "INV", ("x_3",)),
            ("t_1", "AOI22", ("x_1", "x_3", "x_2", "t_0")),
            ("t_2", "AOI21", ("x_0", "t_1", "x_2")),
            ("t_3", "OAI22", ("x_0", "t_1", "t_0", "t_2")),
            ("t_4", "OAI22", ("t_0", "t_3", "t_1", "t_2")),
            ("t_5", "OAI21", ("x_0", "t_0", "x_1")),
            ("t_6", "AOI22", ("x_2", "t_5", "t_1", "t_2")),
            ("t_7", "NOR2", ("x_3", "t_5")),
            ("t_8", "INV", ("x_1",)),
            ("t_9", "INV", ("x_0",)),
            ("t_10", "OAI22", ("t_6", "t_8", "t_7", "t_9")),
        ], ["t_3", "t_4", "t_6", "t_10"], ref16, Fraction(60, 4), 16.890, 5, (4, 4, 3, 3, 6, 2, 2)),
        ("Inv4_11g_t", 4, [
            ("t_0", "AOI21", ("x_1", "x_2", "x_0")),
            ("t_1", "NAND2", ("x_1", "x_3")),
            ("t_2", "OAI21", ("x_0", "t_1", "x_1")),
            ("t_3", "AOI22", ("x_2", "t_2", "t_0", "t_1")),
            ("t_4", "NAND2", ("x_1", "t_1")),
            ("t_5", "XOR2", ("t_0", "t_4")),
            ("t_6", "AOI21", ("x_0", "x_3", "x_2")),
            ("t_7", "NAND2", ("x_3", "t_1")),
            ("t_8", "OAI21", ("x_2", "t_1", "x_3")),
            ("t_9", "XOR2", ("t_6", "t_7")),
            ("t_10", "AOI22", ("x_0", "t_8", "t_1", "t_6")),
        ], ["t_10", "t_9", "t_3", "t_5"], ref16, Fraction(68, 4), 9.330, 3, (4, 4, 3, 3, 6, 2, 2)),
        ("Inv4_12g_a", 4, [
            ("t_0", "OAI22", ("x_0", "x_2", "x_1", "x_3")),
            ("t_1", "OAI22", ("x_1", "t_0", "x_2", "x_3")),
            ("t_2", "AOI21", ("x_1", "t_0", "t_1")),
            ("t_3", "OAI22", ("x_3", "t_0", "t_1", "t_2")),
            ("t_4", "INV", ("x_2",)),
            ("t_5", "NOR2", ("x_0", "t_4")),
            ("t_6", "OAI22", ("x_0", "t_3", "x_1", "t_4")),
            ("t_7", "NOR2", ("x_0", "x_1")),
            ("t_8", "INV", ("t_6",)),
            ("t_9", "NOR2", ("x_3", "t_5")),
            ("t_10", "AOI21", ("t_2", "t_4", "t_9")),
            ("t_11", "NOR2", ("t_3", "t_7")),
        ], ["t_10", "t_2", "t_8", "t_11"], ref16, Fraction(62, 4), 20.078, 6, (4, 4, 3, 3, 6, 2, 2)),
    ]

    assert len(results) == 15
    for name, n, gates, outs, exp_map, exp_a15, exp_lat, exp_dep, exp_m in results:
        sb, a15, lat, dep = simulate_circuit(n, gates, outs)
        assert sb == exp_map, f"{name} mapping table mismatch"
        u, nl, dmax, dmin = analyze_sbox_fast(n, sb)
        beta = boomerang_uniformity(n, sb)
        fp = sum(1 for x in range(1 << n) if sb[x] == x)
        ofp = sum(1 for x in range(1 << n) if sb[x] == (x ^ ((1 << n) - 1)))
        assert (u, nl, dmax, dmin, beta, fp, ofp) == exp_m, f"{name} metrics mismatch"
        assert a15 == exp_a15 and abs(lat - exp_lat) < 1e-9 and dep == exp_dep
        print(f"  {name:12s} ({len(gates):2d}g): NG15={float(a15):5.2f} GE / {lat:6.3f} ps (D={dep}), beta={beta:2d}, FP/OFP={fp}/{ofp} [PASS]")

    # Verify all 32 Table 1 entries (16 area + 16 delay) are covered by Check 1 + Check 2
    all_c = list(t2_circuits) + results
    table1_expected = {
        ("Opt3", 4): (Fraction(25, 4), 10.106), ("Opt3", 5): (Fraction(27, 4), 6.330),
        ("Opt3", 6): (Fraction(29, 4), 4.861),  ("Opt3", 7): (Fraction(31, 4), 4.861),
        ("Inv3", 7): (Fraction(39, 4), 10.294), ("Inv3", 8): (Fraction(38, 4), 8.490),
        ("Inv3", 9): (Fraction(41, 4), 6.753),  ("Inv3", 10): (Fraction(43, 4), 6.753),
        ("Opt4", 6): (Fraction(39, 4), 10.970), ("Opt4", 7): (Fraction(40, 4), 7.846),
        ("Opt4", 8): (Fraction(42, 4), 6.900),  ("Opt4", 9): (Fraction(45, 4), 6.410),
        ("Inv4", 9): (Fraction(59, 4), 23.678), ("Inv4", 10): (Fraction(58, 4), 12.908),
        ("Inv4", 11): (Fraction(60, 4), 9.330), ("Inv4", 12): (Fraction(62, 4), 9.132),
    }
    for (fam, G), (exp_a, exp_t) in table1_expected.items():
        matching = [c for c in all_c if c[0].startswith(fam + "_") and len(c[2]) == G]
        best_a = min(c[5] for c in matching)
        best_t = min(c[6] for c in matching)
        assert best_a == exp_a, f"Table 1 area result mismatch for {fam} G={G}: {best_a} != {exp_a}"
        assert abs(best_t - exp_t) < 1e-9, f"Table 1 delay result mismatch for {fam} G={G}: {best_t} != {exp_t}"
    print("  All 32 Table 1 area and delay entries (exact values & interval upper bounds) verified [PASS]")



ASCON_SBOX_REF = [
    0x04, 0x0B, 0x1F, 0x14, 0x1A, 0x15, 0x09, 0x02,
    0x1B, 0x05, 0x08, 0x12, 0x1D, 0x03, 0x06, 0x1C,
    0x1E, 0x13, 0x07, 0x0E, 0x00, 0x0D, 0x11, 0x18,
    0x10, 0x0C, 0x01, 0x19, 0x16, 0x0A, 0x0F, 0x17,
]

ASCON_22G = (
    [
        ("a0", "XOR2", ("x0", "x4")), ("a2", "XOR2", ("x2", "x1")), ("a4", "XOR2", ("x4", "x3")),
        ("na0", "INV", ("a0",)), ("na1", "INV", ("x1",)), ("na2", "INV", ("a2",)),
        ("na3", "INV", ("x3",)), ("na4", "INV", ("a4",)),
        ("p0", "AND2", ("na1", "a2")), ("p1", "AND2", ("na2", "x3")), ("p2", "AND2", ("na3", "a4")),
        ("p3", "AND2", ("na4", "a0")), ("p4", "AND2", ("na0", "x1")),
        ("b0", "XOR2", ("a0", "p0")), ("b1", "XOR2", ("x1", "p1")), ("b2", "XOR2", ("a2", "p2")),
        ("b3", "XOR2", ("x3", "p3")), ("b4", "XOR2", ("a4", "p4")),
        ("y0", "XOR2", ("b0", "b4")), ("y1", "XOR2", ("b1", "b0")),
        ("y2", "INV",  ("b2",)),      ("y3", "XOR2", ("b3", "b2")),
    ],
    ("y0", "y1", "y2", "y3", "b4"),
)

ASCON_17G = (
    [
        ("t0",  "XNOR2", ("x0", "x4")), ("t1",  "XNOR2", ("x2", "x1")), ("t2",  "XOR2",  ("x4", "x3")),
        ("t3",  "INV",   ("x3",)),      ("t4",  "NOR2",  ("x1", "t1")), ("t5",  "NAND2", ("t1", "x3")),
        ("t6",  "NAND2", ("t3", "t2")), ("t7",  "NOR2",  ("t2", "t0")), ("t8",  "NAND2", ("t0", "x1")),
        ("t9",  "XOR2",  ("t0", "t4")), ("t10", "XOR2",  ("x1", "t5")), ("t11", "XNOR2", ("t1", "t6")),
        ("t12", "XOR2",  ("x3", "t7")), ("t13", "XNOR2", ("t2", "t8")), ("t14", "XOR2",  ("t10", "t9")),
        ("t15", "XNOR2", ("t9", "t13")), ("t16", "XNOR2", ("t12", "t11")),
    ],
    ("t15", "t14", "t11", "t16", "t13"),
)

ASCON_23G = (
    [
        ("t0",  "NAND2", ("x0", "x4")),       ("t1",  "OAI21", ("x0", "x4", "t0")),
        ("t2",  "NAND2", ("x2", "x1")),       ("t3",  "OAI21", ("x2", "x1", "t2")),
        ("t4",  "XOR2",  ("x4", "x3")),       ("t5",  "INV",   ("x3",)),
        ("t6",  "NOR2",  ("x1", "t3")),       ("t7",  "NAND2", ("t3", "x3")),
        ("t8",  "NAND2", ("t5", "t4")),       ("t9",  "NOR2",  ("t4", "t1")),
        ("t10", "NAND2", ("t1", "x1")),       ("t11", "XOR2",  ("t1", "t6")),
        ("t12", "XOR2",  ("x1", "t7")),       ("t13", "NAND2", ("t3", "t8")),
        ("t14", "OAI21", ("t3", "t8", "t13")), ("t15", "XOR2", ("x3", "t9")),
        ("t16", "NAND2", ("t4", "t10")),      ("t17", "OAI21", ("t4", "t10", "t16")),
        ("t18", "XOR2",  ("t12", "t11")),     ("t19", "NAND2", ("t11", "t17")),
        ("t20", "OAI21", ("t11", "t17", "t19")), ("t21", "NAND2", ("t15", "t14")),
        ("t22", "OAI21", ("t15", "t14", "t21")),
    ],
    ("t20", "t18", "t14", "t22", "t17"),
)


def check_ascon_metrics():
    print("\n[Check 3] Ascon 22g / 17g / 23g NG15 & NG45 area and delay metrics")

    def eval_ascon(gates, outs):
        mp = []
        for x in range(32):
            env = {f"x{i}": (x >> (4 - i)) & 1 for i in range(5)}
            for name, op, ins in gates:
                env[name] = eval_gate(op, [env[w] for w in ins])
            mp.append(sum(env[outs[i]] << (4 - i) for i in range(5)))
        t15 = {f"x{i}": 0.0 for i in range(5)}
        t45 = {f"x{i}": 0.0 for i in range(5)}
        a15, a45 = Fraction(0, 1), Fraction(0, 1)
        for name, op, ins in gates:
            t15[name] = max(t15[w] for w in ins) + NG15_DELAY[op]
            t45[name] = max(t45[w] for w in ins) + NG45_DELAY[op]
            a15 += NG15_AREA[op]
            a45 += NG45_AREA[op]
        return mp, len(gates), a15, max(t15[o] for o in outs), a45, max(t45[o] for o in outs)

    res = {}
    for label, spec in (("Ascon_22g", ASCON_22G), ("Ascon_17g", ASCON_17G), ("Ascon_23g", ASCON_23G)):
        mp, ng, a15, t15, a45, t45 = eval_ascon(*spec)
        assert mp == ASCON_SBOX_REF, f"{label} mapping mismatch"
        res[label] = (a15, t15, a45, t45)
        print(f"  {label:9s} ({ng:2d}g): NG15={float(a15):5.2f} GE / {t15:6.3f} ps | NG45={float(a45):5.2f} GE / {t45:7.3f} ps [PASS]")

    pct = lambda new, old: 100.0 * (1.0 - float(new) / float(old))
    r22, r17, r23 = res["Ascon_22g"], res["Ascon_17g"], res["Ascon_23g"]
    assert round(pct(r17[0], r22[0]), 1) == 17.0 and round(pct(r17[2], r22[2]), 1) == 15.3 and round(pct(r17[3], r22[3]), 1) == 13.1
    assert round((r17[1] / r22[1] - 1.0) * 100.0, 1) == 6.8
    assert round(pct(r23[0], r22[0]), 1) == 12.9 and round(pct(r23[1], r22[1]), 1) == 14.4
    assert round(pct(r23[2], r22[2]), 1) == 9.2 and round(pct(r23[3], r22[3]), 1) == 12.1
    print("  All reported NG15 & NG45 area/delay metrics match the manuscript [PASS]")


def main():
    t2_circuits = check_table2_circuits()
    check_table1_results(t2_circuits)
    check_ascon_metrics()
    print("\nAll 3 checks passed.")


if __name__ == "__main__":
    main()
