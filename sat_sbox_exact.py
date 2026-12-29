#!/usr/bin/env python3
"""Exact SAT+CEGAR synthesis for 3- and 4-bit optimal S-boxes over G_19 (NanGate 15nm)."""
import argparse
import sys
import time

from pysat.card import CardEnc, EncType
from pysat.solvers import Solver

# NanGate 15nm: (name, fan_in, latency_int, area_int, sym_type)
# sym_type:
#   "none": INV
#   "sym2": NAND2, AND2, NOR2, OR2, XOR2, XNOR2 (pin0 < pin1)
#   "sym3": NAND3, AND3, NOR3, OR3 (pin0 < pin1 < pin2)
#   "ao21": OAI21, AOI21 (pin0 < pin1, pin2 != pin0, pin2 != pin1)
#   "sym4": NAND4, AND4, NOR4, OR4 (pin0 < pin1 < pin2 < pin3)
#   "ao22": OAI22, AOI22 (pin0 < pin1, pin2 < pin3, (pin0 < pin2 or (pin0==pin2 and pin1<pin3)))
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


def gate_cnf_clauses(gname):
    if gname == "INV":   return [((0,), 1), ((1,), 0)]
    if gname == "NAND2": return [((0, None), 1), ((None, 0), 1), ((1, 1), 0)]
    if gname == "AND2":  return [((0, None), 0), ((None, 0), 0), ((1, 1), 1)]
    if gname == "NOR2":  return [((1, None), 0), ((None, 1), 0), ((0, 0), 1)]
    if gname == "OR2":   return [((1, None), 1), ((None, 1), 1), ((0, 0), 0)]
    if gname == "XOR2":  return [((0, 0), 0), ((0, 1), 1), ((1, 0), 1), ((1, 1), 0)]
    if gname == "XNOR2": return [((0, 0), 1), ((0, 1), 0), ((1, 0), 0), ((1, 1), 1)]
    if gname == "NAND3": return [((0, None, None), 1), ((None, 0, None), 1), ((None, None, 0), 1), ((1, 1, 1), 0)]
    if gname == "AND3":  return [((0, None, None), 0), ((None, 0, None), 0), ((None, None, 0), 0), ((1, 1, 1), 1)]
    if gname == "NOR3":  return [((1, None, None), 0), ((None, 1, None), 0), ((None, None, 1), 0), ((0, 0, 0), 1)]
    if gname == "OR3":   return [((1, None, None), 1), ((None, 1, None), 1), ((None, None, 1), 1), ((0, 0, 0), 0)]
    if gname == "OAI21": return [((None, None, 0), 1), ((0, 0, None), 1), ((1, None, 1), 0), ((None, 1, 1), 0)]
    if gname == "AOI21": return [((None, None, 1), 0), ((1, 1, None), 0), ((0, None, 0), 1), ((None, 0, 0), 1)]
    if gname == "NAND4":
        return [((0, None, None, None), 1), ((None, 0, None, None), 1),
                ((None, None, 0, None), 1), ((None, None, None, 0), 1), ((1, 1, 1, 1), 0)]
    if gname == "AND4":
        return [((0, None, None, None), 0), ((None, 0, None, None), 0),
                ((None, None, 0, None), 0), ((None, None, None, 0), 0), ((1, 1, 1, 1), 1)]
    if gname == "NOR4":
        return [((1, None, None, None), 0), ((None, 1, None, None), 0),
                ((None, None, 1, None), 0), ((None, None, None, 1), 0), ((0, 0, 0, 0), 1)]
    if gname == "OR4":
        return [((1, None, None, None), 1), ((None, 1, None, None), 1),
                ((None, None, 1, None), 1), ((None, None, None, 1), 1), ((0, 0, 0, 0), 0)]
    if gname == "OAI22":
        return [((0, 0, None, None), 1), ((None, None, 0, 0), 1),
                ((1, None, 1, None), 0), ((1, None, None, 1), 0),
                ((None, 1, 1, None), 0), ((None, 1, None, 1), 0)]
    if gname == "AOI22":
        return [((1, 1, None, None), 0), ((None, None, 1, 1), 0),
                ((0, None, 0, None), 1), ((0, None, None, 0), 1),
                ((None, 0, 0, None), 1), ((None, 0, None, 0), 1)]
    raise ValueError(gname)


class VarPool:
    def __init__(self):
        self.n = 0

    def new(self):
        self.n += 1
        return self.n


def analyze_sbox_fast(n, sbox):
    """Return (U, NL, deg_max, deg_min) for an n-bit S-box."""
    N = 1 << n
    # Differential uniformity U
    u_max = 0
    for a in range(1, N):
        cnt = [0] * N
        for x in range(N):
            cnt[sbox[x] ^ sbox[x ^ a]] += 1
        m = max(cnt)
        if m > u_max:
            u_max = m
    # Nonlinearity NL via Fast Walsh-Hadamard Transform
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
    # Coordinate max degree and component min degree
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


OPTIMAL_PARAMS = {
    3: (2, 2, 2),  # (U, NL, deg_max) for 3-bit optimal S-boxes
    4: (4, 4, 3),  # (U, NL, deg_max) for 4-bit optimal S-boxes
}
LAT_QUANTUM = 100
SOLVER_NAME = "cadical195"
MAX_CEGAR_ITERS = 2000


def solve_exact(n, G, area_bound=None, lat_bound=None):
    u_bound, nl_bound, deg_bound = OPTIMAL_PARAMS[n]
    t0 = time.time()
    N = 1 << n
    max_walsh = N - 2 * nl_bound
    half_walsh = max_walsh // 2
    active_gates = GATES
    num_gt = len(active_gates)
    gt_clauses_table = [gate_cnf_clauses(g[0]) for g in active_gates]

    vp = VarPool()
    clauses = []

    # 1. Gate type variables: gt[k][t]
    gt = [[vp.new() for _ in range(num_gt)] for _ in range(G)]
    for k in range(G):
        clauses.append(gt[k][:])  # at least 1
        for i in range(num_gt):
            for j in range(i + 1, num_gt):
                clauses.append([-gt[k][i], -gt[k][j]])  # at most 1

    # 2. Pin selection variables: sel[k][p][w] for w in 0..(n+k-1)
    # Only create pin p if some active gate has fan_in > p
    max_fanin = max(g[1] for g in active_gates)
    sel = []
    for k in range(G):
        nw = n + k
        sel_k = []
        for p in range(max_fanin):
            sel_kp = [vp.new() for _ in range(nw)]
            # At most 1 wire per pin
            for i in range(nw):
                for j in range(i + 1, nw):
                    clauses.append([-sel_kp[i], -sel_kp[j]])
            sel_k.append(sel_kp)
        sel.append(sel_k)

    # Link gate type fan_in to pin activation
    for k in range(G):
        nw = n + k
        for t, (gname, fi, _, _, sym) in enumerate(active_gates):
            for p in range(max_fanin):
                if p < fi:
                    # must select some wire
                    clauses.append([-gt[k][t]] + sel[k][p])
                else:
                    # must not select any wire
                    for w in range(nw):
                        clauses.append([-gt[k][t], -sel[k][p][w]])
            # Pin ordering symmetry breaking
            if sym == "sym2":
                # pin0 < pin1
                for w0 in range(nw):
                    for w1 in range(w0 + 1):
                        clauses.append([-gt[k][t], -sel[k][0][w0], -sel[k][1][w1]])
            elif sym == "sym3":
                # pin0 < pin1 < pin2
                for w0 in range(nw):
                    for w1 in range(w0 + 1):
                        clauses.append([-gt[k][t], -sel[k][0][w0], -sel[k][1][w1]])
                for w1 in range(nw):
                    for w2 in range(w1 + 1):
                        clauses.append([-gt[k][t], -sel[k][1][w1], -sel[k][2][w2]])
            elif sym == "ao21":
                # pin0 < pin1; pin2 != pin0; pin2 != pin1
                for w0 in range(nw):
                    for w1 in range(w0 + 1):
                        clauses.append([-gt[k][t], -sel[k][0][w0], -sel[k][1][w1]])
                for w in range(nw):
                    clauses.append([-gt[k][t], -sel[k][0][w], -sel[k][2][w]])
                    clauses.append([-gt[k][t], -sel[k][1][w], -sel[k][2][w]])
            elif sym == "sym4":
                for p in range(3):
                    for wa in range(nw):
                        for wb in range(wa + 1):
                            clauses.append([-gt[k][t], -sel[k][p][wa], -sel[k][p + 1][wb]])
            elif sym == "ao22":
                # pin0 < pin1, pin2 < pin3, pin0 <= pin2, and if pin0==pin2 then pin1 < pin3
                for wa in range(nw):
                    for wb in range(wa + 1):
                        clauses.append([-gt[k][t], -sel[k][0][wa], -sel[k][1][wb]])
                        clauses.append([-gt[k][t], -sel[k][2][wa], -sel[k][3][wb]])
                for w0 in range(nw):
                    for w2 in range(w0):
                        clauses.append([-gt[k][t], -sel[k][0][w0], -sel[k][2][w2]])
                for w0 in range(nw):
                    for w1 in range(nw):
                        for w3 in range(w1 + 1):
                            clauses.append([-gt[k][t], -sel[k][0][w0], -sel[k][2][w0], -sel[k][1][w1], -sel[k][3][w3]])

    # Input-variable S_n symmetry breaking on gate 0 (preserves U, NL, deg, bijectivity, area, and delay).
    # Enforce w_p <= p on gate 0: leaves 1 representative for 17 cells and 5 for OAI22/AOI22.
    for w in range(1, n):
        clauses.append([-sel[0][0][w]])
    for w in range(2, n):
        clauses.append([-sel[0][1][w]])
    for w in range(3, n):
        clauses.append([-sel[0][2][w]])
    if n >= 4:
        for w in range(4, n):
            clauses.append([-sel[0][3][w]])

    # 3. Output assignment: out_sel[j][k] means output bit j is gate k
    out_sel = [[vp.new() for _ in range(G)] for _ in range(n)]
    for j in range(n):
        clauses.append(out_sel[j][:])  # exactly 1 gate per output
        for a in range(G):
            for b in range(a + 1, G):
                clauses.append([-out_sel[j][a], -out_sel[j][b]])
    # Each gate feeds at most 1 output bit (since bijective outputs must be distinct)
    for k in range(G):
        for j1 in range(n):
            for j2 in range(j1 + 1, n):
                clauses.append([-out_sel[j1][k], -out_sel[j2][k]])

    # Output-wire permutation symmetry breaking: gate_of(y_0) < gate_of(y_1) < ... < gate_of(y_{n-1}).
    for j in range(n - 1):
        for k1 in range(G):
            for k2 in range(k1 + 1):
                clauses.append([-out_sel[j][k1], -out_sel[j + 1][k2]])

    # 4. Unused-gate elimination: every gate k must be used by some later gate or some output
    for k in range(G):
        users = [out_sel[j][k] for j in range(n)]
        for k2 in range(k + 1, G):
            for p in range(max_fanin):
                users.append(sel[k2][p][n + k])
        clauses.append(users)

    # 5. Wire truth-table variables
    # Gate k output bit on input x: v[k][x]
    v = [[vp.new() for _ in range(N)] for _ in range(G)]
    # Pin value variables: pin_v[k][p][x]
    pin_v = [[[vp.new() for _ in range(N)] for _ in range(max_fanin)] for _ in range(G)]

    for k in range(G):
        nw = n + k
        for p in range(max_fanin):
            for w in range(nw):
                s_lit = sel[k][p][w]
                if w < n:
                    for x in range(N):
                        bit = (x >> w) & 1
                        clauses.append([-s_lit, pin_v[k][p][x] if bit else -pin_v[k][p][x]])
                else:
                    src = w - n
                    for x in range(N):
                        clauses.append([-s_lit, -v[src][x], pin_v[k][p][x]])
                        clauses.append([-s_lit, v[src][x], -pin_v[k][p][x]])

        # Gate logic clauses
        for t, (gname, fi, _, _, _) in enumerate(active_gates):
            g_lit = gt[k][t]
            rules = gt_clauses_table[t]
            for x in range(N):
                out_var = v[k][x]
                for pat, fval in rules:
                    cl = [-g_lit, out_var if fval == 1 else -out_var]
                    for p, pv in enumerate(pat):
                        if pv is not None:
                            cl.append(-pin_v[k][p][x] if pv == 1 else pin_v[k][p][x])
                    clauses.append(cl)

    # Output bit variables: y[x][j]
    y = [[vp.new() for _ in range(n)] for _ in range(N)]
    for j in range(n):
        for k in range(G):
            os_lit = out_sel[j][k]
            for x in range(N):
                clauses.append([-os_lit, -v[k][x], y[x][j]])
                clauses.append([-os_lit, v[k][x], -y[x][j]])

    # 6. Bijectivity:
    # (a) Pairwise distinctness: for all x1 < x2, exists j with y[x1][j] != y[x2][j]
    for x1 in range(N):
        for x2 in range(x1 + 1, N):
            diff_lits = []
            for j in range(n):
                d = vp.new()
                # d => (y[x1][j] != y[x2][j])
                clauses.append([-d, y[x1][j], y[x2][j]])
                clauses.append([-d, -y[x1][j], -y[x2][j]])
                diff_lits.append(d)
            clauses.append(diff_lits)

    # (b) Redundant pruning: every coordinate function y[*][j] is balanced (popcount == N/2).
    for j in range(n):
        col = [y[x][j] for x in range(N)]
        enc = CardEnc.equals(lits=col, bound=N // 2, top_id=vp.n, encoding=EncType.seqcounter)
        vp.n = max(vp.n, enc.nv)
        clauses.extend(enc.clauses)

    # 7. Exact Area constraint via arc-consistent order-encoded prefix sum
    if area_bound is not None:
        min_a = min(g[3] for g in active_gates)
        # age[k][v] means sum_{i=0..k} area(i) >= v, for v = 0..area_bound
        age = [[vp.new() for _ in range(area_bound + 1)] for _ in range(G)]
        for k in range(G):
            rem_min = min_a * (G - 1 - k)
            max_v = area_bound - rem_min
            if max_v < min_a * (k + 1):
                # Infeasible area budget for G gates.
                clauses.append([])
                break
            clauses.append([age[k][0]])
            for v_val in range(1, area_bound + 1):
                clauses.append([-age[k][v_val], age[k][v_val - 1]])
            for v_val in range(max_v + 1, area_bound + 1):
                clauses.append([-age[k][v_val]])
            if k == 0:
                for t, g in enumerate(active_gates):
                    ga = g[3]
                    if ga > max_v:
                        clauses.append([-gt[0][t]])
                    else:
                        clauses.append([-gt[0][t], age[0][ga]])
            else:
                prev_min = min_a * k
                prev_max = area_bound - min_a * (G - k)
                for t, g in enumerate(active_gates):
                    ga = g[3]
                    for v_val in range(prev_min, prev_max + 1):
                        nv = v_val + ga
                        if nv > max_v:
                            clauses.append([-age[k - 1][v_val], -gt[k][t]])
                        else:
                            clauses.append([-age[k - 1][v_val], -gt[k][t], age[k][nv]])

    # 8. Admissible Order-Encoded Latency Lower Bound
    # tau_q[k] in {0..T_q}, where q_t = floor(d_t / Q) and T_q = floor(lat_bound / Q).
    # Order encoding: ge[k][m] means tau_q[k] >= m (for m = 1..T_q).
    if lat_bound is not None:
        Q = LAT_QUANTUM
        Tq = lat_bound // Q
        q_delays = [g[2] // Q for g in active_gates]
        # ge[k][m] for m in 1..Tq
        ge = [[vp.new() for _ in range(Tq + 1)] for _ in range(G)]
        for k in range(G):
            # ge[k][0] is True
            clauses.append([ge[k][0]])
            # monotonicity: ge[k][m] => ge[k][m-1]
            for m in range(1, Tq + 1):
                clauses.append([-ge[k][m], ge[k][m - 1]])
            # base delay from gate type itself (even from primary inputs with tau=0)
            for t, qd in enumerate(q_delays):
                if qd > Tq:
                    clauses.append([-gt[k][t]])
                elif qd >= 1:
                    clauses.append([-gt[k][t], ge[k][qd]])
            # Propagation from predecessor gate src < k using auxiliary indicator edge(src -> k).
            for src in range(k):
                e_var = vp.new()
                for p in range(max_fanin):
                    clauses.append([-sel[k][p][n + src], e_var])
                for t, qd in enumerate(q_delays):
                    # if e_var and gt[k][t] and ge[src][m]: then ge[k][m + qd] (or False if m + qd > Tq)
                    for m in range(1, Tq + 1):
                        if m + qd > Tq:
                            clauses.append([-e_var, -gt[k][t], -ge[src][m]])
                        else:
                            clauses.append([-e_var, -gt[k][t], -ge[src][m], ge[k][m + qd]])
        # Also forbid any direct single-edge exact latency > lat_bound
        for k in range(G):
            for t2, g2 in enumerate(active_gates):
                if g2[2] > lat_bound:
                    clauses.append([-gt[k][t2]])
                for src in range(k):
                    for t1, g1 in enumerate(active_gates):
                        if g1[2] + g2[2] > lat_bound:
                            for p in range(max_fanin):
                                clauses.append([-gt[src][t1], -gt[k][t2], -sel[k][p][n + src]])

    # 9. Cryptographic constraints (DDT, LAT, Degree)
    def add_ddt_pair(a, b, target_clauses):
        # For fixed (a, b), count pairs {x, x^a} (x < x^a) with S(x)^S(x^a) == b <= u_bound//2
        ind_vars = []
        for x in range(N):
            xa = x ^ a
            if xa > x:
                d = vp.new()
                # One-sided implication suffices because sum(d) is upper-bounded by u_bound // 2.
                eq_lits = []
                for j in range(n):
                    bj = (b >> j) & 1
                    eq_j = vp.new()
                    # need: (y[x][j]^y[xa][j] == bj) => eq_j
                    if bj == 0:
                        # (y1 == y2) => eq_j: (y1 & y2 => eq_j) and (~y1 & ~y2 => eq_j)
                        target_clauses.append([-y[x][j], -y[xa][j], eq_j])
                        target_clauses.append([y[x][j], y[xa][j], eq_j])
                    else:
                        # (y1 != y2) => eq_j: (y1 & ~y2 => eq_j) and (~y1 & y2 => eq_j)
                        target_clauses.append([-y[x][j], y[xa][j], eq_j])
                        target_clauses.append([y[x][j], -y[xa][j], eq_j])
                    eq_lits.append(eq_j)
                # (AND eq_lits) => d
                target_clauses.append([-e for e in eq_lits] + [d])
                ind_vars.append(d)
        bound = u_bound // 2
        enc = CardEnc.atmost(lits=ind_vars, bound=bound, top_id=vp.n, encoding=EncType.seqcounter)
        vp.n = max(vp.n, enc.nv)
        target_clauses.extend(enc.clauses)

    # Pre-create parity variables for LAT on demand
    comp_vars = {}
    def get_comp_vars(b, target_clauses):
        if b in comp_vars:
            return comp_vars[b]
        bits = [j for j in range(n) if (b >> j) & 1]
        if len(bits) == 1:
            res = [y[x][bits[0]] for x in range(N)]
            comp_vars[b] = res
            return res
        # Build via prefix XOR using smaller mask
        low = bits[0]
        rest = b ^ (1 << low)
        prev = get_comp_vars(rest, target_clauses)
        res = []
        for x in range(N):
            z = vp.new()
            u_v, w_v = prev[x], y[x][low]
            # z <=> u_v ^ w_v
            target_clauses.append([-u_v, -w_v, -z])
            target_clauses.append([u_v, w_v, -z])
            target_clauses.append([u_v, -w_v, z])
            target_clauses.append([-u_v, w_v, z])
            res.append(z)
        comp_vars[b] = res
        return res

    def add_lat_pair(a, b, target_clauses):
        fb = get_comp_vars(b, target_clauses)
        # Bound |W_S(a, b)| <= N - 2*nl_bound, i.e., match count in [N/2 - half_walsh, N/2 + half_walsh].
        lits = []
        for x in range(N):
            ax = bin(a & x).count("1") & 1
            lits.append(fb[x] if ax == 1 else -fb[x])
        hi = N // 2 + half_walsh
        lo = N // 2 - half_walsh
        enc1 = CardEnc.atmost(lits=lits, bound=hi, top_id=vp.n, encoding=EncType.seqcounter)
        vp.n = max(vp.n, enc1.nv)
        target_clauses.extend(enc1.clauses)
        enc2 = CardEnc.atmost(lits=[-l for l in lits], bound=N - lo, top_id=vp.n, encoding=EncType.seqcounter)
        vp.n = max(vp.n, enc2.nv)
        target_clauses.extend(enc2.clauses)

    added_ddt = set()
    added_lat = set()

    # Seed balancedness of 2-bit component XORs before lazy CEGAR refinement.
    for b in range(1, N):
        if bin(b).count("1") <= 2:
            fb = get_comp_vars(b, clauses)
            if bin(b).count("1") == 2:
                enc = CardEnc.equals(lits=fb, bound=N // 2, top_id=vp.n, encoding=EncType.seqcounter)
                vp.n = max(vp.n, enc.nv)
                clauses.extend(enc.clauses)

    t_build = time.time() - t0
    print(f"[BUILD] n={n} G={G} U<={u_bound} NL>={nl_bound} deg>={deg_bound} "
          f"A<={area_bound} T<={lat_bound} vars={vp.n} clauses={len(clauses)} ({t_build:.2f}s)", flush=True)

    solver = Solver(name=SOLVER_NAME, bootstrap_with=clauses)
    cegar_iter = 0
    while cegar_iter < MAX_CEGAR_ITERS:
        cegar_iter += 1
        sat = solver.solve()
        if not sat:
            dt = time.time() - t0
            print(f"[UNSAT] n={n} G={G} A<={area_bound} T<={lat_bound} ({dt:.2f}s, {cegar_iter} iters)", flush=True)
            solver.delete()
            return "UNSAT"

        model = solver.get_model()
        mset = set(l for l in model if l > 0)

        # Decode circuit
        gates_out = []
        wire_lat = [0] * (n + G)
        wire_parent = [None] * (n + G)
        total_area = 0
        chosen_gt = []
        chosen_pins = []
        for k in range(G):
            t_idx = next(t for t in range(num_gt) if gt[k][t] in mset)
            gname, fi, glat, garea, _ = active_gates[t_idx]
            chosen_gt.append(t_idx)
            pins = []
            max_in_lat = 0
            crit_in = None
            for p in range(fi):
                w = next(w for w in range(n + k) if sel[k][p][w] in mset)
                pins.append(w)
                if wire_lat[w] >= max_in_lat:
                    max_in_lat = wire_lat[w]
                    crit_in = (p, w)
            chosen_pins.append(pins)
            wire_lat[n + k] = max_in_lat + glat
            wire_parent[n + k] = crit_in
            total_area += garea
            in_names = tuple(f"x_{w}" if w < n else f"t_{w - n}" for w in pins)
            gates_out.append((f"t_{k}", gname, in_names))

        out_gates = [next(k for k in range(G) if out_sel[j][k] in mset) for j in range(n)]
        out_names = [f"t_{k}" for k in out_gates]
        max_lat = max(wire_lat[n + k] for k in out_gates)

        # Decode S-box
        sbox = []
        for x in range(N):
            val = 0
            for j in range(n):
                if y[x][j] in mset:
                    val |= (1 << j)
            sbox.append(val)

        # Check exact latency first
        if lat_bound is not None and max_lat > lat_bound:
            # Extract all violating critical paths and block them.
            added_cut = 0
            for k_end in out_gates:
                if wire_lat[n + k_end] > lat_bound:
                    # trace back critical path
                    path_lits = []
                    cur = k_end
                    while True:
                        t_idx = chosen_gt[cur]
                        path_lits.append(-gt[cur][t_idx])
                        cp = wire_parent[n + cur]
                        if cp is None or cp[1] < n:
                            break
                        p, w = cp
                        path_lits.append(-sel[cur][p][w])
                        cur = w - n
                    solver.add_clause(path_lits)
                    added_cut += 1
            if cegar_iter <= 20 or cegar_iter % 20 == 0:
                print(f"  [CEGAR-LAT #{cegar_iter}] area={total_area} exact_lat={max_lat} > {lat_bound} (+{added_cut} path cuts)", flush=True)
            continue

        # Check exact cryptographic properties
        u_val, nl_val, d_max, d_min = analyze_sbox_fast(n, sbox)
        if u_val > u_bound or nl_val < nl_bound or d_max < deg_bound:
            new_cl = []
            # Find violating DDT pairs
            if u_val > u_bound:
                viol_ddt = []
                for a in range(1, N):
                    cnt = [0] * N
                    for x in range(N):
                        cnt[sbox[x] ^ sbox[x ^ a]] += 1
                    for b in range(1, N):
                        if cnt[b] > u_bound and (a, b) not in added_ddt:
                            viol_ddt.append((cnt[b], a, b))
                viol_ddt.sort(reverse=True)
                for _, a, b in viol_ddt[:8]:
                    add_ddt_pair(a, b, new_cl)
                    added_ddt.add((a, b))
            # Find violating Walsh-spectrum pairs
            if nl_val < nl_bound:
                viol_lat = []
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
                        wv = abs(arr[a])
                        if wv > max_walsh and (a, b) not in added_lat:
                            viol_lat.append((wv, a, b))
                viol_lat.sort(reverse=True)
                for _, a, b in viol_lat[:8]:
                    add_lat_pair(a, b, new_cl)
                    added_lat.add((a, b))
            # If degree too low (or nothing new added), block exact mapping table
            if not new_cl or d_max < deg_bound:
                blk = []
                for x in range(N):
                    for j in range(n):
                        blk.append(-y[x][j] if ((sbox[x] >> j) & 1) else y[x][j])
                new_cl.append(blk)
            for cl in new_cl:
                solver.add_clause(cl)
            if cegar_iter <= 20 or cegar_iter % 20 == 0:
                print(f"  [CEGAR-CRY #{cegar_iter}] U={u_val} NL={nl_val} deg={d_max} (+{len(new_cl)} clauses)", flush=True)
            continue

        mask = N - 1
        fp = sum(1 for x in range(N) if sbox[x] == x)
        ofp = sum(1 for x in range(N) if sbox[x] == (x ^ mask))

        dt = time.time() - t0
        print(f"[SAT] n={n} G={G} Area={total_area} ({total_area/4:.2f} GE) "
              f"Lat={max_lat} ({max_lat/1000:.3f} ps) U={u_val} NL={nl_val} "
              f"deg=({d_max},{d_min}) FP={fp} OFP={ofp} ({dt:.2f}s, {cegar_iter} iters)", flush=True)
        print(f"  S-box: {sbox}", flush=True)
        for gid, op, ins in gates_out:
            print(f"  {gid} = {op}({', '.join(ins)})", flush=True)
        print(f"  Outputs: {out_names}", flush=True)
        solver.delete()
        return "SAT"

    dt = time.time() - t0
    print(f"[LIMIT] n={n} G={G} max_cegar_iters={MAX_CEGAR_ITERS} ({dt:.2f}s)", flush=True)
    solver.delete()
    return "LIMIT"


def main():
    ap = argparse.ArgumentParser(description="Exact SAT+CEGAR synthesizer for 3- and 4-bit optimal S-boxes over G_19.")
    ap.add_argument("--n", type=int, choices=[3, 4], required=True, help="S-box bit-width (3 or 4)")
    ap.add_argument("--gates", type=int, required=True, help="Exact gate count G")
    ap.add_argument("--area", type=int, default=None, help="Area upper bound in quarter-GE (e.g. 39 = 9.75 GE)")
    ap.add_argument("--lat", type=int, default=None, help="Delay upper bound in millipicoseconds (e.g. 6410 = 6.410 ps)")
    args = ap.parse_args()
    status = solve_exact(n=args.n, G=args.gates, area_bound=args.area, lat_bound=args.lat)
    if status == "LIMIT":
        sys.exit(2)


if __name__ == "__main__":
    main()
