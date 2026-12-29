#!/usr/bin/env python3
"""Exact SAT+CEGAR synthesis for GF(2^3) and GF(2^4) normal-basis inversions over G_19 (NanGate 15nm)."""
import argparse
import time
from pysat.solvers import Solver

# NanGate 15nm 19-cell library: (name, fan_in, latency_mps, area_qge, sym_type)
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
LAT_QUANTUM = 100
SOLVER_NAME = "cadical195"


def gate_cnf_clauses(gname):
    """Minimal prime-implicant CNF rules encoding gt => (out == f(in_0, ..., in_{f_t - 1}))."""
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


def gf8_nb_inv_table():
    """Exact GF(2^3) Normal Basis {3,5,7} inversion over F_2[z]/(z^3+z+1)."""
    def mul8(a, b):
        a0, a1, a2 = a & 1, (a >> 1) & 1, (a >> 2) & 1
        b0, b1, b2 = b & 1, (b >> 1) & 1, (b >> 2) & 1
        r0 = (a0 ^ a1) & (b0 ^ b1)
        r1 = (a1 ^ a2) & (b1 ^ b2)
        r2 = (a2 ^ a0) & (b2 ^ b0)
        return (r0 ^ r1 ^ (a0 & b0)) | ((r1 ^ r2 ^ (a1 & b1)) << 1) | ((r2 ^ r0 ^ (a2 & b2)) << 2)
    # 1 in NB is 7 (b0+b1+b2)
    tbl = [0] * 8
    for x in range(1, 8):
        for y in range(1, 8):
            if mul8(x, y) == 7:
                tbl[x] = y
                break
    return tbl


def gf16_nb_inv_table():
    """Exact GF(2^4) composite Normal Basis inversion over GF((2^2)^2)."""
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


class FixedSboxSAT:
    def __init__(self, n, G, target, max_area=None, max_lat=None):
        self.n = n
        self.N = 1 << n
        self.G = G
        self.target = list(target)
        self.allowed_gates = list(range(len(GATES)))
        self.max_area = max_area
        self.max_lat = max_lat
        self.lat_q = LAT_QUANTUM

        self.nv = 0
        self.clauses = []

    def new_var(self):
        self.nv += 1
        return self.nv

    def add(self, *lits):
        self.clauses.append(list(lits))

    def amo_exactly_one(self, vs):
        self.add(*vs)
        if len(vs) <= 4:
            for i in range(len(vs)):
                for j in range(i + 1, len(vs)):
                    self.add(-vs[i], -vs[j])
        else:
            # Sequential counter AMO
            s = [self.new_var() for _ in range(len(vs) - 1)]
            self.add(-vs[0], s[0])
            for i in range(1, len(vs) - 1):
                self.add(-vs[i], s[i])
                self.add(-s[i - 1], s[i])
                self.add(-vs[i], -s[i - 1])
            self.add(-vs[-1], -s[-1])

    def build(self):
        n, N, G = self.n, self.N, self.G
        # Variables:
        #   g_type[k][gi] : gate k has gate type allowed_gates[gi]
        #   sel[k][p][w]  : pin p of gate k connects to wire w in 0..(n+k-1)
        #   val[w][x]     : Boolean value of wire w on input x (w >= n; inputs are fixed)
        #   pin_v[k][p][x]: Boolean value of pin p of gate k on input x
        #   out_sel[j][w] : output bit j connects to wire w in 0..(n+G-1)
        self.g_type = [[self.new_var() for _ in self.allowed_gates] for _ in range(G)]
        for k in range(G):
            self.amo_exactly_one(self.g_type[k])

        self.sel = []
        for k in range(G):
            nw = n + k
            ksel = []
            for p in range(4):
                pvs = [self.new_var() for _ in range(nw)]
                self.amo_exactly_one(pvs)
                ksel.append(pvs)
            self.sel.append(ksel)

        # Symmetry breaking on commutative pin orders.
        for k in range(G):
            nw = n + k
            for gi, gidx in enumerate(self.allowed_gates):
                _, fi, _, _, sym = GATES[gidx]
                gv = self.g_type[k][gi]
                # Tie unused pins to wire 0 to eliminate redundant models
                for p in range(fi, 4):
                    self.add(-gv, self.sel[k][p][0])
                if sym in ("sym2", "sym3", "sym4"):
                    for p in range(fi - 1):
                        for w1 in range(nw):
                            for w2 in range(0, w1 + 1):
                                self.add(-gv, -self.sel[k][p][w1], -self.sel[k][p + 1][w2])
                elif sym == "ao21":
                    for w1 in range(nw):
                        for w2 in range(0, w1 + 1):
                            self.add(-gv, -self.sel[k][0][w1], -self.sel[k][1][w2])
                    for w in range(nw):
                        self.add(-gv, -self.sel[k][0][w], -self.sel[k][2][w])
                        self.add(-gv, -self.sel[k][1][w], -self.sel[k][2][w])
                elif sym == "ao22":
                    for w1 in range(nw):
                        for w2 in range(0, w1 + 1):
                            self.add(-gv, -self.sel[k][0][w1], -self.sel[k][1][w2])
                            self.add(-gv, -self.sel[k][2][w1], -self.sel[k][3][w2])
                    for w1 in range(nw):
                        for w2 in range(0, w1):
                            self.add(-gv, -self.sel[k][0][w1], -self.sel[k][2][w2])
                    for w0 in range(nw):
                        for w1 in range(w0 + 1, nw):
                            for w3 in range(w0 + 1, w1 + 1):
                                self.add(-gv, -self.sel[k][0][w0], -self.sel[k][2][w0],
                                         -self.sel[k][1][w1], -self.sel[k][3][w3])

        # Wire truth-table variables
        self.val = [None] * n + [[self.new_var() for _ in range(N)] for _ in range(G)]
        self.pin_v = [[[self.new_var() for _ in range(N)] for _ in range(4)] for _ in range(G)]

        # Link pin_v[k][p][x] <-> wire value
        for k in range(G):
            nw = n + k
            for p in range(4):
                for w in range(nw):
                    sv = self.sel[k][p][w]
                    if w < n:
                        for x in range(N):
                            bit = (x >> w) & 1
                            pv = self.pin_v[k][p][x]
                            self.add(-sv, pv if bit else -pv)
                    else:
                        for x in range(N):
                            pv = self.pin_v[k][p][x]
                            wv = self.val[w][x]
                            self.add(-sv, -wv, pv)
                            self.add(-sv, wv, -pv)

        # Gate semantic clauses via minimal prime-implicant CNF (78 clauses per (k, x))
        pi_rules = [gate_cnf_clauses(GATES[gidx][0]) for gidx in self.allowed_gates]
        for k in range(G):
            for gi, rules in enumerate(pi_rules):
                gv = self.g_type[k][gi]
                for x in range(N):
                    ov = self.val[n + k][x]
                    for pat, fval in rules:
                        cl = [-gv, ov if fval == 1 else -ov]
                        for p, pv in enumerate(pat):
                            if pv is not None:
                                cl.append(-self.pin_v[k][p][x] if pv == 1 else self.pin_v[k][p][x])
                        self.add(*cl)

        # Output selection and exact target mapping match.
        self.out_sel = [[self.new_var() for _ in range(n + G)] for _ in range(n)]
        for j in range(n):
            self.amo_exactly_one(self.out_sel[j])

        for j in range(n):
            for w in range(n + G):
                osv = self.out_sel[j][w]
                if w < n:
                    ok = all(((x >> w) & 1) == ((self.target[x] >> j) & 1) for x in range(N))
                    if not ok:
                        self.add(-osv)
                else:
                    for x in range(N):
                        tb = (self.target[x] >> j) & 1
                        wv = self.val[w][x]
                        self.add(-osv, wv if tb else -wv)

        # Every gate k must be used (no unused gates; exact G active gates).
        for k in range(G):
            w = n + k
            uses = []
            for j in range(n):
                uses.append(self.out_sel[j][w])
            for k2 in range(k + 1, G):
                for p in range(4):
                    uses.append(self.sel[k2][p][w])
            self.add(*uses)

        # Exact area upper bound via arc-consistent order-encoded prefix sums.
        if self.max_area is not None:
            A = self.max_area
            # S[k][v] means prefix area of gates 0..k is >= v (for v = 0..A+1)
            # We fix S[k][0] = True and S[G-1][A+1] = False
            S = [[self.new_var() for _ in range(A + 2)] for _ in range(G)]
            for k in range(G):
                self.add(S[k][0])
                for v in range(1, A + 2):
                    self.add(-S[k][v], S[k][v - 1])
            for gi, gidx in enumerate(self.allowed_gates):
                ar = GATES[gidx][3]
                gv = self.g_type[0][gi]
                if ar <= A + 1:
                    self.add(-gv, S[0][ar])
                else:
                    self.add(-gv)
            for k in range(1, G):
                for gi, gidx in enumerate(self.allowed_gates):
                    ar = GATES[gidx][3]
                    gv = self.g_type[k][gi]
                    for v in range(0, A + 2):
                        nv_idx = min(A + 1, v + ar)
                        self.add(-gv, -S[k - 1][v], S[k][nv_idx])
            self.add(-S[G - 1][A + 1])

        # Conservative floor-quantized delay upper bound (q_t = floor(d_t / q)).
        if self.max_lat is not None:
            q = self.lat_q
            T_lim = self.max_lat // q
            # L[k][t] means arrival time of gate k (quantized) >= t, for t = 0..T_lim+1
            L = [[self.new_var() for _ in range(T_lim + 2)] for _ in range(G)]
            for k in range(G):
                self.add(L[k][0])
                for t in range(1, T_lim + 2):
                    self.add(-L[k][t], L[k][t - 1])
                self.add(-L[k][T_lim + 1])  # every gate <= T_lim since all gates are live
                for gi, gidx in enumerate(self.allowed_gates):
                    nm, fi, lat, _, _ = GATES[gidx]
                    dl = lat // q
                    gv = self.g_type[k][gi]
                    # Arrival >= dl
                    if dl > T_lim:
                        self.add(-gv)
                        continue
                    self.add(-gv, L[k][dl])
                    # For each active pin p pointing to earlier gate w >= n:
                    for p in range(fi):
                        for w in range(n, n + k):
                            sv = self.sel[k][p][w]
                            wk = w - n
                            for t in range(1, T_lim + 1):
                                nt = min(T_lim + 1, t + dl)
                                self.add(-gv, -sv, -L[wk][t], L[k][nt])

    def decode(self, model_set, include_trace=False):
        n, G = self.n, self.G
        gates = []
        wire_lat = [0] * (n + G)
        wire_parent = [None] * (n + G)
        chosen_gi = []
        area = 0
        for k in range(G):
            gidx = None
            gi_sel = None
            for gi, idx in enumerate(self.allowed_gates):
                if self.g_type[k][gi] in model_set:
                    gidx = idx
                    gi_sel = gi
                    break
            chosen_gi.append(gi_sel)
            nm, fi, lat, ar, _ = GATES[gidx]
            ins = []
            ml = 0
            crit_in = None
            for p in range(fi):
                w = None
                for ww in range(n + k):
                    if self.sel[k][p][ww] in model_set:
                        w = ww
                        break
                ins.append(f"x_{w}" if w < n else f"t_{w - n}")
                if wire_lat[w] >= ml:
                    ml = wire_lat[w]
                    crit_in = (p, w)
            wire_lat[n + k] = ml + lat
            wire_parent[n + k] = crit_in
            area += ar
            gates.append((f"t_{k}", nm, tuple(ins)))
        outs = []
        out_wires = []
        max_out_lat = 0
        for j in range(n):
            w = next(ww for ww in range(n + G) if self.out_sel[j][ww] in model_set)
            outs.append(f"x_{w}" if w < n else f"t_{w - n}")
            out_wires.append(w)
            if wire_lat[w] > max_out_lat:
                max_out_lat = wire_lat[w]
        res = {
            "n": n, "gates": gates, "outputs": outs,
            "area_int": area, "area_ge": area / 4.0,
            "latency_int": max_out_lat, "gate_count": G,
        }
        if include_trace:
            return res, chosen_gi, wire_lat, wire_parent, out_wires
        return res


def solve_once(n, G, target, max_area=None, max_lat=None):
    t0 = time.time()
    enc = FixedSboxSAT(n, G, target, max_area=max_area, max_lat=max_lat)
    enc.build()
    with Solver(name=SOLVER_NAME, bootstrap_with=enc.clauses) as s:
        sat = s.solve()
        if not sat:
            return None, time.time() - t0, enc.nv, len(enc.clauses)
        # Lazy exact critical-path cuts if exact latency > max_lat due to floor quantization
        while True:
            ms = set(l for l in s.get_model() if l > 0)
            dec, chosen_gi, wire_lat, wire_parent, out_wires = enc.decode(ms, include_trace=True)
            if max_lat is None or dec["latency_int"] <= max_lat:
                return dec, time.time() - t0, enc.nv, len(enc.clauses)
            seen_end = set()
            for w_end in out_wires:
                if w_end >= n and wire_lat[w_end] > max_lat and w_end not in seen_end:
                    seen_end.add(w_end)
                    path_lits = []
                    cur = w_end - n
                    while True:
                        path_lits.append(-enc.g_type[cur][chosen_gi[cur]])
                        cp = wire_parent[n + cur]
                        if cp is None or cp[1] < n:
                            break
                        p, w = cp
                        path_lits.append(-enc.sel[cur][p][w])
                        cur = w - n
                    s.add_clause(path_lits)
            if not s.solve():
                return None, time.time() - t0, enc.nv, len(enc.clauses)


def main():
    ap = argparse.ArgumentParser(description="Exact SAT+CEGAR synthesizer for GF(2^3)/GF(2^4) normal-basis inversions over G_19.")
    ap.add_argument("--target", choices=["gf8_nb", "gf16_nb"], required=True, help="Target inversion mapping")
    ap.add_argument("--gates", type=int, required=True, help="Exact gate count G")
    ap.add_argument("--area", type=int, default=None, help="Area upper bound in quarter-GE (e.g. 38 = 9.50 GE)")
    ap.add_argument("--lat", type=int, default=None, help="Delay upper bound in millipicoseconds (e.g. 6753 = 6.753 ps)")
    ap.add_argument("--descend", choices=["none", "area", "lat"], default="none", help="Iteratively tighten area or delay")
    args = ap.parse_args()

    n, tbl = (3, gf8_nb_inv_table()) if args.target == "gf8_nb" else (4, gf16_nb_inv_table())
    cur_a, cur_t = args.area, args.lat
    while True:
        dec, dt, nv, nc = solve_once(n, args.gates, tbl, max_area=cur_a, max_lat=cur_t)
        if dec is None:
            print(f"[UNSAT] {args.target} G={args.gates} A<={cur_a} T<={cur_t} "
                  f"({dt:.2f}s, vars={nv}, clauses={nc})", flush=True)
            break
        print(f"[SAT] {args.target} G={args.gates} Area={dec['area_int']} ({dec['area_ge']:.2f} GE) "
              f"Lat={dec['latency_int']} ({dec['latency_int']/1000:.3f} ps) ({dt:.2f}s)", flush=True)
        for gid, op, ins in dec["gates"]:
            print(f"  {gid} = {op}({', '.join(ins)})", flush=True)
        print(f"  Outputs: {dec['outputs']}", flush=True)
        if args.descend == "area":
            cur_a = dec["area_int"] - 1
        elif args.descend == "lat":
            cur_t = dec["latency_int"] - 1
        else:
            break


if __name__ == "__main__":
    main()
