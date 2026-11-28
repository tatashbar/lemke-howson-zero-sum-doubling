"""Goldfarb cube as described by Amenta and Ziegler (Section 4.3, p. 16-17), fed into the doubling.

Gol'_d:  0 <= x_1 <= 1;  eps x_1 <= x_2 <= 1 - eps x_1;
         eps (x_j - gam x_{j-1}) <= x_{j+1} <= 1 - eps (x_j - gam x_{j-1})   (2 <= j < d),   0 < 4 gam < eps < 1/2.
Their Theorem 4.4 (Goldfarb): the projection to (x_{d-1}, x_d) has 2^d vertices.
Here (exact rationals, eps = 1/3, gam = 1/16):
  1. vertices of Gol'_d and of its shadow (count); number of pieces of  max_x [x_d + t x_{d-1}],  t real;
  2. the parametrised zero-sum game  G - t 1 b^T  with  val(t) = - max_x [x_d + (t - s) x_{d-1}]  (constraints
     as exact penalties over the simplex conv(0, d e_1, ..., d e_d); shift s so that all breakpoints are > 2);
     l = pieces of val on [2, inf); the doubled game of Theorem 1; Lemke-Howson from every label.
usage: python goldfarb_check.py DMAX"""
import sys
from fractions import Fraction as F
from itertools import combinations

import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "program_C_third"))
from lh_verify import lemke_howson, solve_square   # noqa: E402
from check_param import pieces                      # noqa: E402
from check_doubling import val_pieces, doubled      # noqa: E402

EPS, GAM = F(1, 3), F(1, 16)


def cube(d):
    cons = []                                        # (a, beta):  a.x <= beta
    def unit(j, v=1):
        a = [F(0)] * d
        a[j] = F(v)
        return a
    cons.append((unit(0, -1), F(0)))
    cons.append((unit(0), F(1)))
    for j in range(1, d):                            # variable x_{j+1} (0-based index j)
        low = [F(0)] * d                             # eps (x_j - gam x_{j-1}) - x_{j+1} <= 0
        low[j - 1] = EPS
        if j >= 2:
            low[j - 2] = -EPS * GAM
        up = list(low)
        low[j] = F(-1)
        up[j] = F(1)                                 # x_{j+1} + eps(...) <= 1
        cons.append((low, F(0)))
        cons.append((up, F(1)))
    return cons


def vertices(cons, d):
    out = set()
    for pick in combinations(range(len(cons)), d):
        x = solve_square([cons[q][0] for q in pick], [cons[q][1] for q in pick])
        if x is None:
            continue
        if all(sum(a[i] * x[i] for i in range(d)) <= beta for a, beta in cons):
            out.add(tuple(x))
    return out


def hull_count(pts):
    pts = sorted(set(pts))
    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    lower, upper = [], []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    return len(lower) + len(upper) - 2


if __name__ == "__main__":
    for d in range(2, int(sys.argv[1]) + 1):
        cons = cube(d)
        V = vertices(cons, d)
        shadow = hull_count([(v[d - 2], v[d - 1]) for v in V])
        # breakpoints of max_x [x_d + t x_{d-1}] over all real t
        lines = sorted(set((v[d - 2], v[d - 1]) for v in V))
        bps = [(c2 - c1) / (g1 - g2) for (g1, c1), (g2, c2) in combinations(lines, 2) if g1 != g2]
        tmax = max(abs(t) for t in bps)
        s = int(tmax) + 5
        chain = pieces([(g, c - g * s) for g, c in lines])             # pieces on t >= -s, i.e. all of them
        Gam = 10 ** (3 * d) * (2 * s + 2)
        P = [[0] * d] + [[d if i == k else 0 for i in range(d)] for k in range(d)]
        rows = [[-Pk[d - 1] for Pk in P]]
        for a, beta in cons:
            rows.append([-Pk[d - 1] + Gam * (sum(a[i] * Pk[i] for i in range(d)) - beta) for Pk in P])
        b = [Pk[d - 2] for Pk in P]
        G = [[rows[i][k] + s * b[k] for k in range(d + 1)] for i in range(len(rows))]   # val_G(t) = val(t - s)
        ell = val_pieces(G, b)
        Q = doubled(G, b)
        L = [lemke_howson(Q, lab)[0] for lab in range(len(Q) + len(Q[0]))]
        print(f"d = {d}: {len(V)} vertices; shadow on (x_(d-1), x_d): {shadow} vertices (2^d = {2 ** d}); pieces of the "
              f"parametric value over all t: {chain}; game G {len(G)}x{len(G[0])}: l = {ell}; doubled game "
              f"{len(Q)}x{len(Q[0])}: fewest pivots over row labels {min(L[:len(Q)])}, over column labels "
              f"{min(L[len(Q):])}, most {max(L)}", flush=True)
