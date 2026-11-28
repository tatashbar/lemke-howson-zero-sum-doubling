"""Reading of the whole manuscript (28 Nov 2026): a test of Theorem 2 of the manuscript on small games,
INCLUDING degenerate ones (small integer entries), where the package's lexicographic rule is in use.

For a random m x n zero-sum game M and every label k:
  ell = number of linear pieces on [0, inf) of the parametric value function (V_k for a row label, -W_j for a
        column label, computed as V of the game -M^T), obtained here from the vertices of
        R = {(x, v): x in simplex, v <= (x^T M)_j for all j}  as the upper envelope of the lines v + lambda x_k
        (this is the parametric-OBJECTIVE form of the same programme; exact rationals);
  L   = number of pivots of the package's Lemke-Howson (lh_verify.lemke_howson, lexicographic ratio test).
Theorem 2 says L >= ell - 2.  Reported: the number of paths, the smallest L - (ell - 2), how many paths had ties.
usage: python check_param.py TRIALS SEED LOW HIGH   (entries uniform integers in [LOW, HIGH])"""
import sys
import random
from fractions import Fraction as F
from itertools import combinations

import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "program_C_third"))
from lh_verify import lemke_howson, solve_square  # noqa: E402


def vertices_R(M):
    m, n = len(M), len(M[0])
    # unknowns x_1..x_m, v.  Equality sum x = 1.  Inequalities: x_i >= 0 (m), v - (x^T M)_j <= 0 (n).
    cons = [([int(q == i) for q in range(m)] + [0], 0) for i in range(m)]
    cons += [([-M[i][j] for i in range(m)] + [1], 0) for j in range(n)]
    out = set()
    for pick in combinations(range(m + n), m):
        rows = [[1] * m + [0]] + [cons[q][0] for q in pick]
        z = solve_square(rows, [1] + [0] * m)
        if z is None:
            continue
        x, v = z[:m], z[m]
        if any(t < 0 for t in x):
            continue
        if any(v > sum(x[i] * M[i][j] for i in range(m)) for j in range(n)):
            continue
        out.add((tuple(x), v))
    return out


def pieces(lines):
    """Number of linear pieces on [0, inf) of max over lines (slope, intercept)."""
    lines = sorted(set(lines))
    cand = {F(0)}
    for (g1, c1), (g2, c2) in combinations(lines, 2):
        if g1 != g2:
            lam = (c2 - c1) / (g1 - g2)
            if lam > 0:
                cand.add(lam)
    pts = sorted(cand)
    probes = [(pts[i] + pts[i + 1]) / 2 for i in range(len(pts) - 1)] + [pts[-1] + 1]
    slopes = []
    for lam in probes:
        best = max(c + g * lam for g, c in lines)
        g = max(g for g, c in lines if c + g * lam == best)
        if not slopes or slopes[-1] != g:
            slopes.append(g)
    return len(slopes)


if __name__ == "__main__":
    trials, seed, lo, hi = (int(v) for v in sys.argv[1:5])
    rnd = random.Random(seed)
    paths = tied = 0
    worst = None
    maxell = 0
    for _ in range(trials):
        m, n = rnd.randint(2, 4), rnd.randint(2, 4)
        M = [[rnd.randint(lo, hi) for _ in range(n)] for _ in range(m)]
        Mt = [[-M[i][j] for i in range(m)] for j in range(n)]
        VR, VC = vertices_R(M), vertices_R(Mt)
        for k in range(m + n):
            if k < m:
                ell = pieces([(x[k], v) for x, v in VR])
            else:
                ell = pieces([(y[k - m], v) for y, v in VC])
            L, ties, _, _ = lemke_howson(M, k)
            paths += 1
            tied += ties > 0
            maxell = max(maxell, ell)
            slack = L - (ell - 2)
            if worst is None or slack < worst[0]:
                worst = (slack, M, k, L, ell)
            assert slack >= 0, ("THEOREM 2 VIOLATED", M, k, L, ell)
    print(f"entries in [{lo}, {hi}]: {trials} games, {paths} paths, {tied} with ties; largest ell {maxell}; "
          f"smallest L - (ell - 2) = {worst[0]} (L = {worst[3]}, ell = {worst[4]}); no violation of Theorem 2")
