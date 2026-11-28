"""Reading of the whole manuscript, third part (28 Nov 2026): is the doubling of the manuscript GENERIC?

General statement under test (Proposition G; Theorem 1 of the paper).  G is an r x c matrix,
b a vector on the columns, ell = number of linear pieces of  val(t) = value of the zero-sum game G - t 1 b^T
on [2, infinity).  With C = 20 (max|G| + max|b|), sigma = -b - C 1 and
        Q = [[G, 1 sigma^T], [1 sigma^T, G]]          (2r x 2c)
the claim is: for EVERY row label k, V_k has at least ell + 1 pieces; for EVERY column label j, -W_j has at
least ell pieces; hence (Theorem 2) every Lemke-Howson path has at least ell - 2 pivots (ell - 1 for rows).

For each instance this program computes, in exact rational arithmetic,
  ell          from the vertices of the column player's polyhedron of G (own code, check_param.vertices_R),
  the pieces   of V_k and -W_j for all 2r + 2c labels of Q (same code), when 2r + 2c <= PIECE_LIMIT,
  the pivots   of Lemke-Howson from all 2r + 2c labels (the package's lh_verify.lemke_howson).
Families:
  poly R     G is (R+1) x 2: tangent lines of a parabola (a polygon); b = (0, 1); ell = R + 1 expected
  polyT R    the transpose situation: G is 2 x (R+1), b increasing
  rand       random integer G of shape between 2 x 2 and 4 x 4, random b
  adsulp N   the matrix of the manuscript plus random integer noise (not triangular, not rank one)
usage: python check_doubling.py FAMILY ARG TRIALS SEED"""
import sys
import random
from fractions import Fraction as F

from check_param import vertices_R, pieces
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "program_C_third"))
from lh_verify import lemke_howson  # noqa: E402

PIECE_LIMIT = 10
T1 = 2


def val_pieces(G, b):
    r, c = len(G), len(G[0])
    Mt = [[-G[i][j] for i in range(r)] for j in range(c)]          # column player's polyhedron of G
    lines = []
    for y, v in vertices_R(Mt):                                    # u = -v >= (G y)_i
        by = sum(b[j] * y[j] for j in range(c))
        lines.append((by, v + T1 * by))                            # -(u - t b.y) at t = T1 + tau
    return pieces(lines)


def doubled(G, b):
    r, c = len(G), len(G[0])
    B = max(abs(v) for row in G for v in row) + max(abs(v) for v in b)
    C = 20 * B
    sig = [-bj - C for bj in b]
    return [list(G[i]) + sig for i in range(r)] + [sig + list(G[i]) for i in range(r)]


def test(G, b, name):
    r, c = len(G), len(G[0])
    ell = val_pieces(G, b)
    Q = doubled(G, b)
    m, n = 2 * r, 2 * c
    L = [lemke_howson(Q, k)[0] for k in range(m + n)]
    ties = sum(lemke_howson(Q, k, check=False)[1] > 0 for k in range(m + n)) if m + n <= 12 else -1
    ok = min(L[:m]) >= ell - 1 and min(L[m:]) >= ell - 2
    pr = pc = None
    if m + n <= PIECE_LIMIT:
        VR = vertices_R(Q)
        VC = vertices_R([[-Q[i][j] for i in range(m)] for j in range(n)])
        pr = [pieces([(x[k], v) for x, v in VR]) for k in range(m)]
        pc = [pieces([(y[j], v) for y, v in VC]) for j in range(n)]
        ok = ok and min(pr) >= ell + 1 and min(pc) >= ell
    return ell, L[:m], L[m:], pr, pc, ok, ties


def fam_poly(R):
    G = [[-i * i, 2 * i * R - i * i] for i in range(R + 1)]
    return G, [0, 1]


def fam_polyT(R, rnd):
    # 2 x (R+1): column j is the point (j, j^2) scaled; b increasing
    G = [[j * j, -2 * j * R + j * j] for j in range(R + 1)]
    G = [[G[j][i] for j in range(R + 1)] for i in range(2)]
    b = [rnd.randint(1, 3) * (j + 1) for j in range(R + 1)]
    return G, b


def fam_adsul_noise(n, rnd, p=3):
    A = [[2 * p ** (i + j) if j > i else (p ** (2 * i) if j == i else 0) for j in range(1, n + 1)]
         for i in range(1, n + 1)]
    G = [[A[i][j] + rnd.randint(-2, 2) for j in range(n)] for i in range(n)]
    b = [2 * p ** j + rnd.randint(-1, 1) for j in range(1, n + 1)]
    return G, b


if __name__ == "__main__":
    fam, arg, trials, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    rnd = random.Random(seed)
    bad = 0
    tot = 0
    summary = []
    for tr in range(trials):
        if fam == "poly":
            G, b = fam_poly(arg)
        elif fam == "polyT":
            G, b = fam_polyT(arg, rnd)
        elif fam == "adsulp":
            G, b = fam_adsul_noise(arg, rnd)
        else:
            r, c = rnd.randint(2, 4), rnd.randint(2, 4)
            G = [[rnd.randint(-arg, arg) for _ in range(c)] for _ in range(r)]
            b = [rnd.randint(1, arg) for _ in range(c)]
        ell, Lr, Lc, pr, pc, ok, ties = test(G, b, fam)
        tot += 1
        bad += not ok
        summary.append((ell, min(Lr), min(Lc), None if pr is None else min(pr), None if pc is None else min(pc)))
        if not ok or trials <= 6:
            print(f"{fam} {arg} #{tr}: G {len(G)}x{len(G[0])}, ell = {ell}; LH rows {Lr}; LH cols {Lc}; "
                  f"pieces rows {pr}; pieces cols {pc}; {'OK' if ok else 'COUNTEREXAMPLE'}", flush=True)
            if not ok:
                print("   G =", G, "b =", b)
    if trials > 6:
        from collections import Counter
        hist = Counter(s[0] for s in summary)
        slackL = min(min(s[1] - (s[0] - 1), s[2] - (s[0] - 2)) for s in summary)
        withp = [s for s in summary if s[3] is not None]
        slackp = min(min(s[3] - (s[0] + 1), s[4] - s[0]) for s in withp) if withp else None
        print(f"{fam} {arg}: {tot} instances, ell distribution {dict(sorted(hist.items()))}; counterexamples {bad}; "
              f"smallest margin of the pivot counts {slackL}; piece counts checked on {len(withp)} instances, "
              f"smallest margin {slackp}")
