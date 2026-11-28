"""Murty at the source (28 Nov 2026).  Exact rational arithmetic throughout.

Part A  Murty, book Chapter 6, Theorem 6.1: the line  q~(n) - gamma e  meets the interior of every one of the
        2^n complementary cones of M~(n) (lower triangular, ones on the diagonal, twos below), in the order
        of his sequence (6.2), on the intervals gamma <= 2, [2r, 2r + 2], gamma >= 2^(n+1) - 2.
Part B  Murty 1980, Theorem: for  min c z,  w - M~ z = q~ - lambda e,  w, z >= 0,  c = (4^(n-1), ..., 4, 1),
        the complementary basic vector of Part A is optimal on its interval, all relative costs are strictly
        positive, and the slope of the optimum value increases strictly: 2^n intervals.
Part C  Dictionary with the manuscript (A = D U D, U = M~^T, D = diag(p^i), b = 2 D 1, p = 3): for every
        nonempty S, xi = D u_S solves the complementarity system of M~ with right-hand side
        alpha_S pi - 2 t_S e  (pi_i = p^-i), strictly, with z-support S; and the supports, ordered along that
        line, are compared with Murty's sequence.
Part D  Murty's example fed into the manuscript's theorems.  The dual of Part B is the parametric-cost
        programme  g(lambda) = min { (q~ - lambda e).rho : U rho <= c, rho >= 0 }.  It is written as a
        parametrised zero-sum game G - t 1 b^T over a simplex containing the polytope (exact penalty for the
        constraints), with the apex coordinate proportional to 1.rho.  Then: (D1) Theorem 2, one label: the
        pieces of -W for the apex column and the Lemke-Howson path with that missing label; (D2) Theorem 1:
        the number l of pieces of val on [2, inf), the doubled game, Lemke-Howson from every label.
usage: python murty_check.py NMAX_ABC NMAX_D"""
import sys
from fractions import Fraction as F
from itertools import combinations

import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "program_C_third"))
from lh_verify import lemke_howson          # noqa: E402
from check_param import vertices_R, pieces  # noqa: E402
from check_doubling import val_pieces, doubled  # noqa: E402


def solve(rows, rhs):
    d = len(rows)
    if d == 0:
        return []
    a = [[F(v) for v in r] + [F(t)] for r, t in zip(rows, rhs)]
    for c in range(d):
        pr = next((r for r in range(c, d) if a[r][c] != 0), None)
        if pr is None:
            return None
        a[c], a[pr] = a[pr], a[c]
        pv = a[c][c]
        a[c] = [v / pv for v in a[c]]
        for r in range(d):
            if r != c and a[r][c] != 0:
                f = a[r][c]
                a[r] = [u - f * w for u, w in zip(a[r], a[c])]
    return [a[r][-1] for r in range(d)]


def Mt(n):
    return [[1 if i == j else (2 if j < i else 0) for j in range(n)] for i in range(n)]


def murty_seq(n):
    """z-supports (0-based) of Murty's sequence V_0, ..., V_{2^n - 1}, formula (6.2)."""
    if n == 1:
        return [frozenset(), frozenset([0])]
    prev = [frozenset(j + 1 for j in S) for S in murty_seq(n - 1)]
    return prev + [S | {0} for S in reversed(prev)]


def comp_solution(M, q, Z):
    """complementary basic solution of w - M z = q with z basic on Z, w basic elsewhere (or None)."""
    n = len(M)
    Z = sorted(Z)
    zz = solve([[M[i][j] for j in Z] for i in Z], [-q[i] for i in Z])
    if zz is None:
        return None
    z = [F(0)] * n
    for j, v in zip(Z, zz):
        z[j] = v
    w = [q[i] + sum(M[i][j] * z[j] for j in range(n)) for i in range(n)]
    for i in Z:
        w[i] = F(0)
    return w, z


def part_AB(n):
    M = Mt(n)
    qt = [F(2 ** (n - i)) for i in range(n)]            # (2^n, ..., 2)
    c = [F(4 ** (n - 1 - j)) for j in range(n)]         # costs of z
    seq = murty_seq(n)
    assert len(set(seq)) == 2 ** n
    slopes = []
    for r, Z in enumerate(seq):
        lo = None if r == 0 else F(2 * r)
        hi = None if r == 2 ** n - 1 else F(2 * r + 2)
        for gam in ([F(2 * r + 1)] + ([lo] if lo is not None else [F(-5)]) + ([hi] if hi is not None else [F(2 ** (n + 2))])):
            q = [qt[i] - gam for i in range(n)]
            w, z = comp_solution(M, q, Z)
            assert all(v >= 0 for v in w) and all(v >= 0 for v in z), ("A fails", n, r)
            if gam == 2 * r + 1:                        # interior point: strictly inside the cone
                assert all(z[j] > 0 for j in Z) and all(w[i] > 0 for i in range(n) if i not in Z), ("A interior", n, r)
        # Part B: dual prices pi (pi_i = 0 off Z; -sum_{i in Z} pi_i M_ij = c_j for j in Z)
        Zs = sorted(Z)
        pz = solve([[-M[i][j] for i in Zs] for j in Zs], [c[j] for j in Zs])
        pi = [F(0)] * n
        for i, v in zip(Zs, pz):
            pi[i] = v
        assert all(pi[i] < 0 for i in Zs), ("B: relative cost of a nonbasic w not positive", n, r)
        assert all(c[j] + sum(pi[i] * M[i][j] for i in Zs) > 0 for j in range(n) if j not in Z), ("B: z", n, r)
        slopes.append(-sum(pi))                         # d f / d lambda = pi . b*, b* = -e
    assert all(slopes[r] < slopes[r + 1] for r in range(len(slopes) - 1)), ("B: slopes", n)
    return len(seq)


def part_C(n, p=3):
    A = [[2 * p ** (i + j) if j > i else (p ** (2 * i) if j == i else 0) for j in range(1, n + 1)]
         for i in range(1, n + 1)]
    M = Mt(n)
    assert all(A[i][j] == p ** (i + 1) * M[j][i] * p ** (j + 1) for i in range(n) for j in range(n))   # A = D M~^T D
    pi = [F(1, p ** (i + 1)) for i in range(n)]
    out = []
    for size in range(1, n + 1):
        for S in combinations(range(n), size):
            k = len(S)
            sol = solve([[A[i][j] for j in S] + [-1] for i in S] + [[1] * k + [0]], [0] * k + [1])
            u = [F(0)] * n
            for q_, i in enumerate(S):
                u[i] = sol[q_]
            al = sol[-1]
            t = sum(p ** (i + 1) * u[i] for i in range(n))
            xi = [p ** (i + 1) * u[i] for i in range(n)]
            q = [al * pi[i] - 2 * t for i in range(n)]
            w = [q[i] + sum(M[i][j] * xi[j] for j in range(n)) for i in range(n)]
            assert all(w[i] == 0 for i in S) and all(w[i] > 0 for i in range(n) if i not in S)
            assert all(xi[i] > 0 for i in S)
            out.append((al / (2 * t), frozenset(S)))
    out.sort(reverse=True)                               # decreasing kappa = increasing "gamma"
    order = [S for _, S in out]
    return order == murty_seq(n)[1:], len({k for k, _ in out}) == len(out)


def murty_game(n):
    """(G, b, apex column) : val(t) = min over the simplex of  q~.rho + Gamma * violation - t 1.rho."""
    U = [[Mt(n)[j][i] for j in range(n)] for i in range(n)]
    qt = [2 ** (n - i) for i in range(n)]
    c = [4 ** (n - 1 - j) for j in range(n)]
    cmax = 4 ** (n - 1)
    R = 4 * n * cmax
    Gam = n * 4 ** (n + 1)
    P = [[R * (n * (1 if i == j else 0) - 1) for i in range(n)] for j in range(n)] + [[R] * n]   # base, apex
    rows = []
    for Pk_fun in ([lambda rho: sum(qt[i] * rho[i] for i in range(n))]
                   + [lambda rho, i=i: sum(qt[j] * rho[j] for j in range(n)) + Gam * (sum(U[i][j] * rho[j] for j in range(n)) - c[i]) for i in range(n)]
                   + [lambda rho, i=i: sum(qt[j] * rho[j] for j in range(n)) - Gam * rho[i] for i in range(n)]):
        rows.append([Pk_fun(Pk) for Pk in P])
    b = [sum(Pk) for Pk in P]                            # 1.rho at the vertices: 0 on the base, nR at the apex
    return rows, b, n


def part_D(n):
    G, b, apex = murty_game(n)
    m, k = len(G), len(G[0])
    # D1: Theorem 2 for the apex column of G itself
    VC = vertices_R([[-G[i][j] for i in range(m)] for j in range(k)])
    pw = pieces([(y[apex], v) for y, v in VC])
    L1 = lemke_howson(G, m + apex)[0]
    # D2: Theorem 1
    ell = val_pieces(G, b)
    Q = doubled(G, b)
    L = [lemke_howson(Q, lab)[0] for lab in range(len(Q) + len(Q[0]))]
    return pw, L1, ell, min(L[:len(Q)]), min(L[len(Q):]), max(L), (m, k), (len(Q), len(Q[0]))


if __name__ == "__main__":
    nabc, nd = int(sys.argv[1]), int(sys.argv[2])
    for n in range(2, nabc + 1):
        cnt = part_AB(n)
        same, distinct = part_C(n)
        print(f"n = {n}: A, B: all {cnt} complementary vectors on Murty's intervals, in his order; relative costs "
              f"strictly positive; slopes strictly increasing.  C (p = 3): all {2 ** n - 1} supports strictly "
              f"complementary; kappa distinct: {distinct}; order along the line equals Murty's order: {same}", flush=True)
    for n in range(2, nd + 1):
        pw, L1, ell, lr, lc, lmax, sz, szq = part_D(n)
        print(f"n = {n}: D1 game {sz[0]}x{sz[1]}: pieces of -W for the apex column {pw} (2^n = {2 ** n}); LH path "
              f"with that missing label {L1} pivots.  D2: l = {ell} (2^n - 1 = {2 ** n - 1}); doubled game "
              f"{szq[0]}x{szq[1]}: fewest pivots over row labels {lr}, over column labels {lc}, most {lmax}", flush=True)
