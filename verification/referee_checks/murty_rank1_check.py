"""Relation between Murty's triangular matrix and the rank-1 games of von Stengel (Section 8 of the paper).

Exact rational arithmetic (fractions.Fraction) only; Python standard library only.

Objects.
  Mt(n)   the n x n lower triangular matrix with ones on the diagonal and twos below it (Murty).
  A       the game matrix a_ii = p^(2i), a_ij = 2 p^(i+j) for j > i, 0 for j < i (von Stengel 2012, Theorem 1),
          with a_i = p^i, b_j = 2 p^j and D = diag(p, ..., p^n).
  LCP(q)  w = Mt z + q, w >= 0, z >= 0, w.z = 0.  On the line q = pi - gamma*e (pi_i = p^-i, e = ones) the
          solution with support S is an affine function of gamma, and "z_S > 0, w outside S > 0" holds on an
          open interval of gamma: the part of the line in the interior of the complementary cone of S.

What is checked.
  Part 1  A^T = D Mt D,  A + A^T = a b^T,  and the payoff of column c against x in A - t 1 b^T equals
          p^c ((Mt xi)_c - 2t) for xi = D x.
  Part 2  For every S: the interval of the cone of S on the line; the root of the rank-1 condition
          e.xi0(gamma) = gamma/2 on that cone (interior / endpoint / outside); every candidate point is
          re-checked as a symmetric equilibrium directly in the game (A, A^T); the symmetric equilibria are
          also found support by support without the complementarity problem and the two sets are compared;
          the order of the cones along the line is compared with the order for p = 2 (Murty's line).
  Part 3  All Nash equilibria of (A, A^T), symmetric or not: every vertex of {x >= 0, A x <= 1} (the same
          polytope serves both players because B^T = A), every completely labelled pair of nonzero vertices,
          each re-checked in the game; components by linking extreme equilibria that share a strategy.

Usage:  python referee_checks/murty_rank1_check.py [NLINE [NALL]]      (defaults 7 and 6)
  NLINE  largest n for parts 1 and 2 (p = 2, 3, 4);  NALL  largest n for part 3 with p = 2 (p = 3 is run up to
  min(NALL, 5) and p = 4 up to min(NALL, 4)).
"""
import itertools
import sys
from fractions import Fraction as F

INF = None


def Mt(n):
    return [[1 if i == j else (2 if i > j else 0) for j in range(n)] for i in range(n)]


def game(n, p):
    return [[F(p) ** (2 * i) if i == j else (2 * F(p) ** (i + j) if j > i else F(0))
             for j in range(1, n + 1)] for i in range(1, n + 1)]


def solve(M, b):
    """Exact Gaussian elimination; returns None if the matrix is singular."""
    n = len(M)
    a = [list(map(F, M[i])) + [F(b[i])] for i in range(n)]
    for c in range(n):
        piv = next((r for r in range(c, n) if a[r][c] != 0), None)
        if piv is None:
            return None
        a[c], a[piv] = a[piv], a[c]
        a[c] = [x / a[c][c] for x in a[c]]
        for r in range(n):
            if r != c and a[r][c] != 0:
                f = a[r][c]
                a[r] = [x - f * y for x, y in zip(a[r], a[c])]
    return [a[i][n] for i in range(n)]


# ------------------------------------------------------------------ part 1: the identities
def check_identities(n, p):
    A = game(n, p)
    M = Mt(n)
    D = [F(p) ** i for i in range(1, n + 1)]
    for i in range(n):
        for j in range(n):
            assert A[j][i] == D[i] * M[i][j] * D[j]                      # A^T = D Mt D
            assert A[i][j] + A[j][i] == D[i] * 2 * D[j]                  # A + A^T = a b^T
    # the column payoff formula is linear in (x, t): test it on x = e_k, t = 0 and on x = 0, t = 1
    for k in range(n):
        xi = [D[i] if i == k else F(0) for i in range(n)]
        for c in range(n):
            assert A[k][c] == D[c] * sum(M[c][j] * xi[j] for j in range(n))
    for c in range(n):
        assert -1 * 2 * D[c] == D[c] * (0 - 2 * 1)
    return True


# ------------------------------------------------------------------ part 2: the line pi - gamma e
def cone_interval(n, p, S):
    """Returns (lo, hi, z, nonempty): the open interval of gamma on which the solution with support S of
    LCP(pi - gamma e) is strictly complementary (None = infinite end), and z_i as pairs (c0, c1) meaning
    c0 + c1*gamma."""
    sig = (F(0), F(0))
    z, cons = {}, []
    for i in range(1, n + 1):
        val = (F(1, p ** i) + 2 * sig[0], F(-1) + 2 * sig[1])          # q_i + 2 * sum_{j<i} z_j
        if i in S:
            z[i] = (-val[0], -val[1])
            sig = (sig[0] + z[i][0], sig[1] + z[i][1])
            cons.append(z[i])
        else:
            cons.append(val)
    lo = hi = INF
    empty = False
    for c0, c1 in cons:
        if c1 > 0:
            b = -c0 / c1
            lo = b if lo is INF else max(lo, b)
        elif c1 < 0:
            b = -c0 / c1
            hi = b if hi is INF else min(hi, b)
        elif c0 <= 0:
            empty = True
    if empty or (lo is not INF and hi is not INF and lo >= hi):
        return None, None, z, False
    return lo, hi, z, True


def best_replies(n, p, x):
    """Directly in the game (A, A^T): support of x and the pure best replies to x (payoffs (A x)_j)."""
    A = game(n, p)
    pay = [sum(A[j][k] * x[k] for k in range(n)) for j in range(n)]
    best = max(pay)
    return (frozenset(j + 1 for j in range(n) if x[j] != 0),
            frozenset(j + 1 for j in range(n) if pay[j] == best))


def line_analysis(n, p):
    met = 0
    kinds = {"interior": 0, "endpoint": 0, "outside": 0}
    points, order, hand_ok = {}, [], True
    for r in range(n + 1):
        for S in itertools.combinations(range(1, n + 1), r):
            S = frozenset(S)
            lo, hi, z, ok = cone_interval(n, p, S)
            if ok:
                met += 1
                order.append((lo is not INF, lo, tuple(sorted(S))))
            if not S or not ok:
                continue
            c0 = sum(v[0] for v in z.values())
            c1 = sum(v[1] for v in z.values()) - F(1, 2)               # e.xi0(gamma) - gamma/2
            assert c1 != 0
            g = -c0 / c1
            inside = (lo is INF or lo < g) and (hi is INF or g < hi)
            at_end = (lo is not INF and g == lo) or (hi is not INF and g == hi)
            kind = "interior" if inside else ("endpoint" if at_end else "outside")
            kinds[kind] += 1
            if kind == "outside":
                continue
            xi0 = [z[i][0] + z[i][1] * g if i in S else F(0) for i in range(1, n + 1)]
            tot = sum(xi0[i] / F(p) ** (i + 1) for i in range(n))       # pi.xi0, the normalisation
            assert tot > 0
            x = tuple(xi0[i] / F(p) ** (i + 1) / tot for i in range(n))
            assert sum(x) == 1 and min(x) >= 0
            supp, BR = best_replies(n, p, x)
            assert supp <= BR, "candidate is not an equilibrium"
            if kind == "interior":
                assert supp == S and BR == S
            else:
                s = max(S)
                if s >= 2:
                    hand_ok &= (x[s - 2] == 0) if s - 1 in S else ((s - 1) in BR)
            points.setdefault(x, []).append(tuple(sorted(S)))
    order = [S for _, _, S in sorted(order)]
    return met, kinds, points, order, hand_ok


def symmetric_by_supports(n, p):
    """All x with (x, x) an equilibrium of (A, A^T), support by support, without the complementarity problem."""
    A = game(n, p)
    found = set()
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            y = solve([[A[i][j] for j in S] for i in S], [1] * r)      # payoffs equal on S, up to scale
            if y is None or sum(y) == 0:
                continue
            tot = sum(y)
            x = [F(0)] * n
            for k, j in enumerate(S):
                x[j] = y[k] / tot
            if min(x) < 0:
                continue
            supp, BR = best_replies(n, p, x)
            if supp <= BR:
                found.add(tuple(x))
    return found


# ------------------------------------------------------------------ part 3: all equilibria of (A, A^T)
def all_equilibria(n, p):
    A = game(n, p)
    rows = [[F(1) if j == i else F(0) for j in range(n)] for i in range(n)] + A      # x_i = 0 ; (A x)_i = 1
    rhs = [F(0)] * n + [F(1)] * n
    verts = {}
    for tight in itertools.combinations(range(2 * n), n):
        v = solve([rows[k] for k in tight], [rhs[k] for k in tight])
        if v is None:
            continue
        Av = [sum(A[i][j] * v[j] for j in range(n)) for i in range(n)]
        if min(v) < 0 or max(Av) > 1:
            continue
        verts[tuple(v)] = (frozenset(i for i in range(n) if v[i] == 0),
                           frozenset(i for i in range(n) if Av[i] == 1))
    full = frozenset(range(n))
    nz = [v for v in verts if any(v)]
    eqs = []
    for v in nz:                 # x = v: labels {i: x_i = 0} and {n+j: (A x)_j = 1}
        for u in nz:             # y = u: labels {n+j: y_j = 0} and {i: (A y)_i = 1}
            if verts[v][0] | verts[u][1] == full and verts[v][1] | verts[u][0] == full:
                x = tuple(a / sum(v) for a in v)
                y = tuple(a / sum(u) for a in u)
                pay1 = [sum(A[i][j] * y[j] for j in range(n)) for i in range(n)]
                pay2 = [sum(A[j][i] * x[i] for i in range(n)) for j in range(n)]
                assert all(x[i] == 0 or pay1[i] == max(pay1) for i in range(n))
                assert all(y[j] == 0 or pay2[j] == max(pay2) for j in range(n))
                eqs.append((x, y))
    parent = list(range(len(eqs)))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for a in range(len(eqs)):
        for b in range(a):
            if eqs[a][0] == eqs[b][0] or eqs[a][1] == eqs[b][1]:
                parent[find(a)] = find(b)
    comps = {}
    for a in range(len(eqs)):
        comps[find(a)] = comps.get(find(a), 0) + 1
    return len(verts), len(eqs), sum(1 for x, y in eqs if x == y), sorted(comps.values())


def main():
    nline = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    nall = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    print("Part 1. Identities A^T = D Mt D, A + A^T = a b^T, column payoff p^c((Mt xi)_c - 2t):")
    for p in (2, 3, 4):
        print(f"  p = {p}, n = 1..{nline}: {all(check_identities(n, p) for n in range(1, nline + 1))}")
    print("Part 2. The line pi - gamma e and the rank-1 condition e.xi0 = gamma/2")
    murty_order = {}
    for p in (2, 3, 4):
        for n in range(1, nline + 1):
            met, kinds, points, order, hand_ok = line_analysis(n, p)
            if p == 2:
                murty_order[n] = order
            direct = symmetric_by_supports(n, p)
            strict = sum(1 for x in points if len(points[x]) == 1 and
                         best_replies(n, p, x)[0] == best_replies(n, p, x)[1])
            twice = all(len(v) == 2 for x, v in points.items() if best_replies(n, p, x)[0] != frozenset({1})
                        ) if p == 2 else None
            print(f"  p = {p}, n = {n}: cones met in their interior {met} of {2 ** n}; condition met in the "
                  f"interior for {kinds['interior']} sets, at an endpoint for {kinds['endpoint']}, outside for "
                  f"{kinds['outside']}; distinct points {len(points)}, all symmetric equilibria (checked in the "
                  f"game); strict ones {strict}; same set as the direct support enumeration: "
                  f"{set(points) == direct}; order of the cones equals the order for p = 2: "
                  f"{order == murty_order[n]}"
                  + (f"; each point other than the pure strategy 1 comes from two sets: {twice}; "
                     f"statement on s - 1 holds: {hand_ok}" if p == 2 else ""))
    print("Part 3. All equilibria of (A, A^T) from the vertices of {x >= 0, A x <= 1}")
    for p, top in ((2, nall), (3, min(nall, 5)), (4, min(nall, 4))):
        for n in range(1, top + 1):
            nv, ne, nsym, sizes = all_equilibria(n, p)
            print(f"  p = {p}, n = {n}: vertices {nv} (0 included); extreme equilibria {ne}, of which symmetric "
                  f"{nsym}; components {len(sizes)}, largest {max(sizes)}")


if __name__ == "__main__":
    main()
