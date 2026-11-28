"""Independent exact check of Lemke-Howson path lengths on the zero-sum games Q_n.

Written from the textbook description of the algorithm (complementary pivoting on the two best-response
polytopes; von Stengel, Handbook of Game Theory vol. 3, ch. 45; Savani and von Stengel, Econometrica 2006),
with Python Fractions throughout. It does not import or copy the two earlier implementations.

The algorithm, as implemented here.  M is the m x n payoff matrix of the row player; the game is (M, -M).
Positive matrices A1 = M + c1 and B1 = -M + c2 (constants added to all entries; this does not change best
replies). Polytopes
    P = { x >= 0 : B1^T x <= 1 }   (labels: i if x_i = 0, m+j if column inequality j is tight)
    Q = { y >= 0 : A1 y  <= 1 }   (labels: m+j if y_j = 0, i if row inequality i is tight)
Start at (0, 0), which has all m+n labels. Drop label k: bring the variable with label k into the basis of its
tableau. Minimum-ratio test (lexicographic, on the columns of the initial slack basis) picks the leaving
variable; its label is now duplicate, so the variable with the same label enters in the other tableau; repeat
until the leaving variable has label k. One pivot = one entering/leaving exchange = one edge of P or of Q.

Checks made at every pivot (exact): both points feasible, and every label other than k present.
At the end: the normalised pair is a Nash equilibrium of the original zero-sum matrix M.
A "tie" is a ratio test whose minimum ratio is attained in more than one row.

Second, pivot-free check (small n): enumerate all vertices of P and Q, build the graph of k-almost completely
labelled vertex pairs, and walk it from (0, 0); its length must equal the pivot count.

Usage:  python lh_verify.py NMAX            table for n = 1..NMAX (all 4n starting labels)
        python lh_verify.py brute NMAX      also the pivot-free check for n = 1..NMAX (NMAX <= 3 is cheap)
"""
import sys
import itertools
from fractions import Fraction as F


def game(n, p=3):
    """The 2n x 2n matrix Q_n = [[A, 1 sigma^T], [1 sigma^T, A]]."""
    A = [[2 * p ** (i + j) if j > i else (p ** (2 * i) if j == i else 0) for j in range(1, n + 1)]
         for i in range(1, n + 1)]
    b = [2 * p ** j for j in range(1, n + 1)]
    C = 16 * p ** (2 * n + 2)
    sigma = [-bj - C for bj in b]
    return [A[i] + sigma for i in range(n)] + [sigma + A[i] for i in range(n)]


class Tableau:
    """rows: constraints; columns: structural variables, then slacks, then right-hand side."""

    def __init__(self, coeff):                    # coeff: list of rows, one per constraint
        self.r = len(coeff)
        self.c = len(coeff[0])
        self.T = [[F(v) for v in row] + [F(int(i == q)) for q in range(self.r)] + [F(1)]
                  for i, row in enumerate(coeff)]
        self.basis = [self.c + i for i in range(self.r)]      # slack variables basic
        self.ties = 0

    def pivot(self, enter):
        """Bring variable `enter` into the basis; return the leaving variable."""
        T, r, c = self.T, self.r, self.c
        cand = [i for i in range(r) if T[i][enter] > 0]
        assert cand, "unbounded ray: cannot happen with positive matrices"
        ratios = [T[i][-1] / T[i][enter] for i in cand]
        mn = min(ratios)
        if sum(1 for q in ratios if q == mn) > 1:
            self.ties += 1
        # lexicographic rule: compare (rhs, slack columns) / pivot entry
        best = min(cand, key=lambda i: [T[i][-1] / T[i][enter]] + [T[i][c + q] / T[i][enter] for q in range(r)])
        piv = T[best][enter]
        T[best] = [v / piv for v in T[best]]
        for i in range(r):
            if i != best and T[i][enter] != 0:
                f = T[i][enter]
                T[i] = [a - f * b for a, b in zip(T[i], T[best])]
        leave = self.basis[best]
        self.basis[best] = enter
        return leave

    def values(self):
        v = [F(0)] * (self.c + self.r)
        for i, var in enumerate(self.basis):
            v[var] = self.T[i][-1]
        return v


def lemke_howson(M, k, check=True):
    """Return (number of pivots, ties, x, y) for missing label k (0..m-1 rows, m..m+n-1 columns)."""
    m, n = len(M), len(M[0])
    lo = min(min(r) for r in M)
    hi = max(max(r) for r in M)
    A1 = [[M[i][j] - lo + 1 for j in range(n)] for i in range(m)]          # row player, positive
    B1 = [[hi + 1 - M[i][j] for j in range(n)] for i in range(m)]          # column player (-M shifted)
    TP = Tableau([[B1[i][j] for i in range(m)] for j in range(n)])         # n constraints, variables x then s
    TQ = Tableau([[A1[i][j] for j in range(n)] for i in range(m)])         # m constraints, variables y then r
    lab_P = list(range(m)) + [m + j for j in range(n)]                     # label of each variable of TP
    lab_Q = [m + j for j in range(n)] + list(range(m))                     # label of each variable of TQ
    var_P = {lab: v for v, lab in enumerate(lab_P)}
    var_Q = {lab: v for v, lab in enumerate(lab_Q)}
    in_P = k < m
    enter = var_P[k] if in_P else var_Q[k]
    pivots = 0
    while True:
        tab = TP if in_P else TQ
        leave = tab.pivot(enter)
        pivots += 1
        lab = (lab_P if in_P else lab_Q)[leave]
        if check:
            vp, vq = TP.values(), TQ.values()
            assert all(v >= 0 for v in vp) and all(v >= 0 for v in vq)
            have = {lab_P[v] for v in range(m + n) if vp[v] == 0} | {lab_Q[v] for v in range(m + n) if vq[v] == 0}
            assert have >= set(range(m + n)) - {k}, "not almost completely labelled"
        if lab == k:
            break
        in_P = not in_P
        enter = (var_P if in_P else var_Q)[lab]
    vp, vq = TP.values(), TQ.values()
    x = vp[:m]
    y = vq[:n]
    sx, sy = sum(x), sum(y)
    x = [v / sx for v in x]
    y = [v / sy for v in y]
    if check:                                                              # equilibrium of the ORIGINAL matrix
        rows = [sum(M[i][j] * y[j] for j in range(n)) for i in range(m)]
        cols = [sum(M[i][j] * x[i] for i in range(m)) for j in range(n)]
        val = sum(x[i] * rows[i] for i in range(m))
        assert max(rows) == val == min(cols), "end point is not an equilibrium"
    return pivots, TP.ties + TQ.ties, x, y


# ---------------------------------------------------------------- pivot-free check for small n
def solve_square(rows, rhs):
    """Exact solution of a square system, or None if singular."""
    d = len(rows)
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


def vertices(coeff, d, own, other):
    """Vertices of { z >= 0 in R^d : coeff z <= 1 }. Constraint q < d is z_q >= 0 (label own[q]);
    constraint d + i is row i of coeff (label other[i]). Returns {frozenset(labels): point};
    asserts that the polytope is simple (every vertex lies on exactly d inequalities)."""
    cons = [([int(q == t) for t in range(d)], 0) for q in range(d)] + [(list(r), 1) for r in coeff]
    labels = list(own) + list(other)
    out = {}
    for pick in itertools.combinations(range(len(cons)), d):
        z = solve_square([cons[q][0] for q in pick], [cons[q][1] for q in pick])
        if z is None or any(v < 0 for v in z):
            continue
        if any(sum(c * v for c, v in zip(r, z)) > 1 for r in coeff):
            continue
        tight = [q for q in range(len(cons)) if sum(c * v for c, v in zip(cons[q][0], z)) == cons[q][1]]
        assert len(tight) == d, "degenerate vertex"
        out[frozenset(labels[q] for q in tight)] = tuple(z)
    return out


def brute_lengths(M):
    """Path lengths for all labels by walking the graph of almost completely labelled vertex pairs."""
    m, n = len(M), len(M[0])
    lo = min(min(r) for r in M)
    hi = max(max(r) for r in M)
    A1 = [[M[i][j] - lo + 1 for j in range(n)] for i in range(m)]
    B1 = [[hi + 1 - M[i][j] for j in range(n)] for i in range(m)]
    VP = vertices([[B1[i][j] for i in range(m)] for j in range(n)], m, range(m), range(m, m + n))
    VQ = vertices(A1, n, range(m, m + n), range(m))
    allL = frozenset(range(m + n))
    res = []
    for k in range(m + n):
        need = allL - {k}

        def nbrs(node):
            lp, lq = node
            out = []
            for l2 in VP:
                if len(l2 & lp) == m - 1 and (l2 | lq) >= need:
                    out.append((l2, lq))
            for l2 in VQ:
                if len(l2 & lq) == n - 1 and (lp | l2) >= need:
                    out.append((lp, l2))
            return out

        start = (frozenset(range(m)), frozenset(range(m, m + n)))
        prev, cur, steps = None, start, 0
        while True:
            nb = [v for v in nbrs(cur) if v != prev]
            if not nb:
                break
            assert len(nb) == 1, "path is not unique"
            prev, cur = cur, nb[0]
            steps += 1
        assert (cur[0] | cur[1]) == allL and cur != start
        res.append(steps)
    return res, len(VP), len(VQ)


if __name__ == "__main__":
    brute = sys.argv[1] == "brute"
    nmax = int(sys.argv[2] if brute else sys.argv[1])
    print("n | size | bound 2^(n-1)-2 | rows of block 1 | columns of block 1 | min | max | ties | block 2 equal"
          " | pivot-free check")
    for n in range(1, nmax + 1):
        M = game(n)
        N = 2 * n
        out = [lemke_howson(M, k) for k in range(2 * N)]
        L = [o[0] for o in out]
        ties = sum(o[1] for o in out)
        same = L[:n] == L[n:N] and L[N:N + n] == L[N + n:]
        extra = "-"
        if brute:
            bl, nvp, nvq = brute_lengths(M)
            extra = ("agrees" if bl == L else "DISAGREES %s" % bl) + f" (both polytopes simple; {nvp} and {nvq} vertices)"
        print(f"{n} | {N}x{N} | {max(2 ** (n - 1) - 2, 0)} | {L[:n]} | {L[N:N + n]} | {min(L)} | {max(L)} | {ties} "
              f"| {same} | {extra}", flush=True)
