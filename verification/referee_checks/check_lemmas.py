"""Reading of the whole manuscript (28 Nov 2026): an independent exact check of the statements
of Lemmas 3, 4, 5 of the manuscript, written from the text of the manuscript only (no code of the package).

For n = 1..NMAX, every nonempty S, every index i0 = j0 in 1..n:
  Lemma 3: u_S (solved here by exact linear algebra, not by the closed form), alpha_S, identity
           (u^T A)_c = t b_c - (A u)_c, t_S in [p, p^n], t_S pairwise distinct, A + A^T = a b^T.
  Lemma 4: (x, y) is a saddle point of Q_n + lambda_S e_{i0} 1^T, with the best-reply sets EXACTLY as stated;
           lambda_S pairwise distinct; s_S pairwise distinct.
  Lemma 5: (x, y) is a saddle point of Q_n - mu_S 1 e_{j0}^T; mu_S > 0, pairwise distinct; w_S distinct.
  Block exchange is an automorphism of Q_n.
Also with a small constant C = p^n + 1 (the remark "the proof needs only C > p^n").
usage: python check_lemmas.py NMAX"""
import sys
from fractions import Fraction as F
from itertools import combinations


def solve(rows, rhs):
    d = len(rows)
    a = [[F(v) for v in r] + [F(t)] for r, t in zip(rows, rhs)]
    for c in range(d):
        pr = next(r for r in range(c, d) if a[r][c] != 0)
        a[c], a[pr] = a[pr], a[c]
        pv = a[c][c]
        a[c] = [v / pv for v in a[c]]
        for r in range(d):
            if r != c and a[r][c] != 0:
                f = a[r][c]
                a[r] = [u - f * w for u, w in zip(a[r], a[c])]
    return [a[r][-1] for r in range(d)]


def run(n, p, C):
    A = [[2 * p ** (i + j) if j > i else (p ** (2 * i) if j == i else 0) for j in range(1, n + 1)]
         for i in range(1, n + 1)]
    a = [p ** i for i in range(1, n + 1)]
    b = [2 * p ** j for j in range(1, n + 1)]
    assert all(A[i][j] + A[j][i] == a[i] * b[j] for i in range(n) for j in range(n))
    sig = [-bj - C for bj in b]
    Q = [A[i] + sig for i in range(n)] + [sig + A[i] for i in range(n)]
    N = 2 * n
    perm = list(range(n, N)) + list(range(n))
    assert all(Q[perm[i]][perm[j]] == Q[i][j] for i in range(N) for j in range(N))
    subsets = [S for r in range(1, n + 1) for S in combinations(range(n), r)]
    data = {}
    for S in subsets:
        # unknowns u_i (i in S) and alpha:  (A u)_i - alpha = 0 on S, sum u = 1
        k = len(S)
        rows = [[A[i][j] for j in S] + [-1] for i in S] + [[1] * k + [0]]
        sol = solve(rows, [0] * k + [1])
        u = [F(0)] * n
        for q, i in enumerate(S):
            u[i] = sol[q]
        al = sol[-1]
        Au = [sum(A[i][j] * u[j] for j in range(n)) for i in range(n)]
        uA = [sum(u[i] * A[i][c] for i in range(n)) for c in range(n)]
        t = sum(a[i] * u[i] for i in range(n))
        assert al > 0 and all(u[i] > 0 for i in S)
        assert all((Au[i] == al) == (i in S) and Au[i] <= al for i in range(n))
        assert all(uA[c] == t * b[c] - Au[c] for c in range(n))
        assert p <= t <= p ** n
        data[S] = (u, al, t, Au)
    assert len({d[2] for d in data.values()}) == len(subsets), "t_S not distinct"
    nchk = 0
    for i0 in range(n):
        lams, mus, ss, ws = set(), set(), set(), set()
        for S in subsets:
            u, al, t, Au = data[S]
            s = t / (1 + t)
            assert s >= F(3, 4)
            bu = sum(b[j] * u[j] for j in range(n))
            lam = al + bu + C
            x = [F(0)] * N
            x[i0] = s
            for i in S:
                x[n + i] = (1 - s) * u[i]
            y = [F(0)] * n + list(u)
            # Lemma 4
            M = [[Q[i][j] + (lam if i == i0 else 0) for j in range(N)] for i in range(N)]
            rowp = [sum(M[i][j] * y[j] for j in range(N)) for i in range(N)]
            colp = [sum(x[i] * M[i][j] for i in range(N)) for j in range(N)]
            assert {i for i in range(N) if rowp[i] == max(rowp)} == {i0} | {n + i for i in S}
            assert {j for j in range(N) if colp[j] == min(colp)} == {n + j for j in S}
            assert lam > 0
            lams.add(lam)
            ss.add(s)
            # Lemma 5, column j0 = i0
            j0 = i0
            d = A[j0][j0]
            mu = s * d + (2 * s - 1) * C - (1 - s) * (b[j0] - al)
            r = lam / (C + d + b[j0])
            w = r / (1 + r)
            y2 = [(1 - w) * v for v in y]
            y2[j0] += w
            M2 = [[Q[i][j] - (mu if j == j0 else 0) for j in range(N)] for i in range(N)]
            rowp = [sum(M2[i][j] * y2[j] for j in range(N)) for i in range(N)]
            colp = [sum(x[i] * M2[i][j] for i in range(N)) for j in range(N)]
            assert {i for i in range(N) if rowp[i] == max(rowp)} == {i0} | {n + i for i in S}
            assert {j for j in range(N) if colp[j] == min(colp)} == {j0} | {n + j for j in S}
            assert mu > 0 and 0 < w < 1
            mus.add(mu)
            ws.add(w)
            nchk += 1
        assert len(lams) == len(ss) == len(mus) == len(ws) == len(subsets)
    return len(subsets), nchk


if __name__ == "__main__":
    nmax = int(sys.argv[1])
    for n in range(1, nmax + 1):
        for p in (3, 4):
            for C, name in ((16 * p ** (2 * n + 2), "C = 16 p^(2n+2)"), (p ** n + 1, "C = p^n + 1")):
                ns, nc = run(n, p, C)
                print(f"n = {n}, p = {p}, {name}: {ns} subsets, {nc} pairs (i0, S): Lemmas 3, 4, 5 hold exactly; "
                      f"lambda_S, s_S, mu_S, w_S pairwise distinct", flush=True)
