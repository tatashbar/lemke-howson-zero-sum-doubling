# Program B: an independently written Lemke-Howson (2026-11-28). Written without reusing lh.py.
# Fraction-free integer pivoting, separate positive shifts for the two players, lexicographic ratio test
# on the columns of the initial slack basis. Labels: rows 0..m-1, columns m..m+n-1.
from fractions import Fraction as Fr
import sys

class Tab:
    def __init__(self, rows, slack_cols):
        self.T = [list(r) for r in rows]      # integers; last column = right-hand side
        self.den = 1
        self.slack = slack_cols
        self.basis = list(slack_cols)
        self.ties = 0
    def pivot(self, c):
        T = self.T
        cand = [r for r in range(len(T)) if T[r][c] > 0]
        if not cand: raise RuntimeError('ray')
        best = [cand[0]]
        for r in cand[1:]:
            b = best[0]
            d = T[r][-1] * T[b][c] - T[b][-1] * T[r][c]
            if d < 0: best = [r]
            elif d == 0: best.append(r)
        if len(best) > 1:
            self.ties += 1
            for q in self.slack:             # lexicographic rule
                b0 = best[0]; nb = [b0]
                for r in best[1:]:
                    d = T[r][q] * T[nb[0]][c] - T[nb[0]][q] * T[r][c]
                    if d < 0: nb = [r]
                    elif d == 0: nb.append(r)
                best = nb
                if len(best) == 1: break
        r = best[0]; p = T[r][c]; den = self.den
        for i in range(len(T)):
            if i != r:
                f = T[i][c]
                T[i] = [(a * p - f * b) // den for a, b in zip(T[i], T[r])]
        self.den = p
        out = self.basis[r]; self.basis[r] = c
        return out
    def values(self, size, offset):
        v = [Fr(0)] * size
        for r, b in enumerate(self.basis):
            if offset <= b < offset + size: v[b - offset] = Fr(self.T[r][-1], self.den)
        return v

def lh(M_row, M_col, k, trace=False):
    """Bimatrix game (M_row, M_col), both m x n integer lists, both players maximise. Missing label k."""
    m, n = len(M_row), len(M_row[0])
    sa = 1 - min(min(r) for r in M_row); sb = 1 - min(min(r) for r in M_col)
    A = [[v + sa for v in r] for r in M_row]; B = [[v + sb for v in r] for r in M_col]
    P = Tab([[B[i][j] for i in range(m)] + [int(j == q) for q in range(n)] + [1] for j in range(n)],
            list(range(m, m + n)))
    Q = Tab([[int(i == q) for q in range(m)] + [A[i][j] for j in range(n)] + [1] for i in range(m)],
            list(range(m)))
    cur = P if k < m else Q
    enter = k; steps = 0; tr = []
    while True:
        out = cur.pivot(enter); steps += 1
        if trace:
            x = P.values(m, 0); y = Q.values(n, m)
            tr.append((x, y))
        if out == k: break
        enter = out; cur = Q if cur is P else P
    x = P.values(m, 0); y = Q.values(n, m)
    sx, sy = sum(x), sum(y)
    x = [v / sx for v in x]; y = [v / sy for v in y]
    return x, y, steps, P.ties + Q.ties, tr

def is_ne(M_row, M_col, x, y):
    m, n = len(M_row), len(M_row[0])
    ra = [sum(M_row[i][j] * y[j] for j in range(n)) for i in range(m)]
    cb = [sum(M_col[i][j] * x[i] for i in range(m)) for j in range(n)]
    return (all(x[i] == 0 or ra[i] == max(ra) for i in range(m)) and
            all(y[j] == 0 or cb[j] == max(cb) for j in range(n)))

def matA(n, p=3):
    # indices 1..n as in the report
    return [[(2 * p ** (i + j) if j > i else (p ** (2 * i) if j == i else 0)) for j in range(1, n + 1)]
            for i in range(1, n + 1)]

def gameQ(n, p=3, C=None):
    A = matA(n, p); b = [2 * p ** j for j in range(1, n + 1)]
    if C is None: C = 16 * p ** (2 * n + 2)
    sig = [-b[j] - C for j in range(n)]
    return [A[i] + sig for i in range(n)] + [sig + A[i] for i in range(n)]

if __name__ == '__main__':
    N = int(sys.argv[1])
    print('n | bound 2^(n-1)-2 | row labels | column labels | min | max | ties')
    for n in range(1, N + 1):
        Qm = gameQ(n); Bm = [[-v for v in r] for r in Qm]
        L = []; ties = 0
        for k in range(4 * n):
            x, y, s, t, _ = lh(Qm, Bm, k)
            assert is_ne(Qm, Bm, x, y)
            L.append(s); ties += t
        print(n, '|', 2 ** (n - 1) - 2, '|', L[:2 * n], '|', L[2 * n:], '|', min(L), '|', max(L), '|', ties, flush=True)
