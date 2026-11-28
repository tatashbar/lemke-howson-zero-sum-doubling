# Exact Lemke-Howson with rational arithmetic. Labels: rows 0..m-1, columns m..m+n-1.
from fractions import Fraction as F
import random, sys

def lemke_howson(A, B, k, maxsteps=10**6):
    """A, B: m x n lists (any sign). Returns (x, y, pivots). Drops label k from the artificial equilibrium."""
    m, n = len(A), len(A[0])
    lo = min(min(min(r) for r in A), min(min(r) for r in B))
    sh = 1 - lo if lo <= 0 else 0
    A = [[F(a + sh) for a in r] for r in A]; B = [[F(b + sh) for b in r] for r in B]
    # Tableau P: B^T x + s = 1 (n rows). columns: x_0..x_{m-1} (labels 0..m-1), s_0..s_{n-1} (labels m..m+n-1), rhs
    T1 = [[B[i][j] for i in range(m)] + [F(int(j == jj)) for jj in range(n)] + [F(1)] for j in range(n)]
    bas1 = [m + j for j in range(n)]
    # Tableau Q: r + A y = 1 (m rows). columns: r_0..r_{m-1} (labels 0..m-1), y_0.. (labels m..), rhs
    T2 = [[F(int(i == ii)) for ii in range(m)] + [A[i][j] for j in range(n)] + [F(1)] for i in range(m)]
    bas2 = [i for i in range(m)]
    def pivot(T, bas, col):
        ncol = len(T[0]) - 1
        cands = [(row[-1] / row[col], r) for r, row in enumerate(T) if row[col] > 0]
        br = -1
        if cands:
            mn = min(c[0] for c in cands)
            tie = [r for q, r in cands if q == mn]
            if len(tie) == 1: br = tie[0]
            else:
                br = min(tie, key=lambda r: [T[r][c] / T[r][col] for c in range(ncol)])
        if br < 0: raise RuntimeError("unbounded")
        piv = T[br][col]
        T[br] = [v / piv for v in T[br]]
        for r in range(len(T)):
            if r != br and T[r][col] != 0:
                f = T[r][col]; T[r] = [a - f * b for a, b in zip(T[r], T[br])]
        leaving = bas[br]; bas[br] = col
        return leaving
    enter = k; steps = 0
    cur = 1 if k < m else 2
    while True:
        if cur == 1: leave = pivot(T1, bas1, enter)
        else: leave = pivot(T2, bas2, enter)
        steps += 1
        if leave == k or steps > maxsteps: break
        enter = leave; cur = 3 - cur
    x = [F(0)] * m; y = [F(0)] * n
    for r, b in enumerate(bas1):
        if b < m: x[b] = T1[r][-1]
    for r, b in enumerate(bas2):
        if b >= m: y[b - m] = T2[r][-1]
    sx, sy = sum(x), sum(y)
    return [v / sx for v in x], [v / sy for v in y], steps

def is_ne(A, B, x, y):
    m, n = len(A), len(A[0])
    ra = [sum(A[i][j] * y[j] for j in range(n)) for i in range(m)]
    cb = [sum(B[i][j] * x[i] for i in range(m)) for j in range(n)]
    return all(x[i] == 0 or ra[i] == max(ra) for i in range(m)) and all(y[j] == 0 or cb[j] == max(cb) for j in range(n))

def vs_rank1(n, p=3):
    A = [[(2 * p ** (i + j + 2) if j > i else (p ** (2 * i + 2) if j == i else 0)) for j in range(n)] for i in range(n)]
    B = [[A[j][i] for j in range(n)] for i in range(n)]
    return A, B

def random_rank(m, n, r, rng, hi=9):
    A = [[rng.randint(-hi, hi) for _ in range(n)] for _ in range(m)]
    U = [[rng.randint(-hi, hi) for _ in range(r)] for _ in range(m)]
    V = [[rng.randint(-hi, hi) for _ in range(r)] for _ in range(n)]
    B = [[-A[i][j] + sum(U[i][t] * V[j][t] for t in range(r)) for j in range(n)] for i in range(m)]
    return A, B

if __name__ == "__main__":
    print("von Stengel rank-1 family (B = A^T, 2^n - 1 equilibria): LH path length per dropped label")
    for n in range(2, int(sys.argv[1]) + 1):
        A, B = vs_rank1(n)
        L = []
        for k in range(2 * n):
            x, y, s = lemke_howson(A, B, k)
            assert is_ne(A, B, x, y)
            L.append(s)
        print(n, "min", min(L), "max", max(L), L, flush=True)
    rng = random.Random(1)
    print("random games n x n, entries in [-9,9]: mean and max LH length over 30 games x all labels")
    for r in (0, 1, 2, 3, None):
        for n in (6, 10):
            tot = []; 
            for _ in range(int(sys.argv[2])):
                if r is None:
                    A = [[rng.randint(-9, 9) for _ in range(n)] for _ in range(n)]
                    B = [[rng.randint(-9, 9) for _ in range(n)] for _ in range(n)]
                else:
                    A, B = random_rank(n, n, r, rng)
                for k in range(2 * n):
                    x, y, s = lemke_howson(A, B, k)
                    assert is_ne(A, B, x, y)
                    tot.append(s)
            print("rank", r, "n", n, "mean %.1f max %d" % (sum(tot) / len(tot), max(tot)), flush=True)
