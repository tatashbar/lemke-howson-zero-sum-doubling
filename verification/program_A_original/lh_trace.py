# Trace of Lemke-Howson: supports of (x, y) after each pivot, for the two-block game Q.
import sys
from fractions import Fraction as F
from lh_blocks import gameQ
import lh
def trace(A, B, k):
    m, n = len(A), len(A[0])
    lo = min(min(min(r) for r in A), min(min(r) for r in B)); sh = 1 - lo if lo <= 0 else 0
    A2 = [[F(a + sh) for a in r] for r in A]; B2 = [[F(b + sh) for b in r] for r in B]
    T1 = [[B2[i][j] for i in range(m)] + [F(int(j == jj)) for jj in range(n)] + [F(1)] for j in range(n)]
    bas1 = [m + j for j in range(n)]
    T2 = [[F(int(i == ii)) for ii in range(m)] + [A2[i][j] for j in range(n)] + [F(1)] for i in range(m)]
    bas2 = list(range(m))
    def pivot(T, bas, col):
        ncol = len(T[0]) - 1
        c = [(row[-1] / row[col], r) for r, row in enumerate(T) if row[col] > 0]
        mn = min(q for q, r in c); tie = [r for q, r in c if q == mn]
        br = tie[0] if len(tie) == 1 else min(tie, key=lambda r: [T[r][cc] / T[r][col] for cc in range(ncol)])
        piv = T[br][col]; T[br] = [v / piv for v in T[br]]
        for r in range(len(T)):
            if r != br and T[r][col] != 0:
                f = T[r][col]; T[r] = [a - f * b for a, b in zip(T[r], T[br])]
        lv = bas[br]; bas[br] = col; return lv, len(tie)
    out = []; enter = k; cur = 1 if k < m else 2
    while True:
        lv, nt = pivot(T1, bas1, enter) if cur == 1 else pivot(T2, bas2, enter)
        xs = {b: T1[r][-1] for r, b in enumerate(bas1) if b < m}
        ys = {b - m: T2[r][-1] for r, b in enumerate(bas2) if b >= m}
        sx = sum(xs.values()) or 1; sy = sum(ys.values()) or 1
        out.append((sorted(i for i in xs if xs[i] > 0), sorted(j for j in ys if ys[j] > 0),
                    float(xs.get(k, 0) / sx) if k < m else float(ys.get(k - m, 0) / sy), nt))
        if lv == k: break
        enter = lv; cur = 3 - cur
    return out
if __name__ == "__main__":
    n = int(sys.argv[1]); k = int(sys.argv[2])
    A, B = gameQ(n)
    t = trace(A, B, k)
    print("n", n, "label", k, "pivots", len(t), "ties seen", sum(1 for e in t if e[3] > 1))
    for e in t: print(e[0], e[1], "w=%.6f" % e[2])
