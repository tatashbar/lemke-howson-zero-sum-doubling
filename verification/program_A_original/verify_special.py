# Exact checks behind the lower bound for Q_n = [[A, S],[S, A]], S = 1 * sigma^T, sigma = -b - C.
import sys, itertools
from fractions import Fraction as F
from lh_zero_sum import vsA
from lh_blocks import gameQ
from lh_trace import trace

def solve(Mx, rhs):
    n = len(Mx); M = [list(map(F, r)) + [F(v)] for r, v in zip(Mx, rhs)]
    for c in range(n):
        pr = next(r for r in range(c, n) if M[r][c] != 0); M[c], M[pr] = M[pr], M[c]
        M[c] = [v / M[c][c] for v in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0: M[r] = [a - M[r][c] * b for a, b in zip(M[r], M[c])]
    return [M[r][n] for r in range(n)]

def check(n, p=3):
    A = vsA(n, p); b = [2 * p ** (j + 1) for j in range(n)]; a = [p ** (i + 1) for i in range(n)]
    C = 16 * p ** (2 * n + 2)
    Q, _ = gameQ(n, p)
    pts = []
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            y = solve([[A[i][j] for j in S] for i in S], [1] * r); tot = sum(y); y = [v / tot for v in y]
            assert all(v > 0 for v in y)
            full = [F(0)] * n
            for idx, j in enumerate(S): full[j] = y[idx]
            Ay = [sum(A[i][j] * full[j] for j in range(n)) for i in range(n)]
            alpha = max(Ay)
            assert all((Ay[i] == alpha) == (i in S) for i in range(n)), "row best replies must be exactly S"
            t = sum(a[i] * full[i] for i in range(n))
            col = [sum(full[i] * A[i][j] for i in range(n)) - t * b[j] for j in range(n)]
            nu = min(col)
            assert all((col[j] == nu) == (j in S) for j in range(n)), "column best replies must be exactly S"
            assert p <= t <= p ** n
            pts.append((S, full, t, alpha, nu))
    ts = [q[2] for q in pts]; assert len(set(ts)) == len(ts)
    # bonus-equilibrium checks in Q_n for row label i0 (block 1) and column label j0 (block 1)
    def payoff_rows(y): return [sum(Q[i][j] * y[j] for j in range(2 * n)) for i in range(2 * n)]
    def payoff_cols(x): return [sum(x[i] * Q[i][j] for i in range(2 * n)) for j in range(2 * n)]
    lam_seen = set()
    for i0 in range(n):
        for (S, u, t, alpha, nu) in pts:
            s = t / (1 + t)
            x = [F(0)] * (2 * n); x[i0] = s
            for i in range(n): x[n + i] = (1 - s) * u[i]
            y = [F(0)] * n + list(u)
            lam = alpha + sum(b[j] * u[j] for j in range(n)) + C
            pr = payoff_rows(y); pr[i0] += lam; pc = payoff_cols(x)
            assert lam > 0 and all(x[i] == 0 or pr[i] == max(pr) for i in range(2 * n))
            assert all(y[j] == 0 or pc[j] == min(pc) for j in range(2 * n))
            if i0 == 0: lam_seen.add(lam)
    assert len(lam_seen) == len(pts)
    for j0 in range(n):
        d = A[j0][j0]
        for (S, u, t, alpha, nu) in pts:
            s = t / (1 + t)
            ratio = (C + alpha + sum(b[j] * u[j] for j in range(n))) / (C + d + b[j0]); w = ratio / (1 + ratio)
            x = [F(0)] * (2 * n); x[j0] = s
            for i in range(n): x[n + i] = (1 - s) * u[i]
            y = [F(0)] * (2 * n); y[j0] = w
            for j in range(n): y[n + j] = (1 - w) * u[j]
            pr = payoff_rows(y); pc = payoff_cols(x)
            mu = pc[j0] - min(pc[j] for j in range(2 * n) if j != j0)
            pc[j0] -= mu
            assert mu > 0 and all(x[i] == 0 or pr[i] == max(pr) for i in range(2 * n))
            assert all(y[j] == 0 or pc[j] == min(pc) for j in range(2 * n))
    return len(pts)

if __name__ == "__main__":
    for n in range(1, int(sys.argv[1]) + 1):
        m = check(n)
        Q, B = gameQ(n)
        ties = 0; L = []
        if n <= int(sys.argv[2]):
            for k in range(4 * n):
                tr = trace(Q, B, k); L.append(len(tr)); ties += sum(1 for e in tr if e[3] > 1)
        print("n", n, "special points", m, "(2^n-1 =", 2 ** n - 1, ") all bonus-equilibrium checks passed;",
              "LH min/max over all labels:", (min(L), max(L)) if L else "-", "ties:", ties if L else "-", flush=True)
