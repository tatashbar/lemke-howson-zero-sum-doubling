# Checks made for the second, independent derivation. Usage: python checks2.py <part> <N>
#  special : closed-form y_S, facts (a), (b), (c) of the report, exactly, for n <= N
#  cross   : lh2 against program A (lh.py) on random games (path lengths must agree when no tie occurs)
#  trace   : along every path on Q_n, weight of the dropped strategy; number of distinct weights visited
#  nondeg  : exact nondegeneracy test of Q_n (both best-reply polytopes simple) for n <= N
import sys, os, itertools, random
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lh2 import lh, is_ne, matA, gameQ


def yS(n, S, p=3):
    """closed form: z_i = p^i y_i, z_i + 2*sum_{j>i in S} z_j = p^-i (alpha = 1), then normalise."""
    S = sorted(S)
    z = {}
    T = Fr(0)
    for i in reversed(S):
        z[i] = Fr(1, p ** i) - 2 * T
        T += z[i]
    y = [Fr(0)] * n
    for i in S:
        y[i - 1] = z[i] / p ** i
    tot = sum(y)
    return [v / tot for v in y]


def special(N, p=3):
    for n in range(1, N + 1):
        A = matA(n, p)
        a = [p ** i for i in range(1, n + 1)]
        b = [2 * p ** j for j in range(1, n + 1)]
        C = 16 * p ** (2 * n + 2)
        Qm = gameQ(n, p)
        m = 2 * n
        pts = []
        for r in range(1, n + 1):
            for S in itertools.combinations(range(1, n + 1), r):
                u = yS(n, S, p)
                assert all((u[i - 1] > 0) == (i in S) for i in range(1, n + 1))
                Au = [sum(A[i][j] * u[j] for j in range(n)) for i in range(n)]
                al = max(Au)
                assert all((Au[i] == al) == (i + 1 in S) for i in range(n))  # (a): best replies exactly S
                t = sum(a[i] * u[i] for i in range(n))
                bu = sum(b[j] * u[j] for j in range(n))
                col = [sum(u[i] * A[i][j] for i in range(n)) - t * b[j] for j in range(n)]
                nu = min(col)
                assert all((col[j] == nu) == (j + 1 in S) for j in range(n)) and nu == al - t * bu
                assert p <= t <= p ** n
                pts.append((S, u, t, al, nu, bu))
        assert len({q[2] for q in pts}) == len(pts)  # t_S distinct
        lam = [q[3] + q[5] + C for q in pts]
        assert len(set(lam)) == len(pts)  # lambda_S distinct
        mus = {}
        for (S, u, t, al, nu, bu) in pts:
            s = t / (1 + t)
            assert s >= Fr(3, 4)
            for blk in (0, 1):  # the label's block; the other block carries u
                o = n * (1 - blk)
                for i0 in range(n):
                    x = [Fr(0)] * m
                    x[blk * n + i0] = s
                    for i in range(n):
                        x[o + i] = (1 - s) * u[i]
                    # (b) row label
                    y = [Fr(0)] * m
                    for j in range(n):
                        y[o + j] = u[j]
                    rows = [sum(Qm[i][j] * y[j] for j in range(m)) for i in range(m)]
                    L = al + bu + C
                    rows[blk * n + i0] += L
                    cols = [sum(x[i] * Qm[i][j] for i in range(m)) for j in range(m)]
                    assert L > 0 and all(x[i] == 0 or rows[i] == max(rows) for i in range(m))
                    assert all((cols[j] == min(cols)) == (y[j] > 0) for j in range(m))
                    # (c) column label j0 = i0
                    d = A[i0][i0]
                    ratio = (C + al + bu) / (C + d + b[i0])
                    w = ratio / (1 + ratio)
                    y = [Fr(0)] * m
                    y[blk * n + i0] = w
                    for j in range(n):
                        y[o + j] = (1 - w) * u[j]
                    rows = [sum(Qm[i][j] * y[j] for j in range(m)) for i in range(m)]
                    assert all((rows[i] == max(rows)) == (x[i] > 0) for i in range(m))
                    mu = (2 * s - 1) * C + s * d - (1 - s) * (b[i0] + nu)
                    cols = [sum(x[i] * Qm[i][j] for i in range(m)) for j in range(m)]
                    cols[blk * n + i0] -= mu
                    assert mu > 0 and all((cols[j] == min(cols)) == (y[j] > 0) for j in range(m))
                    mus.setdefault((blk, i0), set()).add(mu)
        assert all(len(v) == len(pts) for v in mus.values())  # mu_S distinct for every j0
        print('special n', n, 'sets', len(pts), 'facts (a),(b),(c) hold, both blocks, all i0 and j0', flush=True)


def cross(N):
    sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'program_A_original'))
    import lh as author
    rng = random.Random(2026)
    agree = dis = tied = 0
    for trial in range(N):
        m = rng.randint(2, 7)
        n = rng.randint(2, 7)
        A = [[rng.randint(-50, 50) for _ in range(n)] for _ in range(m)]
        if trial % 2 == 0:
            B = [[-v for v in r] for r in A]
        else:
            B = [[rng.randint(-50, 50) for _ in range(n)] for _ in range(m)]
        for k in range(m + n):
            x, y, s, t, _ = lh(A, B, k)
            assert is_ne(A, B, x, y)
            x2, y2, s2 = author.lemke_howson(A, B, k)
            if t:
                tied += 1
            elif s == s2 and x == x2 and y == y2:
                agree += 1
            else:
                dis += 1
                print('DISAGREE', trial, k, s, s2)
    print('cross-check: agree', agree, 'disagree', dis, 'paths with a tie (not compared)', tied)


def trace(N):
    for n in range(1, N + 1):
        Qm = gameQ(n)
        Bm = [[-v for v in r] for r in Qm]
        m = 2 * n
        out = []
        for k in range(4 * n):
            x, y, s, t, tr = lh(Qm, Bm, k, trace=True)
            ws = []
            mono = True
            for (xx, yy) in tr:
                sx, sy = sum(xx), sum(yy)
                if sx == 0 or sy == 0:
                    continue
                w = (xx[k] / sx) if k < m else (yy[k - m] / sy)
                if ws and w > ws[-1]:
                    mono = False
                if not ws or w != ws[-1]:
                    ws.append(w)
            out.append((s, len(ws), mono))
        print('trace n', n, 'pivots', [o[0] for o in out], '| distinct weights of dropped strategy',
              [o[1] for o in out], '| weight never increases:', all(o[2] for o in out), flush=True)


def solve(Mx, rhs):
    k = len(Mx)
    M = [list(map(Fr, r)) + [Fr(v)] for r, v in zip(Mx, rhs)]
    for c in range(k):
        pr = next((r for r in range(c, k) if M[r][c] != 0), None)
        if pr is None:
            return None
        M[c], M[pr] = M[pr], M[c]
        pv = M[c][c]
        M[c] = [v / pv for v in M[c]]
        for r in range(k):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [aa - f * bb for aa, bb in zip(M[r], M[c])]
    return [M[r][k] for r in range(k)]


def simple(G):
    """polytope {x >= 0, G x <= 1}, G positive (rows = inequalities): is every vertex on exactly dim facets?"""
    nin, dim = len(G), len(G[0])
    ineq = [([int(i == q) for q in range(dim)], 0) for i in range(dim)] + [(list(G[j]), 1) for j in range(nin)]
    seen = set()
    for T in itertools.combinations(range(dim + nin), dim):
        v = solve([ineq[t][0] for t in T], [ineq[t][1] for t in T])
        if v is None:
            continue
        v = tuple(v)
        if v in seen:
            continue
        if any(c < 0 for c in v):
            continue
        vals = [sum(g * c for g, c in zip(G[j], v)) for j in range(nin)]
        if any(q > 1 for q in vals):
            continue
        seen.add(v)
        tight = sum(1 for c in v if c == 0) + sum(1 for q in vals if q == 1)
        if tight > dim:
            return False, v
    return True, len(seen)


def nondeg(N):
    for n in range(1, N + 1):
        Qm = gameQ(n)
        m = 2 * n
        sa = 1 - min(min(r) for r in Qm)
        sb = 1 + max(max(r) for r in Qm)
        A = [[v + sa for v in r] for r in Qm]
        B = [[-v + sb for v in r] for r in Qm]
        okP = simple([[B[i][j] for i in range(m)] for j in range(m)])  # x-polytope: B^T x <= 1
        okQ = simple(A)  # y-polytope: A y <= 1
        print('nondeg n', n, 'x-polytope simple:', okP, '| y-polytope simple:', okQ, flush=True)


if __name__ == '__main__':
    {'special': special, 'cross': cross, 'trace': trace, 'nondeg': nondeg}[sys.argv[1]](int(sys.argv[2]))
