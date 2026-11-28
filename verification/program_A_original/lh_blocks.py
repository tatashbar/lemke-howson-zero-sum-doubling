# Q = [[A, S],[S, A]] with S = 1 * (-b - C)^T : every row is "special" for the other block.
import sys
from lh import lemke_howson, is_ne
from lh_zero_sum import vsA
def gameQ(n, p=3):
    A = vsA(n, p); b = [2 * p ** (j + 1) for j in range(n)]
    C = 16 * p ** (2 * n + 2)
    sig = [-b[j] - C for j in range(n)]
    Q = [A[i] + sig for i in range(n)] + [sig + A[i] for i in range(n)]
    return Q, [[-v for v in r] for r in Q]
if __name__ == "__main__":
    for n in range(1, int(sys.argv[1]) + 1):
        A, B = gameQ(n)
        L = []
        for k in range(4 * n):
            x, y, s = lemke_howson(A, B, k); assert is_ne(A, B, x, y); L.append(s)
        print("n", n, "row labels:", L[:2 * n], " column labels:", L[2 * n:], flush=True)
