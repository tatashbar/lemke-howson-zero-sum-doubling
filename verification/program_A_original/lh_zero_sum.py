# Zero-sum game built from the rank-1 family of Adsul-Garg-Mehta-Sohoni-von Stengel (Thm 21):
# rows: one special row  -b^T - C  on top of the upper triangular A;  column player gets the negative.
import sys
from lh import lemke_howson, is_ne
def vsA(n, p):
    return [[(2 * p ** (i + j + 2) if j > i else (p ** (2 * i + 2) if j == i else 0)) for j in range(n)] for i in range(n)]
def game(n, p=3, C=0):
    A = vsA(n, p)
    b = [2 * p ** (j + 1) for j in range(n)]
    Ahat = [[-b[j] - C for j in range(n)]] + A
    B = [[-v for v in r] for r in Ahat]
    return Ahat, B
if __name__ == "__main__":
    N = int(sys.argv[1]); C = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    for n in range(1, N + 1):
        A, B = game(n, 3, C)
        L = []
        for k in range(len(A) + len(A[0])):
            x, y, s = lemke_howson(A, B, k)
            assert is_ne(A, B, x, y)
            L.append(s)
        print("n", n, "special-row label:", L[0], " other row labels:", L[1:n+1], " column labels:", L[n+1:], " x_special at NE:", x[0], flush=True)
