# Check of Theorem 1's picture: along a Lemke-Howson path of a zero-sum game the weight of the dropped
# strategy never increases; for non-zero-sum games it can.
import random
from lh_trace import trace
rng = random.Random(7)
def run(zero_sum, trials, n=6):
    bad = 0; tot = 0
    for _ in range(trials):
        A = [[rng.randint(-20, 20) for _ in range(n)] for _ in range(n)]
        B = [[-v for v in r] for r in A] if zero_sum else [[rng.randint(-20, 20) for _ in range(n)] for _ in range(n)]
        for k in range(2 * n):
            w = [e[2] for e in trace(A, B, k)][1:]   # skip the artificial first step
            tot += 1
            if any(w[i + 1] > w[i] + 1e-12 for i in range(len(w) - 1)): bad += 1
    return bad, tot
print("zero-sum: paths with a weight increase / paths:", run(True, 40))
print("general : paths with a weight increase / paths:", run(False, 40))
