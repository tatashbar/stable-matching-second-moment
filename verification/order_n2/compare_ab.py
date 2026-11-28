"""
Compare the planted-model histogram of planted_ab.py (pure simulation) with
 (F) the naive pattern formula R(a,b) of pattern_sum.py (section 4 of the paper (Section 6)), and
 (O) the old bound of Lemma 3/4: each class (a,b) weighted d(a) d(b) prod_{k<m}(n-k)/(n+k)  (no same-type gain).
Usage: python compare_ab.py file.npz
"""
import sys, os, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from pattern_sum import logI, nodes, XS, WS, dfrac

z = np.load(sys.argv[1])
H = z['H']; n = int(z['n']); N = int(z['samples']); S = z['S']
L = math.log(n); rt = math.sqrt(n)
d = dfrac(n + 1)
s, ws = nodes(max(0.3, L - 4.5), L + 9.0, XS, WS)
l00 = logI(n, 0, 0, s, ws)
F = np.zeros_like(H); O = np.zeros_like(H)
for a in range(0, n):
    for b in range(0, min(a, n - 1 - a) + 1):
        if a + b == 0 or d[a] == 0 or d[b] == 0: continue
        m = a + b
        lc = math.lgamma(n + 1) - math.lgamma(n - m + 1)
        # old: d(a)d(b) * n!/(n-m)! * Gamma(n)/Gamma(n+m)
        O[a, b] = O[b, a] = d[a] * d[b] * math.exp(lc + math.lgamma(n) - math.lgamma(n + m))
        if a * b > 14 * n: continue
        F[a, b] = F[b, a] = d[a] * d[b] * math.exp(lc + logI(n, a, b, s, ws) - l00)
H0 = H.copy(); H0[0, 0] = 0.0
A, B = np.meshgrid(np.arange(n + 1), np.arange(n + 1), indexing='ij')
Mm = A + B; mn = np.minimum(A, B)
print(f"n = {n}, {N} planted samples, E[S | M0 stable] = {S.mean():.2f} (se {S.std()/math.sqrt(N):.2f}); sqrt n = {rt:.1f}, n/log n = {n/L:.1f}")
print(f"{'class':34s} {'simulated':>10s} {'formula F':>10s} {'old bound O':>12s}")
def row(name, mask):
    print(f"{name:34s} {H0[mask].sum():10.3f} {F[mask].sum():10.3f} {O[mask].sum():12.3f}")
row("all M' != M0", Mm > 0)
row("comparable (a = 0 or b = 0)", (Mm > 0) & (mn == 0))
row("not comparable (a, b >= 2)", mn >= 2)
edges = [2, max(3, int(rt / 2)), int(rt), int(2 * rt), int(4 * rt), n + 1]
for lo, hi in zip(edges[:-1], edges[1:]):
    row(f"m in [{lo}, {hi})", (Mm >= lo) & (Mm < hi))
row("m >= 2 sqrt n, comparable", (Mm >= 2 * rt) & (mn == 0))
row("m >= 2 sqrt n, min(a,b) >= 2", (Mm >= 2 * rt) & (mn >= 2))
row("a b <= n/2", (Mm > 0) & (A * B <= n / 2))
row("n/2 < a b <= 2n", (A * B > n / 2) & (A * B <= 2 * n))
row("a b > 2n", (A * B > 2 * n))
