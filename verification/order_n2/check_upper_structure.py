"""
Empirical look at the structure used in Theorem U (section 7b of the paper (Section 6)):
    T(a,b) <= e^21 * Bare(a,b),   Bare(a,b) = (n+1) n I0 d(a) d(b) c(a,b).
T(a,b) = E[S] * (mean number of stable M' of class (a,b) given M0 stable), from planted_ab.py, with the
simulated E[S] of an earlier run (plain Monte Carlo).  Prints sum T / sum Bare over blocks of classes:
the theorem needs this ratio to be at most e^21 = 1.3e9; the table shows how much room there is.
Usage: python check_upper_structure.py file.npz ES
"""
import sys, math
import numpy as np
from scipy import integrate
z = np.load(sys.argv[1]); H = z['H']; n = int(z['n']); ES = float(sys.argv[2])
L = math.log(n); lg = math.lgamma
I0, _ = integrate.quad(lambda t: (-math.expm1(-t)) ** n * math.exp(-t) / t, 0, 60, limit=400, points=[L])
def dk(k):
    return 0.0 if k == 1 else sum((-1) ** j / math.factorial(j) for j in range(min(k, 30) + 1))
Bare = np.zeros_like(H)
for a in range(0, n):
    for b in range(0, n - a + 1):
        if a + b == 0 or a > n - 1 or b > n - 1: continue
        da, db = dk(a), dk(b)
        if da == 0 or db == 0: continue
        lc = lg(n + 1) - lg(n - a - b + 1) + lg(n - a) + lg(n - b) - 2 * lg(n)
        Bare[a, b] = (n + 1) * n * I0 * da * db * math.exp(lc)
T = ES * H; T[0, 0] = 0
rt = math.sqrt(n)
ea = [0, 2, int(rt / 2), int(rt), int(2 * rt), int(4 * rt), n + 1]
print(f"n = {n}: E[S] = {ES}, (n+1) n I0 = {(n+1)*n*I0:.2f}; blocks of classes: sum T / sum Bare (and sum T)")
print("rows a, columns b: " + "  ".join(f"[{lo},{hi})" for lo, hi in zip(ea[:-1], ea[1:])))
worst = 0
for lo, hi in zip(ea[:-1], ea[1:]):
    row = []
    for lo2, hi2 in zip(ea[:-1], ea[1:]):
        t = T[lo:hi, lo2:hi2].sum(); bb = Bare[lo:hi, lo2:hi2].sum()
        if bb > 0 and t > 0:
            row.append(f"{t/bb:5.2f} ({t:7.1f})"); worst = max(worst, t / bb)
        else:
            row.append("   -           ")
    print(f"a in [{lo},{hi}): " + "  ".join(row))
print(f"largest block ratio {worst:.2f};  total: sum T = {T.sum():.1f}, sum Bare = {Bare.sum():.1f}, ratio {T.sum()/Bare.sum():.3f};  e^21 = {math.exp(21):.2e}")
