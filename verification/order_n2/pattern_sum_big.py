"""
Same naive pair sum as pattern_sum.py, for large n: the sum over (a,b) is done on a sparse grid
(all a <= A0, then geometrically spaced integers; trapezoid weights on the integer lattice).
Validated against the full sum at n = 800.  HEURISTIC evaluation, not a bound.
Usage: python pattern_sum_big.py n [A0] [ratio] [cut]
"""
import sys, math, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from pattern_sum import logI, nodes, XS, WS

def grid(n, A0, ratio):
    g = list(range(0, min(A0, n - 1) + 1))
    x = float(g[-1])
    while g[-1] < n - 1:
        x = max(x * ratio, g[-1] + 1)
        g.append(min(int(round(x)), n - 1))
    g = sorted(set(g))
    w = []
    for k, a in enumerate(g):
        lo = g[k - 1] if k > 0 else a
        hi = g[k + 1] if k < len(g) - 1 else a
        wk = (hi - lo) / 2.0
        if k == 0 or k == len(g) - 1:
            wk += 0.5
        w.append(wk)
    return g, w

def d_of(k):
    if k == 0: return 1.0
    if k == 1: return 0.0
    if k > 25: return math.exp(-1)
    s = 0.0
    for j in range(0, k + 1):
        s += (-1) ** j / math.factorial(j)
    return s

def main():
    n = int(float(sys.argv[1]))
    A0 = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    ratio = float(sys.argv[3]) if len(sys.argv) > 3 else 1.12
    cut = float(sys.argv[4]) if len(sys.argv) > 4 else 14.0
    L = math.log(n)
    s, ws = nodes(max(0.3, L - 4.5), L + 9.0, XS, WS)
    l00 = logI(n, 0, 0, s, ws)
    g, w = grid(n, A0, ratio)
    total = comp = 0.0
    parts = {}
    rt = math.sqrt(n)
    for ia, a in enumerate(g):
        da = d_of(a)
        if da == 0.0: continue
        for ib, b in enumerate(g):
            if b > a or a + b > n - 1: break
            db = d_of(b)
            if db == 0.0 or a + b == 0: continue
            if a * b > cut * n: break
            m = a + b
            lI = logI(n, a, b, s, ws)
            lc = math.lgamma(n + 1) - math.lgamma(n - m + 1) + math.log(da) + math.log(db)
            r = math.exp(lc + lI - l00) * w[ia] * w[ib] * (1.0 if a == b else 2.0)
            total += r
            if b == 0: comp += r
            key = "central" if a <= rt else ("mid" if m <= n / L else "far")
            parts[key] = parts.get(key, 0.0) + r
    e2 = math.exp(-2)
    print(f"n = {n}  L = {L:.3f}  grid {len(g)} nodes (A0={A0}, ratio={ratio})")
    print(f"  sum R = {total:.4g}   /n = {total/n:.4f}   /(e^-2 n) = {total/(e2*n):.4f}   L/2 - log L = {L/2-math.log(L):.4f}   L/2 = {L/2:.3f}")
    print(f"  comparable part = {comp:.4g} ( /(n/L) = {comp/(n/L):.4f} )   parts: " + ", ".join(f"{k} {v/n:.4f} n" for k, v in sorted(parts.items())))
    # naive ratio E[S^2]/E[S]^2 if E[S] ~ n/(e L):   (1 + total) * e L / n
    print(f"  implied E[S^2]/E[S]^2 with E[S] = n/(e L): {(1+total)*math.e*L/n:.3f}   /L = {(1+total)*math.e/n:.4f}   /L^2 = {(1+total)*math.e/(n*L):.4f}  (1/(2e) = {1/(2*math.e):.4f})")

if __name__ == "__main__":
    main()
