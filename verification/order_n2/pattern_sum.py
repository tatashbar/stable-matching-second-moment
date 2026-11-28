"""
Heuristic ("naive exponential") evaluation of the pair sum for one extra worker.

Exact starting point (the paper, Lemma 2): for a permutation sigma with support D and a type
pattern e (each cycle of type A or B), with A, B the sets of firms in cycles of type A, B,
|A| = a, |B| = b, m = a + b,

  P(M0, M0.sigma stable, pattern e) = int prod_{(G)} g(i,j) * prod_i (1 - u_i),

and, in the variables u = max, l = min of a firm's two scores, v = max, mm = min of a worker's two
scores, 1 - g(i,j) equals
   x_i v_j                     i not in D
   u_i y_j                     i in D, j not in D
   u_i v_j                     i, j in D of DIFFERENT types
   l_i v_j + (u_i - l_i) mm_j  i, j in D of the SAME type.
Replacing every factor 1 - z by exp(-z), adding the missing pairs, and integrating the workers out,
the integral depends on the firms only through s = sum of the maxima, P_A = sum_{A} (u - l),
P_B = sum_B (u - l):

  I(a,b) = int ds/s e^{-s} (1-e^{-s})^{n-m}
           * (1/((n-1)! Gamma(a) Gamma(b))) int_simplex rho^{n-1} al^{a-1} be^{b-1}
             (1-al)^{-a} (1-be)^{-b} gam(al,s)^a gam(be,s)^b,
  gam(al,s) = 1 - e^{-s} - e^{-s(1-al)} (1 - e^{-s al})/al      (truncation of the workers at 1),

and the number of (sigma, e) with given (a,b) is n!/(a! b! (n-m)!) D_a D_b (D = derangements).

This script computes  R(a,b) = T(a,b)/T(0,0),  T(a,b) = (n+1)! * count * I(a,b),  and
sum_{a,b} R(a,b), the naive prediction of E[S^2]/E[S] = E[S | M0 stable].
It is a HEURISTIC evaluation (the exponential replacement loses a constant factor, assumed here to
be the same for all (a,b)); it is not a bound.  Labelled "computation" in the paper (Section 6).

Usage: python pattern_sum.py n [cut]      (cut: only pairs with a*b <= cut*n; default 14)
"""
import sys, math
import numpy as np
from numpy.polynomial.legendre import leggauss

def dfrac(kmax):
    """d(k) = D_k/k!"""
    d = [1.0, 0.0]
    for k in range(2, kmax + 1):
        d.append(d[-1] + (-1) ** k / math.factorial(k) if k < 170 else math.exp(-1))
    return d

def gam(al, s):
    # 1 - e^{-s} - e^{-s(1-al)} (1-e^{-s al})/al ; al -> 0 limit: 1 - e^{-s} - s e^{-s}
    al = np.maximum(al, 1e-300)
    t = np.where(s * al < 1e-8, s, -np.expm1(-s * al) / al)
    return 1.0 - np.exp(-s) - np.exp(-s * (1.0 - al)) * t

XS, WS = leggauss(40)
XA, WA = leggauss(36)

def nodes(lo, hi, X, W):
    return 0.5 * (hi - lo) * X + 0.5 * (hi + lo), 0.5 * (hi - lo) * W

def rng_for(k, n, m):
    """integration range for a simplex coordinate with exponent k-1 against about n+m"""
    if k == 0:
        return None
    N = n  # effective: al^{k-1} (1-al)^{n - k + ...}
    mu = k / N
    sd = math.sqrt(k) / N
    lo = max(0.0, mu - 9 * sd)
    hi = min(0.999, mu + 14 * sd + 12.0 / N)
    return lo, hi

def logI(n, a, b, s, ws):
    """log of  int ds/s e^{-s}(1-e^{-s})^{n-m} * simplex integral / (Gamma(a)Gamma(b))  (without 1/(n-1)!)"""
    m = a + b
    base = -s + (n - m) * np.log1p(-np.exp(-s)) - np.log(s)          # shape (S,)
    if m == 0:
        # simplex integral of rho^{n-1} over the 0-dim simplex = 1
        return np.log(np.sum(ws * np.exp(base)))
    if b == 0 or a == 0:
        k = a if b == 0 else b
        lo, hi = rng_for(k, n, m)
        al, wa = nodes(lo, hi, XA, WA)
        # density: (1-al)^{n-1} al^{k-1} (1-al)^{-k} gam^k
        lg = ((n - 1 - k) * np.log1p(-al) + (k - 1) * np.log(al))[None, :] \
             + k * np.log(gam(al[None, :], s[:, None])) - math.lgamma(k)
        tot = base[:, None] + lg
        M = tot.max()
        return M + np.log(np.sum(ws[:, None] * wa[None, :] * np.exp(tot - M)))
    loa, hia = rng_for(a, n, m)
    lob, hib = rng_for(b, n, m)
    al, wa = nodes(loa, hia, XA, WA)
    be, wb = nodes(lob, hib, XA, WA)
    rho = 1.0 - al[:, None] - be[None, :]
    ok = rho > 1e-12
    lr = np.where(ok, np.log(np.where(ok, rho, 1.0)), -np.inf)
    l2 = (n - 1) * lr + ((a - 1) * np.log(al) - a * np.log1p(-al))[:, None] \
         + ((b - 1) * np.log(be) - b * np.log1p(-be))[None, :] - math.lgamma(a) - math.lgamma(b)
    ga = a * np.log(gam(al[None, :], s[:, None]))      # (S, A)
    gb = b * np.log(gam(be[None, :], s[:, None]))      # (S, B)
    tot = base[:, None, None] + l2[None, :, :] + ga[:, :, None] + gb[:, None, :]
    M = tot.max()
    w3 = ws[:, None, None] * wa[None, :, None] * wb[None, None, :]
    return M + np.log(np.sum(w3 * np.exp(tot - M)))

def main():
    n = int(sys.argv[1])
    cut = float(sys.argv[2]) if len(sys.argv) > 2 else 14.0
    L = math.log(n)
    d = dfrac(n + 1)
    s, ws = nodes(max(0.3, L - 4.5), L + 9.0, XS, WS)
    l00 = logI(n, 0, 0, s, ws)
    total = 0.0
    by_m = np.zeros(n + 1)
    comp = 0.0     # b = 0 or a = 0 (comparable pairs), m >= 2
    central = 0.0  # a, b <= sqrt(n)
    rows = {}
    rt = math.sqrt(n)
    for a in range(0, n):
        if d[a] == 0.0:
            continue
        for b in range(0, min(a, n - 1 - a) + 1):       # b <= a, symmetric
            if d[b] == 0.0 or a + b == 0:
                continue
            if a * b > cut * n:
                break
            m = a + b
            lI = logI(n, a, b, s, ws)
            # count ratio: n!/(n-m)! * d(a) d(b)
            lc = math.lgamma(n + 1) - math.lgamma(n - m + 1) + math.log(d[a]) + math.log(d[b])
            r = math.exp(lc + lI - l00)
            mult = 1.0 if a == b else 2.0
            total += mult * r
            by_m[m] += mult * r
            if b == 0:
                comp += mult * r
            if a <= rt:
                central += mult * r
            rows[(a, b)] = r
    print(f"n = {n}  L = {L:.3f}  cut a*b <= {cut} n")
    print(f"naive E[S | M0 stable] - 1 = sum over (a,b) != (0,0) of R(a,b) = {total:.4f}   ( /n = {total/n:.4f} )")
    print(f"  comparable pairs (b = 0 or a = 0): {comp:.4f}   central (a, b <= sqrt n): {central:.4f}")
    cum = np.cumsum(by_m)
    for q in (0.25, 0.5, 0.75, 0.9, 0.99):
        mq = int(np.searchsorted(cum, q * total))
        print(f"  {int(q*100)}% of the sum is at m <= {mq}   (sqrt n = {rt:.1f}, n/L = {n/L:.1f})")
    for (a, b) in [(2, 0), (5, 0), (10, 0), (int(rt), 0), (int(2 * rt), 0), (int(n / L / 2), 0), (int(n / L), 0),
                   (int(2 * n / L), 0), (int(rt), int(rt)), (int(2 * rt), int(rt / 2)), (int(4 * rt), int(rt / 4))]:
        if (a, b) in rows:
            print(f"    R({a},{b}) = {rows[(a,b)]:.4g}   d(a)d(b) exp(-2ab/n) = {d[a]*d[b]*math.exp(-2*a*b/n):.4g}")
    e2 = math.exp(-2)
    print(f"  compare: e^-2 (n/2) = {e2*n/2:.2f};  e^-2 n (L/2 - log L) = {e2*n*(L/2-math.log(L)):.2f}")

if __name__ == "__main__":
    main()
