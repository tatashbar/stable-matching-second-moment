"""Numerical evaluation of the PROVED lower bound (Proposition P, 'Jensen chain') for general d.

  E[S^2] >= N_M * sum_m C(n,m) d2(m) J_m,   N_M = (n+d)!/d!                       (Lemma 4)
  (n+m-1)! J_m >= int (1-e^-s)^n rho(s)^m exp(rho(s) - d s) (1-pi) exp(-tau/(1-pi)) ds/s   (Prop. P)
  rho(s) = 1 - s/(e^s-1)
  tau = 2/(n+1) [ (n+2m)/(1-z)^2 + d s^2/2 ] + 6/((n+1)(n+2)) [ (4n+12m)/(1-z)^3 + (2/3) d s^3 ]
  pi  = n (1+2 m z) (1-z)^(n-1),   any z = z(s) in (0, 1/(2s)].
For each s the script takes the best z on a grid (any choice is valid).  The s-integral is a
trapezoid rule on a fine grid over a range where the integrand is non-negligible (a smaller range
only lowers the bound).  Output: the bound on E[S^2], the m = 0 term (a lower bound on E[S]),
and normalisations.
"""
import sys, math
import numpy as np

def c2(M):
    out = []
    for m in range(M + 1):
        out.append(sum((-2.0)**l / math.factorial(l) * (m + 1 - l) for l in range(min(m, 80) + 1)))
    return out

def chain(n, d, mmax=None, verbose=False):
    sstar = math.log((n + d) / d)
    s = np.linspace(max(0.05, sstar - 6.0), sstar + 12.0, 4001)
    rho = 1.0 - s / np.expm1(s)
    base = n * np.log1p(-np.exp(-s)) - d * s + rho - np.log(s)      # log of (1-e^-s)^n e^{rho - d s}/s
    zgrid = np.array([1.0, 0.8, 0.65, 0.5, 0.4, 0.3, 0.22, 0.16, 0.12, 0.09])  # multiples of 1/(2s)
    if mmax is None:
        mmax = int(min(n, 6 * math.sqrt(n) + 10))
    cm = c2(mmax)
    lg = math.lgamma
    total = 0.0; terms = []
    for m in range(0, mmax + 1):
        if m == 1: terms.append(0.0); continue
        best = np.full_like(s, -np.inf)
        for zf in zgrid:
            z = np.minimum(zf / (2.0 * s), 0.5)
            pi = n * (1 + 2 * m * z) * np.exp((n - 1) * np.log1p(-z))
            tau = 2.0 / (n + 1) * ((n + 2 * m) / (1 - z)**2 + d * s**2 / 2) \
                + 6.0 / ((n + 1) * (n + 2)) * ((4 * n + 12 * m) / (1 - z)**3 + (2.0 / 3) * d * s**3)
            ok = pi < 0.9
            val = np.where(ok, np.log(np.where(ok, 1 - pi, 1.0)) - tau / np.where(ok, 1 - pi, 1.0), -np.inf)
            best = np.maximum(best, val)
        logint = base + m * np.log(rho) + best
        pref = lg(n + d + 1) - lg(d + 1) + lg(n + 1) - lg(n - m + 1) - lg(n + m)   # N_M C(n,m) m!/(n+m-1)!
        f = np.exp(logint + pref)
        I = float(((f[1:] + f[:-1]) * 0.5 * np.diff(s)).sum())
        t = cm[m] * I
        terms.append(t); total += t
    return total, terms

if __name__ == "__main__":
    d = int(sys.argv[1])
    print(f"d={d}:  n | bound on E[S^2] | m=0 term (lower bound on E[S]) | bound/(n^2/(d s*)) | (bound - m0)/(n * m0)")
    for n in map(int, sys.argv[2:]):
        tot, terms = chain(n, d)
        sstar = math.log((n + d) / d)
        print(f"{n:8d} | {tot:12.4f} | {terms[0]:10.4f} | {tot / (n * n / (d * sstar)):.5f} | {(tot - terms[0]) / (n * terms[0]):.5f}", flush=True)
