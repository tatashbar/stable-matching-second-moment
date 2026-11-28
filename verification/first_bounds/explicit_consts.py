"""Arithmetic check of the closed-form constants in the explicit d = 1 theorem (n >= 100).
Window s in [L-1, L+2], z = 1/(2(L+2)), 0 <= m <= sqrt(n).  Each factor is evaluated on a grid of n
to confirm that its worst value over n >= 100 is the value at n = 100 (monotonicity is argued in the text).
"""
import math
def factors(n):
    L = math.log(n); rt = math.sqrt(n)
    z = 1 / (2 * (L + 2))
    gum = math.exp(-math.exp(-2)) - math.exp(-math.e)
    f2 = math.exp(-math.e**2 / n)
    r = math.e * (L - 1) / (n - math.e)
    f3 = math.exp(-rt * r - rt * r * r)
    f4 = math.exp(1 - r)
    pi = n * (1 + 2 * rt * z) * (1 - z)**(n - 1)
    tau = 2 / (n + 1) * ((n + 2 * rt) / (1 - z)**2 + (L + 2)**2 / 2) + 6 / ((n + 1) * (n + 2)) * ((4 * n + 12 * rt) / (1 - z)**3 + (2 / 3) * (L + 2)**3)
    f6 = (1 - pi) * math.exp(-tau / (1 - pi))
    c6 = gum * f2 * f3 * f4 * f6
    # upper bound constant for E[S]
    Ed = math.exp(1 / 0.9) + math.exp(2.5) * n * 0.9**(n - 1)
    up = Ed * (L / (L - 1) + 2 * math.exp(-math.e) + (n + 1) * L * math.exp(-(n - 1) / rt))
    return dict(gum=gum, f2=f2, f3=f3, f4=f4, pi=pi, tau=tau, f6=f6, c6=c6, lower=c6 * (n + 1) * L / (40 * n * (L + 2)), upper=up)
prev = None
for n in [100, 101, 110, 150, 200, 400, 1000, 10**4, 10**5, 10**6, 10**8, 10**12]:
    f = factors(n)
    print(n, {k: round(v, 6) for k, v in f.items()})
# monotonicity scan
import numpy as np
ns = np.unique(np.round(np.logspace(2, 9, 4000)).astype(np.int64))
vals = [factors(int(n)) for n in ns]
for k in ('f2', 'f3', 'f4', 'f6', 'c6', 'lower'):
    a = np.array([v[k] for v in vals]); print(k, 'nondecreasing in n:', bool(np.all(np.diff(a) >= -1e-15)), 'min', a.min())
for k in ('pi', 'tau', 'upper'):
    a = np.array([v[k] for v in vals]); print(k, 'nonincreasing in n:', bool(np.all(np.diff(a) <= 1e-15)), 'max', a.max())
print('1/lower at n=100:', 1 / factors(100)['lower'])
