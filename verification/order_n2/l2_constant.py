"""Constants of Theorem L2 (section 7a): the number of classes in Reg and the resulting bound, with floors.
E[S^2] >= 2 * Nreg(n) * (n^2/252) * 0.0017/(n (L+1)),  Nreg(n) = sum_{a=ceil(sqrt n)}^{floor(n/(128(L+1)))} (floor(n/(4a)) - 1).
Also the closed-form lower bound Nreg >= n h(n), h(n) = (1/4)(L/2 - log(128(L+1)) - n^-1/2) - 1/(64(L+1)),
and the three 'n >= n0' inequalities of Step 3 at n = 10^4 and above."""
import math
def nreg(n):
    L = math.log(n); a0 = math.isqrt(n - 1) + 1; a1 = int(n // (128 * (L + 1)))
    return sum(n // (4 * a) - 1 for a in range(a0, a1 + 1)), a0, a1
print(" n        a0      a1       Nreg/n     h(n)     bound/n^2 (floors)   bound/n^2 (h)")
for e in [6.5, 6.7, 7, 7.5, 8, 9, 10, 12]:
    n = int(round(10 ** e)); L = math.log(n)
    if n > 2 * 10**10:
        N = None
    else:
        N, a0, a1 = nreg(n)
    h = 0.25 * (L / 2 - math.log(128 * (L + 1)) - n ** -0.5) - 1 / (64 * (L + 1))
    k = 2 * 0.0017 / (252 * (L + 1))
    print(f"{n:.3g}  " + (f"{a0:7d} {a1:8d}  {N/n:9.5f}" if N is not None else " " * 28) + f"  {h:8.5f}   " + (f"{k*N/n:.3e}" if N is not None else "    -    ") + f"           {k*h:.3e}")
print("limit of bound/n^2: 2*(1/8)*0.0017/252 =", 2 * 0.125 * 0.0017 / 252)
print("Step 3 inequalities:")
for n in [10**4, 10**5, 10**7, 10**9]:
    L = math.log(n); mfrac = 1 / (64 * (L + 1))
    worst_k = 0; worst_g = 1; worst_p = 1
    for s in [L, L + 0.5, L + 1]:
        pg = 1 - 4 * s * mfrac * 1.0 - n * math.exp(-(n - 1) / (4 * s))      # Markov: 4 s m/n
        kq = (1 + 2 * mfrac) * (4 + 2 * s * s / n + 12 * mfrac * s * s / (s - 0.25) ** 2)
        g0 = 1 - (1 + 1.3 * s) * math.exp(-s)
        worst_p = min(worst_p, pg); worst_k = max(worst_k, kq); worst_g = min(worst_g, 1 - mfrac * n * (1 - g0))
    print(f"  n = {n:.0e}: P(Good) >= {worst_p:.4f} (need 7/8 = 0.875);  kappa0 E[q_u] <= {worst_k:.4f} (need 4.1);  gam0^m >= {worst_g:.4f} (need 0.97)")
