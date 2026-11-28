"""
Numerical checks of the identities and elementary inequalities used in sections 3, 7a, 7b of
the paper (Section 6).  Random tests; every line prints PASS/FAIL with the worst margin.
"""
import math, random
import numpy as np
from scipy import integrate, special
random.seed(1); rng = np.random.default_rng(1)
ok = True
def report(name, cond, extra=""):
    global ok
    ok &= bool(cond)
    print(("PASS " if cond else "FAIL ") + name + ("  " + extra if extra else ""))

# (a) Proposition 1: 1 - g for the four type combinations
worst = 0.0
for _ in range(20000):
    l, u = sorted(rng.random(2)); w, v = sorted(rng.random(2)); p, q = u - l, v - w
    for ti in "AB":
        x, x2 = (l, u) if ti == "A" else (u, l)
        for tj in "AB":
            y, y2 = (v, w) if tj == "A" else (w, v)
            g = 1 - x * y - x2 * y2 + min(x, x2) * min(y, y2)
            pred = u * v - (p * q if ti == tj else 0.0)
            worst = max(worst, abs((1 - g) - pred), abs(pred - ((l * v + p * w) if ti == tj else u * v)))
report("(a) Proposition 1 (1-g = u v - [same type] p q = l v + p w)", worst < 1e-12, f"max error {worst:.1e}")

# (b) coefficient identity: sum_i z_ij = s w_j + s_A q_j for j in A
worst = 0.0
for _ in range(2000):
    n = random.randint(4, 12); a = random.randint(2, n - 2); b = random.randint(0, n - a)
    types = ["A"] * a + ["B"] * b + ["N"] * (n - a - b)
    l = rng.random(n) * 0.5; p = rng.random(n) * 0.5
    p = np.where(np.array(types) == "N", 0.0, p); u = l + p
    s = u.sum(); PA = p[np.array(types) == "A"].sum(); sA = s - PA
    w, q = rng.random() * 0.5, rng.random() * 0.5; v = w + q
    tot = sum(u[i] * v - (p[i] * q if types[i] == "A" else 0.0) for i in range(n))
    worst = max(worst, abs(tot - (s * w + sA * q)))
report("(b) worker coefficient s w + s_A q", worst < 1e-10, f"max error {worst:.1e}")

# (c) G(c,s): closed form, lower bound (7a), upper bound F(s)F(c) (7b), and E[T^2] <= 6/c^2
F = lambda t: 1.0 if t == 0 else -math.expm1(-t) / t
worst_lo = worst_hi = worst_cf = worst_T = -1e9
for _ in range(400):
    s = 10 ** random.uniform(-1, 1.5); c = s * random.random()
    val, _ = integrate.dblquad(lambda qq, ww: math.exp(-s * ww - c * qq), 0, 1, 0, lambda ww: 1 - ww, epsabs=1e-12)
    cf, _ = integrate.quad(lambda ww: math.exp(-s * ww) * (-math.expm1(-c * (1 - ww))) / c, 0, 1, epsabs=1e-13)
    lo = (1 - math.exp(-s) - s * math.exp(-c)) / (c * s)
    hi = F(s) * F(c)
    T2, _ = integrate.dblquad(lambda qq, ww: (ww + qq) ** 2 * math.exp(-s * ww - c * qq), 0, 1, 0, lambda ww: 1 - ww, epsabs=1e-12)
    worst_cf = max(worst_cf, abs(val - cf) / val)
    worst_lo = max(worst_lo, (lo - val) / val)        # must be <= 0
    worst_hi = max(worst_hi, (val - hi) / hi)        # must be <= 0
    worst_T = max(worst_T, T2 / val - 6 / c ** 2)    # must be <= 0
report("(c1) G closed form", worst_cf < 1e-8, f"max rel error {worst_cf:.1e}")
report("(c2) G >= (1 - e^-s - s e^-c)/(c s)", worst_lo <= 1e-9, f"max (lower - G)/G = {worst_lo:.2e}")
report("(c3) G <= F(s) F(c)", worst_hi <= 1e-9, f"max (G - upper)/upper = {worst_hi:.2e}")
report("(c4) E_triangle[(w+q)^2] <= 6/c^2", worst_T <= 1e-9, f"max excess {worst_T:.2e}")

# (d) Z = B(n,b) B(a, n+b-a): direct 2-dim quadrature of rho^(n-1) al^(a-1) be^(b-1) (1-al)^-a
worst = 0.0
for (n, a, b) in [(6, 2, 2), (9, 3, 2), (12, 5, 3), (15, 2, 6), (20, 7, 4)]:
    val, _ = integrate.dblquad(lambda be, al: (1 - al - be) ** (n - 1) * al ** (a - 1) * be ** (b - 1) * (1 - al) ** (-a),
                               0, 1, 0, lambda al: 1 - al, epsabs=1e-16, epsrel=1e-10)
    pred = special.beta(n, b) * special.beta(a, n + b - a)
    worst = max(worst, abs(val / pred - 1))
report("(d) Z = B(n,b) B(a,n+b-a)", worst < 1e-6, f"max rel error {worst:.1e}")

# (e) Lam(a,b): gamma form = product form; lower bound n^2/252 on the region of Step 5
lg = math.lgamma
def dk(k):
    return sum((-1) ** j / math.factorial(j) for j in range(min(k, 30) + 1)) if k != 1 else 0.0
worst = 0.0; minratio = 1e9
for n in [50, 200, 1000, 10**4, 10**6]:
    for _ in range(300):
        a = random.randint(2, n // 2); b = random.randint(2, max(2, min(n - a, 60)))
        if a + b > n: continue
        Zr = lg(n + b - a) - 2 * lg(n + b)                          # log (n+b-a-1)!/((n+b-1)!)^2
        gam_form = lg(n + 2) + lg(n + 1) - lg(n - a - b + 1) + Zr
        prod_form = sum(math.log(n - a + k) for k in range(-(b - 1), b)) - sum(math.log(n + k) for k in range(2, b)) - sum(math.log(n + k) for k in range(1, b))
        worst = max(worst, abs(gam_form - prod_form))
        if a >= math.sqrt(n) and b <= n / (4 * a):
            minratio = min(minratio, dk(a) * dk(b) * math.exp(prod_form) / (n * n / 252))
report("(e1) Lam: gamma form = product form", worst < 1e-6, f"max log error {worst:.1e}")
report("(e2) Lam >= n^2/252 on sqrt n <= a <= n/2, 2 <= b <= n/(4a)", minratio >= 1, f"min Lam/(n^2/252) = {minratio:.2f}")

# (f) c(a,b): gamma form = product form <= (n/(n-a)) exp(-b(a-1)/(n-1))
worst = 0.0; worst_ub = -1e9
for n in [20, 100, 1000, 10**5]:
    for _ in range(400):
        a = random.randint(1, n - 2); b = random.randint(1, n - a) if n - a >= 1 else 0
        if b > n - 1 or a + b > n: continue
        gam_form = lg(n + 1) - lg(n - a - b + 1) + lg(n - a) + lg(n - b) - 2 * lg(n)
        prod_form = math.log(n / (n - a)) + sum(math.log((n - a - k) / (n - 1 - k)) for k in range(b) if n - a - k > 0) \
            if all(n - a - k > 0 for k in range(b)) else None
        if prod_form is None: continue
        worst = max(worst, abs(gam_form - prod_form))
        worst_ub = max(worst_ub, gam_form - (math.log(n / (n - a)) - b * (a - 1) / (n - 1)))
report("(f1) c(a,b): gamma form = product form", worst < 1e-6, f"max log error {worst:.1e}")
report("(f2) c(a,b) <= (n/(n-a)) exp(-b(a-1)/(n-1))", worst_ub <= 1e-9, f"max log excess {worst_ub:.2e}")

# (g) hyperbolic sum of 7b(vi) and the final constant
for n in [100, 1000, 10**4, 10**5]:
    L = math.log(n)
    S = sum(0.5 * (n / (n - a)) * (1 + (n - 1) / (2 * (a - 1))) for a in range(2, n))
    I0, _ = integrate.quad(lambda t: (-math.expm1(-t)) ** n * math.exp(-t) / t, 0, 60, limit=400, points=[L])
    total = 2 * (n + 1) * n * I0 * S / n ** 2
    report(f"(g) n={n}: sum <= n(1+L) [{S:.1f} <= {n*(1+L):.1f}], I0 <= 2/(L(n+1)) + e^(1-sqrt n) [{I0:.3e} <= {2/(L*(n+1)) + math.exp(1-math.sqrt(n)):.3e}], constant {total:.3f} <= 5.9",
           S <= n * (1 + L) and I0 <= 2 / (L * (n + 1)) + math.exp(1 - math.sqrt(n)) and total <= 5.9)

# (h) shift lemma: prod F(t - eps_j) <= e^7 F(t)^N when eps_j <= min(t,2), sum eps_j <= 2t
worst = -1e9
for _ in range(20000):
    t = 10 ** random.uniform(-1.5, 1.5); N = random.randint(1, 40)
    eps = rng.random(N) ** random.choice([1, 3, 8]) * min(t, 2.0)
    if eps.sum() > 2 * t: eps *= 2 * t / eps.sum()
    lhs = sum(math.log(F(t - e)) for e in eps) - N * math.log(F(t))
    worst = max(worst, lhs)
report("(h) shift lemma, exponent <= 7", worst <= 7, f"max exponent seen {worst:.3f}")
print("ALL PASS" if ok else "SOME FAILED")
