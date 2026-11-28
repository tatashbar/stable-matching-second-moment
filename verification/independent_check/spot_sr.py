# Independent check, independently written code.  Spot checks of every identity and inequality used in sections 3, 7b
# and 7a of the paper (Section 6), on random parameter values.  Prints one line per check with the worst case.
import math, random, itertools
import numpy as np
import mpmath as mp

random.seed(20261128)
rng = np.random.default_rng(20261128)
mp.mp.dps = 30


def F(u):
    return 1.0 if u == 0 else (1 - math.exp(-u)) / u


def d(k):  # D_k / k!
    return sum((-1) ** l / math.factorial(l) for l in range(k + 1)) if k < 25 else math.exp(-1)


# ---- 1. Proposition 1 -------------------------------------------------------------------------
worst = 0.0
for _ in range(200000):
    ti = random.choice([None, 'A', 'B']); tj = random.choice([None, 'A', 'B'])
    l, u = sorted((random.random(), random.random())); w, v = sorted((random.random(), random.random()))
    if ti is None: x = xp = u; l = u
    elif ti == 'A': x, xp = l, u
    else: x, xp = u, l
    if tj is None: y = yp = v; w = v
    elif tj == 'A': y, yp = v, w
    else: y, yp = w, v
    g = 1 - x * y - xp * yp + min(x, xp) * min(y, yp)
    p, q = u - l, v - w
    t = 1 if (ti is not None and ti == tj) else 0
    worst = max(worst, abs((1 - g) - (u * v - t * p * q)), abs((1 - g) - (l * v + p * w)) if t else 0.0)
    assert u * v - t * p * q >= -1e-15
print("1. Proposition 1 (1-g = uv - t pq = lv + pw when same type): max abs error %.2e" % worst)


# ---- 2. worker sums of 7b (ii), from g of Lemma 2 ----------------------------------------------
def random_instance(n):
    while True:
        sig = list(rng.permutation(n))
        if any(sig[i] != i for i in range(n)):
            break
    typ = [None] * n
    seen = [False] * n
    for i in range(n):
        if not seen[i] and sig[i] != i:
            ty = random.choice('AB'); k = i
            while not seen[k]:
                seen[k] = True; typ[k] = ty; k = sig[k]
    return sig, typ


worst = 0.0
for _ in range(3000):
    n = random.randint(3, 9)
    sig, typ = random_instance(n)
    inv = [0] * n
    for i in range(n): inv[sig[i]] = i
    l = [random.random() * 0.5 for _ in range(n)]; p = [random.random() * 0.5 if typ[i] else 0.0 for i in range(n)]
    w = [random.random() * 0.5 for _ in range(n)]; q = [random.random() * 0.5 if typ[i] else 0.0 for i in range(n)]
    u = [l[i] + p[i] for i in range(n)]; v = [w[i] + q[i] for i in range(n)]
    x = [l[i] if typ[i] != 'B' else u[i] for i in range(n)]; xp = [u[i] if typ[i] != 'B' else l[i] for i in range(n)]
    y = [v[j] if typ[j] != 'B' else w[j] for j in range(n)]; yp = [w[j] if typ[j] != 'B' else v[j] for j in range(n)]
    s = sum(u)
    PT = {'A': sum(p[i] for i in range(n) if typ[i] == 'A'), 'B': sum(p[i] for i in range(n) if typ[i] == 'B')}
    for j in range(n):
        jp = inv[j]
        tot = 0.0
        for i in range(n):
            if i == j or i == jp: continue
            tot += x[i] * y[j] + xp[i] * yp[j] - min(x[i], xp[i]) * min(y[j], yp[j])
        if typ[j] is None:
            form = (s - u[j]) * v[j]
        else:
            sT = s - PT[typ[j]]
            form = (s - u[j] - u[jp]) * w[j] + (sT - l[j] - l[jp]) * q[j]
            assert sT - l[j] - l[jp] >= -1e-12 and s - u[j] - u[jp] >= sT - l[j] - l[jp] - 1e-12
        worst = max(worst, abs(tot - form))
print("2. 7b(ii) worker sums, from Lemma 2's g with the two firms j, j' removed: max abs error %.2e" % worst)


# ---- 3. G(c, s) ---------------------------------------------------------------------------------
def G_num(c, s):
    return float(mp.quad(lambda w_: mp.exp(-s * w_) * (1 - mp.exp(-c * (1 - w_))) / c, [0, 1]))


worst_up = 0.0; worst_lo = 0.0; worst_id = 0.0
for _ in range(400):
    s = math.exp(random.uniform(-3, 4)); c = s * random.random() if random.random() < 0.7 else math.exp(random.uniform(-3, 4))
    Gn = G_num(c, s)
    if _ < 40:
        G2 = float(mp.quad(lambda w_, q_: mp.exp(-s * w_ - c * q_) if w_ + q_ < 1 else 0, [0, 1], [0, 1])) if False else None
    worst_up = max(worst_up, Gn / (F(s) * F(c)))
    if c <= s:
        lo = (1 - math.exp(-s) - s * math.exp(-c)) / (c * s)
        worst_lo = max(worst_lo, lo / Gn)
        closed = (F(s) - math.exp(-c) * F(s - c)) / c
        worst_id = max(worst_id, abs(closed - Gn) / Gn)
print("3. G(c,s): max G/(F(s)F(c)) = %.6f (must be <= 1); max lower/G = %.6f (<= 1); closed form rel err %.1e" % (worst_up, worst_lo, worst_id))
# G as a double integral over the triangle (a few values)
worst = 0.0
for _ in range(6):
    s = random.uniform(0.5, 8); c = random.uniform(0.2, s)
    Gd = float(mp.quad(lambda w_: mp.quad(lambda q_: mp.exp(-s * w_ - c * q_), [0, 1 - w_]), [0, 1]))
    worst = max(worst, abs(Gd - G_num(c, s)) / Gd)
print("   G as triangle integral vs one-dimensional form: rel err %.1e" % worst)

# ---- 4. shift lemma ------------------------------------------------------------------------------
worst = -1e9
for _ in range(200000):
    t = math.exp(random.uniform(-4, 5)); xx = t * random.random() ** random.choice([0.3, 1, 3])
    lhs = math.log(F(t - xx)) - math.log(F(t)); rhs = xx * min(0.5, 1 / (t - xx) if t > xx else 1e300)
    worst = max(worst, lhs - rhs)
print("4a. log F(t-x) - log F(t) - x min(1/2, 1/(t-x)): max = %.3e (must be <= 0)" % worst)
best = 0.0
for _ in range(60000):
    t = math.exp(random.uniform(-3, 6)); cap = min(t, 2.0)
    N = random.randint(1, 60)
    mode = random.random()
    if mode < 0.4:      # three big ones and many small
        eps = [cap * random.uniform(0.9, 1)] * 3 + [random.random() * cap * 0.5 for _ in range(N)]
    elif mode < 0.7:
        eps = [cap * random.random() for _ in range(N)]
    else:
        eps = [min(cap, t / 2 * random.uniform(0.9, 1.0)) for _ in range(N)]
    tot = 0.0; out = []
    for e_ in eps:
        if tot + e_ <= 2 * t:
            out.append(e_); tot += e_
    val = sum(math.log(F(t - e_)) - math.log(F(t)) for e_ in out)
    best = max(best, val)
print("4b. shift claim: max over random admissible eps of sum log F(t-eps_j)/F(t) = %.4f (claim: <= 7)" % best)

# ---- 5. J(a,b) <= B(a,n-a) B(b,n-b) ------------------------------------------------------------
worst = 0.0
for (n, a, b) in [(6, 2, 2), (8, 3, 2), (10, 4, 3), (12, 2, 5), (15, 7, 2), (20, 10, 5), (20, 15, 4), (30, 20, 9), (9, 6, 3), (40, 37, 2)]:
    J = mp.quad(lambda al: mp.quad(lambda be: (1 - al - be) ** (n - 1) * al ** (a - 1) * be ** (b - 1) * (1 - al) ** (-a) * (1 - be) ** (-b), [0, 1 - al]), [0, 1])
    BB = mp.beta(a, n - a) * mp.beta(b, n - b)
    worst = max(worst, float(J / BB))
    print("   n=%d a=%d b=%d  J/(B B) = %.5f   exp(-ab/n) = %.5f" % (n, a, b, float(J / BB), math.exp(-a * b / n)))
print("5. max J/(B(a,n-a)B(b,n-b)) = %.5f (must be <= 1)" % worst)

# ---- 6. c(a,b) ------------------------------------------------------------------------------------
worst = 0.0; worst2 = -1e9
for _ in range(20000):
    n = random.randint(4, 3000); a = random.randint(1, n - 2); b = random.randint(1, n - a)
    if a > n - 1 or b > n - 1: continue
    lg = math.lgamma(n + 1) - math.lgamma(n - a - b + 1) + math.lgamma(n - a) + math.lgamma(n - b) - 2 * math.lgamma(n)
    lp = math.log(n / (n - a)) + sum(math.log((n - a - k) / (n - 1 - k)) for k in range(b))
    worst = max(worst, abs(lg - lp))
    worst2 = max(worst2, lg - (math.log(n / (n - a)) - b * (a - 1) / (n - 1)))
print("6. c(a,b): gamma form vs product form, max abs log difference %.1e; max log c - log bound = %.3e (<= 0)" % (worst, worst2))

# ---- 7. the sum over classes -------------------------------------------------------------------
for n in (100, 400, 1600, 6400):
    dv = np.array([d(k) for k in range(n + 1)]); dv[1] = 0.0
    lgam = np.array([math.lgamma(k) if k > 0 else 0.0 for k in range(2 * n + 3)])
    tot = 0.0
    for a in range(0, n):
        bs = np.arange(0, min(n - a, n - 1) + 1)
        if a == 0: bs = bs[bs >= 2]
        if len(bs) == 0: continue
        logc = lgam[n + 1] - lgam[n - a - bs + 1] + lgam[n - a] + lgam[n - bs] - 2 * lgam[n]
        tot += dv[a] * float(np.sum(dv[bs] * np.exp(logc)))
    print("7. n=%d: sum over classes (a,b<=n-1, not (0,0)) of d(a)d(b)c(a,b) = %.1f; bound 2n(1+log n) = %.1f; ratio %.3f; sum/(n log n) = %.3f"
          % (n, tot, 2 * n * (1 + math.log(n)), tot / (2 * n * (1 + math.log(n))), tot / (n * math.log(n))))

# ---- 8. I0 -------------------------------------------------------------------------------------------
for n in (100, 1000, 10 ** 4, 10 ** 6):
    L = math.log(n)
    I0 = float(mp.quad(lambda s: (1 - mp.exp(-s)) ** n * mp.exp(-s) / s, [0, L / 2, L, 2 * L, 6 * L, mp.inf]))
    bd = 2 / (L * (n + 1)) + math.exp(1 - math.sqrt(n))
    print("8. n=%d: I0 = %.6e, bound = %.6e, ratio %.4f; (n+1) L I0 = %.4f; total (vi) bound / (e^21 n^2) = %.4f"
          % (n, I0, bd, I0 / bd, (n + 1) * L * I0, 2 * (n + 1) * n * bd * n * (1 + L) / n ** 2))

# ---- 9. classes (n,0) ---------------------------------------------------------------------------------
worst = 0.0
for _ in range(60):
    n = random.choice([5, 10, 30, 100]); s = math.exp(random.uniform(-1, 4))
    J = float(mp.quad(lambda t: (1 - t) ** (n - 1) / t * (1 - mp.exp(-s * t)) ** n, [0, min(1, 1 / (2 * s)), 1]))
    bd = 2.0 ** (-n) / n + 2 * s * math.exp(-(n - 1) / (2 * s))
    worst = max(worst, J / bd)
print("9. class (n,0): max J/bound = %.4f (<= 1); (n+1) n e^(-sqrt(2n-2)) at n=100: %.5f" % (worst, 101 * 100 * math.exp(-math.sqrt(198))))

# ---- 10. 7a: Z, Lam, constants ---------------------------------------------------------------------
worst = 0.0
for (n, a, b) in [(6, 2, 2), (9, 3, 2), (12, 5, 3), (20, 8, 4), (15, 2, 6)]:
    Z = mp.quad(lambda al: mp.quad(lambda be: (1 - al - be) ** (n - 1) * al ** (a - 1) * be ** (b - 1) * (1 - al) ** (-a), [0, 1 - al]), [0, 1])
    worst = max(worst, abs(float(Z / (mp.beta(n, b) * mp.beta(a, n + b - a))) - 1))
print("10a. Z = B(n,b) B(a,n+b-a): max rel err %.1e" % worst)
worst = 0.0; lowest = 1e9
for _ in range(4000):
    n = random.choice([10 ** 4, 10 ** 5, 10 ** 6, 10 ** 7, 10 ** 8])
    a = random.randint(int(math.sqrt(n)) + 1, n // 2); b = random.randint(2, max(2, n // (4 * a)))
    if b > n / (4 * a): continue
    m = a + b
    l1 = math.lgamma(n + 2) + math.lgamma(n + 1) - math.lgamma(a + 1) - math.lgamma(b + 1) - math.lgamma(n - m + 1) \
        + (math.lgamma(n) + math.lgamma(b) - math.lgamma(n + b) + math.lgamma(a) + math.lgamma(n + b - a) - math.lgamma(n + b)) \
        - math.lgamma(n) - math.lgamma(a) - math.lgamma(b) + math.lgamma(a + 1) + math.lgamma(b + 1)   # Lam/(d(a)d(b))
    l2 = math.lgamma(n + 2) + math.lgamma(n + 1) + math.lgamma(n + b - a) - math.lgamma(n - m + 1) - 2 * math.lgamma(n + b)
    worst = max(worst, abs(l1 - l2))
    lowest = min(lowest, math.exp(l2) / 9 / (n * n / 252))
print("10b. Lam formula (definition vs closed form): max abs log diff %.1e (lgamma rounding at n = 1e8 is about 1e-6); min Lam_lower/(n^2/252) with d = 1/3: %.3f (>= 1)" % (worst, lowest))
# E[T^2] <= 6/c^2
worst = 0.0
for _ in range(20):
    s = random.uniform(1, 20); c = random.uniform(0.3, s)
    num = mp.quad(lambda w_: mp.quad(lambda q_: (w_ + q_) ** 2 * mp.exp(-s * w_ - c * q_), [0, 1 - w_]), [0, 1])
    den = mp.quad(lambda w_: mp.quad(lambda q_: mp.exp(-s * w_ - c * q_), [0, 1 - w_]), [0, 1])
    worst = max(worst, float(num / den) * c * c / 6)
print("10c. E[T^2] c^2/6 on the triangle: max %.4f (<= 1)" % worst)
# E[q_u | R, P_A, P_B] by Monte Carlo
n, a, b = 40, 6, 4; R, PA, PB = 3.0, 0.5, 0.3
dl = rng.dirichlet(np.ones(n), 200000); dA = rng.dirichlet(np.ones(a), 200000); dB = rng.dirichlet(np.ones(b), 200000)
uu = R * dl; uu[:, :a] += PA * dA; uu[:, a:a + b] += PB * dB
mc_ = float((uu ** 2).sum(axis=1).mean())
form = 2 * R * R / (n + 1) + 2 * R * (PA + PB) / n + 2 * PA * PA / (a + 1) + 2 * PB * PB / (b + 1)
print("10d. E_U[q_u] Monte Carlo %.5f vs formula %.5f" % (mc_, form))
# constants
print("10e. 0.97*(7/8)*exp(-4.1*8/7) = %.5f; times 0.36*0.63 = %.6f; (1/9) e^-1.25 /8 = 1/%.1f; 0.0017/1008 = %.3e"
      % (0.97 * 0.875 * math.exp(-4.1 * 8 / 7), 0.97 * 0.875 * math.exp(-4.1 * 8 / 7) * 0.36 * 0.63, 1 / (math.exp(-1.25) / 72), 0.0017 / 1008))
for n in (10 ** 4, 10 ** 5, 10 ** 7):
    L = math.log(n); s = L + 1; mm = n / (64 * (L + 1))
    pg = 1 - 1 / 16 - n * math.exp(-(n - 1) / (4 * (L + 1)))
    kq = max((1 + 2 * mm / n) * (4 + 2 * s_ * s_ / n + 12 * mm * s_ * s_ / (n * (s_ - 0.25) ** 2)) for s_ in (L, L + 1))
    gm = (1 - (1 + 1.3 * L) / n) ** mm
    print("10f. n=%.0e: P(Good) >= %.4f (need 0.875); kappa0 E[q_u] <= %.4f (need 4.1); gam0^m >= %.4f (need 0.97)" % (n, pg, kq, gm))
# class count of Step 6 and the constant actually proved
for n in (5 * 10 ** 6, 10 ** 7, 10 ** 8, 10 ** 10, 10 ** 13, 10 ** 16, 10 ** 20):
    L = math.log(n); lo = math.ceil(math.sqrt(n)); hi = math.floor(n / (128 * (L + 1)))
    if hi < lo:
        print("10g. n=%.0e: Reg is empty" % n); continue
    if hi - lo < 5 * 10 ** 6:
        cntc = sum(max(0, n // (4 * a_) - 1) for a_ in range(lo, hi + 1))
    else:
        cntc = (n / 4) * math.log(hi / lo) - 2 * (hi - lo)   # integral approximation for huge ranges
    claimed = (n / 4) * math.log(math.sqrt(n) / (128 * (L + 1))) - n / 4 - n / (64 * (L + 1))
    const = 2 * cntc * (1 / 252) * 0.0017 / (L + 1) / n
    print("10g. n=%.0e: classes in Reg = %.4g (notes' lower bound %.4g; nL/8 = %.4g); constant proved at this n: E[S^2] >= %.2e n^2" % (n, cntc, claimed, n * L / 8, const))
