"""General d (n firms, n + d workers): exact checks.
(1) exact pair formula (Lemma 2 with the factor (1 - max)^d), summed over all sigma and type patterns,
    times (n+d)!/d!, against E[S^2] from exhaustive enumeration of all rank profiles (own brute force);
(2) Lemma 4:  E[S^2] >= (n+d)!/d! * sum_m C(n,m) d2(m) J_m,   J_m = int Phi_d prod_{i<=m} x_i y_i.
Usage: python exact_gen_d.py n d [brute]
"""
import sys, math, itertools
from fractions import Fraction
from collections import defaultdict

def cycles(sig):
    n = len(sig); seen = [False]*n; out = []
    for i in range(n):
        if not seen[i] and sig[i] != i:
            c = []; k = i
            while not seen[k]:
                seen[k] = True; c.append(k); k = sig[k]
            out.append(c)
    return out

def pmul(P, Q):
    R = defaultdict(int)
    for e1, c1 in P.items():
        for e2, c2 in Q.items():
            R[tuple(a + b for a, b in zip(e1, e2))] += c1 * c2
    return {e: c for e, c in R.items() if c != 0}

def integrate(P, n, typ):
    LO, HI, LO2, HI2 = (lambda i: i), (lambda i: n + i), (lambda i: 2*n + i), (lambda i: 3*n + i)
    tot = Fraction(0)
    for e, c in P.items():
        v = Fraction(c)
        for i in range(n):
            if i in typ:
                a, b = e[LO(i)], e[HI(i)];  v *= Fraction(1, a + 1) * Fraction(1, a + b + 2)
                a, b = e[LO2(i)], e[HI2(i)]; v *= Fraction(1, a + 1) * Fraction(1, a + b + 2)
            else:
                v *= Fraction(1, e[HI(i)] + 1) * Fraction(1, e[HI2(i)] + 1)
        tot += v
    return tot

def pair_prob(n, d, sig, eps):
    cyc = cycles(sig); typ = {}
    for c, e in zip(cyc, eps):
        for i in c: typ[i] = e
    NV = 4 * n
    LO, HI, LO2, HI2 = (lambda i: i), (lambda i: n + i), (lambda i: 2*n + i), (lambda i: 3*n + i)
    def mono(*vs):
        e = [0] * NV
        for v in vs: e[v] += 1
        return tuple(e)
    X = {}; XP = {}; Y = {}; YP = {}
    for i in range(n):
        if i not in typ:
            X[i] = XP[i] = HI(i); Y[i] = YP[i] = HI2(i)
        elif typ[i] == 'A':
            X[i], XP[i] = LO(i), HI(i); Y[i], YP[i] = HI2(i), LO2(i)
        else:
            X[i], XP[i] = HI(i), LO(i); Y[i], YP[i] = LO2(i), HI2(i)
    one = mono(); P = {one: 1}
    for i in range(n):
        for _ in range(d):
            P = pmul(P, {one: 1, mono(HI(i)): -1})
        for j in range(n):
            if j == i or j == sig[i]: continue
            mx = LO(i) if i in typ else HI(i)
            my = LO2(j) if j in typ else HI2(j)
            f = defaultdict(int)
            f[one] += 1; f[mono(X[i], Y[j])] -= 1; f[mono(XP[i], YP[j])] -= 1; f[mono(mx, my)] += 1
            P = pmul(P, {e: c for e, c in f.items() if c != 0})
    return integrate(P, n, typ)

def J(n, d, m):
    NV = 4 * n
    HI, HI2 = (lambda i: n + i), (lambda i: 3*n + i)
    def mono(*vs):
        e = [0] * NV
        for v in vs: e[v] += 1
        return tuple(e)
    one = mono(); P = {one: 1}
    for i in range(n):
        for _ in range(d): P = pmul(P, {one: 1, mono(HI(i)): -1})
        if i < m: P = pmul(P, {mono(HI(i), HI2(i)): 1})
        for j in range(n):
            if j != i: P = pmul(P, {one: 1, mono(HI(i), HI2(j)): -1})
    return integrate(P, n, {})

def d2(m):
    return sum(Fraction((-2)**l, math.factorial(l)) * (m + 1 - l) for l in range(m + 1)) * math.factorial(m)

def brute(n, d):
    """Exhaustive enumeration over all rank profiles. Returns (E[S], E[S^2]) exactly."""
    N = n + d
    fperms = list(itertools.permutations(range(N)))   # firm's rank of each worker
    wperms = list(itertools.permutations(range(n)))   # worker's rank of each firm
    injs = list(itertools.permutations(range(N), n))
    # For fixed firm ranks, stability of mu factorises over workers:
    # worker j's ranking must satisfy: for all i with firm i preferring j to mu(i): if j unmatched -> fail;
    # else j ranks mu^-1(j) above i.  Count worker rankings allowing BOTH mu and mu' for pairs.
    tot1 = Fraction(0); tot2 = Fraction(0); cnt = 0
    for fr in itertools.product(fperms, repeat=n):
        cnt += 1
        # for each matching: per worker j, the set of worker-rankings (as bitmask over wperms) that are OK
        masks = []
        for mu in injs:
            inv = {mu[i]: i for i in range(n)}
            per = []; dead = False
            for j in range(N):
                want = [i for i in range(n) if mu[i] != j and fr[i][j] < fr[i][mu[i]]]
                if j not in inv:
                    if want: dead = True; break
                    per.append((1 << len(wperms)) - 1)
                else:
                    k = inv[j]; b = 0
                    for t, wp in enumerate(wperms):
                        if all(wp[k] < wp[i] for i in want): b |= 1 << t
                    per.append(b)
            masks.append(None if dead else per)
        alive = [p for p in masks if p is not None]
        W = len(wperms)
        for a in alive:
            pr = Fraction(1)
            for j in range(N): pr *= Fraction(bin(a[j]).count('1'), W)
            tot1 += pr
            for b in alive:
                pr2 = Fraction(1)
                for j in range(N): pr2 *= Fraction(bin(a[j] & b[j]).count('1'), W)
                tot2 += pr2
    return tot1 / cnt, tot2 / cnt

n, d = int(sys.argv[1]), int(sys.argv[2])
NM = Fraction(math.factorial(n + d), math.factorial(d))
tot = Fraction(0); cache = {}
for sig in itertools.permutations(range(n)):
    cyc = cycles(sig)
    for eps in itertools.product('AB', repeat=len(cyc)):
        k2 = tuple(sorted(zip([len(c) for c in cyc], eps)))
        if k2 not in cache: cache[k2] = pair_prob(n, d, sig, eps)
        tot += cache[k2]
pair = NM * tot
Js = [J(n, d, m) for m in range(n + 1)]
ES = NM * Js[0]
LB = NM * sum(math.comb(n, m) * d2(m) * Js[m] for m in range(n + 1))
print(f"n={n} d={d}: E[S] = {ES} ({float(ES):.6f});  pair formula E[S^2] = {pair} ({float(pair):.6f});  Lemma 4 bound = {LB} ({float(LB):.6f})  ok: {LB <= pair}")
if len(sys.argv) > 3:
    b1, b2 = brute(n, d)
    print(f"   brute force over all profiles: E[S] = {b1}, E[S^2] = {b2};  match: {b1 == ES and b2 == pair}")
