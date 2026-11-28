"""Same check as exact_pair.py (exact pair formula of Lemma 2, summed over all sigma and type
patterns), with hand-rolled exact polynomial arithmetic so that n = 4 finishes quickly.
Variables per index i: lo_i, hi_i (firm side min / max), lo2_i, hi2_i (worker side min / max).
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

def pair_prob(n, sig, eps):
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
    one = mono()
    P = {one: 1}
    for i in range(n):
        P = pmul(P, {one: 1, mono(HI(i)): -1})
        for j in range(n):
            if j == i or j == sig[i]: continue
            mx = LO(i) if i in typ else HI(i)
            my = LO2(j) if j in typ else HI2(j)
            f = defaultdict(int)
            f[one] += 1; f[mono(X[i], Y[j])] -= 1; f[mono(XP[i], YP[j])] -= 1; f[mono(mx, my)] += 1
            P = pmul(P, {e: c for e, c in f.items() if c != 0})
    # integrate: lo over (0, hi), lo2 over (0, hi2) for i in D; then hi, hi2 over (0,1)
    tot = Fraction(0)
    for e, c in P.items():
        v = Fraction(c)
        for i in range(n):
            if i in typ:
                a, b = e[LO(i)], e[HI(i)]
                v *= Fraction(1, a + 1) * Fraction(1, a + b + 2)
                a, b = e[LO2(i)], e[HI2(i)]
                v *= Fraction(1, a + 1) * Fraction(1, a + b + 2)
            else:
                v *= Fraction(1, e[HI(i)] + 1) * Fraction(1, e[HI2(i)] + 1)
        tot += v
    return tot

exact2 = {2: Fraction(9, 8), 3: Fraction(40657, 31104), 4: Fraction(3652990993, 2388787200)}
n = int(sys.argv[1])
tot = Fraction(0); cache = {}
for sig in itertools.permutations(range(n)):
    cyc = cycles(sig)
    for eps in itertools.product('AB', repeat=len(cyc)):
        k2 = tuple(sorted(zip([len(c) for c in cyc], eps)))
        if k2 not in cache:
            cache[k2] = pair_prob(n, sig, eps)
            print(k2, cache[k2], flush=True)
        tot += cache[k2]
val = math.factorial(n + 1) * tot
print('n', n, 'pair formula:', val, 'exact:', exact2.get(n), val == exact2.get(n))
