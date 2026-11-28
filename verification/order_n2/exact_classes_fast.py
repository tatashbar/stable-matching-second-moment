"""
Exact T(a,b) (rational arithmetic) by integrating the workers first; same quantity as exact_classes.py,
fast enough for n = 5.  Uses Proposition 1 in the form: for worker j and firm i in (G),
   1 - g(i,j) = u_i w_j + beta_ij q_j,   beta_ij = l_i if i, j are moved and of the same type, else u_i
(v_j = w_j + q_j; for j not moved there is one variable y_j and the factor is 1 - u_i y_j).
int int_{w,q>0, w+q<1} w^k q^r = k! r!/(k+r+2)!.  Firms: int_{0<l<u<1} l^a u^b = 1/((a+1)(a+b+2)).
Only patterns with |A| >= |B| are computed; T(b,a) = T(a,b) (exchange M0 and M0.sigma; checked for n <= 4
by exact_classes.py).
Usage: python exact_classes_fast.py n
"""
import sys, math, itertools, time
from fractions import Fraction
from collections import defaultdict
BASE = 16

def cycles(sig):
    n = len(sig); seen = [False] * n; out = []
    for i in range(n):
        if not seen[i] and sig[i] != i:
            c = []; k = i
            while not seen[k]:
                seen[k] = True; c.append(k); k = sig[k]
            out.append(c)
    return out

def pair_prob(n, sig, typ):
    lv = [BASE ** i for i in range(n)]            # code of l_i
    uv = [BASE ** (n + i) for i in range(n)]      # code of u_i
    fact = math.factorial
    scale = fact(n)                               # every worker polynomial is multiplied by n!
    inv = [0] * n
    for i in range(n): inv[sig[i]] = i
    P = {0: 1}
    for i in range(n):                            # prod (1 - u_i)
        Q = defaultdict(int)
        for e, c in P.items():
            Q[e] += c; Q[e + uv[i]] -= c
        P = dict(Q)
    for j in range(n):
        firms = [i for i in range(n) if i != j and i != inv[j]]
        if j not in typ:
            # sum over subsets S: (-1)^|S| prod u_i / (|S|+1)
            W = defaultdict(int)
            for r in range(len(firms) + 1):
                for S in itertools.combinations(firms, r):
                    W[sum(uv[i] for i in S)] += (-1) ** r * (scale // (r + 1))
        else:
            W = defaultdict(int)
            beta = [lv[i] if (i in typ and typ[i] == typ[j]) else uv[i] for i in firms]
            ucode = [uv[i] for i in firms]
            for choice in itertools.product((0, 1, 2), repeat=len(firms)):
                k = choice.count(1); r = choice.count(2)
                code = sum(ucode[t] if c == 1 else (beta[t] if c == 2 else 0) for t, c in enumerate(choice))
                W[code] += (-1) ** (k + r) * (scale * fact(k) * fact(r) // fact(k + r + 2))
        Q = defaultdict(int)
        Wl = [(e, c) for e, c in W.items() if c != 0]
        for e1, c1 in P.items():
            for e2, c2 in Wl:
                Q[e1 + e2] += c1 * c2
        P = {e: c for e, c in Q.items() if c != 0}
    tot = Fraction(0)
    for e, c in P.items():
        den = 1
        for i in range(n):
            a = (e // lv[i]) % BASE; b = (e // uv[i]) % BASE
            den *= (a + 1) * (a + b + 2) if i in typ else (b + 1)
        tot += Fraction(c, den)
    return tot / scale ** n

def main():
    n = int(sys.argv[1])
    exact2 = {2: Fraction(9, 8), 3: Fraction(40657, 31104), 4: Fraction(3652990993, 2388787200)}
    T = defaultdict(Fraction); cache = {}
    t0 = time.time()
    for sig in itertools.permutations(range(n)):
        cyc = cycles(sig)
        for eps in itertools.product('AB', repeat=len(cyc)):
            a = sum(len(c) for c, e in zip(cyc, eps) if e == 'A'); b = sum(len(c) for c, e in zip(cyc, eps) if e == 'B')
            if a < b: continue
            key = tuple(sorted(zip([len(c) for c in cyc], eps)))
            if key not in cache:
                typ = {i: e for c, e in zip(cyc, eps) for i in c}
                cache[key] = pair_prob(n, sig, typ)
                print(f"    cycle type {key}: P_e(sigma) = {cache[key]}   [{time.time()-t0:.0f}s]", flush=True)
            T[(a, b)] += cache[key]
            if a > b: T[(b, a)] += cache[key]
    f = math.factorial(n + 1)
    total = sum(T.values()) * f
    print(f"n = {n}: E[S^2] = sum over classes = {total} = {float(total):.8f}" + (f";  known exact value {exact2[n]}: equal {total == exact2[n]}" if n in exact2 else ""))
    for (a, b) in sorted(T):
        t = T[(a, b)] * f
        print(f"  T({a},{b}) = {t} = {float(t):.8f}")
    print(f"  E[S] = T(0,0) = {float(T[(0,0)]*f):.8f};  E[S^2]/E[S]^2 = {float(total/(T[(0,0)]*f)**2):.6f};  E[S^2]/E[S] = {float(total/(T[(0,0)]*f)):.6f}")

if __name__ == "__main__":
    main()
