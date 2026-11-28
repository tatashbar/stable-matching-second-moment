"""
Exact check (rational arithmetic) of Proposition 1 and of the class accounting of the paper (Section 6).

For every permutation sigma and type pattern e, P_e(sigma) is computed as the integral of
    prod_{(G)} (1 - u_i v_j + t_ij (u_i - l_i)(v_j - w_j)) * prod_i (1 - u_i)
(the form of Proposition 1: t_ij = 1 iff i and j are moved and of the same type), over
0 < l_i < u_i < 1, 0 < w_j < v_j < 1 for moved indices and 0 < u_i, v_j < 1 otherwise.
T(a,b) = (n+1)! * sum of P_e(sigma) over the class (a,b);  sum over classes = E[S^2].
The exact E[S^2] used for comparison come from an independent enumeration of preference profiles
(earlier program, common/exact.py): 9/8, 40657/31104, 3652990993/2388787200 for n = 2, 3, 4.
Also printed: Bare(a,b) of Theorem U (without the factor e^21) and T/Bare.
Usage: python exact_classes.py n
"""
import sys, math, itertools
from fractions import Fraction
from collections import defaultdict

def cycles(sig):
    n = len(sig); seen = [False] * n; out = []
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
            R[tuple(x + y for x, y in zip(e1, e2))] += c1 * c2
    return {e: c for e, c in R.items() if c != 0}

def pair_prob(n, sig, typ):
    NV = 4 * n
    Lo, U, W, V = (lambda i: i), (lambda i: n + i), (lambda i: 2 * n + i), (lambda i: 3 * n + i)
    def mono(*vs):
        e = [0] * NV
        for v in vs: e[v] += 1
        return tuple(e)
    one = mono()
    P = {one: 1}
    for i in range(n):
        P = pmul(P, {one: 1, mono(U(i)): -1})                       # (W): 1 - u_i
        for j in range(n):
            if j == i or j == sig[i]: continue                      # the pairs of (G)
            f = defaultdict(int)
            f[one] += 1; f[mono(U(i), V(j))] -= 1                   # 1 - u_i v_j
            if i in typ and j in typ and typ[i] == typ[j]:          # + (u_i - l_i)(v_j - w_j)
                f[mono(U(i), V(j))] += 1; f[mono(U(i), W(j))] -= 1
                f[mono(Lo(i), V(j))] -= 1; f[mono(Lo(i), W(j))] += 1
            P = pmul(P, {e: c for e, c in f.items() if c != 0})
    tot = Fraction(0)
    for e, c in P.items():
        v = Fraction(c)
        for i in range(n):
            if i in typ:
                a, b = e[Lo(i)], e[U(i)]; v *= Fraction(1, (a + 1) * (a + b + 2))
                a, b = e[W(i)], e[V(i)];  v *= Fraction(1, (a + 1) * (a + b + 2))
            else:
                v *= Fraction(1, (e[U(i)] + 1) * (e[V(i)] + 1))
        tot += v
    return tot

def dk(k):
    return Fraction(0) if k == 1 else sum(Fraction((-1) ** j, math.factorial(j)) for j in range(k + 1))

def main():
    n = int(sys.argv[1])
    exact2 = {2: Fraction(9, 8), 3: Fraction(40657, 31104), 4: Fraction(3652990993, 2388787200)}
    T = defaultdict(Fraction); cache = {}
    for sig in itertools.permutations(range(n)):
        cyc = cycles(sig)
        for eps in itertools.product('AB', repeat=len(cyc)):
            key = tuple(sorted(zip([len(c) for c in cyc], eps)))
            if key not in cache:
                typ = {i: e for c, e in zip(cyc, eps) for i in c}
                cache[key] = pair_prob(n, sig, typ)
            a = sum(len(c) for c, e in zip(cyc, eps) if e == 'A'); b = sum(len(c) for c, e in zip(cyc, eps) if e == 'B')
            T[(a, b)] += cache[key]
    f = math.factorial(n + 1)
    total = sum(T.values()) * f
    print(f"n = {n}: sum over classes = {total} = {float(total):.6f};  exact E[S^2] = {exact2.get(n)};  equal: {total == exact2.get(n)}")
    # I0 exactly: int_0^inf (1-e^-s)^n e^-s ds/s = sum_k C(n,k)(-1)^(k+1) log(k+1)   (Frullani)
    I0 = sum(math.comb(n, k) * (-1) ** (k + 1) * math.log(k + 1) for k in range(1, n + 1))
    print("  class (a,b):   T(a,b) exact            = decimal     Bare(a,b)    T/Bare")
    for (a, b) in sorted(T):
        t = T[(a, b)] * f
        if a + b == 0:
            print(f"  (0,0)   {str(t):28s} = {float(t):.6f}   (this is E[S])"); continue
        if a <= n - 1 and b <= n - 1:
            c = Fraction(math.factorial(n), math.factorial(n - a - b)) * Fraction(math.factorial(n - a - 1) * math.factorial(n - b - 1), math.factorial(n - 1) ** 2)
            bare = (n + 1) * n * I0 * float(dk(a) * dk(b) * c)
            print(f"  ({a},{b})   {str(t):28s} = {float(t):.6f}   {bare:9.5f}   {float(t)/bare:.4f}")
        else:
            print(f"  ({a},{b})   {str(t):28s} = {float(t):.6f}   (edge class, treated separately in the proof)")
    sym = all(T[(a, b)] == T[(b, a)] for (a, b) in T)
    print(f"  symmetry T(a,b) = T(b,a): {sym}")
    for key in sorted(cache):
        print(f"    cycle type {key}: P_e(sigma) = {cache[key]}")

if __name__ == "__main__":
    main()
