"""Exact check of the pair formula (not the bound): E[S^2] = (n+1)! * sum_sigma sum_eps P(M0, M0.sigma stable, eps).
For i in D=supp(sigma): a_i=X[i,i], ap_i=X[i,sigma(i)], b_j=Y[j,j], bp_j=Y[sigma^-1(j),j].
Type A cycle: a<ap, b>bp.  Type B cycle: ap<a, bp>b.
Generic pair (i,j), j not in {i,sigma(i)}: factor 1 - x_i y_j - x'_i y'_j + min(x_i,x'_i) min(y_j,y'_j).
omega: factor 1 - max(x_i,x'_i).
"""
import sympy as sp, math, sys, itertools

def cycles(sig):
    n = len(sig); seen = [False]*n; out = []
    for i in range(n):
        if not seen[i] and sig[i] != i:
            c = []; k = i
            while not seen[k]:
                seen[k] = True; c.append(k); k = sig[k]
            out.append(c)
    return out

def pair_prob(n, sig, eps):
    cyc = cycles(sig)
    typ = {}
    for c, e in zip(cyc, eps):
        for i in c: typ[i] = e
    lo = sp.symbols(f'l0:{n}'); hi = sp.symbols(f'h0:{n}')    # firm side: min / max of (a,ap)
    lo2 = sp.symbols(f'm0:{n}'); hi2 = sp.symbols(f'k0:{n}')  # worker side: min / max of (b,bp)
    # firm i: x_i (M0 value), xp_i (M' value)
    X = {}; XP = {}; Y = {}; YP = {}
    for i in range(n):
        if i not in typ:
            X[i] = XP[i] = hi[i]; Y[i] = YP[i] = hi2[i]
        elif typ[i] == 'A':
            X[i], XP[i] = lo[i], hi[i]; Y[i], YP[i] = hi2[i], lo2[i]
        else:
            X[i], XP[i] = hi[i], lo[i]; Y[i], YP[i] = lo2[i], hi2[i]
    f = sp.Integer(1)
    for i in range(n):
        f *= (1 - hi[i])
        for j in range(n):
            if j == i or j == sig[i]: continue
            mx = lo[i] if i in typ else hi[i]
            my = lo2[j] if j in typ else hi2[j]
            f *= (1 - X[i]*Y[j] - XP[i]*YP[j] + mx*my)
    f = sp.expand(f)
    for i in range(n):
        if i in typ:
            f = sp.expand(sp.integrate(f, (lo[i], 0, hi[i])))
            f = sp.expand(sp.integrate(f, (lo2[i], 0, hi2[i])))
        f = sp.expand(sp.integrate(f, (hi[i], 0, 1)))
        f = sp.expand(sp.integrate(f, (hi2[i], 0, 1)))
    return f

exact2 = {2: sp.Rational(9, 8), 3: sp.Rational(40657, 31104), 4: sp.Rational(3652990993, 2388787200)}
n = int(sys.argv[1])
tot = sp.Integer(0); cache = {}
for sig in itertools.permutations(range(n)):
    cyc = cycles(sig)
    key = tuple(sorted(len(c) for c in cyc))
    for eps in itertools.product('AB', repeat=len(cyc)):
        k2 = (key, tuple(sorted(zip([len(c) for c in cyc], eps))))
        if k2 not in cache:
            cache[k2] = pair_prob(n, sig, eps)
            print(k2, cache[k2], flush=True)
        tot += cache[k2]
val = math.factorial(n + 1) * tot
print('n', n, 'pair formula:', val, 'exact:', exact2[n], val == exact2[n])
