# Second reading , independent code.  Exact E[S^2] for n firms, n+1 workers from the
# pair formula (Lemma 2 of the paper), in exact rational arithmetic, and the class totals T(a,b).
# g is coded straight from Lemma 2 (g = 1 - x y - x' y' + min(x,x') min(y,y')), NOT from Proposition 1.
# Usage: python exact_pair_sr.py 4
import sys, itertools
from fractions import Fraction
from math import factorial

B = 3  # bits per exponent digit (exponents stay below 8)


def pmul(p, q):
    r = {}
    for e1, c1 in p.items():
        for e2, c2 in q.items():
            e = e1 + e2
            r[e] = r.get(e, 0) + c1 * c2
    return {e: c for e, c in r.items() if c != 0}


def padd(p, q, sq=1):
    r = dict(p)
    for e, c in q.items():
        r[e] = r.get(e, 0) + sq * c
    return {e: c for e, c in r.items() if c != 0}


def var(k):
    return {1 << (B * k): 1}


ONE = {0: 1}


def cycles_of(sig):
    n = len(sig)
    seen = [False] * n
    out = []
    for i in range(n):
        if not seen[i] and sig[i] != i:
            c = []
            k = i
            while not seen[k]:
                seen[k] = True
                c.append(k)
                k = sig[k]
            out.append(c)
    return out


def pattern_prob(n, sig, typ):
    """typ[i] in {None,'A','B'} for each firm/worker label i.  Returns P_e(sigma) as a Fraction."""
    inv = [0] * n
    for i in range(n):
        inv[sig[i]] = i
    # firm variable positions
    fpos = []
    k = 0
    for i in range(n):
        fpos.append(k)
        k += 1 if typ[i] is None else 2
    nf = k
    wa, wb = nf, nf + 1  # the two worker-variable slots (reused for every worker)
    fx, fxp, fmn, fu = [], [], [], []
    for i in range(n):
        if typ[i] is None:
            X = var(fpos[i])
            fx.append(X); fxp.append(X); fmn.append(X); fu.append(X)
        else:
            Lv = var(fpos[i]); Pv = var(fpos[i] + 1); U = padd(Lv, Pv)
            if typ[i] == 'A':      # firm prefers M0: x < x'
                fx.append(Lv); fxp.append(U)
            else:                  # type B: x > x'
                fx.append(U); fxp.append(Lv)
            fmn.append(Lv); fu.append(U)
    C = factorial(n)
    mask = (1 << (B * nf)) - 1
    total = ONE
    for j in range(n):
        if typ[j] is None:
            Y = var(wa)
            y, yp, mny = Y, Y, Y
        else:
            W = var(wa); Q = var(wb); V = padd(W, Q)
            if typ[j] == 'A':      # worker prefers M0.sigma: y > y'
                y, yp = V, W
            else:
                y, yp = W, V
            mny = W
        pj = ONE
        for i in range(n):
            if i == j or i == inv[j]:
                continue
            g = padd(padd(padd(ONE, pmul(fx[i], y), -1), pmul(fxp[i], yp), -1), pmul(fmn[i], mny))
            pj = pmul(pj, g)
        # integrate the worker variables
        r = {}
        for e, c in pj.items():
            kw = (e >> (B * wa)) & 7
            kq = (e >> (B * wb)) & 7
            if typ[j] is None:
                assert kq == 0
                w = C // (kw + 1)
                assert C % (kw + 1) == 0
            else:
                den = factorial(kw + kq + 2)
                assert C % den == 0
                w = factorial(kw) * factorial(kq) * (C // den)
            ef = e & mask
            r[ef] = r.get(ef, 0) + c * w
        total = pmul(total, {e: c for e, c in r.items() if c != 0})
    for i in range(n):
        total = pmul(total, padd(ONE, fu[i], -1))
    # integrate the firm variables
    acc = Fraction(0)
    cache = {}
    for e, c in total.items():
        w = Fraction(1)
        for i in range(n):
            if typ[i] is None:
                kx = (e >> (B * fpos[i])) & 7
                w *= Fraction(1, kx + 1)
            else:
                kl = (e >> (B * fpos[i])) & 7
                kp = (e >> (B * (fpos[i] + 1))) & 7
                key = (kl, kp)
                if key not in cache:
                    cache[key] = Fraction(factorial(kl) * factorial(kp), factorial(kl + kp + 2))
                w *= cache[key]
        acc += c * w
    return acc / Fraction(C) ** n


def main(n):
    memo = {}
    ES2 = Fraction(0)
    classes = {}
    for sig in itertools.permutations(range(n)):
        cyc = cycles_of(sig)
        r = len(cyc)
        for bits in range(1 << r):
            typ = [None] * n
            a = b = 0
            keyl = []
            for t, c in enumerate(cyc):
                ty = 'A' if (bits >> t) & 1 == 0 else 'B'
                for i in c:
                    typ[i] = ty
                keyl.append((len(c), ty))
                if ty == 'A':
                    a += len(c)
                else:
                    b += len(c)
            key = tuple(sorted(keyl))
            if key not in memo:
                memo[key] = pattern_prob(n, sig, typ)
                print("  pattern", key, "P_e =", memo[key], "=", float(memo[key]), flush=True)
            p = memo[key]
            ES2 += p
            classes[(a, b)] = classes.get((a, b), Fraction(0)) + p
    f = factorial(n + 1)
    ES2 *= f
    print("n =", n)
    print("E[S]   =", classes[(0, 0)] * f, "=", float(classes[(0, 0)] * f))
    print("E[S^2] =", ES2, "=", float(ES2))
    for (a, b) in sorted(classes):
        print("  T(%d,%d) = %s = %.10f" % (a, b, classes[(a, b)] * f, float(classes[(a, b)] * f)))


if __name__ == "__main__":
    main(int(sys.argv[1]))
