"""Exact E[S] and E[S^2] for n firms, n+1 workers, uniform independent preferences.

Lean model: a matching is an injection firms -> workers. (i, j) blocks mu if
mu(i) != j, firm i prefers j to mu(i), and (j unmatched or j prefers i to mu^-1(j)).

Method: E[S^2] = |Inj| * sum_{M'} P(M0 and M' stable), M0(i) = i.
Given firm rankings, the events factor over workers. Worker j's ranking must put
every firm in A_j (firms preferring j to their M0 partner) below M0^-1(j), and
every firm in B_j below M'^-1(j). Unmatched workers need A_j (resp. B_j) empty.
All counts are integers, so the result is an exact rational.
"""
import itertools, math, sys
from fractions import Fraction
import numpy as np
import numba as nb


def worker_table(n):
    """T[a, b, maskA, maskB] = #perms of n firms with A below a and B below b.
    a or b == n means 'unmatched': then the mask must be empty."""
    perms = list(itertools.permutations(range(n)))
    T = np.zeros((n + 1, n + 1, 1 << n, 1 << n), dtype=np.int64)
    for a in range(n + 1):
        for b in range(n + 1):
            for mA in range(1 << n):
                if a == n and mA:
                    continue
                for mB in range(1 << n):
                    if b == n and mB:
                        continue
                    c = 0
                    for p in perms:  # p[f] = rank of firm f (0 best)
                        ok = True
                        for f in range(n):
                            if (mA >> f) & 1 and not p[f] > p[a]:
                                ok = False
                                break
                            if (mB >> f) & 1 and not p[f] > p[b]:
                                ok = False
                                break
                        if ok:
                            c += 1
                    T[a, b, mA, mB] = c
    return T


@nb.njit(cache=True)
def accumulate(n, m, rankings, injs, T):
    # rankings: all perms of m workers, as rank arrays (rank[w] = position)
    R = rankings.shape[0]
    nI = injs.shape[0]
    total1 = np.int64(0)  # sum over firm profiles of prod_j count for M0 alone
    total2 = np.int64(0)  # sum over firm profiles, M' of prod_j count
    idx = np.zeros(n, dtype=np.int64)
    nprof = R ** n
    inv0 = np.full(m, n, dtype=np.int64)
    for i in range(n):
        inv0[i] = i
    for code in range(nprof):
        c = code
        for i in range(n):
            idx[i] = c % R
            c //= R
        # M0 must not be blocked via the unmatched worker (worker n): firm i must rank i above n
        bad = False
        for i in range(n):
            if rankings[idx[i], n] < rankings[idx[i], i]:
                bad = True
                break
        if bad:
            continue
        # masks A_j for M0
        mA = np.zeros(m, dtype=np.int64)
        for i in range(n):
            r = rankings[idx[i]]
            for j in range(m):
                if j != i and r[j] < r[i]:
                    mA[j] |= 1 << i
        p0 = np.int64(1)
        for j in range(m):
            p0 *= T[inv0[j], inv0[j], mA[j], mA[j]]
        total1 += p0
        if p0 == 0:
            continue
        for k in range(nI):
            mu = injs[k]
            inv = np.full(m, n, dtype=np.int64)
            for i in range(n):
                inv[mu[i]] = i
            mB = np.zeros(m, dtype=np.int64)
            ok = True
            for i in range(n):
                r = rankings[idx[i]]
                for j in range(m):
                    if j != mu[i] and r[j] < r[mu[i]]:
                        if inv[j] == n:
                            ok = False
                        mB[j] |= 1 << i
                if not ok:
                    break
            if not ok:
                continue
            p = np.int64(1)
            for j in range(m):
                p *= T[inv0[j], inv[j], mA[j], mB[j]]
                if p == 0:
                    break
            total2 += p
    return total1, total2


def exact(n):
    m = n + 1
    perms = list(itertools.permutations(range(m)))
    rankings = np.zeros((len(perms), m), dtype=np.int64)
    for k, p in enumerate(perms):  # p = worker order, best first
        for pos, w in enumerate(p):
            rankings[k, w] = pos
    injs = np.array(list(itertools.permutations(range(m), n)), dtype=np.int64)
    T = worker_table(n)
    t1, t2 = accumulate(n, m, rankings, injs, T)
    denom = (math.factorial(m) ** n) * (math.factorial(n) ** m)
    nI = len(injs)
    ES = Fraction(nI * int(t1), denom)
    ES2 = Fraction(nI * int(t2), denom)
    return ES, ES2


def brute(n):
    """Direct enumeration over all profiles (tiny n only)."""
    m = n + 1
    fperms = list(itertools.permutations(range(m)))
    wperms = list(itertools.permutations(range(n)))
    injs = list(itertools.permutations(range(m), n))
    s1 = s2 = 0
    cnt = 0
    for F in itertools.product(fperms, repeat=n):
        fr = [{w: k for k, w in enumerate(p)} for p in F]
        for W in itertools.product(wperms, repeat=m):
            wr = [{f: k for k, f in enumerate(p)} for p in W]
            S = 0
            for mu in injs:
                inv = {mu[i]: i for i in range(n)}
                st = True
                for i in range(n):
                    for j in range(m):
                        if j != mu[i] and fr[i][j] < fr[i][mu[i]] and (j not in inv or wr[j][i] < wr[j][inv[j]]):
                            st = False
                            break
                    if not st:
                        break
                S += st
            s1 += S
            s2 += S * S
            cnt += 1
    return Fraction(s1, cnt), Fraction(s2, cnt)


if __name__ == "__main__":
    for n in map(int, sys.argv[1:]):
        if n == -2:
            print("brute n=2", brute(2))
            continue
        ES, ES2 = exact(n)
        print(f"n={n} E[S]={ES} ({float(ES):.6f}) E[S^2]={ES2} ({float(ES2):.6f}) ratio={float(ES2/ES**2):.6f}", flush=True)
