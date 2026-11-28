# Independent check, independently written code.  E[S], E[S^2] for n firms and n+1 workers:
#   mode "enum n": full enumeration of all preference profiles (n = 2, 3), exact integer sums;
#   mode "mc n N seed": Monte Carlo with brute force over all (n+1)! injections (small n).
# Stability as in the paper section 1: (i,j) blocks M when firm i prefers j to M(i) and j is
# unmatched or prefers i to its partner.
import sys, itertools
import numpy as np
from numba import njit


@njit(cache=True)
def count_stable(n, frank, wrank, inj):
    # frank[i, j] = rank firm i gives worker j (n+1 workers); wrank[j, i] = rank worker j gives firm i
    S = 0
    nw = n + 1
    partner = np.empty(nw, np.int64)
    for t in range(inj.shape[0]):
        for j in range(nw):
            partner[j] = -1
        for i in range(n):
            partner[inj[t, i]] = i
        ok = True
        for i in range(n):
            mi = inj[t, i]
            for j in range(nw):
                if j == mi:
                    continue
                if frank[i, j] < frank[i, mi]:
                    pj = partner[j]
                    if pj < 0 or wrank[j, i] < wrank[j, pj]:
                        ok = False
                        break
            if not ok:
                break
        if ok:
            S += 1
    return S


@njit(cache=True)
def enum_all(n, fperms, wperms, inj):
    nw = n + 1
    nf_ = fperms.shape[0]
    nwp = wperms.shape[0]
    frank = np.empty((n, nw), np.int64)
    wrank = np.empty((nw, n), np.int64)
    fidx = np.zeros(n, np.int64)
    widx = np.zeros(nw, np.int64)
    s1 = 0
    s2 = 0
    cnt = 0
    hist = np.zeros(64, np.int64)
    total_f = nf_ ** n
    total_w = nwp ** nw
    for cf in range(total_f):
        c = cf
        for i in range(n):
            fidx[i] = c % nf_
            c //= nf_
            for j in range(nw):
                frank[i, j] = fperms[fidx[i], j]
        for cw in range(total_w):
            c = cw
            for j in range(nw):
                widx[j] = c % nwp
                c //= nwp
                for i in range(n):
                    wrank[j, i] = wperms[widx[j], i]
            S = count_stable(n, frank, wrank, inj)
            s1 += S
            s2 += S * S
            cnt += 1
            hist[S] += 1
    return s1, s2, cnt, hist


@njit(cache=True)
def mc(n, N, seed, inj):
    np.random.seed(seed)
    nw = n + 1
    frank = np.empty((n, nw), np.int64)
    wrank = np.empty((nw, n), np.int64)
    s1 = 0.0
    s2 = 0.0
    s4 = 0.0
    for it in range(N):
        for i in range(n):
            frank[i, :] = np.random.permutation(nw)
        for j in range(nw):
            wrank[j, :] = np.random.permutation(n)
        S = count_stable(n, frank, wrank, inj)
        s1 += S
        s2 += S * S
        s4 += float(S) ** 4
    return s1, s2, s4


def injections(n):
    out = []
    for ws in itertools.permutations(range(n + 1), n):
        out.append(ws)
    return np.array(out, dtype=np.int64)


if __name__ == "__main__":
    mode = sys.argv[1]
    n = int(sys.argv[2])
    inj = injections(n)
    if mode == "enum":
        fperms = np.array(list(itertools.permutations(range(n + 1))), dtype=np.int64)
        wperms = np.array(list(itertools.permutations(range(n))), dtype=np.int64)
        s1, s2, cnt, hist = enum_all(n, fperms, wperms, inj)
        from fractions import Fraction
        print("n =", n, "profiles =", cnt)
        print("E[S]   =", Fraction(int(s1), int(cnt)), "=", s1 / cnt)
        print("E[S^2] =", Fraction(int(s2), int(cnt)), "=", s2 / cnt)
        print("histogram of S:", {k: int(v) for k, v in enumerate(hist) if v})
    else:
        N = int(sys.argv[3]); seed = int(sys.argv[4])
        s1, s2, s4 = mc(n, N, seed, inj)
        m1 = s1 / N; m2 = s2 / N
        se1 = ((m2 - m1 * m1) / N) ** 0.5
        se2 = ((s4 / N - m2 * m2) / N) ** 0.5
        print("n = %d  N = %d  E[S] = %.5f (%.5f)  E[S^2] = %.5f (%.5f)" % (n, N, m1, se1, m2, se2))
