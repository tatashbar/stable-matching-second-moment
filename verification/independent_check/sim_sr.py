# Independent check, independently written code.  Direct simulation of the market with n firms, n+1 workers:
# enumerate ALL stable matchings of each random instance (firm-optimal matching by deferred
# acceptance, then elimination of exposed rotations, depth-first with a visited set), record S,
# and for every ordered pair (M, M') of distinct stable matchings its class (a, b):
#   a = number of firms that strictly prefer M to M', b = number that strictly prefer M' to M.
# Output: E[S], E[S^2] with standard errors, and the class totals T(a,b) = E[# ordered pairs of class (a,b)].
# Usage: python sim_sr.py n N seed out.npz
import sys, time
import numpy as np
from numba import njit


@njit(cache=True)
def all_stable(n, fpref, frank, wrank, maxS, P, H, hw):
    # fpref[i, r] = worker at rank r on firm i's list (n+1 workers); frank[i, j]; wrank[j, i]
    nw = n + 1
    # firm-proposing deferred acceptance
    pos = np.zeros(n, np.int64)          # current position of firm i on its list
    holder = -np.ones(nw, np.int64)
    free = np.empty(n, np.int64)
    nfree = n
    for i in range(n):
        free[i] = i
    while nfree > 0:
        i = free[nfree - 1]
        j = fpref[i, pos[i]]
        h = holder[j]
        if h < 0:
            holder[j] = i
            nfree -= 1
        elif wrank[j, i] < wrank[j, h]:
            holder[j] = i
            free[nfree - 1] = h
            pos[h] += 1
        else:
            pos[i] += 1
    # matchings are stored as position vectors (firm i holds fpref[i, P[t, i]])
    P[0, :] = pos
    visited = set()
    h0 = np.int64(0)
    for i in range(n):
        h0 += hw[i] * (pos[i] + 1)
    H[0] = h0
    visited.add(h0)
    cnt = 1
    head = 0
    hold = np.empty(nw, np.int64)
    nxt = np.empty(n, np.int64)
    snew = np.empty(n, np.int64)
    mark = np.empty(n, np.int64)
    while head < cnt:
        cur = P[head]
        for j in range(nw):
            hold[j] = -1
        for i in range(n):
            hold[fpref[i, cur[i]]] = i
        # s(i): first worker after the current one on i's list who prefers i to her partner
        for i in range(n):
            nxt[i] = -1
            snew[i] = -1
            r = cur[i] + 1
            while r < nw:
                j = fpref[i, r]
                h = hold[j]
                if h < 0:
                    break            # the unmatched worker: firm i cannot move further
                if wrank[j, i] < wrank[j, h]:
                    nxt[i] = h
                    snew[i] = r
                    break
                r += 1
        # cycles of the partial map nxt = exposed rotations
        for i in range(n):
            mark[i] = 0
        stamp = 0
        for i0 in range(n):
            if mark[i0] != 0:
                continue
            stamp += 1
            i = i0
            while i >= 0 and mark[i] == 0:
                mark[i] = stamp
                i = nxt[i]
            if i >= 0 and mark[i] == stamp:
                # found a new cycle through i: eliminate it
                if cnt >= maxS:
                    return -1
                hnew = H[head]
                P[cnt, :] = cur
                k = i
                while True:
                    P[cnt, k] = snew[k]
                    hnew += hw[k] * (snew[k] - cur[k])
                    k = nxt[k]
                    if k == i:
                        break
                if hnew not in visited:
                    visited.add(hnew)
                    H[cnt] = hnew
                    cnt += 1
        head += 1
    return cnt


@njit(cache=True)
def run(n, N, seed, amax, maxS, hw):
    np.random.seed(seed)
    nw = n + 1
    fpref = np.empty((n, nw), np.int64)
    frank = np.empty((n, nw), np.int64)
    wrank = np.empty((nw, n), np.int64)
    Svals = np.empty(N, np.int64)
    T = np.zeros((amax + 1, amax + 1), np.float64)
    over = 0
    P = np.empty((maxS, n), np.int64)
    H = np.empty(maxS, np.int64)
    for it in range(N):
        for i in range(n):
            p = np.random.permutation(nw)
            for r in range(nw):
                fpref[i, r] = p[r]
                frank[i, p[r]] = r
        for j in range(nw):
            wrank[j, :] = np.random.permutation(n)
        cnt = all_stable(n, fpref, frank, wrank, maxS, P, H, hw)
        if cnt < 0:
            over += 1
            Svals[it] = -1
            continue
        Svals[it] = cnt
        for s in range(cnt):
            for t in range(cnt):
                if s == t:
                    continue
                a = 0
                b = 0
                for i in range(n):
                    if P[s, i] < P[t, i]:
                        a += 1
                    elif P[s, i] > P[t, i]:
                        b += 1
                if a > amax:
                    a = amax
                if b > amax:
                    b = amax
                T[a, b] += 1.0
    return Svals, T, over


if __name__ == "__main__":
    n = int(sys.argv[1]); N = int(sys.argv[2]); seed = int(sys.argv[3]); out = sys.argv[4]
    t0 = time.time()
    hw = np.random.default_rng(987654321).integers(-2**62, 2**62, size=n, dtype=np.int64)  # random hash weights
    Svals, T, over = run(n, N, seed, n, 50000, hw)
    S = Svals[Svals >= 0].astype(np.float64)
    m1 = S.mean(); m2 = (S ** 2).mean()
    se1 = S.std() / len(S) ** 0.5
    se2 = (S ** 2).std() / len(S) ** 0.5
    print("n = %d  N = %d  seed = %d  overflow = %d  time = %.0f s" % (n, N, seed, over, time.time() - t0))
    print("E[S] = %.4f (%.4f)   E[S^2] = %.3f (%.3f)   E[S^2]/n^2 = %.5f (%.5f)   E[S^2]/E[S] = %.3f   max S = %d"
          % (m1, se1, m2, se2, m2 / n ** 2, se2 / n ** 2, m2 / m1, int(S.max())))
    print("check: sum of class totals + E[S] = %.3f" % (T.sum() / len(S) + m1))
    np.savez_compressed(out, S=Svals, T=T / len(S), n=n, N=N, seed=seed)
