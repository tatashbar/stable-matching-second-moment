"""Monte Carlo for S = number of stable injections, n firms, n+1 workers.

Reduction: add a dummy firm ranked last by every worker. Stable matchings of the
balanced (n+1) x (n+1) instance correspond to stable injections of the original.
All stable matchings are enumerated by DFS over rotation eliminations, starting
from the firm-optimal matching.
"""
import sys, time, itertools
import numpy as np


def instance(n, rng):
    N = n + 1
    fpref = np.array([rng.permutation(N) for _ in range(N)])  # firm f's list, best first
    wrank = np.empty((N, N), dtype=np.int64)  # wrank[w, f]
    for w in range(N):
        order = np.append(rng.permutation(n), n)  # dummy firm n last
        wrank[w, order] = np.arange(N)
    return fpref, wrank


def firm_optimal(fpref, wrank):
    N = len(fpref)
    nxt = [0] * N
    holder = [-1] * N
    free = list(range(N))
    while free:
        f = free.pop()
        w = fpref[f][nxt[f]]
        nxt[f] += 1
        h = holder[w]
        if h == -1:
            holder[w] = f
        elif wrank[w][f] < wrank[w][h]:
            holder[w] = f
            free.append(h)
        else:
            free.append(f)
    M = [0] * N
    for w, f in enumerate(holder):
        M[f] = w
    return M


def count_stable(fpref, wrank, cap=10**7):
    N = len(fpref)
    fpos = np.argsort(fpref, axis=1)  # fpos[f, w] = position of w in f's list
    fpref = fpref.tolist(); wrank = wrank.tolist(); fpos = fpos.tolist()
    M0 = tuple(firm_optimal(fpref, wrank))
    seen = {M0}
    stack = [M0]
    while stack:
        M = stack.pop()
        inv = [0] * N
        for f, w in enumerate(M):
            inv[w] = f
        s = [-1] * N
        for f in range(N):
            lst = fpref[f]
            for k in range(fpos[f][M[f]] + 1, N):
                w = lst[k]
                if wrank[w][f] < wrank[w][inv[w]]:
                    s[f] = w
                    break
        # functional graph f -> inv[s[f]]; find cycles
        color = [0] * N
        for f0 in range(N):
            if color[f0]:
                continue
            path = []
            f = f0
            while f != -1 and color[f] == 0:
                color[f] = 1
                path.append(f)
                f = inv[s[f]] if s[f] != -1 else -1
            if f != -1 and color[f] == 1:
                cyc = path[path.index(f):]
                M2 = list(M)
                for g in cyc:
                    M2[g] = s[g]
                M2 = tuple(M2)
                if M2 not in seen:
                    seen.add(M2)
                    stack.append(M2)
                    if len(seen) > cap:
                        return -1
            for g in path:
                color[g] = 2
    return len(seen)


def brute_count(fpref, wrank):
    N = len(fpref); n = N - 1
    fpos = np.argsort(fpref, axis=1)
    c = 0
    for mu in itertools.permutations(range(N), n):
        inv = {mu[i]: i for i in range(n)}
        ok = True
        for i in range(n):
            for j in range(N):
                if j != mu[i] and fpos[i, j] < fpos[i, mu[i]] and (j not in inv or wrank[j, i] < wrank[j, inv[j]]):
                    ok = False; break
            if not ok: break
        c += ok
    return c


if __name__ == "__main__":
    mode = sys.argv[1]
    rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    if mode == "test":
        for n in [2, 3, 4, 5, 6]:
            for _ in range(300):
                fp, wr = instance(n, rng)
                a, b = count_stable(fp, wr), brute_count(fp, wr)
                assert a == b, (n, a, b)
        print("rotation DFS agrees with brute force for n=2..6")
    else:
        n = int(mode); trials = int(sys.argv[3])
        t = time.time()
        out = []
        for _ in range(trials):
            fp, wr = instance(n, rng)
            out.append(count_stable(fp, wr))
        out = np.array(out, dtype=np.float64)
        np.save(f"S_n{n}_seed{sys.argv[2]}.npy", out)
        m1, m2 = out.mean(), (out ** 2).mean()
        print(f"n={n} trials={trials} E[S]~{m1:.4f} E[S^2]~{m2:.4f} ratio~{m2/m1**2:.4f} max={out.max():.0f} P(S=1)={np.mean(out==1):.3f} time={time.time()-t:.1f}s", flush=True)
