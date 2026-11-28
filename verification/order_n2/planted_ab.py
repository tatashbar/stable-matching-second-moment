"""
Direct Monte Carlo check of the pattern law (no formula involved).

Planted model: M0 = identity is stable (Gibbs sampler of common/planted.py, earlier program).
For each sample, ALL stable matchings M' are enumerated (rotation DFS, as in common/sim.py) and
classified by (a, b): a = number of firms that move and prefer M0 (type A), b = number of firms that
move and prefer M' (type B).  By Lemma 2 of the paper every cycle of M0^-1 M' is of one type.
Exact identity:  E[#{M' of class (a,b)} | M0 stable] = sum over (sigma, e) of that class of
P(M0, M0.sigma stable, pattern e) / P(M0 stable).   The histogram is saved to an .npz file.

Usage: python planted_ab.py n samples thin burn seed
"""
import sys, os, math, time
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import planted, sim

def all_stable(fpref, wrank, cap=2 * 10**6):
    N = len(fpref)
    fpos = np.argsort(fpref, axis=1)
    fpref = fpref.tolist(); wrank = wrank.tolist(); fpos = fpos.tolist()
    M0 = tuple(sim.firm_optimal(fpref, wrank))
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
                        return None
            for g in path:
                color[g] = 2
    return seen

def main():
    n, samples, thin, burn, seed = (int(v) for v in sys.argv[1:6])
    rng = np.random.default_rng(seed)
    m_ = n + 1
    X = rng.random((n, m_)); Y = rng.random((n, m_)); X[np.arange(n), np.arange(n)] = 0.0
    H = np.zeros((n + 1, n + 1))           # H[a, b] summed counts
    Ss = []
    capped = 0
    t0 = time.time()
    ident = np.arange(n)
    for t in range(burn + samples * thin):
        X = planted.sample_X_given_Y(X, Y, n, rng)
        Y = planted.sample_Y_given_X(X, Y, n, rng)
        if t >= burn and (t - burn) % thin == 0:
            fp, wr = planted.to_instance(X, Y, n)
            st = all_stable(fp, wr)
            if st is None:
                capped += 1
                continue
            assert tuple(range(n + 1)) in st, "M0 not found among the stable matchings"
            arr = np.array(list(st), dtype=np.int64)[:, :n]          # partners of the n real firms
            moved = arr != ident[None, :]
            xd = X[ident, ident]                                      # firm scores in M0
            xn = X[ident[None, :], arr]                               # firm scores in M'
            typeA = moved & (xd[None, :] < xn)
            a = typeA.sum(axis=1); b = moved.sum(axis=1) - a
            np.add.at(H, (a, b), 1.0)
            Ss.append(len(st))
    Ss = np.array(Ss, float)
    N = len(Ss)
    H /= N
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), f"planted_ab_n{n}_seed{seed}.npz")
    np.savez_compressed(out, H=H, S=Ss, n=n, samples=N, thin=thin, burn=burn, seed=seed, capped=capped)
    print(f"n={n} samples={N} (capped {capped}) E[S|M0]={Ss.mean():.3f} (se {Ss.std()/math.sqrt(N):.3f}) max S={Ss.max():.0f} time={time.time()-t0:.0f}s")
    comp = H[:, 0].sum() + H[0, :].sum() - H[0, 0]
    print(f"  mean number of M' != M0: {H.sum()-H[0,0]:.3f}; comparable with M0 (a=0 or b=0): {comp - H[0,0]:.3f}")
    print(f"  saved {out}")

if __name__ == "__main__":
    main()
