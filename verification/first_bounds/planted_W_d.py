"""General d: Monte Carlo check of E[S | M0 stable] >= E_planted[W], W = sum_m d2(m) e_m(x_i y_i).
n firms, n + d workers; M0(i) = i, workers n..n+d-1 unmatched.  Two-block Gibbs sampler on the score
matrices (same construction as common/planted.py, with d unconstrained-worker columns).
Counting: add d dummy firms that every worker ranks last (in a fixed order); stable matchings of the
balanced (n+d) market correspond one-to-one to stable injections.
Usage: python planted_W_d.py n d samples thin burn seed
"""
import sys, os, math, time
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import sim

def sample_X_given_Y(Y, n, d, rng):
    m = n + d
    ydiag = np.diag(Y[:, :n])
    C = np.zeros((n, m), dtype=bool)
    C[:, :n] = Y[:, :n] < ydiag[None, :]
    C[np.arange(n), np.arange(n)] = False
    C[:, n:] = True
    k = C.sum(axis=1)
    x = 1.0 - rng.random(n) ** (1.0 / (k + 1))
    U = rng.random((n, m))
    Xn = np.where(C, x[:, None] + (1 - x[:, None]) * U, U)
    Xn[np.arange(n), np.arange(n)] = x
    return Xn

def sample_Y_given_X(X, n, d, rng):
    m = n + d
    xdiag = np.diag(X[:, :n])
    D = X < xdiag[:, None]
    D[np.arange(n), np.arange(n)] = False
    D[:, n:] = False
    l = D.sum(axis=0)
    y = 1.0 - rng.random(m) ** (1.0 / (l + 1))
    U = rng.random((n, m))
    Yn = np.where(D, y[None, :] + (1 - y[None, :]) * U, U)
    Yn[np.arange(n), np.arange(n)] = y[:n]
    return Yn

def to_instance(X, Y, n, d):
    m = n + d
    fpref = np.empty((m, m), dtype=np.int64)
    fpref[:n] = np.argsort(X, axis=1)
    for k in range(d): fpref[n + k] = np.arange(m)
    wrank = np.empty((m, m), dtype=np.int64)
    for w in range(m):
        order = np.concatenate([np.argsort(Y[:, w]), np.arange(n, m)])
        wrank[w, order] = np.arange(m)
    return fpref, wrank

def cm_list(M):
    return np.array([sum((-2.0)**l / math.factorial(l) * (m + 1 - l) for l in range(min(m, 60) + 1)) for m in range(M + 1)])

def W_stat(p, c):
    M = len(c) - 1
    e = np.zeros(M + 1); e[0] = 1.0
    for pi in p: e[1:] = e[1:] + pi * e[:-1]
    fact = np.array([math.lgamma(m + 1) for m in range(M + 1)])
    return float((c * np.exp(np.log(np.maximum(e, 1e-300)) + fact)).sum())

n, d, samples, thin, burn, seed = map(int, sys.argv[1:7])
rng = np.random.default_rng(seed)
X = rng.random((n, n + d)); Y = rng.random((n, n + d))
c = cm_list(min(n, 150))
Ws = []; Ss = []; P1 = []
t0 = time.time()
for t in range(burn + samples * thin):
    X = sample_X_given_Y(Y, n, d, rng)
    Y = sample_Y_given_X(X, n, d, rng)
    if t >= burn and (t - burn) % thin == 0:
        x = np.diag(X[:, :n]).copy(); y = np.diag(Y[:, :n]).copy()
        Ws.append(W_stat(x * y, c)); P1.append((x * y).sum())
        fp, wr = to_instance(X, Y, n, d)
        Ss.append(sim.count_stable(fp, wr))
Ws = np.array(Ws); Ss = np.array(Ss, float)
se = lambda a: np.std(a) / math.sqrt(len(a))
s = math.log((n + d) / d); N = n / (d * s)
print(f"n={n} d={d} N={N:.2f} min(n,N^2)={min(n, N*N):.1f}  E_pl[W]={Ws.mean():.3f} ({se(Ws):.3f})  E[S|M0]={Ss.mean():.3f} ({se(Ss):.3f})  "
      f"E[sum x_i y_i]={np.mean(P1):.4f} (1-1/N={1-1/N:.4f})  time={time.time()-t0:.0f}s", flush=True)
