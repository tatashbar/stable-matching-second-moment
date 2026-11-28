"""Monte Carlo check of  E[S | M0 stable] >= E_planted[ W(x,y) ],
W = sum_m d2(m) e_m(x_1 y_1, ..., x_n y_n), where (x,y) is the diagonal of the planted model
(density prop. to Phi).  Also reports E_planted[m! e_m] and the probability of the good region G.
Uses the Gibbs sampler of common/planted.py.
"""
import sys, os, math, time
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import planted, sim

def d2_over_fact(M):
    # c_m = d2(m)/m! = sum_{l<=m} (-2)^l/l! (m+1-l)
    c = []
    for m in range(M + 1):
        c.append(sum((-2.0)**l / math.factorial(l) * (m + 1 - l) for l in range(min(m, 60) + 1)))
    return np.array(c)

def W_stat(p, c):
    M = len(c) - 1
    E = np.zeros(M + 1); E[0] = 1.0       # E[m] = m! e_m(p), built item by item
    e = np.zeros(M + 1); e[0] = 1.0
    for pi in p:
        e[1:] = e[1:] + pi * e[:-1]
    fact = np.array([math.lgamma(m + 1) for m in range(M + 1)])
    with np.errstate(divide='ignore'):
        Em = np.exp(np.log(np.maximum(e, 1e-300)) + fact)
    return float((c * Em).sum()), Em

n, samples, thin, burn, seed, count = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
rng = np.random.default_rng(seed)
m_ = n + 1
X = rng.random((n, m_)); Y = rng.random((n, m_)); X[np.arange(n), np.arange(n)] = 0.0
M = min(n, 150)
c = d2_over_fact(M)
Ws = []; Ss = []; us = []; P1 = []; inG = []; Ems = []
t0 = time.time()
for t in range(burn + samples * thin):
    X = planted.sample_X_given_Y(X, Y, n, rng)
    Y = planted.sample_Y_given_X(X, Y, n, rng)
    if t >= burn and (t - burn) % thin == 0:
        x = np.diag(X[:, :n]).copy(); y = np.diag(Y[:, :n]).copy()
        w, Em = W_stat(x * y, c)
        Ws.append(w); Ems.append(Em)
        s = x.sum(); q = (x**2).sum()
        us.append(s - math.log(n)); P1.append((x*y).sum())
        inG.append((x.max() <= 0.5) and (math.log(n) <= s <= math.log(n) + 1) and (q <= 6*s*s/n))
        if count:
            fp, wr = planted.to_instance(X, Y, n)
            Ss.append(sim.count_stable(fp, wr))
Ws = np.array(Ws); Ems = np.array(Ems).mean(axis=0)
se = lambda a: np.std(a) / math.sqrt(len(a))
print(f"n={n} N={len(Ws)} E_pl[W]={Ws.mean():.3f} (se {se(Ws):.3f})  /n={Ws.mean()/n:.4f}", end='')
if count:
    Ss = np.array(Ss, float); print(f"  E[S|M0]={Ss.mean():.3f} (se {se(Ss):.3f}) /n={Ss.mean()/n:.4f}  P(W<=S)={np.mean(Ws<=Ss):.3f}", end='')
print(f"  mean u={np.mean(us):.3f} (Gumbel mean .577)  E[P1]={np.mean(P1):.4f}  P_pl(G)={np.mean(inG):.3f}  time={time.time()-t0:.0f}s")
ms = [m for m in (2, 5, 10, 20, 40, 80) if m <= M]
print("   m: E_pl[m! e_m] vs exp(-m^2/n):", ", ".join(f"{m}: {Ems[m]:.3f} vs {math.exp(-m*m/n):.3f}" for m in ms), flush=True)
