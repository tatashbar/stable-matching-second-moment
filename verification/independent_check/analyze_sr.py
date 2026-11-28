# Independent check: read the simulation files of sim_sr.py and compare, class by class, with
#  (U) the class bound of Theorem U without its constant e^21:  U(a,b) = (n+1) n I0 d(a) d(b) c(a,b),
#  (H) the first derivation's heuristic R(a,b) = T(a,b)/E[S] ~ d(a) d(b) exp(-2ab/n)  (section 4 of the notes, SKETCH).
# Usage: python analyze_sr.py file1.npz [file2.npz ...]   (files with the same n are pooled)
import sys, math
import numpy as np
import mpmath as mp


def d(k):
    return sum((-1) ** l / math.factorial(l) for l in range(k + 1)) if k < 25 else math.exp(-1)


def logc(n, a, b):
    return math.lgamma(n + 1) - math.lgamma(n - a - b + 1) + math.lgamma(n - a) + math.lgamma(n - b) - 2 * math.lgamma(n)


groups = {}
for f in sys.argv[1:]:
    z = np.load(f)
    groups.setdefault(int(z["n"]), []).append(z)

for n, zs in sorted(groups.items()):
    S = np.concatenate([z["S"] for z in zs]).astype(float)
    wts = np.array([len(z["S"]) for z in zs], float)
    T = sum(z["T"] * w for z, w in zip(zs, wts)) / wts.sum()
    N = len(S)
    assert (S > 0).all()
    m1 = S.mean(); m2 = (S ** 2).mean()
    se1 = S.std() / N ** 0.5; se2 = (S ** 2).std() / N ** 0.5
    L = math.log(n)
    I0 = float(mp.quad(lambda s: (1 - mp.exp(-s)) ** n * mp.exp(-s) / s, [0, L / 2, L, 2 * L, 6 * L, mp.inf]))
    print("=" * 100)
    print("n = %d, instances = %d, max S = %d, quantiles of S (50, 90, 99, 99.9%%): %s"
          % (n, N, S.max(), np.quantile(S, [0.5, 0.9, 0.99, 0.999])))
    print("E[S] = %.3f (%.3f);  n/(e log n) = %.3f;  (n+1) n I0 = %.3f" % (m1, se1, n / (math.e * L), (n + 1) * n * I0))
    print("E[S^2] = %.2f (%.2f);  E[S^2]/n^2 = %.5f (%.5f);  E[S^2]/E[S] = %.2f;  E[S^2]/E[S]^2 = %.3f = %.3f log n = %.3f (log n)^2"
          % (m2, se2, m2 / n ** 2, se2 / n ** 2, m2 / m1, m2 / m1 ** 2, m2 / m1 ** 2 / L, m2 / m1 ** 2 / L ** 2))
    print("share of E[S^2]-E[S] from comparable pairs (b = 0 or a = 0): %.3f; from a*b <= n: %.3f; from a+b <= sqrt(n): %.3f; from a+b > n/log n: %.3f"
          % ((T[:, 0].sum() + T[0, :].sum()) / T.sum(),
             sum(T[a, b] for a in range(n + 1) for b in range(n + 1) if a * b <= n) / T.sum(),
             sum(T[a, b] for a in range(n + 1) for b in range(n + 1) if a + b <= math.sqrt(n)) / T.sum(),
             sum(T[a, b] for a in range(n + 1) for b in range(n + 1) if a + b > n / L) / T.sum()))
    # theorem U, class by class
    worst = 0.0; arg = None
    tot_sim = 0.0; tot_U = 0.0
    for a in range(n + 1):
        for b in range(n + 1 - a):
            if (a, b) == (0, 0) or a == 1 or b == 1 or a > n - 1 or b > n - 1:
                continue
            U = (n + 1) * n * I0 * d(a) * d(b) * math.exp(logc(n, a, b))
            tot_U += U; tot_sim += T[a, b]
            if T[a, b] * N >= 30:          # at least 30 ordered pairs observed
                r = T[a, b] / U
                if r > worst:
                    worst = r; arg = (a, b)
    print("Theorem U class by class: max over classes with >= 30 observed pairs of T_sim(a,b)/U(a,b) = %.3f at %s  (the theorem allows e^21 = %.2e)"
          % (worst, arg, math.exp(21)))
    print("   sum of T_sim = %.2f; sum of U = %.2f; ratio %.3f" % (tot_sim, tot_U, tot_sim / tot_U))
    # comparable pairs: R(a,0) = T(a,0)/E[S] against d(a) n/(n-a)
    print("   a :  T(a,0)/E[S]  |  d(a) n/(n-a)  |  U(a,0)/E[S]     (comparable pairs, firms prefer M)")
    for a in [2, 3, 4, 5, 6, 8, 10, 14, 20, 28, 40, 56, 80, 110, 150]:
        if a < n:
            lo, hi = a, min(n - 1, a + max(0, a // 8))
            sim = T[lo:hi + 1, 0].mean() / m1
            print("   %3d-%3d : %.4f | %.4f | %.4f" % (lo, hi, sim, d(a) * n / (n - a), (n + 1) * n * I0 * d(a) * n / (n - a) / m1))
    # blocks in (a,b): T_sim against heuristic and U
    print("   block (a-range, b-range): sum T_sim/E[S] | heuristic sum d d exp(-2ab/n) | sum U/E[S]")
    edges = [2, 4, 8, 16, 32, 64, 128, n + 1]
    for ia in range(len(edges) - 1):
        for ib in range(ia + 1):
            a0, a1 = edges[ia], min(edges[ia + 1], n + 1); b0, b1 = edges[ib], min(edges[ib + 1], n + 1)
            if a0 >= n or b0 >= n: continue
            sim = 0.0; heu = 0.0; uu = 0.0
            for a in range(a0, a1):
                for b in range(b0, b1):
                    if a + b > n or a > n - 1 or b > n - 1: continue
                    sim += T[a, b]
                    heu += d(a) * d(b) * math.exp(-2 * a * b / n)
                    uu += (n + 1) * n * I0 * d(a) * d(b) * math.exp(logc(n, a, b))
            if heu > 0:
                print("   a in [%3d,%3d) b in [%3d,%3d): %9.4f | %9.4f | %9.4f" % (a0, a1, b0, b1, sim / m1, heu, uu / m1))
