# Independent check: typical-size statistics from my own simulation files (plain random markets).
import numpy as np
import os
base = os.path.dirname(os.path.abspath(__file__)) + os.sep
for n, fs in ((50, ['sim_n50_a.npz', 'sim_n50_b.npz']), (100, ['sim_n100_a.npz']), (200, ['sim_n200_a.npz'])):
    S = np.concatenate([np.load(base + f)['S'] for f in fs]).astype(float)
    m = S.mean(); N = len(S)
    order = np.sort(S)[::-1]; tot = (order ** 2).sum()
    top1 = (order[:N // 100] ** 2).sum() / tot; top10 = (order[:N // 10] ** 2).sum() / tot
    print("n=%d N=%d mean=%.3f median=%g P(S>=mean)=%.3f P(S>=mean/2)=%.3f Var(log S)=%.3f | share of sum S^2 from the top 1%% of markets %.3f, top 10%% %.3f; P(S=1)=%.3f"
          % (n, N, m, np.median(S), (S >= m).mean(), (S >= m / 2).mean(), np.log(S).var(), top1, top10, (S == 1).mean()))
