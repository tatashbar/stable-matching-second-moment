"""Table of Section 10 (typical size): mean, median, P(S >= mean), P(S >= mean/2), Var(log S) for the plain
simulations of markets with n firms and n + 1 workers.  Reads samples/S_n<n>_seed<seed>.npy (one value of S per
simulated market; produced by ../common/sim.py, see the README).
Usage: python typical_table.py
"""
import glob, os, re
import numpy as np
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'samples'))
print("n  samples  mean  median  P(S>=mean)  P(S>=mean/2)  Var(log S)")
for n in (25, 50, 100, 200, 400):
    fs = [f for f in glob.glob(f"S_n{n}_seed*.npy") if re.fullmatch(rf"S_n{n}_seed\d+\.npy", f)]
    S = np.concatenate([np.load(f) for f in sorted(fs)]).astype(float)
    m = S.mean()
    print(f"{n}  {len(S)}  {m:.2f}  {np.median(S):.0f}  {(S >= m).mean():.3f}  {(S >= m / 2).mean():.3f}  {np.log(S).var():.2f}")
