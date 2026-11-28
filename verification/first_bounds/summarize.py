"""Combine all saved runs into one table: ratio = E[S | M0 stable] / E[S]."""
import glob, os, re
import numpy as np
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'samples'))


def load(prefix, n):
    fs = [f for f in glob.glob(f"{prefix}_n{n}_seed*.npy") if re.fullmatch(rf"{prefix}_n{n}_seed\d+\.npy", f)]
    return np.concatenate([np.load(f) for f in fs]) if fs else None


print("| n | plain N | E[S] (se) | e^-1 n/log n | planted N | E[S|M0 stable] (se) | ratio E[S^2]/E[S]^2 (se) | ratio/log n | P(S>0.2n)*log n |")
print("|---|---|---|---|---|---|---|---|---|")
for n in [10, 25, 50, 100, 200, 400, 800]:
    S = load("S", n); P = load("P", n)
    if S is None or P is None:
        continue
    m, sm = S.mean(), S.std() / np.sqrt(len(S))
    p, sp = P.mean(), P.std() / np.sqrt(len(P))
    r = p / m
    sr = r * np.sqrt((sm / m) ** 2 + (sp / p) ** 2)
    tail = np.mean(S > 0.2 * n) * np.log(n)
    print(f"| {n} | {len(S)} | {m:.3f} ({sm:.3f}) | {n/np.e/np.log(n):.2f} | {len(P)} | {p:.2f} ({sp:.2f}) | {r:.2f} ({sr:.2f}) | {r/np.log(n):.3f} | {tail:.3f} |")
