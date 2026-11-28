"""Planted (size-biased) sampler.

E[S^2] = E[S] * E[S | M0 stable], M0(i) = i, worker n unmatched.
So E[S^2]/E[S]^2 = E[S | M0 stable] / E[S].

Background space (Pittel): X[i, j] firm i's value of worker j, Y[i, j] worker j's
value of firm i, all iid U(0,1), smaller = better. M0 is stable iff for all i and
all j != i: not (X[i,j] < X[i,i] and (j == n or Y[i,j] < Y[j,j])).

Two-block Gibbs: given Y, rows of X are independent and exactly sampleable
(x_i = X[i,i] has density prop. to (1-x)^(k_i+1)); given X, columns of Y likewise.
"""
import sys, time
import numpy as np
import sim


def sample_X_given_Y(X, Y, n, rng):
    m = n + 1
    ydiag = np.diag(Y[:, :n])  # y_j = Y[j, j]
    # constrained entries: j < n, j != i, Y[i,j] < y_j ; plus j == n always
    C = np.zeros((n, m), dtype=bool)
    C[:, :n] = Y[:, :n] < ydiag[None, :]
    C[np.arange(n), np.arange(n)] = False
    C[:, n] = True
    k = C.sum(axis=1)
    x = 1.0 - rng.random(n) ** (1.0 / (k + 1))  # density prop. to (1-x)^k on [0,1]
    U = rng.random((n, m))
    Xn = np.where(C, x[:, None] + (1 - x[:, None]) * U, U)
    Xn[np.arange(n), np.arange(n)] = x
    return Xn


def sample_Y_given_X(X, Y, n, rng):
    m = n + 1
    xdiag = np.diag(X[:, :n])
    D = X < xdiag[:, None]  # firm i prefers j to its partner
    D[np.arange(n), np.arange(n)] = False
    D[:, n] = False  # worker n unmatched: column free
    l = D.sum(axis=0)
    y = 1.0 - rng.random(m) ** (1.0 / (l + 1))
    U = rng.random((n, m))
    Yn = np.where(D, y[None, :] + (1 - y[None, :]) * U, U)
    Yn[np.arange(n), np.arange(n)] = y[:n]
    return Yn


def to_instance(X, Y, n):
    m = n + 1
    fpref = np.empty((m, m), dtype=np.int64)
    fpref[:n] = np.argsort(X, axis=1)
    fpref[n] = np.arange(m)  # dummy firm
    wrank = np.empty((m, m), dtype=np.int64)
    for w in range(m):
        order = np.append(np.argsort(Y[:, w]), n)
        wrank[w, order] = np.arange(m)
    return fpref, wrank


def is_M0_stable(X, Y, n):
    for i in range(n):
        for j in range(n + 1):
            if j != i and X[i, j] < X[i, i] and (j == n or Y[i, j] < Y[j, j]):
                return False
    return True


def run(n, samples, thin, burn, seed):
    rng = np.random.default_rng(seed)
    m = n + 1
    X = rng.random((n, m)); Y = rng.random((n, m))
    X[np.arange(n), np.arange(n)] = 0.0
    out = []
    for t in range(burn + samples * thin):
        X = sample_X_given_Y(X, Y, n, rng)
        Y = sample_Y_given_X(X, Y, n, rng)
        if t >= burn and (t - burn) % thin == 0:
            fp, wr = to_instance(X, Y, n)
            out.append(sim.count_stable(fp, wr))
    return np.array(out, dtype=float), (X, Y)


if __name__ == "__main__":
    n, samples, thin, burn, seed = map(int, sys.argv[1:6])
    t = time.time()
    S, (X, Y) = run(n, samples, thin, burn, seed)
    assert is_M0_stable(X, Y, n)
    np.save(f"P_n{n}_seed{seed}.npy", S)
    print(f"n={n} planted samples={len(S)} E[S|M0 stable]~{S.mean():.4f} (se {S.std()/np.sqrt(len(S)):.4f}) max={S.max():.0f} time={time.time()-t:.1f}s", flush=True)
