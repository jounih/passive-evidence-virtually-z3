"""Independent audit of the two supplied graph tests."""

import numpy as np
from scipy.linalg import eigh_tridiagonal


def evidence(X, u, i, k=None):
    s = slice(i, k)
    return u[s] @ np.linalg.solve(X[s, s], u[s]) / 8


def tree(depth=20, z=3):
    off = -np.sqrt(np.r_[z, np.full(depth - 1, z - 1)])
    ev, V = eigh_tridiagonal(np.full(depth + 1, float(z)), off)
    G = (V / ev) @ V.T
    X = (V / (2 * np.sqrt(ev))) @ V.T
    r = np.arange(2, 13, 2)
    vals = np.array([[evidence(A, G[:, 0], i) for i in r] for A in (G, X)])
    inf = (z - 1.0) ** (1 - r) / (8 * z * (z - 2))
    return ev[0], vals[0] / inf, -np.polyfit(r, np.log(vals.T), 1)[0]


def radial(d, z, n=400, robin=True):
    r = np.arange(1.0, n + 1)
    diag = 2 + (d - 1) * (d - 3) / (4 * r**2)
    if robin:
        diag[-1] -= (n / (n + 1)) ** ((d - 3) / 2)
    ev, V = eigh_tridiagonal(diag, -np.ones(n - 1))
    X = (V / (2 * ev ** (z / 2))) @ V.T
    u = r ** ((4 * z - d - 1) / 2)
    radii = (12, 24, 48) if robin else (10, 20, 40)
    vals = np.array([evidence(X, u, a - 1, 2 * a) for a in radii])
    return vals, np.polyfit(np.log(radii), np.log(vals), 1)[0]


def oscillator(beta=0.4):
    rng = np.random.default_rng(2026)
    A = rng.uniform(size=(12, 12))
    W = (A + A.T) / 2
    np.fill_diagonal(W, 0)
    K = np.diag(0.2 + W.sum(axis=1)) - W
    w2, V = np.linalg.eigh(K)
    w = np.sqrt(w2)
    X = (V / (2 * w * np.tanh(beta * w / 2))) @ V.T
    static = np.linalg.inv(K)

    def norm(M):
        return M / np.sqrt(np.outer(M.diagonal(), M.diagonal()))

    return abs(norm(X) - norm(static)).max()


def commutant(U):
    d = len(U) // 2
    A = (U[:d, :d] + U[d:, d:]) / 2
    left, _, right = np.linalg.svd(A)

    def loss(M):
        return np.linalg.norm(U - np.kron(np.eye(2), M)) ** 2

    obs = [
        np.kron(P, np.eye(d)) for P in (np.diag([1, -1]), np.array([[0, 1], [1, 0]]))
    ]
    return (
        loss(A),
        loss(left @ right),
        sum(np.linalg.norm(U @ P - P @ U) ** 2 for P in obs),
    )


if __name__ == "__main__":
    print("tree", tree())
    for d in (3, 4, 5, 6):
        print(d, radial(d, 1 if d < 6 else 2))
    x, _ = radial(3, 1, 200, False)
    print("flat spread", np.ptp(x) / x.mean(), "static mismatch", oscillator())
