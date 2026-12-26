"""Finite searches with exact-degree quadrature, floating-point arithmetic."""

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import minimize

rng = np.random.default_rng(46366)
tetra = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / np.sqrt(3)


def grid(n):
    t, w = leggauss(n // 4 + 1)
    t = (t + 1) * 0.5
    ang = 2 * np.pi * np.arange(n + 1) / (n + 1)
    r, p, q = np.meshgrid(t, ang, ang, indexing="ij")
    xyz = np.stack(
        (
            np.sqrt(r) * np.sin(p),
            np.sqrt(1 - r) * np.cos(q),
            np.sqrt(1 - r) * np.sin(q),
        ),
        axis=-1,
    )
    weights = np.repeat(w * 0.5 / (n + 1) ** 2, (n + 1) ** 2)
    return (np.sqrt(r) * np.cos(p)).ravel(), xyz.reshape(-1, 3), weights


def obj(v, rule):
    a, xyz, weights = rule
    z = a[:, None] + 1j * (xyz @ v.T)
    f = np.cumprod(z, axis=1)
    b = np.cumprod(z[:, ::-1], axis=1)[:, ::-1]
    prod = np.ones_like(z)
    prod[:, 1:] *= f[:, :-1]
    prod[:, :-1] *= b[:, 1:]
    return weights @ f[:, -1].real, -prod.imag.T @ (xyz * weights[:, None])


def search(n, runs):
    rule = grid(n)
    p = obj(np.repeat(tetra, n // 4, axis=0), rule)[0]
    out = []

    def cons(t):
        z = t.reshape(-1, 3)
        return np.r_[z.sum(axis=0), (z * z).sum(axis=1) - 1]

    def jac(t):
        z = t.reshape(-1, 3)
        return np.vstack(
            (
                np.tile(np.eye(3), (1, n)),
                2 * (np.eye(n)[:, :, None] * z[None, :, :]).reshape(n, -1),
            )
        )

    def f(t):
        v = t.reshape(-1, 3)
        scale = np.linalg.norm(v, axis=1, keepdims=True)
        u = v / scale
        a, b = obj(u, rule)
        return a / p, ((b - u * (b * u).sum(axis=1, keepdims=True)) / scale).ravel() / p

    for i in range(runs):
        z = rng.normal(size=(n, 3))
        z /= np.linalg.norm(z, axis=1, keepdims=True)
        r = minimize(
            f,
            z.ravel(),
            jac=True,
            method="SLSQP",
            constraints={"type": "eq", "fun": cons, "jac": jac},
            options={"ftol": 2e-12, "maxiter": 320},
        )
        if r.success and np.max(abs(cons(r.x))) < 1e-9:
            out.append((r.fun, r.x))
    if not out:
        raise RuntimeError("no converged trials")
    best, v = min(out, key=lambda y: y[0])
    z = v.reshape(-1, 3)
    print(
        n,
        "tetra",
        round(p, 10),
        "converged",
        len(out),
        "best ratio",
        round(best, 11),
        "gram",
        np.unique(np.round(z @ z.T, 4))[:20],
        flush=True,
    )


if __name__ == "__main__":
    for n, r in ((4, 5), (8, 24), (12, 16), (16, 8), (20, 5), (24, 3)):
        search(n, r)
