"""Exact checker for a rational Gram matrix of distinct directions."""

from fractions import Fraction as Q
from math import factorial
import json
import sys
from count import matching, tetra


def ensure(ok, why):
    if not ok:
        raise ValueError(why)


def rank3(g):
    h = [r[:] for r in g]
    for _ in range(3):
        a = next((i for i, r in enumerate(h) if r[i] > 0), None)
        if a is None:
            break
        v = h[a]
        h = [[t - v[i] * v[j] / v[a] for j, t in enumerate(r)] for i, r in enumerate(h)]
    ensure(not any(any(r) for r in h), "not PSD of rank at most three")


def assess(data):
    weights = data["counts"]
    g = data["gram"]
    n = len(weights)
    ensure(n > 0 and all(type(t) is int and t > 0 for t in weights), "counts")
    N = sum(weights)
    ensure(N % 4 == 0, "spin count")
    ensure(len(g) == n and all(len(r) == n for r in g), "shape")
    ensure(all(type(v) in (int, str) for r in g for v in r), "use exact fractions")
    g = [[Q(t) for t in r] for r in g]
    for i, r in enumerate(g):
        ensure(r[i] == 1, "unit norm")
        ensure(
            all(t == g[j][i] and (j == i or t < 1) for j, t in enumerate(r)),
            "symmetry / distinctness",
        )
        ensure(sum(v * t for v, t in zip(r, weights, strict=True)) == 0, "balance")
    rank3(g)
    k = N // 4
    q = [[(1 - v) / 2 for v in r] for r in g]
    p = matching(tuple(weights), q) / factorial(N // 2 + 1)
    reg = (
        n == 4
        and all(t == k for t in weights)
        and all(v in (1, Q(-1, 3)) for r in g for v in r)
    )
    gap = p - tetra(k)
    return dict(
        k=k,
        p=str(p),
        gap=str(gap),
        tetrahedral=reg,
        counterexample=k >= 3 and (gap < 0 or (gap == 0 and not reg)),
    )


def test():
    def simplex(n, t):
        return dict(
            counts=[t] * n,
            gram=[
                [1 if i == j else str(Q(-1, n - 1)) for j in range(n)] for i in range(n)
            ],
        )

    v = simplex(4, 3)
    assert assess(v) == dict(
        k=3, p="496/8505", gap="0", tetrahedral=True, counterexample=False
    )
    t = dict(
        counts=[1, 1, 2, 2, 2],
        gram=[[1, -1, 0, 0, 0], [-1, 1, 0, 0, 0]]
        + [[0, 0] + r for r in simplex(3, 2)["gram"]],
    )
    assert assess(t)["gap"] == "-17/51840" and not assess(t)["counterexample"]
    assert assess(simplex(2, 6))["p"] == "1/7"
    print("PASS tetrahedron, polar trine outside scope, collinear pair")
    for item in [
        simplex(5, 4),
        dict(v, counts=[4, 3, 3, 2]),
        dict(
            counts=[3] * 4,
            gram=[
                [1, -2, "1/2", "1/2"],
                [-2, 1, "1/2", "1/2"],
                ["1/2", "1/2", 1, -2],
                ["1/2", "1/2", -2, 1],
            ],
        ),
        simplex(4, 0),
    ]:
        try:
            assess(item)
        except ValueError as e:
            print("rejected:", e)
            continue
        raise RuntimeError("accepted bad input")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    if len(sys.argv) == 1:
        test()
    else:
        with open(sys.argv[1]) as f:
            print(json.dumps(assess(json.load(f))))
