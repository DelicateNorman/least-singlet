"""Exact weighted pairings and local curvature certificates."""

from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial
import sympy as s


def matching(counts, edges):
    @lru_cache(None)
    def visit(state):
        if not sum(state):
            return Q(1)
        i = next(j for j, v in enumerate(state) if v)
        z = Q(0)
        for j, t in enumerate(state):
            if i != j and t:
                nxt = list(state)
                nxt[i] -= 1
                nxt[j] -= 1
                z += edges[i][j] * t * visit(tuple(nxt))
        return z

    return visit(counts)


def F(k):
    return sum(comb(k, j) ** 2 * comb(2 * j, j) for j in range(k + 1))


def tetra(k):
    return Q(factorial(k) ** 2 * F(k), factorial(2 * k + 1)) * Q(2, 3) ** (2 * k)


def poles():
    w = [
        [
            Q(0)
            if i == j
            else Q(1)
            if i + j == 1
            else Q(1, 2)
            if min(i, j) < 2
            else Q(3, 4)
            for i in range(5)
        ]
        for j in range(5)
    ]
    return matching((1, 1, 2, 2, 2), w) / factorial(5)


def ratio(k):
    return Q(3 * k * k * (F(k) - 3 * F(k - 1)), 2 * (k * k - 1) * F(k))


def split(k):
    return ((2 * k + 1) * ratio(k) - 2 * k) / (4 * k)


def identities():
    n, j = s.symbols("n j", positive=True)
    L = (
        n**4
        - (10 * n**2 - 10 * n + 3) * (n - j) ** 2
        + 9 * (n - j) ** 2 * (n - j - 1) ** 2
    )
    R = 2 * (2 * j + 1) * (n - j) ** 2 * (3 * (j + 1) - 4 * n) - j**3 * (3 * j - 4 * n)
    assert s.expand(L - R) == 0

    def b(k):
        return 9 * k * (2 * k + 1) / (2 * k * k + 3 * k + 4)

    diff = (10 * n * n + 10 * n + 3 - 9 * n * n / b(n)) / (n + 1) ** 2 - b(n + 1)
    assert (
        s.cancel(
            diff - 24 * n * (n - 1) / ((n + 1) * (2 * n + 1) * (2 * n * n + 7 * n + 9))
        )
        == 0
    )
    f, g = s.symbols("f g")
    h = ((10 * n * n + 10 * n + 3) * f - 9 * n * n * g) / (n + 1) ** 2

    def G(k, F1, F0):
        return 3 * k * k * (F1 - 3 * F0) / (2 * (k * k - 1))

    assert (
        s.cancel(
            G(n + 1, h, f)
            - 3 * (n + 1) * ((n - 1) * G(n, f, g) + 2 * n * f) / ((n + 2) * n)
        )
        == 0
    )
    print("PASS telescoping, strict ratio step, count recurrence")


def verify(k, mass, curvature):
    if mass != tetra(k) or curvature != split(k):
        raise ValueError("invalid pairing or normalized split coefficient")


def run():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    identities()
    assert (tetra(1), tetra(2), poles()) == (Q(2, 9), Q(8, 81), Q(63, 640))
    print("N=8", poles(), tetra(2), "gap", tetra(2) - poles())
    w = [[Q(2, 3) if i != j else Q(0) for i in range(4)] for j in range(4)]
    for k in range(2, 15):

        def Z(*d):
            return matching(tuple(k - i for i in d), w)

        T = Z(0, 0, 0, 0)
        u = Z(2, 0, 0, 0)
        v = Z(1, 1, 0, 0)
        r = Z(2, 2, 0, 0)
        t = Z(2, 1, 1, 0)
        check = (k * (u - v) / 2 - (k * (k - 1) * r - k * k * t) / 3) / T
        verify(k, T / factorial(2 * k + 1), check)
        if k <= 5:
            print("k", k, "p", tetra(k), "split", check)
    assert split(2) == 0 and all(split(i) > 0 for i in range(3, 101))
    print("PASS paired counts through k=14; positivity samples through 100")
    for x, y in ((tetra(3) * 2, split(3)), (tetra(3), -split(3)), (poles(), split(3))):
        try:
            verify(3, x, y)
        except ValueError:
            continue
        raise RuntimeError("accepted wrong tuple")
    print("PASS three altered inputs rejected")


if __name__ == "__main__":
    run()
