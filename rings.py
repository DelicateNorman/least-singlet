"""Two poles plus a triangle at arbitrary latitude fixed by balance."""

from fractions import Fraction as Q
from math import factorial
from count import matching, tetra


def ring(a, b, d):
    # a north, b south, d at each of three equally spaced longitudes.
    h = Q(b - a, 3 * d)
    assert abs(h) <= 1
    r = (1 - h) / 2
    s = (1 + h) / 2
    t = 3 * (1 - h * h) / 4
    w = [
        [0, 1, r, r, r],
        [1, 0, s, s, s],
        [r, s, 0, t, t],
        [r, s, t, 0, t],
        [r, s, t, t, 0],
    ]
    return matching((a, b, d, d, d), w) / factorial((a + b + 3 * d) // 2 + 1)


def candidates(k):
    yield Q(1, 2 * k + 1), 2 * k, 2 * k, 0
    for d in range(1, 4 * k // 3 + 1):
        for b in range((4 * k - 3 * d) // 2 + 1):
            a = 4 * k - 3 * d - b
            if a - b <= 3 * d:
                yield ring(a, b, d), a, b, d


if not __debug__:
    raise RuntimeError("enable assertions")
for k in range(1, 9):
    trials = sorted(candidates(k))
    p = tetra(k)
    eq = [v[1:] for v in trials if v[0] == p]
    other = [v for v in trials if v[0] != p]
    print(
        "k",
        k,
        "candidates",
        len(trials),
        "ties",
        eq,
        "best other",
        other[0][1:],
        "gap",
        other[0][0] - p,
        flush=True,
    )
    assert eq == [(k, 0, k)]
    assert (other[0][0] < p) == (k == 2)
