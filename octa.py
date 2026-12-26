"""Compare two isotropic arrays by exact integer radial moments."""

from fractions import Fraction as Q
from math import comb, factorial, pi, sqrt
from count import tetra


def gaussian(j):
    return factorial(2 * j) // (2**j * factorial(j))


def mult(f, g):
    v = [0] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            v[i + j] += a * b
    return v


def octa(d):
    # Each antipodal pair contributes (w^2+x_i^2)^d.
    r = [comb(d, j) * gaussian(j) for j in range(d + 1)]
    z = sum(v * gaussian(3 * d - j) for j, v in enumerate(mult(mult(r, r), r)))
    return Q(z, 2 ** (3 * d) * factorial(3 * d + 1))


def table():
    for m in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512):
        n = 12 * m
        p = tetra(3 * m)
        q = octa(2 * m)
        scale = sqrt(n**3 * pi / 27)
        yield (
            n,
            p,
            q,
            n * (float(p) * scale - 1),
            n * (float(q) * scale - 1),
            n * float(q / p - 1),
        )


if __name__ == "__main__":
    print(
        "N   sign(octa-tetra)   tetra correction   octa correction   N*(octa/tetra-1)"
    )
    for n, p, q, a, b, c in table():
        print(n, (q > p) - (q < p), round(a, 7), round(b, 7), round(c, 7))
        if n == 12:
            print("N=12", p, q, "gap", q - p)
