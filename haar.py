"""Independent polynomial Haar check using Gaussian quaternion moments."""

import sympy as s

w, x, y, z = s.symbols("w x y z", real=True)


def evaluate(block):
    p = s.Poly(block, w, x, y, z)
    n = p.total_degree()
    assert n % 2 == 0 and p.is_homogeneous
    v = sum(
        c * s.prod(s.factorial2(j - 1) for j in degrees)
        for degrees, c in p.terms()
        if all(j % 2 == 0 for j in degrees)
    )
    return s.simplify(v / (2 ** (n // 2) * s.factorial(n // 2 + 1)))


def team(u):
    return w + s.I * sum(a * b for a, b in zip(u, [x, y, z], strict=True))


if not __debug__:
    raise RuntimeError("enable assertions")
t = [
    team([s.sqrt(3) * v / 3 for v in row])
    for row in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
]
h = s.expand(s.prod(t))
p = s.expand(
    (w**2 + z**2)
    * team([1, 0, 0]) ** 2
    * team([-s.Rational(1, 2), s.sqrt(3) / 2, 0]) ** 2
    * team([-s.Rational(1, 2), -s.sqrt(3) / 2, 0]) ** 2
)
for k, answer in enumerate(
    [
        s.Rational(2, 9),
        s.Rational(8, 81),
        s.Rational(496, 8505),
        s.Rational(9088, 229635),
    ],
    1,
):
    f = evaluate(h**k)
    assert f == answer
    print("Haar tetra", k, f)
assert evaluate(p) == s.Rational(63, 640)
print("Haar two poles and doubled trine", evaluate(p))
# The t^2 term of rotating two copies of the first vector in opposite directions.
term = s.expand((-t[0] * (t[0] - w) + (x - y) ** 2 / 2))
others = s.expand(s.prod(t[1:]))
for k, q in [(2, 0), (3, s.Rational(1, 124)), (4, s.Rational(1, 142))]:
    g = evaluate(term * others**2 * h ** (k - 2)) / evaluate(h**k)
    assert s.simplify(g - q) == 0
    print("Haar relative split", k, g)
