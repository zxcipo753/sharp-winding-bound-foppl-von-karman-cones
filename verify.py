#!/usr/bin/env python3
"""Exact finite checks for free-centre Föppl–von Kármán cones.

Only the Python standard library is needed. The analytic proof supplies the
branch choices, monotonicity and uniqueness. No numerical sampling is used
to prove a continuum statement. Checks remain active with python -O.
"""

from fractions import Fraction as F
from math import factorial, isqrt


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


# A polynomial is a dictionary from sorted tuples of jet variables to
# rational coefficients. A jet (name,i,j) denotes partial_x^i partial_y^j.
ONE = {(): F(1)}


def collect(terms):
    result = {}
    for monomial, coefficient in terms:
        key = tuple(sorted(monomial))
        result[key] = result.get(key, 0) + coefficient
    return {m: c for m, c in result.items() if c}


def multiply(p, q):
    return collect((a + b, u * v) for a, u in p.items() for b, v in q.items())


class Expr:
    """Formal quotient of polynomials. No cancellation is required."""

    def __init__(self, num, den=ONE):
        require(den, "zero polynomial denominator")
        if len(den) == 1 and () in den and den != ONE:
            num = {m: c / den[()] for m, c in num.items()}
            den = ONE
        self.num, self.den = num, den

    def __neg__(self):
        return Expr({m: -c for m, c in self.num.items()}, self.den)

    def __add__(self, other):
        y = expr(other)
        left = multiply(self.num, y.den)
        right = multiply(y.num, self.den)
        return Expr(collect([*left.items(), *right.items()]), multiply(self.den, y.den))

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-expr(other))

    def __rsub__(self, other):
        return expr(other) + (-self)

    def __mul__(self, other):
        y = expr(other)
        return Expr(multiply(self.num, y.num), multiply(self.den, y.den))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = expr(other)
        return self * Expr(y.den, y.num)

    def __pow__(self, power):
        require(isinstance(power, int) and power >= 0, "polynomial exponent")
        result = expr(1)
        for _ in range(power):
            result *= self
        return result

    def diff(self, axes):
        require(self.den == ONE, "only polynomials are differentiated")
        p = self.num
        for axis in axes:
            require(axis in "xy", "unknown coordinate")
            terms = []
            for monomial, c in p.items():
                for j, (name, a, b) in enumerate(monomial):
                    new = (name, a + (axis == "x"), b + (axis == "y"))
                    terms.append((monomial[:j] + (new,) + monomial[j + 1 :], c))
            p = collect(terms)
        return Expr(p)


def expr(value):
    if isinstance(value, Expr):
        return value
    if isinstance(value, str):
        return Expr({((value, 0, 0),): F(1)})
    return Expr({(): F(value)} if value else {})


def zero(value, label):
    require(not expr(value).num, label)


def field_identities():
    u, v, w = map(expr, "uvw")

    def compatibility(xx, xy, yy):
        return xx.diff("yy") + yy.diff("xx") - 2 * xy.diff("xy")

    def product(phi, psi):
        x, y = phi.diff("x"), phi.diff("y")
        a, b = psi.diff("x"), psi.diff("y")
        return compatibility(x * a, (x * b + y * a) / 2, y * b)

    def det(phi):
        return phi.diff("xx") * phi.diff("yy") - phi.diff("xy") ** 2

    zero(
        compatibility(u.diff("x"), (u.diff("y") + v.diff("x")) / 2, v.diff("y")),
        "symmetric gradient",
    )
    zero(product(w, w) + 2 * det(w), "determinant sign")
    cross = det(w + v) - det(w) - det(v)
    zero(product(w, v) + cross, "polarized determinant")
    xx, xy, yy = (w.diff(a) for a in ("xx", "xy", "yy"))
    px = yy * v.diff("x") - xy * v.diff("y")
    py = xx * v.diff("y") - xy * v.diff("x")
    zero(px.diff("x") + py.diff("y") - cross, "cofactor divergence")

    # Antisymmetric part of H^T A H, with A the derivative of a one-form.
    a, b, c, d = map(expr, "abcd")
    m21 = xy * (a * xx + b * xy) + yy * (c * xx + d * xy)
    m12 = xx * (a * xy + b * yy) + xy * (c * xy + d * yy)
    zero(m21 - m12 - (c - b) * det(w), "pullback orientation")

    # Here x denotes the angular variable, in the rotating (n,tau) frame.
    f = expr("f")
    fp = f.diff("x")
    gamma, beta_prime = -f * f / 2, (f * f - fp * fp) / 2
    zero(gamma + f * f / 2, "radial strain")
    zero(gamma + beta_prime + fp * fp / 2, "tangential strain")
    zero(gamma.diff("x") + f * fp, "twice the shear strain")
    p1, p2 = f.diff("x") - fp, fp.diff("x") + f
    kappa = f + f.diff("xx")
    zero(p1, "normal slope derivative")
    zero(p2 - kappa, "tangential slope derivative")
    zero(f * p2 - fp * p1 - f * kappa, "signed area integrand")
    print("PASS  strain, determinant, cofactor, pullback and polar identities")


def angular_identities():
    k, a, t, L, alpha, ca, cb = map(expr, ("k", "a", "t", "L", "alpha", "ca", "cb"))
    X = L * (1 - t**2 / k**2) + t / k**2
    Y = alpha * (1 + t**2 / a**2) + t / a**2
    kp = (1 + k**2) / (k * X)
    ap = (1 - a**2) / (a * Y)
    # Substitute tanh(kL) = t/k, tan(a alpha) = t/a in the derivatives.
    zero(kp * t / k + k * (1 - t**2 / k**2) * (kp * L - k) - (1 + t**2), "k derivative")
    zero(
        ap * t / a + a * (1 + t**2 / a**2) * (ap * alpha + a) - (1 + t**2),
        "a derivative",
    )
    zero(L * (1 - (t / k) ** 2) + (t / k) / k - X, "contact integral factor")
    zero(alpha * (1 + (t / a) ** 2) + (t / a) / a - Y, "clamped integral factor")
    zero(-a * (cb * t / a) * ca + cb * (ca * t), "boundary Wronskian")
    q = -(1 + k**2) * ca / ((a**2 - 1) * cb)
    M = (1 + k**2) * ca
    zero((1 - a**2) * q * cb - M, "curvature match")
    zero(
        -(1 - a**2) * q * a * (cb * t / a) + (1 + k**2) * k * (ca * t / k),
        "curvature derivative",
    )
    zero(
        k**2 * M + a**2 * (1 - a**2) * q * cb - (k**2 + a**2) * M,
        "fourth derivative jump",
    )
    Z = (1 + k**2) * ca**2 * X
    zero(
        Z
        - q**2 * (a**2 - 1) * cb**2 * Y
        - (1 + k**2) ** 2 * ca**2 * (X / (1 + k**2) - Y / (a**2 - 1)),
        "neutrality factor",
    )
    zero((1 + k**2) * Z + (a**2 - 1) * Z - (k**2 + a**2) * Z, "energy at equality")
    print("PASS  root derivatives, integral factors, joins and neutralization")


SCALE = 10**32


def up(n, d):
    return -((-n) // d)


class I:
    """Outward-rounded interval, endpoints in units of 10^-32."""

    def __init__(self, lo, hi):
        require(lo <= hi, "inverted interval")
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, y):
        y = box(y)
        return I(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-box(y))

    def __rsub__(self, y):
        return box(y) + (-self)

    def __mul__(self, y):
        y = box(y)
        a, b = self.lo, self.hi
        c, d = y.lo, y.hi
        p = (a * c, a * d, b * c, b * d)
        return I(min(p) // SCALE, up(max(p), SCALE))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = box(y)
        require(y.lo > 0, "denominator not certified positive")
        return self * I(SCALE**2 // y.hi, up(SCALE**2, y.lo))

    def __rtruediv__(self, y):
        return box(y) / self

    def sqrt(self):
        require(self.lo >= 0, "negative square root")
        return I(isqrt(self.lo * SCALE), isqrt(self.hi * SCALE) + 1)

    def sign(self):
        if self.lo > 0:
            return 1
        if self.hi < 0:
            return -1
        raise ArithmeticError("ambiguous sign")

    def within(self, lo, hi):
        return box(lo).hi < self.lo and self.hi < box(hi).lo


def box(x):
    if isinstance(x, I):
        return x
    require(isinstance(x, (F, int, str)), "use exact inputs")
    x = F(x) * SCALE
    return I(x.numerator // x.denominator, up(x.numerator, x.denominator))


def atan_inv(q):
    # Alternating series with a positive first omitted term.
    require(q > 1, "arctangent range")
    v = sum(F((-1) ** j, (2 * j + 1) * q ** (2 * j + 1)) for j in range(36))
    return I(box(v).lo, box(v + F(1, 73 * q**73)).hi)


PI = 16 * atan_inv(5) - 4 * atan_inv(239)
ERR = I(-1, 1)
require(6**71 * SCALE < factorial(71), "trigonometric remainder")
require(3 * SCALE < factorial(40), "exponential remainder")


def sc(x):
    # Ordinary Taylor polynomials of degree 70 for sin and cos.
    require(x.within(-6, 6), "trigonometric range")
    y, s, c = -x * x, box(0), box(0)
    for j in range(35, -1, -1):
        c = 1 + y * c / ((2 * j + 1) * (2 * j + 2))
        if j != 35:
            s = 1 + y * s / ((2 * j + 2) * (2 * j + 3))
    return x * s + ERR, c + ERR


def th(x):
    # exp(2x) by Taylor at x/16 and five squarings.
    require(x.within(0, 16), "hyperbolic range")
    y, z = x / 16, box(1)
    for j in range(39, 0, -1):
        z = 1 + z * y / j
    z = z + ERR
    for _ in range(5):
        z = z * z
    return (z - 1) / (z + 1)


def isolate(lo, hi, func, n):
    lo, hi = F(lo), F(hi)
    require(func(box(lo)).sign() == -1 and func(box(hi)).sign() == 1, "bracket")
    for _ in range(n):
        mid = (lo + hi) / 2
        if func(box(mid)).sign() < 0:
            lo = mid
        else:
            hi = mid
    return I(box(lo).lo, box(hi).hi)


def eqs(alpha):
    """Enclose half the derivative of k^2+a^2 and the two positive roots."""
    L = PI - alpha
    si, co = sc(alpha)
    t = si / co
    k = isolate("0.01", 6, lambda v: v * th(v * L) - t, 74)

    # Solve for y = a alpha - pi, in (0,pi/2).
    def afn(y):
        sy, cy = sc(y)
        return ((PI + y) / alpha) * sy - t * cy

    require(box("1.56").hi < (PI / 2).lo, "pole-free root bracket")
    a = (PI + isolate("0.001", "1.56", afn, 74)) / alpha
    X = L * (1 - t * t / (k * k)) + t / (k * k)
    Y = alpha * (1 + t * t / (a * a)) + t / (a * a)
    return (1 + k * k) / X - (a * a - 1) / Y, k, a


def enclose(label, value, lower, upper):
    require(value.within(lower, upper), label)
    print(f"      {lower} < {label} < {upper}")


def constants():
    # The proof gives uniqueness and the directions of monotonicity.
    left, right = box("1.05542141638860538"), box("1.05542141638860540")
    fl, kl, al = eqs(left)
    fr, kr, ar = eqs(right)
    require(fl.sign() == -1 and fr.sign() == 1, "critical point signs")
    k, a = I(kl.lo, kr.hi), I(ar.lo, al.hi)
    alpha = I(left.lo, right.hi)
    require(alpha.within(0, PI / 2), "angle domain")
    require((a * alpha - PI).within(0, PI / 2), "even branch")
    si, co = sc(alpha)
    sb, cb = sc(a * alpha)
    t, L = si / co, PI - alpha
    k2, a2 = k * k, a * a
    X = L * (1 - t * t / k2) + t / k2
    Z = (1 + k2) * co * co * X
    C = k2 + a2
    q = (1 + k2) * co / ((a2 - 1) * (-cb))

    # Also evaluate the two separate integrals, before using neutrality.
    z = th(k * L)
    V = co * co * (L * (1 - z * z) + z / k)
    W = alpha + sb * cb / a
    inner = (a2 - 1) * q * q * W
    outer = (1 + k2) * V
    K = (1 + k2) * outer + (a2 - 1) * inner
    for residual in (inner - outer, Z - outer, K - C * Z):
        require(residual.lo <= 0 <= residual.hi, "disjoint enclosures")
    print("PASS  directed Taylor bounds and critical point brackets")
    enclose("alpha_*", alpha, "1.05542141638", "1.05542141640")
    enclose("k", k, "1.76763622570", "1.76763622572")
    enclose("a", a, "3.42730509641", "3.42730509642")
    enclose("q", q, "0.21278375810", "0.21278375813")
    enclose("Z", Z, "0.57132449858", "0.57132449860")
    enclose("c_*", C, "14.870958050355", "14.870958050356")
    enclose("K(f_*)", K, "8.496142651693", "8.496142651694")
    enclose("c_* Z", C * Z, "8.496142651693", "8.496142651694")
    return C


def twofold(C):
    # Evaluate sin(2 delta), cos(2 delta) from u0 = cos(delta).
    b = box(F(2, 3)).sqrt()
    u2 = (1 - b) / (2 * b)
    sin2 = 2 * u2.sqrt() * (1 - u2).sqrt()
    area = (4 * b + 2 * (2 * u2 - 1)) * sin2
    enclose("twofold absolute area", area, "1.08357741979", "1.08357741980")
    enclose("twofold lower bound", C * area, "16.1138343540", "16.1138343541")
    # A second, coarser check uses just three pairs of supporting half-planes.
    lo = F(40, 49)
    require(lo * lo < F(2, 3), "twofold amplitude")
    require(
        15 * 8 * (3 - F(7, 3) * lo) * (1 - lo) < 25 < 8 * F(PI.lo, SCALE),
        "strict gap for the rectangle bound",
    )
    print("PASS  twofold gap")


def counting():
    # Test the no-double-counting rule on a nested, asymmetric collection
    # of integer centres. Dyadic annuli use width log 2 and separation 16.
    centres = [
        (0, 0),
        (1, 2),
        (256, 0),
        (257, 0),
        (2**18, 0),
        (2**18 + 4, 0),
        (-(2**33), 3),
        (-(2**33) + 1, 3),
    ]

    def dist2(p, q):
        return (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2

    pairs = [(i, j) for i in range(len(centres)) for j in range(i)]
    annuli = []
    group_counts = set()
    for j in range(-9, 43):
        r = F(2) ** j
        if any(
            (r / 16) ** 2 <= dist2(centres[i], centres[k]) <= (16 * r) ** 2
            for i, k in pairs
        ):
            continue
        indices = [
            i
            for i in range(len(centres))
            if all(dist2(centres[i], centres[k]) > (r / 16) ** 2 for k in range(i))
        ]
        group_counts.add(len(indices))
        for i in indices:
            for k, R in annuli:
                D = dist2(centres[i], centres[k])
                outside = D >= (2 * r + 2 * R) ** 2
                inside = r >= 2 * R and D <= (r - 2 * R) ** 2
                require(inside or outside, "two open annuli overlap")
            annuli.append((i, r))
    require(len(annuli) == 60 and len(group_counts) == 4, "unexpected finite count")
    print(
        "PASS  finite check of",
        len(annuli),
        "annuli at",
        len(group_counts),
        "different cluster counts",
    )


if __name__ == "__main__":
    field_identities()
    angular_identities()
    counting()
    twofold(constants())
