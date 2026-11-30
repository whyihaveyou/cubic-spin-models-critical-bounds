"""Rational enclosures used by the Blume--Capel computations.

All functions return a pair (lower, upper) of Fractions enclosing the true value.
"""

from fractions import Fraction as F
from math import floor, isqrt


def sqrt_bounds(value):
    """Enclose sqrt(value) for a nonnegative rational, with error 10^-36."""
    scale = 10**36
    n = isqrt(floor(value * scale**2))
    return F(n, scale), F(n + 1, scale)


def log_bounds(z):
    """Enclose log z for rational z >= 1 by the series of artanh((z-1)/(z+1))."""
    x = (z - 1) / (z + 1)
    assert 0 <= x < 1
    n = 24
    low = 2 * sum(x**(2 * j + 1) / (2 * j + 1) for j in range(n))
    tail = 2 * x**(2 * n + 1) / ((2 * n + 1) * (1 - x * x))
    return low, low + tail


def watson_bounds():
    """Enclose I_0 = int dk/(2pi)^3 / [2 sum_j (1 - cos k_j)] = 0.25273100985866...

    Uses the closed form of Watson's integral in terms of a complete elliptic integral
    (Glasser and Boersma, J. Phys. A 33 (2000) 5017) and the arithmetic-geometric mean.
    """
    (r2, R2), (r3, R3), (r6, R6) = map(sqrt_bounds, (2, 3, 6))
    k_low = (2 - R3) * (r3 - R2)
    k_high = (2 - r3) * (R3 - r2)
    coefficient_low = 18 + 12 * r2 - 10 * R3 - 7 * R6
    coefficient_high = 18 + 12 * R2 - 10 * r3 - 7 * r6
    assert 0 < k_low < k_high < 1 and 0 < coefficient_low < coefficient_high
    a_low = a_high = F(1)
    b_low = sqrt_bounds(1 - k_high**2)[0]
    b_high = sqrt_bounds(1 - k_low**2)[1]
    for _ in range(3):
        next_a_low, next_a_high = (a_low + b_low) / 2, (a_high + b_high) / 2
        b_low, b_high = sqrt_bounds(a_low * b_low)[0], sqrt_bounds(a_high * b_high)[1]
        a_low, a_high = next_a_low, next_a_high
    return coefficient_low / (2 * a_high**2), coefficient_high / (2 * b_low**2)
