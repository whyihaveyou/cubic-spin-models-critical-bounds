"""Exact Ashkin--Teller and four-state Potts endpoints used in the paper.

All comparisons are rational: the square-trace criterion e^{2F} > R_+ is checked
in its fourth power, r^4 H(xy)/H(x/y) > R_+^4, with H(t) = t^2 + t^-2 + 6.
"""

from fractions import Fraction as F

R_MINUS = F(275442362401406827838944754146320499627, 178669509598593172161055245853679500373)
R_PLUS = F(18874999999514449, 11930000000000000)


def H(t):
    return t * t + 1 / (t * t) + 6


def sigma_fourth(r, s):
    """(e^{2F_sq})^4 for target sigma, r = e^{2J}, s = e^{2U}."""
    return r**4 * H(r * s) / H(r / s)


def rho_fourth(r, s):
    """(e^{2F_sq})^4 for target rho = sigma tau."""
    return s**4 * H(r * r) / 8


def edge_value(r, s):
    """Single-edge trace e^{2F_edge} for target sigma."""
    return r * (r * s + 1) / (r + s)


SIGMA_UPPER = {F(2): F(13991, 10000), F(3): F(13359, 10000),
               F(9, 2): F(12972, 10000), F(10): F(12666, 10000)}
EDGE_UPPER = {F(2): F(14118, 10000), F(3): F(13586, 10000),
              F(9, 2): F(13242, 10000), F(10): F(12873, 10000)}
POTTS_UPPER = F(2150382, 10**6)


def main():
    for s, r in SIGMA_UPPER.items():
        assert sigma_fourth(r, s) > R_PLUS**4
        assert sigma_fourth(r - F(1, 10000), s) < R_PLUS**4  # four-digit optimality
        print(f"e^2U={s}: sigma ordered for e^2J >= {r}")
    for s, r in EDGE_UPPER.items():
        assert edge_value(r, s) > R_PLUS >= edge_value(r - F(1, 10000), s)
    # the single-edge trace cannot certify the point (13/10, 9/2); the square trace can
    assert edge_value(F(13, 10), F(9, 2)) < R_MINUS and sigma_fourth(F(13, 10), F(9, 2)) > R_PLUS**4
    # product character ordered at J = 0 as soon as e^{2U} > R_+ (GKS), and the square trace
    # extends this to a region with e^{4J} < R_-.
    assert rho_fourth(F(124, 100), F(155, 100)) > R_PLUS**4 and F(124, 100)**2 < R_MINUS
    assert F(31, 25)**2 < R_MINUS and rho_fourth(F(31, 25), F(9, 2)) > R_PLUS**4
    V = POTTS_UPPER
    assert (V**4 + 6 * V**2 + 1) / 8 > R_PLUS**4
    assert V < 2 * R_PLUS - 1
    print(f"Potts: R_- < V_c < {V}; FK comparison gives {float(2 * R_PLUS - 1):.6f}")
    print("PASS: Ashkin-Teller and Potts endpoints")


if __name__ == "__main__":
    main()
