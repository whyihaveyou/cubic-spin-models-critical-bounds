"""Blume--Capel windows of Theorem 5.5 from the 25-site free ball (Table 3 of the paper).

For the strip -(k+1) <= D/J <= -k, with z = e^K and activity w = z^a, a = -D/J,
the disordered certificate is checked at the largest activity w = z^(k+1) and the
ordered certificate at the smallest activity w = z^k.  All acceptance tests are
exact rational inequalities; K = log z and the Watson constant enter through
rational enclosures.
"""

from fractions import Fraction as F
from itertools import combinations, product
from math import prod
import sys

from exact_bounds import log_bounds, sqrt_bounds, watson_bounds

I0_LO, I0_HI = watson_bounds()
SPINS = (-1, 0, 1)


def ball(z, w):
    """Exact free-ball partition function, occupation Q_B and boundary sum T_B."""
    a, b = z.numerator, z.denominator
    c, d = w.numerator, w.denominator
    local = {}
    for m in (1, 2, 6):
        for h in range(-m, m + 1):
            plus = c * a ** (m + h) * b ** (m - h)
            minus = c * a ** (m - h) * b ** (m + h)
            local[m, h] = (d * (a * b) ** m + plus + minus, plus - minus, plus + minus)
    axes = [(i, j) for i, j in combinations(range(6), 2) if i // 2 != j // 2]
    partition = occupation = boundary = 0
    for arm in product(SPINS, repeat=6):
        occupied = sum(s * s for s in arm)
        scale = c ** occupied * d ** (6 - occupied)
        leaves = [(5, local[1, s]) for s in arm]
        leaves.extend((4, local[2, arm[i] + arm[j]]) for i, j in axes)
        weight = scale * prod(f for _, (f, _, _) in leaves)
        center_f, center_g, center_q = local[6, sum(arm)]
        partition += weight * center_f
        occupation += weight * center_q
        boundary += center_g * sum(deg * g * (weight // f) for deg, (f, g, _) in leaves)
    denominator = d ** 25 * (a * b) ** 36
    return F(partition, denominator), F(occupation, partition), F(boundary, partition)


def phi_upper(z, w):
    """Rigorous upper bound for 4 tanh(K/4) T_B, tanh(K/4) = (z^(1/2)-1)/(z^(1/2)+1)."""
    _, _, t = ball(z, w)
    r = sqrt_bounds(z)[1]
    return 4 * t * (r - 1) / (r + 1)


def order_lower(z, w):
    """Rigorous lower bound for Q_B - I_0/K."""
    _, q, _ = ball(z, w)
    return q - I0_HI / log_bounds(z)[0]


def disordered(z, a):
    return phi_upper(z, z ** a) < 1


def ordered(z, a):
    return order_lower(z, z ** a) > 0


def best(test, lo, hi, want_true_at_lo, scale=1000):
    """Grid bisection on n/scale; the predicate is monotone in z."""
    lo, hi = int(lo * scale), int(hi * scale)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if test(F(mid, scale)) == want_true_at_lo:
            lo = mid
        else:
            hi = mid
    return F(lo, scale) if want_true_at_lo else F(hi, scale)


STRIPS = {  # k: (z_minus, z_plus) for -(k+1) <= D/J <= -k
    0: (F(649, 500), F(1413, 1000)),
    1: (F(32, 25), F(1379, 1000)),
    2: (F(1267, 1000), F(1357, 1000)),
    3: (F(1257, 1000), F(1341, 1000)),
    4: (F(1249, 1000), F(1329, 1000)),
    5: (F(1243, 1000), F(33, 25)),
}
ZERO_FIELD = (F(331, 250), F(137, 97))


def main():
    if "--search" in sys.argv:
        for k in range(0, 6):
            zm = best(lambda z: disordered(z, k + 1), 1.1, 1.6, True)
            zp = best(lambda z: ordered(z, k), 1.1, 1.6, False)
            print(f"strip [{-(k+1)},{-k}]: z_- = {zm} ({float(zm)}), z_+ = {zp} ({float(zp)})")
        return
    for k, (zm, zp) in STRIPS.items():
        p, m2 = phi_upper(zm, zm ** (k + 1)), order_lower(zp, zp ** k)
        assert p < 1 and m2 > 0
        # activity monotonicity at the endpoints, checked directly
        assert phi_upper(zm, zm ** k) <= p and order_lower(zp, zp ** (k + 1)) >= m2
        print(f"{-(k+1)}<=D/J<={-k}: {zm}<e^Kc<{zp}  Phi<{float(p):.6f}  m+^2>{float(m2):.6f}")
    zm, zp = ZERO_FIELD
    p, m2 = phi_upper(zm, F(1)), order_lower(zp, F(1))
    assert p < 1 and m2 > 0
    print(f"D=0: {zm}<e^Kc<{zp}  Phi<{float(p):.8f}  m+^2>{float(m2):.6f}")
    # agreement with an independent implementation of the ball sum
    assert F(969349157261613, 10**15) < phi_upper(F(251, 200), F(251, 200)**4) < F(969349157261614, 10**15)
    print("PASS: Blume-Capel strip windows")


if __name__ == "__main__":
    main()
