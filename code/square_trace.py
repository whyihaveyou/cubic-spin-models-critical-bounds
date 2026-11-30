#!/usr/bin/env python3
"""Exact checks for the square-trace comparison (Section 3 of the paper).

Checks Lemma 3.1 (the cubic edges are partitioned by the three square families, and
every vertex lies in three squares), Lemma 3.2 (the one-square trace depends only on
the number of negative edges, with a nonnegative pair coefficient), and Theorem 3.3 on
the 2x2x2 box with plus boundary condition, where both sides can be computed exactly.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import prod


Point = tuple[int, int, int]
Edge = tuple[Point, Point]


def canon_edge(a: Point, b: Point) -> Edge:
    return (a, b) if a <= b else (b, a)


def cycle_edges(vertices: tuple[Point, Point, Point, Point]) -> tuple[Edge, ...]:
    return tuple(
        canon_edge(vertices[i], vertices[(i + 1) % 4]) for i in range(4)
    )


def square_families_torus(L: int) -> list[tuple[str, tuple[Point, Point, Point, Point]]]:
    """Return the three square families on an even L^3 torus."""
    if L % 2:
        raise ValueError("L must be even")
    out: list[tuple[str, tuple[Point, Point, Point, Point]]] = []
    for x, y, z in product(range(L), repeat=3):
        if x % 2 == 0 and z % 2 == 0:
            v = (
                (x, y, z),
                ((x + 1) % L, y, z),
                ((x + 1) % L, y, (z + 1) % L),
                (x, y, (z + 1) % L),
            )
            out.append(("xz", v))
        if x % 2 == 1 and y % 2 == 1:
            v = (
                (x, y, z),
                ((x + 1) % L, y, z),
                ((x + 1) % L, (y + 1) % L, z),
                (x, (y + 1) % L, z),
            )
            out.append(("xy", v))
        if y % 2 == 0 and z % 2 == 1:
            v = (
                (x, y, z),
                (x, (y + 1) % L, z),
                (x, (y + 1) % L, (z + 1) % L),
                (x, y, (z + 1) % L),
            )
            out.append(("yz", v))
    return out


def check_torus_partition(L: int = 4) -> None:
    squares = square_families_torus(L)
    edge_count: defaultdict[Edge, int] = defaultdict(int)
    incidence: defaultdict[Point, int] = defaultdict(int)
    for _, vertices in squares:
        for edge in cycle_edges(vertices):
            edge_count[edge] += 1
        for vertex in vertices:
            incidence[vertex] += 1
    expected_edges = {
        canon_edge((x, y, z), ((x + dx) % L, (y + dy) % L, (z + dz) % L))
        for x, y, z in product(range(L), repeat=3)
        for dx, dy, dz in ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    }
    assert set(edge_count) == expected_edges
    assert all(value == 1 for value in edge_count.values())
    assert all(incidence[(x, y, z)] == 3 for x, y, z in product(range(L), repeat=3))
    assert len(squares) == 3 * L**3 // 4
    print(f"torus partition L={L}: {len(squares)} squares, {len(edge_count)} edges, incidence=3")


def touching_squares(n: int) -> list[tuple[str, tuple[Point, Point, Point, Point]]]:
    """Squares in the infinite partition having a vertex in [0,n)^3."""
    box = {(x, y, z) for x, y, z in product(range(n), repeat=3)}
    out: list[tuple[str, tuple[Point, Point, Point, Point]]] = []
    # A lower corner outside [-1,n-1]^3 cannot touch the box.
    for x, y, z in product(range(-1, n), repeat=3):
        if x % 2 == 0 and z % 2 == 0:
            v = ((x, y, z), (x + 1, y, z), (x + 1, y, z + 1), (x, y, z + 1))
            if any(point in box for point in v):
                out.append(("xz", v))
        if x % 2 == 1 and y % 2 == 1:
            v = ((x, y, z), (x + 1, y, z), (x + 1, y + 1, z), (x, y + 1, z))
            if any(point in box for point in v):
                out.append(("xy", v))
        if y % 2 == 0 and z % 2 == 1:
            v = ((x, y, z), (x, y + 1, z), (x, y + 1, z + 1), (x, y, z + 1))
            if any(point in box for point in v):
                out.append(("yz", v))
    return out


def all_edges_touching_box(n: int) -> set[Edge]:
    box = {(x, y, z) for x, y, z in product(range(n), repeat=3)}
    edges: set[Edge] = set()
    for x, y, z in box:
        for dx, dy, dz in (
            (1, 0, 0),
            (-1, 0, 0),
            (0, 1, 0),
            (0, -1, 0),
            (0, 0, 1),
            (0, 0, -1),
        ):
            edges.add(canon_edge((x, y, z), (x + dx, y + dy, z + dz)))
    return edges


def check_finite_partition(n: int = 2) -> list[tuple[str, tuple[Point, Point, Point, Point]]]:
    squares = touching_squares(n)
    edge_count: defaultdict[Edge, int] = defaultdict(int)
    for _, vertices in squares:
        for edge in cycle_edges(vertices):
            edge_count[edge] += 1
    physical = all_edges_touching_box(n)
    assert physical <= set(edge_count)
    assert all(edge_count[edge] == 1 for edge in physical)
    print(f"finite touching partition n={n}: {len(squares)} squares, {len(physical)} physical edges")
    return squares


def square_trace(P: Fraction, Q: Fraction, u: tuple[int, int, int, int]) -> Fraction:
    """Sum out the partner spin on one square (Lemma 3.2), in activity variables.

    P=e^(2b), Q=e^(2c).  A plus edge contributes P or Q and a minus edge
    contributes one.  The omitted factor exp[-4(b+c)] is common to all u.
    """
    total = Fraction(0)
    for bits in product((0, 1), repeat=4):
        xi = tuple(1 if bit == 0 else -1 for bit in bits)
        xi_edge = tuple(xi[i] * xi[(i + 1) % 4] for i in range(4))
        p_exp = sum((edge == 1) for edge in xi_edge)
        q_exp = sum((u[i] * edge == 1) for i, edge in enumerate(xi_edge))
        total += P**p_exp * Q**q_exp
    return total


def square_trace_integer(
    P: Fraction, Q: Fraction, u: tuple[int, int, int, int]
) -> int:
    """The same trace with one common integer denominator per square."""
    pn, pd = P.numerator, P.denominator
    qn, qd = Q.numerator, Q.denominator
    total = 0
    for bits in product((0, 1), repeat=4):
        xi = tuple(1 if bit == 0 else -1 for bit in bits)
        xi_edge = tuple(xi[i] * xi[(i + 1) % 4] for i in range(4))
        p_exp = sum(edge == 1 for edge in xi_edge)
        q_exp = sum(u[i] * edge == 1 for i, edge in enumerate(xi_edge))
        total += pn**p_exp * pd ** (4 - p_exp) * qn**q_exp * qd ** (4 - q_exp)
    return total


def H(x: Fraction) -> Fraction:
    """The symmetric Laurent polynomial x^2+x^-2+6."""
    return x * x + 1 / (x * x) + 6


def check_square_trace() -> None:
    P, Q = Fraction(9, 2), Fraction(13, 10)
    by_j: dict[int, set[Fraction]] = defaultdict(set)
    for u_bits in product((1, -1), repeat=4):
        if prod(u_bits) != 1:
            continue
        j = sum(value == -1 for value in u_bits)
        by_j[j].add(square_trace(P, Q, u_bits))
    assert all(len(values) == 1 for values in by_j.values())
    W0 = next(iter(by_j[0]))
    W2 = next(iter(by_j[2]))
    W4 = next(iter(by_j[4]))
    assert W0 * W4 > W2 * W2
    assert W0 / W4 == H(P * Q) / H(P / Q)
    # If either remaining coupling vanishes, the induced pair coefficient is 0.
    for P0, Q0 in ((Fraction(1), Q), (P, Fraction(1))):
        values: dict[int, Fraction] = {}
        for u_bits in product((1, -1), repeat=4):
            if prod(u_bits) == 1:
                values[sum(value == -1 for value in u_bits)] = square_trace(P0, Q0, u_bits)
        assert values[0] * values[4] == values[2] * values[2]
    print(
        "square trace: j=0,2,4 are arrangement-independent; "
        f"W0/W4={float(W0 / W4):.12f}; pair coefficient strictly positive"
    )


def signs_for_square(vertices: tuple[Point, Point, Point, Point], assignment: dict[Point, int]) -> tuple[int, int, int, int]:
    return tuple(
        assignment.get(vertices[i], 1) * assignment.get(vertices[(i + 1) % 4], 1)
        for i in range(4)
    )


def split_magnetization(
    n: int,
    r: Fraction,
    P: Fraction,
    Q: Fraction,
    squares: list[tuple[str, tuple[Point, Point, Point, Point]]],
) -> Fraction:
    box = sorted((x, y, z) for x, y, z in product(range(n), repeat=3))
    box_set = set(box)
    all_edges = sorted({edge for _, v in squares for edge in cycle_edges(v)})
    rn, rd = r.numerator, r.denominator
    edge_count = len(all_edges)
    weights: dict[int, int] = {}
    for mask in range(1 << len(box)):
        assignment = {point: (1 if mask >> i & 1 == 0 else -1) for i, point in enumerate(box)}
        minus = sum(
            assignment.get(a, 1) * assignment.get(b, 1) == -1
            for a, b in all_edges
        )
        w = rn ** (edge_count - minus) * rd**minus
        for _, vertices in squares:
            w *= square_trace_integer(P, Q, signs_for_square(vertices, assignment))
        weights[mask] = w
    denominator = sum(weights.values())
    numerator = sum(
        weight * (1 if mask & 1 == 0 else -1) for mask, weight in weights.items()
    )
    assert denominator > 0
    assert box_set
    return Fraction(numerator, denominator)


def full_magnetization(n: int, r: Fraction, P: Fraction, Q: Fraction) -> Fraction:
    box = sorted((x, y, z) for x, y, z in product(range(n), repeat=3))
    box_set = set(box)
    edges = sorted(all_edges_touching_box(n))
    rn, rd = r.numerator, r.denominator
    pn, pd = P.numerator, P.denominator
    qn, qd = Q.numerator, Q.denominator
    edge_count = len(edges)
    weights: dict[int, int] = {}
    for eta_mask in range(1 << len(box)):
        eta = {point: (1 if eta_mask >> i & 1 == 0 else -1) for i, point in enumerate(box)}
        for xi_mask in range(1 << len(box)):
            xi = {point: (1 if xi_mask >> i & 1 == 0 else -1) for i, point in enumerate(box)}
            d_eta = d_xi = d_prod = 0
            for a, b in edges:
                eta_edge = eta.get(a, 1) * eta.get(b, 1)
                xi_edge = xi.get(a, 1) * xi.get(b, 1)
                d_eta += eta_edge == -1
                d_xi += xi_edge == -1
                d_prod += eta_edge * xi_edge == -1
            w = (
                rn ** (edge_count - d_eta)
                * rd**d_eta
                * pn ** (edge_count - d_xi)
                * pd**d_xi
                * qn ** (edge_count - d_prod)
                * qd**d_prod
            )
            key = eta_mask
            weights[key] = weights.get(key, Fraction(0)) + w
    denominator = sum(weights.values())
    numerator = sum(
        weight * (1 if mask & 1 == 0 else -1) for mask, weight in weights.items()
    )
    assert denominator > 0 and box_set
    return Fraction(numerator, denominator)


def ising_magnetization(n: int, R: Fraction, edges: set[Edge]) -> Fraction:
    box = sorted((x, y, z) for x, y, z in product(range(n), repeat=3))
    rn, rd = R.numerator, R.denominator
    weights: dict[int, int] = {}
    edges_sorted = sorted(edges)
    edge_count = len(edges_sorted)
    for mask in range(1 << len(box)):
        assignment = {point: (1 if mask >> i & 1 == 0 else -1) for i, point in enumerate(box)}
        minus = sum(assignment.get(a, 1) * assignment.get(b, 1) == -1 for a, b in edges_sorted)
        weights[mask] = rn ** (edge_count - minus) * rd**minus
    denominator = sum(weights.values())
    numerator = sum(weight * (1 if mask & 1 == 0 else -1) for mask, weight in weights.items())
    return Fraction(numerator, denominator)


def check_finite_comparison() -> None:
    n = 2
    squares = check_finite_partition(n)
    r = Fraction(13, 10)  # exp(2J)
    P = Fraction(9, 2)  # exp(2U), coupling of the first partner
    Q = r  # exp(2J), coupling of the second partner
    m_split = split_magnetization(n, r, P, Q, squares)
    m_full = full_magnetization(n, r, P, Q)
    R0 = Fraction(1585, 1000)
    m_is = ising_magnetization(n, R0, {edge for _, v in squares for edge in cycle_edges(v)})
    assert m_full >= m_split
    assert m_split >= m_is
    print(
        "2^3 plus-boundary check: "
        f"m_full={float(m_full):.10f}, m_split={float(m_split):.10f}, "
        f"m_Ising(R0)={float(m_is):.10f}"
    )


def main() -> None:
    check_torus_partition()
    check_square_trace()
    check_finite_comparison()
    print("PASS: square partition, one-square trace and finite comparison")


if __name__ == "__main__":
    main()

