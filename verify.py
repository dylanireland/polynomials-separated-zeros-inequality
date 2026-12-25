#!/usr/bin/env python3
"""Checks for the paper "An inequality for polynomials with separated real zeros".

Python 3.8 or later, no packages, less than a minute. Everything here is exact: whole numbers and fractions.
A polynomial is given by the list of its zeros. If all zeros, x and the steps are multiplied by the same number, the
inequality does not change, so it is enough to test whole numbers.

The program tests the statements in small and in random cases. The proof is in the paper and does not use it.
"""
import random
from fractions import Fraction
from itertools import product

rnd = random.Random(20261224)


def value(zeros, x):
    r = 1
    for z in zeros:
        r *= x - z
    return r


def F(zeros, x, lam, delta):
    """F_{lam,delta}(p,x) = p(x-lam)p(x+lam) - p(x-delta)p(x+delta)"""
    return value(zeros, x - lam) * value(zeros, x + lam) - value(zeros, x - delta) * value(zeros, x + delta)


def random_zeros(n, mesh, how_often_tight):
    """n whole numbers, neighbours at distance at least mesh"""
    z = [0]
    while len(z) < n:
        extra = 0 if rnd.random() < how_often_tight else rnd.randint(0, 2 * mesh)
        z.append(z[-1] + mesh + extra)
    return z[:n]


def compare(zeros, x, lam, delta, gam):
    """Theorem 1.2: never negative, and positive except in the trivial cases"""
    d = F(zeros, x, lam + gam, delta + gam) - F(zeros, x, lam, delta)
    trivial = gam == 0 or lam == delta or not zeros
    assert d == 0 if trivial else d > 0, ("Theorem 1.2 fails", zeros, x, lam, delta, gam)


def example():
    """the example in the introduction"""
    p, q = [-4, 0, 4], [-3, 0, 3]
    P = [value(p, 2 - s) * value(p, 2 + s) for s in (0, 1, 2)]
    assert P == [576, 315, 0]
    h = Fraction(3, 2)
    Q = [value(q, h - s) * value(q, h + s) for s in (0, 1, 2)]
    assert Q[0] - Q[1] > 0 > Q[1] - Q[2]
    print("example: products", P, "for zeros at distance 4;", [float(a) for a in Q], "for zeros at distance 3")


def main_theorem():
    count = 0
    # all cases in a small range
    for lam, delta, gam in product(range(3), range(3), range(3)):
        mesh = 2 * (lam + delta + gam)
        if lam > delta or mesh == 0:
            continue
        for n in range(0, 5):
            for extra in product(range(2), repeat=max(n - 1, 0)):
                zeros = [0] * min(n, 1)
                for e in extra:
                    zeros.append(zeros[-1] + mesh + e)
                for x in range(-2, (zeros[-1] if zeros else 0) + 3):
                    compare(zeros, x, lam, delta, gam)
                    count += 1
    # random cases, most of them with many zeros at the smallest distance
    for _ in range(120000):
        size = rnd.choice([1, 2, 5, 20, 200])
        lam, delta, gam = rnd.randint(0, size), rnd.randint(0, size), rnd.randint(0, size)
        lam, delta = min(lam, delta), max(lam, delta)
        mesh = 2 * (lam + delta + gam)
        if mesh == 0:
            continue
        zeros = random_zeros(rnd.randint(1, rnd.choice([4, 10, 20])), mesh, rnd.choice([0.5, 0.9, 1]))
        compare(zeros, rnd.randint(-mesh, zeros[-1] + mesh), lam, delta, gam)
        count += 1
    print("Theorem 1.2:", count, "cases, the inequality is strict in all cases that are not trivial")


def coefficients(zeros):
    c = [1]
    for z in zeros:
        c = [(c[i - 1] if i else 0) - z * (c[i] if i < len(c) else 0) for i in range(len(c) + 1)]
    return c


def derivative(c):
    return [i * c[i] for i in range(1, len(c))] or [0]


def evaluate(c, x):
    r = 0
    for a in reversed(c):
        r = r * x + a
    return r


def derivative_theorem():
    for _ in range(40000):
        mesh = 4 * rnd.choice([1, 2, 5, 30, 200])
        zeros = random_zeros(rnd.randint(1, 10), mesh, rnd.choice([0, 0.7, 1]))
        x = rnd.randint(-mesh, zeros[-1] + mesh)
        p = coefficients(zeros)
        p1 = derivative(p)
        p2 = derivative(p1)
        # P(s) = p(x-s)p(x+s), P'(s) = p(x-s)p'(x+s) - p'(x-s)p(x+s)
        def dP(s):
            return evaluate(p, x - s) * evaluate(p1, x + s) - evaluate(p1, x - s) * evaluate(p, x + s)
        v = rnd.randint(0, mesh // 2)
        u = rnd.randint(0, min(v, mesh // 2 - v))
        assert dP(u) > dP(v) if 0 < u < v else dP(u) >= dP(v), ("Theorem 1.4 fails", zeros, x, u, v)
        a, b = x, x + rnd.randint(0, mesh // 2)
        left = evaluate(p, a) * evaluate(p2, b) + evaluate(p2, a) * evaluate(p, b)
        assert left <= 2 * evaluate(p1, a) * evaluate(p1, b), ("Corollary 1.5 fails", zeros, a, b)
    print("Theorem 1.4 and Corollary 1.5: 40000 random cases each")


def P_set(X, s):
    r = 1
    for y in X:
        r *= y * y - s * s
    return r


def Lam(X, u, v):
    """P_X'(u) - P_X'(v), by the product rule"""
    def d(s):
        total = 0
        for i in range(len(X)):
            total += P_set(X[:i] + X[i + 1:], s)
        return -2 * s * total
    return d(u) - d(v)


def replacements():
    """the three steps in the proof of Proposition 3.1; the unit is an even number, so all points are whole numbers"""
    steps = 0
    for _ in range(6000):
        unit = 2 * rnd.choice([2, 3, 10, 60])
        u = rnd.randint(0, unit // 4)
        v = unit // 2 - u
        if u == v:
            continue
        n = rnd.randint(1, 8)
        X = random_zeros(n, unit, rnd.choice([0, 0.5, 0.9]))
        shift = rnd.randint(-X[-1] - 2 * unit, 2 * unit)
        X = [a + shift for a in X]
        m = min(range(n), key=lambda i: abs(X[i]))
        if X[m] < 0:
            X = [-a for a in reversed(X)]
            m = n - 1 - m
        last = Lam(X, u, v)
        plan = []
        if m == 0 or X[m] >= unit:
            plan.append((m, 0))
        centre = 0 if plan else X[m]
        plan += [(m + i, centre + i * unit) for i in range(1, n - m)]
        plan += [(m - i, centre - i * unit) for i in range(1, m + 1)]
        for i, new in plan:
            assert abs(new) <= abs(X[i])
            X[i] = new
            assert all(X[k + 1] - X[k] >= unit for k in range(n - 1)), "the set is not separated"
            now = Lam(X, u, v)
            assert now <= last, "Lambda has increased"
            last = now
            steps += 1
        assert X == [X[0] + k * unit for k in range(n)] and X[0] <= 0 <= X[-1]
        assert last > 0 if u > 0 else last >= 0
    print("Section 3:", steps, "replacements, the set always stays separated and Lambda never increases")


def sharpness():
    """Theorem 1.3: zeros at distance M < 2(lam+delta+gam), the inequality fails"""
    for lam, delta, gam in ((0, 100, 100), (30, 50, 7), (0, 1, 300), (200, 300, 100)):
        S = lam + delta + gam
        for M in (S, 3 * S // 2, 19 * S // 10, 39 * S // 20):
            for x in (0, M // 3, M // 2):
                N = 1
                while True:
                    zeros = [k * M for k in range(-N, N + 1)]
                    if F(zeros, x, lam + gam, delta + gam) < F(zeros, x, lam, delta):
                        break
                    N += 1
                    assert N < 200, "no polynomial found"
    print("Theorem 1.3: polynomials found for 4 triples, 4 distances below the bound and 3 values of x")


TABLE = {2: "3.7417", 3: "3.7946", 4: "3.8534", 5: "3.8759", 10: "3.9380", 20: "3.9685", 50: "3.9873", 100: "3.9936"}


def table():
    """Table 1: for n zeros at distance d, inequality (1.1) fails for some x if d is 0.0001 below the number in the
    table. With d 0.0001 above it, it holds for all x of a grid between two zeros in the middle."""
    unit = 10000
    for n, entry in TABLE.items():
        d = int(Fraction(entry) * unit)
        def smallest(dist):
            """smallest difference of the two sides: a grid between two zeros in the middle, refined four times"""
            zeros = [dist * k for k in range(n)]
            def d11(x):
                return F(zeros, x, unit, 2 * unit) - F(zeros, x, 0, unit)
            left, step = dist * ((n - 1) // 2), dist // 40
            best = min(range(left, left + dist + 1, step), key=d11)
            for _ in range(4):
                step = max(1, step // 5)
                best = min((best + i * step for i in range(-6, 7)), key=d11)
            return d11(best)
        assert smallest(d - 1) < 0 < smallest(d + 1), ("table", n, entry)
    print("Table 1: the inequality changes at the distances", ", ".join(TABLE.values()))


def question():
    """the open question on higher derivatives: no counterexample in a small random test"""
    for _ in range(20000):
        mesh = 4 * rnd.choice([1, 3, 10, 100])
        zeros = random_zeros(rnd.randint(1, 9), mesh, rnd.choice([0, 0.6, 1]))
        x = rnd.randint(0, zeros[-1] + mesh // 2)
        c = [1]
        for z in zeros:                      # coefficients of P(s) in powers of s^2
            w = (x - z) ** 2
            c = [w * (c[i] if i < len(c) else 0) - (c[i - 1] if i else 0) for i in range(len(c) + 1)]
        full = [0] * (2 * len(c) - 1)
        full[::2] = c
        s = rnd.choice([mesh // 4, rnd.randint(0, mesh // 4)])
        for m in range(1, 6):
            full = derivative(derivative(full))
            assert (-1) ** m * evaluate(full, s) >= 0, ("counterexample to the question", zeros, x, s, m)
    print("open question on higher derivatives: 20000 random cases, no counterexample for m = 1 to 5")


if __name__ == "__main__":
    example()
    main_theorem()
    derivative_theorem()
    replacements()
    sharpness()
    table()
    question()
    print("CONFIRMED")
