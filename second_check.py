#!/usr/bin/env python3
"""Second check for the paper "An inequality for polynomials with separated real zeros". It shares no code with verify.py.

Python 3.8 or later, no packages, about ten seconds. This program works in floating point. It tests the formulas of
Sections 4 to 6: the product of gamma functions, the two series, Lemma 4.1, the monotone function K, and the examples.
"""
import math
import random

pi = math.pi
rng = random.Random(7)


def f(c, x):
    """sum over j >= 0 of 1/((c+j)^2 - x): 200 terms and the Euler-Maclaurin formula for the rest"""
    y = c + 200
    head = math.fsum(1 / ((c + j) ** 2 - x) for j in range(200))
    r = math.sqrt(x)
    integral = math.log((y + r) / (y - r)) / (2 * r) if r > 0 else 1 / y
    return head + integral + 0.5 / (y * y - x) + y / (6 * (y * y - x) ** 2)


def log_G(A, B, s):
    return math.lgamma(A + s) + math.lgamma(A - s) + math.lgamma(B + s) + math.lgamma(B - s)


def L(A, B, s):
    return 2 * s * (f(A, s * s) + f(B, s * s))


def K(A, B, s):
    return math.exp(log_G(A, B, s)) * (2 * pi - L(A, B, s) / math.tan(pi * s))


def close(a, b, size, what, eps=1e-9):
    if abs(a - b) > eps * size:
        raise SystemExit("ERROR in " + what + ": %r %r" % (a, b))


def need(condition, what):
    if not condition:
        raise SystemExit("ERROR in " + what)


# formula (4.1)
for _ in range(3000):
    n = rng.randint(1, 12)
    q = -rng.random() * (n - 1)
    s = rng.random() * 0.99
    left = 2 * pi ** 2 * math.prod((q + k) ** 2 - s * s for k in range(n))
    right = (math.cos(2 * pi * s) - math.cos(2 * pi * q)) * math.exp(log_G(q + n, 1 - q, s))
    close(left, right, 2 * pi ** 2 * math.prod((q + k) ** 2 + s * s for k in range(n)) + math.exp(log_G(q + n, 1 - q, s)), "(4.1)")
print("formula (4.1): 3000 random cases")

# formulas (4.2) and (4.3)
for _ in range(500):
    A, B, s = 1 + 9 * rng.random(), 1 + 9 * rng.random(), 0.01 + 0.47 * rng.random()
    h = 1e-5
    close((log_G(A, B, s + h) - log_G(A, B, s - h)) / (2 * h), L(A, B, s), 1 + abs(L(A, B, s)), "(4.2)", 1e-6)
    close(pi * math.tan(pi * s), 2 * s * f(0.5, s * s), 1 + pi * math.tan(pi * s), "(4.3)")
print("formulas (4.2) and (4.3): 500 random cases")

# Lemma 4.1
grid = [0.2499 * i / 30 for i in range(31)]
half = [f(0.5, x) for x in grid]
for c in (0.5001, 0.55, 0.7, 0.9, 1, 1.05, 1.3, 1.7, 2, 3, 6, 15, 60, 500):
    rho = [f(c, x) / h for x, h in zip(grid, half)]
    need(all(0 < r < 1 for r in rho) and all(a > b for a, b in zip(rho, rho[1:])), "Lemma 4.1")
print("Lemma 4.1: decreasing on a grid for 14 values of c")

# K is increasing, and the inequality at the end of Section 4
for _ in range(120):
    A, B = 1 + rng.choice([0, 0.2, 2, 20]) * rng.random(), 1 + rng.choice([0, 0.2, 2, 20]) * rng.random()
    values = [K(A, B, 0.4995 * (i + 1) / 25) for i in range(25)]
    need(all(a < b for a, b in zip(values, values[1:])) and values[0] > 0, "monotonicity of K")
for _ in range(2500):
    n = rng.randint(1, 9)
    q = -rng.random() * (n - 1)
    A, B, kappa = q + n, 1 - q, math.cos(2 * pi * q)
    v = 0.25 + 0.2499 * rng.random()
    u = 0.5 - v
    G = {t: math.exp(log_G(A, B, t)) for t in (u, v)}
    dG = {t: G[t] * L(A, B, t) for t in (u, v)}
    dPhi = {t: -2 * pi * math.sin(2 * pi * t) * G[t] + (math.cos(2 * pi * t) - kappa) * dG[t] for t in (u, v)}
    def slope(t):                        # 2 pi^2 P_Y'(t) from the product rule
        return 2 * pi ** 2 * sum(-2 * t * math.prod((q + k) ** 2 - t * t for k in range(n) if k != i) for i in range(n))
    size = 1 + abs(dPhi[u]) + abs(dPhi[v]) + dG[v] + 20 * G[v]
    close(slope(u), dPhi[u], size, "derivative of (4.1)")
    close(slope(v), dPhi[v], size, "derivative of (4.1)")
    need(dPhi[u] - dPhi[v] >= math.sin(2 * pi * v) * (K(A, B, v) - K(A, B, u)) - 1e-9 * size, "the last inequality")
print("K is increasing for 120 pairs A, B; the last inequality of Section 4 holds in 2500 random cases")

# formula (5.1) for the sine
for _ in range(3000):
    lam, eps, gam, M, x = rng.random(), rng.random(), rng.random(), 0.5 + 4 * rng.random(), 9 * rng.random()
    delta = lam + eps
    S = lambda t: math.sin(pi * t / M)
    F = lambda a, b: S(x - a) * S(x + a) - S(x - b) * S(x + b)
    close(F(lam + gam, delta + gam) - F(lam, delta),
          2 * math.cos(pi * (lam + delta + gam) / M) * math.sin(pi * gam / M) * math.sin(pi * eps / M), 1, "(5.1)")
print("formula (5.1): 3000 random cases")

# Section 6: 1/(Gamma(x-s)Gamma(x+s)) is concave for |s| <= 1/4, and not much further
def rgamma(t):
    if t > 0:
        return math.exp(-math.lgamma(t))
    if t == math.floor(t):
        return 0.0
    return math.sin(pi * t) / pi * math.exp(math.lgamma(1 - t))
def second_difference(x, s, h):
    g = lambda t: rgamma(x - t) * rgamma(x + t)
    return g(s + h) - 2 * g(s) + g(s - h), abs(g(s + h)) + 2 * abs(g(s)) + abs(g(s - h))
for _ in range(20000):
    x = rng.uniform(-9, 9)
    h = 0.02 * rng.random() + 0.002
    s = (0.25 - h) * rng.random()
    d, size = second_difference(x, s, h)
    need(d <= 1e-11 * size, "the example with the gamma function")
found = any(second_difference(-30.5 + 0.05 * i, 0.27, 0.01)[0] > 0 for i in range(21))
need(found, "the example with the gamma function beyond 1/4")
print("Section 6: 1/(Gamma(x-s)Gamma(x+s)) concave for |s| <= 1/4 in 20000 random cases, not concave near 0.27 for some x")

print("CONFIRMED")
