"""Exact checks for paired-intact-shortgap.md. Uses only the standard library."""

from fractions import Fraction as F
from itertools import product
from math import factorial

WIDTH = 6
CAP = 32
THRESHOLDS = (3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 16, 18, 20)
S = F(31, 100)
FEE = F(23854, 10**6)
G = F(23555, 10**6)
P, DEN = 34984, 100000
SCALE = 10**12
CASES = ((F(600, 1000), F(20308, 100000)), (F(586, 1000), F(20275, 100000)))
PI_LO = F(314159, 100000)


def check(condition):
    if not condition:
        raise ArithmeticError("Certificate failed")


def exp_poly(x, degree):
    return sum(x**i / factorial(i) for i in range(degree + 1))


def exp_upper(x):
    check(0 <= x < 1)
    return exp_poly(x, 15) + 2 * x**16 / factorial(16)


def cos_upper(x):
    check(0 <= x <= 1)
    return sum((-1)**i * x**(2*i) / factorial(2*i) for i in range(5))


def check_constants():
    # Machin's identity and the alternating arctangent series.
    def atan_sum(q, terms):
        return sum(F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(terms))

    check(16*atan_sum(5, 6) - 4*atan_sum(239, 3) > PI_LO)
    check(cos_upper(PI_LO * THRESHOLDS[-1] / 64) < min(b for b, _ in CASES))

    # The tangent of log cosh(s sqrt(y)) at a^2.
    a = F(79, 100)
    x = S * a
    lo, hi = exp_poly(2*x, 15), exp_upper(2*x)
    g_lo = S*(lo-1) / (4*a*(lo+1))
    g_hi = S*(hi-1) / (4*a*(hi+1))
    z = (exp_upper(x) + exp_poly(-x, 16)) / 2 - 1
    check(0 < z < 1)
    f_hi = sum((-1)**(i-1) * z**i / i for i in range(1, 8)) - (2*a*a-1)*g_lo
    check(f_hi + max(abs(g_lo-G), abs(g_hi-G)) <= FEE)
    check(4*G < S and exp_upper(S-FEE-G)/2 <= 1 - F(P, DEN))

    # log 2 = 2 atanh(1/3), with the tail bounded by a geometric series.
    n = 12
    ln_lo = sum(F(2, (2*j+1)*3**(2*j+1)) for j in range(n))
    ln_hi = ln_lo + F(2, (2*n+1)*3**(2*n+1)) * F(9, 8)
    h1, h2 = (ln_hi + FEE - (S-G)*b - saving for b, saving in CASES)
    check(max(h1, h2) < ln_lo/2)
    check(h1 * (2 + F(2, 76)) < ln_lo)
    check(h2 * (2 + F(8, 7792)) < ln_lo)
    check(h1 * (1 + F(4, 7700)) + h2 * (1 + F(1, 77)) < ln_lo)


def canonical(state):
    return min(v[i:] + v[:i] for v in (state, state[::-1]) for i in range(WIDTH))


def build_transitions():
    # Each bit pattern has probability mass / DEN**WIDTH.
    patterns = []
    for bits in product((0, 1), repeat=WIDTH):
        if any(bits[i] and bits[i-1] for i in range(WIDTH)):
            continue
        near = tuple(bits[i-1] or bits[(i+1) % WIDTH] for i in range(WIDTH))
        k = sum(bits)
        patterns.append((bits, near, P**k * (DEN-P)**(WIDTH-k)))

    # Iterate to closure. The six caps need not lie in THRESHOLDS.
    states = [(CAP,) * WIDTH]
    ids = {states[0]: 0}
    operators = []
    for state in states:
        rows = [{} for _ in THRESHOLDS]
        for bits, near, mass in patterns:
            if any(bit and a <= CAP//2 for bit, a in zip(bits, state)):
                continue
            residual = tuple(min(CAP, 2*a - CAP*bit) for bit, a in zip(bits, state))
            for row, u in zip(rows, THRESHOLDS):
                new = canonical(tuple(min(a, u) if hit else a
                                      for a, hit in zip(residual, near)))
                if new not in ids:
                    ids[new] = len(states)
                    states.append(new)
                j = ids[new]
                row[j] = row.get(j, 0) + mass
        operators.append([tuple(row.items()) for row in rows])
    check(len(operators) == len(states) == 11370)
    return operators


def multiplier(b, v):
    # Upper bound on SCALE times the secant penalty's exponential.
    cos_hi = cos_upper(PI_LO * v / 64)
    check(0 < cos_hi <= 1)
    x = WIDTH * (S-G) * b * (1/cos_hi - 1)
    return 1 + int(SCALE / exp_poly(x, 18))


def verify(operators, b, saving):
    weights = [multiplier(b, v) for v in (0,) + THRESHOLDS[:-1]]

    def update(vector):
        # Maximize over the threshold at every state.
        return [max(w * sum(vector[j]*mass for j, mass in row)
                    for row, w in zip(rows, weights)) for rows in operators]

    # This iteration only proposes a witness. The last test verifies every row.
    z = [SCALE] * len(operators)
    for _ in range(20):
        y = update(z)
        z = [1 + value*SCALE//y[0] for value in y]
    target = exp_poly(-WIDTH*saving, 15)
    check(target > 0 and min(z) > 0)
    check(all(x*target.denominator < y*SCALE*DEN**WIDTH*target.numerator
              for x, y in zip(update(z), z)))
    print(f"b = {b}, saving = {saving} passed on {len(z)} states")


if __name__ == "__main__":
    check_constants()
    transitions = build_transitions()
    for case in CASES:
        verify(transitions, *case)
