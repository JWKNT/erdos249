"""Enclose the constant for runs above X/ln m using integer arithmetic.

Run python3 -B experiments/paired_runs.py from the repository root.
"""
from fractions import Fraction as F
from itertools import product
from math import comb, isqrt, prod

rho = F(1, 4096)


def zeta(s, depth=96):
    # Euler transform of the alternating series. The inner sum lies in [0,1].
    low = F(0)
    for k in range(depth):
        term = sum(F((-1)**n * comb(k, n), (n+1)**s) for n in range(k+1))
        assert 0 <= term <= 1
        low += term / (1 << (k+1))
    divisor = 1-F(1, 1 << (s-1))
    return low/divisor, (low+F(1, 1 << depth))/divisor


def run_constant():
    (a, b), (c, d), (e, f) = [zeta(s) for s in (2, 3, 6)]
    # Y = inverse of the common product at the first slot, without 2, 3.
    y_lo, y_hi = F(4, 7)*a*c/f, F(4, 7)*b*d/e
    k, z = 100, 200
    primes = [p for p in range(5, z+1)
              if all(p % j for j in range(2, isqrt(p)+1))]
    moment = prod(1+(F(p, p-1)**k-1)/p for p in primes)
    # Beyond z the log of the moment product is < 1, so a factor 3 suffices.
    assert F(k, z)*F(z, z-1)**(k+1) < 1
    excess = 3*moment/4**(k-1)
    assert excess < F(1, 10**34)
    lo, hi = 2*(y_lo-excess), 2*y_hi
    return F(66, 25)/((1-rho)*hi), F(66, 25)/((1-rho)*lo)


def check_cover(prices, signs):
    n = len(prices)
    delta = [a*b for a, b in zip(signs, signs[1:])]+[0]
    d = list(prices)
    for i in reversed(range(n-1)):
        if delta[i] == 1:
            d[i] = min(d[i], d[i+1]/rho)
    alpha = [d[0]]+[d[i]-rho*delta[i-1]*d[i-1] for i in range(1, n)]
    assert min(alpha) >= 0
    for j in range(n):
        coeff = sum(rho**(j-i)*signs[i]*alpha[i] for i in range(j+1))
        assert abs(coeff) <= prices[j]
    x = [F(0)]*n
    for i in range(n):
        stop = next((k for k in range(i, n) if signs[i] != signs[k]), n)
        j = min(range(i, stop), key=lambda j: prices[j]*rho**(i-j))
        x[j] += signs[i]*(1-rho*delta[i])*rho**(i-j)
    assert all(signs[i]*sum(rho**(j-i)*x[j] for j in range(i, n)) >= 1
               for i in range(n))
    assert sum(abs(x[j])*prices[j] for j in range(n)) == sum(alpha)
    return sum(alpha)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    for prices in product([2, 3, 8192, 2**26, 2**40], repeat=5):
        costs = {word: check_cover(prices, word)
                 for word in product([1, -1], repeat=5)}
        assert min(costs.values()) == costs[(1,)*5]
        assert max(costs.values()) == costs[(1, -1, 1, -1, 1)]
    print("100000 signed primal and dual optima agree")
    lo, hi = run_constant()
    digits = 24
    scale = 10**digits
    a, b = int(lo*scale), int(hi*scale)+1
    assert b == a+1

    def fmt(n):
        return f"{n//scale}.{n%scale:0{digits}d}"

    print(fmt(a), "< C <", fmt(b))
