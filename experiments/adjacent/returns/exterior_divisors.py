"""Check the fixed-sum proper divisor identity in chen-exterior-divisors.md.

Run python3 -B experiments/adjacent/returns/exterior_divisors.py at repo root.
The measured values are computed from proper divisors. The checks of the
original coefficients, omitted centers, prefix and positions are separate.
"""
from math import prod
from functools import lru_cache
from vertical import prefix, level


@lru_cache(None)
def factors(m):
    assert m >= 1
    result = []
    p = 2
    while p*p <= m:
        if m % p == 0:
            exponent = 0
            while m % p == 0:
                exponent += 1
                m //= p
            result.append((p, exponent))
        p = 3 if p == 2 else p+2
    if m > 1:
        result.append((m, 1))
    return result


def phi(m):
    return prod((p-1)*p**(k-1) for p, k in factors(m))


def proper_sum(z):
    divisors = [1]
    for p, k in factors(z):
        divisors += [a*p**i for a in divisors for i in range(1, k+1)]
    return sum(phi(a) for a in divisors if 1 < a < z)


def measure(w, t, F):
    # Keep the complete observation D_* with the small primes through 2.
    total, smooth = 0, []
    for j in range(t+1, F+1):
        for b, sign in [(9, 1), (8, -1)]:
            m = 6*b*w+j
            d = m & -m
            z = m//d
            assert z > 1
            smooth.append(d)
            total += sign * (phi(d)*proper_sum(z) << (F-j))
    return total, tuple(smooth)


def verify(w, U, h, t, F):
    N = 6*w
    x, y = 9*N, 8*N
    K = x-1-U
    assert K >= 64 and K+F+3 <= U-N < U <= 2*K+2
    assert phi(U) == U-1 and U % 4 == 3 and phi(U-N) % 4 == 0
    C = prefix(x, y)
    assert C % (1 << h) == 0 and level(C) <= 64
    levels = [level(C)]
    for i in range(t+1):
        A = (phi(x+i)-phi(y+i))//2
        if i == 0:
            assert A == phi(w)
        else:
            assert A % (1 << (h+i)) == 0
        C = 2*C+A
        levels.append(level(C))
    assert levels[0] > levels[1] and levels[1:] == list(
        range(level(phi(w)), level(phi(w))+t+1))
    assert (C-(phi(w) << t)) % (1 << (h+t)) == 0
    print(w, "levels", levels)
    return sum((phi(x+j)-phi(y+j)) << (F-j) for j in range(t+1, F+1))


def check(p, r, p1, r1, U):
    X, ell, h, t, F = 1 << 28, 5, 6, 1, 43
    B = ell*ell
    assert all(phi(a) == a-1 and a % 4 == 3 for a in (p, r, p1, r1))
    W = [p, B*r, p1, B*r1]
    assert all(X < a <= 118*X//100 for a in W)
    assert sum(W[:2]) == sum(W[2:]) and level(r-r1) == h
    data = [measure(w, t, F) for w in W]
    assert len({record for value, record in data}) == 1
    D = sum(sign*item[0] for sign, item in zip((1, 1, -1, -1), data))
    E = sum(sign*verify(w, U, h, t, F) for w, sign in zip(W, (1, 1, -1, -1)))
    assert D+E == 0
    assert phi(p)+phi(B*r)-phi(p1)-phi(B*r1) == -ell*(r-r1)
    unit = 1 << (F+1)
    residue = D % (unit << h)
    error = 2*sum(54*w+F+2 for w in W)
    assert 16*error < unit < 16*abs(residue-(unit << (h-1)))
    print("sum", p+B*r, "positive position", U, "residue", residue,
          "/", unit, "error ceiling (millionths)", (error*10**6+unit-1)//unit)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    check(291546707, 11038603, 295781107, 10869227, 8873433343)
    check(298220627, 11254283, 310391027, 10767467, 9311730971)
    check(296627519, 11378071, 300257119, 11232887, 9007713703)
