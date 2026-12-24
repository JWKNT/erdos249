"""Two finite level recoveries and one-sided measurements in chen-exterior-drop.md.

The measurement is separate from the verification of the prefix and steps.
All bounds below use integer arithmetic. Run from the repository root with
python3 -B experiments/adjacent/returns/exterior_drop.py
"""
from vertical import a, level, prefix


def measure(n, N, t, Q):
    D = (128*Q*N-1).bit_length()-t
    assert D > 0 and t+D < n
    raw = 0
    for j in range(D):
        x, y = 9*N+t+1+j, 8*N+t+1+j
        assert x % n and y % n
        raw += Q*(a(x)-a(y)) << (D-1-j)
    unit = 1 << (D+t)
    remainder = Q*(9*N+t+D+2)
    assert 12*remainder < unit
    dist = min(raw % unit, (-raw) % unit)
    assert 8*dist > unit
    return D, 10**6*dist//unit, (10**6*remainder+unit-1)//unit


def check(n, w, d, t, u, expected):
    assert w > n and w % 4 == 3 and 2*a(w) == w-1
    N, Q = 6*n*w, 1
    print("n", n, "gap", N, "D, distance floor, error ceiling (millionths)",
          measure(n, N, t, Q))

    # Independent verification, including the coefficients left out of measure().
    lam = (1+int(n % 2 == 0))*(2+int(n % 3 == 0))*(w-1)
    x, y = 9*N, 8*N
    K = x-1-u
    assert K+t+4 <= u-N < u <= 2*K+2 and K >= 64
    assert (a(u)-a(u-N)) % 2 and 2*a(u) == u-1 and u % 4 == 3
    assert u-N+1+K == y
    A = a(x)-a(y)
    assert A == a(N) == lam*a(n)
    levels = [level(prefix(x+i, y+i)) for i in range(t+2)]
    assert levels == expected
    assert levels[0] > levels[1] == level(A)
    assert levels[1:] == list(range(levels[1], levels[1]+t+1))
    assert levels[0]+2 in levels
    assert prefix(x, y) % (1 << d) == 0
    for i in range(1, t+1):
        assert (a(x+i)-a(y+i)) % (1 << (d+i)) == 0
    assert (prefix(x+t+1, y+t+1)-(A << t)) % (1 << (d+t)) == 0
    print("positions", u, u-N, "depth", K, "levels", levels)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    check(69, 8291, 3, 4, 18535411, [4, 3, 4, 5, 6, 7])
    check(81, 6199, 2, 4, 16268671, [3, 2, 3, 4, 5, 6])
    check(57, 5167, 3, 3, 9542419, [4, 3, 4, 5, 6])
