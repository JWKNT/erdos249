"""Two unit signs, odd current pairing and seven successive divisions by 3.

Run python3 -B experiments/adjacent/returns/vertical.py from the repo root.
The two pairs illustrate the algebra. They were selected by searching for
collisions of 2*a(n)+a(n+1) with the stated divisibility and visible drops.
"""
from partners import a, check_pair, level


def prefix(x, y):
    return sum((a(x-j)-a(y-j)) << (j-1) for j in range(1, 65)) % (1 << 64)


def rounding(x, y):
    # Bound both scaled remainders between 0 and (x+113)/2.
    unit = 1 << 112
    raw = sum((a(x+j)-a(y+j)) << (111-j) for j in range(112))
    integer = (raw + unit//2)//unit
    upper = abs(raw-integer*unit)+(x+114)//2
    assert 2*upper < unit
    return integer, upper


def check(n, v, exponent, height, expected, precision=None):
    g, u = n-v, 3**exponent
    b, rem = divmod(n+1, 3**height)
    c, rem2 = divmod(v+1, 3**height)
    assert rem == rem2 == 0 and b % 3 == c % 3 != 0
    top = check_pair(n, v)
    r = top[1]
    bottom = a(b)-a(c)
    assert bottom and a(n)-a(v) == -(3**(height-1))*bottom
    assert len(expected) == height+1
    print("top", n, v, "positions", u, u-g, "levels", top)
    for i in range(height+1):
        q = 3**(height-i)
        x, y = (n+1)//q, (v+1)//q
        z, w = u//q, (u-g)//q
        k = x-1-z
        assert x-y == z-w and w+k+1 == y
        assert z*q == u and w*q == u-g
        assert a(z) % 2 == 1 and a(w) % 2 == 0
        assert a(x)-a(y) == (bottom if not i else 2*3**(i-1)*bottom)
        if i == height:
            x, y, k = n, v, k-1
        # Verify the actual truncated labels from the last 64 positions.
        assert 64 <= k and k+5 <= w < z <= 2*k+2
        d = a(x)-a(y)
        m, low = level(prefix(x, y)), level(prefix(x+1, y+1))
        assert m == expected[i] and low == level(d) < m
        assert low == r + int(0 < i < height)
        if i == height:
            assert (m, low, level(prefix(x+2, y+2))) == top
        integer, error = rounding(x, y)
        if precision:
            assert integer != 0 and integer % 2 == 0
            assert error * precision < 1 << 112
            t = level(integer)-1
            assert t < m-1 and k-t >= 64 and z <= 2*(k-t)+2
            assert prefix(x-t, y-t) % 2 == 0
            odd, bound = rounding(x-t, y-t)
            assert odd % 2 and bound * (precision << t) < 1 << 112
            print("  back", t, "odd", odd, "error < 1/", (1 << 112)//bound)
        print("*" if i == height else i, x, y, "K", k, "levels", m, low,
              "increment", d, "nearest", integer, "error < 1/", (1 << 112)//error)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    check(213044417, 212755733, 17, 7, [7, 4, 6, 4, 4, 4, 4, 10])
    check(77962913, 72527543, 16, 2, [4, 5, 6], precision=19)
