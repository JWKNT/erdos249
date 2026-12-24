"""Two-edge walk with net length 4 and exact half-integer tests."""
from functools import lru_cache
from partners import a, check_pair

X = 1 << 23
M = (28*X+9)//10
edges = ((21759906, 21735506), (20680680, 20656284))
gaps = [n-v for n, v in edges]
vertices = (M, M+gaps[0], M+gaps[0]-gaps[1])
J, F = 32, 12
D = 112
unit = 1 << D


@lru_cache(None)
def tail(x):
    assert 3 <= x < 4*X
    return sum(a(x+j) << (D-1-j) for j in range(D))


def midpoint_error(value):
    return abs(value % unit - unit//2)


def upper(error):
    return (error*10**9+unit-1)//unit


def check():
    assert vertices[-1] == M+4 and len(set(vertices)) == 3
    assert len({z for row in edges for z in row}) == 4
    # A prime at the common positive position and even partners.
    u = next(y for y in range((146*X+99)//100, 148*X//100)
             if y%4 == 3 and 2*a(y) == y-1
             and all(a(y-g)%2 == 0 for g in gaps))
    assert a(u)%2 == 1
    print("positive position", u, "vertices", vertices)
    # Each scaled omitted tail is between 0 and (x+D+1)/2 < 3X.
    bound = 3*X
    for i, (n,v) in enumerate(edges):
        K, g = n-1-u, n-v
        assert u-g == v-1-K and K+7 <= u-g < u <= 2*K+2
        levels = check_pair(n, v)
        assert 24*X <= 10*v < 10*n <= 27*X and levels[0] > 5
        raw = tail(n)-tail(v)
        rounding = (raw+unit//2)//unit
        assert rounding and rounding%2 == 0
        assert abs(raw-unit*rounding)+bound <= unit//8
        base = max(vertices[i:i+2])
        offset = base-n
        assert offset > 0 and v+offset == min(vertices[i:i+2])
        print("gap", g, "K", K, "levels", levels, "rounding", rounding)
        U = {}
        for s in range(J, 9*J+1):
            depth = K+offset+s
            assert depth+5 <= u-g < u <= 2*depth+2
            assert u+depth+1 == base+s
            U[s] = tail(base+s) - tail(base+s-g)
        err, s, p = min((midpoint_error(U[s+p]-U[s]),s,p)
                        for s in U for p in range(1,F+1) if s+p in U)
        assert (err+2*bound)*2*F < unit
        print("two depths", s, p, "error at most", upper(err+2*bound), "/10^9")
        err, s, h = min((midpoint_error(h*U[s]),s,h)
                        for s in U for h in range(1,1<<F,2))
        assert (err+h*bound)*(2<<F) < unit
        print("one depth", s, h, "error at most", upper(err+h*bound), "/10^9")
        err, s = min((midpoint_error(U[s]),s) for s in U)
        assert err+bound < unit//800
        assert s+1 in U and (a(base+s)-a(base+s-g)) % 2 == 0
        odd = (U[s+1]+unit//2)//unit
        assert odd%2 and abs(U[s+1]-unit*odd)+bound < unit//400
        assert (s+1, odd) == ((287,-782541),(75,-238099))[i]
        print("unit at one depth", s, "error at most", upper(err+bound), "/10^9")
        print("next shift",s+1,"odd integer",odd,"error at most",
              upper(abs(U[s+1]-unit*odd)+bound),"/10^9")
    for s in range(J,9*J+1):
        x, y, z = (tail(j+s) for j in vertices)
        assert (y-x) - (y-z) == z-x


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    check()
