"""One four-link cycle and both of its divisions by 3.

Run python3 -B experiments/adjacent/returns/vertical_cycle.py.
Each cycle integer is checked in two ways modulo 2^64.
"""
from vertical import a, check_pair, level, prefix, rounding

X = 402653184
# The two early links followed by the two late links, oriented as
# p -> v -> p' -> u -> p. Each displayed pair is in descending order.
pairs = ((949576409, 947269097), (946301363, 945952091),
         (1107570797, 1106996993), (1106837711, 1104305867))
signs = (1, -1, 1, -1)
upper = ((4, 2, 6), (4, 3, 6), (5, 2, 7), (6, 4, 8))
anchors = (65453659, 196360639, 589081663)
mod = 1 << 64


def cycle(i):
    q = 3**(2-i)
    centers = [((n+1)//q, (v+1)//q) for n, v in pairs]
    p = anchors[i]
    vertex = [p]
    for sign, (n, v) in zip(signs, centers):
        vertex.append(vertex[-1]+sign*(n-v))
    assert vertex.pop() == p and len(set(vertex)) == 4
    for h, z in enumerate(vertex):
        assert 146*X <= 100*z*q <= 148*X
        if h % 2 == 0:
            assert z % 4 == 3 and 2*a(z) == z-1
        else:
            assert a(z) % 2 == 0
    depth, jumps, rounded, levels = [], [], [], []
    for h, ((n, v), sign) in enumerate(zip(centers, signs)):
        z, w = vertex[h], vertex[(h+1) % 4]
        k = n-1-max(z, w)
        assert v == min(z, w)+k+1
        enter, after = level(prefix(n, v)), level(prefix(n+1, v+1))
        r = upper[h][1]
        if i == 2:
            assert (enter, after) == upper[h][1:]
        else:
            assert enter > after == r+i
        depth.append(k)
        levels.append((enter, after))
        jumps.append(sign*(a(n)-a(v)))
        j, err = rounding(n, v)
        # A truncation to ceil(2 log_2 X) terms rounds the same way.
        width = (X*X-1).bit_length()
        assert 2*(err + (n+width+1)*(1 << (112-width))) < 1 << 112
        rounded.append(sign*j)
    end = max(depth)
    assert min(depth) > 65 and end+5 <= min(vertex)
    assert max(vertex) <= 2*(min(depth)-1)+2
    assert min(depth[2:]) > max(depth[:2])
    direct = by_prefix = 0
    for h, (k, j, sign, (n, v)) in enumerate(zip(depth, rounded, signs, centers)):
        z, w = vertex[h], vertex[(h+1) % 4]
        power = pow(2, end-k, mod)
        by_prefix += power*(j+sign*prefix(n, v))
        direct += power*j
        for t in range(max(k, end-64), end):
            direct -= (a(w+t+1)-a(z+t+1)) << (end-1-t)
    assert (direct-by_prefix) % mod == 0
    print("row", i, "positions", vertex, "levels", levels,
          "depths", depth, "C mod 2^64", direct % mod)
    return vertex, jumps, direct % mod


def check():
    assert len({n for pair in pairs for n in pair}) == 8
    for pair, expected in zip(pairs, upper):
        n, v = pair
        assert check_pair(n, v) == expected
        assert (n+1) % 9 == (v+1) % 9 == 0
        assert (n+1)//9 % 3 == (v+1)//9 % 3 != 0
    prev, old, c = cycle(0)
    for i, factor in ((1, 2), (2, 3)):
        vertex, jumps, new = cycle(i)
        assert len({x-3*y for x, y in zip(vertex, prev)}) == 1
        assert jumps == [factor*x for x in old]
        discrepancy = (new-factor*c) % mod
        assert discrepancy
        print("difference mod 2^64", discrepancy, "mod 256", discrepancy % 256)
        prev, old, c = vertex, jumps, new


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    check()
