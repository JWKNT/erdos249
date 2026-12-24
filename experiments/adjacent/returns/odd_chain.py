"""A four-link cycle with alternating half-totient parity and nonzero defect.

Run python3 -B experiments/adjacent/returns/odd_chain.py from the repo root.
The forward and backward computations of the low defect bits are independent.
"""
from gap_walk import X, a, tail, unit, check_pair

# Edge i goes from vertex i-1 to vertex i, including the closing edge i=0.
position = (12306431, 12267623, 12247919, 12272099)
centers = ((19452199, 19417867), (20448721, 20409913),
           (22000673, 21980969), (21515686, 21491506))
levels = ((13, 5, 15), (7, 3, 9), (8, 3, 10), (8, 4, 10))
rounded = (22252, -99464, 222720, 498)
depth = (7145767, 8142289, 9733049, 9243586)
back = (2, 3, 7, 1)
odd = (1204267, -637523, 102833, 335265)
precision = (220, 1054, 137488, 424)


def prefix(x, y, t):
    # Low 64 bits of P_{y+t} - P_{x+t}, represented by a signed sum.
    return sum((a(y+t-i)-a(x+t-i)) << i for i in range(64))


def check():
    top = max(depth)
    modulus = 1 << 64
    forward = backward = 0
    assert len(set(position)) == 4
    assert len({i for e in centers for i in e}) == 8
    assert all(146*X <= 100*u <= 148*X for u in position)
    for i, y in enumerate(position):
        x, k, j = position[i-1], depth[i], rounded[i]
        n, v = centers[i]
        assert (n, v) == (max(x, y)+k+1, min(x, y)+k+1)
        assert all(24*X <= 10*m <= 27*X for m in (n,v)) if i else (
            230*X <= 100*v < 100*n <= 232*X)
        assert check_pair(n, v) == levels[i]
        if i % 2 == 0:
            assert y % 4 == 3 and 2*a(y) == y-1
        assert (a(y)-a(x)) % 2 == 1
        assert top+7 <= min(x, y) and max(x, y) <= 2*(depth[0]-max(back))+2
        # Both omitted scaled positive tails lie between zero and 3X.
        raw = tail(y+k+1)-tail(x+k+1)
        assert j and j % 2 == 0 and (abs(raw-j*unit)+3*X)*55 < unit
        z = prefix(x, y, k)+j
        r = (z & -z).bit_length()-1
        assert r == back[i] and r < 64
        t = k-r
        shifted = tail(y+t+1)-tail(x+t+1)
        assert odd[i] % 2 == 1 and prefix(x, y, t) % 2 == 0
        assert (abs(shifted-odd[i]*unit)+3*X)*precision[i] < unit
        print(i, "gap", y-x, "levels", levels[i], "K", k, "J", j,
              "back", r, "odd", odd[i], "error below 1/", precision[i])

        # Formula (6), using only the last 64 intervening increments.
        power = pow(2, top-k, modulus)
        forward += power*j
        for t in range(max(k,top-64), top):
            forward -= (a(y+t+1)-a(x+t+1)) << (top-1-t)
        # Formula (7), using only prefixes at the strict depths.
        backward += power*z
    assert forward % modulus == backward % modulus
    assert forward % 256 == 128
    print("D mod 2^64", forward % modulus, "D mod 256", forward % 256)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
