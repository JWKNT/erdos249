"""Exact finite certificates for five-weights.md. Run with python3 -B."""
from itertools import combinations
from math import isqrt

from mobius_digit import a, check_partner, code, inputs, totients
from mobius_square import mobius

WEIGHTS = (-8, -2, 1, 2, 3)


def dist(x, d):
    return min(x % d, (-x) % d)


def upper(weights):
    # Cell centers are (2*i+1, 2*j+1) / (2*D).
    D = 512
    good = set()
    for j in range(D):
        y = 2*j+1
        if 7*(dist(y, 2*D)-1) > 4*D or 7*(dist(8*y, 2*D)-8) > 4*D:
            continue
        for i in range(D):
            x = 2*i+1
            if all(128*(dist(w*x+y, 2*D)-abs(w)-1) <= 81*D
                   for w in weights):
                good.add((i, j))
    cells = good
    for step in range(3):
        bound = max(dist(2*(2*i+1), 2*D)+2 for i, j in cells)
        print(f"{step+1} readings: {len(cells)} cells, ||2t|| <= {bound}/{2*D}")
        if step == 2:
            assert 9*bound < 2*D
        else:
            # The closed image is the union of 8 by 8 closed cells.
            # Use the floor convention on the circle to resolve shared edges.
            parents = {(i//8, j//8) for i, j in cells}
            cells = {(i, j) for i, j in good if (i % (D//8), j % (D//8)) in parents}


def lower():
    # The same verified gap as the first scan. The totient phase is free.
    X, g = 1 << 16, 120
    times = (55708, 55723, 55717, 55719, 55746, 55726, 55713)
    mu, _ = mobius(max(times)+g+1)
    remaining = set(combinations(range(16), 4))
    for n in times:
        assert (85*X+99)//100 <= n < 88*X//100
        k, h = (mu[m]-mu[m+g] for m in (n, n+1))
        print(f"n={n}, correction digits {k}, {h}")
        for i in range(1, 16):
            if i == 8:
                continue
            assert 9*dist(2*i, 16) > 16
            allowed = [w for w in range(16)
                       if all(dist((4*i*w+8*k+h)*r, 64) <= 16 for r in (1, 8))]
            remaining.difference_update(combinations(allowed, 4))
    assert not remaining
    print("All 1820 four-element subsets covered with actual Möbius digits.")


def scan(exponent, i, j, K):
    X = 1 << exponent
    g, rem = divmod(i-j, 3)
    assert rem == 0 and 0 < 40*g <= X
    (levels,) = check_partner(X, K, i, [j], 2*a(i)+a(i+1))
    side = isqrt(3*X)+1
    start = (85*X+99)//100
    stop = start+127
    assert stop <= 88*X//100
    mu, c = inputs(side)
    phi = totients(side)
    width = exponent+11
    unit = 1 << width
    assert 32*(8*(3*(stop+g)+width+2)+2) < unit
    windows = []
    for u in (start, start+g):
        block = []
        for m in range(3*u-2, 3*(u+127)+width+1):
            val = code(m, side, mu, phi)
            block.append((val, code(m, side, mu, c)-val))
        windows.append(block)
    counts = [0]*len(WEIGHTS)
    hits = 0
    for n in range(start, stop+1):
        depth = K+3*n+2-j
        assert depth+3 <= j-1-K < i-1-K <= 2*depth+2
        b = t = 0
        pos = 3*(n-start)
        for m in range(pos, pos+width+3):
            b = 2*b+windows[1][m][0]-windows[0][m][0]
            t = 2*t+windows[1][m][1]-windows[0][m][1]
        masks = [((w*b+t+unit//2)//unit) % 8 in (3, 4, 5) for w in WEIGHTS]
        hits += any(masks)
        counts = [c+h for c, h in zip(counts, masks)]
    assert hits >= counts[2] > 0
    print(f"2^{exponent} g={g} levels={levels} {counts} any={hits}/128")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check the assertions.")
    upper(WEIGHTS)
    lower()
    scan(16, 168767, 168407, 65583)
    scan(17, 323176, 315916, 131089)
    scan(18, 675372, 656748, 262164)
    scan(19, 1309013, 1296593, 524289)
    scan(20, 2629796, 2617736, 1048581)
    scan(21, 5241251, 5225243, 2097156)
    scan(22, 10826222, 10822538, 4194314)
