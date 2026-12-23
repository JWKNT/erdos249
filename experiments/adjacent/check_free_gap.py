"""Verify free_gap.tsv by trial division, direct sums and a small full search."""
from collections import namedtuple
from csv import reader
from pathlib import Path
from check_close_one import phi, tail96, scaled

Row = namedtuple("Row", "j max_gap m_cap count max_m e gap m delta32 rival32 rival_m K prime")


def label(n, m):
    return sum((phi(n-v)//2) << v for v in range(m)) % (1 << m)


def check(r):
    x, f = 1 << r.j, r.e-r.gap
    assert 24*x <= 10*f < 10*r.e <= 27*x and 1 <= r.gap <= r.max_gap
    assert 1 <= r.m <= r.max_m <= r.m_cap and 1 <= r.rival_m <= r.max_m
    assert (label(r.e, r.m)-label(f, r.m)) % (1 << r.m) == 1 << (r.m-1)
    assert x <= r.K <= 21*x//20
    y, z = r.e-r.K, f-r.K
    assert r.K+3 <= z < y <= 2*r.K+2 and r.prime in (y, z)
    assert r.prime % 4 == 3 and phi(r.prime) == r.prime-1
    assert phi(y+z-r.prime) % 4 == 0
    u, v = tail96(r.e), tail96(f)
    assert abs(scaled(u)-scaled(v)) == r.delta32
    assert (r.delta32+2) << r.rival_m < (r.rival32-2) << r.m
    if r.m_cap == 64:
        n = 27*x//10 - (12*x+4)//5 + 1
        assert r.count == r.max_gap*n - r.max_gap*(r.max_gap+1)//2


def exhaust(j, tests):
    x = 1 << j
    first, stop = (12*x+4)//5, 27*x//10+1
    labels = [label(i, 64) for i in range(first, stop)]
    tails = [tail96(i) for i in range(first, stop)]
    best, counts = {}, {}
    for g in range(1, j*j+1):
        for i in range(len(tails)-g):
            z = (labels[i+g]-labels[i]) % (1 << 64)
            assert z
            m = (z & -z).bit_length()
            key = (g, m)
            counts[key] = counts.get(key, 0) + 1
            item = abs(tails[i+g]-tails[i]) << (64-m), first+i+g, g, m
            if key not in best or item < best[key]:
                best[key] = item
    for r in tests:
        keys = [(g, m) for g, m in best if g <= r.max_gap and m <= r.m_cap]
        assert sum(counts[k] for k in keys) == r.count
        assert max(m for g, m in keys) == r.max_m
        assert min(best[k] for k in keys)[1:] == (r.e, r.gap, r.m)


if __name__ == "__main__":
    with Path(__file__).with_name("free_gap.tsv").open() as f:
        table = reader(f, delimiter="\t")
        assert tuple(next(table)) == Row._fields
        rows = [Row(*map(int, line)) for line in table]
    assert [(r.j, r.max_gap, r.m_cap) for r in rows] == [
        (j, g, m) for j in range(11, 26) for g in (1, j, j*j) for m in (1, j, 64)]
    for r in rows:
        check(r)
    print("Verified 135 witnesses, parities, tail intervals and reported rival margins.")
    for j in range(11, 16):
        exhaust(j, [r for r in rows if r.j == j])
    print("Independent minima and counts agree through X=2^15.")
