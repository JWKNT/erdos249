"""Check each saved pair and the reduced denominator on each leading pair."""
import csv
import math
from pathlib import Path
from unit_orders import totients


def read_rows(name):
    with Path(__file__).with_name(name).open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            yield tuple(map(int, row.values()))


def half(i):
    return totients(i, i)[0] // 2


def prime(i):
    return i > 1 and totients(i, i)[0] == i - 1


def window(i, m):
    phi = totients(i-m+1, i+128)
    label = sum((phi[m-1-t]//2) << t for t in range(m)) % (1 << m)
    tail = sum((phi[m-1+t]//2) << (128-t) for t in range(1, 129))
    return label, tail


def denominator(e, f):
    i, j = sorted([e, f])
    g = j-i
    # Form P_j - 2^g P_i one low bit at a time.
    data = bytearray((g+7)//8)
    carry = 0
    for t, val in enumerate(reversed(totients(i+1, j))):
        carry += val//2
        data[t//8] |= (carry & 1) << (t % 8)
        carry >>= 1
    numerator = int.from_bytes(data, "little") + (carry << g)
    modulus = (1 << g)-1
    return modulus//math.gcd(modulus, numerator)


saved = {}
for d, offset, k, e, f, m in read_rows("affine_witnesses.tsv"):
    saved.setdefault((d, offset, k), []).append((e, f, m))

print("d\toffset\tchecked\teligible_depths\tabs_lt_one\tmin_m\tmax_m\tgap\tQ_bits")
for d, offset, centers, edges, depths, k, count, levels, e0, f0, m0, score, repeated in read_rows("affine_matches.tsv"):
    x = 1 << d
    eligible = sum((1+offset-v) % 12 in (7, 11) for v in range(x, x+128))
    rows = saved.pop((d, offset, k), [])
    assert depths <= eligible and len(rows) == count <= edges
    assert len({v for e,f,m in rows for v in (e,f)}) == 2*count
    assert len({m for e,f,m in rows}) == levels
    if not count:
        assert not any((depths,k,e0,f0,m0,score))
        continue
    assert x <= k < x+128 and rows[0] == (e0,f0,m0)
    small = 0
    for e,f,m in rows:
        assert 1 <= m <= d and prime(e-k) and (e-k) % 4 == 3 and half(f-k) % 2 == 0
        for v in (e,f):
            p = v-offset
            assert 12*x < 5*p and p < 27*x//10 and k+3 <= v-k <= 2*k+2
            assert p % 12 == 1 and prime(p) and prime((p+1)//2)
            assert half(p) == 2*half(p+1)
        a,s = window(e,m)
        b,t = window(f,m)
        assert (a-b) % (1 << m) == 1 << (m-1)
        upper = abs(s-t)+max(e,f)+130
        assert upper <= min(math.isqrt(x) << 128, 1 << (128+m-4))
        small += upper < (1 << 128)
        if e == e0:
            assert upper*10**12 <= score << (128+m)
    q = denominator(e0, f0)
    gap = abs(e0-f0)
    assert q*q > 1 << gap
    mm = [m for _,_,m in rows]
    print(d,offset,count,eligible,small,min(mm),max(mm),gap,q.bit_length(),sep="\t",flush=True)
assert not saved
