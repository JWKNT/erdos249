"""Verify the two-bit decomposition and tail signs using prime trial division."""
from collections import Counter
from functools import lru_cache
from math import isqrt
from pathlib import Path
import sys

primes = []
for i in range(2, isqrt(2**26+128)+1):
    if all(i % p for p in primes if p*p <= i):
        primes.append(i)


@lru_cache(None)
def phi(n):
    result = n
    for p in primes:
        if p*p > n:
            break
        if n % p == 0:
            result -= result//p
            while n % p == 0:
                n //= p
    return result-result//n if n > 1 else result


def prefix(n, bits):
    return sum((phi(n-i)//2) << i for i in range(bits)) % (1 << bits)


def v2(n):
    assert n != 0
    return (n & -n).bit_length()-1


def check(row, count, lifts, table):
    j, D, p, m, n, v, y, z, K = row
    assert 19 <= j <= 24 and j-4 <= D <= j+2 and 1 <= m <= 10
    centers = (n,v,y,z)
    assert len(set(centers)) == 4
    assert (2 << j)+32 <= min(centers) < max(centers) <= (4 << j)
    assert p > D+2 and phi(p) == p-1
    assert all(phi(a-1) == a-2 for a in centers)
    assert K+4 <= min(centers)-1-K and max(centers)-1-K <= 2*K+2
    d = D+1+m
    B = 1 << d
    labels, late, blocks, tails = [], [], [], []
    for a,b in ((n,v), (y,z)):
        assert phi(a) == phi(b) and v2(a-b) == m
        assert (a+D+1) % p == (b+D+2) % p == 0
        u,w = a-1-K, b-1-K
        assert u % 4 == 3 and phi(u) == u-1 and phi(w) % 4 == 0
        labels.append((prefix(a-1,m),prefix(b-1,m)))
        assert v2(labels[-1][0]-labels[-1][1]) == m-1
        late.append(prefix(a+D,64)-prefix(b+D,64))

        def delta(i):
            return (phi(a+i)-phi(b+i))//2

        blocks.append(sum(delta(i) << (D-i) for i in range(D+1)))
        # Both the later difference and its error multiplied by 2**49.
        H = sum(delta(D+i) << (49-i) for i in range(1,49))
        tails.append((H,max(a,b)+D+50))

    assert labels[0] == labels[1]
    assert late[0] % B == late[1] % B and blocks[0] % B == blocks[1] % B
    bits = v2(late[0]-late[1])+1-d
    assert 1 <= bits <= 64-d
    lifts[bits] += 1
    clean = all(prefix(a-2,m) == 0 for a in centers)
    if clean:
        gap_bit = ((n-v-y+z) >> (m+1)) & 1
        block_bit = ((blocks[0]-blocks[1]) >> d) & 1
        assert (gap_bit ^ block_bit) == (bits == 1)
        table[gap_bit, block_bit] += 1
    (a,e),(b,f) = tails
    assert abs(a-b) > e+f
    assert abs(a) > e and abs(b) > f
    small = max(abs(a)+e,abs(b)+f) < (B << 48)
    opposite = a*b < 0
    r = (late[0]+B//2)%B-B//2
    count['rows'] += 1
    count['clean'] += clean
    count['opposite'] += opposite
    count['in half range'] += small
    count['opposite in half range'] += opposite and small
    count['opposite in half range and split immediately'] += opposite and small and bits == 1
    count['opposite in half range and r in gross range'] += (
        opposite and small and 2*abs(r) <= min(centers))
    full = B > max(centers)+D+2
    count['modulus exceeds full difference range'] += full
    count['full and split immediately'] += full and bits == 1
    count['full and opposite'] += full and opposite
    count['m at least two'] += m >= 2
    count['m at least two and split immediately'] += m >= 2 and bits == 1
    count['full and m at least two'] += full and m >= 2
    count['clean and opposite in half range'] += clean and opposite and small


def main(path):
    rows = [tuple(map(int, line.split())) for line in path.read_text().splitlines()[1:]]
    assert rows and len(rows) == len(set(rows))
    count, lifts, table = Counter(), Counter(), Counter()
    for row in rows:
        check(row, count, lifts, table)
    for key, value in count.items():
        print(key, value)
    print('additional bits through split', sorted(lifts.items()))
    print('gap bit and block bit', sorted(table.items()))


if __name__ == '__main__':
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name('lift_scan.tsv'))
