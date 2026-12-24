"""Check two-position residues in short forward blocks on the double-fiber scan."""
import csv
import sys
from collections import Counter, defaultdict
from math import factorial, isqrt

from check_double_fiber import phi


def order_parameter(j):
    # floor(sqrt(log2(j))) using only integers.
    return factorial(max(3, isqrt(j.bit_length() - 1)))


def parameters(j):
    g = order_parameter(j)
    length = g * ((j + 2*g + 5)//g)
    modulus = (2**length - 1)//(2**g - 1)
    assert length % g == 0 and modulus >= 64 * (1 << j)
    return g, length, modulus


def scan(j, n, p, depth, stats):
    g, length, modulus = parameters(j)
    u, v = n-2-depth, p-2-depth
    assert depth+6 <= u < v <= 2*depth+2
    assert phi(u) % 4 == 2 and phi(v) % 4 == 0
    assert phi(n-1) == phi(p-1) and phi(n+1) == phi(p+1) and phi(n) != phi(p)
    stats['legal'] += 1
    # Test offsets 0,...,12 from the original starting depth.
    if u < depth + length + 12 + 3:
        return
    stats['tested'] += 1
    diff = [phi(p-2+i)-phi(n-2+i) for i in range(1, length+13)]
    block = 0
    for v0 in diff[:length]:
        block = (2*block + v0) % modulus
    hits = []
    for t in range(13):
        if t:
            # 2^length is 1 modulo modulus.
            block = (2*block - diff[t-1] + diff[t+length-1]) % modulus
        if t in (0, 2, 12):
            direct = sum(diff[t+i] << (length-i-1) for i in range(length))
            assert direct % modulus == block
        hits.append(8*min(block, modulus-block) >= modulus)
    stats['left'] += hits[0]
    stats['right'] += hits[2]
    stats['both'] += hits[0] and hits[2]
    stats['either'] += hits[0] or hits[2]
    stats['first4'] += any(hits[:4])
    stats['first13'] += any(hits)
    stats['misses'] += not any(hits)
    if not any(hits):
        assert stats['misses'] == 1  # one saved example per affected row
        stats.update(dict(n=n, p=p, K=depth))
        for t in range(13, 65):
            assert u >= depth + length + t + 3
            direct = 0
            for i in range(1, length+1):
                direct = (2*direct + phi(p-2+t+i) - phi(n-2+t+i)) % modulus
            if 8*min(direct, modulus-direct) >= modulus:
                stats['delay'] = t
                stats['residue'] = direct
                break
        else:
            raise ValueError("No hit through offset 64")


if __name__ == '__main__':
    per_scale = defaultdict(Counter)
    for row in csv.DictReader(sys.stdin, delimiter='\t'):
        j, n, p, depth = map(int, row.values())
        assert 2**j <= n < p < 2**(j+1)
        if depth:
            scan(j, n, p, depth, per_scale[j])
    fields = 'legal tested left right both either first4 first13 misses n p K delay residue'.split()
    print('j', 'g', 'L', 'M', *fields, sep='\t')
    total = Counter()
    for j, stats in sorted(per_scale.items()):
        print(j, *parameters(j), *(stats[f] for f in fields), sep='\t')
        total.update({k:stats[k] for k in fields[:9]})
    print(dict(total), file=sys.stderr)
