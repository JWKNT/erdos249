"""All depths at once via exact bit masks. See cluster_depths.md."""
from array import array
from collections import defaultdict
import sys


def first_bit(phi, n):
    prefix = sum((phi[n-i]//2) << (i-1) for i in range(1, 7)) % 64
    return (prefix & -prefix).bit_length() or 7


def outside(phi, n, d, m, j):
    # Complement of (7) in local-equal-clusters.md.
    terms = j+5-m
    v = sum(((phi[n+i]-phi[n+i+d])//2) << (terms-1-i)
            for i in range(terms))
    mod = 1 << (m+terms)
    return abs(v % mod - mod//2)*16 >= mod


def from_family(phi, n, d):
    if d not in (84, 120):
        return False
    b, q = (14, 7) if d == 84 else (5, 25)
    t, remainder = divmod(n+d, b*q)
    if remainder:
        return False
    t -= 1
    p = q*t+1
    assert n == b*p
    return phi[p] == p-1 and phi[t+1] == t


def both(masks):
    answer = 0
    for left, right in masks.values():
        answer |= left & right
    return answer


def residue_mask(x, size, modulus, residue):
    start = (residue-x) % modulus
    count = (size+modulus-1-start)//modulus
    return ((1 << (modulus*count))-1)//((1 << modulus)-1) << start


def scan(phi, j):
    x = 1 << j
    y = 5*x//2
    end = y + (1 << (9*j//10))
    last = 103*x//100
    size = last-x+1
    top = end-1-x
    bottom = y-1-last
    assert last+4 <= bottom <= top <= 2*x+2
    # Bit r encodes u=top-r. A slice starting at end-n encodes
    # u=n-1-K, with bit zero corresponding to K=x.
    prime = bytearray((top-bottom)//8+1)
    even = bytearray(len(prime))
    for u in range(bottom, top+1):
        k, b = divmod(top-u, 8)
        if u % 4 == 3 and phi[u] == u-1:
            prime[k] |= 1 << b
        if phi[u] % 4 == 0:
            even[k] |= 1 << b
    full = (1 << size)-1

    def mask(data, n):
        k, b = divmod(end-n, 8)
        value = int.from_bytes(data[k:k+((size+b+7)//8)], 'little')
        return (value >> b) & full

    matched = defaultdict(lambda: [0, 0])
    hit = defaultdict(lambda: [0, 0])
    starts = defaultdict(list)
    family = defaultdict(lambda: [0, 0])
    # Track the modulo-12 obstruction independently of primality.
    residue_count = defaultdict(int)
    pairs = ordered = outside_count = 0
    for d in (12, 24, 84, 120):
        for n in range(y, end-d+1):
            if phi[n] != phi[n+d]:
                continue
            pairs += 1
            m = first_bit(phi, n)
            h = first_bit(phi, n+d)
            if not 3 <= m < h <= 6:
                continue
            key = (d, m, h)
            ordered += 1
            for residue in range(n % 4, 12, 4):
                if (n-1-residue) % 3:
                    residue_count[key, residue] += 1
            left = mask(prime, n) & mask(even, n+d)
            right = mask(prime, n+d) & mask(even, n)
            assert left & right == 0
            matched[key][0] |= left
            matched[key][1] |= right
            if from_family(phi, n, d):
                family[key][0] |= left
                family[key][1] |= right
            if outside(phi, n, d, m, j):
                outside_count += 1
                hit[key][0] |= left
                hit[key][1] |= right
                starts[key].append(n)
        if d == 24:
            base = both(matched)
            base_hit = both(hit)
            base_ordered = ordered
            base_mod = [a for a in range(12) if any(
                residue_count[key, a] >= 2 for key in matched)]
            assert all(a in base_mod or not (base & residue_mask(x, size, 12, a))
                       for a in range(12))
    good = both(matched)
    direct = both(hit)
    assert direct & ~good == 0
    blocked = full
    for a in base_mod:
        blocked &= ~residue_mask(x, size, 12, a)
    recovered = blocked & good
    family_recovered = blocked & both(family)
    assert not family_recovered & ~recovered
    example = (0,)*6
    sample = direct & blocked or direct
    if sample:
        K = x + (sample & -sample).bit_length()-1
        for (d, m, h), ns in sorted(starts.items()):
            # Check one witness independently without the packed masks.
            l = r = 0
            for n in ns:
                u = n-1-K
                v = u+d
                if u % 4 == 3 and phi[u] == u-1 and phi[v] % 4 == 0:
                    l = n
                if v % 4 == 3 and phi[v] == v-1 and phi[u] % 4 == 0:
                    r = n
            if l and r:
                assert len({l, l+d, r, r+d}) == 4
                example = K, d, m, h, l, r
                break
        assert example[0] == K
    by_class = []
    for a in range(4):
        bits = residue_mask(x, size, 4, a)
        by_class.append((base & bits).bit_count())
    assert sum(by_class) == base.bit_count()
    return (size, base_ordered, base.bit_count(), base_hit.bit_count(),
            *by_class, ','.join(map(str, base_mod)), pairs, ordered,
            outside_count, good.bit_count(), direct.bit_count(),
            blocked.bit_count(), recovered.bit_count(), family_recovered.bit_count(),
            *example)


if __name__ == '__main__':
    phi = array('I')
    assert phi.itemsize == 4
    phi.fromfile(sys.stdin.buffer, (1 << 26) + 2*720 + 65)
    fields = ('j depths base_ordered base_both base_outside '
              'mod0 mod1 mod2 mod3 possible_mod12 equal ordered outside '
              'both both_outside blocked recovered family K d m h left_n right_n').split()
    print(*fields, sep='\t')
    for j in range(16, 25):
        print(j, *scan(phi, j), sep='\t', flush=True)
