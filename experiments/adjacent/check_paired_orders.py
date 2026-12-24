"""Two neighboring orders on one block. Usage in paired_orders.md."""
from array import array
from collections import Counter, defaultdict
from csv import DictReader
import sys


def first(values):
    return next(i for i, value in enumerate(values) if value)


def scan(j, n, p, depth, phi, row):
    assert (1 << j) <= n < p < (2 << j)
    e, f = n-2, p-2
    u, v = e-depth, f-depth
    assert depth+6 <= u < v <= 2*depth+2
    assert phi[u] % 4 == 2 and phi[v] % 4 == 0
    assert phi[n-1] == phi[p-1] and phi[n+1] == phi[p+1] and phi[n] != phi[p]
    g = 6
    length = 4*g*((j+8*g+9)//(4*g))
    moduli = [(2**length-1)//(2**k-1) for k in (g,2*g,4*g)]
    assert min(moduli) >= 1024*(1 << j)
    assert all(moduli[0] % m == 0 for m in moduli)
    row['legal'] += 1
    stop = 32+2*g+2
    if u < depth+length+stop+3:
        return
    row['tested'] += 1
    diff = [phi[f+i]-phi[e+i] for i in range(1, length+stop+1)]
    block = sum(diff[i] << (length-i-1) for i in range(length))
    hits = []
    for t in range(stop+1):
        if t:
            block = 2*block - (diff[t-1] << length) + diff[t+length-1]
        if t in (2, stop):
            assert block == sum(diff[t+i] << (length-i-1) for i in range(length))
        hits.append(tuple(8*min(block % m, (-block) % m) >= m for m in moduli))
    middle = [b for a,b,c in hits]
    joint = [b and (a or c) for a,b,c in hits]
    for t in range(33):
        if middle[t]:
            row['triggers'] += 1
            assert any(joint[t+i+k] for i in range(3) for k in (0,1,g,2*g))
            if not joint[t]:
                row['alone'] += 1
    row['start'] += joint[0]
    row['either'] += joint[0] or joint[2]
    row['first13'] += any(joint[:13])
    row['all3'] += any(a and b and c for a,b,c in hits)
    if any(joint):
        row['passed'] += 1
        delay = first(joint)
        if delay > row['max_delay']:
            row['max_delay'] = delay
            row['n'], row['p'], row['depth'] = n,p,depth


if __name__ == '__main__':
    phi = array('I')
    assert phi.itemsize == 4
    phi.fromfile(sys.stdin.buffer, (1 << 26) + 2*720 + 65)
    stats = defaultdict(Counter)
    with open(sys.argv[1]) as stream:
        for r in DictReader(stream, delimiter='\t'):
            j,n,p,depth = map(int,r.values())
            if depth:
                scan(j,n,p,depth,phi,stats[j])
    fields = 'legal tested start either first13 passed all3 triggers alone'.split()
    detail = fields + 'max_delay n p depth'.split()
    print('j',*detail,sep='\t')
    for j in sorted(stats):
        print(j,*(stats[j][f] for f in detail),sep='\t')
    print({f:sum(row[f] for row in stats.values()) for f in fields},file=sys.stderr)
