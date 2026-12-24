"""Verify the four factorial choices and their joint hits with exact residues."""
import csv
import sys
from array import array
from collections import Counter, defaultdict


def residues(n, p, g, j, phi):
    length = g * ((j + 2*g + 5)//g)
    modulus = (2**length-1)//(2**g-1)
    x = 1 << j
    assert length % g == 0 and modulus >= 64*x
    block = 0
    for i in range(1, length+1):
        block = 2*block + phi[p-2+i] - phi[n-2+i]
    block %= modulus
    start = block
    for t in range(65):
        if t:
            block = (2*block - phi[p-2+t] + phi[n-2+t]
                     + phi[p-2+t+length] - phi[n-2+t+length]) % modulus
        yield 8*min(block, modulus-block) >= modulus
    assert start == sum((phi[p-2+i]-phi[n-2+i]) << (length-i)
                        for i in range(1, length+1)) % modulus


def scan(j, n, p, depth, phi, stats):
    assert 2**j <= n < p < 2**(j+1)
    u, v = n-2-depth, p-2-depth
    assert depth+6 <= u < v <= 2*depth+2
    assert phi[u] % 4 == 2 and phi[v] % 4 == 0
    assert phi[n-1] == phi[p-1] and phi[n+1] == phi[p+1] and phi[n] != phi[p]
    # Only the first-hit statistics are kept. At least 65 legal offsets
    # are required for each included test, regardless of its outcome.
    all_hits = [True]*65
    for g in (6,24,120,720):
        length = g * ((j + 2*g + 5)//g)
        if u < depth + length + 64 + 3:
            break
        hits = list(residues(n,p,g,j,phi))
        all_hits = [x and y for x,y in zip(all_hits,hits)]
        record(stats[j,g], hits)
    else:
        if any(all_hits) and all_hits.index(True) >= 30:
            print('Delayed joint hit', j,n,p,depth,all_hits.index(True),file=sys.stderr)
        record(stats[j,'joint'], all_hits)


def record(row, hits):
    row['eligible'] += 1
    row['left'] += hits[0]
    row['right'] += hits[2]
    row['either'] += hits[0] or hits[2]
    if any(hits):
        t = hits.index(True)
        row['first13'] += t <= 12
        row['first65'] += 1
        row['max_delay'] = max(t,row['max_delay'])


if __name__ == '__main__':
    phi = array('I')
    assert phi.itemsize == 4
    phi.fromfile(sys.stdin.buffer, (1 << 26) + 2*720 + 65)
    stats = defaultdict(Counter)
    with open(sys.argv[1]) as f:
        for row in csv.DictReader(f, delimiter='\t'):
            j,n,p,depth = map(int,row.values())
            if depth:
                scan(j,n,p,depth,phi,stats)
    fields = 'eligible left right either first13 first65 max_delay'.split()
    print('j','g',*fields,sep='\t')
    for j in range(10,26):
        for g in (6,24,120,720,'joint'):
            print(j,g,*(stats[j,g][field] for field in fields),sep='\t')
    for g in (6,24,120,720,'joint'):
        rows = [stats[j,g] for j in range(10,26)]
        print(g, *(sum(r[f] for r in rows) for f in fields[:-1]),
              max(r['max_delay'] for r in rows),file=sys.stderr)
