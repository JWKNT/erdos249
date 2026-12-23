"""Check sufficient conditions for reproducing every reported minimum."""
import csv
from fractions import Fraction as Q
from math import prod, gcd
from pathlib import Path

primes = (3, 5, 7, 11, 13)
cases = {
    1: ((1, 1, 1, 1, 1), 772, 758),
    2: ((2, 1, 1, 1, 1), 647, 626),
    3: ((1, 1, 2, 1, 1), 770, 755),
    4: ((2, 2, 1, 1, 1), 626, 614),
    5: ((1, 1, 1, 1, 1), 772, 768),
}
seen = set()
rows = 0
with Path(__file__).with_name("scan.tsv").open() as f:
    for row in csv.DictReader(f, delimiter="\t"):
        t, m, A, B = (int(row[k]) for k in ("t", "m", "A", "B"))
        if not t:
            continue
        residues, lower, upper = cases[m]
        assert all(b not in (0, (1 << m) % r)
                   for b, r in zip(residues, primes))
        U = sum(Q(1, 2**(j + int(j % 2 == 0))) *
                prod(Q(r-1, r) for b, r in zip(residues, primes)
                     if (b+j) % r == 0) for j in range(1, 13))
        assert A % 2 == gcd(A, B) == 1 and 0 < A < B < 2*A
        assert Q(B, 4*A-2*B) < Q(upper, 1000) < Q(lower, 1000) < U
        seen.add((t, m, A, B))
        rows += 1
assert rows == 62 and len(seen) == 39
print(f'All {rows} winning rows ({len(seen)} distinct examples) pass.')
