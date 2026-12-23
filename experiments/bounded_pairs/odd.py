"""Check all candidate pairs for the odd fixed-gap construction."""
from itertools import combinations
from math import gcd

forms = [(0, 1)] + [(i, -1) for i in range(48)] + [(48, -(1 << 48) - 1)]
assert len(forms) == 50
for p in range(2, 51):
    assert all(gcd(p, b) == 1 for _, b in forms)

pairings, gaps = set(), set()
for (i, b), (j, d) in combinations(forms, 2):
    scale = 1 << (j - i)
    assert (2 << i) * scale == 2 << j
    g = 2 * abs(d - scale * b)
    diff = abs(d - 1 - scale * (b - 1))
    assert g > 0 and diff % 4 == 2
    gaps.add(g)
    pairings.add(diff // 2)

assert max(pairings) == (1 << 47) + 1
assert max(gaps) == 2 * ((1 << 49) + 1)
print("Maximum odd pairing", max(pairings))
print("Maximum column gap", max(gaps))
