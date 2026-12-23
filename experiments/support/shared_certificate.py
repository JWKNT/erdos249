"""Emit explicit witnesses with one prime anchor shared by all 32 precisions."""
from pathlib import Path
from math import isqrt

K = 65536
base = Path(__file__).parent
sieve = list(range(3*K+3))
for p in range(2, len(sieve)):
    if sieve[p] == p:
        for n in range(p, len(sieve), p):
            sieve[n] -= sieve[n]//p


def trial(n):
    value = n
    for p in range(2, isqrt(n)+1):
        if n % p == 0:
            value -= value//p
            while n % p == 0:
                n //= p
    if n > 1:
        value -= value//n
    return value//2


def W(n, m, a):
    return sum(a(n+K-i) << i for i in range(m))


def signed(n, labels):
    return labels[n] if n > 0 else -labels[-n]


indices = range(K+3, 2*K+3)
even = [i for i in indices if sieve[i] % 4 == 0]
prime = [i for i in indices if i % 4 == 3 and sieve[i] == i-1]
weights = {n: W(n, 32, lambda j: sieve[j]//2) for n in indices}
weights[0] = 0


def select(anchor, m):
    M = 1 << m
    target = (M//2 - weights[anchor]) % M
    seen = {0: 0}
    if target == 0:
        return (anchor, 0, 0)
    for n in even:
        for i in (n, -n):
            r = (target-signed(i, weights)) % M
            if r in seen:
                return (anchor, i, seen[r])
        for i in (n, -n):
            seen[signed(i, weights) % M] = i


for anchor in prime:
    rows = [select(anchor, m) for m in range(1, 33)]
    if all(rows):
        break
else:
    raise ValueError("No common prime")

with (base / "shared_certificate.tsv").open("w") as out:
    print("K", "m", "prime", "signed_even1", "signed_even2", "F0", sep="\t", file=out)
    for m, row in enumerate(rows, 1):
        terms = [n for n in row if n]
        assert len({abs(i) for i in terms}) == len(terms)
        assert terms[0] == anchor and 2*trial(anchor) == anchor-1
        assert all(abs(i) in indices for i in terms)
        assert all(trial(abs(i)) % 2 == 0 for i in terms[1:])
        F = sum((1 if i > 0 else -1)*trial(abs(i)) for i in terms)
        total = sum((1 if i > 0 else -1)*W(abs(i), m, trial) for i in terms)
        assert F % 2 and total % (1 << m) == 1 << (m-1)
        print(K, m, *row, F, sep="\t", file=out)
print("Verified 32 midpoints with positive prime", anchor)
