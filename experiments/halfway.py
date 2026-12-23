"""Minimum ternary support through size three for the halfway residue.

Run from erdos249 with python3 -B experiments/halfway.py.
A signed integer x denotes column abs(x) with coefficient sign(x).
"""
from argparse import ArgumentParser
from array import array
from itertools import combinations, product
from math import gcd
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from certificate import totients


def windows(k, phi):
    """All W(n) mod k^2 for n in [k+3, 2k+2], using 2^k = 0 mod k^2."""
    mask = k*k - 1
    w = 0
    for t in range(2*k+4 - mask.bit_length(), 3*k+3):
        w = (2*w + phi[t]//2) & mask
        if t >= 2*k+3:
            yield w


def search(k, phi):
    """Return a shortest witness if its support is at most three."""
    target = k*k//2
    mask = k*k - 1
    start = k + 3
    weights = array('Q', windows(k, phi))
    # The least odd-pairing column for each signed residue.
    odd = {}
    for n, w in enumerate(weights, start):
        if phi[n] & 2:
            if w == target:
                return (n,)
            odd.setdefault(w, n)
            odd.setdefault(-w & mask, -n)
    if not odd:
        return None

    # A pair must have exactly one even-pairing column. Give it sign +.
    for n, w in enumerate(weights, start):
        if (phi[n] & 2) == 0:
            x = odd.get((target - w) & mask)
            if x is not None:
                return (n, x)

    # A triple is even-even-odd or odd-odd-odd. In the latter case
    # retrieve its least index by lookup and scan the other two.
    for i, w in enumerate(weights):
        n = start + i
        parity = phi[n] & 2
        rest = target - w
        for j in range(i+1, k):
            m = start + j
            if (phi[m] & 2) != parity:
                continue
            v = weights[j]
            x = odd.get((rest - v) & mask)
            if x is not None and (not parity or abs(x) < n):
                return (n, m, x)
            x = odd.get((rest + v) & mask)
            if x is not None and (not parity or abs(x) < n):
                return (n, -m, x)
    return None


def trial_a(n):
    """Independent totient by trial factorization."""
    value = n
    p = 2
    while p*p <= n:
        if n % p == 0:
            value -= value//p
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        value -= value//n
    return value//2


def verify(k, terms):
    """Check a witness independently of the sieve and rolling windows."""
    if len(set(map(abs, terms))) != len(terms):
        raise ValueError('repeated column')
    modulus = k*k
    f0 = total = 0
    for term in terms:
        n = abs(term)
        if not k+3 <= n <= 2*k+2:
            raise ValueError('column out of range')
        sign = 1 if term > 0 else -1
        f0 += sign*trial_a(n)
        total += sign*sum(trial_a(n+k-r) << r
                          for r in range(modulus.bit_length()-1))
    if f0 % 2 != 1 or total % modulus != modulus//2:
        raise ValueError('wrong parity or residue')
    return f0


def self_test():
    for k in (2, 4, 8, 16, 32):
        a = [sum(gcd(i, n) == 1 for i in range(1, n+1))//2
             for n in range(3*k+3)]
        ns = range(k+3, 2*k+3)
        w = {n: sum(a[n+i] << (k-i) for i in range(1, k+1)) for n in ns}
        phi = totients(3*k+2)
        if list(windows(k, phi)) != [w[n] % (k*k) for n in ns]:
            raise AssertionError('rolling windows disagree')
        best = None
        for h in (1, 2, 3):
            for cols in combinations(ns, h):
                for signs in product((-1, 1), repeat=h):
                    f0 = sum(s*a[n] for s, n in zip(signs, cols))
                    val = sum(s*w[n] for s, n in zip(signs, cols))
                    if f0 % 2 and val % (k*k) == k*k//2:
                        best = best or h
        witness = search(k, phi)
        if best != (len(witness) if witness else None):
            raise AssertionError('minimum disagrees with brute force')
        if witness:
            verify(k, witness)


def check_table():
    """Quickly verify each recorded upper bound without running the search."""
    last = 5
    for row in Path(__file__).with_suffix('.md').read_text().splitlines():
        if not row.startswith('| ') or not row[2].isdigit():
            continue
        j, k, count, f0, terms = row.strip('|').split('|')
        j, k, count, f0 = map(int, (j, k, count, f0))
        terms = tuple(map(int, terms.split()))
        if j != last+1 or k != 1 << j or count != len(terms):
            raise ValueError(f'inconsistent table entry at j={j}')
        if verify(k, terms) != f0:
            raise ValueError(f'wrong F0 at j={j}')
        last = j
    if last != 22:
        raise ValueError('missing table rows')
    print('Verified 17 witnesses and their F0 values.')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--first', type=int, default=6)
    parser.add_argument('--last', type=int, default=22)
    parser.add_argument('--check-table', action='store_true')
    args = parser.parse_args()
    if not 1 <= args.first <= args.last <= 30:
        parser.error('require 1 <= first <= last <= 30')
    self_test()
    if args.check_table:
        check_table()
        sys.exit()
    phi = totients(3*(1 << args.last)+2)
    print('j K minimum F0 signed_columns')
    for j in range(args.first, args.last+1):
        k = 1 << j
        terms = search(k, phi)
        if terms is None:
            print(j, k, '>=4', flush=True)
        else:
            print(j, k, len(terms), verify(k, terms),
                  *(f'{n:+d}' for n in terms), flush=True)
