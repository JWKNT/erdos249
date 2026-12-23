"""Exact certificates for the fixed-base runs in power-boxes.md. Standard library."""
from fractions import Fraction
from math import isqrt


def primes(bound):
    flags = bytearray([1]) * (bound+1)
    for p in range(2, isqrt(bound)+1):
        if flags[p]:
            flags[p*p::p] = bytes(1+(bound-p*p)//p)
    return [p for p in range(2, bound+1) if flags[p]]


def margins(b, length, J=20):
    """Bound the distances to both ends of each interval from below."""
    assert b >= 31 and b % 4 == 3 and b in primes(b)
    target = Fraction(b-1, 2*b)
    products = [[Fraction(1)]*J for _ in range(length)]
    pending = list(range(length))
    result = [None]*length
    old = 0
    for bits in (13, 16, 19, 22):
        bound = 1 << bits
        for p in primes(bound):
            if p <= old:
                continue
            if len(pending)*5 >= length:
                x = -2
                for t, row in enumerate(products):
                    x = x*b % p
                    for idx in range((x-1) % p, J, p):
                        row[idx] *= Fraction(p-1, p)
            else:
                for t in pending:
                    x = -2*pow(b, t+1, p)
                    for idx in range((x-1) % p, J, p):
                        products[t][idx] *= Fraction(p-1, p)
        old = bound
        unresolved = []
        for t in pending:
            # Every argument has at most this many distinct factors above 2**bits.
            cap = ((2*b**(t+1)+J).bit_length()-1)//bits
            remaining = 1-Fraction(cap, bound)
            values = [f/(2 << i) for i, f in enumerate(products[t])]
            U = sum(values)
            W = values[1]
            # The two distances are U_true-T and T-(U_true-W_true).
            # Bound the latter directly after deleting shift 2.
            edge = min(remaining*U-target, target-(U-W)-Fraction(1, 1 << J))
            if edge <= Fraction(1, 10**6):
                unresolved.append(t)
            else:
                result[t] = edge
        pending = unresolved
        if not pending:
            break
    assert not pending, (b, [t+1 for t in pending])
    assert min(result) > Fraction(1, 10**6) > Fraction(1, 1 << (2*b-1))
    return result


if __name__ == "__main__":
    print("base\tlength\tmin_margin_at_least")
    for b, length in [(31, 2), (211, 118), (631, 4096)]:
        lower = min(margins(b, length))
        print(b, length, f"{(lower*10**8)//1}/100000000", sep="\t", flush=True)
