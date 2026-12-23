"""Certify a finite lower bound on a possible denominator of sum phi(n)/2**n.

Pure Python 3. Use 'python3 certificate.py 1000000' for the main run.
All correctness checks in verify() use exact integers. The search only has
to find two integers and is independent of the verification argument.
"""
from argparse import ArgumentParser
from array import array
from hashlib import sha256


def totients(n):
    phi = array("I", range(n + 1))
    for p in range(2, n + 1):
        if phi[p] == p:
            for j in range(p, n + 1, p):
                phi[j] -= phi[j] // p
    return phi


def numerator(phi):
    """Return sum(phi[j] * 2**(n-j), j=1..n) in linear time.

    Accumulate from the least significant end, propagating binary carries.
    The last carry is the integer part of the partial sum.
    """
    n = len(phi) - 1
    low = bytearray((n + 7) // 8)
    carry = 0
    for i in range(n):
        carry += phi[n - i]
        low[i >> 3] |= (carry & 1) << (i & 7)
        carry >>= 1
    return (carry << n) + int.from_bytes(low, "little")


def transform(x, y, drop):
    """Search for a short integer combination by batched Euclidean steps.

    Return a two-row matrix giving two smaller remainders. For speed, take
    each half of the steps using just the leading bits plus guard bits.
    No assumption on the accuracy of this shortcut enters verify().
    """
    size = max(abs(x), abs(y)).bit_length()
    stop = size - drop
    a, b, c, d = 1, 0, 0, 1
    if drop > 512:
        for target in (size - drop // 2, stop):
            size = max(abs(x), abs(y)).bit_length()
            need = size - target
            if need <= 0 or not y:
                continue
            trim = max(0, size - 2 * need - 64)
            e, f, g, h = transform(x >> trim, y >> trim, need)
            x, y = e*x + f*y, g*x + h*y
            a, b, c, d = e*a+f*c, e*b+f*d, g*a+h*c, g*b+h*d
    while y and abs(y).bit_length() > stop:
        q, rem = divmod(x, y)
        x, y = y, rem
        a, b, c, d = c, d, a-q*c, b-q*d
    return a, b, c, d


def search(t, n):
    """Find u, v with u*t - v*2**n small and nonzero."""
    _, _, c, d = transform(t, 1 << n, (n - n.bit_length()) // 2)
    return (c, -d) if c >= 0 else (-c, d)


def verify(t, n, u, v, bits):
    """Prove 0 < abs(u*S-v) < 2**(-bits) by enclosing both endpoints."""
    if u <= 0:
        raise ValueError("expected a positive multiplier")
    lo = u*t - (v << n)
    hi = lo + u*(n + 2)
    if not (hi < 0 or lo > 0):
        raise ValueError("the enclosure contains zero")
    if (max(abs(lo), abs(hi)) << bits) >= (1 << n):
        raise ValueError("the nonzero form is too large for the requested bound")
    return lo, hi


def digest(z):
    return sha256(z.to_bytes((z.bit_length() + 7) // 8, "big")).hexdigest()


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("bits", nargs="?", default=1_000_000, type=int)
    args = parser.parse_args()
    if args.bits <= 0:
        parser.error("bits must be positive")
    n = 2 * args.bits + 128
    t = numerator(totients(n))
    u, v = search(t, n)
    lo, hi = verify(t, n, u, v, args.bits)
    print(f"terms = {n}")
    for name, z in (("prefix numerator", t), ("u", u), ("v", v)):
        print(f"{name} | {z.bit_length()} bits | SHA-256 {digest(z)}")
    print(f"sign of u*S-v = {'+' if lo > 0 else '-'}")
    print(f"max absolute endpoint numerator has {max(abs(lo), abs(hi)).bit_length()} bits")
    print(f"Verified. If S = a/b with b positive, then b > 2^{args.bits}.")


if __name__ == "__main__":
    main()
