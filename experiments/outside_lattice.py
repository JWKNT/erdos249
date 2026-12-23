"""Exact finite tests of the two exterior sums, using only the standard library."""
from pathlib import Path
from itertools import count
import sys


def totients(n):
    phi = list(range(n + 1))
    for p in range(2, n + 1):
        if phi[p] == p:
            for m in range(p, n + 1, p):
                phi[m] -= phi[m] // p
    return phi


def choose_modulus(X, r, h, bound):
    """Least odd M with a trivial intersection with the difference box."""
    Q = 1 << r
    U = (bound**2 * (2*X)) // Q
    V = (bound**2 * (2*X + h + r + 1)) // Q
    slope = Q << (h + 1)
    for M in count(3, 2):
        if M > V and all(V < slope*u % M < M - V for u in range(1, U+1)):
            return M


def candidates(X, Q, h, r, M, bound, left, right_scaled):
    """All residue hypotheses from A and Q*B, without the omitted totients."""
    answers = {}
    for b in range(1, bound+1, 2):
        low = (b*right_scaled + Q-1) // Q
        high = b*(right_scaled + 2*X + h + r + 1) // Q
        for z in range(-b*left % Q, 2*X*b+1, Q):
            top = z << (h+1)
            for w in range(low + (top-low) % b, high+1, b):
                value = (top-w) // b
                old_z, old_w, old_b = answers.setdefault(value % M, (z, w, b))
                assert z*old_b == old_z*b and w*old_b == old_w*b
    return {c: ((z << (h+1))-w) // b for c, (z, w, b) in answers.items()}


def scan(phi, k, r, h, bound):
    X, Q = 1 << k, 1 << r
    M = choose_modulus(X, r, h, bound)
    left = sum(phi[X-i] << (i-1) for i in range(1, r+1)) % Q
    right = sum(phi[X+h+i] << (r-i) for i in range(1, r+1))
    zero = [0, 0, 0]
    hinted = [0, 0, 0]
    for n in range(X, 2*X):
        if k == 12 or n % 1021 == 0:
            assert left == sum(phi[n-i] << (i-1) for i in range(1, r+1)) % Q
            assert right == sum(phi[n+h+i] << (r-i) for i in range(1, r+1))
        answers = candidates(X, Q, h, r, M, bound, left, right)
        actual = sum(phi[n+j] << (h-j) for j in range(h+1))
        for c, row in ((0, zero), (actual % M, hinted)):
            row[0 if c not in answers else 1 if answers[c] != actual else 2] += 1
        left = (2*left + phi[n]) % Q
        right = 2*right - Q*phi[n+h+1] + phi[n+h+r+1]
    assert sum(zero) == sum(hinted) == X
    return [X, r, h, bound, M] + zero + hinted


def table():
    phi = totients(2**19 + 50)
    yield ["X", "r", "h", "b_max", "M", "zero_absent", "zero_wrong", "zero_exact",
           "hint_absent", "hint_wrong", "hint_exact"]
    for k in (12, 14, 16, 18):
        for bound in (1, 3):
            for r in (k-1, k, k+1):
                yield scan(phi, k, r, 1, bound)


if __name__ == "__main__":
    path = Path(__file__).with_suffix(".tsv")
    output = "".join("\t".join(map(str, row)) + "\n" for row in table())
    if sys.argv[1:] == ["--check"]:
        assert output == path.read_text()
        print("All 24 runs match the published counts.")
    else:
        sys.stdout.write(output)
