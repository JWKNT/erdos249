"""Certify the limiting two-prime error bound in Prime Area (10)."""

from collections import deque
from fractions import Fraction


def dickman_upper_bounds(indices, n=10**6):
    """Return rigorous upper bounds for D(i/n) at the requested i > n."""
    if min(indices) <= n:
        raise ValueError("Requested Dickman argument must exceed one")
    scale = 10**15
    history = deque([(scale, scale)] * (n + 1))
    upper = {}
    for i in range(n + 1, max(indices) + 1):
        lo, hi = history[-1]
        # D((i-n-1)/n) bounds the numerator of the fall above.
        _, left_hi = history.popleft()
        # D((i-n)/n) bounds it below.
        right_lo, _ = history[0]
        lo -= (left_hi + i - 2) // (i - 1)
        hi -= right_lo // i
        history.append((lo, hi))
        if i in indices:
            upper[i] = Fraction(hi, scale)
    return upper


def check():
    n = 10**6
    first = Fraction(".176")
    step = Fraction(".0001")
    terms = []
    for j in range(240):
        t = first + j * step
        argument = (1 - t) / (2 * first - t)
        terms.append((int(n * argument), step / t))
    if first + 240 * step != Fraction(".2"):
        raise ArithmeticError("Wrong endpoint")
    terms.append((int(n / first), Fraction(1)))
    bounds = dickman_upper_bounds({i for i, _ in terms}, n)
    total = sum(bounds[i] * weight for i, weight in terms)
    if total >= Fraction(".000108912"):
        raise ArithmeticError("Upper bound failed")
    print(f"Certified upper sum below 0.000108912, approximately {float(total):.14f}")


if __name__ == "__main__":
    check()
