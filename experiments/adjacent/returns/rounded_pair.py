"""Exact prefix, tail and odd-pairing checks for chen-rounding.md."""
from partners import a, check_partner, level


def prefix(i):
    # Low 64 bits suffice when the valuation is strictly smaller.
    return sum(a(i-j) << (j-1) for j in range(1, 65))


def verify(n, v, gain, expected_J):
    X = 1 << 22
    K = next(k for k in range(X, 103*X//100+1)
             if a(n-1-k) % 2 and not a(v-1-k) % 2)
    (m, r, end), = check_partner(X, K, n, [v], 2*a(n)+a(n+1))
    p, q = prefix(n), prefix(v)
    assert level(p) == level(q) == m-gain
    assert level(p-q) == m <= 64
    D = 1 << 80
    t = sum((a(n+j)-a(v+j)) << (79-j) for j in range(80))
    J = (t+D//2)//D
    assert J == expected_J and 1 <= level(J)-1 < m-1
    # Each discarded tail, multiplied by 2D, is in [0, i+81].
    lo = 2*(t-J*D)-(v+81)
    hi = 2*(t-J*D)+(n+81)
    assert -D < lo <= hi < D and lo*hi > 0
    error = max(abs(lo), abs(hi))
    digits = (2*D-1)//error
    assert digits*error < 2*D
    print(f"{n} {v} K={K} levels={m,r,end} individual={level(p)-1} "
          f"gain={gain} J={J} v2(J)={level(J)-1} 0<|T-J|<1/{digits}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to verify all assertions.")
    verify(10929739, 10924037, 8, -60538)
    verify(10908057, 10574877, 3, 147384)
    verify(10808366, 10648599, 6, -200864)
    verify(10798791, 10605748, 13, 343248)
    verify(11202904, 11088490, 14, 19352)
