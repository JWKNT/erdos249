"""Integer bounds for the linear sieve margin in chen-22.md."""
from math import gcd

N = 60000
SCALE = 10**12


def up(n, d):
    assert d > 0 and n >= 0
    return (n+d-1)//d


def log_upper(a, b):
    """SCALE times an upper bound for log(a/b), rounded up."""
    x, y = a-b, a+b
    assert 0 <= x < y
    g = gcd(x, y)
    x, y = x//g, y//g
    # w=x/y. Last term bounds the sum starting with w^7/7.
    return sum(up(2*SCALE*x**j, j*y**j) for j in (1, 3, 5)) + up(
        2*SCALE*x**7, 7*y**5*(y*y-x*x))


def main():
    if not __debug__:
        raise SystemExit("Run without -O to verify the margin.")
    assert N % 6 == 0
    end = 11*N//2
    lo_f, hi_f = [0]*(end+1), [0]*(end+1)
    lo_F, hi_F = [SCALE]*(end+1), [SCALE]*(end+1)
    for i in range(2*N, end):
        j = i-N
        lo_f[i+1] = lo_f[i] + lo_F[j]//(j+1)
        hi_f[i+1] = hi_f[i] + up(hi_F[j+1], j)
        if i >= 3*N:
            lo_F[i+1] = lo_F[i] + lo_f[j]//(j+1)
            hi_F[i+1] = hi_F[i] + up(hi_f[j+1], j)
    middle = triples = 0
    for i in range(N, 11*N//3):
        middle += up(11*N*hi_F[end-i], i*(end-i-1))
        triples += up(11*N*log_upper(22*N-3*i, 11*N), i*(11*N-i-1))
    balanced = 4*log_upper(5229, 4771)
    bound = 4*lo_f[end] - middle - 2*triples - balanced
    print(f"Scaled by {SCALE}")
    print(f"Lower first term {4*lo_f[end]}")
    print(f"Upper costs {middle}, {2*triples}, {balanced}")
    print(f"Lower margin {bound}")
    assert 1000*bound > 2*SCALE


if __name__ == "__main__":
    main()
