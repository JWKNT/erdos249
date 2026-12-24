"""A five-prime instance and the binary lift from chen-prefix-lift.md."""
from partners import a, check_partner


def lift(r):
    # 41*(U(x)-V(x)) is linear with odd slope.
    modulus = 2 << r
    slope = 20*224 - 41*103
    constant = 41 - 20*42
    residue = (41*(1 << r) - constant)*pow(slope, -1, modulus) % modulus
    u = 20*((224*residue-1)*pow(41, -1, modulus) - 1)
    v = 103*residue-1
    assert residue % 4 == 3 and u % 16 == v % 16 == 8
    assert (u-v) % modulus == 1 << r
    return residue


def main():
    if not __debug__:
        raise SystemExit("Run without -O to verify all assertions.")
    for r in range(4, 1025):
        lift(r)

    x = 2851764607
    n, v = 224*x, 206*x
    r = 5
    assert x % (2 << r) == lift(r)
    assert (n+1) % 81 == 27 and (v+1) % 9 == 0
    assert x % 5 == 2 and x % 41 == 13 and (n-1) % 41 == 0
    forms = (x, (n+1)//27, (v+1)//9, (n-1)//41, v-1)
    # Trial division in a certifies phi(p) = p-1 for all five.
    assert all(2*a(p) == p-1 for p in forms)
    assert a(n-1) == 20*(forms[3]-1) and a(v-1) == 103*x-1
    assert a(n)-a(v) == -3*(x-1) and a(n+1)-a(v+1) == 6*(x-1)
    for i, wanted in [(n, 56), (v, 24)]:
        earlier = sum(a(i-j) << (j-1) for j in range(2, r+2))
        assert earlier % (2 << r) == 0
        assert a(i-1) % (2 << r) == wanted
    X, K = (20*n+26)//53, 241054819688
    levels, = check_partner(X, K, n, [v], 2*a(n)+a(n+1))
    assert levels == (6, 2, 8)
    print(f"Five primes {forms}")
    print(f"n={n} v={v} K={K} levels={levels}")
    print(f"Current half-totients {a(n-1-K)}, {a(v-1-K)}")


if __name__ == "__main__":
    main()
