"""Integer checks for one-residue.md and the antiperiod example in odd-gap-match.md."""
from functools import lru_cache
from partners import a


@lru_cache(None)
def block(x, d):
    value = 0
    for i in range(x+1, x+d+1):
        value = 2*value + a(i)
    return value


def test(x, q):
    d = (32*q*x-1).bit_length()
    modulus = (1 << d)+1
    r = q*block(x, d) % modulus
    if 2*r > modulus:
        r -= modulus
    return 8*r > modulus, d, r


def antiperiod():
    i, j, d, k, K = 2674552, 2783242, 30, 2, 1048601
    m = (1 << d)+1
    assert (j-i) % (2*d) == d
    assert K+3 <= i-K < j-K <= 2*K+2
    assert a(i-K) % 2 and not a(j-K) % 2
    for end, expected in ((i, 68), (j, 160)):
        assert block(end-8, 8) % 256 == expected
        assert expected % (1 << k) == 0
    residue = 0
    for t in range(i+1, j+1):
        residue = (2*residue+a(t)) % m
    assert residue == 0
    qmax = (2*(m << k)-1)//(i+j+4)
    assert qmax == 1573
    print(f"Antiperiod g/d={(j-i)//d}, residue={residue}, q <= {qmax}")


def main():
    if not __debug__:
        raise SystemExit("Run without -O to check the result.")
    antiperiod()
    start = 1 << 20
    worst = (0, 0, 0, 0)
    for q in range(1, 100001):
        for x in range(start, start+128):
            good, d, r = test(x, q)
            if good:
                worst = max(worst, (x, q, d, r))
                break
        else:
            raise AssertionError(f"No witness for q={q} in this interval")
    x, q, d, r = worst
    assert worst == (1048593, 38786, 41, 824792869901)
    print(f"Every 1 <= q <= 100000 has a witness in [{start}, {x}].")
    print(f"Latest first witness: q={q}, X={x}, d={d}, r={r}")


if __name__ == "__main__":
    main()
