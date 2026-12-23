"""Check the small coverage scans independently and compare precision levels."""
from fractions import Fraction
import csv
import itertools
import math
from pathlib import Path
from maximum import bound

HERE = Path(__file__).parent


def read(name):
    with (HERE / name).open() as f:
        return {int(row["K"]): {key: int(value) for key, value in row.items()}
                for row in csv.DictReader(f, delimiter="\t")}


def brute(k, m):
    # Direct gcd count and the last m entries of each separate column.
    a = [sum(math.gcd(j, n) == 1 for j in range(1, n+1)) // 2
         for n in range(3*k+3)]
    M = 1 << m
    even, odd = [], []
    for n in range(k+3, 2*k+3):
        w = sum(a[n+k-j] << j for j in range(m)) % M
        (odd if a[n] % 2 else even).append(w)

    def signed(values):
        return {s*x % M for x in values for s in (-1, 1)}

    def bits(values):
        return max(j for j in range(m+1)
                   if len({x % (1 << j) for x in values}) == 1 << j)

    single = signed(odd)
    base = signed(even) | {0}
    pairs = {(x+y) % M for x in single for y in base}
    for i, j in itertools.combinations(range(len(even)), 2):
        base.update(signed([even[i]+even[j], even[i]-even[j]]))
    triples = set()
    for t, x in enumerate(odd, 1):
        triples.update((s*x+y) % M for s in (-1, 1) for y in base)
        if len(triples) == M:
            break
    return dict(K=k, m=m, odd=len(odd), single=len(single),
                at_most_2=len(pairs), pair_bits=bits(pairs),
                at_most_3=len(triples), odd_prefix=t, fixed_bits=bits(base))


def check_maximum():
    # Exhaust all first-hit choices independently of the pruning rule.
    for r in range(1, 12):
        ps = [p for p in [2, 3, 5, 7, 11] if p <= r]

        def val(t):
            return sum((1 << (r-i))*math.prod(p-(i % p == j)
                                             for p, j in zip(ps, t))
                       for i in range(1, r+1))

        optimum = max(val(t) for t in itertools.product(*(range(p) for p in ps)))
        assert optimum == bound(r)[0]*(1 << r)*math.prod(ps)
    b = bound(80)[0]
    assert 78120409716559660963 < b*10**20
    assert (b + Fraction(1, 1 << 80))*10**20 < 78120409716559660964


if __name__ == "__main__":
    check_maximum()
    quadratic, short = read("quadratic.tsv"), read("short.tsv")
    for data, scale, end in [(quadratic, 4, 15), (short, 3, 17)]:
        assert set(data) == {1 << j for j in range(4, end+1)}
        for k, row in data.items():
            m = row["m"]
            assert m == scale*(k.bit_length()-1)//2
            assert row["at_most_3"] == 1 << m
            assert (row["at_most_2"] == 1 << m) == (row["pair_bits"] == m)
            assert row["single"] <= row["at_most_2"]
            if data is quadratic:
                assert row["pair_bits"] < m
                for field in ("pair_bits", "fixed_bits"):
                    assert short[k][field] == min(row[field], short[k]["m"])
            else:
                assert row["fixed_bits"] == m
            if k <= 256:
                assert brute(k, m) == row
    print("Coverage tables agree on reductions. Direct enumeration through K=256 passed.")
    print("Tail maximum checked exhaustively through r=11 and bounded at r=80.")
