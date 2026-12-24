# python3 -B check.py tie_runs.tsv
from csv import DictReader
from functools import lru_cache
import sys


@lru_cache(None)
def phi(n):
    v = n
    p = 2
    while p * p <= n:
        if n % p == 0:
            v -= v // p
            while n % p == 0:
                n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        v -= v // n
    return v


def a(n):
    return phi(n) // 2


def prefix(n):
    return sum(a(n - i) << i for i in range(64))


def v2(n):
    assert n != 0
    return (n & -n).bit_length() - 1


def score(n, v, t, M):
    u = sum((a(n + t + i) - a(v + t + i)) << (48 - i) for i in range(1, 49))
    return (2 * abs(u) + v + t + 50) << (48 - M)


def check(row):
    j, c, r, mode, count, half, tiny, tinymax, n, v, k, m = (
        int(row[t]) for t in list(row)[:12]
    )
    Ms = list(map(int, row["levels"].split(",")))
    if len(sys.argv) > 2:
        assert 128 <= n < v and 2 ** (j - 1) <= v < 2**j
    else:
        assert 2 ** (j - 1) <= n < v < 2**j and 5 * v <= 7 * n
    assert phi(n) == phi(v) and phi(n - 1) == n - 2 and phi(v - 1) == v - 2
    assert v2(v - n) == m and len(Ms) == r + 2
    if c:
        assert m <= 16 and prefix(n - 2) % 2**m == prefix(v - 2) % 2**m == 0
        assert m == Ms[0]
    assert n - 1 - k >= k + 1 + r + 3 and v - 1 - k <= 2 * k + 2
    assert a(n - 1 - k) % 2 == 1 and a(v - 1 - k) % 2 == 0
    assert Ms[1] == Ms[0] + 1
    for t, level in enumerate(Ms, start=-1):
        assert level == 1 + v2(prefix(n + t) - prefix(v + t)) <= 48
        if t >= 1:
            assert level > Ms[t] + 1
            assert v2(phi(n + t) - phi(v + t)) == Ms[t] + 1
    scores = [score(n, v, t, Ms[t + 1]) for t in range(r + 1)]
    assert int(row["score2^97"]) == [scores[-1], max(scores[1:]), max(scores)][mode]
    return [s / 2**97 for s in scores]


with open(sys.argv[1]) as f:
    rows = list(DictReader(f, delimiter="\t"))
for row in rows:
    check(row)
print("Checked", len(rows), "saved winners.")
for clean in ("0", "1"):
    for r in sorted({int(row["r"]) for row in rows if row["clean"] == clean}):
        print("filter", clean, "length", r)
        for mode in ("0", "1", "2"):
            sub = [
                row
                for row in rows
                if row["clean"] == clean and int(row["r"]) == r and row["mode"] == mode
            ]
            if mode == "0":
                print(
                    "counts/tail < .5/tail < .0625/peak < .0625:",
                    *[
                        sum(int(row[t]) for row in sub)
                        for t in ("count", "half", "tiny", "tinymax")
                    ],
                )
            win = min(sub, key=lambda row: int(row["score2^97"]))
            print(
                mode,
                win["n"],
                win["v"],
                win["K"],
                win["levels"],
                *[f"{z:.10g}" for z in check(win)],
            )
