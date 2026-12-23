"""Nearest admissible weights at n=2^j. Uses Python 3 and a C++17 compiler."""
from argparse import ArgumentParser
from collections import namedtuple
from fractions import Fraction
from math import gcd
from pathlib import Path
from statistics import median
from subprocess import check_output, run
from tempfile import TemporaryDirectory

# Calculate every input totient twice, using the segmented sieve and trial
# division. Also supply legal current positions for either odd coefficient.
HELPER = r"""
#include "gap_segment.hpp"
#include <cassert>
#include <iostream>

int main() {
    for (U j=11; j<=50; ++j) {
        U n=U{1}<<j, x=2*n/5;
        auto values=segment(n-j, j+160);
        std::cout << j;
        for (U side=0; side<=1; ++side) {
            U k=x;
            for (; k<=21*x/20; ++k) {
                U p=n-k-side;
                if (p%4==3 && phi_trial(p)==p-1 && phi_trial(side?p+1:p-1)%4==0)
                    break;
            }
            assert(k<=21*x/20 && k+3<=n-k-1 && n-k<=2*k+2);
            std::cout << ' ' << k;
        }
        for (U i=0; i<values.size(); ++i) {
            assert(values[i]==phi_trial(n-j+i));
            std::cout << ' ' << values[i]/2;
        }
        std::cout << '\n';
    }
}
"""

Winner = namedtuple("Winner", "j t ell v w divisor m K lo hi denom")
MODES = ("one", "odd", "even", "all")


def inputs():
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "local_totients"
        run(["c++", "-std=c++17", "-O3", "-I", str(Path(__file__).resolve().parent),
             "-x", "c++", "-", "-o", str(exe)], input=HELPER, text=True, check=True)
        lines = check_output([str(exe)], text=True).splitlines()
    for line in lines:
        yield tuple(map(int, line.split()))


def v2(n):
    assert n
    return (n & -n).bit_length()-1


def candidates(j, right_k, left_k, *a):
    n, k = 1 << j, j-2
    assert len(a) == j+160 and a[j] == 1 << k
    c = sum(a[j-i] << (i-1) for i in range(1, j+1))
    t = min(k, v2(c))
    assert t < k  # observed throughout this finite scan
    # x=s_(n-1) lies between z/2^160 and (z+rem)/2^160.
    z = sum(a[j+i] << (159-i) for i in range(160))
    rem = (n+162)//2
    h = 1 << (160+t)
    for ell in range(1, j+1):
        u = ell << (k-t)
        parity = (1-ell*(c >> t)) % 2
        v = 2*((ell*z + (1-parity)*h)//(2*h)) + parity
        w = 2*v-u
        assert v > 0 and w > 0
        # Strictly inside the rounding cell for the entire true-tail interval.
        d0, d1 = ell*z-v*h, ell*(z+rem)-v*h
        assert -h < d0 <= d1 < h and d0*d1 > 0
        lo, hi = sorted((abs(d0), abs(d1)))
        assert v2(u*c + v*a[j]) == k

        d = gcd(v, w)
        m = k+1-v2(d)
        A, B = v//d, w//d
        assert m > 0 and gcd(A, B) == 1
        # Direct check at the reduced precision, without using the recurrence.
        label = sum((A*a[j-i]-B*a[j-1-i]) << i for i in range(m))
        assert label % (1 << m) == 1 << (m-1)
        K = right_k if A%2 else left_k
        assert (A if K == right_k else B) % 2 == 1
        yield Winner(j, t, ell, v, w, d, m, K, lo, hi, 2*h)


def scan():
    for args in inputs():
        data = list(candidates(*args))
        for mode, pool in zip(MODES, (data[:1], data[::2], data[1::2], data)):
            best = min(pool, key=lambda r: r.hi)
            assert all(r == best or best.hi < r.lo for r in pool)
            assert best.divisor == 1 << v2(best.divisor)
            for factor in (best.j, best.j**2):
                assert best.hi*factor < best.denom or best.lo*factor > best.denom
            yield mode, best


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--tsv", action="store_true", help="print exact winner intervals")
    args = parser.parse_args()
    rows = list(scan())
    assert len(rows) == 160
    if args.tsv:
        print("mode", *Winner._fields, sep="\t")
        for name, row in rows:
            print(name, *row, sep="\t")
        return
    print("mode  below_1/j   median       best_upper     best_j  worst_j")
    for mode in MODES:
        pool = [r for name, r in rows if name == mode]
        score = lambda r: Fraction(r.hi, r.denom)
        best, worst = min(pool, key=score), max(pool, key=score)
        hits = sum(r.hi*r.j < r.denom for r in pool)
        print(f"{mode:5} {hits:5}/40    {float(median(map(score, pool))):.8f}"
              f"   {float(score(best)):.10f}   {best.j:4}    {worst.j:4}")


if __name__ == "__main__":
    main()
