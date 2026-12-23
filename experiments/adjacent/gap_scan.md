# Exact midpoints with shared small prime factors

The [matched-gap proof](../../matched-gaps.md) suggests checking
two precisions in a narrow interval with a divisibility constraint.
Let $X=2^j$, $B=\ln\ln X$ and take
$$
    m_0=\lceil\log_2(X\ln B/B)\rceil,\qquad
    m_1=1+\lceil\log_2(X B)\rceil .
$$
At each $m$ check the $H=\lfloor X^{3/4}\rfloor$ endpoints
beginning at $5X/2+m$. Write $P$ for the largest primorial
(product of consecutive primes beginning at two) with $P^3\le X$.
Count unordered pairs of different endpoints $e,f$ satisfying
$$
  A_e(m)-A_f(m)\equiv 2^{m-1}\pmod{2^m},\qquad
  A_e(m)=\sum_{j=0}^{m-1}2^j\frac{\varphi(e-j)}2 .
$$
The [table](gap_scan.tsv) gives all such pairs in `pairs` and
those with $P\mid(e-f)$ in `matched`. It gives the largest
primorial dividing any successful gap in `best_P`, with the
smallest such gap and an example $e<f$ attaining it. The depth
$K$ attached to that example gives $p=e-K$ prime $3\bmod4$
and $\varphi(f-K)/2$ even, so the example has odd pairing.
The pair counts precede this last depth search.

The primorial constraint strengthens the one in the linked proof.
Indeed the largest prime included is asymptotic to $(\ln X)/3$
by the prime number theorem. With $\eta=3/4$ the record count in
Section 1 there is at most
$X^{1/3+3/16+o(1)}=o(H)$, so the same argument works. At either
precision a **single exact match with the constraint on unbounded
scales** would imply irrationality by (5) there. The implication
from irrationality only forces an approximation and uses integer
scales, which need not be powers of two.

### Results

* At $m_0$ all 22 tested powers $2^{11}$ through $2^{32}$ have
  a match divisible by $P$.
* At $m_1$ 21 of the 22 do. The only miss is at $X=8192$.
* At $X=2^{32}$ the two counts with $P=210$ are 1,383 and 79.
  Both precisions even admit gaps divisible by 30,030.

| $m$ | $K$ | Prime position $p$ | Even position $n$ | Gap |
|---:|---:|---:|---:|---:|
| 31 | 4,294,967,627 | 6,442,914,827 | 6,443,064,977 | 150,150 |
| 35 | 4,294,967,308 | 6,451,549,187 | 6,458,966,597 | 7,417,410 |

These finite examples do not prove recurrence. The two precisions
can use different pairs.

### Reproduction

Run in this directory with C++17 and Python 3.10 or newer.

~~~sh
c++ -std=c++17 -Wall -Wextra -pedantic -O3 gap_scan.cpp -o /tmp/gap_scan
/tmp/gap_scan > gap_scan.tsv
python3 -B check_gap_scan.py
~~~

The [scanner](gap_scan.cpp) sieves only the relevant segment and
uses the forward recurrence modulo $2^m$. It sorts by the first
$m-1$ bits and pairs opposite top bits. The
[independent check](check_gap_scan.py) uses trial division and
direct summation on all 44 witnesses, including their current
parities. It checks both counts through $X=2^{20}$ with a table of
earlier positions instead of sorting.
