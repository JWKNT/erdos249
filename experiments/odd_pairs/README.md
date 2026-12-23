# Two columns with odd pairing at consecutive depths

For each $4\le K<2^{25}$ let $m=\lfloor2\log_2 K\rfloor$,
$M=2^m$ and $a_n=\varphi(n)/2$. On the columns
$K+3\le n\le2K+2$ seek at most two nonzero entries $y_n=\pm1$ with
$$
 F_0=\sum_n y_n a_n\ \text{odd},\qquad
 \sum_n y_n W_K(n)\equiv M/2\pmod M,\qquad
 W_K(n)=\sum_{j=1}^K2^{K-j}a_{n+j}.
$$

**Every precision $m=5,\ldots,49$ has a successful difference of two
columns at some depth in its band.** All except $m=7,18$ also have
a successful sum. At $m=4$ a singleton works at $K=5$.

Across the 33,554,428 depths the exact minimum support is one at
four depths and two at 12,068,737 depths. At the remaining depths
it exceeds two, counting infeasibility as infinite. The combined
coverage is **12,068,741 depths (35.97%)**. The longest gap has
61,157 consecutive depths, from 370,728 through 431,884 inclusive.

| Pattern | Signed endpoint sets | With some odd pairing | Depth incidences before parity | Odd incidences |
|---|---:|---:|---:|---:|
| Singleton | 4 | 3 | 7 | 4 |
| Difference | 223 | 219 | 76,246,465 | 6,762,415 |
| Sum | 176 | 170 | 95,818,587 | 8,260,327 |

A depth can have more than one incidence. We identify global sign
reversals and count only distinct positions. These are finite
results. Proving even one odd hit in each of infinitely many
precision bands would imply irrationality by the
[midpoint argument](../../halfway.md#1-why-the-midpoint-is-special).
The [free phase comparison](../../pair-cover.md) studies a more
restricted pair of intervals. Its probability bound does not
apply directly at the actual totient sum.

## Two new exact units

Requiring $F_0=1$ leaves 23 depths and 18 different endpoint pairs.
There is exactly one solution at each of those depths. None also
has $F_1=0$, where $F_1=\sum_n y_n a_{n+1}$. Beyond the
[previous search through $2^{22}$](../unit_pairs/README.md)
the only additions are the following. The indices are current
columns, so add $K$ to recover the endpoints.

| $K$ | $m$ | Signed columns | $a_{\rm negative}$ | $a_{\rm positive}$ | $F_1$ |
|---:|---:|:---|---:|---:|---:|
| 5,338,993 | 44 | $-[6900599]+[7021447]$ | 3,450,299 | 3,450,300 | 755,784 |
| 31,876,017 | 49 | $-[42166078]+[58186550]$ | 10,541,519 | 10,541,520 | −1,702,339 |

In the first example $6{,}900{,}599$ is prime and
$7{,}021{,}447=107\cdot211\cdot311$. In the second the negative
column is twice the prime $21{,}083{,}039$ and the positive one is
$2\cdot 5^2\cdot19\cdot23\cdot2663$. Each odd entry must come
from a power of a prime $3\bmod4$ or twice such a power by the
totient formula. This does not explain the weighted midpoint.

## Exhaustion and files

For fixed $m$ let $[B,C]$ be the whole band with $M\le K^2<2M$.
An endpoint $f=n+K$ has the label
$$
 A_f=\sum_{j=0}^{m-1}2^j a_{f-j}\pmod M,
$$
equal to $W_K(n)\bmod M$ since $m\le K$. The
[scanner](scan.cpp) sieves totients and runs the recurrence
$A_f=2A_{f-1}+a_f\bmod M$ over $[2B+3,3C+2]$. For each new
endpoint $f$ check $A_f=M/2$ and find **all** earlier $e$ with
$A_e=M/2-\epsilon A_f\bmod M$ for each sign $\epsilon$. The
hash table retains repeated labels and checks equality exactly.
The interval of common depths is precisely
$$
    \max(B,\lfloor f/3\rfloor)\le K\le
    \min(C,\lfloor(e-3)/2\rfloor).
$$
Use the same endpoint for both bounds in the singleton case.
The code checks pairing and records separate coverage flags at
every such depth.

* [Bands](bands.tsv) lists the singleton, difference and sum
  counts in this order. The three `odd_` columns count distinct
  depths per type. The longest gap columns are internal to each band.
* [Hits](hits.tsv) lists every weighted pattern with nonempty
  legal depth interval. The earlier endpoint has positive sign.
  A singleton has $f=0$. The last three fields give the number
  of working depths, the first one and its pairing, with zeros
  for an empty set.
* [Units](units.tsv) orients the signs to make the pairing one.

Run in this directory with C++17 and Python 3 with NumPy.
The scanner needs roughly 1.1 GiB at the recorded cutoff.

~~~sh
c++ -std=c++17 -O3 -Wall -Wextra -pedantic scan.cpp -o scan
./scan 25 > bands.tsv
python3 -B audit.py
~~~

The [audit](audit.py) checks each reported pattern by trial
division and direct summation, then independently recomputes the
coverage flags from the characterization of odd normalized
totients. It checks the units and their next shifts, compares the
units to the previous enumeration through $2^{22}$, and exhausts
all one- and two-column choices from the full weighted sums
through $K=255$.
