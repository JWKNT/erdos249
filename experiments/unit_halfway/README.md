# Exact minimum support at the halfway residue

The [consecutive-depth scan](../unit_scan/README.md) also covers intermediate values of $K$.

Take $K$ a power of two and $a_n=\varphi(n)/2$ for $n\ge3$.
Each entry is the smallest support of a ternary vector on
$K+3\le n\le2K+2$ with
$$
 F_j=\sum_n y_n a_{n+j},\qquad
 F_0=1,\qquad F_1=\cdots=F_d=0,\qquad
 \sum_{j=1}^K 2^{K-j} F_j\equiv K^2/2\pmod {K^2}.
$$

| $K$ | $d=0$ | $d=1$ | $d=2$ |
|---:|---:|---:|---:|
| 16 | 3 | 6 | 9 |
| 32 | 3 | 6 | 8 |
| 64 | 3 | 6 | 6 |
| 128 | 4 | 5 | 6 |
| 256 | 3 | 4 | 6 |
| 512 | 4 | 5 | 6 |
| 1024 | 4 | 5 | — |
| 2048 | 4 | 5 | — |

A dash marks an untested case. [The witnesses](results.txt) list
$K$, $d$, the support size and signed column numbers. For example
the four entries at $K=256,d=1$ are $[361]-[293]+[294]-[414]$.
Here is that calculation with each weighted entry reduced modulo
$65536$.

| Signed column | $y_na_n$ | $y_na_{n+1}$ | $y_nW(n)$ |
|---:|---:|---:|---:|
| 361 | 171 | 90 | 19852 |
| −293 | −146 | −42 | −19528 |
| 294 | 42 | 116 | 39156 |
| −414 | −66 | −164 | −6712 |
| **Total** | **1** | **0** | **32768** |

At each of $K=512,1024,2048$ the first two minima were 4 and 5.
The last four tested depths for $d=2$ all required six terms.
These are finite results. A bound of $d+4$ at unbounded depths
for even one fixed $d$ would suffice for the
[irrationality test](../../sparse-halfway.md).

## Reproduction

From this directory run

```sh
c++ -O3 -std=c++17 unit_halfway.cpp -o unit_halfway
{
  ./unit_halfway 0 9 16 32 64 128 256 512 1024 2048
  ./unit_halfway 1 9 16 32 64 128 256 512 1024 2048
  ./unit_halfway 2 9 16 32 64 128 256 512
} | cmp - results.txt
python3 -B check.py
```

The arguments are the number of zero shifts, support cutoff and
one or more depths. If no witness is found up to the cutoff, the
third output field is a lower bound of the form `>cutoff`. The program stops
with an error if a packed field or one slice exceeds its limit.
The hash table is capped at 256 MiB.

## Why the search is exhaustive

The C++ program tries support sizes $m$ in increasing order.
Order the columns with odd $a_n$ first, then increasing $n$
within each parity. A solution starts with an odd column since
$F_0$ is odd. For $m\ge2$ split the ordered support after
$\lceil m/2\rceil$ positions, calling the two lists prefix and
suffix. Require the first coefficient in the suffix to be $+1$,
trying both $F_0=1$ and $F_0=-1$. Negating an entire vector
preserves the halfway congruence and zero shifts, so this
normalization loses no solution. The one-term case is direct.

In each band of first suffix indices, enumerate all signed
suffixes with this normalization. For each sum store a suffix
whose first index is largest, by visiting those indices in
decreasing order. If any suffix in that band is compatible
with a particular prefix, the stored one is also compatible,
since its first index is still after the prefix. The prefix
search tries every possible signed prefix admitting a suffix
in this band and checks the complementary sum. The bands cover
all possible first suffix indices.

Each sum uses $\log_2(K^2)$ bits for the weighted residue.
Each $F_j$ is packed modulo a power of two strictly greater than
$m(K+2)+1$, the largest possible absolute target error since
$d\le2$. Equality of packed complements therefore tests the
integer equations exactly. The table compares full keys, with
linear probing for hash collisions. The program rechecks each
witness directly.

The separate Python check uses gcd counts for the totients and
an untruncated weighted sum for every witness. For $K\le64$ it
also rules out smaller supports independently by enumerating
signed halves in natural order, retaining all support masks and
checking disjointness. Larger-depth lower bounds rely on the
exhaustive C++ search.
