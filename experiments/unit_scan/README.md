# Consecutive-depth scan of the halfway residue

The [power-of-two search](../unit_halfway/README.md) extends to
all integer depths $K$ in the ranges below. Write $a_n=\varphi(n)/2$
and $M=2^{\lfloor2\log_2 K\rfloor}$, the largest power of two
at most $K^2$. Here $s_d(K)$ is the smallest support of a ternary
vector on $K+3\le n\le2K+2$ with
$$
 F_j=\sum_n y_n a_{n+j},\qquad
 F_0=1,\quad F_1=\cdots=F_d=0,\qquad
 \sum_{j=1}^K2^{K-j}F_j\equiv M/2\pmod M .
$$
The row $d=0$ prescribes just the first coordinate and the
weighted congruence. The [sparse halfway criterion](../../sparse-halfway.md)
also permits prescribing a growing number of early shifts.

## Counts of depths by minimum support

| $d$ | Last $K$ | Below $d+4$ | Exactly $d+4$ | Above $d+4$ | No solution |
|---:|---:|---:|---:|---:|---:|
| 0 | 2048 | 833 | 1208 | 2 | 2 |
| 1 | 1024 | 394 | 594 | 26 | 7 |
| 2 | 256 | 6 | 202 | 35 | 10 |

Each interval starts at $K=4$ and includes its last depth.
A depth in the last column has no solution even when all $K$
columns are allowed. Every other minimum is exact.
[Detailed counts](counts.txt) give dyadic ranges and all exceptions.

The bound $s_d(K)\le d+4$ holds throughout the final sampled
ranges $9\le K\le2048$ for $d=0$, $73\le K\le1024$ for $d=1$
and $105\le K\le256$ for $d=2$. In each case it fails immediately
before the displayed range. Of the 152 common depths from 105
through 256, exactly 58 have $(s_0,s_1,s_2)=(4,5,6)$. These finite
observations give no bound at unbounded depths.

For $d=2$ the six depths below the proposed bound are
$163,165,207,208,239,251$. Each requires five terms except $K=165$, where
the same minimum of four works for all three choices of $d$.

As an example take $K=165$, $d=2$, $M=16384$.
The four columns below attain the minimum. Each weighted entry
uses the signed representative obtained after reducing its
unsigned column modulo $M$.

| Signed column | $y_na_n$ | $y_na_{n+1}$ | $y_na_{n+2}$ | $y_nW(n)$ |
|---:|---:|---:|---:|---:|
| −179 | −89 | −24 | −90 | −9346 |
| 215 | 84 | 36 | 90 | 16154 |
| 226 | 56 | 113 | 36 | 7672 |
| −250 | −50 | −125 | −36 | −6288 |
| **Total** | **1** | **0** | **0** | **8192** |

## Reproduction

Run the following in this directory. The C++ CLI arguments are
$d$, support cutoff, first depth and last depth. The files for
[$d=0$](results0.txt), [$d=1$](results1.txt), [$d=2$](results2.txt)
give $K,d,M,s_d(K)$ and signed absolute column numbers in that order.

```sh
c++ -O3 -std=c++17 scan.cpp -o scan
for d in 0 1 2; do
  case "$d" in
    0) end=2048 ;;
    1) end=1024 ;;
    2) end=256 ;;
  esac
  {
    ./scan "$d" 16 4 16
    ./scan "$d" 10 17 "$end"
  } | cmp - "results$d.txt"
done
python3 -B check.py | cmp - counts.txt
```

A strict lower bound such as `>5` means every support up to the
cutoff was exhausted. The search reports `none` only when the
cutoff covers the whole interval. The program exits with an error
if a packed field or table slice would exceed its limits.
The largest table has $2^{24}$ entries of 16 bytes, or 256 MiB.
The largest observed resident set was about 274 MB in the $d=2$
scan.

## Why the minima are exact

Each depth uses a totient sieve, and each weighted residue is
computed by $K$ doublings and additions. We compute $M$ from the
bit length of $K^2$. The independent bit width for a column
index comes from $K-1$. This distinction matters between powers
of two.

For each support size $m$ in increasing order, put the columns
with odd $a_n$ first in a fixed order. Every valid vector starts
on such a column since $F_0$ is odd. The order within these
parity classes only affects which witness is returned. For $m\ge2$,
split each ordered support into a prefix of size $\lceil m/2\rceil$
and a suffix of size $\lfloor m/2\rfloor$. Give the first suffix
term positive sign and try both $F_0=1$ and $F_0=-1$.
Overall negation preserves the midpoint residue and the zero
shifts. Size one is tested directly.

Partition possible first suffix indices into contiguous bands.
Within a band enumerate all suffixes in decreasing order of their
first index and store the first suffix per sum. Its first index
is maximal. Hence if any suffix with this sum in the band can
follow a prefix, the stored one can also follow it. Enumerate
all prefixes ending before the largest possible first index
in the band and check the stored complementary sum and ordering.
If no odd columns remain and the partial pairing is even, reject
the prefix. At $d=0,m=4$ a short final band is tried first for
speed. If it fails all other bands are still searched.

Each early coordinate is packed modulo a power of two strictly
larger than $m(K+2)+1$, an upper bound on its absolute target
error for $0\le d\le2$. Thus testing the packed complement enforces
integer equality. Hash collisions are resolved by linear probing
and full-key comparison. All witnesses are checked directly.
The separate Python verifier uses gcd counts for the totients
and full integer weighted sums. For $4\le K\le20$ it also
recomputes the minima independently by splitting the index
interval in half and trying all three coefficient choices at
each position. For larger $K$ the lower bounds rely on the
exhaustive C++ search.
