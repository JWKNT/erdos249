# How many columns cover every residue?

For $K=2^\ell$ work with [the signed columns](sharp.md) at
$n=K+3,\ldots,2K+2$. Call $n$ odd or even according to the parity
of $a_n=\varphi(n)/2$. Each representation here uses **one odd
column** with sign $\pm1$ and up to two distinct even columns
with signs $\pm1$. The odd column is called the anchor.

**Quadratic modulus.** At each of the 12 tested powers of two
$16\le K\le32768$, the worst residue modulo $K^2$ needs exactly
**three** columns for odd pairing. The upper bound uses just one
odd entry. The lower bound also applies if any odd number of odd
entries is allowed, since a set of size at most two with odd
pairing necessarily contains exactly one odd entry.

| $K$ | Bits at $K^2$ | Residues covered by at most two | First odd anchors sufficient for three | Bits covered by two | Bits with one fixed positive anchor and up to two even terms |
|---:|---:|---:|---:|---:|---:|
| 256 | 16 | 25,241 | 7 | 11 | 12 |
| 512 | 18 | 88,956 | 10 | 12 | 14 |
| 1,024 | 20 | 323,456 | 6 | 14 | 15 |
| 2,048 | 22 | 1,190,530 | 6 | 15 | 17 |
| 4,096 | 24 | 4,419,911 | 11 | 17 | 19 |
| 8,192 | 26 | 16,445,587 | 14 | 19 | 20 |
| 16,384 | 28 | 61,796,779 | 11 | 20 | 23 |
| 32,768 | 30 | 231,900,675 | 7 | 22 | 24 |

The anchor count is the shortest successful **prefix in column order**
when either sign is allowed. The last two columns are the largest
precisions up to $2\ell$ giving full coverage. See the
[complete counts](quadratic.tsv).

**Smaller modulus.** At $m=\lfloor3\ell/2\rfloor$, every tested
$K=2^\ell$ from 16 through 131,072 gives all residues with **any
one fixed positive odd anchor** and up to two even terms. At
$K=8192$ two signed columns without the fixed anchor already cover
everything, but at 16,384 they miss four residues. They cover
everything at 32,768, 65,536 and 131,072. See the
[shorter scan](short.tsv).

All observations are finite. Any proof of bounded support for all
residues with $M/K\to\infty$ at unbounded depths would prove
irrationality by [the midpoint bound](../../halfway.md#1-why-the-midpoint-is-special).

## Reproduction

From this directory, with a C++17 compiler and Python 3.10 or later,

```sh
c++ -O3 -std=c++17 coverage.cpp -o /tmp/erdos249-coverage
/tmp/erdos249-coverage 4 15 > quadratic.tsv
/tmp/erdos249-coverage 4 17 short > short.tsv
python3 -B audit.py
```

[The scanner](coverage.cpp) keeps bitmaps of residues. It computes
the labels by the recurrence $W(n+1)=2W(n)+a_{K+n+1}\bmod M$
starting with the last $m$ terms of the first column. It first
marks all signed odd singletons and odd-even pairs. Separately
form the bitmap $E$ of zero, even singletons and all signed pairs
of **different** even columns. For each odd $n$ include both
circular translates $E\pm W(n)$ until the union covers the group.
A single fixed positive anchor works exactly when $E$ itself
covers the group, since translation is a bijection. Taking the OR
of the two halves of a bitmap reduces the corresponding residue
set by one bit. This gives both precision thresholds exactly.

[The independent audit](audit.py) recomputes totients by direct
gcd counts and each column separately for $K\le256$. It compares
ordinary sets with both scans and checks the common reductions at
all overlapping depths. It also checks the [tail maximum](maximum.py).
