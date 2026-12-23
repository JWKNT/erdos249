# Which prime anchors work?

Use the [three-column search](midpoints.md#requiring-a-prime-anchor).
For a prime $p\equiv3\bmod4$ in $[K+3,2K+2]$ keep the term
$+W_K(p)$ fixed. Allow up to two more signed columns with
even $a_n=\varphi(n)/2$. Test the midpoint modulo every
$2^m$, $1\le m\le d=\lfloor2\log_2 K\rfloor$.
The two additional terms can change with $m$.

This time we tested **every** such prime, including after
finding a successful one. The [results](anchor_scan.tsv)
cover the eleven powers of two $K=128,\ldots,131072$ and
11,511 anchors. We group them by $v=v_2(W_K(p))$, capped at
$d$ and pooled from five onward. The current entry $a_p$ is
odd in **every** group.

At $K=131072$ the split is as follows. A hit is one choice
of the up to two extra signed columns, ignoring their order.

| $v$ | Anchors | Hits at 34 bits | Predicted mean total | Anchors missing 34 bits | Anchors covering all 34 precisions |
|---:|---:|---:|---:|---:|---:|
| 0 | 564 | 200 | 214 | 402 | 62 |
| 1 | 456 | 948 | 947 | 57 | 395 |
| 2 | 1,826 | 6,868 | 6,836 | 41 | 1,784 |
| 3 | 1,193 | 5,410 | 5,498 | 22 | 1,171 |
| 4 | 677 | 3,162 | 3,149 | 7 | 670 |
| $\ge5$ | 655 | 3,150 | 3,047 | 8 | 647 |

Thus only $62/564$ anchors of valuation zero work throughout,
compared with $4272/4351$ of valuation at least two. There
is a simple necessary constraint. To reach a midpoint at
$m\ge v+2$, some extra term must have valuation at most $v$.
For $v=0$ and $K$ a power of two, the endpoint $K+p$ has
odd $a_{K+p}$ and must itself be a power of a prime
$3\bmod4$. One extra endpoint has to have odd half-totient too.

## Counting the available pairs

Let $M=2^d$, $D=64$, and let $C(r)$ count signed sums of
up to two distinct even-current columns, including the empty
sum, whose labels total $r\bmod D$. We predict the total
number of hits in each group by adding
$$
                      \lambda_p=\frac{D}{M}C(-W_K(p))
$$
over its anchors. This is the exact mean for a model keeping
the six low bits fixed and drawing independent uniform
higher bits for each label. Each eligible choice has probability
$D/M$ by the independent anchor. It is also the mean for the
overlapping digit-window comparison with the same low bits.
Both models require a separate argument to infer anything at
the actual series. The table also includes $\sum_p e^{-\lambda_p}$
as a Poisson estimate of the number of anchors missing the top
precision. This last estimate is heuristic. Choices for a
single anchor share terms.

## Reproduction

Run from the repository root with C++17 and Python 3.

~~~sh
mkdir -p scratch
c++ -std=c++17 -O3 -Wall -Wextra -pedantic experiments/support/anchor_scan.cpp -o scratch/anchor_scan
scratch/anchor_scan 7 17 > scratch/anchor_scan.tsv
python3 -B experiments/support/anchor_scan.py scratch/anchor_scan.tsv
~~~

The [scanner](anchor_scan.cpp) uses the
[same bucket search](midpoint_search.hpp), counting every
solution at the top precision once. Its full output has SHA-256
`94f77894af5ec7c12e8de299150fc69c5e1d29712cf8870bffb6b04c1d4298dd`.
The [audit](anchor_scan.py) checks all anchor labels by direct
summation with trial division, forms the counts $C$ independently
by discrete convolution with the two same-position choices
subtracted per signed term, and checks the full hit counts and
all precision masks by exhaustive enumeration through $K=512$.
