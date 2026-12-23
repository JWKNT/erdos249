# Exact minimum cyclic gaps

Use [the binary spacing test](../packing.md), at depth $K$
and width $j=K-\lceil 2\log_2 K\rceil-4$. The minimum gap is
taken over all $2^j$ binary subset sums modulo $2^K$. At each
of the 14 powers of two tested, the minimum is greater than
$1/16$ of the mean gap. This is a finite check. The test for
irrationality requires unbounded depths.

| $K$ | $j$ | Candidate pairs | Minimum gap | Fraction of mean |
|---:|---:|---:|---:|---:|
| 128 | 110 | 3 | 59652 | 0.22755432 |
| 256 | 236 | 4 | 467653 | 0.44598866 |
| 512 | 490 | 2 | 3522763 | 0.83989215 |
| 1024 | 1000 | 4 | 2717048 | 0.16194868 |
| 2048 | 2022 | 3 | 57640133 | 0.85890491 |
| 4096 | 4068 | 3 | 136332975 | 0.50787991 |
| 8192 | 8162 | 3 | 535847029 | 0.49904643 |
| 16384 | 16352 | 3 | 3401478347 | 0.79196839 |
| 32768 | 32734 | 6 | 4644076890 | 0.27032085 |
| 65536 | 65500 | 2 | 7786424799 | 0.11330739 |
| 131072 | 131034 | 3 | 179636191314 | 0.65351266 |
| 262144 | 262104 | 3 | 770462318717 | 0.70073140 |
| 524288 | 524246 | 3 | 1435666174221 | 0.32643269 |
| 1048576 | 1048532 | 4 | 12490356879614 | 0.70999459 |

Run `python3 -B experiments/packing.py` with standard Python.
The [verifier](packing.py) first checks 48 small instances
by sorting all subset sums, computing totients there by direct
gcd counts. It then certifies the table. Only the final display
of the fraction uses floating point.

## 1. A small list of integer pairs

Use the [finite tails](minwidth.md#2-a-necessary-approximation-on-a-finite-interval)
with $a_i=\varphi(K+3+i)/2$ here in local coordinates:
$$
 s_i=\sum_{b=1}^{K+j-1-i}2^{-b}a_{i+b},\quad
 d=2^{K+j-1},\quad Q=\sum_{i=0}^{K+j-1}2^{K+j-1-i} a_i.
$$
Thus $W_i=2^K s_i-s_{K+i}$ and
$s_i\equiv2^i Q/d\pmod1$. Orient any nonzero difference of two
subsets so its ternary digits $y$ have
$U=\sum 2^i y_i>0$. Set $N=2^j$ and $T=2^K/N$. The possible
errors from multiples of $2^K$ are exactly
$$
 E=\frac{r}{2^{j-1}}-\sum_{i<j} y_i s_{K+i},
 \qquad r=UQ-pd,\quad p\in\mathbb Z.
 \tag{1}
$$
In particular each $E$ is integral. A minimum occurs with
$|E|\le T$ by averaging gaps on the circle. Also
$\sum_{i<j}s_{K+i}\le\sum_{i=1}^{j-1}a_{K+i}<T$, the last
inequality checked directly. Hence it suffices to enumerate
$$
   0<U<N,\qquad |r|\le 2d/N,\qquad r\equiv UQ\pmod d.
$$
The verified basis $(b,x),(e,y)$ has absolute determinant $d$,
equal to the index of this congruence. Cramer's rule bounds the
coefficient of the first row in absolute value by
$(N|y|+(2d/N)|e|)/d$, and analogously for the other row.
This enumerates all pairs, without needing any quality guarantee
on the reduction routine.

## 2. Two extremal expansions suffice for the table

For fixed $U$ write its $j$ bits from low to high as $b_i$.
All signed expansions have
$$
 y_i=b_i+c_{i-1}-2c_i,\qquad
 c_{-1}=c_{j-1}=0,\qquad c_i\in\{c_{i-1},b_i\},
$$
as in [the moment hull proof](../ternary-hull.md#1-legal-paths).
Therefore
$$
 E=E_{\rm bits}+\sum_{i<j-1}c_i a_{K+i+1}
$$
using $2s_{K+i}-s_{K+i+1}=a_{K+i+1}$.
The minimum is the ordinary binary expansion. For the maximum,
let $l$ be the first one and $h$ the last zero, using $h=-1$
if there is no zero. The carries can be one exactly on
$l\le i<h$, simultaneously. Indeed a carry needs a one to
start and a later zero to stop, and it can always be kept
between those two choices. This gives the maximum by positivity.

We evaluate $E_{\rm bits}$ exactly by flooring the finite tails
to multiples of $1/M$ for a power of two $M>2j$, then rounding
(1) to the nearest integer. The error is less than $j/M<1/2$.
The backward recursion for the floors is exact, since taking a
floor before division by two cannot affect the outer floor
when the other summand is integral.

For each pair in the table the closed interval from minimum
to maximum $E$ lies on a single side of zero. Its closer endpoint
then gives the least absolute error for that pair. The code checks
this sign hypothesis. If an interval straddles zero the method
would need a further integer test inside it. Taking the smallest
of the certified errors gives the exact cyclic gap.
