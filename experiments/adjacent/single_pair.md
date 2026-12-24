# A sharp jump on the same two positions

For two centers $n<v$ write $a_i=\varphi(i)/2$ for $i\ge3$,
$P_2=0$, $P_i=2P_{i-1}+a_i$ and $s_i=\sum_{l\ge1}2^{-l}a_{i+l}$.
Take $n-1,v-1$ prime, $\varphi(n)=\varphi(v)$, $m=v_2(v-n)$
and $P_{n-2},P_{v-2}\equiv0\bmod2^m$.

The levels at three consecutive depths on the same two positions
are $m,m+1,t$ with
$$
 t=v_2\big(8(P_{n-1}-P_{v-1})+\varphi(n+1)-\varphi(v+1)\big).
$$
The two terms have valuations $m+2$ and
$\nu=v_2(\varphi(n+1)-\varphi(v+1))$, allowing infinity at zero.
The [construction](../../two-position-drops.md) gives examples of
both strict inequalities at every large scale. The [packing argument](../../tie-density.md) now forces equality
and a prescribed extra jump with the same prime conditions.
The equality case is particularly interesting here. It accounts for 106 of 115 small
errors in the scan, on about a fifth of the candidates.

| Case | Third level | Pairs | Below $1/2$ | Below $1/16$ | Scales with checked odd witness below $1/16$ |
|---|---|---:|---:|---:|---:|
| $\nu<m+2$ | $t=\nu$ | 11,991,547 | 52 | 5 | 3 |
| $\nu>m+2$ | $t=m+2$ | 10,378,162 | 74 | 4 | 4 |
| $\nu=m+2$ | $t>m+2$ | 6,116,380 | 676 | 106 | 13 |

The error is $|s_{n+1}-s_{v+1}|/2^t$. Counts use certified
upper bounds before looking for a legal depth with odd pairing.
The last column uses only the checked witnesses. The third case
has a checked odd example below $1/2$ on all 15 scales. A larger
$t$ directly increases the denominator of the score. The counts
do not establish a corresponding improvement in absolute error.

## A small example

The best upper bound occurred at $n=33332$, $v=33968$,
$K=11325$. Both totients equal 15360 and both predecessors
are prime. The current entries at positions $22006,22642$
are $5501,5660$, with odd difference. The same $+1,-1$ signs
work throughout.

* The levels start at 2 and 3. The next totients are 21600
  and 20592, with difference $1008=16\cdot63$.
* Both contributions have valuation 4. After addition,
  $P_{33333}-P_{33969}\equiv128\bmod256$, giving level **8**.
* At the third depth the certified normalized error is at most
  $10407818390299/144115188075855872<0.00007222$.

Only the third error is this small. The first two normalized
errors are equal by the exact doubling step. A vanishing sequence
of third errors with finite levels on unbounded scales would
suffice for irrationality. For this example alone rationality
with denominator $2^a q$, $q$ odd and $a\le33324$, would imply
$q\ge6924$ by the last paragraph of the construction.

## Reproduction

For each $12\le j\le26$ search $2^{j-1}\le n<v<2^j$,
$5v\le7n$, $1\le m\le16$ and $t\le40$. For odd pairing
try $\lfloor(v+1)/3\rfloor\le K\le\lfloor(n-6)/2\rfloor$,
requiring $a_{n-1-K}$ odd and $a_{v-1-K}$ even. This range keeps
the two positions legal through the third depth. The
[scanner](single_pair.cpp) saves one best qualifying row for each
scale and case, trying depths only when a new best is possible.
It uses unsigned prefixes modulo $2^{64}$. At each center $w$,
retaining 48 terms of $s_{w+1}$ leaves a positive remainder at
most $(w+51)/2^{49}$. The difference needs only the larger of
these two bounds. The comparison of scores uses integer arithmetic.

The [independent check](check_single_pair.py) verifies all 45
[saved examples](single_pair.tsv) by trial division. The count
columns come from rerunning the scanner. The case codes 0, 1, 2
follow the table order.

~~~sh
clang++ -std=c++20 -O3 -Wall -Wextra single_pair.cpp -o /tmp/single_pair
/tmp/single_pair > /tmp/single_pair.tsv
cmp single_pair.tsv /tmp/single_pair.tsv
python3 -B check_single_pair.py
~~~
