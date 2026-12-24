# Comparing just the next totient

We tested the [one-step condition](../../one-step-lifts.md) on
two disjoint pairs $(n,v),(y,z)$. In each row both predecessors
are prime, the incoming totients coincide, and there is a common
depth $K$ where the two signs give odd pairing in each row. A
second depth $K_1$ gives odd pairing for the four signs together.
For a test with just two positions throughout see the
[single-pair scan](single_pair.md).

## What was matched

Use $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$, $P_i=2P_{i-1}+a_i$
and $s_i=\sum_{l\ge1}2^{-l}a_{i+l}$. Write $\Delta$ for subtraction
of two rows. At $X=2^j$, $18\le j\le24$, take
$2.4X\le n<v\le2.7X$, and similarly for $y,z$. For $3\le J\le8$
require in each row
$$
 m=v_2(v-n)\le J,\qquad P_{n-2},P_{v-2}\equiv0\pmod{2^m}.
$$
Match $m$ and the two individual labels $P_{n-1},P_{v-1}\bmod2^m$,
then impose
$$
 2^{J+1}\mid\Delta(n-v),\qquad
 2^{J-1}\mid\Delta(P_{n-2}-P_{v-2}).
$$
Put $H=s_{n+1}-s_{v+1}$ and match its 48-term truncation in
bins $[b/16,(b+1)/16)$ for integer $b$. The selection does not
test the value of the next totient difference. It uses no later
marker constraint. Each $H$ has truncation error at most
$(v+51)/2^{49}$. All saved comparisons have certified
$0<|\Delta H|<1/16+2^{-22}$.

Test $C=\Delta(\varphi(n+1)-\varphi(v+1))$. A split means
$2^{J+3}\nmid C$. A low match means $2^{m+3}\mid C$, corresponding
to agreement through the original $m+2$ bits of the half-totient
block. A later split satisfies both conditions.

| $J$ | Comparisons | Split | Low match | Later split | $m\ge2$ | Split with $m\ge2$ |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 312 | 286 | 68 | 42 | 68 | 58 |
| 4 | 78 | 78 | 14 | 14 | 19 | 19 |
| 5 | 25 | 25 | 3 | 3 | 5 | 5 |
| 6 | 8 | 8 | 1 | 1 | 3 | 3 |
| 7 | 1 | 1 | 0 | 0 | 0 | 0 |
| 8 | 0 | 0 | 0 | 0 | 0 | 0 |

There are 312 distinct ordered quadruples. All those at higher
$J$ already occur at $J=3$. The columns do not estimate an
asymptotic probability, and these fixed bin widths do not give a
bound tending to zero.

## Smallest certified normalized error

At $X=2^{23}$ with $J=3,m=1$ we found

| $n$ | $v$ | Common totient | $\varphi(n+1)$ | $\varphi(v+1)$ |
|---:|---:|---:|---:|---:|
| 20,505,128 | 21,614,570 | 8,225,280 | 13,670,084 | 12,409,200 |
| 20,940,612 | 22,579,590 | 5,366,400 | 20,453,580 | 22,495,384 |

Both rows have odd pairing at $K=8388948$. Here
$C=3302688$ has valuation 5. Since
$2\Delta(P_{n+1}-P_{v+1})\equiv C\bmod 64$, the four positions
with signs $+1,-1,-1,+1$ at starting depth $K_1=8388644$ give
odd pairing and a midpoint at level 5 at depth $K_1+2$.
Their normalized error is at most
$$
       \frac{106730468563}{4503599627370496}<0.00002370 .
$$

## Longer blocks in the previous scan

We also rechecked the [859 earlier comparisons](lift_scan.md)
with $d=D+1+m$, taking $J=m+k$ for $k$ additional bits. We used
the two divisibilities on the gap and earlier prefix above. They
make the entire new comparison depend only on the block.
The separate column additionally requires each $P_{w-2}$ to
vanish modulo $2^{J-1}$. The full column requires the old
modulus $2^d$ to exceed $\max(n,v,y,z)+D+2$.

| $k$ | Qualified | Split immediately | Split by $k$ | Separate | Separate and split by $k$ | Full | Full and split by $k$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 361 | 192 | 192 | 356 | 189 | 25 | 17 |
| 2 | 114 | 68 | 81 | 97 | 68 | 8 | 5 |
| 3 | 23 | 14 | 19 | 13 | 9 | 3 | 3 |
| 4 | 10 | 7 | 9 | 2 | 2 | 1 | 1 |
| 5 | 2 | 1 | 2 | 0 | 0 | 0 | 0 |
| 6 | 1 | 1 | 1 | 0 | 0 | 0 | 0 |
| 7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

## Reproduction

The [scanner](one_step_scan.cpp) uses the first qualifying
depth of each type in $[X,\min(X+10000,1.03X)]$, requiring
each desired odd entry to come from a prime $3\bmod4$.
Since $P_{n-2}\equiv0\bmod2^m$, the first label and $m$
determine the other label, and first centers in the two rows
agree modulo four. The [one-step verifier](check_one_step_scan.py)
rechecks every [saved comparison](one_step_scan.tsv) by trial
division. The [longer check](check_longer_lifts.py) reuses
the original rows.

~~~sh
clang++ -std=c++20 -O3 -Wall -Wextra one_step_scan.cpp -o /tmp/one_step_scan
/tmp/one_step_scan > /tmp/one_step_scan.tsv
cmp one_step_scan.tsv /tmp/one_step_scan.tsv
python3 -B check_one_step_scan.py
python3 -B check_lift_scan.py
python3 -B check_longer_lifts.py
~~~
