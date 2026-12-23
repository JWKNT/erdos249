# Exact drops from four to two to one

At depth $K$ start the columns at $K+3$, impose the exact weighted
equation and require an odd current pairing. For the following
selected instances the global minimum peak coefficients are
**$4,2,1$** at the three consecutive widths shown. In each row all
three witnesses have the same binary moment $U=\sum_i2^i y_i$.
Their current pairings can differ. The odd numerator $p$ in the
[shortening theorem](../folding.md) agrees within each row because
$|2^{K+2}US-p|\le 2^{-K}4m(2K+m+4)/2<1$ by the second tail
sum and $\varphi(n)\le n$.

| $K$ | Width at 4 | Width at 2 | Width at 1 | $U/2^h$ |
|---:|---:|---:|---:|---:|
| 256 | 239 | 240 | 241 | 3.740419 |
| 575 | 556 | 557 | 558 | 3.200047 |
| 1049 | 1028 | 1029 | 1030 | 3.507171 |
| 2086 | 2062 | 2063 | 2064 | 3.322898 |
| 4121 | 4096 | 4097 | 4098 | 3.654484 |
| 8307 | 8279 | 8280 | 8281 | 3.446783 |
| 16420 | 16390 | 16391 | 16392 | 3.744527 |
| 32891 | 32860 | 32861 | 32862 | 3.738274 |
| 65630 | 65597 | 65598 | 65599 | 3.933231 |

Here $h$ is the first width in the row, $m=h+2$ the last. The
[shortening theorem](../folding.md) explains the role of the moment
in forcing these heights for its own pair. A separate exclusion of
competitors proves global optimality in each row. The first drop
has size two in the [bounded absolute drop criterion](../target-step.md#4-a-bounded-absolute-drop).
We searched near powers of two for suitable moments and few
competitors. The table does not give a sampling frequency or
prove recurrence.

## 1. Constructing the vectors

We used [the scalar search](scalar.py) for ternary vectors with
$3(2^h-1)<U\le4(2^h-1)$. To shorten by $s=1,2$ columns, set
$D=2^s$. Keep the longest low prefix of the ternary expansion
for which the remaining moment can be represented by the shorter
suffix at height $D$. Rewrite the suffix from the top, rounding
the remaining moment divided by the current power of two to the
nearest integer and clipping to $[-D,D]$. This preserves $U$.

Write $a_i=\varphi(K+3+i)/2$ in local coordinates.
For two vectors of the same moment the difference, padding with
zeros, has the form $\Delta y_i=c_i-2c_{i+1}$ where $c_0=c_m=0$.
Thus to recover the two projected endpoint sums it suffices to
undo the change $\sum_{i=1}^{m-1}c_i(a_i,a_{i+K})$. Each unit
change to $c_i$ changes only digits $i-1,i$. We matched sums of
disjoint allowed moves using [the subset repair search](scalar.py).
The saved ternary vector and the final changes suffice to check
the result, independently of the search.

## 2. Ruling out every better vector

Use [the common finite truncation](minwidth.md#2-a-necessary-approximation-on-a-finite-interval)
at $m+K$ terms for all three widths. In that notation,
$$
 d=2^{m+K-1},\qquad Q=\sum_{i<m+K}2^{m+K-1-i}a_i,\qquad
 s_i=\sum_{l=1}^{m+K-1-i}2^{-l}a_{i+l}.
$$
Any witness has integers $U,p$, $p$ odd, with
$$
 r=UQ-pd,\qquad \sum_i y_i s_i=r/d,\qquad
 \sum_i y_i s_{i+K}=2^K r/d.
$$
Put $b_i=\lfloor 2^{32}s_i\rfloor$,
$w_i=8 b_{i+K}-13 b_i$ and $T=2^{32}(8\cdot 2^K-13)$.
For a witness at width $l$ and cap $D$,
$$
 \left|\sum_{i<l} w_i y_i-T r/d\right|\le21 D l.
$$
We need to rule out $(l,D)=(h,3),(h+1,1)$.
Up to sign both lie in
$$
 0\le U\le3(2^h-1),\qquad
 |r|\le\frac{3d}{T}\left(\sum_{i<m}|w_i|+21m\right).
$$
The second bound is checked to be less than $d$, so $U=0$ is
impossible even at cap three. The existing
[rectangle enumeration](minwidth.py) covers positive $U\le2^m-1$,
a superset of the required interval. Check the tighter bounds
on $U$ at each cap. For any surviving pair maximize the score
with weights $\operatorname{sgn}(r)w_i$, cap $D$ and specified
moment by [compressed package-merge](rounding.md#2-the-integer-obstruction-in-quadratic-time).
For $r=0$ the code takes positive sign. In all cases the maximum
plus $21Dl$ falls strictly below $T|r|/d$ or there were no
surviving pairs. This excludes both better heights. Height zero
cannot give an odd pairing.

## 3. Reproduction

Run `python3 -B experiments/folding.py` from the repository root.
The [verifier](folding.py) uses standard Python with assertions
enabled. In [the data](fold_vectors.jsonl) the string encodes
the ternary vector by adding one to each digit, in increasing
column order. The other fields list replacements after deleting
the final one or two digits. The script recomputes the totients
using the divisor-sum identity, checks the three moments, peaks,
odd pairings and weighted sums, and runs the lower-bound checks.
The displayed ratios are rounded for readability.
