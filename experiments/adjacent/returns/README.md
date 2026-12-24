# Exact returns with a nonzero middle increment

[Six prime and almost-prime examples](chen.py) accompany the
[two-position proof](../../../two-unit-return.md#7-finite-examples).
[Two further checks](variable.py) use [varying totients and three
auxiliary primes](../../../chen-variable.md#6-two-finite-checks).
The scan below treats unrestricted centers.

For $9\le j\le21$ take $2^j\le v<n<2^{j+1}$ with $5n\le7v$.
Use $a_i=\varphi(i)/2$, $P_2=0$, $P_i=2P_{i-1}+a_i$ for $i\ge3$
and $s_i=\sum_{l\ge1}2^{-l}a_{i+l}$. Put
$\Delta f_j=f_{n+j}-f_{v+j}$, $M_j=1+v_2(\Delta P_j)$ and
$e_j=\Delta s_j/2^{M_j}$.

We require $2\Delta a_0+\Delta a_1=0$ and $\Delta a_0\ne0$.
Then $M_1=M_{-1}+2$ and $e_1=e_{-1}$, as in the
[exact return construction](../../../exact-returns.md).
A drop means $M_0<M_{-1}$. We allow an earlier equal totient
at $n-g,v-g$ for $1\le g\le8$ and report the least such $g$
when it is required.

Across the 13 intervals there were **7,266,562** nonconstant
returns and 6,316 pairs with both entries equal. Of the
nonconstant returns, 1,471,445 had a drop. Among drops we found

* 1,347 with an earlier equal totient, including 183 at $g=1$,
* 851 with certified $|e_{-1}|<1/16$, including 17 below $1/1024$.

These counts precede the depth check. The table gives the best
results after requiring a depth $K\ge\lfloor n/3\rfloor+6$,
$2K+6\le v$ with $a_{n-1-K}$ odd and $a_{v-1-K}$ even.
This guarantees that the same positions with signs $+1,-1$
are legal throughout depths $K-8$ through $K+2$.

| Mode | Requirement | $(n,v,K)$ | Levels $M_{-1},M_0,M_1$ | Upper bound |
|---|---|---|---|---:|
| 0 | No drop | 104954, 90621, 34994 | 2, 4, 4 | 0.00012548 |
| 1 | Drop | 821538, 590651, 273874 | 7, 4, 9 | 0.000041411 |
| 2 | Drop, minimize worst of all three | 1149, 1101, 390 | 7, 5, 9 | 0.118966 |
| 3 | Drop and earlier equal totient | 38068, 37396, 12700 | 13, 4, 15 | 0.011813 |

Modes 0, 1 and 3 minimize $|e_{-1}|$. Mode 2 also includes
$|e_0|$ in the maximum. This matters because the mode 1 winner
has middle error above 9733. The full mode 3 pattern, starting
one step before its earlier equality, is
$$
  (M_{-5},\ldots,M_1)=(2,3,4,6,13,4,15),\qquad
  (\Delta a_{-4},\ldots,\Delta a_1)=(0,-3840,144,2752,-168,336).
$$
Here $\varphi(38064)=\varphi(37392)=11520$. The earlier equality
gives exact doubling and the last two differences cancel with
their binary weights. The positions are $25367,24695$. These
are finite results. The [six-prime construction](../../../six-prime-return.md)
gives related examples at unbounded scales conditionally.

## Verification

The [scanner](scan.cpp) sorts by $2a_n+a_{n+1}$, then by index.
It scans every pair within a class satisfying the ratio bound.
The [saved rows](scan.tsv) repeat the counts for each mode.
The last three columns, in units of $2^{-100}$, give the
winner's lower and upper score bounds and a lower bound for
any other eligible pair in that row. The scanner can skip the
depth check on a candidate already proved unable to improve
the record. It aborts if a tested level exceeds 52.

For the tail, the backward fixed-point recurrence from
$N=2^{22}+116$ with $T_N=0$ gives
$T_i=\lfloor(T_{i+1}+2^{48}a_{i+1})/2\rfloor$.
The error $2^{48}s_i-T_i$ is nonnegative and less than two
at every tested index. Halving contributes less than one in
total rounding error, and $2^{48+i-N}(N+2)/2<1$ bounds
the omitted tail. Thus expanding the difference interval by
two units suffices. The [separate checker](check.py) uses
trial division, 64 prefix bits and 180 forward terms to
check all 52 witnesses. Competitor bounds and counts come
from the full scan.

~~~sh
clang++ -std=c++17 -O3 -Wall -Wextra scan.cpp -o /tmp/scan-returns
/tmp/scan-returns | cmp - scan.tsv
python3 -B check.py
~~~

## Sign patterns at other equal-totient steps on a fixed pair

The [sign table](signs.tsv) gives examples for
[the nearby returns argument](../../../nearby-returns.md#7-finite-checks).
Each row is an offset $u$ with $\varphi(n+u)=\varphi(v+u)$.
The word lists the signs of $\Delta s_{u+d}$ from $d=-r$ to
$d=r$, where the radius is two or three. Since the signs at
$d=-1,0$ coincide, there are $2^{2r}$ possible words.
The last column gives the smallest midpoint level in that window.

* With $n=2650208$, $v=2648018$, $K=1135193$, positions
  $1515014,1512824$ give levels $18,4,20$ and half-totient
  differences $-53160,106320$ in the two-step return.
  Both endpoint errors have magnitude below $.02113$.
  This pair gives all 16 five-step words on **each** side.
* With $n=2285251$, $v=2285131$, $K=979364$, positions
  $1305886,1305766$ give levels $8,3,10$. This pair gives
  all 64 seven-step words across both sides together.

These are witnesses from a separate search at fixed gaps.
The [checker](check.py) uses integer arithmetic. After summing
80 terms of a signed tail difference at indices $a>b$ and
scaling by $2^{80}$, the remaining difference has magnitude
at most $(a+82)/2$. Every recorded sign survives that bound.
The checker verifies the odd pairing, the full legal depth
range, the equal totients, the exact split levels and coverage.

## Shared prime factors

The [multiplier search](shared.md) isolates four pairs of multipliers
with an exact unit-weight identity and includes two checked unit
examples as well as examples with coefficient magnitudes $(2,3)$
and $(5,4)$. The [verification script](check.py) also checks
the [gap-six family](../../../gap-six.md) and the
[variable-gap family](../../../variable-return.md).
