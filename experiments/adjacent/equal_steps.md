# When two consecutive depths have the same small normalized error

Let $a_i=\varphi(i)/2$, $P_i=2P_{i-1}+a_i$ from $P_2=0$
and $s_i=\sum_{l\ge1}2^{-l}a_{i+l}$. For endpoints $i<k$
write $p=P_i-P_k$, $t=s_i-s_k$ and add a prime to denote
both endpoints advanced by one step. Then
$$
     p'=2p+c,\qquad t'=2t-c,\qquad c=a_{i+1}-a_{k+1}.
$$

**Exact reduction.** Suppose the midpoint levels are $m,m+1$
at the two depths, so $v_2(p)=m-1$ and $v_2(p')=m$.
Then $2^{m+1}\mid c$ since the odd parts of $p',2p$ cancel.
If both normalized errors $|t|/2^m,|t'|/2^{m+1}$ are strictly
below $1/2$, we have $|c|<2^{m+1}$. Thus
$$
                      \varphi(i+1)=\varphi(k+1).
$$
Conversely this equality makes the second level exactly
one higher and preserves the normalized error **exactly**.
For fixed positions and odd pairing at both depths this
reduces the entire search below $1/2$ to the equal-totient
pairs. The argument also works with fixed integer weights,
using the corresponding weighted equality.

The [infinite construction](../../equal-split.md) forces the first split
and the equality on the same pair, with a weaker error estimate.
The small normalized errors below remain experimental.

## Results

Take $X=2^j$, $11\le j\le24$. Test all $X\le i<k<5X/4$
with equal next totients. The first level must satisfy
$1\le m\le j$. Of 160,626,618 pairs, 160,626,559 split by
the cap, 18,191 had normalized error below $1/2$ and 2,067
had error below $1/j$. The [full list of hits](equal_steps_hits.tsv) includes a legal
depth with verified odd pairing for every pair below $1/j$.
At **all fourteen scales** the best bound was below $1/j$
and had a legal starting depth with odd pairing.

The [best rows](equal_steps.tsv) include

| $j$ | $i$ | $k$ | $K$ | Levels | Common totient | Normalized error below |
|---:|---:|---:|---:|---:|---:|---:|
| 17 | 139940 | 141026 | 47013 | 5, 6 | 90720 | 0.00015586 |
| 22 | 4757037 | 4870893 | 1623638 | 22, 23 | 1995840 | 0.00001956 |
| 24 | 19342415 | 19427051 | 6475696 | 8, 9 | 6272640 | 0.00002565 |

At $j=22$ the positions are $3{,}133{,}399$ and
$3{,}247{,}255$ with weights $+1,-1$. The first absolute
error is about $82.008$. At $j=24$ the first absolute error
is below $0.006565$. The similar normalized errors come
from very different levels.

## Beyond the original cap

Only 59 of the pairs agreed through all $j$ bits. We checked
[all 59](equal_steps_high.tsv) through 64 bits. They all split
by $j+5$, and **all 59** have normalized error below $1/j$ at
both depths with a checked odd pairing. This raises the total
from 2,067 to **2,126** when the initial cap is removed. The
best of these additional rows is at $X=2^{23}$ with
$i=9{,}722{,}285$, $k=9{,}866{,}555$, $K=3{,}288{,}882$
and levels 27 and 28. Its normalized error is below $0.00004256$.

A sufficient test using integer data alone would be to find
equal next totients and finite first split levels with
$m-j\to\infty$ at unbounded scales, with $m\le X/4$. Indeed
$|s_i-s_k|<X$ gives normalized error below $2^{j-m}$.
The observed excess levels are bounded in this finite scan.

## Extending one more depth

Exactly two of the checked patterns extend to three depths,
counting overlapping pairs only once. Each row below uses the
same two current positions throughout, with $X=2^{14}$.

| Positions | Starting depth | Levels | Equal totient values at the two steps | Normalized error below |
|---|---:|---|---|---:|
| 11003, 11039 | 5538 | 5, 6, 7 | 5508, 16240 | 0.039490 |
| 11863, 13255 | 6643 | 7, 8, 9 | 11880, 7920 | 0.050886 |

This follows the same reduction. A run of $h+1$ depths with
successive unit gains and normalized errors below $1/2$
requires $h$ exact equalities between the incoming totients.
They also suffice once the first midpoint and error hold.

## Removing the common multiplier

Write $i+1=gu$, $k+1=gv$ with $(u,v)=1$. Among the 2,126
hits only 16 have $v\le64$. Exactly 1,046 still have
$\varphi(u)=\varphi(v)$ after removing $g$. For the other
1,080, the common multiplier is essential to the equality.

Indeed, writing $f(a)=\varphi(a)/a$, equality of the two
original totients gives
$$
 \frac{\varphi(u)}{\varphi(v)}=\frac{f((g,u))}{f((g,v))}.
$$
The two factors on the right have disjoint prime supports
in their Euler products. If either product is nonempty,
the largest prime involved cannot cancel from the quotient
because every numerator $p-1$ is smaller. Hence equality
survives precisely when $(g,uv)=1$.

## Verification

The [scanner](equal_steps.cpp) sieves the totients and keeps
a linked list per common next half-totient. It tests every
unordered pair within each list. The trailing zero count of
the exclusive or of $P_i,P_k\bmod X$ gives $m-1$ if they
differ. A backward update computes the first 64 terms of
$2^{64}s_i$ exactly. The omitted part is in $[0,X]$ since
$s_{i+64}\le(i+66)/2$. Thus an absolute scaled difference
$d$ from these sums has error at most $X$. The saved
$\texttt{upper}=(d+X)2^{j-m}$ is divided by $2^{64+j}$
for a certified normalized upper bound. The assertions
check that no interval straddles either count threshold.
The minima concern these upper bounds.

For each saved row the first current position is prime
$3\bmod4$ and the second has even half-totient. The same
positions remain legal at depth $K+1$. The
[Python checker](check_equal_steps.py) uses the
[trial division routines](check_cross_gain.py) to check
these conditions and both levels, then recomputes 128
terms per endpoint at both depths on all 2,126 hits and
the fourteen best rows. Enumeration is by the
scanner. From this directory run

```sh
clang++ -std=c++17 -O3 -Wall -Wextra equal_steps.cpp -o /tmp/equal_steps
/tmp/equal_steps /tmp/equal_steps_hits.tsv > /tmp/equal_steps.tsv 2> /tmp/equal_steps_high.tsv
cmp /tmp/equal_steps.tsv equal_steps.tsv
cmp /tmp/equal_steps_high.tsv equal_steps_high.tsv
cmp /tmp/equal_steps_hits.tsv equal_steps_hits.tsv
python3 -B check_equal_steps.py
```

The calculation leaves open whether the minimum tends to
zero along any unbounded sequence. The
[large-fiber argument](../../equal-fibers.md) addresses
the supply of close pairs.
