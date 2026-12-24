# Three close endpoints force full order or a single rational value

Let $a_n=\varphi(n)/2$ and $S=\sum_{n\ge1}2^{-n}\varphi(n)$.
Use
$$
 \begin{aligned}
 s_i&=\sum_{v\ge1}2^{-v}a_{i+v},\qquad
 P_i=\sum_{j=3}^i2^{i-j}a_j,\qquad A_k(i)=P_i\bmod 2^k,\\
 U(i,j)&=\frac{P_j-2^{j-i}P_i}{2^{j-i}-1},\qquad
 Q(i,j)=\operatorname{den} U(i,j)\quad (i<j).
 \end{aligned}
$$
The numerator defining $U$ uses just the $j-i$ terms after $i$.
Call the pair **full order** if $Q>1$ and the order of two modulo
$Q$ equals the gap $j-i$. We treat $Q=1$ as failing this test.
Two different full-order gaps on sufficiently close pairs at
unbounded scales would prove irrationality by the
[two-gap criterion](large-odd-pairs.md#6-a-concrete-target-using-two-gaps).

## 1. The triangle theorem

Choose any $i<j<l$ with a common label $A_k$, including $k=0$.
Suppose the three tails have diameter **strictly below $2^k$**.
If none of the three pairs has full order, then
$$
                    U(i,j)=U(i,l)=U(j,l).                     \tag{1}
$$
Equivalently, the three points $(2^v,P_v)$ are collinear.
In particular the tails at those three positions are either
identical or strictly monotone with
$$
        (2^{l-i}-1)(s_j-s_i)=(2^{j-i}-1)(s_l-s_i).
$$
The statement is finite and unconditional. It uses integrality
and the doubling recurrence. Multiplicativity enters when
supplying the close endpoints and controlling the gaps.

### The determinant

Write $d=j-i$, $e=l-j$, $N=d+e$, $J_n=2^n-1$ and
$$
          W=J_N(P_j-P_i)-J_d(P_l-P_i).
$$
Since $P_v+s_v$ doubles at every step, $P$ can be replaced by
$-s$ here. The ratio $J_d/J_N$ lies between zero and one.
Hence $|W|/J_N$ is the distance of $s_j$ from a convex
combination of $s_i,s_l$. Consequently
$$
                 |W|<2^k J_N,\qquad 2^k\mid W .               \tag{2}
$$

Use the three indexed gaps $d,e,N$ separately even when $d=e$.
For an edge of gap $n>1$ failing full order, its denominator
divides $2^{n/p_n}-1$ for some prime $p_n\mid n$. This also
works for denominator one. Thus the odd number
$$
          M_n=\frac{2^n-1}{2^{n/p_n}-1}
$$
divides both $J_n$ and the corresponding prefix difference,
since $P_b-P_a=J_n(P_a+U(a,b))$ at that edge. Set $M_1=1$.

**The product of any two** of the three numbers $M_n$ divides
$W$. For the two edges at $i$ this follows from the displayed
formula. For the other choices use the two expressions
$$
 \begin{aligned}
 W&=2^dJ_e(P_j-P_i)-J_d(P_l-P_j)\\
  &=2^dJ_e(P_l-P_i)-J_N(P_l-P_j).
 \end{aligned}
$$
Their pairwise products have least common multiple
$$
              F=\frac{M_dM_eM_N}{\gcd(M_d,M_e,M_N)}.           \tag{3}
$$
Indeed, at each prime take the two largest valuations.
Section 2 proves $F\ge J_N$. As $F$ is odd, (2) forces $W=0$.
This proves (1). The common value is minus the intercept
of the line. The assertion for the tails follows by subtracting
that line from $P_v+s_v$.

## 2. The size of the common multiple

We prove $F\ge 2^N$ except when $d=e=1$, in which case
$F=3$. Put $h=\gcd(d,e)$ and $G=\gcd(M_d,M_e,M_N)$.
We have $G\mid 2^h-1$. For $n>1$,
$$
        M_n\ge 2^{n/2}2^{n(1/2-1/p_n)} .
$$
The three factors $2^{n/2}$ give exactly $2^N$. Each odd
choice of $p_n$ supplies an additional factor at least $2^{n/6}$.

If one gap is one and the other exceeds one, $G=1$. Of the
two remaining lengths one is odd and at least three. Its extra
factor pays for the missing $2^{1/2}$. Assume from now on
that all lengths are at least two.

If all three primes are odd and $N\ge3h$, the extra factor
is at least $2^{N/3}\ge2^h$. For $N<3h$ we have $d=e=h$.
Cancel $G$ against one of these two factors. The others give
at least $2^{2h/3}2^{4h/3}=2^N$.

Call a length with $p_n=2$ a half-period case. We may now
suppose at least one occurs and $G>1$. For any such length,
$$
          2^{n/2}\equiv-1\pmod G,\qquad 2^h\equiv1\pmod G .
$$
Thus $n/h$ is odd, $h$ is even and $G\mid2^{h/2}+1$.
Exactly two of $d/h,e/h,N/h$ are odd, so there can be at
most two half-period cases.

Let $T$ be the sum of lengths with odd $p_n$. If $T\ge4h$,
then $2^{T/6}\ge 2^{h/2}+1$ for even $h\ge4$. For $h=2$
each length with odd $p_n$ is at least $3h$, and at least
$6h$ if its quotient by $h$ is even. Thus $T\ge6h$ in that
case, again sufficient.

For $T<4h$ use the following elementary reduction. For any
odd prime $p$, integer $x>1$ and $a=2$ or $4$,
$$
  \sum_{j=0}^{p-1}x^{aj}
     \equiv\sum_{j=0}^{p-1}(-x)^j=\frac{x^p+1}{x+1}
                    \pmod{x^p+1}.
$$
Indeed the exponents $aj$ permute the residues modulo $p$.
Since $aj$ is even, the quotient upon division by $p$ has
the parity of the remainder.

* With one half-period case, the other quotients by $h$
  are odd and even, so they must be one and two. Put
  $p=p_h$ for the odd choice on length $h$ and
  $x=2^{h/(2p)}$. Then $G$ divides both $x^p+1$ and
  $M_h=\sum_{j=0}^{p-1}x^{2j}$. The reduction gives
  $G\le(x^p+1)/(x+1)<2^{h/2}$, covered by $2^{T/6}$.
* With two half-period cases the remaining length is $2h$.
  Write $p=p_{2h}$, so $p$ is odd and divides $h$. Put
  $x=2^{h/(2p)}$. Then $G$ divides $x^p+1$ and
  $M_{2h}=\sum_{j=0}^{p-1}x^{4j}$. Hence
  $$
          G\le (x^p+1)/(x+1)<x^{p-1}
                  \le 2^{2h(1/2-1/p)}
  $$
  since $p\ge3$. This too is covered by the extra factor.

This completes the size estimate.

## 3. One failure forces many different full-order gaps

Take $m$ endpoints with common $A_k$ and tail diameter below
$2^k$. Let $r$ be the number of **distinct gaps** represented
by at least one full-order pair inside this set. If the points
$(2^i,P_i)$ are not all on a line, then
$$
                         3r\ge m-2 .                          \tag{4}
$$
If they are on a line, all pairs have the same $U$, so $r\le1$.
In particular for $m\ge6$ the two possibilities are disjoint.

To prove (4), let $i$ be the earliest endpoint. It has at most
$r$ full-order partners. Group its remaining partners by the
line they form with $i$. If there are two or more groups, split
the groups into two nonempty collections with index sets
$A,B$. Every pair across $A,B$ has full order by Section 1.
The signed differences $A-B$ have at least $|A|+|B|-1$ distinct
values by first increasing the element of $A$ and then
decreasing the element of $B$. Passing to absolute differences
loses a factor of at most two. Thus $2r\ge m-r-2$.

If there is just one group we have a line through at least
$m-r$ endpoints. Any endpoint off that line has at most two
partners on it failing full order. Indeed, any two such
partners form a full-order pair by Section 1. All full-order
pairs on the line have one fixed gap, since their denominators
are identical. Three distinct integers cannot have all mutual
distances equal. At most two positions can be at each distance
from the off-line endpoint, giving $2r\ge m-r-2$ again.
If there are no groups then $r=m-1$.

### Exact extraction on a noncollinear triple

One can use the determinant directly, without computing orders.
Let $V$ be the actual diameter of the three tails. For $W\ne0$
in Section 1 we have $|W|\le(2^N-1)V$. Thus at least one of
the two pairs from $i$ splits at its first differing bit $m_0$
with
$$
        k<m_0\le1+v_2(W)\le 1+N+\log_2 V,\qquad
        |s_a-s_b|/2^{m_0}\le V/2^{k+1}
$$
for the selected pair $a,b$. Indeed if both prefix differences
were divisible by $2^{1+v_2(W)}$ the determinant would be as
well. The determinant itself can be computed using just the
terms from $i+1$ through $l$, by replacing each $P_v$ by
$P_v-2^{v-i}P_i$.

For endpoints in $[2.4X,2.7X]$ and $k=O(\ln X)$ this bound
on $m_0$ is below $X$ for large $X$. The
[two-position sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/\ln X$ legal depths $K$ with
$a_{a-K}-a_{b-K}$ odd. With coefficients $+1,-1$ the weighted
difference is $2^{m_0-1}\bmod 2^{m_0}$. In particular,
noncollinear triples at unbounded scales with $V/2^k\to0$
would suffice for irrationality. The full-order pair furnished
by Section 1 need not be the pair selected by this valuation
argument.

## 4. Checking all triples in the finite bins

The [program](experiments/adjacent/three_close.py) first checks
the size estimate for every $1\le d\le e\le350$ and every
permitted choice of prime at each indexed gap. All 505,059
checks passed.

For $X=2^j$, $14\le j\le19$, use all endpoints in
$[2.4X,2.7X]$. Group by $A_3$ and the bin containing the first
128 terms of the tail. For each of two bin widths use **all**
triples from every bin of size at least three. The true diameter
is bounded by the observed one plus $2^{-128}(i_{\max}+130)/2$.
Here are the totals over the six [recorded scales](experiments/adjacent/three_close.tsv).

| Width | Bins with at least three | Bins with at least six | Pairs of full order | Triples with nonzero determinant |
|---|---:|---:|---:|---:|
| $1/4$ | 257 | 0 | 799 / 799 | 287 / 287 |
| $2$ | 11,186 | 48 | 41,857 / 41,858 | 20,471 / 20,471 |

Pairs can occur in several triples and the two samples overlap.
To test an edge at gap $g$, reduce the numerator of $U$ modulo
$2^g-1$. A zero residue gives denominator one. Otherwise full
order fails precisely if a cyclic rotation by $g/p$ bits fixes
this residue for some prime $p\mid g$. This follows because the
rotation multiplies by $2^{g/p}$ modulo $2^g-1$. The program also
checks the reduced denominator directly at gaps below 1024.

The code checks (4) in each bin and extracts a midpoint from
each nonzero determinant. It tests all three edges through
$1+v_2(W)$. The last five columns give the best normalized
upper bound among these splits, rounded up in $10^{-9}$ units, its
endpoints, level and a verified depth with odd pairing.
For instance $X=2^{19}$, $i=1314797$, $j=1364023$,
$m_0=4$ and $K=524338$ give a normalized error less than
$8.07\cdot10^{-7}$. The finite calculations give no proof
that a nonzero determinant persists at unbounded scales.

Run from `experiments/adjacent`.

```sh
python3 -B three_close.py > /tmp/three_close.tsv
cmp /tmp/three_close.tsv three_close.tsv
```
