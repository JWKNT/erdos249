# One odd position with almost every middle level

At every sufficiently large scale $X$, a single positive position
can give a strict drop and exact recovery against different
negative positions at **all but $O(\sqrt{B\ln B})$ of the integer
middle levels from $1$ through $2B$**, where $B=\ln\ln X$.
All comparisons use the same depth and coefficients $+1,-1$.
In particular there is a consecutive run of $\gg\sqrt{B/\ln B}$
middle levels. The entering levels can vary.

The main step is to take much larger groups out of the
[short-interval collision estimate](chen-repeated.md#3-supply-and-collisions).
The number of distinct low words of the first half-totient in
each group is within a factor $2^{O(\sqrt{B\ln B})}$ of the
full number of words of length $\lfloor2B\rfloor$.

## 1. Statement

Write $L=\ln X$, $D=\sqrt{B\ln B}$, $t=\lceil C_0D\rceil$,
$R_0=\lfloor 2B\rfloor-t$, $R=R_0+3t$, and take
$$
 a_i=\varphi(i)/2,\quad P_2=0,\quad P_i=2P_{i-1}+a_i\ (i\ge3),
 \quad T_i=\sum_{j\ge0}2^{-1-j}a_{i+j},\qquad W_i=2a_i+a_{i+1}.
$$
Fix $w>0$. For sufficiently large fixed $C_0$ and sufficiently
small fixed $c>0$, the following holds in every interval of length
$H=\lfloor X\exp(-cL/D)\rfloor$ in $[2.4X,2.7X]$.

There are $X^{1-o(1)}$ disjoint groups, each of size
$$
                         h=2^{\lfloor 2B-10t\rfloor}.
$$
Choose any prescribed integer $1\le Q\le 2^t$ before taking the
groups. In a group all centers are congruent modulo $Q$ and
all $W_i$ agree. For **every** two distinct members $i,j$, write
$P=P_{i-1}-P_{j-1}$, $A=a_i-a_j$, $T=T_i-T_j$. Then
$$
 \begin{gathered}
  m=1+v_2(P)>R,\qquad r=1+v_2(A)\le R_0,\qquad A\ne0,\\
  v_2(P_{i-1})=v_2(P_{j-1})\in[R_0,R_0+2t],\\
  \max(|i-j|,|A|,m)\ll X\exp(-3cL/D),\\
  XL^{-w-4}<4|T|\le XL^{-w},\qquad
         |T-J|\le 2^{-t}\quad\text{for some }J\in2^t\mathbb Z .
                                                               \tag{1}
 \end{gathered}
$$
The recurrence gives the next two prefix differences $2P+A,4P$
and tail differences $2T-A,4T$. Thus the three levels are
$m,r,m+2$, and the two signed normalized endpoint errors agree.

In each group, all but $O(2^{-t}h)$ members $i$ can serve as
the positive center in the following assertion. The center $i$ has
partners covering at least $\log_2 h-t$ distinct middle levels.
Choose one partner per such level. At $\gg X/L$ common depths
$K\in[X,1.03X]$ the positive position $i-1-K$ has odd half-totient
and all the selected positions $j-1-K$ have even half-totients.
At each such depth all three levels are visible on the same two
positions per comparison. The chosen partners can be fixed before
choosing $K$.

Moreover one can use a single depth and a single list of middle
levels across $X^{1-o(1)}$ disjoint groups. One admissible choice
of $Q$ is $\operatorname{lcm}(1,\ldots,\lfloor\sqrt B\rfloor)$
by Chebyshev's estimate. Both the modulus and the rounding
accuracy are then available for the
[sign test at the original depth](strict-rectangles.md).

## 2. Supply and bad pairs

Here are the parameters needed from the earlier estimates.
Choose fixed $\nu$ so that
$$
                 \zeta(2)\nu^2>2+w+2\ln2 .
$$
Use $s=\lfloor\nu D\rfloor$ slots and the prime exclusions and
hierarchy of constants in [the repeated-gap argument](chen-repeated.md#3-supply-and-collisions),
taking $C_0>\nu+1$. With $G$ the common divisor of the multiplier
totients, $\mathfrak P$ the reciprocal mass of the multiplier
pairs and $M=H\mathfrak P/L^2$, that argument gives
$$
 v_2(G)=s,\qquad M\ge X\exp(-cL/D-O(B\ln B)),\qquad
 \ln(G\mathfrak P/L^2)\ge(\zeta(2)\nu^2-2-o(1))B .
$$
Keep $\gg M$ centers of one type, each $i=c_i p_i$ with $p_i$
prime, $C_i=\varphi(c_i)/G$ integral and
$2a_i=GC_i(p_i-1)$ by multiplicativity. There are $O(H/G)$
possible $W_i$, and equality of $W$ forces
$|i-j|,|a_i-a_j|\ll X\exp(-4cL/D)$ by the approximations there.

We retain $v_2(P_{i-1})\in[R_0,R_0+2t]$. To specify the
width here, the [individual minimum argument](chen-rounding.md#2-the-two-individual-valuations)
gives $2B+O(\sqrt{B\ln B})$ outside an arbitrarily small fixed
fraction of the supply, before widening the band to $B^{4/5}$.
The [short interval version](chen-interval.md#4-the-shortened-collision-count)
uses the same minimum law, with the error from the omitted
prime marks $O((\ln B)^2)=o(D)$ outside negligible mass.
Those bounds hold for the slots and $H$ here by the cited
repeated-gap argument. Choose the exceptional fraction small
enough to leave $\gg M$ centers and then $C_0$ large enough
to cover this band, including rounding at either end.

We use [the collision bound (5)](chen-interval.md#4-the-shortened-collision-count)
at the shorter length as in the repeated-gap argument.
For $k\ge0$ integral, $\lambda\ge0$, both $O(B)$, the number
of ordered distinct pairs with
$$
       W_i=W_j,\quad
       2^k\mid C_i(p_i-1)-C_j(p_j-1),\qquad
       4|T_i-T_j|\le Xe^{-\lambda}
$$
is at most
$$
           \frac{M^2G}H\, 2^{-k}\exp(-\lambda+O(\sqrt B)).      \tag{2}
$$
Use the key
$$
 \left(W_i,\ i\bmod Q,\ P_{i-1}\bmod 2^R,\
       \lfloor4T_iL^w/X\rfloor,\ \lfloor2^{2t}\{T_i/2^t\}\rfloor\right).
$$
There are $O(N)$ keys with
$$
       N=(H/G)L^w2^{6t},\qquad
       M/N\ge 2^{(2+\epsilon)B}
$$
for some $\epsilon>0$ by the choice of $\nu$. The factors in
$2^{6t}$ allow $t$ bits for the residue, $3t$ for the prefix
since its first $R_0$ bits vanish, and $2t$ for the last bin.
As in [the finite rounding argument](chen-rounding.md#3-adding-the-fractional-condition-to-the-match),
the two tail bins can use truncations after $\lceil2\log_2 X\rceil$
terms with widths halved. The error per site is $O(1/X)$,
so the same key count and upper bounds on $|T|,|T-J|$ apply.
Agreement of the individual prefix valuations follows from
matching modulo $2^R$ and the individual upper bound below $R$.

Inside keys mark a pair bad if $2^{R_0+1}\mid 2A$ or
$4|T|\le XL^{-w-4}$. Apply (2) with
$(k,\lambda)=(R_0+1-s,wB)$ and $(0,(w+4)B)$, respectively.
The number $E$ of bad pairs obeys
$$
 \begin{aligned}
 E &\ll (M^2/N)2^{6t}\exp(O(\sqrt B))
                      \big(2^{-R_0-1+s}+e^{-4B}\big)\\
   &\le (M^2/N)2^{-2B+9t}
 \end{aligned}                                                   \tag{3}
$$
eventually since $s\le t$ and $\sqrt B=o(t)$. This estimate
uses the full sample. Neither condition has to be independent
of the key.

## 3. Large groups

Take a maximal collection of disjoint size-$h$ groups inside
keys with no bad pair. If $\gg M$ unused vertices remain,
consider the graph of bad pairs on them separately in each key.
For a graph with $v$ vertices and $e$ edges its independence
number is at least $v^2/(v+2e)$. Indeed take vertices earlier
than every neighbor in a random ordering, then use
Cauchy–Schwarz on the sum of the reciprocals of degree plus one.
Applying Cauchy–Schwarz again across keys gives a sum of
independence numbers at least
$$
          \gg \frac{M^2}{M+E}\gg N2^{2B-9t}
$$
by (3). Some key has an independent set of size at least $h$,
a contradiction. Thus the groups cover all but $o(M)$ vertices
if we start with a sample of size $\asymp M$.

For visibility put $V=\lceil X\exp(-3cL/D)\rceil$ and group the
larger endpoints by intervals of length $V$. Both endpoints of
a pair lie in an interval of length $2V$ around this bin by the
gap bound. If $m>8V$, compare the approximations from
[the visibility proof](two-unit-return.md#5-pairing-and-visibility)
with common cutoff $8V$. The gaps and the difference of smaller
endpoints are each at most $2V$. The separation argument has
error $O(X2^{4V-8V})$, so the rational parts agree. The distinct
larger endpoints of these pairs then lie in a span $O_w(B)$
by the ratio of tail bounds in (1). Drop each group containing
one of these pairs. This costs $O_w((1+X/V)B)$ groups by
disjointness, negligible compared with $M/h=X^{1-o(1)}$.
This proves (1).

## 4. Reading the middle levels from a binary tree

The $a_i$ in one group are distinct modulo $2^{R_0}$ by (1).
Read these words from the low end, splitting by one bit at a
time. On the path to $i$ a split at bit $r-1$ gives a partner
$j$ in the opposite branch with $1+v_2(a_i-a_j)=r$.
After suppressing vertices with a single child we have a binary
tree with $h$ leaves. At most $2^{\log_2 h-t}$ leaves can have
depth less than $\log_2 h-t$, since their paths are prefix-free.
Every other leaf gives the claimed number of distinct levels,
all at most $R_0$. This misses only $O(t)$ levels through
$\lfloor2B\rfloor$, so some consecutive run has length
$\gg B/t$.

Take one partner at each split. The [odd-position argument](strict-rectangles.md#2-prescribing-the-gap-divisor-and-the-odd-position)
now excludes only $O(B)$ shifts, leaving $\gg X/L$ depths with
the desired parity. The bound $m+2=o(X)$ makes the levels
visible, as in [the original pair](two-unit-return.md#6-returning-to-the-two-columns).
Select one such leaf in each group. Averaging the incidences
with good depths leaves $X^{1-o(1)}$ groups at one depth.
There are at most $2^{\lfloor2B\rfloor}=X^{o(1)}$ lists of
middle levels, so a further pigeonhole gives a common list.

## 5. Comparing all three steps

At arbitrarily large $X$ under irrationality, (1) of the
[rectangle test](strict-rectangles.md#1-the-test) holds at
**all three steps of every pair** in all these groups for every
allowed rectangle size. For each fixed ordered pair, the six
signs from the three steps and two rectangles are identical.
Under rationality, the two rectangles have opposite signs at
every step eventually. This gives the same equivalence even if
one selects just one of the available middle levels at each
scale. We make no claim that the six signs agree across
different pairs.

Indeed the factor at step $\ell=0,1,2$ is
$2^\ell(2^{i-2}-2^{j-2})$. For the two errors in (2) of the
rectangle argument, put $H'=2^{i-2}-2^{j-2}$. At the first
step the two centered residues are
$$
                         T-J-H'E_1,\qquad T-J-H'E_2.
$$
This follows from the exact prefix relation and $|T-J|\le2^{-t}$.
Both values have magnitude $<1/8$ eventually, so the next steps
simply double and quadruple them without a change of sign.
Under rationality $T=J$ eventually and (2) there gives opposite
signs. Under irrationality the simultaneous assertion for the
first step follows from [the separation argument](strict-rectangles.md#4-simultaneous-signs).
Reversing the order of the centers reverses both signs.

## 6. Four consecutive levels at one depth

At $X=2^{22}$ take $K=4194398$ and $i=10337138$. The positive
position is $6142739$ with half-totient $3071369$.
All five centers have $W_i=7645536$.

| Partner center | Negative position | Half-totient there | $a_i-a_j$ | Levels |
|---:|---:|---:|---:|:---:|
| 10189836 | 5995437 | 1712976 | 503172 | 4,3,6 |
| 10648530 | 6454131 | 2151376 | 781704 | 5,4,7 |
| 11027190 | 6832791 | 1952208 | 731184 | 6,5,8 |
| 10381266 | 6186867 | 2062288 | 750816 | 8,6,10 |

The [integer check](experiments/adjacent/returns/middle_levels.py)
verifies the levels, the two unit signs, the odd pairing and
the nonzero real differences. This illustrates the simultaneous
levels only. The asymptotic group size and precision estimates
are not used in this small example.

The real bound in (1) still grows. These simultaneous drops
alone do not imply irrationality.
