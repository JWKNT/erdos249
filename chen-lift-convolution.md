# A single residue in the convolution of many prime lifts

The integer weights in the [prime-lift test](chen-prime-lifts.md)
can simultaneously erase a block of consecutive arguments over
the rationals and isolate **one prime row** modulo a growing power
of three. On almost every scan the weighted values must follow
the doubling map modulo this power of three, with enough distinct
values to give cancellation on the real torus. This holds even
after adding all the links with their prescribed signs, when the
two surviving sites have a much smaller gap.

The assertion is unconditional for the integer prefixes. For the
forward calculation with the block omitted it is a consequence
of rationality. We do not prove a violation for the forward
calculation.

## 1. The observation and prediction

Use $L=\ln X$, $B=\ln L$, $a_n=\varphi(n)/2$ for $n\ge3$,
$P_2=0$, $P_n=2P_{n-1}+a_n$ and
$T_n=\sum_{i\ge0}2^{-i-1}a_{n+i}$. Take
$$
 \begin{gathered}
 Q=\lfloor L^{1/3}\rfloor,\quad
 a=\lfloor(3/8)\log_3 Q\rfloor,\quad
 t=\lfloor(2/5)\log_3 Q\rfloor,\quad
 r=\varphi(3^a)\asymp L^{1/8},\\
 u=\lfloor B/250\rfloor,\qquad R=3^u,\qquad
 D=\lceil\log_2 X\rceil+40Q^2,\qquad k=\lfloor D/2\rfloor .
 \end{gathered}
$$
The smaller choice of $r$ here replaces the value in (1) of
the prime-lift test. Use the [original list of links](chen-prime-lifts.md#2-two-drops-on-each-prime-row)
with its bounded length $l$, positive gaps $g_j$, signs $\sigma_j$
and partial sums
$$
 x_0=0,\qquad x_j=x_{j-1}+\sigma_j g_j,\qquad
               1\le d=x_l\le B^C .
$$
In particular $X/B^{C'}\le g_j=o(X)$ for a fixed $C'$.
The list and the prime rows below can be fixed before the scan.

We take $r$ primes $p\equiv3\bmod4$ in $(Q,2Q]$, write
$\mathcal Q$ for the primes together with $1$, and use exactly
the primitive weights $c_q$ of
[the interpolation formula](chen-prime-lifts.md#3-choosing-the-rows-and-the-weights).
Vary $M$ over the integers of $[2.79X,2.80X]$.
For each link put $z_j=M+\min(x_{j-1},x_j)$ and for
$0\le s\le r$ consider
$$
 H_j(s)=\sum_{q\in\mathcal Q}c_q
 \left(V(q(z_j+g_j+s)-k)-V(q(z_j+s)-k)\right),\qquad
                  H(s)=\sum_{j=1}^l\sigma_j H_j(s).           \tag{1}
$$
There are two versions.

* For the prefix calculation take $V(m)=P_{m-1}$.
* For the forward calculation take the first $D$ terms of $T_m$
  for $V(m)$. Round each whole $H_j(s)$ to the nearest integer
  after combining the terms, with ties toward the smaller integer,
  and use these integers also in the signed sum $H$. Alternatively
  for $H$ alone, combine all the terms before rounding once.
  This second calculation uses just the sites $M+s$ and $M+d+s$
  in the base row and their copies in the other rows.

All but $o(X)$ choices of $M$ admit the forward calculation with
$r$ consecutive omissions at each endpoint in each comparison,
reading **no multiple** of these omitted base arguments. They
retain the strict drops on the original rows and the odd pairings
of the prime-lift construction. Section 2 gives the precise exclusions,
which are independent of the observations.

Write $v=v_3$ and $v(0)=+\infty$. For every fixed $A>0$,
except at $O_A(XB^{-A})$ starts $M$ the following holds
simultaneously for $Z=H_1,\ldots,H_l,H$,
$$
 Z(s)\equiv 2^s Z(0)\pmod R\quad(0\le s\le r),
                  \qquad v(Z(0))\le u/4.                      \tag{2}
$$
This holds unconditionally for the prefixes. **If**
$S=\sum_{n\ge1}2^{-n}\varphi(n)$ **is rational**, it also holds
for the rounded forward values. The constants are uniform over
the choices of the list and primes satisfying the conditions
below. The count is for each fixed choice, without taking a
union over lists.

On every scan satisfying (2), put $m=u-v(Z(0))$. The residues
$Z(s)/R$ modulo one traverse all reduced fractions with denominator
$3^m$ exactly once per period $2\cdot3^{m-1}$. Indeed two has
this order by $v(4^b-1)=1+v(b)$. There are many full periods
since $R\ll L^{(\ln 3)/250}=o(r)$. In particular, writing
$e(y)=\exp(2\pi i y)$, we have
$$
 \left|\frac1{r+1}\sum_{s=0}^r e(h Z(s)/R)\right|\le R/(r+1)
                     \qquad(0<|h|\le R^{1/2}).                 \tag{3}
$$
The complete sum over units is zero, by subtracting the sum on
multiples of three from the sum over all residues, since
$v(h)<m-1$ eventually.

For example, finding a fixed $A>0$ and at least $X/B^A$ distinct
admissible starts violating (2) or (3) on the same list at
each of unbounded scales would prove irrationality, using the
exception bound with exponent $A+1$. Section 4 also gives a
single-start congruence with an explicit correction and no
exceptional starts.

## 2. The prime rows and the missing entries

For every unit class modulo $3^a$ other than the class of $1$
use one prime in that class. Use $1$ itself for the remaining
class. Denote this set by $\mathcal B$. Finally append a prime
$p_*\equiv1\bmod 3^t$. In all cases impose $p\equiv3\bmod4$.
For the supply use
[Thorner and Zaman, Corollary 3.1 and (3.2)](https://arxiv.org/pdf/2108.10878v2#page=7)
on $(Q,2Q]$. The two moduli $4\cdot3^a,4\cdot3^t$ have radical
six and tend to infinity, so their exceptional-zero exclusion
before (3.2) applies. Both are $O(Q^{2/5})$, hence
$Q/\varphi(\text{modulus})\gg Q^{3/5}$ beats
$(2Q)^{7/12+\epsilon}$ for a fixed $\epsilon>0$.
The relative error tends to zero uniformly on the reduced classes.

We can choose the primes satisfying the separation condition (5)
of the prime-lift proof for every $M$ **except** a small set of
starts, without selecting the primes according to $M$. Indeed
for either ordering $z,z'$ of the endpoints at a link, discard
starts where $|qz-fz'|\le20QD$ for some positive integer $f$
and some $q\in\mathcal Q$. Necessarily $f\le4Q$. The case
$f=q$ is impossible by the gap lower bound. Otherwise the
expression has nonzero integral slope in $M$, costing
$O(QD)$ starts per choice. The total $O_l(rQ^2D)$ is negligible.
For every prime row also exclude
$$
                  p\mid M+x_j+i\qquad
                    (0\le j\le l,\ 0\le i\le2r).
$$
This costs $O_l(r^2(X/Q+1))=O(XL^{-1/12})$ starts.
Call the remaining starts admissible.

The proof of [the finite test](chen-prime-lifts.md#4-the-finite-test)
now applies verbatim to each comparison. To recall the calculation,
put $\lambda_1=1$, $\lambda_p=p-1$ and let $c_q$ be the primitive
integers proportional to
$$
 w_q=\frac{2^{(r-1)q}}
        {\lambda_q\prod_{j\in\mathcal Q,\ j\ne q}(2^q-2^j)},
                       \qquad c_1>0.
$$
For $0\le i<r$ one has $\sum_q c_q\lambda_q 2^{-qi}=0$ by
Lagrange interpolation, and $\max|c_q|\le2^{6Q^2}$ by the
same common denominator estimate since $r=o(Q)$. Only the
smallest prime has odd weight. For $y=z_j,z_j+g_j$ the missing
arguments are $y+s+i$, $0\le i<r$. Their multiples on row $q$
at offsets $k+qi<D$ have half-totients
$\lambda_q a_{y+s+i}$, giving zero combined coefficient.
Separation excludes any other multiple in the windows.
The omission refers to one comparison at a time.
All candidate prime rows were tested for both strict drops
before the prime selection. The positive positions of that
construction are in $[1.46qX,1.48qX]$. The depths in (1) are
between $(1.31-o(1))qX$ and $(1.34+o(1))qX$, so both positions
remain legal. The change from the infinite tails in a combined
forward observation before rounding is bounded by
$$
          (r+1)2^{6Q^2}(6QX+D+1)2^{-D}=o(1).
$$
Under rationality all the true differences here are integers
eventually, as in [the original argument](chen-prime-lifts.md#5-why-a-hit-suffices-and-what-is-open).
Indeed each original link has tail difference within $1/B$ of
an integer. Its denominator divides the fixed odd denominator
part $q_0$ of $S$. Thus it is integral for large $X$ and
$q_0\mid2^{g_j}-1$ by $P_{m-1}+T_m=2^{m-2}(S-3/4)$.
Every gap in (1) is a multiple of the relevant $g_j$, as required.
The finite rounding therefore recovers the exact combined
integer. This integrality argument applies even at excluded starts
if all terms are retained before combining.

**One common omission throughout a scan.** For the version rounding
$H$ just once, the intermediate endpoints cancel exactly, even
for truncated tails. For each $s$ the error relative to the true
sum is at most $l$ times the bound above. In particular both
versions agree under rationality eventually. Use only the first
$m_0=2\cdot 3^{u-1}=o(r)$ translates $0\le s<m_0$.
The entire scan can then be computed without any multiple of
any argument in the single block
$$
          [M+d+m_0-1,\ M+r-1]\cap\mathbb Z .
$$
Indeed each such argument belongs to the omitted block at
**both** remaining endpoints for every $s$. In a window on row
$q$ its only possible multiplier is $q$ since the offsets,
including $qd$, are $o(X)$. The two separate interpolation
identities cancel both copies. The block has length
$r-d-m_0+1\sim r$. The conclusion (3) now has **exactly zero**
on the right with $m_0$ in place of $r+1$, since every possible
period in (2) divides $m_0$. This omission concerns the forward observations
after constructing the strict pairs.

## 3. Isolating one coefficient

For distinct odd nodes $i,j$ we have
$v(2^i-2^j)=1+v(i-j)$. For each $q\in\mathcal B$ the value
$$
                  W=\sum_{j\in\mathcal B,\ j\ne q}v(q-j)
$$
is the same. Indeed at depth $1\le b<a$ exactly $3^{a-b}-1$
other nodes are congruent to it modulo $3^b$, and none at
depth $a$. Write $T=v(p_*-1)\ge t$. For $q\in\mathcal B$
other than $1$ put $z_q=v(q-1)<a$. Then $v(q-p_*)=z_q$.
Consequently
$$
  -v(w_q)-r-W=
  \begin{cases}
     2T & q=p_*,\\
     T  & q=1,\\
     2z_q & q\in\mathcal B,\ q\ne1 .
  \end{cases}
$$
The two contributions at $p_*$ are the distance to the node $1$
and its own multiplier $\lambda_{p_*}$. Since the integer vector
is primitive, $\min_q v(c_q)=0$. This proves
$$
         v(c_{p_*})=0,\qquad
         v(c_q)\ge\min(t,2(t-a+1))>u\qquad(q\ne p_*).         \tag{4}
$$
Here $2(t-a)=(1/(60\ln3)+o(1))B$. Also
$2^{p_*}\equiv2\bmod R$ since $p_*-1$ is even with valuation $T$.
In the prefix case and in the rational forward case the
observations are integral row by row. Thus modulo $R$ we need
only row $p_*$.

## 4. The scan and the short final gap

Abbreviate $p=p_*$, and take $V(m)=P_{m-1}$ or, under rationality,
$V(m)=T_m$. For each link put $m=pz_j-k$ and $D'=pg_j$.
In the signed sum take $m=pM-k$ and $D'=pd$ since all the
intermediate sites telescope. By (4), in either case
$$
        Z(s)\equiv c_p\big(V(m+D'+ps)-V(m+ps)\big)\pmod R.     \tag{5}
$$
All these differences are integers. For the last gap use also
$q_0\mid2^d-1$ by the signed gap identity.

**A test without exceptional starts.** For the forward observations
under rationality, (5) and $T_{i+1}=2T_i-a_i$ give
$$
 Z(s+1)-2Z(s)+c_p\sum_{i=0}^{p-1}2^{p-1-i}
       (a_{m+D'+ps+i}-a_{m+ps+i})\equiv0\pmod R
                     \qquad(0\le s<r).
$$
Thus a single failure at each of unbounded scales suffices for
irrationality. For the single rounding of $H$, taking $s=0$
uses two translates with common omitted block $[M+d+1,M+r-1]$.
The correction reads only entries before the holes, since
$p(r+1)=o(k)$. A second test needs no correction calculation.
For fixed links, two choices of the background primes with the
same $p_*$ must give identical $c_p^{-1}Z(s)\bmod R$ by (5)
whenever both are admissible. The inverses use the weights
of the respective lists.

For all but $O(X L^{-\delta})$ starts, for some fixed $\delta>0$,
all half-totients from $m$ and $m+D'$ through the next
$p(r+1)$ steps are divisible by $3^{u+\lceil\sqrt B\rceil}$,
simultaneously for all cases of (5). In the final case we can
also include the segment $[m,m+pd]$. To see this, among integers
in $[pX,4pX]$ the number failing this divisibility is
$$
                         \ll pX e^{-.47B}.                     \tag{6}
$$
Use the [exponential moment argument](earlier-translates.md#2-integer-trajectories)
with weight $e^{-5}$ per distinct prime factor $1\bmod3$
between $e^{B^2}$ and $(pX)^{1/(4J)}$, where $J$ is the least
even integer at least $100B$. The sum of their reciprocals
is $B/2+O(\ln B)$. The same Bonferroni estimate gives exponential
rate at least
$$
                 (1-e^{-5})/2-5/250+o(1)>.47.
$$
Indeed the extra $\lceil\sqrt B\rceil$ in the threshold costs
$e^{O(\sqrt B)}$ only. For each track a fixed integer can lie
in at most $r+2$ of the segments as $M$ varies, since the
starting sites have spacing $p$ and $d\le B^C<r$. Thus (6)
suffices since $pr\ll L^{11/24}$ and $11/24<.47$.
All these segments lie in the indicated range for large $X$.

At such a start the increment recurrences
$V(i+1)=2V(i)\pm a_i$ and (5) give the first assertion of (2).
In particular **one** failure of the first assertion at an
admissible start with these divisibilities verified, at each
of unbounded scales, implies irrationality. The extra
divisibility checks can use only the first $p(r+1)$ steps
from the indicated endpoints. These steps are before the holes
since $p(r+1)=o(k)$.

In particular for the single rounding of $H$ on the shorter
scan of Section 2, check the two segments beginning at
$pM-k,p(M+d)-k$. These checks also read no multiple of any
argument in the common omitted block. At such a start, under
rationality, even **without** a bound on $v(H(0))$ we must have
$$
       \frac1{m_0}\sum_{s=0}^{m_0-1}e(H(s)/R)
                           \in\{1,-1/2,0\}.
$$
The three cases correspond respectively to reduced denominator
one, three or at least nine. This test is exact, for instance by
reducing the sum as a polynomial at a primitive $R$th root modulo
$1+x^{R/3}+x^{2R/3}$.

It remains to bound the valuations at $s=0$. For each original
link the integral trajectories $V(i+D')-V(i)$ have two translated
increments with unit coefficients at three. By
[the two-increment estimate](valuation-moments.md#5-two-translated-increments),
on $[2pX,4pX]$ the number of indices $i$ with valuation above
$u/4$ is $O_A(pXB^{-A})$ for every fixed $A$, since
$\ln(2pX)<pg_j<2pX$ eventually. If a retained start $m$
has this property so do all $p$ integers of $[m,m+p)$,
by (6) and the recurrence. These intervals are disjoint over
$M$, so the count on the progression is $O_A(XB^{-A})$.

For the short final gap $D'=pd$, we instead have
$$
      V(m+D')-V(m)\equiv (2^{pd}-1)V(m)\pmod R                 \tag{7}
$$
in the sense that the two sides differ by an integer multiple
of $R$, by the checked segment. The exponent loss is
$v(2^{pd}-1)=0$ for odd $d$ and $1+v(d)=O_C(\ln B)$ otherwise.
For prefixes or for $3\nmid q_0$ in the rational forward case,
the [single-increment estimate](valuation-moments.md) bounds
$v(V(m))>u/8$ with the same exceptional count, again using
the disjoint $p$-site intervals. For $3\mid q_0$ the valuation
of $T_m$ is exactly $-v(q_0)$ eventually by the prefix identity.
Thus (7) gives the claimed bound also for $H(0)$.
This completes (2).
