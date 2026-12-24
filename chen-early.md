# A strict pair with an early first bit in each prefix

In [the first rounding argument](chen-rounding.md) each entering
prefix has valuation about $2B$ where $B=\ln\ln X$. We can make
this $o(B)$ while keeping a match of order $B$ bits. We arrange
that **one specified earlier totient** accounts for the first
nonzero bit on each side. The other predecessors through the
first $B$ places have no effect on this bit. In addition, the
same two forward tails have a difference close to a nonzero
integer divisible by a growing power of two.

## 1. Statement

Write $L=\ln X$, $B=\ln L$, $D=\sqrt{B\ln B}$ and
$H=(\ln B)^2$. Use
$$
 a_i=\varphi(i)/2,\quad P_2=0,\quad P_i=2P_{i-1}+a_i,\quad
 T_i=\sum_{l\ge0}2^{-l-1}a_{i+l},\quad W(i)=2a_i+a_{i+1}.
$$
Fix positive $\nu,\tau,\alpha,\beta,\gamma,u,w$ with
$$
      3+u+w<\zeta(2)\nu^2,\qquad
      \nu+\alpha+\beta+\gamma<\tau .
$$
Take $j=\lfloor\tau D\rfloor$, $R=j-1+\lceil uB/\ln2\rceil$
and $h=\lfloor\alpha D\rfloor$.

At each sufficiently large integer scale $X$ there are
$X^{1-o(1)}$ disjoint pairs $2.4X\le v<n\le 2.7X$ satisfying
all of the following, with coefficients $+1,-1$.

* $W(n)=W(v)$ and $A=a_n-a_v\ne0$. The entering and middle
  levels $m=1+v_2(P_{n-1}-P_{v-1})$ and $r=1+v_2(A)$ satisfy
  $m>R,\ r\le R-\gamma D$. The return level is $m+2=o(X)$.
  The odd pairing holds at $\gg X/L$ legal depths per pair.
* There is an integer $0\le b\le H$ such that
  $$
      v_2(P_{n-1})=v_2(P_{v-1})=j-1+b,\qquad
                     v_2(a_{n-j})=v_2(a_{v-j})=b .              \tag{1}
  $$
  For $1\le i\le\lfloor B\rfloor$ other than $j$,
  $v_2(a_{n-i}),v_2(a_{v-i})\ge B$.
* For $T=T_n-T_v$ and some nonzero integer $J$,
  $$
     2^h\mid J,\quad |T-J|\le 2^{-\beta D},\qquad
              XL^{-u-w-2}/4<|T|\le XL^{-w}.                    \tag{2}
  $$

For example take $\nu=2,\tau=3,u=w=1$ and
$\alpha=\beta=\gamma=1/4$. The ratio of the valuation of the
difference to the individual valuation tends to infinity.
The conclusion does not say that the rounded integer has its
first bit as early as the individual prefixes. That would suffice
for irrationality by [the rational prediction](chen-rounding.md#4-what-the-rounded-integer-must-predict).

## 2. A further sieve on one predecessor

We give the supply argument in detail because treating the
extra restriction as an event of positive density would give an
incorrect count. Put
$$
     Z=\exp(B^{14}),\quad Y=X^{1/B^{10}},\quad
     \mathcal B=\{\ell\text{ prime}:Z<\ell\le Y,\ \ell\ne p_*\},
     \quad \rho=\prod_{\ell\in\mathcal B}
                              \left(1-\frac1{\ell-2}\right).
$$
Here $p_*$ is the possible exceptional prime at scale $2X$ in
[the large multiplier estimate](chen-large-uniform.md).
By Mertens, $\rho\asymp B^{24}/L$. The new requirement is
$$
                    \ell\nmid n-j\quad(\ell\in\mathcal B).       \tag{3}
$$
All arguments below work for any fixed choice of the offset
$1\le j\le\lfloor B\rfloor$ at that scale.

For coprime $c,d_*$ with $c$ odd, $2\Vert d_*$,
$\ln(cd_*)=O(B^7)$, $p_*\nmid cd_*$ and
$\sum_{\ell\mid cd_*}1/\ell=O(1)$ we claim there are
$$
                       \gg \frac{X\rho}{cd_*L^2}                \tag{4}
$$
centers in the stated interval satisfying (3) and
$n=cp,\ n+1=d_*w_0$ with $p$ prime and $w_0$ prime or a
product of two distinct primes above $X^{.09}$. In the product
case the smaller factor can be restricted to $\le X^{1/2-\delta}$
for a sufficiently small fixed $\delta>0$.

Use [the prime and switched sequences](chen-uniform.md#2-two-distribution-estimates)
at $x=\lfloor2X/(cd_*)\rfloor$ with the parameters there and the
exceptional prime omitted as in
[the uniform proof](chen-large-uniform.md#3-sieve-with-one-prime-omitted).
Restrict **each sequence** to (3) before applying the linear sieve.
In the prime sequence the prime variable is $n/c$ and the tested
variable is $(n+1)/d_*$. The switched sequences count triples of
large primes representing $(n+1)/d_*$ and test $n/c$. In both
cases, in the notation of the linked sequence estimates, make
the replacements
$$
 X_i\longmapsto X_i\prod_{\ell\in\mathcal B}
               \left(1-\frac1{\ell-1}\right),
 \qquad
 h_i(\ell)=\frac1{\ell-1}\longmapsto
               \frac1{\ell-2}\quad(\ell\in\mathcal B).           \tag{5}
$$
Here $X_i$ denotes a sequence's original main term and $h_i$
its multiplicative local density. All other densities are
unchanged. At a band prime the class $n=j$ is a unit class for
the prime or triple variable and distinct from the class where
the tested variable vanishes. Thus removing it costs $1/(\ell-1)$
of the original mass and leaves the entire divisible class.

For clarity, verify the summed remainder estimate behind (5).
For each squarefree test modulus $r_0\le x^{1/2-\epsilon}$ avoiding
$p_*$ sandwich (3) between consecutive Bonferroni truncations of
orders $\lceil B^2\rceil$ and $\lceil B^2\rceil+1$. Each term
imposes $m_0\mid n-j$ for squarefree $m_0$ supported in $\mathcal B$,
$m_0\le Y^{B^2+2}\le X^{1/B^6}$. Terms with $(m_0,r_0)>1$
vanish. Otherwise if the original test is possible the joint test
requires one reduced class modulo $u_0m_0 r_0$, with $u_0=d_*$
or $c$ respectively. The new main term for that test is
$X_i h_i(r_0)/\varphi(m_0)$.

At each $m_0$, the [two discrepancy estimates](chen-large-uniform.md#2-the-distribution-estimates-in-chens-argument)
bound the sum of absolute remainders over $r_0$ by
$O(x L^{-10}/m_0)$. This uses the slope $u_0m_0$ as in
[the progression proof](chen-prog.md), keeping the original
image intervals and triple ranges. Indeed the slope is $X^{o(1)}$
and smooth as required, $r_0\le (x/m_0)^{1/2-\epsilon/2}$, and
the original two factors in the bilinear estimate remain between
$x^{.29}$ and $x^{.71}$. The small conductor estimate (4) there
uses $U/(u_0m_0)$ in place of $U/u_0$ for the same image scale
$U$. The large conductor and box boundary estimates have fixed
power slack or use the new slope in the progression spacing.
These bounds hold for the original fixed weights on the triples.

The total discrepancy is $O(x L^{-9})$ since
$\prod_{\ell\in\mathcal B}(1+1/\ell)\ll L$.
The main term truncation error relative to $X_i h_i(r_0)$ is
at most $(O(B))^{\lceil B^2\rceil}/\lceil B^2\rceil!$ by
the factorial moment bound. It remains negligible on summing,
since $\sum_{r_0} \mu^2(r_0)h_i(r_0)\ll L$. The unsimplified
main factor is the product in (5) over band primes **not** in
$r_0$, giving precisely the densities in (5).

Every linear sieve cutoff in [the Chen calculation](chen-uniform.md#3-sieve-and-numerical-margin)
is above $Y$. At each band prime the ratio of the corrected
main term times survival probability to the original is
$$
  \left(1-\frac1{\ell-1}\right)
  \frac{1-1/(\ell-2)}{1-1/(\ell-1)}=1-\frac1{\ell-2}.
$$
The dimension-one product condition persists since the change
in each density is $O(1/\ell^2)$. The middle prime sum starts
above $Y$ so its separate prime factor is unchanged. All main
terms therefore gain the same factor $\rho$, and the fixed
positive margin still applies. Square contributions are negligible.
The upper sieve to remove $p_*$-multiples in the linked proof
now includes the third excluded root on $\mathcal B$, giving
the same factor $\rho$ in that upper bound. Likewise for the
[upper cutoff on the smaller factor](chen-prog.md) on fixing
that factor, since it exceeds $Y$. In both cases the step is
invertible at band primes and the forbidden roots are $0,-1,j$
in $n$. The elementary upper sieve works unchanged with at most
three roots. This proves (4).

## 3. The first bit

We can additionally require
$$
 v_2(a_{n-j})\le H,\qquad
 v_2(a_{n-i})\ge B\quad(1\le i\le\lfloor B\rfloor,\ i\ne j) .   \tag{6}
$$
Here and below all deletions for (6) cost $o(X\rho/(cd_*L^2))$.
Apply the [upper comparison for affine forms](chen-typical.md#1-a-typical-set-for-individual-centers)
on the progression of step $cd_*$. Record the roots of
$n-i$ as well as the two rough candidates through $X^{1/B^6}$.
Include (3) as a record event. Conditional on no hits on the two
candidates, this event has probability $\rho$. The comparison
error can be taken $O(XL^{-10}/(cd_*))$ before conditioning.

For $i\ne j$ the roots of $n-i$ in the band are separate from
the three exclusions, and their conditional probabilities at
different primes are independently $1/(\ell-3)$. The marks
$v_2(\ell-1)$ in this band have mean sum $2B+O(\ln B)$
and second moment sum $O(B)$ with these probabilities, by the
[weighted prime estimates](prime-poisson.md#1-weighted-prime-sums).
Indeed the endpoints have double logarithms $14\ln B$ and
$B-10\ln B$. Alternatively truncate the marks at four, giving
mean sum $(15/8+o(1))B$ by Mertens in the fixed classes modulo
16. A fixed small negative exponential moment of this bounded
sum gives probability $O(e^{-cB})$ of a sum below $B+1$,
by independence. A union bound over $i$ suffices.

For $n-j$ the band contributes nothing. The omitted prime $p_*$
if in the band divides $n-j$ with conditional probability
$1/(p_*-2)=o(1)$, so remove those cases. We detail how to use
the omitted-factor bounds of the same upper comparison with
the additional cost $\rho$.

* Divisors of $cd_*$ dividing $n-j$, other than two, divide
  $j(j+1)$ and contribute $O(\ln B)$. The two-part contributes
  at most $H/4$ outside negligible mass by sieving on the
  progression where a larger power occurs. Its step is still a
  unit throughout the band after removing the original $cd_*$
  factor, so the extra survival factor is $\rho$.
* For omitted odd primes $\ell\le X^{.1}$ coprime to $cd_*$
  and outside the band, $\sum 2^{v_2(\ell-1)/4}/\ell=O(\ln B)$
  by the same weighted prime estimates. If a squarefree
  subproduct $d_0\le X^{.3}$ divides $n-j$, the upper sieve on
  that progression gives
  $$
       \ll \frac{X\rho}{cd_* L^2 d_0}
                 \prod_{\ell\mid d_0}(1-2/\ell)^{-1}.
  $$
  Again the band is disjoint from the new modulus. Split the
  dividing primes into at most six groups of product at most
  $X^{.3}$ by filling consecutively. If they contribute $>H/4$
  in total, one subproduct has weight at least $2^{H/96}$.
  The weighted upper bound summed over subproducts costs
  $B^{O(1)}$ times the basic mass by the Euler product. This
  gives the claimed negligible loss.
* For a prime $p_1>X^{.1}$ dividing $n-j$ with
  $p_1\equiv1\bmod 2^{\lfloor H/50\rfloor}$, write
  $n-j=m_1p_1$. Then $(m_1,cd_*)\le j(j+1)$ and $m_1$ has
  no band divisor. As in the linked calculation the progression
  for $p_1$ has modulus at least
  $cd_*2^{\lfloor H/50\rfloor-1}/(j(j+1))$ and length
  $\gg X^{.09}$ in $[1,3X/m_1]$. Sieve $p_1,m_1p_1+j,m_1p_1+j+1$
  through a sufficiently small fixed power of $X$, omitting
  primes dividing $6m_1cd_*j(j+1)$. At every band prime the
  three-root sieve already excludes the forbidden value
  $n=j$, so here one must **not** insert $\rho$ a second time.
  The count is at most
  $$
        \frac{B^{O(1)}X}{m_1cd_* 2^{\lfloor H/50\rfloor}L^3}.
  $$
  Crucially the sum of $1/m_1$ over the allowed $m_1\le3X^{.9}$
  is $O(L\rho)$ by the Euler product excluding band primes.
  This gives negligible total mass. There are at most ten such
  large prime divisors before the congruence condition, so the
  remaining large primes contribute at most $H/4$.

This proves (6). The prefix is a sum of $2^{i-1}a_{n-i}$.
The unique first bit comes from the summand at $j$ since
$j+H=o(B)$ and the terms with $i>\lfloor B\rfloor$ have larger
weight valuation.

## 4. Collision bound with both restrictions

Set $s=\lfloor\nu D\rfloor$. Take the
[repeated-prime allocations and multiplier construction](chen-divisors.md#5-an-improvement-using-repeated-small-primes)
at this $s$ with the exceptional prime at $2X$ excluded. Denote
the number of multiplier pairs by $P_0$, their size by $V$
and the common divisor, including $2^s$, by $G$. We have
$v_2(G)=s$ and
$$
  \ln (P_0G/V^2)\ge(\zeta(2)\nu^2+o(1))B,\qquad
  \ln V=O(D^2).                                                  \tag{7}
$$
Indeed the construction depends on $s$ alone, the gain is
$(\zeta(2)+o(1))s^2/(2\ln s)$ and $2\ln s\sim\ln B$.
It satisfies the [variable multiplier hypotheses](chen-variable.md#1-setup-and-supply).
In particular all odd primes in the multipliers and their
residual totient factors exceed $\exp(c_0s)$ for some fixed
$c_0>0$. This suffices for the auxiliary prime exclusions there.

Use the three auxiliary primes $z_i$ there with
$d_*=dz_1z_2z_3$, and write $C=\varphi(c)/G$. By (4), (6)
and the reciprocal sums of the $z_i$, the larger of the prime
and semiprime types supplies $\gg M$ centers with
$$
                        M=\frac{XP_0\rho}{V^2L^2}.
$$
Factor sizes recover each representation uniquely.
For distinct centers of that type, use primes on symbols for
the second representation $v=c'p'$. For $k,\lambda\ge0$ of
size $O(B)$ with $k$ integral, the count satisfying
$$
     W(n)=W(v),\quad 2^k\mid C(p-1)-C'(p'-1),\quad
                            4|T_n-T_v|\le Xe^{-\lambda}
$$
is at most
$$
  \frac{XGP_0^2\rho^2}{V^4L^4}\,
              2^{-k}\exp(-\lambda+O(\sqrt B)).                  \tag{8}
$$

To see this, start with [the variable collision estimate](chen-variable.md#2-a-uniform-collision-bound)
using $4(T_n-T_v)=s_{n+1}-s_{v+1}$ in its notation at equal
$W$. Follow the [exceptional line removals](chen-tilt.md#4-weighted-pairs-on-the-common-progression)
with weight one. The exclusions for equal intercept, short line,
failed real-window determinant test and $t=t'$ cost less than
(8) even ignoring (3), since the savings there dominate
$\rho^{-2}=\exp(O(B))$. Here $t$ and $t'$ are the last prime
factors used in the line construction before the free primes,
as defined there.

The two extra affine forms $n-j,v-j$ on any remaining line
have roots distinct from one another and from the four prime
forms. In fact on the same side the prime roots correspond to
$n=0,-1$. In the common parameter $2W/G$, the root for $n=j$
has denominator divisible by $t$, from the term
$(j+1)b_*(t-1)/(u_*t)$ in the linked root formula, where
$u_*,b_*$ denote the coefficients called $u,b$ there.
All other coefficients in that formula have denominators prime
to $t$, and $t$ exceeds $j+1$ and both sides' earlier factors
and coefficients. On the opposite side no denominator contains
$t$ since $t'\ne t$. The same reasoning applies in reverse.

Use the [simultaneous record and sieve comparison](chen-windows.md#3-transferring-and-sieving-simultaneously)
on these lines with the ranges of [Section 5 here](chen-variable.md#5-the-real-window-on-the-lines).
The real record stops at $\exp(B^3)$, below $Z$, and the upper
sieve extends to a fixed power of $X$, above $Y$. At band
primes impose the two extra exclusions. Skip primes dividing
slopes or nonzero pair determinants of the six forms. Their
product has log size $O(L)$ so the skipped reciprocal mass
above $Z$ is $O(L/Z)=o(1)$. The upper sieve with at most six
classes costs the same constant-factor loss as with four by
increasing the fixed truncation constant and reducing the fixed
sieving exponent. Its additional product is
$$
         \prod_{\ell\in\mathcal B}\frac{1-6/\ell}{1-4/\ell}
                                  =(1+o(1))\rho^2.
$$
The low frequency integral is $O(\exp(\sqrt B))$ and remaining
losses are $B^{O(1)}$ as in the weighted estimate. This proves (8).

## 5. Matching the prefixes and the two real quantities

Use the key
$$
 \left(W(n),\,P_{n-1}\bmod2^R,\,
       \left\lfloor 4T_nL^w/X\right\rfloor,\,
       \left\lfloor2^{h+\beta D}\{T_n/2^h\}\right\rfloor\right).
$$
Braces give the fractional part. By Section 3 the prefix is a
multiple of $2^{j-1}$, and $G\mid 2W(n)$, so the number of keys
is at most a fixed constant times
$$
               N=(X/G)2^{R-j+1}L^w 2^{h+\beta D}.
$$
By (7), $\ln(M/N)\ge(\zeta(2)\nu^2-3-u-w+o(1))B$.
Thus every subset of at least a fixed positive multiple of
$M$ centers gives $\gg M^2/N$ ordered off-diagonal matches.
Such matches have $4|T|<XL^{-w}$ and the first two conditions
on $J$ in (2), allowing $J=0$ temporarily.

Take $k=\lfloor R-s-\gamma D\rfloor$, positive eventually.
Discard matches counted by (8) at $(k,wB)$ or $(0,(u+w+2)B)$.
Their count divided by $M^2/N$ is bounded by
$$
  2^{R-j+1+h+\beta D}\exp(O(\sqrt B))
                  (2^{-k}+L^{-u-2})=o(1).
$$
For the first term the base-two exponent is at most
$(\nu+\gamma+\alpha+\beta-\tau+o(1))D$ since
$\sqrt B=o(D)$. For the second it is $-2B/\ln2+o(B)$.
Consequently a maximal disjoint matching of remaining pairs
has size $\gg M=X^{1-o(1)}$. The lower bound in (2) implies
$J\ne0$. Since $R>j+H$, equal residues force the same first
bit, proving (1). Multiplicativity gives
$2A=G(C(p-1)-C'(p'-1))$, so the congruence exclusion gives
$r\le s+k-1$ and $A\ne0$. The prefix recurrence gives the
three claimed levels since $W(n)=W(v)$.

Finally $W(n)/n=5/4+O(\exp(-c_1D))$ for a fixed $c_1>0$ by
the size of the odd prime factors in the construction and
$2\Vert n+1$. Thus $n-v\ll X\exp(-c_1D)$. In the
[visibility proof](chen-precision.md#4-visibility-and-odd-pairing)
use intervals of this last length, up to a constant. The ratio
of the upper and lower bounds for $|T|$ is $O(L^{u+2})$, so
the loss is $O(B)$ pairs per interval, or $X^{o(1)}$ altogether.
That argument gives $m+2=o(X)$ and the odd pairing at $\gg X/L$
depths $K\in[X,1.03X]$ using $n-1-K,v-1-K$ without changing
the positions during the return.
