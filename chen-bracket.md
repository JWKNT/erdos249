# Two half-integer tests around the same strict return

We can use two unit signs on **the same physical positions**
at a strict return and at a second depth before or after it. The two outside tests
ask for a tail difference close to a half-integer. This avoids
the distinction between two ways in which an integer prediction
can have the wrong parity. The tolerance tends to zero with
no increase in the coefficients.

We prove the supply of pairs unconditionally. Success of either
outside test at unbounded scales is equivalent to irrationality
and remains open.

## 1. Pairs with a second rounding condition

Use [the repeated-gap parameters](chen-repeated.md#1-result),
with $L=\ln X$, $B=\ln L$, $D=\sqrt{B\ln B}$ and
$$
 H=H_X=\lfloor X e^{-cL/D}\rfloor,\qquad
 b_X=\lceil 2.5X\rceil,\qquad I_X=[b_X,b_X+H].
$$
Take any positive $\gamma,\alpha,\beta,\lambda,u,w$ with
$$
             \gamma+\alpha+\beta+\lambda<2 .
$$
As there, $c>0$ is sufficiently small in terms of the parameters.
Write $a_i=\varphi(i)/2$, $P_2=0$, $P_i=2P_{i-1}+a_i$ for
$i\ge3$, $T_i=\sum_{l\ge0}2^{-1-l}a_{i+l}$. For $n>v$ let
$$
  P(t)=P_{n+t-1}-P_{v+t-1},\qquad T(t)=T_{n+t}-T_{v+t},
  \qquad P=P(0),\quad T=T(0).
$$

At each large integer scale we obtain a collection of
$X^{1-o(1)}$ disjoint pairs in $I_X$. They satisfy **all**
the conclusions of the repeated-gap theorem, including
$2a_n+a_{n+1}=2a_v+a_{v+1}$, $a_n\ne a_v$, even gap and
visible levels $m,r,m+2$ with $m-r\ge\gamma B$. In particular
$$
 2^R\mid P,\qquad |T-J|\le 2^{-\beta B},\qquad
                     J\in 2^h\mathbb Z\setminus\{0\},
 \quad h=\lfloor\alpha B\rfloor,\quad
 R=\lfloor2B-B^{4/5}\rfloor+\lceil uB/\ln 2\rceil .             \tag{1}
$$
In addition, with $U=8H$, we have
$$
                      |T(U)-J_U|\le 2^{-\lambda B},
                       \qquad J_U\in\mathbb Z.                 \tag{2}
$$
For a sufficiently small $\delta>0$ one may also require
$$
       a_{i-j}\text{ even}\qquad(i=n,v,\quad1\le j\le\delta L).
                                                                    \tag{3}
$$
Here $\delta$ may depend on the fixed sieve constants.

**Proof of (2).** Append to the [matching key](chen-repeated.md#3-supply-and-collisions)
the coordinate $\lfloor 2^{\lambda B}\{T_{i+U}\}\rfloor$ at
each center $i$, with braces denoting fractional part. Its only
cost is a factor $O(2^{\lambda B})$ in the key count. Choose
the slot constant $\nu$ there with
$$
       \zeta(2)\nu^2> 2+u+w+(\alpha+\beta+\lambda)\ln2.
$$
The first bad-pair ratio becomes at most
$2^{(\gamma+\alpha+\beta+\lambda-2+o(1))B}$ and the second
is $\ll2^{(\alpha+\beta+\lambda)B}\exp(-4B+o(B))$.
Both tend to zero. All subsequent visibility and gap counts
apply without change. As in [the original rounding argument](chen-rounding.md#3-adding-the-fractional-condition-to-the-match)
one can halve bin widths and compute the tail coordinates
to error $O(1/X)$ with $\lceil 2\log_2 X\rceil$ terms.
This works even across the discontinuity of the fractional part,
since the final comparison is to a lattice.

**Proof of (3).** Do this deletion before matching. Above four,
the odd half-totients occur only at odd prime powers and their
doubles. The cases with exponent at least two cost
$O(\sqrt X L^2)$ centers over every shift here, negligible
relative to the supply $H\exp(-O(B\ln B))$.

For primes and twice primes use the supply progressions
$c_1\mid i,\ d_*\mid i+1$ from [the short interval construction](chen-interval.md#3-the-short-interval-chen-count),
with $2\Vert c_1d_*$ and all odd prime factors of $c_1d_*$
larger than $X^{1/B^6}$. The two forms $i/c_1,(i+1)/d_*$
are rough through $X^{.09}$. If $i-j$ is prime or twice prime,
it has no odd prime divisor up to $X^{.09}$. At odd primes
$p>3$ not dividing $c_1d_*j(j+1)$ we thus exclude three
distinct classes of the progression parameter. At $p\mid j(j+1)$
outside $c_1d_*$ still use the first two classes. The
[upper sieve by prime bands](chen-collision.md#2-the-one-dimensional-sieve)
works on this progression of length $\gg X^{.98}$, giving
$$
 \ll\frac H{c_1 d_* L^3}
           \prod_{p\mid j(j+1),\ p>3}\left(1+\frac1{p-3}\right).
$$
Omitting primes dividing the two multipliers costs a bounded
factor by their sizes. The displayed product has bounded mean
for $1\le j\le Z$ uniformly in $Z\ge1$. Indeed if
$g(j)=\prod_{p\mid j,\ p>3}(1+1/(p-3))$, the mean of $g(j)^2$
is bounded by $\prod_{p>3}(1+(g(p)^2-1)/p)<\infty$ by
squarefree expansion. Use Cauchy–Schwarz on $g(j)g(j+1)$.
Summing first over the shifts and then with the original
reciprocal weights proves a loss $O(\delta)$ relative to the
supply. Take $\delta$ small enough.

## 2. The exact tests

For the common depths $X\le K\le1.03X$ at which the pair is
odd, fix the signed positions
$$
                         +(n-1-K),\qquad -(v-1-K)
$$
where the signs indicate coefficients. At depth $K+t$ their
prefix and forward tail are exactly $P(t),T(t)$. They are
legal for every $|t|\le9H$ by the linear slack in the position
bounds and $H=o(X)$. There are $\gg X/L$ choices of $K$ per
pair. In particular no new primality request on the translated
positions is needed.

**Theorem.** Choose either the earlier or the later test below.
If $S=\sum_{i\ge1}2^{-i}\varphi(i)$ is irrational,
there are arbitrarily large $X$ for which the following holds at
**every** integer scale in $[X,X+H_X]$, using each scale's
parameters. For **every** pair in Section 1 there is an
integer in the corresponding range
$$
              \text{earlier}\quad h\le d<7H,\qquad \text{later}\quad H<t\le 8H
$$
satisfying the **chosen line** of
$$
 \begin{aligned}
  \operatorname{dist}(T(-d-1),\mathbb Z+1/2)&\le
                              2^{-d-1-\beta B},\\
  \operatorname{dist}(T(t-1),\mathbb Z+1/2)&\le
                              2^{t-8H-1-\lambda B}.             \tag{4}
 \end{aligned}
$$
The two runs of scales may differ. Even the coarser uniform
tolerances $2^{-h-1-\beta B},2^{-1-\lambda B}$ suffice for the
converse. Either test succeeding for one pair per scale at
unbounded scales forces irrationality. In fact if $S$ has
odd denominator part $q$ then each tail difference here is
eventually in $q^{-1}\mathbb Z$, at distance $\ge1/(2q)$ from
a half-integer.

One can take both uniform errors $O(L^{-\xi})$ for any fixed
$\xi<\ln 2$, by choosing $\alpha+\beta$ and $\lambda$ close
to one and $\gamma$ small. For a single test one can take
any $\xi<2\ln 2$ by giving almost the whole budget to that
test. The earlier test needs only (1) and works on the original
[repeated-gap pairs](chen-repeated.md#1-result) as well. The exact return is at the original three depths,
with no claim of equal weighted totients at the test depths.

## 3. Proof by comparing two integer labels

For any relevant shift put
$$
       Z(t)=P(t)+T(t)=2^t(2^{n-2}-2^{v-2})(S-3/4).
$$
The two **integer** labels to inspect are
$$
                      V_0=P+J,\qquad V_U=P(U)+J_U.
$$
Fix $e=0$ for the earlier test or $e=8$ for the later test.
At the scales in the theorem we will have
$$
         2^{7H}\nmid V_{eH}.               \tag{5}
$$
Given (5) let $d=v_2(V_0)$ or $t=U-v_2(V_U)$, respectively.
In the earlier case $d\ge h$ by (1), and dividing $Z(0)$ by
$2^d$ places $Z(-d)$ within $2^{-d-\beta B}$ of an odd integer.
In the later case dividing $Z(U)$ by $2^{U-t}$ places $Z(t)$
within $2^{t-U-\lambda B}$ of an odd integer.
Halving once and removing the integer prefix gives the chosen line of (4).

Suppose (5) fails at some scale, allowing any pair but keeping
$e$ fixed. With $\theta=S-3/4$ and $q_X=2^{n-b_X}-2^{v-b_X}$
this gives
$$
     \|q_X2^{A_X}\theta\|\le 2^{-7H_X},\quad 1\le q_X\le 2^{H_X},
 \qquad A_X=b_X-2+(e-7)H_X,             \tag{6}
$$
where $\|\cdot\|$ denotes distance to the nearest integer.
Indeed divide the approximation of $Z(eH)$ by $2^{7H}$.

If every sufficiently late $[X,X+H_X]$ contains a failing scale,
consecutive failing scales $X<Y$ satisfy $Y-X\le1+H_{X+1}$.
The unfloored function defining $H$ has derivative $o(1)$, so
$H_Y/H_X\to1$ and $|A_Y-A_X|\le(2.5+o(1))H_X$ for fixed $e$.
Put $A_*=\max(A_X,A_Y)$. The fractions approximating $\theta$
in (6) have denominators $q_X2^{A_X},q_Y2^{A_Y}$. If distinct,
they differ by at least $1/(q_Xq_Y2^{A_*})$. The sum of errors
times $q_Xq_Y2^{A_*}$ is at most
$$
    q_Y 2^{A_*-A_X-7H_X}+q_X 2^{A_*-A_Y-7H_Y}=o(1).
$$
Thus the fractions eventually agree. Their limit $\theta$ is
rational, proving the assertion by contraposition. This proof
also works if any failure supplies (6) with any integer $q_X$
in the indicated range.

**Why the runs are separate.** Switching $e$ between consecutive
failures changes $A_X$ by about $8H_X$ even at nearly identical
scales. There is a limitation to using only the doubling
identity here. Replace $\theta$ by the irrational
$\sum_{j\ge1}2^{-2^j}$ and consider the fractional parts of
$Z(s)$ alone. For a half-integer test of tolerance below $1/4$
at shift $s$, one of the first two binary digits of
$2^{n+s-2}\theta$ or $2^{v+s-2}\theta$ must be one. Otherwise
both fractional parts are below $1/4$. For the earlier test these
digits lie in the interval $[b_X-7H-2,b_X+H-h-1]$, counting
from digit one after the point. For the later test they lie in
$[b_X+H-1,b_X+9H]$. The intervals are disjoint and together
span $o(X)$ digits around $2.5X$, so at most one contains a one.
This example concerns the doubling identity alone.

## 4. Odd integers and the original two sites

For the earlier test with the $d$ from (5), if $d+1\le\delta L$
then $P(-d)$ is even by (3). In that case $T(-d)$ is within
$2^{-d-\beta B}$ of an **odd** integer. If $d+1>\delta L$
the earlier half-integer test already has error
$O(X^{-\delta\ln 2})$. In particular $d<R$ gives the original
sought shortfall $v_2(J)=d<R\le v_2(P)$ without translation.
We have no bound forcing $d<R$.

For the later test, $2^tP$ is even. The same division that
gave (4) therefore gives an odd integer $N$ with
$$
                    |2^tT-N|\le 2^{t-U-\lambda B}.
$$
For every integer $0\le j<\min(h,\lambda B/2)$ set
$$
                  M_j=1+2^{t+j},\qquad J_j=J+2^jN.
$$
Then
$$
 |M_jT-J_j|\le 2^{-\beta B}+2^{j-\lambda B}=o(1),\qquad
                v_2(J_j)=j<R\le v_2(M_jP).                    \tag{7}
$$
The original two sites now use an odd multiplier with just
**two** binary digits set, preserving the levels, exact recovery
and odd pairing. Its bit length can be as large as $8H+O(B)$.
Under rationality [the rounded prediction](chen-rounding.md#4-what-the-rounded-integer-must-predict)
gives $T=J\in2^R\mathbb Z$ eventually, excluding (7).
The unit signs in (4) avoid the large multiplier.

For a finite version of (4), use the uniform tolerances and
take the first
$$
      \lceil\log_2 X+(2+\alpha+\beta+\lambda)B\rceil+6
$$
terms at each site. The error after $l$ terms at $i$ is at
most $(i+l+1)2^{-l-1}$ by $a_i\le i/2$. Thus for either
test the truncation error is little-oh of its uniform tolerance.
Doubling that tolerance for the truncated test gives the same
equivalence to irrationality.

## 5. A finite check

The [integer verifier](experiments/adjacent/returns/bracket.py)
takes $n=10908057,v=10574877,K=4194325$. The signed positions
$+6713731,-6380551$ give odd pairing and levels $7,3,9$.
Here $J=147384$, $U=168888$, $J_U=-141160$, so $d=3$ and
$t=168884$. With this numerical choice of $U$ the two tests
happen to work together.
$$
 \begin{aligned}
  0 &< -101241/2-T(-4) < 1/703214,\\
  0 &< T(168883)-348833/2 < 1/192122.
 \end{aligned}
$$
Also $(1+2^{168884})T$ lies less than $1/81019$ below an odd
integer. The computation uses 96 terms per tail and bounds the
remainder. This checks the arithmetic independently of the
asymptotic interval size.
