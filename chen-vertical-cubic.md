# A cubic constraint on two rows of the vertical cycle

For two adjacent rows of a [vertical cycle](chen-vertical-cycle.md),
translate the lower centers by one step and the upper centers by
three. The carry multipliers are $2$ and $8$. Thus the cube of
the lower carry and the upper carry have **the same multiplier**.
We prove that their ratio is constant modulo a large power of
three on almost every short interval, yet no single ratio can
account for a positive proportion of the whole sample.
We also get cancellation for phases involving the cube, even
in combination with the two original carries.

These conclusions are unconditional for the integer prefixes.
They would hold also for the actual rounded **forward** differences
if the sum were rational. The coincidence of multipliers means that
the cubic term cannot simply be appended to the
[distinct-slope estimate](earlier-translates.md#3-rotation-at-powers-of-three).
The main step here is to rule out concentration of the combined
coefficient of the repeated multiplier.

## 1. The two observations

Write $L=\ln X$, $B=\ln L$, $I=(X,2X]\cap\mathbb Z$ with
$X$ a large integer. Fix any integer $2L\le d\le X$ and put
$$
 a_n=\varphi(n)/2,\quad P_2=0,\quad P_n=2P_{n-1}+a_n,\quad
 T_n=\sum_{j\ge0}2^{-j-1}a_{n+j}\qquad(n\ge3).
$$
Our prefix observations are
$$
 U_n=P_{n+d-1}-P_{n-1},\qquad V_n=P_{3(n+d)-1}-P_{3n-1}.       \tag{1}
$$
For the forward test replace $U_n,V_n$ respectively by the nearest
integers to
$$
              T_{n+d}-T_n,\qquad T_{3(n+d)}-T_{3n}.             \tag{2}
$$
Use the first $\lceil 2\log_2 X\rceil$ terms per tail in this
rounding and choose the smaller integer in a tie.

All the results below apply to (1). They apply to (2) under the
assumptions that $S=\sum_{n\ge1}2^{-n}\varphi(n)$ is rational
and $d$ is a multiple of the order of two modulo the odd part
of its denominator, taking order one for modulus one. Indeed
$P_{n-1}+T_n=2^{n-2}(S-3/4)$ makes both differences integral
eventually. The truncations cost $O(1/X)$ and recover them
exactly. In particular no trial denominator is needed when $d$
has the factorial tag of the
[vertical pairs](chen-vertical-pair.md#2-simultaneous-rounding-and-a-test-on-a-single-row).

Write $v=v_3$, with $v(0)=+\infty$. For every fixed positive
integer $k$, uniformly for $t\ge1$ and $b,c\in\mathbb Z_3$
with $\min(v(b),v(c))=0$, we have
$$
 \frac1X\#\{n\in I:v(bV_n+cU_n^3)>t\}
                  \ll_k t^{-k}+B^{-k/2}.                        \tag{3}
$$
In addition, put
$$
 r=\lfloor B/20\rfloor,\qquad Q=3^r,\qquad N=\lfloor L^{1/4}\rfloor.
$$
The following two statements hold for every fixed $A>0$.

* On all but $O_A(XB^{-A})$ intervals $[n,n+N)$ starting in $I$
  the projective ratio $[V:U^3]$ modulo $Q$ exists and is constant.
  Divide the two coordinates by their greatest common power of three,
  then reduce modulo $Q$ and identify pairs differing by a unit
  factor. A zero pair is undefined. Any **prescribed** ratio occurs
  at only $O_A(XB^{-A})$ individual positions, by (3) with a
  primitive linear form killing its representative.
* Put $e(x)=\exp(2\pi i x)$. For any integer triple satisfying
  $\min_j v(h_j)\le r-\lceil\sqrt B\rceil$, uniformly in the triple,
  $$
   \sup_{J\subseteq I,\ \alpha\in\mathbb R}
    \frac1X\left|\sum_{n\in J} e\left(\alpha n+
       \frac{h_1 U_n+h_2 V_n+h_3 U_n^3}{Q}\right)\right|
      \ll_A B^{-A},                                           \tag{4}
  $$
  where $J$ runs through intervals. On all but $O_A(XB^{-A})$
  of the intervals $[n,n+N)$ just considered the sum over the
  interval, with normalization $1/N$, is $O(L^{-\eta})$
  for an absolute $\eta>0$, simultaneously for $0<\max|h_j|\le B^C$
  and all real $\alpha$, for any fixed $C$ (constants can also
  depend on $C$). Thus even on these intervals the three coordinates
  $(U_n,V_n,U_n^3)/Q$ are jointly equidistributed on the real torus
  in the limit, despite the projective constraint.

For a lower row of scale $Y$ with its partner at scale $3Y$, take
$X=\lfloor2Y\rfloor$ and $d$ its gap. One can discard gaps below
$2L$ in the [cycle construction](chen-vertical-cycle.md#2-keeping-the-same-four-links)
since the number of distinct gaps is a fixed power of the scale,
and the original gaps scale by $3^{A'}=Y^{o(1)}$ for array height
$A'$. We have $d=o(Y)$. Restricting $n$ to $[2.46Y,2.54Y]$
still gives positive relative length. Both rows then use their
original physical positions with odd pairing at legal depths,
since the positions are between $1.46$ and $1.48$ times the
respective scales and the larger center determines the depth.
The tests concern **translations** of the link, without requiring
a strict drop at the translated centers. A violation of these
bounds for the forward observations along unbounded scales would
prove irrationality. We have no such violation.

## 2. Low valuations in the increments

We use the short interval and moment arguments of
[the valuation estimates](valuation-moments.md), at the fixed
prime three. Their parameter $\ln\ln X$ is called $B$ here.
For $1\le j\le\sqrt B$ write
$$
       \delta=\delta_j=e^{-B/2}(B/3)^j/j!,\qquad
       h=\lceil B^{40k}/\delta\rceil .
$$
At step $n$ the six arguments, in order, are
$$
     n,\quad n+d,\quad 3n+1,\quad 3n+2,\quad
                         3(n+d)+1,\quad 3(n+d)+2.            \tag{5}
$$
The valuation of an argument $m$ means $v(a_m)$.
We record three estimates used below.

1. Outside $O_k(XB^{-k})$ starts $x\in I$ the $h$ steps
   $x\le n<x+h$ have $\gg_k h\delta$ occurrences of valuation
   exactly $j$ at the first argument, and also $\gg_k h\delta$
   occurrences among the third and fourth arguments together.
   For the first use [the short interval estimate (3)](valuation-moments.md#1-counting-bounds-and-the-short-interval-estimate),
   shifting the start by one, dropping a boundary start if needed.
   For the other two, use that proof at scale $3X$ on arguments
   coprime to three. In the [subset in Section 1.1](valuation-moments.md#11-a-subset-and-a-long-interval-lower-bound)
   impose $3\nmid m$ on the integers being counted. The lower
   bound there already uses only primes different from three.
   Extraction and insertion of the good primes in
   [the Dirichlet polynomial estimates](valuation-moments.md#2-dirichlet-polynomial-bounds)
   preserve this extra condition, so all bounds remain valid.
   The resulting length at $3X$ is $(1+o(1))h<3h$, uniformly
   since $\ln\ln(3X)=B+O(1/L)$. Start at $3x$ and retain the
   coprime arguments. The starts $3x$ are distinct.
2. Any one of the arguments has valuation $\le j$ at
   $O_k(X\delta)$ steps. For $m\le 2k$ distinct occurrences
   with step offsets fixed, the joint upper bound is
   $$
               \ll_k X\delta^m\prod_{u<v'} S_0(s_u-s_{v'}),
       \quad S_0(D)=\prod_{\substack{\ell\mid D,\ \ell> 2k+3\\
                                      \ell\equiv1\bmod 3}}
                                (1-2k/\ell)^{-1}.              \tag{6}
   $$
   Here $s_u$ are the **tripled offsets**. An argument at step
   $x+a$ has form $x+a+\epsilon d$ or $3(x+a+\epsilon d)+z$,
   giving $s=3(a+\epsilon d)+z$ with $z=0$ for the first form,
   $z=1,2$ for the second, and $\epsilon=0,1$. The step offsets
   considered here lie in a range of length $o(L)$, so distinct
   occurrences have distinct $s$ since $d\ge2L$.
   The proof of [the sieve bound (2)](valuation-moments.md#1-counting-bounds-and-the-short-interval-estimate)
   applies verbatim after excluding three and the finitely many
   small primes through $2k+3$. At each remaining sieving prime
   the forbidden roots are $-s_u/3$, hence distinct except at
   divisors of the differences in (6). The same count works
   for steps in $[X,2X+2h]$.
3. For $1\le R\le1/\delta$, $hR\delta^2\ge1$, let $Y(x)$ count
   ordered pairs of distinct occurrences of valuation $\le j$
   with the first step in $[x,x+h)$ and the second at distance
   at most $R$ from the first, allowing the same step. Then
   $$
                   \sum_{x\in I}Y(x)^k\ll_k X(hR\delta^2)^k.    \tag{7}
   $$
   In [the moment calculation](valuation-moments.md#3-counting-close-pairs-in-a-short-interval)
   use vertices labeled by the step offset and one of the six
   argument types. A graph with $m$ vertices and $a$ components
   has $m\ge2a$. Choose a root step in each component among
   $h$ possibilities and each spanning-tree difference in
   $[-R,R]$. For two distinct vertices a tripled offset difference
   varies injectively when varying one tree difference on their
   path or one root for distinct components. Its fixed moments of
   $S_0$ with zero omitted are bounded on average by
   [the translated interval estimate (12)](valuation-moments.md#5-two-translated-increments).
   The lengths there apply since $R,h=e^{B/2+o(B)}$ and
   $d\le X$. A progression of step three costs a constant by
   enlarging to its enclosing interval. Hölder's inequality over
   the factors in (6) bounds the pattern contribution by
   $O_k(Xh^a R^{m-a}\delta^m)$, sufficient for (7).

## 3. Why cubic cancellation cannot persist

Put $D_n=bV_n+cU_n^3$ and $A_n=a_{n+d}-a_n$.
For (1) the two recurrences are
$$
 \begin{aligned}
 U_{n+1}&=2U_n+A_n,\\
 V_{n+1}&=8V_n+4(a_{3(n+d)}-a_{3n})
        +2(a_{3(n+d)+1}-a_{3n+1})+a_{3(n+d)+2}-a_{3n+2}.
 \end{aligned}
$$
For (2) under rationality reverse all increment signs.
The proof works for arbitrary initial states in $\mathbb Z_3$.
In either case the apparently additional arguments at multiples
of three satisfy
$$
                       a_{3m}=(2+\mathbf1_{3\mid m})a_m .
$$
The cubic increment $(2U_n+A_n)^3-8U_n^3$ is
$12U_n^2 A_n+6U_n A_n^2+A_n^3$, with $-A_n$ in place of $A_n$
when the signs reverse.

Fix $z=v(U_n)$ finite and write
$$
             w=w(z)=\min\{v(b),\,v(c)+1+2z\}\le1+2z.
$$
If all six valuations in (5) are at least $l\ge z+2$, then
$z$ is unchanged in the step and $v(D_{n+1}-8D_n)\ge w+l$.
Indeed the last two cubic terms have higher valuation than
$v(c)+1+2z+l$ when $c\ne0$. If precisely one valuation is $l$
and the others exceed $l$, equality holds in the following cases.

* If $w=v(b)$, take the hit at the third or fourth argument.
  Only its upper-row term contributes at $w+l$, even if the
  two quantities in the minimum are equal.
* Otherwise take the hit at the first argument. The linear term
  in the cubic expansion alone contributes at $w+l$.

This proves the jump rule in both directions across a clean step
because $2$ and $8$ are units at three.

We include the density iteration to handle the dependence of $w$
on the state. Put $J=\lfloor\min(t/2,\sqrt B)\rfloor$, taking
$J$ sufficiently large in terms of $k$ since otherwise (3)
is trivial. By [the two-increment bound](valuation-moments.md#5-two-translated-increments),
$z>J/20$ costs $O_k(X(J^{-k}+B^{-k/2}))$ positions.
For $J/2\le j\le J$ set
$$
 E_j=\{n\in I:v(U_n)\le J/20,\quad v(D_n)>j+w(v(U_n))\},
 \qquad \beta_j=|E_j|/X .
$$
With $b_0=100k$ and $j-b_0\ge J/2$ we show
$$
 \beta_j\le\beta_{j-b_0}-c_k\beta_{j-b_0}^{1+1/k}
                 \quad\text{if }\beta=\beta_{j-b_0}\ge B^{-k/2}.  \tag{8}
$$
Use $h,\delta$ at this $j$. Discard starts in $E_{j-b_0}$
within $2h$ of the boundary or with a valuation $\le j-b_0$
among the six arguments during the next $h$ steps, including
the start. This costs
$$
 \ll_k h+Xh\delta_{j-b_0}\ll_k XB^{-10k}
$$
by $\delta_{j-b_0}/\delta_j\le(3/\sqrt B)^{b_0}$.
Also discard exceptions to Section 2, part 1. We retain
$\gg\beta X$ starts. Along these windows $z,w$ are constant
and the states remain in $E_{j-b_0}$. Counting the designated
type for that window gives $\gg_k\beta Xh\delta$ hits at $j$.

Take $R=\lfloor c_0\beta^{1/k}/\delta\rfloor$ for sufficiently
small fixed $c_0>0$ depending on $k$. Then $1\le R\le1/\delta$
and $hR\delta^2\gg_k B^{40k-1/2}$. By (7) and Hölder the hits
with another occurrence at valuation $\le j$ within $R$ steps,
counted over these starts, cost
$$
 \ll_k \beta^{1-1/k}XhR\delta^2
                   \le c_0\beta Xh\delta
$$
up to a constant depending on $k$. Thus at least
$\gg_k\beta X\delta$ distinct isolated hits remain, dividing by
the maximum multiplicity $h$. At each such step $n$, one of
$D_n,D_{n+1}$ has valuation at most $j+w$, and both have
valuation above $j-b_0+w$. On the chosen side this valuation
and $z$ persist for $\lfloor R/2\rfloor$ positions because all
other valuations in that neighborhood exceed $j$. These pieces
are disjoint and lie in $E_{j-b_0}\setminus E_j$, proving (8).
Iterating from $\lceil J/2\rceil$ in steps of $b_0$ gives
$\beta_J\ll_k J^{-k}+B^{-k/2}$, since at each stage above
threshold the inverse $k$th root increases by a fixed positive
amount unless the set becomes empty. As $J+w\le t$ on the
retained states, this proves (3).

## 4. The ratio and the real torus

For all but $O(Xe^{-.3B})$ steps every argument in (5) has
valuation at least $r$. This follows from
[the elementary exponential moment bound (5)](earlier-translates.md#2-integer-trajectories),
applying its proof up to $13X$ and using injectivity of each
argument. Hence except at $O(XNe^{-.3B})$ starts the states
throughout $0\le j<N$ satisfy
$$
             U_{n+j}\equiv2^jU_n,\qquad
             V_{n+j}\equiv8^jV_n\pmod Q.                       \tag{9}
$$
For the projective assertion after dividing out powers of three,
use (9) instead modulo $3^{r+\lceil\sqrt B\rceil}$. The extra
threshold costs $e^{O(\sqrt B)}$ in that exponential moment
bound, harmless since $N\le e^{B/4}$. Except on
$O_A(XB^{-A})$ starts $v(U_n)\le\sqrt B/4$ by the
two-increment bound. Thus the common power divided out has
exponent at most $3\sqrt B/4$ and remains unchanged. Both
coordinates then multiply by the same unit $8^j$ modulo $Q$,
proving the ratio assertion.

For the short-interval claim in (4), apply (3) to the primitive
part of $(h_2,h_3)$ when this pair is nonzero. After restoring
the common power of three,
$$
             v(h_2 V_n+h_3 U_n^3)\le r/4
$$
except at $O_{A,C}(XB^{-A})$ starts, simultaneously for all such
pairs with coordinates bounded by $B^C$. Indeed their common
valuation is $O_C(\ln B)$ and we can take $k$ arbitrarily large
before a union bound. The same argument with the two-increment
bound works for $h_1 U_n$ when $h_1\ne0$. On each retained
interval, by (9), we sum the phase
$$
        Q^{-1}\big((h_1U_n)2^j+(h_2 V_n+h_3U_n^3)8^j\big)
                      +\alpha j
$$
up to a constant. For length $2\cdot3^{r-1}$ its normalized sum
is $O(3^{-c r})$ uniformly in $\alpha$ by
[the rotation estimate (6)](earlier-translates.md#3-rotation-at-powers-of-three)
with slopes one and three. Consecutive blocks of this length
satisfy the same estimate since the valuations are unchanged.
The omitted length costs $O(3^r/N)$, also a negative power of $L$.
This proves the simultaneous local assertion.

For (4) on the full range of frequencies first divide all three
coefficients and $Q$ by $3^a$ where $a=\min_j v(h_j)$. The new
exponent $r'=r-a$ is at least $\sqrt B$. If the first coefficient
is now a unit, use the two-increment bound. Otherwise the last
two coefficients form a primitive pair, so use (3). Outside
$O_A(XB^{-A})$ starts the corresponding coefficient of $2^j$
or $8^j$ has valuation at most $r'/4$. The same rotation estimate
with $r'$ gives $O(3^{-c\sqrt B}+3^r/N)$ on those intervals.
Average over the $N$ forward shifts of the interval $J$, with
boundary cost $O(N/X)$, to obtain (4). This argument only needs
one fixed triple at a time for the full range in (4).
