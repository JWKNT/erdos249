# Many large coefficients after dyadic summation

[The cost of individual zeros](paired-slope-cost.md) concerns
cancellation separately at each offset. With dyadic weights the
different offsets can cancel against each other too. We prove
that many distinct ratios must survive even then. In the
[application to the full signed tail](paired-slope-tail.md) a
second prime makes one of these coefficients visible after summing
over all the ratios.

## 1. A weighted sum on each ratio

Fix $0<\epsilon<1$, $\delta>0$
and a constant $C>0$. Take finitely many positive rational slopes
$s$, integer weights $w_{s,b}$ with integer offsets satisfying
$$
 |b|\le d^{4/3},\quad b_+-b_-\le 2d^{11/10},\qquad
 \sum_b |w_{s,b}|\le 2^{(1-\epsilon)d}\quad\text{at each }s.
$$
Here $b_-,b_+$ are the least and greatest offsets. For $k\ne0$
use any positive integers $c_{s,k}\le d^C$, common to occurrences
of that input. For each nonzero rational $r$ put
$$
 W_r=\sum_{s,b}\sum_{\substack{1\le u\le d\\(b+u)/s=r}}
               2^{-u} w_{s,b}c_{s,b+u},\qquad
 \mathcal B=\{r\ne0:\|W_r\|>2^{-\delta d}\}.
$$
Here $\|\cdot\|$ denotes distance to the nearest integer.
Let $C_s=\sum_b 2^b w_{s,b}$, assume
$E=\{s:C_s\ne0\}\ne\varnothing$, and write $g$ for the rational
gcd on $E$. For a set of positive rationals let $\operatorname{rk}$
mean the dimension over $\mathbb Q$ of the span of its prime
valuation vectors.

**Claim.** Some $o\in E$ satisfies
$$
 \boxed{\displaystyle
 \ln(o/g)+(\ln d)^2\operatorname{rk}\{o|r|:r\in\mathcal B\}
             \gg_{\epsilon,\delta,C} d\ln d .}                   \tag{1}
$$
In particular, if $\max_s\ln(s/g)=o(d\ln d)$ on $E$, there
are $\gg d/\ln d$ multiplicatively independent exceptional
absolute labels. Indeed rescaling removes at most one dimension
of the span. Even a common rescaling giving integer product
labels has this property. These assertions concern the
coefficients before adding the values at different ratios.

## 2. Directed steps and the exact defect

Set $D=\lfloor d\min(\epsilon,\delta,1)/4\rfloor$,
$h_s=\lfloor\log_2|C_s|\rfloor$, $l_s=v_2(C_s)$. These are
integers with $b_-\le l_s\le h_s\le b_++(1-\epsilon)d$.
At a nonexceptional label, collecting by $k$ gives
$$
 \left\|\sum_{s\in E,\ b_-<k\le b_++d,\ k/s=r}
                  C_sc_{s,k}2^{-k}\right\|
       \le 2^{-\delta d}+(b_+-b_-+d)d^C2^{-\epsilon d}.          \tag{2}
$$
Terms with $k\le b$ are integral. In the tail with $k>b+d$
use the height bound and at most one slope per $k$ on this label.
Missing multipliers in the expanded range may be set to one.

Use $D/8\le j\le7D/8$, $e\in\{1,-1\}$, and set $b=h_s$ for
$e=1$, $b=l_s$ for $e=-1$. Suppose $b+j=ep$ with $p$ prime.
If $r=ep/s$ is nonexceptional, there is another $s'\in E$ with
$k'=rs'$, $b_-<k'\le b_++d$, and
$$
   s'/s=|k'|/p,\qquad e(j'-j)\le R=O_{C}(\ln d),
   \qquad j'=k'-b',                                             \tag{3}
$$
where $b'$ uses the same sign choice at $s'$. For $e=1$ the
tested term has magnitude in $[2^{-j},2d^C2^{-j}]$, less than
$1/4$ and greater than twice the right side of (2). The other
terms have total absolute value at least $2^{-j-1}$, giving
(3) by their polynomial count. For $e=-1$ the tested term has
reduced denominator $2^{j-v_2(c_{s,ep})}$. Some other term has
at least as large a reduced denominator, since otherwise the
distance in (2) would be at least $2^{-j}$. This proves (3)
in both signs.

Use the undirected graph on slopes joining the responses in (3)
to their sources. Include both endpoints of each slope in every
ball containing that slope. Write
$$
 x=b/D,\quad F=\tfrac12\big(x^2-\sum_q(q/D)^2v_q(s)\big).
$$
At each directed step the exact formula is
$$
 F'-F=\frac jD(x-x')+L,\qquad
 L=\frac{(b'+j)^2-\sum_q q^2v_q(|k'|)}{2D^2}.                   \tag{4}
$$
Here and below $q$ runs over primes. Since $e(b'+j)\ge |k'|-R$,
the elementary bound $\sum q^2v_q(n)\le n^2$ gives
$L\ge-O(d^{-2/3}\ln d)$. This includes $|k'|<R$ by using
$(b'+j)^2\ge0$.

## 3. Keeping enough mass for all paths at once

Let $o$ be a slope with an endpoint maximizing $F$. Use
$H_i(u)=\max(F+ux)$ on the ball of radius $i$ about $o$. Take
$$
 \rho=D^{-1/8},\quad T=\lfloor D^{3/4}\rfloor,\quad
 \lambda=2^{-16},\quad
 \mathcal D=\{2^{-i}:\rho\le2^{-i}\le\lambda/4\},\quad
 J=|\mathcal D|\sim\frac{\ln D}{8\ln2}.
$$
The full range of $x$ has width $A=O_{\epsilon,\delta}(D^{1/10})$.
This controls the Lipschitz constants of **differences** of the
envelopes even for far negative offsets. The integral averaging
and supremum estimate of [Section 2](paired-slope-cost.md#2-a-uniform-approximation-by-a-smaller-ball)
give $i+J\le T$ with $H=H_{i+J}$ satisfying
$$
        0\le H-H_i\ll (1+A)\sqrt{J/T}=o(\rho^2)
                  \quad\text{on }[0,1].
$$
Here the exponent on $D$ is $1/10-3/8=-.275<-1/4$.

Use $\Theta,w_\nu,W$ of [Section 3](paired-slope-cost.md#3-the-inverse-function-and-its-mass-across-scales)
for $\nu\in\mathcal D$. We need slightly more of the entropy
inequality. Put $f=\Theta'$ and $g_\nu(t)=\nu^{-1}\int_{t-\nu}^t f$.
For $a=g_\nu(t),b=g_\nu(t+\nu)$ let $z=|a-b|/(a+b)$, zero when
the denominator vanishes, and
$$
 \Phi(z)=\tfrac12((1+z)\ln(1+z)+(1-z)\ln(1-z)).
$$
The gap in convexity of $x\ln x$ at this pair equals
$(a+b)\Phi(z)/2$. Across all scales use probability measure
$(a+b)\,dt/J$ with counting measure on scales, since $\int f=1/2$.
By telescoping and Jensen, writing $\bar z$ for its mean of $z$,
$$
 \Phi(\bar z)\le\mathbb E\Phi(z)
      \le \frac{\ln(2A+4)}{J}
      \le (4/5+o(1))\ln2<\Phi(.95).
$$
Indeed the support of every $g_\nu$ and $g_{2\nu}$ is in an interval
of length at most $A+2$, and $0\le g\le1$. Numerically
$\Phi(.95)>.576$ and $.8\ln2<.555$. Thus
$\int W=J(1-\bar z)/2\ge J/40$. Removing $|t|<2^{-8}$
costs at most $J/128$, still leaving $\gg J$.

## 4. Paths with a fixed signed prime

For such a $t$ with $W(t)>4\rho/\lambda$, let $\theta=\Theta(t)$,
$x_*=t-\theta$, $U=H(\theta)-F-\theta x$, $a=|x-x_*|$,
$R_x=\max(\rho,\sqrt U,a)$. At every endpoint in the large ball,
[the inverse-function estimate (6)](paired-slope-cost.md#4-how-many-scales-can-one-exchange-cross)
gives
$$
              w_\nu(t)\le2U/(a\nu)\qquad(0<\nu\le a/2).
$$
Start at any endpoint maximizing $F+\theta x$ in the smaller
ball, so $U\le\rho^2$. If $a\ge\lambda$, summing the last bound
would give $W(t)\le4\rho/\lambda$. Thus $a<\lambda$. This endpoint
has the required type for $e=\operatorname{sgn}t$. Indeed maximizing
over the two endpoints of the same slope maximizes $(x+\theta)^2$,
and $x+\theta$ has the sign of $t$. The positive choice must then
be $h_s$, the negative one $l_s$, with the two allowed to coincide.

Fix any $ep$ with $|ep/D-t|\le\rho$. Then $p\ge D/512$ for
large $D$. At each current endpoint with $a<\lambda$ take
$j=ep-b$, so $|j/D-\theta|\le\rho+\lambda$ and (3) applies
unless this label is exceptional. Keep the same endpoint type
through the entire path. No reoptimization is needed. Stop on
finding an exceptional label, reaching $a\ge\lambda$, or making
$J$ exchanges. Test no further label once either stopping threshold is reached.

For each exchange (4) gives
$$
 U'\le U+(a+\rho)(a+a')+o(\rho^2)\le4R_x^2+2R_x a'.
$$
If $a'\le R_x$, then $R_{x'}\le\sqrt6 R_x$. Otherwise
$U'\le6R_xa'$ and $R_{x'}\le\sqrt6 a'$. In the second case
the scales $R_x<\nu\le a'/2$ have weight at most $12R_x/\nu$,
summing to at most $24$, with at most three further dyadic scales
through $\sqrt6 a'$. Thus the total weight crossed on an increasing
step is at most $28$ in either case. The initial scales through
$R_x$ have weight at most $6$ as in [Section 5](paired-slope-cost.md#5-a-common-starting-vertex-for-a-prime-interval).
If no exceptional label is found and $n$ exchanges are made,
$W(t)\le6+28n$, either by crossing the scales or because $n=J$.

A step with both endpoints close, $a,a'<\lambda$, satisfies
$|k'|\le p+2\lambda D+R<2p$ by (3). Equality $|k'|=p$
would give identical slopes. Thus the $p$-valuation decreases
by one. For a path of just one exchange we also need this when
$a'\ge\lambda$. If $|k'|=vp$ with $v\ge2$, set
$Z=e(x'-x)$. Then $Z\ge(v-1)p/D-R/D\ge1/1024$. Formula (4)
and $\sum q^2v_q(v)\le v^2$ imply
$$
        L\ge\frac{(p+DZ)^2-p^2-v^2}{2D^2}\ge Z^2/4
$$
for large $D$, since $v=O_{\epsilon,\delta}(D^{1/3})$.
Consequently $U'\le\rho^2+(\rho+\lambda)Z-Z^2/4<0$,
a contradiction. Thus whenever no exceptional label is found,
the starting slope $s_0$ satisfies
$$
                 v_p(s_0/g)\ge\max(1,n-1)\ge W(t)/64 .           \tag{5}
$$

## 5. Global transfer and distinct exceptional labels

Use half-open cells of length $\rho$ in $t$, taking the supremum
on their closures intersected with $|t|\ge2^{-8}$. In each cell
with supremum above $4\rho/\lambda$, take a maximizing $t$ and
its common starting slope $s_0$. The discarded integral is
$O((1+A)\rho)=o(1)$, and $\sum\rho W(t)\gg J$. The absolute
prime intervals have length $D^{7/8}$ and lie between $D/512$
and $O_{\epsilon,\delta}(D^{4/3})$. Each has logarithmic prime mass
$\gg D^{7/8}$ by [the short-interval prime theorem](short-prime-groups.md#2-short-interval-prime-averages)
using subintervals at exponent $3/5$.

For every selected cell choose one path of length at most $T$ from
$o$ to its $s_0$. Delete the primes $\ge D/512$ affected by **any**
of these paths, globally across all cells. Each edge affects at
most two such primes because its two entries are below $(D/512)^2$.
Hence the entire deletion costs at most
$$
          O((1+A)\rho^{-1}T)=O_{\epsilon,\delta}(D^{39/40})
$$
primes. The weighted loss is $O(D^{39/40}J\ln D)=o(DJ)$ since
each prime occurs at most twice. For duplicates retain the sign
with larger weight. Thus $\sum_p W(t_p)\ln p\gg DJ$ over the
remaining primes, each with a chosen signed occurrence.

By (5), the primes with paths that never find an exceptional label
contribute $O(\ln(o/g))$ to this weighted sum. For each remaining
prime $p$, let $r_p$ be the exceptional label first found after
$n_p\ge0$ successful exchanges. All their endpoints had
$a<\lambda$, so with $k_i'$ the successive responses,
$$
                 o|r_p|=\frac{o}{s_0}
                         \frac{p^{n_p+1}}{\prod_{i=1}^{n_p}|k_i'|}.
$$
On all remaining primes the first factor has zero valuations by
the global deletion. The valuation at $p$ equals $n_p+1$, and
the sum of absolute valuations at the other remaining primes
is at most $n_p$. Indeed each response has magnitude below
$(D/512)^2$ and is indivisible by $p$. Restricting columns to
the exceptional primes, the valuation matrix is strictly row
diagonally dominant, hence invertible. In particular these
absolute labels are distinct and the scaled values are
multiplicatively independent. Each such prime has weighted
contribution at most $O((\ln d)^2)$, proving (1).
