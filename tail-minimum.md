# The exponential rate of the smallest signed sum of neighboring tails

Put $a_n=\varphi(n)/2$ for $n\ge3$ and
$t_n=\sum_{j\ge1}2^{-j}a_{n+j}$. Sample $r$ uniformly on
$[X,2X)\cap\mathbb Z$ with $X$ a large power of two. Fix an odd
integer $q\ge1$. Use natural logarithms unless marked otherwise.
Write
$$
 h=\lfloor c\sqrt{\ln X}\rfloor,\qquad
 v_i=\frac{2t_{r+i}}r\quad(0\le i<h),\qquad
 U_y=\sum_{i=0}^{h-1}2^i y_i .
$$
For sufficiently small **absolute** $c>0$, the following holds
for every fixed $\epsilon>0$, with probability tending to one:
$$
 e^{-(\ln 3+\epsilon)h}
 <
 \Delta_q(r):=\min_{\substack{0\ne y\in\{-1,0,1\}^h\\q\mid U_y}}
     |y\cdot v|
 <
 e^{-(\ln 3-\epsilon)h}.
 \tag{1}
$$
Thus the smallest gap between sums of ordinary subsets of
neighboring real tails, normalized by $r/2$, has exponential rate
$3^{-h}$, even if the two subsets must have the same binary moment
modulo any fixed odd number. No irrationality assumption is used.
The result gives the exponent only, allowing subexponential factors.
[Exact experiments](experiments/tail-min.md) test the finer scale
$q\sqrt{h}\,3^{-h}$ through $h=20$.

This improves the [unconditional separation estimate](local-injective.md)
and identifies the *necessary* scale of the smallest modular gap
under rationality. In detail, use $2\log_2 X\le D\le4\log_2 X$
fixed on each dyadic interval and put
$$
 W_i(n)=\sum_{j=1}^D2^{D-j}a_{n+i+j},\qquad
 g(n)=\frac2{n+D}\min_{0\ne y\in\{-1,0,1\}^h}
    \left|\sum_i y_i W_i(n)\right|_{2^D},
$$
where $|x|_M$ denotes distance to $M\mathbb Z$. For all but $o(X)$
starts $X\le n<2X$ we have
$$
 \begin{aligned}
 g(n)&>e^{-(\ln 3+\epsilon)h} &&\text{unconditionally},\\
 g(n)&<e^{-(\ln 3-\epsilon)h} &&\text{if } S=\sum_{n\ge1}\varphi(n)2^{-n}
                                         \text{ is rational}.
 \end{aligned}
 \tag{2}
$$
We return to this consequence in Section 6.

## 1. A finite probability model

Replace the residues of $r$ at all primes $p\le Y=e^{100h}$ by
independent uniform residues $R_p$. Set
$$
 J=\lceil100h/\ln 2\rceil,\quad
 f_j=\prod_{\substack{p\le Y\\ R_p=-j\bmod p}}(1-1/p),
 \qquad V_i=\sum_{i<j\le J}2^{i-j} f_j .
$$
For the actual residues, $|y\cdot(v-V)|\le e^{-90h}$ uniformly
in the ternary vectors. Indeed replacing $r+j$ by $r$ in the
numerators costs $O(h^2/X)$, cutting off at $J$ costs $O(2^{h-J})$,
and discarding higher primes costs $O(h\ln(3X)/Y)$ since each
integer in the interval has $O(\ln X)$ prime factors.

Record residues at $p\le 2J$ and just the shift hit, or no hit,
for each larger prime. The joint distributions of these records
for actual and independent residues differ by $o(1)$ in total
variation by [the comparison estimate (10)](carry-density.md#4-transferring-the-truncated-model-to-consecutive-integers),
using its $A=1$ and $t=e^{20h}$. Choosing $c$ small once makes
$\exp(O(h^2))/X=o(1)$ there. We shall transfer the single event
in (1) at the end, with a small slack in $\epsilon$. In particular
no further choice of $c$ depending on $\epsilon$ is necessary.

Below all probabilities and expectations concern the independent
model unless specified otherwise. Write $e(x)=\exp(2\pi i x)$
and $\|x\|$ for distance to the nearest integer. For a real vector
$w$ of length $h$ set
$$
 b_j(w)=\sum_{0\le i<\min(j,h)}2^{i-j}w_i\quad(0\le j\le J).
$$
Then $w\cdot V=\sum_{j=1}^J b_j(w) f_j$ and
$2b_{i+1}(w)-b_i(w)=w_i$ for $0\le i<h$.
Two facts about primes used below are
$\prod_{p\le z}(1-1/p)\gg 1/\ln z$ and
$\sum_{T^\alpha<p\le T^\beta}1/p\to\ln(\beta/\alpha)$
for fixed $0<\alpha<\beta$. See [the elementary product bound](carry-density.md#2-an-exponential-sum-over-primes)
and partial summation of the [prime number theorem](https://dlmf.nist.gov/27.12).

## 2. Decay in many directions

For any fixed $\rho>0$ there is a fixed $A>1$ such that if
$$
 h^A\le R\le e^{4h},\qquad |w|_\infty\le 2R,\qquad
 \#\{i:|w_i|\ge R/3\}\ge\rho h ,
$$
then
$$
 |\mathbb E e(w\cdot V)|\ll_\rho R^{-10}+e^{-10h}.
 \tag{3}
$$
Increasing $A$ is harmless. Here is a check of the needed
uniformity using the [marked prime argument](carry-density.md#3-rapid-decay-in-the-independent-residue-model).

There are at least $\rho h/2$ distinct $j$ with
$|b_j(w)|\ge R/9$ by the recurrence, since each $b_j$
serves at most two coordinates, and $b_0=0$. Take primes
$R^\alpha<p\le R^{1/2}$ with $\alpha>0$ sufficiently small
in terms of $\rho$, then take $A$ large. All such primes
exceed $2J$ and are below $Y$. The reciprocal sum in this band
can be made arbitrarily large by the choice of $\alpha$.
For any fixed integer $k$ the chance of fewer than $k$ distinct
hits among the indicated shifts is at most
$$
 O_k(J^k)\exp\left(-(\rho h/2-k)\sum_p 1/p\right)\ll e^{-11h},
$$
where a hit means that at least one band prime divides the shifted
argument in the model. The sum runs over the band. The probability
of more than $C_\rho h$ total hitting primes in that band is
$\ll e^{-11h}$ by the binomial moment bound, choosing $C_\rho$
large after $\alpha$.

Mark one uniformly chosen hitting prime at each of the first
$k$ such active shifts. Erase those labels and reconstruct them
from distinct primes among the no-hit primes. The relative
probability per label is $1/(p-J)$, up to the mark selection
factor at that shift, which is at most one and independent of
the new label. Each reinsertion contributes the factor
$e(-u/p)$ with $|u|$ between $c_1 R/h$ and $2R$ for an
absolute $c_1>0$, since the remaining product at the shift
is at least a constant times $1/\ln Y$. It is independent of
all other marked labels. For some $\delta=\delta(\alpha)>0$,
$$
 \left|\sum_{p\ {\rm available}}\frac{e(-u/p)}{p-J}\right|
 \ll_\rho R^{-\delta}.
$$
Indeed $|u|\ge R^{3/4}$ for large $h$. On each dyadic prime
interval of scale $P$ the ratio $|u|/P$ lies between $P^{1/3}$
and $P^{2/\alpha}$ up to endpoint constants. Use
[equation (4) of the prime sum proof](carry-density.md#2-an-exponential-sum-over-primes)
and partial summation with the decreasing weights, then sum the
$O(\log R)$ intervals. Removing $O_\rho(h)$ labels costs
$O_\rho(h R^{-\alpha})$, absorbed by taking $A$ large. Decrease
$\delta$ to at most $\alpha/2$.

Inclusion-exclusion for repeated prime labels now bounds the
distinct-label sum by $O_{\rho,k}(R^{-k\delta})$. Each equality
component of size $l\ge2$ costs
$O_l(R^{-\alpha(l-1)})$ by summing absolute weights to power $l$,
and a singleton uses the last display. Unmarked assignments have
total mass at most one for each of at most $J^k$ shift lists.
Choose $A$ large enough that $h\le R^{\delta/2}$ and $k$ so
that $k\delta/2>11$. This proves (3).

## 3. The lower bound in (1)

It is enough to treat $0<\epsilon<1/10$. We drop the restriction
on $U_y$ for the lower bound. Fix a small constant $\sigma>0$.
For a vector with at least $\sigma h$ nonzero entries, (3)
applied to $w=s y$ implies that, for
$\lambda=\exp(-(\ln3+\epsilon)h)$,
$$
 \Pr(|y\cdot V|\le\lambda)\ll_\sigma \lambda h^A .
 \tag{4}
$$
To see this, majorize the indicator by a constant times
$(\sin(\pi x/(2\lambda))/(\pi x/(2\lambda)))^2$.
Its Fourier transform is supported in $|s|\le1/(2\lambda)$
and bounded by $2\lambda$ by convolving two rectangles.
Use the trivial bound below $h^A$ and (3) above. Summing
over at most $3^h$ such vectors costs $o(1)$.

For $0<|\operatorname{supp} y|<\sigma h$ take
$u=\max\operatorname{supp} y$. On $u<j\le u+\lfloor h/10\rfloor$
we have $|b_j(y)|\ge 2^{1-\sigma h-(j-u)}$ since the last digit
can be opposed by at most $\sigma h-1$ smaller powers. At least
one shift in this range is hit by a prime in
$(e^{h/8},e^{h/4}]$ except with probability $O(e^{-h/20})$,
by the same reciprocal sum. Remove one such prime, allowing overcounting by summing over
all such removals. For a given
shift and all other assignments fixed, two distinct reinsertions
give values of $y\cdot V$ at distance at least
$$
 \gg h^{-1}2^{-(\sigma+1/10)h}e^{-h/2}>2\lambda
$$
when $\sigma$ is small. At most one reinsertion works and its
relative weight is at most $2e^{-h/8}$. Summing over the shifts
gives probability $O(e^{-h/20}+h e^{-h/8})$ per vector.
Choose $\sigma$ small enough that the total number of these
vectors is at most $e^{h/40}$, using
$\binom h j2^j\le(2eh/j)^j$ for $j\ge1$. This proves the
lower bound for $V$.

## 4. A lower bound for the central Fourier integral

Define $\psi(t)=(1+2\cos(2\pi t))/3$. For an absolute $c_2>0$,
$|\psi(t)|\le\exp(-c_2\|t\|^2)$, by Taylor expansion at zero
and compactness away from the integers. For $0\le a<q$ set
$$
 P_a(s)=\prod_{i=0}^{h-1}\psi(sV_i+a2^i/q).
$$
For every fixed $A>1$, with probability tending to one,
$$
 \max_{0\le a<q}\ \sup_{1/(10q)\le |s|\le h^A}
 |P_a(s)|=o(h^{-A-2}).
 \tag{5}
$$
The useful feature here is that the contribution from $a$ cancels
when taking twice one phase minus the next. Because
$2V_i-V_{i+1}=f_{i+1}$, we have
$$
 |P_a(s)|\le \exp\left(-c_3\sum_{j=1}^{h-1}\|s f_j\|^2\right)
 \tag{6}
$$
for an absolute $c_3>0$, by the triangle inequality.

### 4.1. Bounded frequencies

For every fixed compact interval of positive $s$, the sum in
(6) divided by $h$ converges in probability, uniformly, to
$\mathbb E\|s F\|^2$ where
$F=\prod_p(1-1/p)^{B_p}$ for independent Bernoulli variables
$B_p$ of means $1/p$. Indeed on truncating at a fixed $z$
the products in $j$ are periodic with period $\prod_{p\le z}p$
and their average over a period gives the indicated finite model
by the Chinese remainder theorem. The mean absolute cost per
product of the omitted factors is at most $\sum_{p>z}1/p^2$.
The functions of the products are uniformly Lipschitz on the
fixed interval, so Markov's inequality and then $z\to\infty$
give the assertion. The limiting function is strictly positive
there. For each prime $p$, $1-1/p$ lies in the support of $F$,
by prescribing just this hit through a sufficiently large cutoff
and bounding the independent remaining cost by Markov's inequality.
These distinct points cannot all be mapped into integers by a
fixed $s>0$. Continuity gives a positive minimum on the compact
interval.

### 4.2. Frequencies up to a power of the length

For large real $s\le 2h^A$ consider any consecutive group of
$J_s=\lceil C\ln s\rceil$ shifts among $1,\ldots,h-1$.
For suitable absolute $C$ the probability that **every** shift
in this group has $\|s f_j\|\le 2(\ln s)^{-2}$ is $O(s^{-6})$.
Here is an elementary check of this uniform estimate.

Cut the prime products off at $s^{12}$, which is below $Y$ for
large $h$. The probability of changing any of the phases in the
group by more than $(\ln s)^{-2}$ is $O(J_s s^{-11}(\ln s)^2)$
by the same first moment. Fix the residues at all remaining
primes except the band $s^{2/3}<p\le s^{3/4}$. Within the group,
each band prime can hit at most one shift. Its hit record has
the following equivalent description. For each prime and each
shift use independent Bernoulli hits of probability
$1/(p-J_s+1)$, then condition on at most one hit per prime.
Indeed the odds for each specified singleton against no hit
are $1/(p-J_s)$. This conditioning costs a factor at most two
in upper bounds for large $s$, since before conditioning the
probability of any double hit is
$O(J_s^2\sum_{p>s^{2/3}}p^{-2})=o(1)$.

Before conditioning the groups of variables for distinct shifts
are independent. A given shift has probability bounded below by
an absolute constant of having exactly one prime hit in the band,
since the sum of the hit probabilities tends to $\ln(9/8)>0$
and their maximum tends to zero. Write $f$ for the outside
product at the shift. It satisfies $1\ge f\gg1/\ln s$ by the
product bound. The probability of a singleton with
$$
 \|sf(1-1/p)\|\le3(\ln s)^{-2}
$$
is $o(1)$ uniformly in $f$. In fact, on a dyadic interval
$[P,2P]$ in the band the function $sf(1-1/x)$ has derivative
comparable to $sf/P^2$ and total variation $O(sf/P)$.
Counting even all integers in the inverse images of the indicated
arcs gives at most
$$
 O\left((1+sf/P)(1+P^2/(sf(\ln s)^2))\right)
$$
candidates. Each label has probability $O(1/P)$. Since
$sf/P\to\infty$ and $sf/P^2\ll s^{-1/3}$ for these scales,
the total over $O(\ln s)$ intervals is $O(1/\ln s)$.
Consequently the probability per shift of failing to escape
the enlarged arc is at most $1-c_4$ for some $c_4>0$.
Independence, conditioning, and a large enough $C$ give the
claimed group bound.

For each dyadic scale $T\le s<2T$, use a grid of mesh at most
$1/(2(\ln(2T))^2)$ and $O(T\ln^2 T)$ points, allowing endpoints.
At a grid point split the $h-1$ shifts into full disjoint groups
of size $J_s$ and an unused remainder. By Markov's inequality
the chance that at least half the full groups fail to have even
one escaping shift is $O(T^{-6})$, without requiring independence
between groups. Sum over the grids for dyadic $T\ge T_0$ up to
$h^A$. The failure probability is $O(T_0^{-4})$. Off that event,
since $0\le f_j\le1$, every frequency between those grid points
has at least $\gg h/\ln(2T)$ shifts at distance
$\gg1/\ln^2(2T)$ from the integers. The sum in (6) is then
$\gg_A h/(\ln h)^5$. Combine with Section 4.1 up to any fixed
$T_0$ and let $T_0$ tend to infinity. Negative $s$ have the
same bound by (6). This proves (5).

### 4.3. A weighted count of small values

Use $\lambda=\exp(-(\ln3-\epsilon)h)$ now, and
$$
 K_\lambda(x)=\lambda^{-1}(1-|x|/\lambda)_+,\qquad
 \widehat K_\lambda(s)=\left(\frac{\sin(\pi\lambda s)}
                                    {\pi\lambda s}\right)^2.
$$
Use the continuous value one for the transform at zero.
These formulas follow by convolving two uniform densities.
Let $\mathcal Y$ consist of ternary vectors with at least
$\sigma h$ nonzero digits and $q\mid U_y$, and define
$$
 P(s)=3^{-h}\sum_{y\in\mathcal Y}e(s y\cdot V).
$$
Averaging $P_a(s)$ over $0\le a<q$ enforces the congruence.
Thus $P(s)$ differs from this average by
$O(3^{-h}e^{h/40})$ uniformly in $s$ by the sparse count in
Section 3. On $|s|\le1/(10q)$ every nonzero twist $a$ contributes
$O_q(e^{-c_q h})$ since $q$ is odd, whereas the untwisted
product is nonnegative and is bounded below by a positive
constant on $|s|\le 1/(10\sqrt h)$ by Taylor expansion and
$|V_i|\le1$. Together with (5), this proves with probability
tending to one that
$$
 \int_{|s|\le h^A}\widehat K_\lambda(s)P(s)\,ds
    \gg_q h^{-1/2}.
 \tag{7}
$$
Here and below symmetric integrals are real. All these estimates
hold for any fixed $A$ chosen sufficiently large for the next step.

## 5. High frequencies by a second moment

Write $\mathcal R=\{s:h^A<|s|\le e^{4h}\}$ and
$$
 I_y=\int_{\mathcal R}\widehat K_\lambda(s)e(s y\cdot V)\,ds.
$$
The integral over $|s|>e^{4h}$ is uniformly
$O(\lambda^{-2}e^{-4h})$ in absolute value by the transform
formula. We claim
$$
 \mathbb E\left|3^{-h}\sum_{y\in\mathcal Y} I_y\right|^2=o(1/h).
 \tag{8}
$$

Take $\tau>0$ so small that $2\tau<\sigma$ and
$$
 \sum_{j\le\tau h}\binom h j 2^j\le e^{\epsilon h/2}
$$
for large $h$. Call a pair $y,z\in\mathcal Y$ close if $z$
differs from $y$ or from $-y$ in at most $\tau h$ coordinates.
For every other pair, every $s,t\in\mathcal R$ with
$R=\max(|s|,|t|)$ has
$$
 \#\{i:|s y_i-t z_i|\ge R/3\}\ge\tau h .
$$
Indeed if one frequency has magnitude below $R/2$, take the
support of the other vector. Otherwise take all positions where
$y_i\ne\operatorname{sgn}(st)z_i$. Apply (3) with $\rho=\tau$,
choosing $A$ sufficiently large for both $\tau$ and $\sigma$.
Since $0\le\widehat K_\lambda\le1$, integration over the two
frequency variables gives for every such pair
$$
 |\mathbb E I_y\overline{I_z}|
 \ll_\tau \int_{h^A}^\infty R^{-9}\,dR+e^{8h-10h}=o(1/h).
 \tag{9}
$$

For the close pairs, first note that
$$
 |I_y|\le K_\lambda(y\cdot V)+2h^A+O(\lambda^{-2}e^{-4h}).
$$
This follows by subtracting the low frequencies and the extreme
tail from the full Fourier integral. The expectation of the
first term is $O(h^A)$ by (4), whose proof applies unchanged
to the present $\lambda$ since $1/(2\lambda)<e^{4h}$. Thus
$\mathbb E|I_y|\ll h^A$, while $|I_z|\ll 1/\lambda$ trivially.
There are at most $2\cdot 3^h e^{\epsilon h/2}$ close ordered
pairs. Their contribution to (8), including its factor $3^{-2h}$,
is
$$
 \ll 3^{-h}e^{\epsilon h/2}\, h^A/\lambda
       =h^A e^{-\epsilon h/2}=o(1/h).
$$
This proves (8) using (9).

By (7), (8) and Markov's inequality, with probability tending
to one we have
$$
 3^{-h}\sum_{y\in\mathcal Y} K_\lambda(y\cdot V)
 =\int_{\mathbb R}\widehat K_\lambda(s)P(s)\,ds
 \gg_q h^{-1/2}.
$$
In particular there is a nonzero vector with $q\mid U_y$
and $|y\cdot V|<\lambda$. In fact at least
$\gg_q e^{\epsilon h}/\sqrt h$ such vectors exist.
Transfer this event and the lower bound from Section 3 using
Section 1. One can halve the upper cutoff $\lambda$ throughout
Sections 4–5 and double the lower cutoff in Section 3 without
changing any estimate beyond a constant factor. This absorbs
the deterministic approximation error and preserves the stated
order of the witness count. This proves (1).

## 6. What the exponent implies for modular collisions

For a fixed odd $q$ equal to the odd denominator part of a
hypothetically rational $S$, the fractional part of $t_n$
has reduced denominator $q$ for all large $n$, since
$t_n\equiv 2^{n-1}S\bmod1$. Also
$$
 \sum_i y_i W_i(n)\equiv 2^D U_y t_n
       -\sum_i y_i t_{n+D+i}\pmod {2^D}.
 \tag{10}
$$
For $q\nmid U_y$ this has distance at least
$2^D/q-O(hX)$ from zero modulo $2^D$. For $q\mid U_y$
the distance is exactly $|\sum_i y_i t_{n+D+i}|=O(hX)$.
There are vectors of the latter type for large $h$, by
pigeonhole on the $2^h$ binary moments modulo $q$.
Hence $g(n)=\Delta_q(n+D)$ exactly and (1) gives both bounds
in (2) under rationality. Moving the sampling interval by $D$
costs $O(D/X)$ in probability.

For the unconditional lower bound, fix $0<\epsilon<1/10$.
By (1) at $q=1$, discard $o(X)$ starts where
$\Delta_1(n+D)\le e^{-(\ln3+\epsilon/2)h}$.
Call a remaining start bad if $g(n)\le e^{-(\ln3+\epsilon)h}$.
By (10) there are $0<|U|<2^h$ and $a\in\mathbb Z$ with
$$
 \frac{n+D}{4}e^{-(\ln3+\epsilon/2)h}
 \le 2^D|Ut_n-a|\ll Xh .
$$
For another such bad start $n+j$ with $10h\le j\le\tfrac12\log_2 X$,
the corresponding $U',a'$ satisfy
$$
 2^j U'(Ut_n-a)-U(U't_{n+j}-a')=0 .
$$
Indeed the left side is integral and bounded by
$O(2^{j+h-D}Xh)=o(1)$. But then
$2^D|Ut_n-a|\ll 2^{h-j}Xh$, contradicting the lower bound.
Thus in any interval of $\lfloor\tfrac12\log_2 X\rfloor$
successive starts all those still bad lie within $10h$ of the
first. There are $O(Xh/\ln X)=o(X)$ such starts overall.
This finishes (2).

The factor $3$ comes from the ternary differences. Ordinary
pigeonhole on subset sums would give only $2^{-h}$ up to
polynomial factors in $h$ in the rational upper bound. An
upper bound of the form in (2) is **not** proved unconditionally,
nor would a typical upper bound alone establish rationality.
To prove irrationality by (2), one sufficient next step is to
exhibit a fixed $\epsilon>0$ and a positive proportion of starts
with $g(n)\ge e^{-(\ln3-\epsilon)h}$ along unbounded dyadic
scales. This last assertion is open here.
