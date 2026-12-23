# Exact coefficient heights for the odd pairing modulo a common divisor

Take $X$ a large integer, $L=\ln\ln X$ and
$P\in(X,2X]$ prime with $P\equiv3\bmod4$. Put
$$
 a_n=\varphi(n)/2,\qquad
 V_i(P,d)=\sum_{j=1}^d 2^{d-j} a_{P+i+j},
 \qquad F_0(y)=\sum_{i=0}^{h-1}y_i a_{P+i}.
$$
Use the **odd part** $M$ of the common divisor from
[the repetitions proof](prime-collisions.md#1-a-common-divisor-on-a-short-block).
In detail
$$
 z=\frac{L}{2000\ln L},\quad
 U_p=\frac{L}{p-1},\quad
 e_p=\left\lfloor U_p-20\sqrt{U_p\ln L}\right\rfloor,\quad
 M=\prod_{3\le p\le z}p^{e_p},
 \qquad \ln M=L(\ln L-\ln\ln L+O(1)),
$$
where the product runs over primes. For $h\ge1$ let $H_h(P,d)$
be the minimum peak absolute coefficient of an integer vector
of length $h$ satisfying
$$
 F_0(y)\text{ odd},\qquad
 \sum_{i<h} y_i V_i(P,d)\equiv0\pmod M .
 \tag{1}
$$

**Theorem.** Choose $P$ uniformly as above. Independently take
$d$ uniformly in any interval of $H$ consecutive integers in
$[1,X]$, with $H\ge\ln X$. With probability tending to one,
simultaneously for every $1\le h\le L^2$,
$$
 \boxed{\displaystyle
 H_h(P,d)=\left\lceil\frac{Q}{2^h-1}\right\rceil,\qquad
 Q=\frac{M}{\gcd(M,V_0(P,d))}=M^{1-o(1)} .}
 \tag{2}
$$
The exceptional probability tends to zero uniformly in the
interval. The formula for the height, without the estimate for
$Q$, also holds with high probability over $P$ for every fixed
$d\in[1,X]$, uniformly in $d$.

Thus the first width at which ternary coefficients suffice in
(1) is exactly $\lceil\log_2(Q+1)\rceil$, typically
$(1+o(1))L\ln L/\ln 2$. The upper bound is attained with
**nonnegative** digits. In fact the single vector of binary
digits of $M$, least significant first, works on the entire
event (3) below, and has asymptotically
minimal width in the joint sampling. A signed solution to the
exact weighted equation with the odd pairing must obey all
these lower bounds. The modular construction does not make
that equation zero as an integer. [Finite comparisons](experiments/modular_height.md)
compute the exact minima for both equations on the same columns.

## 1. The finite minimization

The [block estimate](prime-collisions.md#1-a-common-divisor-on-a-short-block)
gives, with probability $1-o(1)$,
$$
 2M\mid a_{P+i},\qquad M\mid a_{P+d+i}
 \qquad(1\le i\le L^2).
 \tag{3}
$$
For the second assertion use its prime-center proof with shift
$d+i$ instead of $i$. In that proof ignore auxiliary primes
dividing $d+i$ to ensure the two forbidden classes are distinct.
Their reciprocal sum above $Z=\exp(L^2)$ is
$O(\ln(3X)/Z)$, and even after multiplication by the square
of the largest weight this changes the moment estimates by
$o(1)$. Everything else is unchanged, including the union bound
over at most $L^2$ shifts. Restriction to $P\equiv3\bmod4$
is allowed by the [prime number theorem in fixed progressions](https://kskedlaya.org/ant/chapter-11.html).

At these primes $a_P$ is odd and the pairing is odd precisely
when $y_0$ is odd. The recurrence
$$
 V_i=2V_{i-1}-2^d a_{P+i}+a_{P+d+i}
$$
gives $V_i\equiv2^i V_0\bmod M$ for $i\le L^2$. Hence (1)
is equivalent to requiring
$$
 U=\sum_{i<h}2^i y_i\quad\text{to be an odd multiple of }Q .
$$
In particular $Q\le |U|\le(2^h-1)\|y\|_\infty$.
Conversely digits in $[0,B]\cap\mathbb Z$ with $B\ge1$ attain
every binary moment from zero through $B(2^h-1)$. By induction,
adding the highest digit makes translates spaced $2^{h-1}$
apart of an integer interval of cardinality at least $2^{h-1}$.
Take the least $B$ for which this reaches the odd number $Q$.
This proves the formula in (2).

## 2. Uniformity over a growing set of odd primes

We detail the uniform version of [the valuation bound](odd-valuations.md)
needed below. Allow $3\le p\le z$.
At every $p$ consider any trajectory
$$
 C_n=2C_{n-1}+\varphi(n)
$$
on $(X,2X]$ with arbitrary initial value and arbitrary resets
at $O(X/\sqrt{\ln X})$ positions. Then uniformly in $p$ and the trajectory,
$$
 \Pr_{X<n\le2X}(v_p(C_n)>\sqrt{U_p})\ll\frac{\ln\ln U_p}{\ln U_p}.
 \tag{4}
$$
The result also holds on $(2X,4X]$ with the original threshold,
by the same proof with the stages stopped at that threshold.
We give the checks because the fixed-prime implicit constants
in the earlier statement are insufficient on their own.

For every odd prime power $q=p$ or $p^2$ and $2\le w<x$,
$$
 \sum_{\substack{w<\ell\le x\\\ell\equiv1\bmod q}}\frac1\ell
 =\frac{\ln\ln x-\ln\ln w}{\varphi(q)}+O(1/\ln w)
 \tag{5}
$$
with absolute constants. For $w\ge\exp(\sqrt q)$ use
[Siegel–Walfisz](https://kskedlaya.org/ant/chapter-11.html)
with $q\le(\ln w)^2$ and partial summation. Below this cutoff
sum over all integers $1+kq$ with $k\ge1$, at cost $O(1/\sqrt q)$.
The omitted main term there is $O((1+\ln q)/q)$ as well.
Consequently the sum through $X$ at primes of weight exactly
one is $L/p+O(1)$.

Use the notation $A_j,g(t),f_t,\mathcal H(t)$ of
[Sections 1–3](odd-valuations.md#1-simultaneous-bounds-at-all-levels).
Replace the scale $\kappa L$ by $U_p$, which tends uniformly
to infinity. In the one-argument counting bound the upper sieve
and the excess in the generating function cost absolute constants.
The geometric stopping sum is bounded by
$\sum_{i\ge0}2^i\exp(-2^i/(16\alpha))$ plus the no-stop term,
uniformly in $p$. The pair bound is likewise uniform, and the
mean bound for $S(d)$ uses a convergent product over all primes
$\ge 3$. In each case (5) gives the required uniform reciprocal
prime estimate.

In the mean lower bound in Section 2 take the last prime
$\ell\not\equiv1\bmod p$ instead of the single class $2\bmod p$.
There are $\gg x/\ln x$ such primes in $(x,2x]$ at every
$x\ge X^{3/4}$ by Siegel–Walfisz. The product estimates then
hold uniformly by (5). For the short interval theorem the
nonvanishing condition with parameter $1/2$ follows from (5)
on every prime interval, again with absolute error constant.
Take
$$
 t=s/(10U_p),\qquad
 H_s=\lceil\exp(U_p-s/200)\rceil,
 \qquad (\ln U_p)^2/2\le s\le\sqrt{U_p}.
$$
We have $g(t)\ge s/20$ for large $X$ since
$(L/p)/U_p\ge2/3$, and $g(2t)\le s/4$.
Thus $H_s/\mathcal H(t)\gg e^{s/100}$ and the same
[Matomäki–Radziwiłł theorem](https://arxiv.org/pdf/2007.04290#page=9)
has exceptional proportion $O(e^{-cs})$ for an absolute $c>0$.

In the decrease argument use $s_i=\lfloor(\ln U_p)^{2i}\rfloor$
through $\sqrt{U_p}$, the cutoff $\beta\ge1/\ln U_p$, and
$A_j\ll\exp(-U_p+j\ln U_p)$ from evaluation at $1/U_p$.
Also $A_j\gg U_p e^{-U_p}$ for $j\ge1$. Resets have density
$O(e^{-L/2})=O(e^{-U_p})$. Every remaining constant in the
decrease argument is now absolute, yielding an exceptional
proportion $O(\ln\ln U_p/\ln U_p)$ in (4). All choices of $p$
in the indicated range have $U_p\ge 2000\ln L$, as required.

## 3. Sampling at prime starts

Here allow $H\ge\sqrt{\ln X}$. Partition $(X,4X]$ into consecutive intervals of length $H$,
allowing a shorter last interval. For a given $p$ as in Section 2,
let $\rho_J$ be the maximum fraction of bad positions, meaning
$v_p(C_n)>\sqrt{U_p}$, in interval $J$ among the trajectories
starting with any state just before $J$. For the final shorter
interval use the number of bad positions divided by $H$.
These maxima can all be attained at once using resets at the
first point of each interval. Only residues modulo
$p^{1+\lfloor\sqrt{U_p}\rfloor}$ matter. There are
$O(X/H)=O(X/\sqrt{\ln X})$ resets. By (4),
$$
 H\sum_J \rho_J\ll X\frac{\ln\ln U_p}{\ln U_p}.
 \tag{6}
$$
For a given $P$, as $n=P+d$ runs through the allowed interval,
$2V_0(P,d)$ is a trajectory of this type without any reset.
Its intersection with a partition interval gives at most
$H\rho_J$ bad positions, by extending the trajectory backwards
using the fact that two is a unit modulo $p$.

Let $N_J$ count the primes $P$ in the sample whose endpoint
interval meets $J$. Then
$$
 \sum_J N_J^2\ll XH/(\ln X)^2 + X/\ln X .
 \tag{7}
$$
Indeed each $P$ contributes to at most two intervals, and two
primes contributing to the same interval differ by at most $2H$.
For each $1\le a\le2H$ the count of prime pairs $P,P+a$ is
$$
 \ll\frac{X}{(\ln X)^2}\prod_{\substack{\ell\mid a\\\ell>2}}
                       (1-2/\ell)^{-1}+O(X^{6/100}).
$$
Use the [elementary upper sieve](odd-valuations.md#11-a-sieve-in-one-progression)
with progression modulus one and the two forbidden residues
$0,-a$ at every odd prime $\ell\le X^\alpha$ not dividing $a$.
Its calculation uses only $\ell>2$, and the product bound
follows from the reciprocal prime sum. Averaging the displayed
factor over $a$ costs $O(1)$ by the convergent product as in
the valuation proof. The diagonal costs $O(X/\ln X)$. This proves (7).

By Cauchy–Schwarz, (6) and (7), the number of bad sampled pairs
is at most
$$
 H\sum_J N_J\rho_J
 \le H\left(\sum_J N_J^2\sum_J\rho_J\right)^{1/2}
 \ll \frac{XH}{\ln X}
 \left((1+\ln X/H)\frac{\ln\ln U_p}{\ln U_p}\right)^{1/2}.
$$
The number of sampled pairs is $\asymp XH/\ln X$.

## 4. Total loss in the modulus

The expected value of $\min(e_p,v_p(V_0))$ is at most
$$
 \sqrt{U_p}+O\left(U_p
       \sqrt{(1+\ln X/H)\frac{\ln\ln U_p}{\ln U_p}}\right)
$$
uniformly in the indicated range of primes. Group them according
to $e^j\le U_p<e^{j+1}$ for integer $j$. In each group
$\sum_p(\ln p)/(p-1)=O(1)$ by the
[prime number theorem](https://dlmf.nist.gov/27.12) and partial
summation, since $p-1$ lies in an interval of ratio $e$.
On multiplying by $\ln p$ and summing, the first term costs
$O(L\sum_j e^{-j/2})$. For the other term use
$\sum_{2\le j\le \ln L}\sqrt{(\ln j)/j}\ll\sqrt{\ln L\ln\ln L}$.
Consequently
$$
 \mathbb E\ln\gcd(M,V_0)\ll L
       \sqrt{(1+\ln X/H)\ln L\ln\ln L}.
$$
For $H\ge\ln X$ the right side is $o(\ln M)$, proving (2)
by Markov's inequality. In fact it suffices that
$H\ln L/((\ln X)\ln\ln L)\to\infty$.

The modulus in (1) was selected for the common divisibility of
the nearby totients. Its logarithm is much smaller than $d$
at the depths of the local irrationality test. No conclusion
about vanishing over the integers follows from this height profile.
