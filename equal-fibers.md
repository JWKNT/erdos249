# Two consecutive depths from large totient fibers

For $a_i=\varphi(i)/2$ put $P_2=0$, $P_i=2P_{i-1}+a_i$ and
$s_i=\sum_{l\ge1}2^{-l}a_{i+l}$. A fiber is a set of integers
with the same totient. We use a large fiber with a further
property. The totients immediately **before** these integers
are all different. So are those immediately **after** them.

Our external input is Theorem 1.2 of the OpenAI preprint
[Weighted dilation graphs, smooth shifted primes and totient fibers](https://github.com/openai/math/tree/main/preprints/Weighted-Dilation-Graphs-Smooth-Shifted-Primes-and-Totient-Fibers-September-24-2026).
We use its smooth-predecessor count as a black box. The
argument below does not independently verify the preprint.

## 1. Why the equal-totient condition matters

Use coefficients $+1,-1$. At a first comparison let $p,t$
be the two differences of prefixes and of tails, respectively.
At the next depth they are $2p+c,2t-c$ where $c$ is the
difference of the new half-totients. If the midpoint level
rises from $m$ to $m+1$ then $2^{m+1}\mid c$. If both
normalized errors are strictly below $1/2$ then
$|c|<2^{m+1}$, forcing $c=0$. Conversely $c=0$ gives
exact doubling and the same normalized error at both depths.
The [finite search](experiments/adjacent/equal_steps.md)
tests precisely these pairs.

For two centers $n,n'$ write
$$
        p_i=P_{n+i}-P_{n'+i},\qquad t_i=s_{n+i}-s_{n'+i}.
$$
A split at slot $i$ has level $1+v_2(p_i)$. At a pair from
the same fiber, $p_0=2p_{-1}$ and $t_0=2t_{-1}$.

**Real approximation using the preprint.**
At every large scale $X$ we get $X^{1-o(1)}$ disjoint
pairs $n,n'\in[2.4X,2.7X]$, all with a single common
totient, for which
$$
             |t_{-1}|,\ |t_0|\le X^{o(1)}.                   \tag{1}
$$
For every fixed $\epsilon>0$ we may thus obtain $X^{1-\epsilon}$
pairs with errors $\le X^\epsilon$ once $X$ is sufficiently
large. Odd pairing holds at both depths as below. The split
is open in (1). A [separate construction](equal-split.md) forces
the split and exact doubling with the weaker absolute error bound
$O(X2^{-\lfloor\sqrt{\ln X}/\ln\ln X\rfloor})$.

**Tradeoff with exact midpoints.** Fix $0<\rho<1$ and put
$D=\lceil\log_2(16X)\rceil$. At every sufficiently large
scale at least one of the following holds, with the same
common totient throughout.

1. There are $X^{1-o(1)}$ disjoint pairs with **both** slots
   $-1,0$ split at consecutive levels $m,m+1$, $m\le D$,
   and $\max(|t_{-1}|,|t_0|)\le X^{1-\rho}$. The normalized
   errors are identical.
2. At each of the slots $-2,1$ there are $X^{1-o(1)}$
   disjoint pairs split by level $D$ with absolute error
   $\le X^{\rho+o(1)}$. The two lists may differ.
   Additionally there is a list of $X^{1-o(1)}$ disjoint
   pairs split at **both** $-2,1$ by level $D$ with
   $\max(|t_{-2}|,|t_1|)\le X^{(1+\rho)/2+o(1)}$.
   On all these lists $p_{-1},p_0$ vanish modulo $2^D$
   and $\max(|t_{-1}|,|t_0|)\le X^{1-\rho}$.

We may require split levels above $\lfloor\sqrt{\ln X}\rfloor$
throughout. All listed splits have full order as specified
in Section 4. For every list at $\gg X/\ln X$ common starting
depths $K$ one can keep $X^{1-o(1)}$ disjoint pairs with odd
current pairing. For two slots $i<j$ this uses the positions
$n+i-K,n'+i-K$ at depths $K,K+j-i$. In particular the last
list uses a depth change of three.

For example $\rho=1/4$ gives simultaneous exact doubling
with error at most $X^{3/4}$ or separate outer comparisons
of error $X^{1/4+o(1)}$ at both sides of the fiber.
The tradeoff does not specify which outcome occurs.
It still leaves the normalized error needed for
irrationality open.

## 2. A common value with separately injective neighbors

Fix any finite nonempty set $\mathcal J$ of nonzero integer
shifts. For each sufficiently small **fixed** $\delta>0$ we
construct at least
$$
             X^{(1-\delta)(1-2\delta)-o(1)}
$$
centers $n$ in the indicated interval with the same $\varphi(n)$,
with $\varphi(n+j)$ separately injective for each $j\in\mathcal J$,
and with
$$
    \frac{\varphi(n+j)}{n+j}=\frac{\varphi(|j|)}{|j|}
                   +O_{\delta,\mathcal J}(X^{-\alpha})           \tag{2}
$$
for some $\alpha=\alpha(\delta,\mathcal J)>0$.

Let $L=\ln X$ and
$$
     y=L^{1/(2\delta)},\qquad
     r=\left\lfloor(1-\delta)L/\ln(5y)\right\rfloor .
$$
From the cited Theorem 1.2 there are $y^{1-o(1)}$ primes in
$(2y,5y]$ with all prime factors of $p-1$ at most $y^\delta$.
Take the squarefree products $c$ of $r$ of these primes.
Their number is at least
$$
   (y^{1-o(1)}/r)^r=X^{(1-\delta)(1-2\delta)-o(1)}
$$
by the binomial coefficient bound, since
$\ln r=(2\delta+o(1))\ln y$. Uniformly
$X^{1-\delta-o(1)}\le c\le X^{1-\delta}$. All the values
$\varphi(c)$ are supported on primes through $\sqrt L$.
Each exponent is $O(L)$, giving at most
$\exp(O(\sqrt L\ln L))=X^{o(1)}$ possible values. Keep a
largest class with one common value.

Put $h=|\mathcal J|$. Take a fixed integer $A$ divisible by
every $|j|$ times the product of primes through
$2h+2\max_{j\in\mathcal J}|j|+10$. For each $c$ let $u$
vary over
$$
              2.4X/(Ac)\le u\le2.7X/(Ac).
$$
Write $t=Au$ and $n=ct$. Sieve the $h$ integers
$(cAu+j)/|j|$ to have no prime factor through $X^\alpha$.
Each is a positive linear form with constant $\pm1$. At a
prime $p$ dividing its slope it has no root. Thus the union
of the forbidden classes has size $\nu(p)\le h$ with
$\nu(p)=0$ for $p\le 2h+2$. The number of surviving $u$
is at least
$$
             \gg_{\delta,\mathcal J} (X/c)L^{-h}.             \tag{3}
$$
Indeed use the [fundamental lemma of sieve theory, Corollary 19](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/).
The product $\prod_{p\le z}(1-\nu(p)/p)$ is
$\gg_{\mathcal J}(\ln z)^{-h}$ and satisfies the dimension
$h$ upper ratio bound by Mertens. For squarefree $d$ the
error for simultaneous forbidden classes is at most
$O(h^{\omega(d)})$ by the Chinese remainder theorem. Summed
through level $X^{\delta/2}$ it is $X^{\delta/2+o(1)}$.
Choose $\alpha$ small enough relative to $\delta,h$ for a
positive lower sieve constant. This proves (3).

There are only $X^{\delta+o(1)}$ possible $t$ in total, and
each $c$ supplies $X^{\delta-o(1)}$ choices. Thus we can
fix $t$ while losing at most a subpower factor of the
centers. Also fix $g=(t,c)$, at a further cost bounded by
the number of divisors of $t$, again $X^{o(1)}$.
Multiplicativity now gives
$$
       \varphi(n)=\varphi(c)\varphi(t)g/\varphi(g),
$$
constant on the sample. It is divisible by $2^r$, since
$\varphi(c)$ divides $\varphi(ct)$.

Every shifted argument is $|j|$ times a product of
$O_{\delta,\mathcal J}(1)$ primes above $X^\alpha$, counted
with multiplicity. This gives (2). It also bounds the number
of distinct prime factors of $n+j$ by a fixed constant.
For each possible totient value $v$ of such a number, every
prime factor $p$ of the argument has $p-1\mid v$. Consequently
there are $X^{o(1)}$ possible primes by the divisor bound,
and at most $O(L)$ choices of each exponent. Hence each
shift has maximum multiplicity $X^{o(1)}$. Select centers
greedily, after each choice deleting all centers that agree
with it at any one shift. This costs only another subpower
factor and proves the assertion.

For fixed $\mathcal J$ take $\delta$ to zero sufficiently
slowly by a diagonal choice. This yields $X^{1-o(1)}$
centers at every sufficiently large scale. The exponent
in (2) is only asserted for fixed $\delta$.

## 3. A dense set of paired candidates

Use $\mathcal J=\{-1,1\}$. Thin the sample first to one
residue class of the centers modulo $\lceil L^3\rceil$ and
then to one vector of the three labels
$P_{n+i}\bmod 2^{\lfloor\sqrt L\rfloor}$ for $i=-2,-1,1$.
The two losses together are $X^{o(1)}$. Write $N=X^{1-o(1)}$
for the remaining size and set
$$
                     Z=(X/N)L^{10}=X^{o(1)} .
$$
Every real tail under discussion lies in $[0,2X]$.
To get (1) sort by $s_n$ and pair in bins of width $Z$,
leaving at most $O(X/Z)=o(N)$ unpaired. The other error
is exactly half as large.

For the tradeoff, bin $s_n$ in intervals of width
$X^{1-\rho}$. This uses $O(X^\rho)$ bins. Within each bin
take a maximal disjoint matching with distinct labels
$P_{n-1}\bmod2^D$ and the full-order property at both
slots $-1,0$. If at least half the sample is covered we
have case 1, including the consecutive levels by doubling.

Suppose fewer are covered. In a given bin the unmatched
centers occupy only $O(L^2)$ different labels
$P_{n-1}\bmod 2^D$. To see this, fix one unmatched center.
Every other unmatched center with a different label must
fail the full-order test against it at one slot. By Section 4
those failing at $-1$ give $O(L^2)$ labels. Use precision
$D+1$ at slot zero. Since
$P_n=2P_{n-1}+a_n$ with $a_n$ common, its label at that
precision determines $P_{n-1}\bmod2^D$. So the failures
at zero also give only $O(L^2)$ labels.

Group unmatched centers by bin and label. There are at most
$O(X^\rho L^2)$ groups, and within each the outer labels
$P_{n-2},P_{n+1}\bmod2^D$ are **separately injective**.
In fact at two members
$$
       2p_{-2}\equiv-(a_{n-1}-a_{n'-1}),\qquad
       p_1\equiv a_{n+1}-a_{n'+1}\pmod {2^D}.
$$
The right sides are nonzero with magnitude below $2^D$
by Section 2.

For either outer slot further group by its real bin of width
$X^\rho Z$. For the simultaneous version use the two real
bins of widths $X^{(1+\rho)/2} Z$ instead. In either case
the total number of refined groups is $O(X L^2/Z)$.
Within each take a maximal disjoint matching meeting the
full-order conditions at the requested slots. By injectivity
and Section 4 only $O(L^2)$ unmatched centers can remain per
group. This loses $O(X L^4/Z)=o(N)$ in total and proves
case 2 before selecting the depth.

## 4. Denominators and parity

For endpoints $e<e+g$ write $Q$ for the reduced denominator
of $(P_{e+g}-2^gP_e)/(2^g-1)$. Require
$$
                 Q>2^{(1/2-1/L)g},\qquad
                           \operatorname{ord}_Q(2)=g .
$$
For a fixed endpoint in a slot, failures occupy $O(L^2)$
distinct labels at precision $D+1$ by the
[fixed endpoint estimate](full-order-errors.md#2-a-fixed-endpoint-on-either-side).
Indeed take $\delta=1/L$ there and split distances on each
side into $O(L^2)$ intervals of ratio $1+1/L$. The spacing
$\lceil L^3\rceil$ exceeds both $D+1$ and $100L\log_2 X$
as needed. There are at most five labels per interval per
side. This bound also applies at precision $D$.

For each disjoint pair use the [two-position sieve](pair-split.md#4-obtaining-the-odd-pairing)
with the earlier of the two tested slots, or the sole slot for
a single test. For $\gg X/L$ depths in $[X,1.05X]$ one current
position has odd half-totient and the other even. Both remain
legal through three more depths, and the weighted columns agree
with the prefixes at the claimed precisions. Counting incidences
gives the stated common depths after a loss of at most a factor
$O(L)$ in the number of pairs.
