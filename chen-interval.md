# Strict rounded pairs in every interval of length X exp(−c ln X / ln ln X)

[Small gaps](chen-short.md) keep the two sites close to each
other. Here we can also locate both sites near **any prescribed
start**. We need uniformity in that start for the
[shorter translation test](chen-local-test.md). We use the
unweighted version of the prime construction.

## 1. Statement

Write $L=\ln X$, $B=\ln L$, $Q=B^2/\ln B$. Fix positive parameters
$\sigma,\gamma,\alpha,\beta,u,w$ as in
[the rounding argument](chen-rounding.md#1-one-pair), so
$$
      \sigma+\gamma+\alpha+\beta<2,\qquad
                    u+w<\zeta(2)\sigma^2/2 .
$$
There is a fixed $c_*>0$ such that for all sufficiently large
$X$, **each** interval $I\subset[2.4X,2.7X]$ of length
$$
          H=\lfloor X\exp(-c_*L/B)\rfloor,\qquad \delta_0=H/X
$$
contains $X^{1-o(1)}$ disjoint pairs with $4\mid n-v$ and all the conclusions
of that argument, using the same definitions of $R,h$.
Moreover we may insist that
$$
           n-v,\quad |a_n-a_v|,\quad m+2
                        \ll X\exp(-2c_*L/B).
$$
Here $a_i=\varphi(i)/2$, $P_2=0$, $P_i=2P_{i-1}+a_i$ for
$i\ge3$ and $m=1+v_2(P_{n-1}-P_{v-1})$. The number of pairs
is per interval. We do not assert disjointness between
overlapping intervals.

## 2. A prime estimate at the shorter length

We record the changes needed in the
[character sum proof](chen-large-uniform.md#1-the-smoothness-restriction-and-character-sums).
Work with $Q_0=X^\kappa$ for a fixed $0<\kappa<.001$. List
the conductors $f\le Q_0$ of primitive characters having a
nontrivial zero in
$$
   (1-\Re\rho)L\le1000B,\qquad
                       |\Im\rho|\le \delta_0^{-1}L^{1000}.     \tag{1}
$$
Call such conductors bad. There are $L^{O(1)}$ of them by the
[log-free density estimate of Klurman, Mangerel and Teräväinen,
Lemma 7.3](https://arxiv.org/pdf/1909.12280#page=17).
In fact at heights through $X^{.01}$ and conductors through
$Q_0$ the number of zeros in $j\le(1-\Re\rho)L<j+1$ with
real part at least $1/2$ is $O(\exp(.03(j+1)))$, as in the
linked proof.

If $c_*$ is sufficiently small there are no bad $f\le L^{500}$.
Indeed [the classical zero-free region and Siegel's estimate
as stated by Thorner and Zaman](https://arxiv.org/pdf/2108.10878#page=1)
exclude nonexceptional zeros since
$$
   13\ln(f(\delta_0^{-1}L^{1000}+3))\cdot1000 B/L<1 .
$$
An exceptional real zero would have $1-\Re\rho\gg f^{-1/1000}
\ge L^{-1/2}$. For conductor one use the zeta factor at modulus
two. This step need not be effective.

For a primitive character $\chi$ of conductor $f$ put
$$
 E_J(\chi)=\sum_{p\in J}\chi(p)-
                  \mathbf1_{f=1}\int_J\frac{dt}{\ln t}.
$$
The sum is over primes. For $X^{1/4}\le U\le 4X$ and any
subinterval $J\subset[U,2U]$ of length $\ll\delta_0 U$,
$$
 \sum_{f\le Q_0}\sum_\chi^*|E_J(\chi)|\ll\delta_0 U/L,\qquad
 \sum_{f\le Q_0,\ f\ {\rm not\ bad}}\sum_\chi^* |E_J(\chi)|
                             \ll\delta_0 U L^{-180}.            \tag{2}
$$
Use the same smoothing radius $X^{-.005}$ as in the character
sum proof. The Mellin weight there has the additional trivial
bound $O(\delta_0/L)$ by its support. The smoothing, high-zero
and contour errors have fixed power savings and so absorb
$\delta_0^{-1}=X^{o(1)}$. The remaining zeros in strip $j$ cost,
per zero after division by $U$,
$$
     \ll \frac{e^{-.25j}}L
                \min\big(\delta_0,(1+|\Im\rho|)^{-1}\big).
$$
Sum with the strip counts. For the second estimate either
$j>1000B-1$ or the minimum is at most $\delta_0 L^{-1000}$.

Exclude **every odd prime divisor of any bad conductor** from
the two multipliers, a set of $L^{O(1)}$ primes. For any slope
$u_0$ equal to one of the multipliers, with $v_2(u_0)\le1$,
a bad conductor then has $f/(f,u_0)>L^{500}/2$. The argument
of (4) in the character sum proof now gives
$$
 \sum_{f\le Q_0}\left(\sum_{\substack{r\le X\\f\mid u_0r}}
                \frac1{\varphi(u_0r)}\right)
                       \sum_\chi^*|E_J(\chi)|
                  \ll \frac{\delta_0 U}{u_0} L^{-170}.          \tag{3}
$$
Indeed the inner weight is $\ll L/(\varphi(u_0)
\varphi(f/(f,u_0)))$. No exceptional prime need be omitted
from the variable sieve moduli.

## 3. The short interval Chen count

Use [the large slot primes and auxiliary primes](chen-short.md#1-a-larger-pool-of-primes)
with $s=\lfloor\sigma B\rfloor$, $R_*=X^{\epsilon_0/s}$
for the slot scale and $Z_i=X^{\epsilon_i}$ for the three
auxiliary scales. Keep all the restrictions of that proof and
the extra prime exclusions of Section 2 on the primes themselves.
These exclusions cost negligible reciprocal weight by their
cardinality and the lower endpoints of the prime ranges.
Take the hierarchy of fixed positive exponents from that proof,
with $\epsilon_3$ sufficiently small for the conductor and
sieving estimates below. Finally take $c_*<\epsilon_0/(4\sigma)$
as well as small enough in (1). No assignment primes or extra
progression are used.

Let $c,d$ be a multiplier pair and $d_*=dz_1z_2z_3$. Put
$x=\lfloor2X/(cd_*)\rfloor$. Uniformly, the number of
$$
          n\in I,\quad n=cp,\quad n+1=d_*w_0
$$
with $p$ prime and $w_0$ prime or a product of two distinct
primes above $X^{.09}$ is $\gg H/(cd_*L^2)$. In the latter case
we still require the smaller factor to be at most $X^{1/2-\delta}$
with fixed $\delta>0$. We give the distribution details since
a long-interval remainder alone would swamp the main term.

Use the [prime and switched estimates](chen-large-uniform.md#2-the-distribution-estimates-in-chens-argument)
with the original $x$, cutoff $x^{1/10}$, middle endpoint
$x^{1/3-\epsilon}$ and level $x^{1/2-\epsilon}$. Use the
corresponding image of $I$ for each sequence and the fixed
outer bound $(2.7X+1)/d_*$ in the triple ranges. Both slopes
are $\le X^\eta$ with $\eta$ sufficiently small compared with
$\kappa,\epsilon$. The summed errors needed are
$O(\delta_0 x L^{-10})$.

* For primes, the small conductor part is exactly (3) with
  $u_0=d_*$ and $U\asymp X/c$. For conductors above $Q_0$
  the mean value bound in the linked proof has a fixed power
  saving relative to $x$, also for subintervals by subtraction.
* For switched products $v=p_1p_2p_3$ write $m_0=p_1p_2$.
  In the small conductor calculation **fix $m_0$ first**,
  without partitioning the product interval into boxes.
  The permitted $p_3$ lie in the image of $(I+1)/(d_*m_0)$
  intersected with the prime cutoff, an interval of relative
  length $O(\delta_0)$. At each $m_0$ use (3) with $u_0=c$,
  $U\asymp X/(d_*m_0)$, splitting into dyadic intervals as
  needed. Here $U\ge X^{1/4}$ by the factor ranges. The pair
  weight on $m_0$ is at most two. Bounding its character by
  one and using $\sum_{m_0} 1/m_0=O(L)$
  gives $O(\delta_0 x L^{-169})$. For a nonprincipal induced
  character replace just the $p_3$ character by its primitive
  version, dropping coprimality on $m_0$ only in absolute upper
  bounds. The replacement errors and principal coprimality
  errors are covered by the fixed power bounds there since
  all factors exceed $x^{1/10}$.
* For the large conductor part we can use boxes with side
  ratios $1+\delta_0 L^{-25}$. The factor ranges
  $x^{.29}\le m_0,p_3\le x^{.71}$ and $m_0p_3\asymp cx$
  are unchanged. The number of boxes is $X^{o(1)}$, which
  the large conductor power saving absorbs. To avoid any
  dependence of boundary estimates on the number of boxes,
  one can first replace the product region by interior boxes
  **before** the character expansion. The omitted products
  are within $O(\delta_0 cx L^{-25})$ of an endpoint.
  Counting all integers in each class, with multiplicity at
  most six, gives a summed error
  $O(\delta_0 xL^{-23}+x^{1/2-\epsilon})$, including the
  corresponding main terms. For this interior union the
  preceding small conductor argument still applies since
  the union of allowed $p_3$ boxes at each $m_0$ is one interval.

This proves the two discrepancy bounds. For the main term
triple count, (2) at conductor one gives the prime number
theorem for each unboxed $p_3$ interval with absolute error
$O(\delta_0 U L^{-180})$. Its endpoints stay above the cutoff
by the factor ranges. The prime reciprocal sums and limiting
integrals are the same as in the [Chen calculation](chen-uniform.md#3-sieve-and-numerical-margin)
with the small slope logarithm corrections of
[the large multiplier argument](chen-large-uniform.md#3-sieve-with-one-prime-omitted).
Indeed the shorter length supplies the common factor $|I|/(cd_*)$
in place of the original parameter length, with the same
$O(1)$ changes in the logarithms of the images. The numerical
margin stays positive. The square overcount still saves a
fixed power, and the upper sieve deleting nearly balanced
semiprimes still works since restricting to $I$ shortens
each progression by only $X^{o(1)}$. This proves the claim.

## 4. The shortened collision count

Put $G,\mathfrak P$ as in [the slot count](chen-short.md#1-a-larger-pool-of-primes).
Its proof applies at $s=\lfloor\sigma B\rfloor$. In particular
$$
   v_2(G)=s,\quad \mathfrak P=\sum_{c,d}(cd)^{-1}
                 \ge\exp(-O(B^2)),\qquad
   \ln(G\mathfrak P/L^2)\ge
                       (\zeta(2)\sigma^2/2+o(1))Q.              \tag{4}
$$
Summing the supply and keeping the larger type now gives
$\gg M=H\mathfrak P/L^2$ centers. Representations are unique
by the factor ranges.

We can require the [individual valuation band](chen-rounding.md#2-the-two-individual-valuations)
$$
        \lfloor2B-B^{4/5}\rfloor\le v_2(P_{n-1})\le2B+B^{4/5}.
$$
Indeed at fixed $c,d_*$ the parameter interval has length
$\asymp H/(cd_*)\gg X^{.98}$ on reducing $\epsilon_3$.
All odd factors of the multipliers exceed $X^{1/B^6}$, and
their reciprocal sum is bounded. The comparison with independent
prime residues, coupling and unique minimum arguments in the
linked proof are unchanged. For the omitted factors, consider
the three sieves in [the individual estimate](chen-typical.md#1-a-typical-set-for-individual-centers).
Specifying a two-part of log size $O((\ln B)^2)$, or a squarefree
subproduct $\le X^{.3}$ coprime to $cd_*$, leaves progressions
of length $\gg X^{.6}$. For a prime $p_1>X^{.1}$ of high
two-adic mark with $n-i=m_1p_1$, the prime interval now has
length $H/m_1$, and the progression step is at most
$cd_*\exp(O((\ln B)^2))$. Thus even for $m_1\le 3X^{.9}$
the length in the progression is $\gg X^{.08}$. The sieve
loss for the omitted primes dividing $2m_1cd_*i(i+1)$ is
still $B^{O(1)}$. These give the same estimates normalized by
$cd_*L^2/H$ per parameter. The removal is $o(M)$ in total.

For distinct centers $n=cp,v=c'p'$ in this interval
of the same type and $C=\varphi(c)/G$, consider the conditions
$$
 W(n)=W(v),\quad 2^k\mid C(p-1)-C'(p'-1),\quad
                   4|T_n-T_v|\le Xe^{-\lambda}.
$$
Use $W(i)=2a_i+a_{i+1}$ and $T_i=\sum_{l\ge0}2^{-l-1}a_{i+l}$.
For $k,\lambda\ge0$ of size $O(Q)$ with $k$ integral we have
$$
 \#\text{ such ordered pairs }\ll
       \frac{HG\mathfrak P^2}{L^4}\,
                     2^{-k}\exp(-\lambda+O(\sqrt B)).           \tag{5}
$$
As in [the small-gap estimate](chen-short.md#6-matching),
$$
          W(n)=5n/4+O(Xs/R_*),\qquad
                 a_n/W(n)=2/5+O(s/R_*).
$$
Since $Xs/R_*\ll X\exp(-2c_*L/B)=o(H)$, the common variable
$2W/G$ is restricted to an interval of length $O(H/G)$.
Thus in [the line length bound (4)](chen-short.md#3-the-length-and-determinant-estimates)
replace just the numerator $X$ by $H$. The resulting upper
bound still exceeds $X^{\delta/2}$, so integer rounding is
harmless. All prime ranges, determinants, and reciprocal sums
of line weights are unchanged. Intersecting the line with the
conditions $n,v\in I$ only shortens its parameter interval.
The total count on lines shorter than $X^{\delta/2}$ is still
negligible by the fixed power saving there. All remaining
[exceptional line estimates](chen-short.md#4-bad-lines-with-large-determinants)
are multiplied by the new length bound. The
[unweighted real estimate](chen-short.md#5-weighted-collision-bound)
uses the same scale $X$ for the tail, and the same minimum
parameter length. This proves (5).

## 5. Matching and visibility

With $R_0=\lfloor2B-B^{4/5}\rfloor$, $R=R_0+\lceil uQ/\ln2\rceil$
and $h=\lfloor\alpha B\rfloor$, use the
[four-coordinate key](chen-rounding.md#3-adding-the-fractional-condition-to-the-match).
Adjoin the residue of the center modulo four. There are still at most a constant times
$$
       N=(H/G)2^{R-R_0}e^{wQ}2^{h+\beta B}
$$
keys by the reduced range of $W$. Now $\ln(M/N)\ge
(\zeta(2)\sigma^2/2-u-w+o(1))Q$ by (4). Every fixed positive
fraction of the sample gives $\gg M^2/N$ ordered off-diagonal
matches. For $k=\lfloor R-\gamma B-s\rfloor$ apply (5) at
$(k,wQ)$ and $(0,(u+w)Q+4B)$. Their total relative to $M^2/N$
is at most
$$
     2^{R-R_0+h+\beta B}\exp(O(\sqrt B))
                  \left(2^{-k}+\exp(-uQ-4B)\right)=o(1).
$$
This is exactly the previous ratio, since the length cancels.
A maximal disjoint matching therefore gives $\gg M=X^{1-o(1)}$
pairs, with $W$ equal, the strict drop, matching bits and
rounded condition as claimed.

The two approximations to $W(n)$ and $a_n/W(n)$ give the
asserted bounds for the gap and increment. Apply
[the visibility argument](chen-precision.md#4-visibility-and-odd-pairing)
with subintervals of length a sufficiently large constant
times $X\exp(-2c_*L/B)$. There are $X^{o(1)}$ such intervals
and the ratio of the upper and lower bounds for the real
difference costs $O(Q)$ deletions in each. This gives the
bound on $m+2$. The translated-prime argument for the odd
pairing uses all depths in $[X,1.03X]$ as before.
