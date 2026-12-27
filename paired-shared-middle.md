# A full-scan separation keeping all repeated divisors and both tails

Keep one interior argument in full, along with the final slots,
the small divisors, a group of large divisors at early slots
and every individual term sufficiently close to an integer. On the whole consecutive scan the resulting actual
first harmonic tends to zero, even conditional on prime data.
The omitted comparison is **unchanged** and its first harmonic
tends to $\rho$ or one. With probability $1-o(1)$ the reduction
keeps every divisor occurring at two distinct input arguments,
even across a prescribed family of exponentially many rows in
the parameter $T$ below.

This is a projection of the actual lists. The missing terms are
large divisors occurring at only one argument in the tested family.
They could still cancel the projection.

## 1. Construction

Use the [original disjoint lists](paired-disjoint.md#1-the-statistic),
strict pair, signs, odd pairing, step $3H$, reference $i=0,1$,
remote row $N\le r<2N$ and $K=L$ or $m$. Keep them fixed as the
start $t$ runs through the full consecutive scan. Write
$$
 A=D_K(2r)-D_m(i),\qquad
 U=A-D_\infty(2r)+D_\infty(i),\qquad
 T=m^\alpha,\quad 0<\alpha<1/2 .
$$
At slot $j$ of each of the eight lists an argument $y=t+c+j$
contributes with the original sign and weight $2^{-j}$. For fixed
$0<\varepsilon<1/2$ mark one argument $z=t+c_*+\ell$ in any
list with $\varepsilon m\le\ell\le(1-\varepsilon)m$. It lies
before both cutoffs for large $X$.

For each summand $\varphi(d)$ in $V(y)$ keep the summand if
**any** of the following holds.

* The site is the mark or $j\ge m-T$.
* $d\le e^{4T}$.
* $j\le20T$ and $y/d$ has a prime factor at most $e^{4T}$.
* $\|2^{-j}\varphi(d)\|_{\mathbb R/\mathbb Z}\le 2^{-4T}$.

Call the resulting real comparison $F$. Apply the same rule
if extending the lists to infinity. Since $L>m-T$ eventually,
the omitted angle is still exactly $U$. One can also explicitly
keep all divisors shared by two distinct inputs through slot $2m$
in the family of Section 4. That addition affects a set of
probability $o(1)$.

Use the [middle-bit record](paired-proper-middle.md#1-statements)
with this $T$. At the inputs through $j\le20T$ and those with
$m-T\le j\le m+6T$, give all prime powers dividing the input
for primes through $e^{4T}$, including exact exponents. The mark
may be selected using the record. Reveal $v_2(\varphi(z))$ after
selection. Denote the resulting data by $\mathcal D$.

**Theorem.** Write $W_s(x)=\lfloor2^s\{x\}\rfloor$, $s=\lfloor T\rfloor$.
For arbitrary $\mathcal D$-dependent choices of odd integer
$|h|\le 2^T$ and real $\lambda,\mu,\nu$ with $|\lambda|\le2^T$,
$$
 \mathbb E_{\mathcal D}\,
 d_{\rm TV}\left(
 \mathcal L(W_s(hF+\lambda U+\mu t+\nu)\mid\mathcal D),
       \operatorname{Unif}\{0,\ldots,2^s-1\}\right)=o(1).         \tag{1}
$$
In particular, uniformly in the initial choices,
$$
 \mathbb E_t e(F)=o(1),\qquad \mathbb E_t e(F-U)=o(1),\qquad
 \mathbb E_t e(U)=
 \begin{cases}
    \exp(-1/(8\ln 2))+o(1)&K=L,\\
    1+o(1)&K=m .
 \end{cases}                                                   \tag{2}
$$
Here $e(x)=\exp(2\pi i x)$. The last assertion is the
[omitted law on the start scan](paired-first-slot.md#3-the-omitted-law-survives-selection),
using the all-start case with integer multiplier one. The record
does not restrict the scan to any single value.

## 2. The record and the choice of mark

The [middle-bit proof](paired-proper-middle.md#2-a-multilinear-estimate)
applies with these data. Here are the details of two enlargements.
First include in the residue modulus the least power above $m^{10}$
of each prime through $m^{2/3}$. Its additional log size is
$O(m^{2/3}\ln m)=o(m/(\ln m)^{24})$. Even if the odd modulus
was already $Z=X^{1/(\ln m)^{24}}$, replacing its upper bound
by $Z^2$ has no effect on the proof. The relevant moduli and
the total counts in the record expansion are still $X^{o(1)}$.
The chance of any ambiguity from divisibility by an entire
included power is $O(Tm^{2/3}m^{-10})$. Larger primes give
a square at one of these $O(T)$ sites with probability
$O(T\sum_{p>m^{2/3}}p^{-2})=o(1)$, by counting multiples.
Thus the ordinary tests and the extended residue determine the
requested powers outside probability $o(1)$. Use any default
on ambiguities. This alters the joint law including the selector
by $o(1)$ in total variation.

Second the list of possible marks now has size $O(m)$. In the
[exposure of the large primes](paired-odd-linear.md#3-exposing-the-large-primes)
the main terms for coverage and logarithmic mass still use
$\sum_c\pi_c=1$. The errors $e^{-B^3}$ for $B=\ln m$, the
normalized rounding errors $X^{-1+o(1)}$ per prescription,
the smooth-part bound $\exp(-c_\varepsilon B^{24})$ and the
prime-square and grid losses still suffice with $O(m)$ choices.
So does $O(m\ln X/2^{\lceil10B\rceil})=o(1)$ for the large
valuations. The count in the final summation remains
$X^{o_\delta(1)}$ at fixed exposure parameter $\delta$.

## 3. The retained terms

Let $\sigma$ denote the sign at the mark. With probability $1-o(1)$
there are affine functions $f,g$ of $t$ with coefficients given
by $\mathcal D$ such that
$$
 \|F-\sigma 2^{-\ell}V(z)-f(t)\|_{\mathbb R/\mathbb Z}
                   \le 2^{-3T},\qquad
                 |U-g(t)|\le 2^{-3T}.                          \tag{3}
$$
To prove this, first reserve the whole marked site. At unmarked
slots $j<m-T$ first account for the early group of large
contributions. Write $Y=e^{4T}$ and use $V_Y$ for the same sum
with the complementary-divisor sieve through $Y$ in place of $P$.
Use $F_D(y)=\prod_{p\le D,\ p\mid y}(1-1/p)$ and let $\chi_D(y)$
indicate absence of prime divisors through $D$. At $j\le20T$
the group with some prime factor of $y/d$ at most $Y$ sums to
$$
 V(y)-V_Y(y)=y(F_P(y)-F_Y(y))-\chi_P(y)+\chi_Y(y),
$$
which is affine on the record. This follows by subtracting the
two [proper-divisor identities](paired-disjoint.md#2-disjointness-and-exact-cancellation).
Treat the remaining terms once each.

* For $j\le20T$ the record gives all divisors through $e^{4T}$
  and determines whether $y/d$ has no prime divisor through $Y$.
  Thus the small-divisor contribution outside the group is known.
  At later slots their total absolute contribution is
  $O(e^{8T}2^{-20T})$ by $\varphi(d)\le d$.
* For the remaining near-integer terms the sum of distances to
  integers is at most $2^{-4T}$ times the total number of divisor
  occurrences through $m$. The latter has mean $O(m\ln X)$ by
  counting multiples on the scan, so it is at most $2^{T/2}$ off
  probability $o(1)$.

For all $m-T\le j\le m+6T$, actual and omitted alike, use
$$
 V(y)=y\left(F_P(y)-\prod_{p\mid y}(1-1/p)\right)
                        -\mathbf1_{(y,\Pi)=1}.
$$
Truncate the product at $e^{4T}$. This gives a known affine
function of $t$ with unweighted error $O(Xm e^{-4T})$ since
$y\ll X$ has $O(m)$ prime factors. Summed with the original
weights the error is $O(m2^T e^{-4T})$. The omitted terms after
$m+6T$ contribute $O(2^{-6T})$ by $V(y)\le y$. This proves (3).

Since $h$ is integral, the phase in (1) differs modulo one by
at most $2^{1-2T}$ from
$$
       h\sigma 2^{-\ell}V(z)+h f(t)+\lambda g(t)+\mu t+\nu .
$$
The first $\lfloor3T/2\rfloor$ fractional bits of this last
quantity are asymptotically fair in mean conditional total
variation. Indeed multiplying by $2^\ell$ and taking the floor
puts these bits at integer positions $\ell-1$ down to
$\ell-\lfloor3T/2\rfloor$ in the
[affine-twist theorem](paired-proper-middle.md#1-statements),
since $t=z-c_*-\ell$ and the shift is known. All positions
are interior with margin $\varepsilon/2$. On the finer uniform
grid the fraction of bins meeting the $2^{1-2T}$ neighborhood
of a boundary of an $s$-bit bin is $O(2^{-T/2})$. Therefore
the change in the $s$-bit answer has probability $o(1)$.
This proves (1) and the actual estimates in (2).

## 4. Simultaneous coverage of repeated divisors

Fix any family of at most $\exp(\alpha T/4)$ original rows.
Collect their remote and reference arguments through $2m$,
counting each distinct translate of $t$ once. With probability
$1-o(1)$ **every pair of distinct arguments** in this collection
has gcd at most $e^{4T}$. In particular every divisor shared
by two different arguments is retained everywhere it contributes.

To see this take $u=\alpha/2$ and any two arguments $y,y+\Delta$
with $\Delta\ne0$. Since $|\Delta|\ll X$, counting multiples gives
$$
 \mathbb E_t (y,\Delta)^u
 \ll\sum_{d\mid|\Delta|}d^{u-1}
 \le\prod_{p\mid\Delta}(1-p^{u-1})^{-1}
 \le\exp(O_\alpha(m^u)).
$$
For the final bound there are $O(m)$ different primes and the
sum of the first $O(m)$ integer powers $l^{u-1}$ is $O_\alpha(m^u)$.
Thus a union bound costs
$O(m^2)\exp(\alpha T/2-4uT+O_\alpha(m^u))=o(1)$.
This concerns coverage only. The conditional estimate (1) uses
the record for the chosen comparison.

## 5. The remaining sum

Put $R=A-F$. On the event of Section 4, every summand in $R$
has $d>e^{4T}$, occurs at only one distinct argument in the
family through $2m$, lies before $m-T$ and has distance from
an integer greater than $2^{-4T}$ after weighting. The marked
site contributes nothing to $R$.

At every start the total unsigned weight discarded in each list
is $O(Xm e^{-4T})$. Indeed through $20T$ it is bounded using
$$
       0\le V_Y(y)\le y\sum_{p\mid y,\ p>Y}1/p\ll Xm/Y,
$$
and later by $O(X2^{-20T})$ on summing the weights.
With probability $1-o(1)$ the discarded fraction of the unsigned
weight in **each of the eight lists** is at most $e^{-2T}$.
To see this, the first argument $y$ of each list has a prime
factor in $(P,e^T]$ with probability $1-o(1)$. The count has
mean $\ln(T/\ln P)+O(1)\to\infty$ by Mertens and variance at
most the mean plus $o(1)$ by counting multiples of prime pairs,
since $e^{2T}=X^{o(1)}$. The resulting retained term at $d=y/p$
has weighted size $\gg X e^{-T}/\ln X$ by the Mertens product
bound. Compare this with $O(Xm e^{-4T})$ and take a union bound.
This relative estimate concerns the positive terms before signs
and phase reduction. The absolute bound still grows with $X$.

Under rationality, $A-U$ would be integral at every sufficiently
large scale by [affine cancellation](paired-alternating.md#1-statement)
and $Q_X\mid g$. In that case $R$ would have to reproduce
$U-F$ modulo one exactly. In particular it would have to give
the same uniform bit law as in (1), with $R$ in place of $F$
and $|\lambda|\le 2^{T-1}$, $|h|\le 2^{T-1}$ odd, by using
$-h$ and $\lambda+h$ there. Nothing here rules out that
cancellation.
