# Separating two totients inside an exact weighted return

Fix $s\ge1$ and $0<\epsilon<1$. Let $J$ consist of $s$ distinct
nonzero integers, possibly depending on $X$, with
$$
 |j|\le \exp((1-\epsilon)L\ln L),\qquad L=\ln\ln X .
$$
On a set of $\gg_s X$ integers $n\in[2.4X,2.7X]$ all $s$ maps
$$
                   n\longmapsto(\varphi(n),\varphi(n+j))
                   \qquad(j\in J)
$$
are separately injective. The threshold for $X$ may depend on
$s,\epsilon$. We construct an explicit prime-factor sample and
bound the number of ordered collisions inside it, before deletion,
by $X^{1-2\beta+o(1)}$ where $\beta=1/(100s)$.

In particular, we can force the exact integer identity
$$
        2(\varphi(n)-\varphi(v))+\varphi(n+1)-\varphi(v+1)=0
$$
on $\gg X$ disjoint pairs with both differences nonzero.
This is an exact return after two steps. Section 5 also gives
a nonconstant return over eight steps, as in the
[finite search](experiments/adjacent/alternating/README.md).
We keep the same two signed positions with odd current pairing.
We do not require an equal totient before this block. See the
[conditional construction](six-prime-return.md) for that extra
condition together with a prescribed drop and recovery.

## 1. The sample

Take
$$
  n=mp,\qquad X^{\beta/2}\le m\le X^\beta,\qquad p\text{ prime}.
$$
The representation is unique since $p>\sqrt{3X}$. We restrict
$m$ by requiring one common integer $G$ to divide $\varphi(m)$ with
$$
             \ln G=L(\ln L-\ln\ln L+O_s(1)).
$$
We can take the product from [the common divisor estimate](prime-collisions.md#1-a-common-divisor-on-a-short-block)
with its scale set to $X^{\beta/3}$. Indeed all exponents there
increase eventually with the parameter $L$ on their range of
primes. To check this, the expression before rounding is
$\mu-20\sqrt{\mu\ln L}$ with $\mu$ a fixed positive multiple of
$L$ and $\mu\ge 2000\ln L$. Its derivative is positive for large
$L$. The prime cutoff increases as well. On any dyadic interval
of $m$ in our range apply that estimate to shift $1$ of $m-1$,
up to $O(1)$ boundary terms. Thus the discarded proportion is
$o(1)$ uniformly on full dyadic intervals and
$\sum_m1/m\asymp_s\ln X$ over the retained $m$.
In particular $G>\max_{j\in J}|j|$ for large $X$.

Use the pool $\mathcal R$ of primes $r$ with
$$
 X^{9\beta}<r\le X^{10\beta},\qquad
 \xi\mid r-1\quad\text{for some prime }X^{3\beta}<\xi\le X^{4\beta}.
$$
Fix one such $\xi=\xi(r)$ for each $r$. For each $j\in J$
require a prime $r_j\in\mathcal R$ dividing $n+j$.
These conditions and the restriction on $m$ define the sample.

## 2. Lower bound

We have $\sum_{r\in\mathcal R}1/r\gg1$. In every complete dyadic
interval $(T,2T]$ in the indicated range, sum over $\xi$ the
number of primes $r\equiv1\bmod\xi$ there. By
[Bombieri–Vinogradov in prime-counting form, Maynard's Theorem 13](https://www.mathunion.org/fileadmin/IMU/Prizes/Fields/2022/jm.pdf#page=13)
at both endpoints this is
$$
 (\pi(2T)-\pi(T))\sum_\xi\frac1{\xi-1}
                      +O_s(T/(\ln T)^3)\gg T/\ln T.
$$
Indeed $X^{4\beta}\le T^{.45}$, and the reciprocal sum tends
to $\ln(4/3)$ by Mertens' theorem. Each $r$ occurs at most
three times. Summing over the intervals proves the claim.

For each retained $m$, sum over ordered distinct $r_j$ from this
pool. The congruences for $p$ select one reduced class modulo
$R=\prod_{j\in J}r_j\le X^{.1}$, since $m,|j|<r_j$. Each
modulus arises at most $s!$ times. At both endpoints of
$[2.4X/m,2.7X/m]$ apply Bombieri–Vinogradov again, using the
maximum over reduced classes. The main term is
$$
  \gg \frac{X}{m\ln X}
       \sum_{(r_j)\ \mathrm{distinct}}\prod_{j\in J}\frac1{r_j-1}
  \gg_s \frac{X}{m\ln X}.
$$
For the last inequality one may choose each prime in turn,
losing $O_s(X^{-9\beta})$ from its reciprocal sum. The error is
$O_s(X/(m(\ln X)^3))$. Each $n+j$ has $O_s(1)$ divisors in
the prime pool, so the multiplicity counted here is bounded.
Summing over $m$ proves the positive-density bound.

## 3. A large factor passed to the second totient

Fix $j\in J$. Let $n=mp$ and $v=m'p'$ be distinct sample
members with equal first totients. Necessarily $m\ne m'$ and
$$
 p'=1+\frac{\varphi(m)}{\varphi(m')}(p-1),\qquad
 y=v+j,\qquad \varphi(m')y=A p+B ,
$$
where $A=m'\varphi(m)$ and $B=(m'+j)\varphi(m')-A$.
Both $A$ and $\varphi(m')$ are smaller than $X^{3\beta}$.
Take a witness $r\mid n+j$ from the pool. We have $r\nmid y$.
Otherwise $r$ divides
$$
 mB-jA=m(m'+j)\varphi(m')-m'(m+j)\varphi(m).
$$
This determinant has size $O(X^{3\beta})<r$. Equality to zero
would imply
$$
 \varphi(m)-\varphi(m')=j\left(\frac{\varphi(m')}{m'}
                                  -\frac{\varphi(m)}m\right).
$$
The left side is divisible by $G$ while the right has absolute
value below $G$. Thus $\varphi(m)=\varphi(m')$ and then
$m=m'$ since $j\ne0$.

If the second totients agree too, then $\xi=\xi(r)$ divides
$\varphi(y)$. Hence either $\xi^2\mid y$ or there is a prime
$\ell\mid y$ with $\ell\equiv1\bmod\xi$. Fix $m,m',r$.
For the upper bound count $p$ as an integer in its interval
and only impose necessary congruences. The first one always
fixes $p\bmod r$ since $r\mid mp+j$.

* If $\xi^2\mid y$, the second fixes $p\bmod\xi^2$ as
  $(A,\xi)=1$. This costs $O(X/(mr\xi^2))$ choices.
* If $\ell\le\sqrt{3X}$, then $\ell>A$ and $\ell\ne r$.
  The second fixes $p\bmod\ell$. Summing gives
  $O(X\ln X/(mr\xi))$ choices, even summing reciprocals
  over all integers $1+t\xi$ with $t\ge1$ in this range.
* If $\ell>\sqrt{3X}$, write $y=w\ell$, $w\le\sqrt{3X}$.
  Now $r\nmid w$ and $y\equiv w\bmod w\xi$ implies
  $Ap+B\equiv\varphi(m')w\bmod w\xi$. When soluble this fixes
  one class modulo $w\xi/(w,A)$, coprime to $r$. The total is
  $$
     \ll\frac{X}{mr\xi}
            \sum_{w\le\sqrt{3X}}\frac{(w,A)}w
     \ll\frac{X\ln X}{mr\xi}\tau(A),
  $$
  where the last step sums over divisors of $A$.

Every combined modulus in this count is $O(X^{1/2+14\beta})$
and hence $o(X/m)$, absorbing interval rounding. Since
$\tau(A)=X^{o(1)}$ uniformly, summing over $r,m,m'$ costs at most
$$
 X^{1-3\beta+o(1)}
       \left(\sum_m\frac1m\right)
       \left(\sum_{r\in\mathcal R}\frac1r\right)
       \#\{m'\}
                   \le X^{1-2\beta+o(1)} .
$$
Here $p'$ is uniquely determined. Summing over the $s$ shifts
and removing all centers involved in a collision proves the
assertion. For $J=\{1\}$ the common-divisor restriction on $m$
can be dropped since the determinant argument only needs the
integer difference to have magnitude less than one.

## 4. Exact two-step returns

Use $J=\{1\}$. Remove the $o(X)$ exceptions to
$M\mid\varphi(n),\varphi(n+1)$ from the same
[common divisor estimate](prime-collisions.md#1-a-common-divisor-on-a-short-block),
applied at scale $2X$ with center $n-1$. Thus
$\ln M=L(\ln L-\ln\ln L+O(1))$. Put
$a_n=\varphi(n)/2$, $P_2=0$, $P_j=2P_{j-1}+a_j$ and
$s_j=\sum_{i\ge1}2^{-i}a_{j+i}$. The integer
$$
                         2a_n+a_{n+1}
$$
takes only $O(X/M)$ values. For arbitrary $b\ge0$ integral and
$T\ge1$ with $2^bT=o(M)$, group by that integer, the low
$b$ bits of $P_{n-1}$ and a bin of width $X/T$ for $s_{n-1}$.
There are $O(X2^bT/M)=o(X)$ groups. Within each group, any two
distinct members $n,v$ have
$$
 \Delta a_0\ne0,\qquad \Delta a_1=-2\Delta a_0,\qquad
 \Delta P_1=4\Delta P_{-1},\qquad
 \Delta s_1=4\Delta s_{-1},\qquad |\Delta s_{-1}|\le X/T ,
$$
using $\Delta f_j=f_{n+j}-f_{v+j}$. The first inequality follows
from joint injectivity. Pairing within each group leaves $o(X)$
members unmatched. One may even insist on gaps at least $R$
for any integer $R\ge1$ for which $R2^b T=o(M)$, since a
maximal matching leaves at most $R$ members in each group.
The [translated-prime sieve](pair-split.md#4-obtaining-the-odd-pairing)
then gives $\gg X/\ln X$ common depths $K\in[X,1.03X]$
with $\gg X/\ln X$ such disjoint pairs per depth and odd
difference at $n-1-K,v-1-K$.

These returns make the two endpoint normalized errors equal for
the full prefixes. The calculation alone leaves open an
internal drop and visibility of the first split by depth $K$.

## 5. Any length up to the common divisor bound

For $h\ge2$ set $W_h(n)=\sum_{i=0}^{h-1}2^{h-1-i}a_{n+i}$.
We can replace the two-term sum above by $W_h(n)$, even for
growing $h$, provided $2^h R2^b T=o(M)$. This implies
$h\le L^2$ eventually. All $h$ entries are multiples of $M/2$
on the same good set, so the number of sums is $O(2^h X/M)$.
Use the same grouping and matching. Consequently
$$
 \Delta P_{h-1}=2^h\Delta P_{-1},\qquad
 \Delta s_{h-1}=2^h\Delta s_{-1}.
$$
Since $(a_n,a_{n+1})$ is injective, the differences in the
vanishing sum cannot all be zero. At least two are nonzero,
of opposite signs. At $h=8$ this proves nonconstant returns of
the length in the scan. It does not force every entry to differ.
The real error at the final endpoint is at most $2^h X/T$.
At legal levels the normalized errors at both endpoints are
identical. The same identity holds for full prefixes regardless
of the levels.

For example, with $B=L\ln L/\ln2$ we may take
$h=\lfloor B/4\rfloor$, $R=2^b=T=2^{\lfloor B/5\rfloor}$
for the grouping, or increase $T$ to $2^{\lfloor B/3\rfloor}$
to get a saving at both endpoints. By grouping also by
bins of width $X/T'$ for the finitely many intermediate tails
at fixed $h$, a cost $O_h((T')^{h-1})$, we can require small
real differences at those slots as well.

## 6. A drop or many visible choices on the same anchor

Return to $h=2$. Put $d=\Delta a_0$, $p=\Delta P_{-1}$ and
$t=\Delta s_{-1}$. The two recurrences give
$$
 (\Delta P_{-1},\Delta P_0,\Delta P_1)=(p,2p+d,4p),\qquad
 (\Delta s_{-1},\Delta s_0,\Delta s_1)=(t,2t-d,4t).
$$
Let $b,r,w$ be nonnegative integers with $w\ge1$ and
$b+r+w\le(1-\epsilon)B$. At each large scale at least one of
the following occurs.

* There are $\gg X$ disjoint returning pairs with $2^b\mid p$,
  $|t|\le X2^{-r}$ and a strict interior drop, meaning
  $v_2(2p+d)<v_2(p)$. The final step is then an extra jump.
* There are $\gg X$ anchors, each with partners giving returns
  with $|t|\le X2^{-r}$ at $w$ distinct starting levels
  $b<m=1+v_2(p)\le\log_2 X-(1-o(1))B$. Both endpoints then
  give visible splits.

To see this, use the grouping in Section 4 with $T=2^r$.
Take a maximal disjoint matching of strict drops in each group.
If at least half the centers are covered we are done. Otherwise
in the remaining groups every distinct pair satisfies
$$
     v_2(p)\le v_2(d)\le\log_2(4X/M_{\rm odd}),
$$
where $M_{\rm odd}$ is the odd part of $M$. Indeed
$M_{\rm odd}\mid d\ne0$ and $|d|<2X$. The omitted power of two
has logarithm $O(L)$ by the common divisor construction. The
prefixes are therefore distinct by the displayed bound plus one bit.
In their binary tree, reading from low bits upwards, each branching
ancestor of a leaf provides a different partner level. Fewer than
$2^w$ leaves have fewer than $w$ such ancestors, by splitting
unit mass equally at each branch. Over all groups the exceptions
number $O(2^{w+b+r}X/M)=o(X)$.

In the second case some of the interior levels could be higher
than the depth. In the first case the endpoints could be hidden,
but the interior level is bounded by $1+\log_2(4X/M_{\rm odd})$.
For a fixed anchor in the second case one can retain all
its selected levels with odd pairing at $\gg X/\ln X$
depths. First group by parity as well. When the anchor position
is prime $3\bmod4$, each partner loses only an $O(\ln\ln X/\ln X)$
fraction of depths by the [two-prime upper sieve](prime-fiber-levels.md#5-many-depths-simultaneously).
A union bound over the $w$ selected partners works because
$w\ln\ln X/\ln X=o(1)$.

If $S=\sum_{i\ge1}2^{-i}\varphi(i)$ is irrational, at unbounded
scales the [successive-scale estimate](power-ties.md#5-size-of-the-missing-step)
gives visibility at every slot simultaneously for these pairs
(use the fixed length in Section 6). Under rationality with odd
denominator part $q$, a level $m$ at the start with
$2^{m-1}>2qX$ forces $t=0$. Indeed $qt\equiv-qp\bmod 2^{m-1}$
for $m-1\le X$ eventually, and for larger $m$ it suffices
to use $X$ bits. Thus in this case the exact return hides both
endpoints at the indicated depths, and the interior difference
of the tails equals $-d$.
