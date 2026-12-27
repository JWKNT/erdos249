# Removing whole slots at the first nonintegral totient terms

In the [disjoint trial](paired-disjoint.md), remove **one common
slot index in every column**, at both lengths and both references.
For almost every choice of that index in the window below, at almost
every start, the two resulting ordinary cosine means are below
$.695$. Both beat their true omitted means by more than $.139$.
Removing two indices gives $.548$ and removing a bounded number
depending on the accuracy gives arbitrarily small bias.

We keep all $N$ consecutive rows, the original cofactor restriction
and every summand at every retained slot. The result uses frequency
one. The masks are common across rows. The assertions are uniform
in the legal step and gap, with the exceptional sets allowed to
depend on them. The argument does not give a strict gain for the
empty mask.

## 1. The masks and bounds

Write $m=\lfloor\log_2 X\rfloor+1$, $B=\ln m$, $P=m/10$,
$\Pi=\prod_{q\le P}q$ over primes. Use the physical start $t=3n-3+j_0$
and step $h=2p_*\Pi$ of the disjoint trial. Thus $t$ ranges over
consecutive integers in a scan of length $.078X+O(1)$, the prime
$p_*\in[m^3,2m^3]$ avoids all $G+e$ for $|e|\le3m$, and
$$
 N=\lfloor X^{.8}\rfloor,\qquad N\le r<2N,\qquad
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor .
$$
Use any legal strict gap $G$ and either $i=0,1$. Put
$\Delta_d f(x)=f(x+d)-f(x)$, $D=\Delta_h\Delta_G$,
$e(x)=\exp(2\pi i x)$ and
$$
 V(y)=\sum_{\substack{1<d<y,\ d\mid y\\(y/d,\Pi)=1}}\varphi(d),
 \qquad Z_K^S(x)=\sum_{\substack{1\le j\le K\\j\notin S}}
                         2^{-j}V(x+j).
$$
For $S\subset[1,L]$ let
$$
 \begin{aligned}
 A_i^S &= DZ_L^S(t+2rh)-DZ_m^S(t+ih),\\
 F_i^S &= DZ_\infty^S(t+2rh)-DZ_\infty^S(t+ih),\\
 U_i &= A_i^S-F_i^S=A_i^\varnothing-F_i^\varnothing .
 \end{aligned}                                                    \tag{1}
$$
The actual omitted tails are unchanged. Removing a slot means
removing the terms at that position of the lists, even though
different columns there use different integers. The
[omitted Fourier estimate](paired-poisson.md#1-statements) and
[reference tail bound](paired-disjoint.md#2-disjointness-and-exact-cancellation)
give $\mathbb E_r e(U_i)=\rho+o(1)$ uniformly, with
$\rho=\exp(-1/(8\ln2))=.83498887\ldots$.

Fix $0<p<1$. Let $z_p$ be the standard normal quantile of order $p$.
Take any interval $\mathcal J$ of $d\to\infty$ consecutive indices
with $d=o(\sqrt B)$ and
$$
               j=2B+z_p\sqrt{6B}+o(\sqrt B)
                  \qquad(j\in\mathcal J).
$$
For example take $d=\lfloor B^{1/4}\rfloor$ and center the interval
at the nearest integer to $2B+z_p\sqrt{6B}$. Define
$$
 a=(1-p)^4,\qquad b=4p(1-p)^3,\qquad c=1-a-b,\qquad
 D_k(p)=\int_0^1(c+|a+b e(x)|)^k\,dx .
$$

**Theorem.** For every fixed $k\ge1$, at all but $o(X)$ starts,
for all but $o(\binom dk)$ sets $S\subset\mathcal J$ of size $k$,
$$
 \max_{i=0,1}\max\big(
      |\mathbb E_r e(A_i^S)|,\ |\mathbb E_r e(F_i^S)|\big)
                      \le D_k(p)+o(1).                          \tag{2}
$$
The order of the two almost-everywhere quantifiers can be reversed
by Markov's inequality. At $p=.17$ the following strict upper
bounds hold eventually.

| Number of deleted indices | 1 | 2 | 3 | 8 | 76 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Bound in (2) | .695 | .548 | .464 | .297 | .099 |

For one deletion the bound still holds with every modulus replaced
by $\mathbb E_r|\mathbb E_r[\,\cdot\mid\mathcal R]|$ on the low
records in §2. In general (2) is $O_p(k^{-1/2})+o(1)$ and the
conditional version is $O_p(k^{-1/4})+o(1)$. Hence any fixed accuracy
$\epsilon$ for the four moduli can be reached with $O(\epsilon^{-2})$
deletions, or $O(\epsilon^{-4})$ conditionally. The same bounds
hold for any fixed finite list of nonzero integer harmonics.
Finite trigonometric approximation of arcs consequently gives
arbitrarily small fixed arc discrepancy by taking $k$ large enough.

The [rational verifier](experiments/paired_intact_activation.py)
checks these bounds and prints lower and upper endpoints in
units of $10^{-9}$. At $p=.17$ we have $b<a$. Expanding the
$k$th power first reduces the calculation to moments
$$
 \int_0^1 |a+b e(x)|^j\,dx
       =a^j\sum_{s\ge0}\binom{j/2}{s}^2(b/a)^{2s}
             \qquad(0\le j\le k).
$$
Indeed expand the conjugate factors by the binomial series and
integrate. Beyond $s=100$ each term is at most $(b/a)^2$
times its predecessor for the displayed values of $k$.
Also
$$
 c+|a+b e(x)|\le1-\frac{2ab}{a+b}\sin^2(\pi x),
 \qquad D_k(p)\le\sqrt{\frac{\pi(a+b)}{8ab k}}
$$
by $\sin(\pi x)\ge 2x$ on $[0,1/2]$. At $.17$ the last bound
is below $1.356/\sqrt k$.

## 2. When a totient term can contribute

Write $F_P(y)=\prod_{q\le P,\ q\mid y}(1-1/q)$ over primes and
$\chi_P(y)=\mathbf1_{(y,\Pi)=1}$. The
[exact divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
is $V(y)=yF_P(y)-\chi_P(y)-\varphi(y)$. Applying $D$ to the
first two terms gives $h\Delta_G F_P(y)$, unchanged by translation
by a multiple of $h$. Thus for each removed index the contribution
of these two terms cancels between remote and reference. At the
four remote addresses put
$$
 y_{j,u,v}=t+(2r+u)h+vG+j,\qquad
 W_j=e\left(2^{-j}\sum_{u,v=0}^1(-1)^{u+v}
                                      \varphi(y_{j,u,v})\right).
$$
In particular
$$
 e(A_i^S)=\gamma_{i,S}(t)e(A_i^\varnothing)\prod_{j\in S}W_j,
 \qquad |\gamma_{i,S}(t)|=1 .                                  \tag{3}
$$
Here $\gamma_{i,S}(t)=e(-\sum_{j\in S}2^{-j}D\varphi(t+ih+j))$.
This includes all the reference deletions. The same identity
holds for $F_i^S$.

Use the score
$$
  S_y=\sum_{\substack{m^{10}<q\le Y\\q\mid y}}v_2(q-1),
       \qquad Y=X^{1/B^5},
$$
over primes. Call an address active at slot $j$ when $S_y<j$.
An inactive term $2^{-j}\varphi(y)$ is integral exactly. Keep a
common record $\mathcal R$ of the following data at fixed $t$.

* Keep all the prime hits defining the $4d$ scores, and
  $r\bmod 2^{\max\mathcal J}$.
* Keep all prime hits through $m^4$ in the four remote columns
  at indices $L+1,\ldots,L+\lceil5\log_2 m\rceil$.

This determines $U_i$ up to $o(1)$ uniformly. Indeed in the retained
tail slots replace $V(y)$ by
$(t+vG)(F_P(y)-F_{m^4}(y))-\chi_P(y)$. With the reference tail
and the remaining geometric tail, the error is
$$
 O\left(1/B+2^{-L}(Nh+m+Xm/m^4+Xm^{-5})\right)=o(1).
$$
We used $V(y)\le y$ and the fact that $y\le4X$ here has $O(m)$
distinct prime divisors.

**Score law.** At fixed $t$, the active indicators of any fixed
number of distinct remote addresses have joint law within $o(1)$
of independent Bernoulli variables of parameter $p$, uniformly in
those addresses. At a single address, uniformly in the slot,
$$
 \Pr_{t,r}\{S_y<j,\ v_2(\varphi(y))>j-B^{1/4}\}=o(1).            \tag{4}
$$

Here and below we use a simple truncation for prime records. At
each odd prime through $Y$ retain membership in $O(B)$ classes
of the row, merging identical classes and removing deterministic
coordinates. Include a dyadic row modulus $2^{O(B)}$. This
covers any fixed number of the above records even at different
starts. Uniform rows agree in total variation up to $o(1)$
with independent uniform residues at the different primes
and at the dyadic modulus.

For a proof, write a bounded test of modulus at most one as its
subset expansion about the state with no hits, keeping the dyadic
data fixed. For each subset of hits use the alternating sum over
its subcollections, of absolute value at most two to the subset
size. Truncate at $H_0=\lceil B^3\rceil$. With $u$ actual prime
hits the error is bounded by the nonnegative polynomial
$$
       E(u)=2\cdot3^{H_0+1}\binom{u}{H_0+1}.                   \tag{5}
$$
For $u\le H_0$ this is exact with zero error. Otherwise bound
the test and the truncated sum by $1+\sum_{j\le H_0}2^j\binom uj$
and use $\binom uj\le\binom{u}{H_0+1}\binom{H_0+1}j$.
Both expansions, including (5), have total absolute coefficients
and moduli at most $(O(BY))^{O(H_0+1)}2^{O(B)}=X^{o(1)}$.
In the independent model $\mathbb E32^u\le\exp(O(B^2))$ by
Mertens' estimate. Since $E(u)\le2\cdot4^u$ and vanishes for
$u\le H_0$, its second moment is $\exp(-\Omega(B^3))$ or smaller.
CRT rounding transfers the truncated test and its positive error
bound to the actual rows with error $X^{o(1)}/N$.

For a fixed number of scores remove primes dividing a difference
of two chosen inputs. These differences are nonzero by
disjointness. Their product has logarithmic size $O(m)$, so the
total reciprocal weight removed is $o(1)$ even after multiplication
by $v_2(q-1)$, since $q>m^{10}$. Each remaining prime sees distinct
classes. Independent Poisson hits of mean $1/q$ at each site give
the same joint law to error $O(\sum_{q>m^{10}}q^{-2})=o(1)$.
By the [weighted prime sums](prime-poisson.md#1-weighted-prime-sums)
each such score couples to a sum of a Poisson($B$) number of
independent marks of law $\Pr(w=l)=2^{-l}$, $l\ge1$, with expected
absolute difference $O(\ln B)$. Indeed $\ln\ln Y=B-5\ln B+O(1)$,
the bottom cutoff removes $O(\ln B)$ expected weight and the
change from $1/(q-1)$ to $1/q$ costs $O(1)$. Match the Poisson
intensities separately at each mark. The compound Poisson sum
has mean $2B$, variance $6B$ and the standard normal limit after
centering and scaling. This proves the activity law and shows
$\Pr(|S_y-j|\le2B^{1/4})=o(1)$. At fixed $r$, averaging $t$,
the probability of divisibility by $q\le4X$ is $O(1/q)$.
The omitted prime ranges in the score contribute $O(\ln B)$
expected two-valuation by the same weighted sums, and the
power of two contributes $O(1)$. Markov now proves (4).

## 3. From one active address to one whole slot

The arithmetic input, proved in §§5–9, is that for each of the
four columns and each fixed nonzero integer $l$,
$$
 \mathbb E_{t,j}\mathbb E_r
 \left|\mathbb E_r[\mathbf1_{S_y<j}e(l2^{-j}\varphi(y))
                         \mid\mathcal R]\right|=o(1),
 \qquad y=y_{j,u,v},                                          \tag{6}
$$
with $j$ uniform on $\mathcal J$. The proof works with any fixed
number of additional records of the size specified in §2.

Give slot $j$ type $0,1,2$ according as zero, one or at least
two of its four remote addresses are active. The types are
known from $\mathcal R$ and have limiting probabilities $a,b,c$,
independently at any fixed number of distinct slots. Type zero
has $W_j=1$. On type one, $W_j$ is Haar up to $o(1)$ in mean
conditional arc discrepancy averaged over $t,j$. Indeed use the
record to specify the winning address, then apply (6) and finite
Fourier approximation. There is no assumption on type two or
on the joint law of two active totients.

Write $\|Z\|_{\mathcal R}=\mathbb E_r|\mathbb E_r[Z\mid\mathcal R]|$.
By Markov twice, at all but $o(X)$ starts we can discard $o(d)$
indices so that the mean conditional type-one discrepancy, counted
as zero off that type, is $o(1)$ uniformly in the remaining indices.
Work at one such start. For **any** subset $J$ of remaining
indices of size tending to infinity the type counts $d_0,d_1,d_2$
in $J$, divided by $|J|$, tend in mean over $r$ to $a,b,c$
by the uniform two-slot law.

For any common factor $|Z(r)|\le1$,
$$
 \frac1{|J|}\sum_{j\in J}\|ZW_j\|_{\mathcal R}
       \le c+\int_0^1|a+b e(x)|\,dx+o(1).                       \tag{7}
$$
Choose record-dependent unit rotations $\eta_j$ to realize each
norm as a real projection. It suffices to bound the expected
absolute value of $\sum_{j\in J}\eta_j W_j$. Given the record,
type two costs $d_2$ and type zero contributes a fixed $A$ with
$|A|\le d_0$. By convexity the remaining cost is bounded by the
average over type-one slots of the conditional expectations of
$|A+d_1\eta_j W_j|$. If $d_1=0$ use $|A|$. Replace each marginal
by Haar, with error bounded by a constant times $d_1$ times its
discrepancy by bounded variation. After averaging and dividing by
$|J|$ the total error is $o(1)$. The circular integral is
nondecreasing in $|A|$ by symmetry and convexity. The count law
now gives (7).

If a positive fraction violated the bound in (7) individually by
a fixed margin, take precisely these indices for $J$. This proves
the single-deletion claim. In (3) take $Z=e(A_0^\varnothing)$.
The reference changes are constant in $r$ and both $e(U_i)$ are
uniformly within $o(1)$ of record units. Thus the same norm
bounds all four required readings up to $o(1)$.

## 4. A bounded number of whole slots

A positive-density family of $k$-subsets of the remaining indices
contains every transversal of some disjoint sets $J_1,\ldots,J_k$
of sizes tending to infinity. To see this, first retain positive
density on a Cartesian product by randomly partitioning the
vertices into $k$ nearly equal parts. For any fixed $n$, take
$n$ random vertices of the final part. The expected density of
their common neighborhood on the other parts is at least the
original density to the power $n$ by Jensen. Repetitions cost
$o(1)$. Induct on $k$ and then let $n$ grow sufficiently slowly.

Suppose a positive fraction violate (2) by a fixed margin.
Pigeonhole one of the four readings. Strip the deterministic
rotations in (3) and pigeonhole the arguments of the resulting
means in a sufficiently short fixed arc. On a positive-density
family the means of $Z\prod_{j\in S}W_j$ now project on one
direction above $D_k(p)$ by a fixed margin, with $Z$ common.
Average over a complete product as above. Writing
$Z_i=|J_i|^{-1}\sum_{j\in J_i}W_j$, this average is
$\mathbb E_r Z\prod_i Z_i$. Yet
$$
                      \mathbb E_r|Z_i|^k\le D_k(p)+o(1).
$$
Indeed use the type counts in $J_i$. Conditional on the record
apply convexity of $z\mapsto(d_2+|d_0+d_1 z|)^k$ to the average
of the type-one terms. After normalization the discrepancy
errors tend to zero as in (7), with a constant depending on
$k$. The count law gives the displayed bound. Hölder gives
the contradiction.

For the conditional assertion take a complete product inside
a putative positive-density family with excessive conditional
norm. In each part draw two distinct candidates, then select
one of the two fairly and independently. For fixed candidates,
Jensen bounds the squared norm by the mean square of the inner
conditional expectation. Use independent copies $r,r'$ given
the record to expand that square. Averaging the selection gives
for each pair $u,v$ a factor
$$
 \tfrac12\left(W_u(r)\overline{W_u(r')}
                  +W_v(r)\overline{W_v(r')}\right).
$$
Take absolute values and bound all factors by one except those
with types zero and one. Their number $H$ is known given the
record. For $H>0$ use Hölder with powers $H$ on the retained
factors. Each conditional $H$-th absolute moment equals
$I_H=\int_0^1|\cos(\pi x)|^H\,dx$ up to an error tending to
zero in mean, by the one-slot discrepancy and conditional
independence of the two copies. Bound the geometric mean of the
moments by their arithmetic mean. For $H=0$ use $I_0=1$.
Thus the expected squared norm is at most
$$
          \mathbb E I_H+o(1),\qquad H\sim{\rm Bin}(k,2ab),
$$
by the uniform type law at the $2k$ candidates. This is
$O_p(k^{-1/2})+o(1)$ by the binomial lower tail and
$I_n\ll(1+n)^{-1/2}$. Every selection was in the claimed
family, giving the conditional bound after taking square roots.
All arguments work with fixed nonzero powers in (3) by (6).
This completes the deductions from the one-address estimate.

## 5. A fixed input and two large factors

For (6) put $t_0=t+j$. Fix $t_0,u,v$ so the same physical input
$$
             y=y_0+Hr,\qquad y_0=t_0+uh+vG,\qquad H=2h
$$
is tested at several depths $j$. In §§5–9 the letters $H,k$ denote
the row stride and a prime factor count, respectively. We have
$y\asymp X$, $H=X^{.1/\ln2+o(1)}$,
$v_2(H)=3$, and the odd part of $H$ is squarefree with prime
factors at most $2m^3$. Put $g=(y_0,H)$, $R=H/g$. Fix a small
constant $0<\theta<.001$. Outside probability
$O(\theta+1/\ln(1/\theta))+o(1)$ over $r$ one can write
$$
 y=gAq_1\cdots q_k,\qquad (A,R)=1,\quad A\le X^{.005},
 \quad 2\le k\le 2/\theta,                                     \tag{8}
$$
where the $q_i$ are all the prime factors at least $X^\theta$
and are distinct.

Indeed $y/g$ runs in a unit class modulo $R$. For any prime
power coprime to $R$ the hit probability differs from its
reciprocal by at most $1/N$. Thus the part $A$ below $X^\theta$
has $\mathbb E\ln A\le(\theta+o(1))\ln X$ by
$\sum_{q\le X^\theta}(\ln q)/(q-1)=\theta\ln X+O(1)$ over primes,
summing powers through $4X$. The number of primes dividing
$y/g$ in $[X^\theta,X^{\sqrt\theta}]$ has mean
$\tfrac12\ln(1/\theta)+o(1)$ and variance at most this plus $o(1)$
by one- and two-prime counts. Markov and Chebyshev give the stated
cost. Prime squares above the cutoff cost $o(1)$ on summing
$1/q^2+1/N$ through $q\le\sqrt{4X}$.

We will majorize **nonnegative** tests on (8) by sums over
integer tuples. There is no need to impose order or separation
of the factors. On a good prime tuple the totient equals
$$
         P_*=\varphi(gA)\prod_{i=1}^k(q_i-1).                  \tag{9}
$$
Use this polynomial also on the integer tuples. We need a
count for their product in a short interval and a class modulo
$R$, with enough precision to retain the low records and to
pay for an upper sieve. We prove the two estimates used for
this purpose next.

## 6. A character sum on a short interval

Let $R_0$ be an odd divisor of $R$ and $E$ coprime to $R_0$.
For sufficiently small fixed $\kappa=\kappa(\theta)>0$ allow
$E\le X^\kappa$. For $X^{\theta/2}\le U\le X$, any interval
$\mathcal U\subset[U,2U]$, any residue $c\bmod E$, any
Dirichlet character $\chi\bmod R_0$ and $|v|\le X^{.061}$,
we have for some $c_0=c_0(\theta)>0$
$$
 \sum_{\substack{x\in\mathcal U\\x\equiv c\bmod E}}
          \chi(x)x^{iv}
   =\mathbf1_{\chi=\chi_0}\frac{\varphi(R_0)}{E R_0}
           \int_{\mathcal U} y^{iv}\,dy+O_\theta(U X^{-c_0}).
                                                                  \tag{10}
$$
The saving is uniform for all sufficiently small $\kappa$.

First take $v=0$. The principal case follows by inclusion and
exclusion with error $2^{\omega(R_0)}=X^{o(1)}$. For nonprincipal
conductor below $X^{\theta/20}$, impose the additional unit
conditions by inclusion and exclusion. Complete periods of the
primitive character on each progression vanish and the remainders
cost $O(X^{\theta/20+o(1)})$ in total.

For larger conductor choose a divisor $F$ of it in
$[X^{\theta/40},X^{\theta/30}]$, possible by accumulating its
small prime factors. Each character at a prime of $F$ is
nonprincipal. Group the primes of $R_0/F$ into $s=O_\theta(1)$
coprime moduli $d_i\le X^{\theta/20}$ by greedy accumulation.
Extend the local characters there to have modulus one everywhere,
using value one at nonunits, and enforce the omitted unit
conditions by inclusion and exclusion. On writing $x=dn$ with
$d\mid R_0/F$, divisors $d>X^{\theta/20}$ in this expansion
cost $O(U X^{-\theta/20+o(1)})$ in total. For the others write
$n=En'+c'$, $0\le c'<E$, on the required class, and put
$V=U/(dE)\ge X^{.4\theta}$. The extended factors are periodic
units of periods $d_i$ in $n'$, with the remaining character
a constant times $\chi_F(En'+c')$.

For a sequence $b$ bounded by one and supported on an interval
of length at most $V$, translating by $d_i,2d_i,\ldots,H'd_i$
and applying Cauchy gives, for $H'd_i\le V$,
$$
 \left|V^{-1}\sum_n b(n)\right|^2
 \ll\frac1{H'}+\frac1{H'}\sum_{j=1}^{H'}
          V^{-1}\left|\sum_n b(n+d_i j)\overline{b(n)}\right|.
$$
Apply this once per periodic factor with $H'=\lfloor V/d_i\rfloor$.
At its step the factor and its translates cancel. By iterated
Jensen the $2^s$-th power of the normalized sum is bounded by
a constant depending on $s$ times the sum of the diagonal costs
and the mean absolute final sum normalized by $V$.

The final character product uses the $2^s$ subset sums of the
shifts $d_i j_i$. Let $F_0\mid F$ consist of primes at which two
subset sums coincide. At any other prime $q\mid F$ the
[Weil character bound, Theorem 5](https://page.mi.fu-berlin.de/szabo/PDF/SubgraphsPNG.pdf#page=35)
gives $O_s(\sqrt q)$ for the complete sum. Indeed the linear
roots are distinct and their multiplicities are one or the
local character order minus one, after replacing conjugates by
powers. Complete periods modulo $F$ and the last remainder thus
cost at most
$$
                 X^{o(1)}\sqrt{F_0/F}+O(F/V)
$$
after normalization. For $e\mid F$,
$\Pr(e\mid F_0)\le 2^s C_s^{\omega(e)}/e$. Each $j_i$ ranges
over more than $e$ choices, and at each prime the collision is
in a union of boundedly many proper linear hyperplanes, as
$(d_i,F)=1$. CRT gives the bound. Thus
$$
 \mathbb E\sqrt{F_0}\le\sum_{e\mid F}\sqrt e\,\Pr(e\mid F_0)
 \le X^{o(1)} .
$$
This proves a power saving at $v=0$, including
the sum over $d$. Partial summation extends it to $|v|\le X^\eta$
for sufficiently small fixed $0<\eta<\theta/50$.

For $X^\eta<|v|\le X^{.061}$ group **all** primes of $R_0$
into the periodic factors as above, taking $F=1$ and padding
with factors one to ensure $s\ge10/\theta$. Use the same unit
expansion and lengths, now taking
$$
 D_0=V(X^{\eta/2}/|v|)^{1/s},\qquad H'_i=\lfloor D_0/d_i\rfloor .
$$
These lengths save a power on the diagonal since
$D_0\ge V X^{-.061/s}$. Except for a proportion
$O_s(X^{-\eta/(4s)})$ of choices, all shifts are at least
$D_0X^{-\eta/(4s)}$. On a nonempty final interval the phase is
$v$ times an $s$-fold difference of $\ln(n'+c'/E)$. By iterated
integration its second derivative has absolute value comparable,
up to constants depending on $s$, to
$|v|\prod_i(d_i j_i)/V^{s+2}$. This lies between constant
multiples of $X^{\eta/4}/V^2$ and $X^{\eta/2}/V^2$. The second
derivative estimate for exponential sums gives a normalized
bound $O_s(X^{\eta/4}/V+X^{-\eta/8})$. The principal integral
in (10) is itself $O(U/|v|)$ before its density factor.
This proves (10).

## 7. Counting integer tuples

Fix $A,k$ as in (8) and take the $q_i$ now to be integers in
dyadic boxes $[D_i,2D_i)$, $D_i\ge X^\theta/2$, intersected
with $q_i\ge X^\theta$. To give an original row we require
$$
 z=\prod_i q_i\in\mathcal I,\qquad z\equiv b_0\bmod R,\qquad
 r=(Az-y_0/g)/R ,
$$
where $b_0$ is a unit class and $\mathcal I$ is the half-open
product interval from $N\le r<2N$. It has length $L_0=RN/A$
at scale $Z\asymp X/(gA)$ with
$$
 L_0/Z=X^{-f+o(1)},\qquad f=.2-.1/\ln2<.056.
$$
For any box meeting this range $\prod_i D_i\asymp_k Z\ge X^{.85}$
for large $X$, using $.1/\ln2+.005<.15$. The real volume
$\mathcal V$ of the region before the congruence is $O_k(L_0)$
by integrating out one factor.

Let $8\mid E\le X^\kappa$ and draw $Q_1,\ldots,Q_k$ independently
uniform modulo $[E,R]$, then condition on $\prod_iQ_i\equiv b_0\bmod R$.
Denote the resulting expectation by $\mathbb E_*$.
For a test $\Psi$ of the residues modulo $E$ of modulus at most
one, the integer tuple sum in this region with the congruence is
$$
      \frac{\mathcal V}{R}\left(\frac{\varphi(R)}R\right)^{k-1}
                        \mathbb E_*\Psi
            +O_\theta\left((N/A)X^{-c_\theta}\right) .          \tag{11}
$$
Here $c_\theta>0$ and $\kappa>0$ are sufficiently small depending
on $\theta$.

First prescribe one residue per factor. Split $R=R_1 R_0$ with
$R_1\mid E$ and $(E,R_0)=1$, possible since $v_2(R)\le3$ and
the odd part is squarefree. Check compatibility modulo $R_1$.
The asserted main term in a compatible class is
$\mathcal V(E^k R_0)^{-1}(\varphi(R_0)/R_0)^{k-1}$, directly by
CRT. We prove a power saving independent of sufficiently small
$\kappa$, then reduce $\kappa$ to sum over $E^k$ tuples.

If some $D_i\ge X^{.211}$, sum over that factor last. The others
must be units modulo $R_0$. Replace the last sum over one class
modulo $ER_0$ by the integral with density $1/(ER_0)$. The error
is $O_k(Z/D_i)\ll (N/A)X^{-.01}$ since $Z/(N/A)\ll X^{.2}$.
To replace the remaining sums use $z=\prod_i q_i$ in the integral.
At fixed $z$ the weight in each other variable is its reciprocal
times an interval indicator when all others are held fixed.
A sum on the specified class modulo $E$ restricted to units
modulo $R_0$ has density $\varphi(R_0)/(E R_0)$ with interval
error $O(2^{\omega(R_0)})$. Partial summation gives error
$O_k(X^{o(1)}/D_j)$ for each reciprocal weight. The other
reciprocal sums and integrals are bounded, and the outer factor
is $L_0/(ER_0)\le N/A$. This gives the main term with a power
saving.

Otherwise reserve a variable of scale $U=D_i$. The other scales
have product greater than $X^{.639}$. Greedily accumulate them
until the product reaches $X^{.209}$, giving one group of scale
$B_1$ between $X^{.209}$ and $X^{.420}$ and a second group of
scale $B_2>X^{.219}$. Smooth the product indicator in the log
coordinate by a smooth compactly supported probability kernel
of width $X^{-.001}L_0/Z$, obtaining $w(z)$. The affected
boundary has volume $O_k(L_0X^{-.001})$ and the integer count
there with the product congruence is at most
$X^{o(1)}(L_0 X^{-.001}/R+1)$ by counting products first and
using the fixed-order divisor bound. Its Mellin transform
$\widehat w(v)=\int w(y)y^{-iv}dy/y$ satisfies, for fixed $d$,
$$
 |\widehat w(v)|\ll_d(L_0/Z)(1+|v|X^{-.001}L_0/Z)^{-d}.
$$
Thus truncation at $T=X^{.061}$ has negligible cost by taking
$d$ large.

For each group put $P_j(\chi,v)=\sum_{n\asymp_k B_j}c_n\chi(n)n^{iv}$,
where $c_n$ counts the allowed factorizations in that group,
including the individual classes modulo $E$. Then
$|c_n|\le X^{o(1)}$ and
$$
 \sum_{\chi\bmod R_0}\int_{-T}^T|P_j(\chi,v)|^2\,dv
 \ll_k (R_0 T+B_j\ln(2B_j))\sum_n|c_n|^2
 \le B_j^2X^{o(1)}.
$$
Indeed orthogonality leaves only pairs in one class. A difference
of $aR_0\ne0$ costs $O_k(B_j/(|a|R_0))$ in the integral.
Use $2|c_n c_l|\le|c_n|^2+|c_l|^2$ and sum harmonically.
Here $R_0 T\le X^{.206}$.

Apply character orthogonality for the product class modulo $R_0$
and Mellin inversion for $w$. In this representation replace the
reserved sum by the main term in (10). The error is bounded by
Cauchy and the last two estimates by
$$
 O_\theta\left(\frac{L_0}{Z\varphi(R_0)}
                     B_1 B_2 U X^{-c_0+o(1)}\right)
              \ll_\theta (N/A)X^{-c_0+o(1)}E.
$$
The principal term, after inversion, is precisely the integral
in the reserved variable with density $1/(E R_0)$ on tuples
whose other factors are units modulo $R_0$. Pass to integrals
in the other variables as in the long-factor case and remove
the smoothing. This proves (11) after the indicated reduction
of $\kappa$.

## 8. A positive upper sieve and the common records

We explain precisely which tests can be transferred by (11).
Fix $J_*=\max\mathcal J$. Use a bounded test of modulus at most
one of the dyadic residues $q_i\bmod2^{J_*}$, the row modulo
$2^{J_*}$ and any fixed union of the records of §2. The records
may use starts $t_0-j$ for different $j$. In the model the row
is read by the formula in §7. To determine it modulo a prime
power $p^d$ one needs only the product modulo $p^{d+v_p(R)}$
at $p$ because $R/p^{v_p(R)}$ is a unit there. All these
model expectations for different moduli are consistent by CRT.
For discussing the full record one may draw the coordinates at
all its primes, using (11) only on short expansions.

At a prime dividing $A$ the row modulo that prime is fixed.
Remove such deterministic coordinates from the expansion.
Elsewhere, at odd primes dividing $R$ the next product digit
given its unit class is uniform. At odd primes outside $R$ a
product of $k$ independent uniform residues has each point
mass at most $k/p$ modulo $p$. Consequently after discarding
fixed coordinates the prime hits have independent counts in the
model with mean total $O_\theta(B^2)$. The truncation (5) again
gives second moment $\exp(-\Omega_\theta(B^3))$ for the error
majorant. Every term retained in the expansion, even with
the extra prime powers just specified, needs only a modulus
$X^{o(1)}$ in (11). In particular the odd primes contribute
at most $Y^{2(H_0+1)}$, and the row at two uses at most
$J_*+3$ binary digits.

To pay for dropping primality choose $D_*=X^\tau$ with
$0<\tau<\theta$ sufficiently small depending only on $\theta$.
Define
$$
 G_*=\sum_{d\le D_*,\ (d,2R)=1}\frac{\mu^2(d)}{\varphi(d)}
                   \gg_\theta m\frac{\varphi(R)}R.
$$
Indeed consider first the Euler product on primes through
$D_*^{1/4}$ coprime to $2R$. Its mass is at least a constant
times $\ln(D_*)\varphi(R)/R$ by Mertens. Its mean $\ln d$
under normalized weights is at most
$\sum_{p\le D_*^{1/4}}(\ln p)/p=\tfrac14\ln D_*+O(1)$,
so truncation keeps a fixed fraction. Put
$$
 \lambda_d=\frac{\mu(d)d}{\varphi(d)G_*}
       \sum_{\substack{l\le D_*/d\\(l,2Rd)=1}}
                         \frac{\mu^2(l)}{\varphi(l)},\qquad
 S(q)=\left(\sum_{d\mid q}\lambda_d\right)^2 ,
$$
with $\lambda_d$ supported on $d\le D_*$ coprime to $2R$.
Then $\lambda_1=1$, $|\lambda_d|\le1$ by including all divisors
of $d$ in the defining sum for $G_*$ paired with each such $l$.
In particular $S(q)=1$ at every prime $q\ge X^\theta$.

The model weights $S(Q_i)$ are independent across $i$ and
independent of all dyadic data. Their mean is $G_*^{-1}$ since
$$
 \sum_{d,e}\frac{\lambda_d\lambda_e}{[d,e]}
     =\sum_r\varphi(r)\left(\sum_{d:\,r\mid d}\frac{\lambda_d}d\right)^2,
 \qquad
 \sum_{d:\,r\mid d}\frac{\lambda_d}d
       =\frac{\mu(r)}{\varphi(r)G_*}
$$
on the support $r\le D_*,(r,2R)=1$, and zero off it. The last
identity follows by grouping the two indices $d,l$ by their
squarefree product and using Möbius inversion. The second
moment of $\prod_i S(Q_i)$ is $m^{O_\theta(1)}$ or smaller
by expanding four divisor sums per factor and bounding each
Euler product by $\prod_{p\le D_*}(1+15/p)$.

We may therefore apply (11) to the test multiplied by
$\prod_iS(q_i)$. Expand the sieve weights along with the
truncated test and separately with its nonnegative error
majorant. The extra modulus and sum of absolute coefficients
are bounded by $X^{2k\tau}$. Choose $\tau$ so small that these
fit both the allowed modulus and the saving in (11) for
$2\le k\le2/\theta$. In the model, Cauchy bounds the weighted
truncation error by $o_\theta(m^{-C})$ for every fixed $C$.
The positive majorant gives the same control on the integer
side with the additional power-saving transfer error.
Thus (11) holds for the weighted test with main expectation
including the weights and total error
$O_{\theta,C}((N/A)m^{-C})$ for any fixed $C$.

For each $A$ at most $O_\theta(m^{k-1})$ dyadic boxes occur,
since all but one scale determine the last within a bounded
factor. Also
$$
 \sum_{A\le X^{.005},\ (A,R)=1}\frac1A\ll m\frac{\varphi(R)}R
$$
by the Euler product, since all prime divisors of $R$ are
below $X^{.005}$. The summed errors are $o(N)$ for $C$ large.
If the absolute main expectation for a test is at most
$K G_*^{-k}$, its summed main term divided by $N$ is at most
$$
 O_\theta\left(
  K m^{k-1}\cdot m\frac{\varphi(R)}R
             \left(\frac{\varphi(R)}R\right)^{k-1}G_*^{-k}
          \right)=O_\theta(K).                                \tag{12}
$$
It will be important to obtain the factor $G_*^{-k}$ without
assuming independence of the sieve weights from the odd-prime
records.

## 9. The fresh binary digit

We now prove (6). Fix $l\ne0$, put $l_0=v_2(|l|)$, and at first
insert the extra restriction $v_2(\varphi(y))<j-l_0-1$.
For a fixed $t_0$ take any $s$ distinct candidate indices
$j\in\mathcal J$ with $t_0-j$ in the scan, where $s$ is a
large fixed integer. For each choose any test $f_j$ of modulus
at most one of its record. Define
$$
 T_j=\mathbf1_{S_y<j}\mathbf1_{v_2(\varphi(y))<j-l_0-1}
                  e(l2^{-j}\varphi(y)) f_j .
$$
We claim uniformly
$$
 \mathbb E_r\left|s^{-1}\sum_j T_j\right|
 \le O\left(\theta+\frac1{\ln(1/\theta)}\right)
        +O_\theta(2^D/\sqrt s+2^{-D})+o(1)                     \tag{13}
$$
for any fixed integer $D\ge3$. The constant multiplying the
first parentheses is absolute.

Discard the exceptional rows of §5. On each remaining row use
(8) and (9). Majorize by summing the single nonnegative test
$|s^{-1}\sum_j T_j|$ over all integer tuples in the boxes,
with $\varphi(y)$ replaced throughout by $P_*$ of (9), imposing
oddness of each factor and multiplying by the sieve weights.
All original prime tuples are counted, with any extra copies
harmless. The test before weighting fits §8, including the
valuation restrictions as functions of $P_*\bmod2^{J_*}$.
Use the transfer proved there.

In the model restrict to odd factors, at cost at most one in
mass. Fix the data at all odd primes, including the sieve weights,
and the dyadic residues of $Q_i$ for $i\ge3$ to precision
$2^{J_*+3}$. Fix also $Q_1Q_2$ to this precision. These data
determine every row record, score and $f_j$, since dyadic row
data use only the product. The variable $Q_1$ remains uniform
odd and $Q_2$ is specified by the product and $Q_1$. Write
$$
 P_*=C_*(Q_1-1)(Q_2-1),\qquad
 C_*=\varphi(gA)\prod_{i\ge3}(Q_i-1),\qquad
 \nu=\min(J_*,v_2(C_*)).
$$
The event $v_2(Q_1-Q_2)>D$ has probability $O(2^{-D})$ even at
fixed product, since an odd square has at most four square roots
modulo $2^{D+1}$. Off this event the law of $P_*\bmod 2^{J_*}$
is bounded by $O(2^D)$ times the uniform law on multiples of
$2^\nu$. Indeed from a value of $P_*$ and the product we learn
$Q_1+Q_2\bmod 2^{J_*-\nu}$. Given one solution with
$v_2(Q_1-Q_2)\le D$, every other first component $x$ satisfies
$$
              (x-Q_1)(x-Q_2)\equiv0\pmod{2^{J_*-\nu}}.
$$
At least one factor has valuation at most $D$. This gives at
most $2^{1+\nu+D}$ possibilities modulo $2^{J_*}$, proving the
density bound also when it is trivial.

Under the uniform law on these multiples, a summand vanishes
if $j-l_0-1\le\nu$. Otherwise its strict valuation restriction
uses only bits **below** the bit of weight $2^{j-l_0-1}$.
The harmonic changes sign on switching this fair bit and uses
no higher bit. Thus the summands, as functions of $P_*$ under
this uniform law, are martingale differences in increasing
order of $j$. Their absolute average has mean at most
$1/\sqrt s$ by orthogonality. The density bound and the bad
square-root event give $O(2^D/\sqrt s+2^{-D})$ uniformly in
all the fixed data. We can now integrate the nonnegative
sieve weights, giving the full factor $G_*^{-k}$. Summing by
(12) proves (13).

For any fixed tolerance choose $\theta$ small, then $D$ large
and then $s$ large so that (13) is below the tolerance. If
there were $s$ exceptional indices at $t_0$ for the mean
conditional modulus with the extra restriction, choose $f_j$
to rotate each conditional expectation to the nonnegative
real axis. This contradicts (13). The number of exceptions
per $t_0$ is therefore bounded independently of the scale.
There are $O(X)$ possible $t_0$ and $\asymp Xd$ tested pairs
$(t,j)$. Since $d\to\infty$, averaging and then letting the
tolerance decrease proves (6) with the extra restriction.
Removing it costs $o(1)$ by (4).

This reasoning uses the first active address of a slot only
when it is the unique one. It leaves open the joint law of
two active terms, and the possible dependence of the original
uncut phase on all those terms.
