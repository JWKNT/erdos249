# A square-root block against polynomial predictions of the future

This is a thin-sample counterpart of the [high dyadic harmonics](paired-dyadic-bits.md).
The statistic uses the **full** actual length-$m$ labels, with the same odd
pair and both signs. On a common progression we can expose the exact
contribution of the first $K$ future offsets modulo one at the tested
frequency. We can then subtract a separate polynomial on every record of
prime valuations, retaining a block of $\gg K$ uniform bits for $K$ up to
a constant times $\sqrt m$. In particular the linear factors of all the
remaining future slots can be used at their true values at full frequency.

The complementary sum of proper divisors in those slots remains open.

## 1. The sample and the bits

Use $A,E,I,t,h,c,\epsilon_c$ of [the two-label statistic](paired-dyadic-bits.md#1-statement).
In particular $c$ runs over eight offsets, $t$ ranges over consecutive
integers and the two identities we need are
$$
 2^m A\equiv-\sum_c\epsilon_c\sum_{j=0}^{m-1}2^j\varphi(t+c-j)
       \pmod{2^m},\qquad
 E=\sum_c\epsilon_c\sum_{j\ge1}2^{-m-j}\varphi(t+c+j).
                                                               \tag{1}
$$
These follow by [affine cancellation](paired-dyadic-bits.md#2-one-site-supplies-the-bits).
Fix any of the eight offsets $c_0$. Put
$$
 B=\ln m,\quad m^{.4}\le K\le .01\sqrt m,\quad
 T=\lfloor K/B^2\rfloor,\quad Y=m/8,\quad Z=X^{1/B^{24}}
$$
with $K$ integral. There is a progression modulo $Q\le 2^{96K^2}$
on which the following hold throughout $I$:
$$
 \begin{aligned}
  2^{m-K}A&\equiv-\epsilon_{c_0}\varphi(t+c_0)/2^K\pmod1,\\
  2^{m-K} E&\equiv
       \sum_c\epsilon_c\sum_{j>K}2^{-K-j}\varphi(t+c+j)\pmod1.
 \end{aligned}                                                 \tag{2}
$$
Use the subset $\mathcal S$ of this progression given by
$$
 t+c_0=a p q r,\qquad
 X^{.315}<p\le X^{.320},\quad X^{.310}<q\le X^{.315},\quad
 X^{.305}<r\le X^{.310},
                                                               \tag{3}
$$
where $p,q,r$ are prime. This factorization is unique, and
$|\mathcal S|\gg X/Q$. Thus one can obtain $X^{1-o(1)}$ starts by
taking $K=o(\sqrt m)$.

Record the following information $\mathcal R$.

* Use the cell of a partition of $I$ into at most $\exp(T)$
  consecutive intervals and the residue of $t$ modulo any fixed
  odd integer at most $X^{.005}$. One can also record $a$.
* Record the valuations at all primes through $Y$ of every
  $t+c+j$, $-m\le j\le 2m$.
* At any $O(T)$ of those arguments record the valuations through
  $\exp(4K)$. At any $O(B)$ of them record the valuations through $Z$.
  These two lists and the constants in their size bounds are fixed before sampling.

**Theorem.** Fix an integer degree bound $d\ge1$. Choose a real polynomial
$P_{\mathcal R}$ of degree at most $d$ separately on each record, with
no restriction on the coefficients. For some $\sigma_d>0$, uniformly
in these choices and in the original gap and step, the law of
$$
 \left\lfloor 2^s\{2^{m-K}A+P_{\mathcal R}(t)\}\right\rfloor,
                  \qquad 1\le s\le \sigma_d K,                 \tag{4}
$$
for uniform $t\in\mathcal S$, has mean conditional total variation
distance $o(1)$ from uniform on the $2^s$ values. Condition on the
whole record and average the distance over records.

Here is a concrete application at the full frequency in (2). For
$K<j\le m$ set
$$
 n=t+c+j,\qquad
 y_j=\begin{cases}\exp(4K)&j\le K+T,\\ Y&j>K+T.\end{cases}
$$
Take all the $8T$ indicated slots among the extra tests. Factor $n=d_n r_n$
with $d_n$ its full part supported on primes through $y_j$. Define
$$
 \begin{aligned}
 H(n)&=\varphi(d_n)(n/d_n-1)+\mathbf1_{r_n=1}\varphi(d_n),\\
 L(n)&=\varphi(d_n)\sum_{f\mid r_n,\ 1<f<r_n}\varphi(f),\\
 \widehat E&=\sum_c\epsilon_c\left(
       \sum_{j=1}^K2^{-m-j}\varphi(t+c+j)
            +\sum_{j=K+1}^m 2^{-m-j} H(t+c+j)\right).
 \end{aligned}                                                 \tag{5}
$$
Then $\varphi(n)=H(n)-L(n)$ by multiplicativity and the divisor identity.
The indicator in $H$ is determined by the record since $r_n=1$ iff
$d_n>X$ here. The first sum in (5) is integral after scaling by $2^{m-K}$.
Thus the theorem applies to $2^{m-K}(A-\widehat E)$, keeping every
linear factor in (5) exactly. Also
$$
 |E-\widehat E|\ll 2^{-K-T}/\ln m.
$$
Indeed $L(n)\le n\sum_{p'\mid r_n}1/p'\ll Xm/(y_j\ln y_j)$,
where $p'$ runs over primes, and the tail beyond $m$ costs $O(2^{-m})$.

If $S$ is rational then $A=E$ exactly eventually by
[the alternating sums identity](paired-alternating.md#1-statement).
Consequently the same conditional uniformity would be required of
$$
             -\sum_c\epsilon_c\sum_{j=K+1}^m2^{-K-j} L(t+c+j).
                                                               \tag{6}
$$
Here we can halve $\sigma_d$ if necessary. The scaled tail is
$O(2^{-K})$, and (4) at $\lfloor\sigma_d K\rfloor$ bits bounds the
mass within this distance of any of the $2^s$ boundaries together
by $o(1)$ when $s\le \sigma_d K/2$ and $\sigma_d<1$.
Only nontrivial proper divisors of composite rough parts occur in (6).
The upper bound for the approximation error above still exceeds the wavelength
$2^{K-m}$, and we do not know how to rule out this uniformity for (6).

## 2. Selecting the progression

The $8(2K)$ shifts $c+j$, $-K<j\le K$, are distinct by disjointness.
Except at $c_0$ with $j=0$, assign one distinct prime $\ell$ to
each shift, with
$$
                   \ell\equiv 1\bmod 2^{2K},\qquad
          2^{6K}/(6K\ln 2)^2<\ell\le 2^{6K}.
$$
The [prime pool bound](harman.md#1-the-prime-input-including-powers-of-two)
with modulus $2^{2K}$ and exponent $3$ gives $\gg 2^{4K}/K$
choices. Exclude divisors of all the nonzero differences with $c_0$,
which costs $O(Km)$ choices by the logarithm of their product.
Impose $\ell\mid t+c+j$ at the assigned slots. The Chinese remainder
theorem gives one progression modulo the product $Q$, and $t+c_0$
is a unit modulo $Q$. Each assigned totient is divisible by $2^{2K}$
and (1) proves (2).

In (3) the cofactor $a\ll X^{.070}$ is smaller than all three primes.
At fixed $p,q,r$ it runs over one unit class modulo $Q$ in an interval
of length $\asymp A_0=X/(pqr)$ with $a\asymp A_0$.
Since $A_0\ge X^{.055}$ and $Q\le X^{.0097}$ eventually, there are
$\asymp A_0/Q$ such integers. The reciprocal prime sum in each band
is bounded below by a positive constant by Mertens' theorem. This
proves the size assertion.

We can discard the $o(|\mathcal S|)$ starts with
$v_2(\varphi(a))>K/8$. Here are details uniform in $p,q,r$. The
power of two in $a$ has bounded mean valuation by counting multiples.
For odd primes $\ell\le\sqrt{4A_0}$ the mean contribution is
$$
 \ll\sum_{\ell\le\sqrt{4A_0},\ \ell>2}\frac{v_2(\ell-1)}\ell
          +m Q/\sqrt{A_0}\ll B^2,
$$
where the first sum is over primes. To see the last bound, count each
level $b$ through $2\log_2 m$ by the reciprocal prime sum $O(B)$ and
higher levels by summing $1/(1+2^b l)$ over positive integers
$l\le 4A_0/2^b$. A larger prime factor is unique. If its valuation
of $\ell-1$ exceeds $K/16$, write $a=u\ell$ and count $\ell$ in one
class modulo $Q2^{\lfloor K/16\rfloor}$ for each $u\le\sqrt{4A_0}$.
The cost is $O(\sqrt{A_0}+ A_0m 2^{-K/16}/Q)$ cases.
Markov's inequality now gives the assertion. Write $\mathcal S'$ for
the retained sample.

## 3. A mixed coefficient that eliminates every polynomial twist

Let $D\le X^{.198}$ be a positive integer with $v_2(D)=O(\ln m)$.
Take $p,q,r$ in the size bands of (3), each in any one residue class
modulo $D$, and in respective dyadic intervals of lower endpoints
$P_1,P_2,P_3$ within those bands, allowing clipped ends. Use arbitrary
weights of modulus at most one separately on each variable.
For a fixed $a$ as in $\mathcal S'$ and $1\le v\le 2^{K/8}$, put
$$
             \gamma=-v\epsilon_{c_0}\varphi(a)/2^K .
$$
For every polynomial $F$ of fixed degree at most $\max(d,1)$ we claim
that the absolute weighted sum of
$$
        e\big(\gamma(p-1)(q-1)(r-1)+F(pqr)\big),
        \qquad e(z)=\exp(2\pi i z),
$$
is
$$
                \ll 2^{-\nu K} P_1P_2P_3/D^3                  \tag{7}
$$
for a constant $0<\nu<1/8$ depending only on $d$. Primality is
allowed in the separate weights.

Parametrize
$p=p_0+D i,\ q=q_0+D j,\ r=r_0+D l$, taking representatives in
$[0,2D)$ with $v_2(q_0-r_0)\le v_2(D)$. Indeed one may add $D$
to one representative if the two standard residues agree modulo
$2^{v_2(D)+1}$. Extend the weights by zero to
$1\le i\le I_1,\ 1\le j\le I_2,\ 1\le l\le I_3$ with
$I_b=\lceil 2P_b/D\rceil$. All three lengths exceed $X^{.106}$
eventually. Let $f(i,j,l)$ be the polynomial phase.

We use the following consequence of the
[mixed coefficient estimate (7)](chen-exterior-twists.md#4-polynomial-twists).
If the absolute weighted mean exceeds $\delta=2^{-\nu K}$, some
common positive integer $w\le \Delta=\delta^{-O_d(1)}$ satisfies
$$
 \|w[ij]f\|\le \Delta/(I_1 I_2),\qquad
 \|w[il]f\|\le \Delta/(I_1 I_3).                               \tag{8}
$$
The brackets denote coefficients of the indicated monomials with
zero powers in the other variable. We include the passage to three
variables. At least $\delta/2$ of the $l$ slices have weighted
two-variable mean of modulus at least $\delta/2$. Apply the linked
estimate in $i,j$ on each. The rectangular version follows in the
same proof by using $I_1$ in the first inversion and interpolation
in $j/I_2$ for the second variable. By pigeonholing the multiplier,
a fixed $w_0\le\Delta$ gives a polynomial
$g(l)=w_0[ij]f(i,j,l)$, taking just the coefficient in $i,j$, with
$\|g(l)\|\le \Delta/(I_1 I_2)$ on at least $I_3/\Delta$ points.

For clarity, a Fejér kernel of order $\lceil 10\Delta\rceil$ is
at least half its order on those points. Its constant coefficient
is one, so some positive harmonic $\le 11\Delta$ of $g$ has absolute
mean $\gg1/\Delta$. By the linked one-variable estimate (6) there
is a multiplier $b\le\delta^{-O_d(1)}$ such that, on subtracting
an integer polynomial from $bg$, its nonconstant coefficients of
degree $u$ are $O(\delta^{-O_d(1)} I_3^{-u})$. Subtract also a
nearest integer from the constant term. This remaining polynomial is
bounded by $\delta^{-O_d(1)}$ on the interval. Pigeonhole a common
nearest integer on the selected points, retaining
$\gg I_3\delta^{O_d(1)}$ of them. After subtracting it, interpolate
at a fixed number of spaced ranks in $l/I_3$, one more than the
degree. The interpolation points have separation
$\gg\delta^{O_d(1)}$, so the value at zero is bounded by
$\delta^{-O_d(1)}/(I_1 I_2)$. This proves the first estimate of
(8) with multiplier $bw_0$. Repeat with $j$ as the slice variable
and take the product of the multipliers, enlarging $\Delta$.
All the required fixed powers of $\delta^{-1}$ are $X^{o(1)}$.

The polynomial $F(pqr)$ contributes zero to
$q_0[ij]f-r_0[il]f$. On its monomial $(pqr)^b$ the two terms
both give $b^2D^2 p_0^{b-1}q_0^b r_0^b$ for $b\ge1$. Thus
$$
       q_0[ij]f-r_0[il]f=D^2\gamma(r_0-q_0).
$$
By (8),
$$
   \|wD^2\gamma(r_0-q_0)\|
      \ll \Delta D^3/(P_1\min(P_2,P_3))\le X^{-.01}
$$
eventually since $3\cdot .198<.315+.305-.01$.
As the denominator divides $2^K$, this requires integrality.
But $v_2(v)+v_2(\varphi(a))\le K/4$ and
$v_2(D^2(r_0-q_0))=O(\ln m)$. Choosing $\nu$ small enough gives
$\log_2 w<K/4$, a contradiction. This proves (7).

## 4. Recording valuations and summing the bounds

First use a fixed base modulus $D_0$ equal to the least common multiple
of $Q$, the prescribed odd modulus and
$$
     \prod_{\ell\le Y}\ell^{u_\ell},\qquad
 u_\ell=\begin{cases}
  \lceil4\ln m/\ln\ell\rceil&\ell\le m/\sqrt B,\\
  1&\ell>m/\sqrt B
 \end{cases}
$$
over primes. Its logarithm is at most
$\ln Q+.005\ln X + m/8+o(m)$ by the prime number theorem, so
$D_0\le X^{.196}$ eventually and $v_2(D_0)=O(\ln m)$.
One residue of $t$ supplies the capped valuations through $Y$.
Use just divisibility for the extra tests at primes above $Y$,
with the outcomes at primes dividing $D_0$ already known.

These data suffice outside $o(|\mathcal S|)$ exceptions. Indeed
it suffices to count exceptions on the whole progression modulo $Q$.
For $\ell\le m/\sqrt B$ each event $\ell^{u_\ell}\mid t+c+j$
has probability $O(m^{-4}+Q/X)$. For primes above $m/\sqrt B$
and through $Z$ not dividing $Q$, the events $\ell^2\mid t+c+j$
have total probability over the $O(m)$ slots at most
$$
 O\left(m\sum_{\ell>m/\sqrt B}\ell^{-2}+mZQ/X\right)=o(1)
$$
by the prime counting bound. At the $O(K)$ primes dividing $Q$
the probability of each square is at most $O(1/\ell+Q/X)$, also
sufficient. Thus it is enough to prove (4) for the capped data.
This applies to arbitrary bounded tests and choices of polynomials
by extending their definitions on the exceptional records.

At the remaining primes group all tests by prime. Split into
$\ell\le\exp(4K)$ and $\ell>\exp(4K)$. A hit specifies one residue
of $t$ modulo $\ell$, which fixes the full list of hits there.
Combine duplicates. Write $b_\ell$ for the number of possible hit
residues and $\lambda_i=\sum_{\ell\text{ in group }i}b_\ell/\ell$.
Mertens' bound gives
$$
   \lambda_1=O(TB)=O(K/B),\qquad \lambda_2=O(B^2).
$$
Expand any function of the records, bounded by one at each $t$,
about the pattern with no hits. Truncate the inclusion-exclusion
expansion at $d_1=\lceil K/\sqrt B\rceil$ and $d_2=\lceil B^3\rceil$
selected primes in the two groups respectively. For a selected set
of $u$ hits its coefficient is an alternating sum over all $2^u$
subsets of those hits, with the fixed data and $t$ unchanged.
As in [the two-group expansion](paired-dyadic-bits.md#4-expanding-the-record),
the pointwise error is at most $E_1+E_2+E_1E_2$ with
$E_i=2^{d_i+1}\binom{n_i}{d_i+1}$ for $n_i$ actual hit primes.
Indeed in one group above the cutoff the total absolute mass on
subsets of size $s\le d_i$ is at most
$\binom{n_i}s\binom{n_i-s}{d_i+1-s}$, including the additional
omitted exact value in the total bound by summing through $d_i+1$.

Every prescription in the expansion or its error uses a product $f$
of selected primes with
$$
                f\le\exp(4K(d_1+1)) Z^{d_2+1}=X^{o(1)}.
$$
Its probability on the whole progression modulo $Q$ is $O(1/f)$
by direct counting. Thus the mean error there is $o(1)$ by
$\prod_i(1+(2\lambda_i)^{d_i+1}/(d_i+1)!)-1=o(1)$.
This holds on $\mathcal S'$ as well, by its positive relative size.
The total of the retained absolute coefficient bounds, weighted by
$1/f$ over all prescriptions, is at most
$\exp(2\lambda_1+2\lambda_2)=2^{o(K)}$.

To prove the conditional total variation assertion, take any test
$U(\mathcal R,z)$ of modulus at most one on the record and the
$2^s$ output cells. Use the expansion just described **once** on
$$
 \frac12\left(
 U\left(\mathcal R,\lfloor 2^s\{2^{m-K}A+P_{\mathcal R}(t)\}\rfloor\right)
      -2^{-s}\sum_{z=0}^{2^s-1}U(\mathcal R,z)\right).            \tag{9}
$$
Consequently the $o(1)$ error above is independent of the number of
cells. Extend choices on inconsistent records arbitrarily.

For a prescription modulo $f$ put $D=D_0 f\le X^{.198}$.
At fixed $a$, split the three primes separately into dyadic intervals
and residues modulo $D$. The residue of $t=apqr-c_0$ is now fixed.
There are at most $D^3/\varphi(Qf)$ triples of residues meeting the
progression and prescription if $(a,Qf)=1$, since the primes are
units modulo $D$, and the class of one of them modulo $Qf$ is
determined by the others. In fact $(a,f)$ may exceed one. We detail
the resulting cost below.

Fix also one interval cell and one subset in the alternating coefficient.
The test and polynomial now use a fixed record. For the $v$th harmonic
of the phase in (9), (2) and multiplicativity give the phase in (7),
with $F(pqr)=vP_{\mathcal R}(apqr-c_0)$. The interval cell indicator
costs $O(m)$ by additive Fourier expansion in $apqr$ on a cyclic
group of order $2^{3m}$, using the geometric sum bound. Only boxes
with $aP_1P_2P_3\asymp X$ need be included. Each resulting linear
phase is absorbed into $F$. By Erdős–Turán through $\lfloor2^{K/8}\rfloor$
and (7), applied relative to uniform measure of the same total mass,
the absolute sum for (9) on this box and residue triple is at most
$$
       O\left(m^2 2^s 2^{-\nu K} P_1P_2P_3/D^3\right).
                                                               \tag{10}
$$
The term for the total mass uses the trivial count
$O(P_1P_2P_3/D^3)$.

For the general residue count, let $g=(a,f)$.
As $(a,Q)=1$ is required, the bound is $D^3/\varphi(Qf/g)$ by
the same argument. Writing $A_1=X/(P_1P_2P_3)$, summing this bound
over $a\asymp A_1$ costs at most
$$
  \frac{O(D^3 A_1)}{\varphi(Qf)}
           \sum_{g\mid f}\frac{\varphi(g)}g
    \ll \frac{D^3 A_1}{Qf}\,2^{d_1+d_2}.
$$
Indeed there are $O(A_1/g)$ multiples of $g$ and $f$ is squarefree,
coprime to $Q$. Also $(Qf)/\varphi(Qf)\ll1$ because the primes of
$Q$ are exponentially large in $K$ and those of $f$ exceed $Y$
with $d_1+d_2=o(m)$. Both $2^{d_1+d_2}$ and the number of interval
cells are $2^{o(K)}$. There are $O(m^3)$ triples of dyadic intervals.
Summing (10) including the subsets and prescriptions with the
$1/f$ estimate above, then normalizing by $|\mathcal S'|\gg X/Q$,
gives
$$
             2^{s-\nu K+o(K)}+o(1).
$$
Take $\sigma_d=\nu/2$. Restoring the discarded points changes the
mean of (9) by $o(1)$. The supremum over $U$ equals the mean
conditional total variation distance, proving (4).
