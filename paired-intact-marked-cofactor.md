# The marked cofactor and the joint law at one address

At every start and each eligible interior address, either
of the two complementary proper-divisor sums is uniform in
angle on the rows marked by a prime. Their angles are also
jointly uniform, even for growing words and with the marking
prime disclosed. This sharpens the profile in
[Prime Selection](paired-intact-prime-selection.md)
to every start. The estimates use the original odd pairing
and in particular apply at frequency one. We still lack
the joint estimate with the product over the other
addresses needed for a gain on the intact sum.

## Statement

Use [Marked Slot §1](paired-intact-marked-slot.md) and
[Fixed Resonance §1](paired-intact-fixed-resonance.md).
Fix one physical start $t$, one column
$\sigma\in\{0,h,G,h+G\}$ and one slot $s$. Put
$$
 \begin{gathered}
 H=2h=4p_*\Pi,\quad \gamma=.1/\ln 2,\quad
 N=\lfloor X^{.8}\rfloor,\quad Q=\lfloor m\sqrt N\rfloor,
 \quad \tau=HN/X=X^{\gamma-.2+o(1)},\\
 y=t+\sigma+s,\quad g=(y,H),\quad n=y+Hr,\quad
 I_{ps}=p\mathbf1_{p\mid n},\quad z=n/p\quad(p\mid n),\\
 \int F\,d\mu=\mathbb E_{p\in\mathcal P',\,N\le r<2N}
                                 I_{ps} F(p,r).
 \end{gathered}
$$
Here $\mathcal P'$ is the testing pool of Fixed Resonance
§5, obtained from $\mathcal P$ in the interval
$(Q,(1+\epsilon_0)Q]$ by polynomially many deletions in $m$,
for small fixed $\epsilon_0>0$. The mass of $\mu$ is $1+o(1)$.
Use $V=A+C$ from [Prime Resonance](paired-intact-prime-resonance.md).
The sum $A(n)$ retains $\varphi(d)$ precisely when every
prime dividing $n/d$ belongs to $\mathcal P$.

**Theorem.** Fix $\eta\in(0,.01)$ and $C_0>0$. Assume
$$
              \eta m\le s\le(.6-\eta)m,\qquad g\le m^{C_0}.
$$
For every prescribed subpower budget $1\le |k|\le X^{o(1)}$
of integer harmonics and $W=1,w,\bar w$, with $w$ the
true omission, uniformly
$$
  \sup_{\theta\in\mathbb R}\mathbb E_{p\in\mathcal P'}
      \left|\mathbb E_r I_{ps} W(t,r)
               e(k 2^{-s}\varphi(z)+\theta r)\right|
                                              =o(1).           \tag{1}
$$
For every fixed tolerance, (1) with the marked measure
restricted to a common selection missing at most that
tolerance has a bound $O(X^{-c})$ for some $c>0$.
This selection is simultaneous for $k,\theta,W$.
We may use $A(n)$ in place of $\varphi(z)$.
Combined with Marked Slot, this proves the joint law
in §7, equation (4).

We first take $\theta=0$ and $W=1$, absorbing the absolute
values using arbitrary prime weights of modulus at most one.
The proof of the power saving on the selection then extends
to arbitrary real twists in §5, hence also to $W=w,\bar w$
since $\|w\|_A=X^{o(1)}$ by [Wiener §2](paired-intact-wiener.md).
Restoring the excluded marks at cost at most the tolerance
proves (1).

## 1. The two factorizations

Take a sufficiently small auxiliary parameter
$0<\kappa<\eta/100$. All losses here can be made arbitrarily
small by the choices of parameters. At fixed $p$ the
cofactor $z$ ranges in one class modulo $H$ on a progression
of length $X^{.4+o(1)}$. We may exclude the following.

* Prime factors in $[X^{.2-4\kappa},X^{.2+4\kappa}]$ or
  $[X^{.4-4\kappa},X^{.4+4\kappa}]$ cost
  $O(\kappa)+o(1)$. For the first interval use Mertens
  and individual progression counts. For the second, use
  the argument of [Matching Harmonics §2](paired-intact-matching-harmonics.md) for the largest
  prime, as detailed below. The probability of a prime
  above $X^{.6-4\kappa}$ is also $O(\kappa)+o(1)$ there.
* We may take $\Omega(z)\le B^2$ and
  $v_2(\varphi(z))\le \lambda m$ for any fixed $\lambda>0$,
  by elementary progression counting or Fixed Resonance §2.
  For $\Omega$ count all powers of primes through $X^{.1}$, allowing
  the $O_{C_0}(B)$ fixed contribution of $g$, and bound the
  remaining number of larger prime factors by a constant.

For the second interval write $z=g d q$ with $q$ the
indicated prime. Then $(d,H/g)=1$, and $q$ lies in one
unit class modulo $H/g$, in an interval of length
$HN/(pgd)$. Thus Brun–Titchmarsh gives count
$\ll (N/p)(H/g)/(\varphi(H/g)\,m d)$.
The harmonic sum over the permitted $d=X^{.2+O(\kappa)}$
is $O(\kappa m\varphi(H/g)/(H/g))$ by inclusion and
exclusion since $2^{\omega(H)}=X^{o(1)}$.
For $d\le X^{4\kappa+o(1)}$ use instead the elementary
zeta upper bound in Matching Harmonics §2.

Choose a small $0<\epsilon<\kappa/100$, then a still
smaller $\xi>0$. Require the full part of $z$ supported
through $X^\epsilon$ to be $\le X^\kappa$, and all primes
above $X^\xi$ simple. This costs $O(\epsilon/\kappa)+o(1)$
by the logarithmic mean and the square count of Marked Slot §2.
Require a prime in $[X^\xi,X^\epsilon]$, costing
$O(1/\ln(\epsilon/\xi))+o(1)$ by the same pair counts.
Use $\lambda=\xi/10000$ in the valuation restriction.

We also impose (9) of Marked Slot §7 for some exponent
$a$ from a fixed finite set in $(0,\epsilon)$ with a
fixed positive lower exponent $\xi_1$, at arbitrarily
small cost as proved there. Choose the first eligible
$a$ in **increasing** order, so this is determined by
the part through $X^a$. Denote this part by $R$.
If necessary decrease $\xi$ after choosing these exponents.

In the **balanced** case $P^+(z)<X^{.4-4\kappa}$, form
$z=u v$ by taking the largest primes in decreasing
order through the first crossing of $X^{.2+\kappa}$ for
$u$. Then
$$
 X^{.2+\kappa}\le u\le X^{.4-3\kappa},\qquad
 X^{.2+2\kappa}\le v\le X^{.4-\kappa+o(1)}.
$$
Indeed either the largest prime already crosses the
threshold or every prime has size below $X^{.2-4\kappa}$.
All primes in $u$ are above $X^\epsilon$, so $v$ keeps
the small-prime conditions including the prime mark
$l\in[X^\xi,X^\epsilon]$ and the part $R$.

In the **giant** case write $v=qR$ with $q=P^+(z)$
above $X^{.4+4\kappa}$ and take $u=z/v$.
Then $u\ge X^{3\kappa}$, and $v$ keeps (9) of Marked Slot.
In both cases $(u,v)=1$, $(v,H)=g$, $(u,H)=1$.

The restrictions defining these factorizations separate
into bounded weights on $u$ and $v$ at subpower total cost.
Here are details to avoid using multiplicativity outside
its support. Conditions on $\Omega$ and on the valuation
of $\varphi$ separate by listing the values on both sides.
In the balanced case $u/P^-(u)<X^{.2+\kappa}\le u$ is
a restriction on $u$, and $P^-(u)>P^+(v)$ separates by
Fourier expansion of this inequality at $O(m)$ cost
(use the interval in $P^-(u)-P^+(v)$ on a cyclic group
of order $>10X$). The other restrictions are individual.

In the giant case fix $a$. Require $P^-(u)>X^a$.
The first eligible gap is detected on $v$, the mark
condition is a union of two separate conditions, and
the product cut at $X^\kappa$ on the part through
$X^\epsilon$ separates by a variable threshold on the
part in $u$ (interval Fourier coefficients bounded by
$O(1/(1+|j|))$ at centered frequency $j$).
The factorizations are unique before these separations.

## 2. A collision criterion

Take dyadic boxes $u\asymp U$, $v\asymp V$, with
$UV=X^{.6+o(1)}$. Partition the $v$ interval into equal
intervals of length $\asymp\omega\tau V$ with $\omega>0$
small fixed, and into residue classes modulo $H$.
Call these cells. We may retain only terms such that
$$
                    y+HN\le p u v<y+2HN
$$
holds for the **entire** real interval of the cell.
This costs $O(\omega)+o(1)$ on the original marked
law by the two boundary strips of width $O(\omega N)$
in $r$ and uniqueness. No phase is frozen here.

In a cell with $v\equiv v_0\bmod H$, for each $u$
the number of $p$ permitted by this condition and
$p u v_0\equiv y\bmod H$ is at most
$$
               O(1+\tau Q g/H)=X^{.2+o(1)} .
$$
After weighting by $p/(2Q)$ and any unit depending on
$p$ this gives a bounded coefficient of this order
depending only on $u$ in the cell.

Write $M_2=2^s/(2^s,k)$ and $k_1=k/(2^s,k)$,
so $(k_1,M_2)=1$. Each separated sum in one cell is
of the form
$$
       \sum_u a_u\sum_{v\text{ in cell}} b_v
                  e(k_1\varphi(u)\varphi(v)/M_2),
   \quad |a_u|\le X^{.2+o(1)},\quad |b_v|\le1.
$$
Use Cauchy over the outer sum, the $X^{o(1)}$
multiplicity bound of Matching Harmonics §3 for
$\varphi(u)$, and extend the squared sum to all
integer labels through $2U$. Then apply Cauchy over
the $O_\omega(H/\tau)$ cells. Thus for a power saving
over the marked normalization $X^{.2} U V=X^{.8+o(1)}$,
it suffices to show that for some $c,c'>0$ there are
at most
$$
                 (\tau/H)V^2 X^{-c'}                         \tag{2}
$$
pairs $v,v'$ in a common cell satisfying the individual
restrictions and
$$
  \left\|\frac{k_1(\varphi(v)-\varphi(v'))}{M_2}\right\|
                                                \le X^c/U.    \tag{3}
$$
All other pairs save a factor $O(X^{-c})$ by the
geometric sum over the integer labels, and the total
number of pairs is $O_\omega((\tau/H)V^2)$ since
$V\tau/H\gg X^\kappa$. The product phase above
is an exact extension from the coprime support before
the separation.

## 3. Balanced factors

First suppose $s/m\le .2+\kappa/2$. For $c<\kappa/10$
the condition (3) forces exact equality of $\varphi(v)$
and $\varphi(v')$ modulo $M_2$. Since their valuations
are $\le\lambda m$ and $s\ge\eta m$, their odd parts
are equal modulo $2^{\lfloor\lambda m\rfloor}$. Apply
(8) of Marked Slot §6 at size $V$ using the mark $l$
in $v$. Its proof needs only $v=l w$ with $l$ simple
and $X^\xi\le l\le X^{.01}$, $\nu_2(\varphi(v))\le\lambda m$
and $w\ge X^{.2+\kappa}$ for the hybrid mean square.
Here $v$ may have $(v,H)=g>1$. Use the following
minor adjustment in that proof.

Write $v=g l w_0$, so that $(w_0,H/g)=1$.
The character test is on $l w_0\bmod H/g$ and the
odd totient test is on
$(l-1)\varphi(gw_0)$ after division by powers of two.
Thus in its character sums $V_{\chi,\psi}$ replace
$\varphi(w_0)$ by $\varphi(gw_0)$, still an arbitrary
bounded coefficient at each $w_0$. The modulus in
the mixed character estimate (6) of Marked Slot becomes $H/g$,
a divisor of $H$ with the same proof. The length of
$w_0$ still exceeds $X^{.2+\kappa}$ and $g=X^{o(1)}$.
This gives (2).

When $.2+\kappa/2<s/m\le.4-\kappa/2$, for each
$v'$ ignore all cell restrictions and use the
totient multiplicity bound on $v$. The number of
possibilities for $v$ in (3) is then at most
$$
    X^{o(1)}(1+V/M_2)(1+M_2 X^c/U)
                             \ll (V\tau/H) X^{-\kappa/4}
$$
for $c$ sufficiently small, by the factor size bounds.
This proves (2).

When $s/m>.4-\kappa/2$ we have $M_2\gg VX^{\kappa/3}$,
so (3) means
$$
           |\varphi(v)-\varphi(v')|/V
                      \ll M_2 X^c/(UV)\ll X^{-\eta/2}
$$
for small $c$. Within a cell with left endpoint $V_i$,
and at fixed gap exponent $a$, the gap gives
$$
            \varphi(v)=V_i \varphi(R)/R+O_a(VX^{-a})
$$
since $\tau\ll X^{-a}$ and the remaining factors in $v$
exceed $X^a$. Two distinct values of $\varphi(R)/R$
are separated by at least $X^{-2a/1000}$, so they must
be equal. This forces one common prime $>X^{\xi_1}$
in the two $v$ values, namely the largest prime of their
respective small parts. It is determined by $v'$ since
it is the largest prime of the reduced denominator of
$\varphi(R)/R$. Counting multiples on the progression
through the cell proves (2).

## 4. Giant factors

Here $v=qR$ with $q>X^{.4+4\kappa}$ prime and
$R\le X^{a/1000}$. First fix $R$ and $v'$.
Within the cell we can count all integers $q$ in an
interval and one class modulo $H/(R,H)$. There are
$O(L)$ terms with
$$
           L=\tau V (R,H)/(RH)\gg X^{.2+3\kappa}.
$$
Use $(q-1)\varphi(R)$ in (3). If
$s/m\le.2+2\kappa$, the reduced period $Q_1$ of the
linear phase in the progression index satisfies
$X^{\eta/2}\le Q_1\le X^{.2+2\kappa+o(1)}$ by the
valuation restriction. Thus the count is
$$
            O((1+L/Q_1)(1+Q_1X^c/U))\ll LX^{-c_1}
$$
for some $c_1>0$. Summing in $R$ costs only a factor
$X^{o(1)}$ relative to $\tau V/H$ since $(R,H)=g$
on this support.

Write $\gamma=.1/\ln2$. For
$.2+2\kappa<s/m\le.4+\gamma-\kappa$,
the linear increment in absolute value is
$$
       \alpha_1=|k_1|H\varphi(R)/((R,H) M_2)
                                      =R X^{\gamma+o(1)}/M_2
$$
by Mertens. Count on monotone intervals instead, giving
$O((1+L\alpha_1)(1+X^c/(U\alpha_1)))$.
This saves a fixed power relative to $L$ since
$\alpha_1\ll X^{-.05}$ and

$$
         L U\alpha_1=X^{.4+\gamma+o(1)}/M_2
                                      \ge X^{\kappa+o(1)} .
$$
Again sum over $R$.

Finally for $s/m>.4+\gamma-\kappa$ use again
$V_i$ for the left endpoints of the cells of width
$\asymp\omega\tau V$. Put $B_0=|k_1|V/M_2$.
Now $\varphi(v)=V_i\varphi(R)/R+O(\tau V)$ since
$q$ is larger than $X^{.4}$. Hence any ratio pair with
difference $\delta\ne0$ contributing to (3) must satisfy
$$
         \|B_0\delta V_i/V\|\ll X^c/U+\tau B_0.
$$
The right side is $\ll X^{-\kappa}$ for small $c$:
we have $U\gg X^{3\kappa}$ and
$\tau B_0\ll X^{\kappa+o(1)}/U$.
Divided by $B_0$ the same side is
$\ll X^{-\eta/2}+\tau$, since $s\le(.6-\eta)m$.

There are $O(X^{2a/1000})$ possible ordered pairs of
$R$ values, with $|\delta|\ge X^{-2a/1000}$ for unequal
ratios. Since $V_i/V$ is on an evenly spaced mesh of
spacing $\asymp\omega\tau$, the fraction of intervals
where the inequality is possible for any fixed such pair
is at most
$$
  O_\omega\!\left(
       (1+B_0|\delta|)
       \left(\tau+\frac{X^c/U+\tau B_0}{B_0|\delta|}\right)
          \right)\ll X^{-\kappa/2}.
$$
The union still costs a power-small fraction, which
can be estimated trivially for (2). On the remaining
intervals there is only the equal-ratio case, handled
as at the end of §3. This proves (2) in all cases,
hence the power bound for the untwisted sums.

## 5. Arbitrary real row twist

For a contradiction take a sequence with normalized sum
of size $X^{-o(1)}$, inserting arbitrary weights depending
on $p$. Use the selection of §§1–2 and one case, one gap
exponent $a$ and dyadic lengths $U,V$ giving such a sum.
First apply Cauchy in $p$ on the original cells of $v$
in §2, while $u$ is fixed. Since $p$ is then in a
progression modulo $H/g$, and the only phase involving
both $p$ and $v$ is $e(\theta p u v/H)$, this gives
$$
              \|(\theta u/g)(v-v')\|\le X^{-.2+o(1)}
$$
on at least $X^{-o(1)}$ of the pairs in the progression
interval of a cell, for at least $U X^{-o(1)}$ choices
of $u$ (with some cell allowed for each $u$).
Indeed $p$ has $O(X^{.2+o(1)})$ indices, and the trivial
bound using all index counts has order $X^{o(1)}$ after
normalization. Use geometric sums as in Marked Slot §3.

As $v-v'$ is a multiple of $H$, its quotient takes
$\gg(\tau V/H)X^{-o(1)}$ possible values for each such $u$.
The inverse estimate of Marked Slot §3 therefore gives
$$
        \|l (\theta H/g)u\|\le X^{o(1)}/V,\qquad
                             1\le l\le X^{o(1)} .
$$
Fix $l$ by pigeonhole and apply the same estimate in
$u$ to conclude
$$
       \theta=b/(H d)+\beta,\qquad
       d\le X^{o(1)},\quad |\beta|\le X^{-.6+o(1)}/H
$$
for integers $b,d$ with $d>0$.

Now on each fixed cell write $w'=pu$. The joint phase is
$e(\theta w'v/H)$. Since $w'$ is fixed modulo $H/g$
by the cell and $v$ is fixed modulo $H$, the rational
part separates at subpower total cost. Indeed for base
values $w'_0,v_0$ in the given progressions the mixed term
is
$$
            \frac{b}{dg}\,
            \frac{w'-w'_0}{H/g}\frac{v-v_0}H .
$$
Partition by those two residues modulo $dg=X^{o(1)}$.
All $w'$ lie in an interval of length $O(\tau X/V)$
and all $v$ in an interval of length $O(\tau V)$.
The real mixed term is therefore bounded by
$$
         O(|\beta|\tau^2 X/H)\le X^{o(1)}
$$
using exactly $\tau=HN/X$ and $N\asymp X^{.8}$.

This real part separates at subpower total cost as
well. On an integer interval of length $M\asymp\tau V$
covering the cell, expand the mixed exponential in
$v$ using the $M$-point Fourier grid for each $w'$.
Its linear frequency times $M$ is bounded by $X^{o(1)}$
uniformly, so its Fourier coefficients have sum of
suprema over $w'$ bounded by $X^{o(1)}$. Indeed centered
indices beyond twice that bound cost $O(1/|j|)$ each
by the geometric estimate, and the others cost at most
one each. Thus all twist effects are absorbed in
separated weights in §2 with a subpower loss once
summing in $p$. The power saving there gives a
contradiction.

The estimates are uniform for $1\le |k|\le X^{o(1)}$ since
$M_2=2^s X^{o(1)}$ and $|k_1|=X^{o(1)}$, preserving all
power margins in §§3–4. The gap around $X^{.4}$ excludes
every pool prime in $z$. Thus on the selection $A(n)=\varphi(z)$
identically. This completes the proof of (1).

## 6. Consequences at every start

By Fixed Resonance §1, $\sum_{s\le J}\ln(y,H)\ll mB$ with
$J=\lfloor .6m\rfloor$ at every $t,\sigma$. The excluded
slots cost $O(\eta+1/C_0)+o(1)$ in proportion. Thus
Prime Selection (1) now holds in mean over $p$ alone at
each $t$. Indeed by the triangle inequality the mean over
$p$ of the supremum is $o(1)$ after taking $\eta$ arbitrarily
small and $C_0$ arbitrarily large, and the supremum is
bounded.

In Prime Selection the claims for almost all starts
become claims at **each prescribed start**, assuming
$V_0(t)$ sufficiently small wherever a variance
condition was used. In the random selection assertions,
the probability estimate holds separately at each
start. Indeed (1) gives the self-hit estimate needed
there. Every use of joint moment estimates for the
hit counts in that proof can be replaced by Fixed
Resonance §5 at this start. In particular the second
factorial moment is $O(\epsilon_0^2)+o(1)$, the total
weighted square-prime cost is $o(1)$ and deleted
primes have probability $o(1)$ on the full label
set. All projection and thinning estimates apply
without change. No control on $V_0(t)$ itself follows.

## 7. A joint law for the two actual parts

Take integers $K=X^{o(1)}$, $K\ge1$. For $U=A,C,V$ write
$$
         J_U=\lfloor K\{2^{-s}U(n)\}\rfloor.
$$
Use any record $D=D(r)$ in $X^{o(1)}$ states with every
state indicator of grid Wiener norm $X^{o(1)}$, and any
$|W(r)|\le1$ with the same norm budget. As before each
subpower budget can be prescribed. Then uniformly for
every bounded table $|F|\le1$,
$$
 \int W(r)\left[
       F(p,D,J_A,J_C,J_V)-\mathbb E_{a,b}
       F(p,D,\lfloor Ka\rfloor,\lfloor Kb\rfloor,
                         \lfloor K\{a+b\}\rfloor)
                                  \right]d\mu=o(1),            \tag{4}
$$
where $a,b$ are independent uniform reals in $[0,1)$.
In particular under the normalized law the conditional
distribution of any two words given $(p,D)$ has total
variation $o(1)$ from independent uniform words, on
average over the conditioning data. One may take
$D=r\bmod d$ for any fixed or varying $d=X^{o(1)}$,
by expanding a residue indicator in real additive
characters of grid norm $O(\ln N)$. One may also take
$W=w$ or $\bar w$.


First omit $J_V$. Replace $J_C$ by a uniform word while
retaining $J_A$. Work on the power-saving selection of
Marked Slot §1 at arbitrary fixed tolerance. In the
table use $\lfloor K\{2^{-s}\varphi(z)\}\rfloor$ in place
of $J_A$, which costs $o(1)$ in marked mass by Fixed
Resonance §5, also for the table averaged in its $C$
entry. For every nonzero subpower harmonic of the $C$
phase, we may then include coefficients given by any
bounded function of $p,D$ and this replacement for $J_A$.
Indeed expand in the record states and $A$ words at
subpower cost, using the $A$-word indicators as $b_z$,
the remaining table entries as weights on $p$ and grid
Fourier expansion for $W$ times the record indicators.
All nonzero harmonics therefore have power saving.

To justify the passage to cells, convolve the table as a
function of the $C$ angle with the Fejér kernel of order
$(mK)^3$. Away from the $1/(mK)$ neighborhoods of the
endpoints this costs $O((mK)^{-2})$ by the kernel tail.
The union of the neighborhoods has restricted mass
$O(1/m)+o(1)$ by majorizing with twice the Fejér
convolution of its double-width version and using the
same power bounds. Thus the integrated table may be
replaced by its zeroth coefficient up to $o(1)$ on this
selection. Restore the excluded mass at cost twice the
tolerance since both tables have modulus at most one.

Now average the remaining $A$ entry in the same way,
using the selection from §§1–2 and §5. No arbitrary
$b_z$ is needed in this step. Again restore the removed
mass and let both tolerances tend to zero. There is no
intersection of power-saving selections in the proof.


Finally use the result for $J_A,J_C$ with $mK$ cells.
The two lower endpoints determine $J_V$ by addition
except when their sum is within $2/(mK)$ of the
$K$-grid. This costs $O(1/m)$ in the model, hence
$O(1/m)+o(1)$ on the actual marks by the result for
pairs with $W=1$. This proves (4).

## 8. Positive word rates at fixed tolerance

Fix a tolerance $\delta>0$. The bound $o(1)$ in (4)
can be replaced by $\delta$ for all sufficiently large
$X$ even with all subpower budgets there replaced by
$X^{c_\delta}$ for some fixed $c_\delta>0$. For if
no such exponent exists, choose a failure with exponent
$1/j$ at arbitrarily large $X_j$, taking $X_j$ strictly
increasing. These budgets along the sequence are
subpower, contradicting (4). In particular this permits
binary words of a sufficiently small fixed positive
fraction of $m$, with the fraction depending on the
tolerance.
