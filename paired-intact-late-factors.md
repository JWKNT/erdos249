# Two long factors at a late slot on every physical progression

Use [Slot Rank §§1–2](paired-intact-slot-rank.md#1-a-slot-and-the-complementary-list).
Choose any physical start in the original odd pairing and one of
the four remote columns. More generally take any $N=\lfloor X^{.8}\rfloor$
consecutive rows with
$$
 z=z_*+d_0r=gW,\quad X\le z\le5X,\quad g=(z_*,d_0),\quad
 H=d_0/g,\quad W=x+Hr,\quad x=z_*/g .
$$
Here $d_0=X^{\kappa+o(1)}$, $\kappa=.1/\ln2=.1442695\ldots$,
$\tau=d_0 N/X=X^{-.2+\kappa+o(1)}$, $(x,H)=1$, $\Pi\mid d_0$
and all prime factors of $d_0$ are at most $2m^3$, where
$m=\lfloor\log_2 X\rfloor+1$. In the notation there,
$$
 V(z)=zF_P(z)-\chi(z)-\varphi(z),\qquad
 F_P(z)=F_P(g),\qquad \chi(z)=\chi(g),\qquad C=gF_P(g).
$$

## 1. Statement

Write $p=P^+(W)$ for the largest prime factor and $c=W/p$.
For $0\le\eta\le .001$ put
$$
          \mathcal B_\eta=\{p,c\ge X^{.2+\eta}/g\}.
$$
We may further intersect this event with any two interval
conditions on $p$ and $c$, respectively.

**Theorem.** For each fixed $0<\eta\le .001$ there is a constant
$c_\eta>0$ such that with $J=\lfloor c_\eta\sqrt m\rfloor$,
$$
 \boxed{\displaystyle
  \sup_{\substack{.887m\le j\le .941m\\1\le|l|\le X^{.0001}}}
  \left|\frac1N\sum_{r\in I}
      \mathbf1_{\mathcal B_\eta}G(r)e(lV(z)/2^j)\right|=o(1).
 }                                                             \tag{1}
$$
The integers $j,l$, physical progression, row subinterval $I$
and multiplier $G$ are arbitrary in the stated ranges.
Here $e(t)=\exp(2\pi i t)$, and $G$ is any function of modulus
at most one of the full Slot Rank record. This gives
$r\bmod 2^{J+1}$ and the valuations of up to $100J$ prescribed
integer affine forms of $r$ at each prime $q\le2^J$, capped at
$1+\lfloor\log_q 2^J\rfloor$.

At $\eta=0$ the same conclusion holds with $J=o(\sqrt m)$,
or more generally with the following record. Give $r\bmod D_0$
and the full valuations at each prime $q\le Y_0$ of up to
$h_q$ prescribed integer affine forms, with $v_q(0)=\infty$,
where
$$
 \ln(2D_0)+\ln(2Y_0)+\sum_{q\le Y_0}h_q\,\frac{\ln q}q=o(m).     \tag{2}
$$
All forms are specified before seeing $r$.

The proof handles one entire input. The ranges of smaller largest
prime or smaller cofactor, and cancellation for the intact sum of
slots, are separate issues.

## 2. Prime progression and the record

Fix $0<\eta\le .001$, put $\rho=\eta/100$ and take
$0<\epsilon<\eta/1000$, eventually going to zero. Require that
$W$ has no repeated prime factor above $X^{\epsilon^2}$, has a
prime divisor in $[X^{\epsilon^2},X^{\epsilon/3}]$, and has part
supported through $X^\epsilon$ at most $X^{\eta/4}$. The respective
discarded row masses are
$$
    o(1),\qquad O(1/\ln(1/\epsilon))+o_\epsilon(1),\qquad
                     O(\epsilon/\eta)+o(1).
$$
Indeed each divisibility by $a$ coprime to $H$ costs
$1/a+O(1/N)$ on the initial progression. Use reciprocal
squares with rounding $O(\sqrt X/N)$ for the first. For the
second, the count has mean $\ln(1/(3\epsilon))+o(1)$ and variance
at most the mean plus $o(1)$, by reciprocal prime summation
and pair rounding $O(X^{2\epsilon}/N)$. For the last use the
expected logarithm of the small part as in
[Slot Rank §4](paired-intact-slot-rank.md#4-separated-factorizations-in-the-remaining-range).
Since $p\ge X^{.2+\eta}/g>X^{.055}$, this selection on the
branch amounts to $p>P^+(c)$ and the three restrictions on $c$.

Write $Q=2^j$ and take dyadic $c\asymp A$, so
$p\asymp Y=X/(gA)$. Put
$$
        L=\tau A/H,\qquad T=\tau Y/H,\qquad L,T\gg X^\eta .
$$
Group $c$ by its unit residue modulo $H$ and an interval
of width $\tau$ in $\ln c$. There are $O(H/\tau)$ such cells,
each with $O(L)$ integers. In one cell $p$ belongs to one unit
class modulo $H$ and an interval of length $O(\tau Y)$,
because the whole physical interval has relative length
$O(\tau)$. For each $c$, the exact conditions on $p$ within this
class and interval, apart from primality, are interval conditions.
When defining possible cofactors require $P^+(c)\ll Y$, as
is necessary. The exact phase uses
$$
          V(gW)=(Cc-\varphi(gc))p+\varphi(gc)-\chi(g).
$$

Apply Cauchy in $p$ and enlarge the resulting nonnegative square
to all integers of the given class in that interval. For a pair
$c,c'$ in the cell, write $p=p_0+Hv$. Both row arguments
$(cp-x)/H,(c'p-x)/H$ are integer affine forms of $v$.
The inner sum is over an interval of length $O(T)$ with
step frequency $f(c)-f(c')$, where
$$
                f(c)=lH(Cc-\varphi(gc))/Q .
$$
The multiplier is a bounded table on the two resulting records.

Use [Slot Rank §6](paired-intact-slot-rank.md#6-truncating-the-record-at-odd-primes)
in the parameter $v$. It gives an additive Fourier polynomial
with sum of absolute coefficients at most $X^\rho$ and
denominators at most $X^\rho$, with total absolute error on
the interval
$$
                       \ll T e^{-\Omega(J)}+X^\rho.              \tag{3}
$$
Indeed the substitution gives at most $200J$ forms and
$v\bmod 2^{J+1}$ supplies both dyadic records. Doubling the
number of forms changes only the absolute constants in the
truncation there. The positive error majorant, independent
of the dyadic class, has mean $e^{-\Omega(J)}$ in independent
uniform odd prime coordinates. Its rounding cost on any interval
and the coefficient cost including the dyadic split are at
most $\exp(O(J^2))$. Choose $c_\eta$ sufficiently small for
both to be at most $X^\rho$. In particular it does not depend
on $\epsilon$.

Call a pair exceptional if for some positive integer
$d\le X^{2\rho}$ one has
$$
                 \|d(f(c)-f(c'))\|\le\Delta,
                  \qquad \Delta=X^{4\rho}/T.                   \tag{4}
$$
Here $\|t\|$ is distance to the nearest integer.
Outside (4) adding any frequency of denominator $\le X^{2\rho}$
leaves distance at least $X^{2\rho}/T$ to the nearest integer.
Thus the geometric sum with the polynomial, including the error
(3), costs $O(T(X^{-\rho}+e^{-\Omega(J)}))$.
On (4) use the original bounded table and the bound $O(T)$.

For each nonempty cell $E$ let $M_E$ be the largest number of
selected $c$ for which
$$
            \|d(f(c)-\xi_E)\|\le\Delta
                        \quad\text{for some }1\le d\le X^{2\rho} \tag{5}
$$
over all centers $\xi_E=f(c')$ of selected $c'$ in the cell.
Fixing $c'$ shows that the squared contribution of the cell
is at most
$$
    O\big(T^2(L^2(X^{-\rho}+e^{-\Omega(J)})+L M_E)\big).
$$
It suffices to prove for some $\sigma=\sigma(\epsilon,\eta)>0$
$$
                    \sum_E M_E\ll_{\epsilon,\eta} A X^{-\sigma}.
                                                                  \tag{6}
$$
Indeed $(H/\tau)LT=N$, so Cauchy over the cells and summation
over $O(m)$ dyadic ranges give $o(N)$.

We will also use the proof on selected rows with the table
replaced entirely by $e(\alpha r)$, $\operatorname{den}(\alpha)
\le X^\rho$. The two-row multiplier then supplies just one
frequency of denominator at most $X^\rho$. There is no error
(3) and the saving on the selection is a fixed power of $X$.

## 3. Short real intervals for totient ratios

Write $R_g(a)=\varphi(ga)/(ga)$. In any unit residue class
modulo $H$ and log interval of width $\lambda\le\tau$ at
$a\asymp U$, put $L_0=\lambda U/H$. Assume
$U\le5X$ and $L_0\gg X^{\eta/2}$.
Among integers satisfying the prime-in-band and small-part
restrictions in §2, the number with $R_g(a)$ in any prescribed
interval of length at most $X^{-.001}$ is
$$
                    \ll L_0 m X^{-\epsilon^2}.                \tag{7}
$$
Indeed let $T_*=\prod_{q\mid a,\ q\nmid g,\ q\le X^\epsilon}q$,
so $T_*\le X^{\eta/4}$ and
$$
    R_g(a)=\frac{\varphi(g)}g\,\frac{\varphi(T_*)}{T_*}
                 +O(mX^{-\epsilon}).
$$
Write $T_*=b q_0$ using one prime in the required band, which
cannot divide $g$. For fixed $b$ at most one such $q_0$ is
possible. Different choices separate the main terms by
$\gg X^{-2\epsilon/3}/m^2$, by Mertens, exceeding the combined
errors and interval length. Since $(T_*,H)=1$, divisibility
by $bq_0$ costs $O(1+L_0/(bq_0))=O(L_0/(bq_0))$ by CRT.
Summing over $b\le X^{\eta/4}$ gives (7).

## 4. Counting the exceptional cofactors

Put
$$
         \Theta=|l|HgA/Q,\qquad \lambda=\tau X^{-.01}.
$$
The bounds $A\ll X^{.8}$ and $.887m\le j\le .941m$ give
$$
   \Theta\ll X^{.058},\qquad \lambda\Theta\ll X^{-.007},
   \qquad
   \frac{\Delta}{\Theta}
       =\frac{X^{4\rho}Q}{|l|\tau X}\ll X^{-.0032}.             \tag{8}
$$
If $\Theta<X^{-3\rho}$, all differences $d(f(c)-f(c'))$
in the dyadic range have absolute value $O(X^{-\rho})$ for
$d\le X^{2\rho}$. For a maximizing center $f(c')$, condition
(5) gives $|f(c)-f(c')|\le\Delta$ without wrapping, so
$|R_g(c)-R_g(c')|\ll\tau+\Delta/\Theta\le X^{-.001}/2$.
This proves (6) by (7) with the original cell width $\tau$.

Now let $\Theta\ge X^{-3\rho}$. Then
$$
 A\gg X^{.887-\kappa-.0001-3\rho+o(1)}\gg X^{.742},
                       \qquad Y\ll X^{.258}.
$$
Fix the centers. Factor each successful $c$ as $ab$ by taking
the primes above $X^\epsilon$ in descending order for $b$ through
the first crossing of $X^{.08}$. This crossing exists by the
small-part restriction. As $P^+(c)\ll Y$,
$$
     X^{.08}\le b\ll X^{.338},\qquad (b,ga)=1 .
$$
Here $b$ is squarefree with at most $2/\epsilon$ prime factors.
The prime in the required band and the small-part restriction
remain at $a$. Take dyadic $b\asymp B_1$, $a\asymp U=A/B_1$,
so $U\gg X^{.404}$.

For each $b$ group $a$ by unit residue modulo $H$ and log
intervals of the **shorter** width $\lambda$. Each such cell
maps under multiplication by $b$ into at most two of the
original cells. Refine by the target cell as well. Cauchy
over $b$ and these refined cells bounds the square of the
successful count in this range by
$$
 O(B_1 H/\lambda)\sum_b
   \#\{a,a'\text{ in one short cell with }ab,a'b
               \text{ successful in one target cell}\}.      \tag{9}
$$
For (7), $\lambda U/H\gg X^{.19}$ is ample. The pairs with
$|\varphi(ga)-\varphi(ga')|\le gU X^{-.002}$ have their two
ratios $R_g$ within $O(\lambda+X^{-.002})\le X^{-.001}/2$.
By (7) they save a power in (9) even allowing all $b$ in
the dyadic range. This saving is taken before any union
over denominators.

Fix any other pair and put
$$
            \omega=|l| H |\varphi(ga)-\varphi(ga')|/Q .
$$
Multiply the two inequalities (5) by the opposite denominators
and subtract. Their product $d_*\le X^{4\rho}$ satisfies
$$
     \|d_*\omega\varphi(b)\|\le\Delta_*,
         \qquad \Delta_*=O\big(X^{4\rho}(\Delta+\lambda\Theta)\big).
$$
Indeed the linear part before multiplying by $d_*$ costs
$O(\lambda\Theta)$ since $|a-a'|\ll\lambda U$.
From (8) we have
$$
 \omega\ll\Theta/B_1\ll X^{-.022},\qquad
 B_1\omega\gg X^{-.002}\Theta,\qquad
 \Delta_*\ll X^{-.9\eta},\qquad
 \frac{\Delta_*}{B_1\omega}\ll X^{-.0011}.
$$
For each fixed $d_*$, counting integer values $1\le y\le2B_1$
with $\|d_*\omega y\|\le\Delta_*$ costs
$$
        O\big((1+B_1 d_*\omega)(1+\Delta_* /(d_*\omega))\big)
                         \ll B_1 X^{-.9\eta}.
$$
There are at most $X^{4\rho}$ choices of $d_*$. Each $y$
has $X^{o_\epsilon(1)}$ possible preimages $b$ with
$\varphi(b)=y$, since each prime of $b$ has predecessor
dividing $y$ and the number of factors is bounded.
There are $O(\lambda U^2/H)$ ordered pairs in short cells
before this saving. Thus (9) saves a power against $A^2$.
Summing over dyadic $B_1$ proves (6).
With §2, and then $\epsilon\downarrow0$ at fixed $\eta$,
this proves (1).

## 5. Reaching the threshold

First fix $\eta>0$ and use the record (2).
By the [record expansion](paired-intact-interior-pair.md#9-the-record-expansion)
the bounded multiplier on the original rows is a sum of
$X^{o(1)}$ bounded terms on residue classes of moduli $X^{o(1)}$,
with $o(1)$ mean absolute error. Here one may use an auxiliary
logarithmic scale tending to infinity, $o(m)$ and dominating
the left side of (2) by a diverging factor. Apply this on
the selection of §2 after paying the exclusions on the
original bounded multiplier. Each class has additive Fourier
coefficient sum one. The power saving for rational twists
on the selection absorbs these costs. This proves (1) at
fixed $\eta$ under (2).

Finally $\mathcal B_0\setminus\mathcal B_\eta$ costs
$O(\eta)+o(1)$ of the initial rows. Indeed if $p$ is in the
band $[X^{.2}/g,X^{.2+\eta}/g]$, use reciprocal primes and
the single-prime rounding cost. If $c$ belongs to that band,
then
$$
                  X^{.8-\eta}\le p\le5X^{.8}.
$$
The reciprocal mass is again $O(\eta)+o(1)$, and the rounding
cost is $O(\pi(5X^{.8})/N)=o(1)$. All these primes are coprime
to $H$. Letting $\eta\downarrow0$ proves the endpoint claim.
The Slot Rank record with $J=o(\sqrt m)$ satisfies (2)
by the reciprocal log-prime sum.

## 6. Putting the factor ranges together

Take $d_0=4p_*\Pi$ or $4\Pi$. At **every** start, for
$.04m\le j\le .941m$, integers $1\le|l|\le X^{.0001}$ and
the full record of §1 with $J=\lfloor c_*\sqrt m\rfloor$
for some fixed $c_*>0$, we have
$$
 \begin{aligned}
 \frac1N\sum_{r\in I}\mathbf1_{P^+(W)>X^{.201}/g}
                          G(r)e(lV(z)/2^j)&=o(1),\\
 \left|\frac1N\sum_{r\in I}G(r)e(lV(z)/2^j)\right|
                            &\le .000381+o(1).
 \end{aligned}
$$
Through $.888m$ these are the [early estimates](paired-intact-giant-early.md).
From $.887m$ use [the Mellin estimate](paired-intact-giant-late.md)
for $p>X^{.73}/g$. In the remaining range
$X^{.201}/g<p\le X^{.73}/g$ we have $c=W/p\ge X^{.27}$,
so §1 with $\eta=.001$ applies after intersecting with this
prime interval. Use the smallest of the three record constants
and pad the smaller record as necessary when invoking each estimate.
[The largest-prime law and the integer bound](paired-intact-giant-early.md#6-size-of-the-remaining-smooth-branch)
bound the unestimated fraction by $.000381+o(1)$.
All the averages still have denominator $N$.
