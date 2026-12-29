# Signed gains for the intact readings at real frequencies close to one

Take the original disjoint proper-divisor lists at both
references, with the original odd pairing, every slot,
every row and both true omissions. We perturb the common
real frequency. The perturbation multiplies the **whole**
unwrapped turn, including the finite reference.

* [Sections 9–12](#9-any-sufficiently-small-fixed-multiple-of-mx)
  give a signed comparison with the same weight on starts
  at every frequency in an interval of radius $\delta m/X$
  about one. The gain has a positive quadratic term after
  subtracting an explicit linear term. In particular for
  any sufficiently small fixed $a>0$, at one of $1\pm a m/X$
  both signed gains are $\gg a^2/\ln m$. Every legal gap
  and step works. For controlled gaps and most steps this
  holds at **both** frequencies.
* [Sections 12–14](#12-the-exact-linear-term-and-smaller-perturbations)
  give both signed gains at every frequency in this interval
  outside a much shorter interval of radius $C_1/(X\ln m)$.
  This applies to most bit lengths, most pairs in the
  specified family and most steps, so it covers both signs
  of every fixed nonzero multiple of $1/X$ added to one.
* [Sections 5–8](#5-simultaneous-signed-estimates-closer-to-one)
  treat wider intervals with no exceptions on the gap
  or step. Sections 1–4 give a separate comparison of
  the moduli at individual starts near the critical
  scale $2^{-L}$.

At exact frequency one the bounds allow both gains to
vanish. The perturbations see the integer part of the
turn even when the two phases agree.

## 1. A modulus estimate at each start

Use the [original trial](paired-intact-routes.md) with
$m=1+\lfloor\log_2 X\rfloor$, $B=\ln m$, $R=\sqrt B$, $b=\ln2$,
$P=m/10$, original step $h$, strict gap $G$, legal step prime $p_*$,
and $x=t+2hr$ for the uniform rows $N\le r<2N$,
$N=\lfloor X^{.8}\rfloor$. In particular
$$
\begin{gathered}
 L=\left\lfloor\log_2(X/(m e^{R/4}))\right\rfloor,\quad
 Y=X2^{-L},\quad e(z)=\exp(2\pi i z),\\
 V(n)=n F_P(n)-\varphi(n)-\mathbf1_{(n,\Pi)=1},
 \quad F_P(n)=\prod_{p\mid n,\,p\le P}(1-1/p),\\
 D_j(x)=\Delta_h\Delta_G\sum_{l=1}^j2^{-l}V(x+l),\\
 A_i=D_L(x)-D_m(t+ih),\qquad
 U_i=A_i-D_\infty(x)+D_\infty(t+ih),\quad i=0,1 .
\end{gathered}
$$
Keep these unwrapped turns. Take controlled gaps as in
[Second Order](paired-second-order.md). Fix $C>4$.
For all but a vanishing fraction of the legal step primes, at
**every** start there is a real frequency $1+u2^{-L}$ with $|u|\le C$
at which
$$
 \boxed{\displaystyle
   \min_{i=0,1}
    \big(\Re\mathbb E_r e((1+u2^{-L})U_i)
         -|\mathbb E_r e((1+u2^{-L})A_i)|\big)
       \ge\frac{\rho\ln(C/4)}{2 b R}.}                         \tag{1}
$$
Here $\rho=\exp(-1/(8b))$. All terms keep their original
signs and multiplicities. The result holds even if the actual
units have an additional arbitrary common row multiplier of
modulus one, independent of $u$. We can choose one $u$ for
the average of the displayed difference over any distribution
of starts, by averaging the result below before selecting $u$.

In fact use for $u$ the difference of two independent arcsine
variables on $[-C/2,C/2]$, with density $w$ for the difference.
For every complex $f(r)$ with $|f|\le1$, uniformly, writing
$Z=2^{-L}D_L(x)$,
$$
 \boxed{\displaystyle
 \mathbb E_u|\mathbb E_r f(r)e(uZ)|
 \ \le\ \Re\mathbb E_r e(U_i)
           -\frac{\rho\ln(C/4)}{bR}+o(1/R) .}                  \tag{2}
$$
Use $f=e(D_L(x))$ for (1), since the references rotate the
actual means and $2^{-L}|U_i|\ll2^{-L}Y=o(1/R)$. This does
not force any gap at $u=0$.

## 2. The characteristic function

Let $D(t)$ be the bounded correction in Second Order (1),
and put $\phi(u)=\mathbb E_r e(uZ)$. Uniformly for
$B^{-4}\le |u|\le B^4$ we have
$$
       \phi(u)=\rho-\frac{\rho}{R}
               \left(D(t)+\frac{\ln|u|}{b}\right)
                    +O((\ln B)^2/B).                          \tag{3}
$$
Use Second Order §§2–4 with label slots $l$ in place
of $L+l$ and scale $Y|u|$ in place of $Y$. The exceptional
primes in §2 there are unchanged, since a common translation
of the labels preserves all differences. All $F_P$ values
are fixed on the rows. The terminal truncation in the new
sum at $K=\lceil2R/b\rceil$ and the factor truncation at
$m e^{2R}$ each cost $O(B^4 e^{-R})$ in mean as in the
proof there, by geometric decay and summing prime-square
reciprocals. The linearization and freezing errors are
multiplied by at most $B^4$. The logarithm after pairing
opposite signs has the same cosine sums (4) there, with
coefficients
$$
       \frac{t+vG}{X}F_P(t+vG+l)\,Y|u|2^{-l}.
$$
The prime count error remains superpolynomially small in
$B$, since $B^4Y/m\ll\exp(B^{.55}/2)$.
The consecutive-slot bound (7) there has the same mean
constant and error after translation. Its summation in
(8) uses $d=R/4+\ln(10Y/(m e^{R/4}))+\ln|u|$.
This is still $R/4+O(\ln B)$ with the transition inside
the retained interval. Thus the same expansion through
$1/R$ adds $\ln|u|/b$ to $D(t)$, with quadratic and
rounding errors $O((\ln B)^2/B)$. This proves (3).

By Second Order (3) and the $O(1/B)$ reference tail
we have $\Re\mathbb E e(U_i)=\rho-\rho D(t)/R+O(\ln B/B)$.
The arcsine difference has
$$
           \mathbb E\ln|u|=\ln(C/4).
$$
For example use independent uniform circle points and project
their real parts onto $[-C/2,C/2]$. The difference is $C$
times the product of the sines of half the sum and half
the difference of their angles, up to sign. Each contributes
$-\ln2$ in the logarithmic mean. Moreover $w\in L^2$
by Young's inequality, since an arcsine density lies in
$L^{4/3}$. Thus $|u|<B^{-4}$ costs $o(1/R)$ when integrating
(3), by Cauchy, including the log term. We obtain
$$
 \mathbb E_r\widehat w(Z)
    =\Re\mathbb E_r e(U_i)-\rho\ln(C/4)/(bR)+o(1/R),            \tag{4}
$$
using $\widehat w(z)=\int w(u)e(uz)\,du$. This transform is
nonnegative, as $w$ is a difference density of independent
identically distributed variables.

## 3. Local mass away from zero

Let $\nu$ be the law of $Z$ as a real random variable.
Write $I_k=[k-1/2,k+1/2)$, $k\in\mathbb Z$. We have
$$
     \sum_{k\ne0}\nu(I_k)^2\ll 1/B,\qquad
       \int_{I_0}|z|\,d\nu(z)\ll 1/R.                         \tag{5}
$$
Indeed put $p(z)=(\sin(\pi z)/(\pi z))^2$, $p(0)=1$.
The function $p(z-k)$ dominates a positive absolute
constant on $I_k$. Its integral for $k\ne0$ is
$$
 \int_{-1}^1(1-|u|)(\phi(u)-\rho)e(-ku)\,du
$$
since $p(k)=0$. By Bessel the sum of squared magnitudes
is $O(\int_{-1}^1|\phi(u)-\rho|^2du)=O(1/B)$, using
(3) and the finite integral of $\ln^2|u|$.

For $1\le a\le B$, integrate (3) against the triangle
$(1-|u|)_+$ after changing the argument to $au$ or
$2au$. The resulting difference satisfies
$$
        \int (p(az)-p(2az))\,d\nu(z)\ll1/R .
$$
The singular small frequencies again have negligible cost
and the log terms differ by a constant. The integrand
$p(az)\sin^2(\pi az)$ is nonnegative and bounded below
on $1/4\le a|z|\le1/2$. Thus each dyadic annulus down to
scale $1/B$ has mass $O(1/R)$. Summing with weight $|z|$
and bounding the remainder trivially proves (5).

## 4. Taking absolute values at the individual frequencies

Choose a measurable $a(u)$ of modulus at most one
rotating each row mean to a nonnegative real number.
By Fubini the left side of (2) is bounded by
$$
                  \int |\widehat{a w}(z)|\,d\nu(z).
$$
Put $c=\int a w$ and $g=(a-c)w$. Then $\widehat g(0)=0$.
On $I_0$ we have $|\widehat g(z)|\ll_C|z|\|g\|_2$.
Also
$$
       \sum_{k\in\mathbb Z}\sup_{z\in I_k}|\widehat g(z)|^2
         \le \|\widehat g\|_2^2+
             2\|\widehat g\|_2\|\widehat g'\|_2
                    \ll_C \|g\|_2^2
$$
by integrating the derivative of the square on each unit
interval and using Plancherel and the bounded support.
Hence (5), Cauchy and nonnegativity of $\widehat w$ give
$$
        \int|\widehat{a w}|\,d\nu
          \le |c|\int\widehat w\,d\nu + O_C(\|g\|_2/R).
$$
The right side is at most $\int\widehat w\,d\nu+o(1/R)$
uniformly. Indeed $\|g\|_2\le2\|w\|_2$, so along any
subsequence that could violate the bound we must have
$|c|\to1$ by (4). Then $\int |a-c|^2 w\le1-|c|^2\to0$,
hence $\|g\|_2=o(1)$ by first truncating $w$ at a fixed
height and then using $w\in L^2$ for the tail.
Together with (4) this proves (2). The bound is sharp
up to $o(1/R)$ for the full class $|f|\le1$, by $f=1$.


## 5. Simultaneous signed estimates closer to one

Here discard the controlled-gap and exceptional-prime
requirements. Use every legal strict gap and step, the original
scan $I$, central plateau and taper $\lambda$ of
[Weighted §§1–5](paired-intact-weighted.md).
Use $\bar F=\sum_I\lambda F/\sum_I\lambda$ and
$[F]_\omega=\overline{\omega F}/\bar\omega$. In particular the
weight $\omega$ of that paper is determined by the original
finite lists, independently of any perturbations. Put
$$
 \begin{aligned}
  g_i^\alpha(t)&=\mathbb E_r\Re\big(
    e((1+\alpha)U_i)-e((1+\alpha)A_i)\big),\\
  H_i^\alpha(t)&=\mathbb E_r
       \|(1+\alpha)(D_\infty(x)-D_\infty(t+ih))\|,\\
  g^\alpha&=\min_i [g_i^\alpha]_\omega,\qquad
  \eta_0=m/X .
 \end{aligned}
$$
All these use the same rows and the same two references.
There are absolute constants $c,C,U_*>0$ such that
uniformly for $U_*\le u\le R$,
$|\alpha|,|\alpha'|\le \eta_0 e^u$ and
$U_*\le v=\ln(|\alpha-\alpha'|/\eta_0)$,
$$
              g^\alpha+g^{\alpha'}
                    \ \ge\ (c v^2-Cu)/B .                     \tag{6}
$$
In particular after increasing the lower bound on $u$
if needed, all frequencies $1+\alpha$ in that range except
for one interval of length $\eta_0 e^{u/2}$ satisfy
$$
                   g^\alpha\ge c u^2/(16B).
$$
Indeed two exceptions at distance at least $\eta_0 e^{u/2}$
would contradict (6). Thus one of the two prescribed
frequencies $1\pm m e^u/X$ always works, including for a
sufficiently large **constant** $u$. The exceptional interval
may contain one.

## 6. Approximate doubling with an averaged error

Uniformly in §5,
$$
           [g_i^\alpha]_\omega\ge
                      1.19\,\bar H_i^\alpha-O(u/B) .            \tag{7}
$$
We specify all changes to Weighted. In its §§3–5 replace
$z(s)$ by $e((1+\alpha)D_\infty(s))$, using the corresponding
new distances $n,l,d$ on all edges. Keep $Q,D,\omega,W$
exactly as in that paper. The step $s\mapsto s+1$ now
doubles the argument of $z(s)$ up to an error in turns of size
$$
             E(s)=\|\alpha\Delta_h\Delta_G V(s+1)\|.
$$
For any shift $|a|\le 20Nh$,
$$
                          \overline{E(t+a)}\ll u/B.             \tag{8}
$$
Indeed $V(y)\le y\sum_{\ell\mid y,\ \ell>P}1/\ell$
for primes $\ell$ by the Euler product formula. At
$y=t+a+\sigma+1$ use
$\|\alpha V(y)\|\ll\sum_{\ell\mid y,\ \ell>P}
   \min(1,m e^u/\ell)$ for each $\sigma=0,h,G,G+h$.
The weighted average is bounded by a constant times
the sum over $\ell\le 5X$ with the factor $1/\ell+1/X$
since the plateau has length $\gg X$. This gives (8)
by Mertens and $\sum_{p>Z}p^{-2}\ll1/(Z\ln Z)$,
splitting at $Z=m e^u$.

In Weighted (5), translation of the Lipschitz functions
$V_f$ now costs an additional
$O(\sum_I\lambda\cdot u/B)$ by (8) on the two endpoints.
All other terms allowed in its (4) are unchanged with
$P_1=\sum_I\lambda H_i^\alpha$, since
$|V_f(x)|\ll x$ still holds in the new distance.
In Weighted §4 the omission factor at the start of
the proof differs from $W$ by
$O(1/B+|\alpha| Y)=O(1/B)$, multiplying a chord.
The conditional transfer there and the parallelogram
in Weighted §5 require only those distances and the
unchanged bounds (2) there for $Q,D,\omega,W$. Thus
the sole additive change to the final normalized
estimate is $O(u/B)$, with its original boundary
term exponentially small. This proves (7).

## 7. The two references

For any $\alpha$ in §5,
$$
                 \bar H_0^\alpha\ll
                        \bar H_1^\alpha+X^{-.05}.             \tag{9}
$$
Indeed at each $N\le r<2N$ write $r=d_1+d_2+d_3$ with
each $d_j$ an integer within one of $r/3$.
Choose $r_j'$ independently uniformly in
$[N,1.25N)$, and set $r_j=r_j'+d_j$. All six
indices lie in $[N,2N)$ with individual probabilities
$O(1/N)$ for each possible value. Write $2rh$ as
the sum of the six signed displacements
$(2r_j-1)h,-(2r_j'-1)h$. Apply the circle triangle
inequality along these six steps. Each step is an
edge from the second reference, possibly reversed,
after translating the base by $O(Nh)$. For fixed
displacements each translation changes the weight
by a bounded factor, with normalized endpoint cost
$O(Nh/X)=O(X^{-.05})$. Averaging the individual
displacements proves (9). Thus by (7),
$$
                      g^\alpha\ge c_0\bar H_0^\alpha-O(u/B)
$$
for an absolute $c_0>0$.

## 8. Two perturbations cannot both have tiny discrepancy

For $\theta=|\alpha-\alpha'|=\eta_0 e^v$ we have
$$
 \bar H_0^\alpha+\bar H_0^{\alpha'}
   \ge\frac1{2\pi}\overline{1-
               |\mathbb E_r e(\theta D_\infty(x))|}
                        \gg v^2/B .                            \tag{10}
$$
The first inequality uses the triangle inequality at each
row and $1-\Re e(y)\le2\pi\|y\|$, removing the reference
by the modulus. We prove the second for every gap and step.

Take $K=\lceil 5R/b\rceil$, $Z_0=m e^{5R}$. As in
[Critical Ranks §1](paired-intact-critical-ranks.md),
the unit in (10) is, up to $O(e^{-R})$ mean error, the
product of prime factors
$$
 g_p(r)= e\left(\frac{\theta}{p}\sum_{\substack{\sigma,l\\
                        p\mid x+\sigma+l}}
            \epsilon_\sigma 2^{-l}(t+HN+\sigma+l) F_P(t+\sigma+l)
                           \right),\qquad P<p\le Z_0,
$$
where $H=2h$, $1\le l\le K$, and the signs of the offsets
$0,h,G,G+h$ are $+,-,-,+$. Here $v\le R+\ln2$.
Indeed use the same geometric and reciprocal-square tails
for deeper slots and larger primes, including the single
step prime separately at cost $O(m e^v/p_*)$.
Linearization at two or more prime hits costs $m^{-1+o(1)}$
by CRT on the retained primes, and explicit linear factors
can be frozen since $HN/X\ll X^{-.055}$.
The indicator part of $V$ costs $O(\theta)$.
The mean of the product differs from the product
of the residue means by $o(B^{-2})$ via the same stopped
expansion as [Poisson §3](paired-poisson.md), since
$4K\sum_{P<p\le Z_0}1/p=O(1)$.

Outside a uniform error $o(B^{-2})$, the negative log of
the modulus of this last product equals the sum over $p$
of
$$
        \frac1p\sum_{r\bmod p}(1-\Re g_p(r))
$$
by the $O(K)$ affected classes and $K^2\sum_{p>P}p^{-2}
\ll B/m$. All these summands are nonnegative.

Use just the column $\sigma=0$ and
$1\le l\le v/(4b)$. Call a position good if
$F_P(t+l)\ge c_0$ for a small enough absolute $c_0>0$.
Each position is good on a fixed positive proportion
of starts in the taper, since the mean of
$-\ln F_P(t+l)$ is bounded by summing
$O(1/p)(1/p+1/X)$ over $p\le P$.
Hence on a fixed positive proportion of starts
there are $\gg v$ good positions.

Take $m e^{v/4}<p\le m e^{v/2}$. For a good position
write $A=\theta 2^{-l}(t+HN+l)F_P(t+l)$, so
$A/p\gg e^{v/4}$. Then uniformly
$$
           \sum_p \frac{1-\cos(2\pi A/p)}p
                                        \gg v/B .
$$
Indeed Mertens gives reciprocal sum $(1+o(1))v/(4B)$
uniformly by the prime count remainder of Poisson §4,
and the cosine sum is $O(1/B)$ by partial summation,
then substituting $A/p$ in the integral. The same
prime count error absorbs $A/P=O(e^{R+1})$. Take $U_*$
sufficiently large.

For a given good position remove primes for which its
class coincides with any other position in the four
columns through depth $2v/b$. Each nonzero difference
has $O(m/B)$ prime factors here, so the cost is
$O(v e^{-v/4}/B)$. Contributions at the same class
from later positions through $K$ have total angle
$O(e^{-v})$ at each prime by geometric decay. Thus the
retained classes are distinct and still give $\gg v/B$
per good position for $U_*$ sufficiently large.
This proves a lower bound $\gg v^2/B$ for the negative
log on the indicated starts. As $v^2/B$ is bounded,
this proves (10). Equations (7), (9) and (10)
give (6).


## 9. Any sufficiently small fixed multiple of $m/X$

Continue with §5 and use $W(s)=e(D_L(s)-D_\infty(s))$,
$\lambda,\omega$ as in Weighted. Write
$$
        T(s)= (m/X)D_L(s),\qquad
        J=\overline{\omega(t)\mathbb E_r
                         T(x)\Im W(x)}/\bar\omega.
$$
Uniformly over **all** legal gaps and steps there are
absolute $\delta,c>0$ such that for any fixed
$0<|a|\le\delta$, at both references,
$$
  [g_i^{a m/X}]_\omega\ge
      \bar H_i^0+2\pi a J+c a^2/B+o(1/B).                     \tag{11}
$$
In particular one of the two signs, common to both
references and all fixed magnitudes in this range, gives
a positive gain $\gg a^2/B$. For controlled gaps and all
but a vanishing fraction of steps, $J=o(1/B)$ and
**both signs** work. We use precisely the weight of
Weighted §§1–5 with the tolerance sufficiently small.
The term $\bar H_i^0$ here and below concerns the
original exact frequency.

### Moments of the early terms

For $k=1,2,3$ we have
$$
      \mathbb E_r |T(x)|^k\ll 1/B,\qquad
      \overline{|T(t)|^k}\ll1/B,\qquad
                 \overline{T(t)^2}\gg1/B.                      \tag{12}
$$
The first estimate is uniform for each $t$ in the scan.
For upper bounds use the pointwise inequality
$$
        0\le(m/X)V(y)
          \le 5\sum_{P<p\le m^3,\ p\mid y}m/p+O(1/m),
$$
by (4) of Disjoint since there are $O(m)$ prime factors.
The step prime contributes $O(1/m)$ as well. In either
average, a product of at most three distinct remaining
primes hits a prescribed argument with probability at
most a constant divided by the product, by CRT.

The third moment and the lower ones therefore cost
$O(1/B)$ per input since $m/p\le10$ and
$\sum_{p>P}m/p^2\ll1/B$. Sum with the geometric weights
by convexity, over the four columns.

For the lower bound work on the central plateau and
take any prime $p$ in $[C_0m,2C_0m]$, at first arbitrary.
Condition on $p\mid t+1$. Then $F_P(t+1)\ge c_0$ with
probability at least $3/4$ for an absolute $c_0>0$, as
in §8 by CRT. On that event the argument $t+1$ gives
a positive term at least $c_0/(5C_0)$ in $T(t)$ by
the Euler formula. Choose $j_0$ large in terms of $c_0$
and exclude $p$ dividing a difference between this
label and any other label through depth $j_0$. Labels
are distinct by legality. The total possible absolute
cost from $p$ at later slots is
$O(2^{-j_0}/C_0)<c_0/(20C_0)$. By the first-moment
argument above, other primes in the other inputs have
total conditional mean cost $O(1/B)$, since CRT still
applies. Thus $|T(t)|\gg1/C_0$ on at least half of the
conditioned starts. These exclusions cost $O(j_0m/B)$
primes by the divisor count. Choose $C_0$ sufficiently
large in terms of $j_0$ to retain $\gg m/B$ primes.
The union of the indicated events has probability
$\gg 1/B$, since pair intersections have total probability
$O(1/B^2)$ by CRT. This proves (12).

## 10. Signed transfer of the quadratic term

Write $A'=(m/X)A_i=T(x)-T(t+ih)+O(mY/X)$ and
$U'=(m/X)U_i=O(mY/X)$. Uniformly in the indicated shifts
the term $O(mY/X)$ is exponentially small in $m$.

Up to this negligible error the integrand of the change
from $g_i^0$ to $g_i^{am/X}$ is
$$
             \Re\big(e(A_i)(1-e(aA'))\big) .
$$
Replacing $e(A_i)$ by $e(U_i)$ here costs in the
normalized weighted mean at most
$.1\bar H_i^0+O(|a|^3/B)$. Indeed
$$
 |e(A_i)-e(U_i)|\,|1-e(aA')|
     \le .01\|A_i-U_i\|+O(|aA'|^3)
$$
by separating $|aA'|$ below and above a small fixed
constant, and $0.5\le\omega\le2.60$.
Use (12), valid also on translating the start by $h$
since the normalized change of the taper is
$O(h/X)$ in total variation and $|T|\ll m$.
Replace $e(U_i)$ by $W(x)$ at cost $O(|a|/B^2)$
by the reference tail and (12). Taylor expansion now
gives the change, up to these errors and $O(|a|^3/B)$, as
$$
     2\pi a [\mathbb E_r A'\Im W(x)]_\omega+
     2\pi^2 a^2 [\mathbb E_r A'^2\Re W(x)]_\omega .
$$
Since $\mathbb E_r W(x)=\rho+o(1)$ uniformly,
the first bracket is $J+o(1/B)$ by (12). The mixed term
in the second bracket costs $O(1/B^2)$, again by (12).
For the remote square translate $t$ to $s=x$,
and for the reference square to $s=t+ih$.
The normalized taper translation errors are
$O(m^2 Nh/X)=o(B^{-2})$ by bounded variation.
Thus the second bracket times $\bar\omega$ equals
$$
 \overline{T(s)^2\big(\Re W(s)\mathbb E_r \omega(s-2rh)
                         +\rho\omega(s-ih)\big)}+o(1/B).
$$

The coefficient of $T(s)^2$ is **uniformly positive**.
Indeed $\mathbb E_r\omega(s-2rh)=1+O(\eta)+o(1)$
by Weighted (2), taking its tolerance $\eta$ small.
If $Q(s)>0$ in that paper, then
$\Re W(s)\ge1-O(\eta)-o(1)$. Otherwise
$\omega(s-ih)=b_{\rm wt}>2.59$ for both $i$,
and $2.59\rho>2$. Thus the coefficient is at least
one for large scales. By (12) the second bracket is
$\gg1/B$. Using (1) of Weighted for the original
gain, and absorbing the cubic cost by taking $\delta$
sufficiently small, proves (11).

## 11. Vanishing of the common linear term

Suppose the gap is controlled as in Second Order.
We prove
$$
        \sup_t |\mathbb E_r T(x)\Im W(x)|=o(1/B)
$$
except for a vanishing fraction of legal steps.
For fixed $j_0,C_0$ truncate $T$ to $j\le j_0$ and
linearize each Euler difference using primes $P<p<C_0m$.
The uniform row mean error in $T$ is
$$
                 O((2^{-j_0}+1/C_0)/B)+o(1/B).
$$
Indeed the tail bound follows as in (12) and double
hits in the product cost $O(1/(m B^2))$ up to fixed
multipliers by CRT over the two primes. Freeze
explicit linear coefficients at the first row with
negligible error since $Nh/X\ll X^{-.055}$.

Use the $K=\lceil2R/b\rceil$ omitted positions of §2.
Remove from the truncated $T$ any prime dividing a label
difference between these positions and the early ones.
Only $O_{j_0}(R)$ differences occur. For labels in
the same column each such difference costs $O(1)$ primes.
For differences involving $G$ but not $h$, the shift of
$G$ has size at most $m$ since $L+K<m$ eventually.
Use the controlled-gap hypothesis to remove $O(B)$
primes per difference. Both losses in the mean of $T$
are $o(1/B)$. As in Second Order §2, for any prime in
this range and difference involving $h$, divisibility
specifies one residue of the step prime. The expected
total reciprocal cost of these exclusions over steps is
$O_{j_0}(RB\sum_{p>P}p^{-2})=o(B^{-2})$, so outside
a vanishing fraction the cost is $o(1/B)$.
These last exclusions can be made simultaneously
through $j_0\le R$ with the upper prime cutoff $m^2$
using the same argument.

For each remaining hit the conditional mean of $W(x)$
is $\rho+o(1)$ uniformly. Indeed the hit fixes one row
residue modulo $p$ and forces no occurrence of that
prime at any retained omitted position. Suppress the
prime there, changing the unconditional mean by
$O(K/p+K/N)=o(1)$. Under the conditioning the same
truncation and CRT argument of §2 applies to every other
prime with rounding factor $O(p/N)$, and gives the same
independent model. For the omitted tail the forced prime
costs at most $O(Y2^{-K}/p)=o(1)$ in addition to the
ordinary errors. This proves the claim. The absolute
coefficients of the retained hits times their probabilities
sum to $O(1/B)$ by (12). Taking imaginary parts and then
increasing $j_0,C_0$ proves the stated estimate.


## 12. The exact linear term and smaller perturbations

Take
$$
 J_i^*=
  [\mathbb E_r(m/X)(A_i-U_i)\sin(2\pi U_i)]_\omega,\qquad
 \mathcal B=\frac{Nh}{\sum_I\lambda}
    \exp\left(-\frac{\operatorname{dist}(I_0,\mathbb Z\setminus I)}
                       {C_{\rm tap} Nh}\right)
$$
with $I_0$ the central plateau and $C_{\rm tap}$ the taper
constant. Then on the same interval $|a|\le\delta$,
**including arbitrarily small $a$ depending on the scale**,
$$
   [g_i^{am/X}]_\omega
        \ge\bar H_i^0+2\pi a J_i^*+c a^2/B-O(\mathcal B).       \tag{13}
$$
Indeed in §10 keep $U'$ in the change of gain and use
the exact expression
$$
 \Re\left(e(U_i)(e(aU')-1)+e(A_i)(1-e(aA'))\right).
$$
Make just the replacement of $e(A_i)$ by $e(U_i)$,
at the same cost as before. The linear term is
now exactly $2\pi a J_i^*$. The normalized cubic errors
are still $O(|a|^3/B)$, and one may drop $U'^2$ and
replace $e(U_i)$ by $W(x)$ in the quadratic term at
cost $o(a^2/B)$. Thus §10 and Weighted prove (13)
with no residual additive asymptotic error except the
boundary term.

In particular the symmetric mean at the two opposite
frequencies gains $\bar H_i^0+c a^2/B-O(\mathcal B)$
at both references, without any restrictions on gaps
or steps. The linear terms can also be bounded, as follows.

**Smaller individual perturbations.** Consider integer
$m$ tending to infinity outside a set of natural density
zero, and any $X$ with that bit length to which
[Pair Law §1](paired-intact-pair-law.md) applies. For
all but a vanishing fraction of its positive strict pairs,
and all but a vanishing fraction of legal steps at each
such pair, we have
$$
                           |J_i^*|\ll 1/(m B^2),\qquad i=0,1.   \tag{14}
$$
Thus for some absolute $C_1,c_1>0$ **every** real $\alpha$
with $C_1/(BX)\le|\alpha|\le\delta m/X$ gives
$$
       [g_i^\alpha]_\omega\ge\bar H_i^0+
                      c_1(\alpha X/m)^2/B,\qquad i=0,1.        \tag{15}
$$
In particular both signs of any fixed nonzero multiple of
$1/X$ work.

## 13. Collisions in three short windows

Use the following labels indexed by
$\sigma\in\{0,h,G,G+h\}$ and $1\le j\le J_0=\lceil20 B\rceil$,
with offsets $\sigma+j$ for early labels,
$\sigma+L+j$ for omitted labels and $\sigma+m+j$
for reference-tail labels. A collision is a prime
$P<p\le m^5$, $p\ne p_*$, dividing the difference of an
early offset and either other kind of offset.
These differences are nonzero by legality.
Put $K_0=\lceil B^{.75}\rceil$,
$Q_0=m\exp(B^{.1})$. The following bounds hold with the exceptions of (14).

* There is no collision with both indices at most
  $K_0$ and $p\le Q_0$.
* The total reciprocal mass of all collisions, counting
  multiplicity of label pairs, is $O(B^5/m)$, and for
  $p>Q_0$ it is $O(B^5/Q_0)$.

Indeed for identical $\sigma$ and both indices $\le K_0$
the positive difference lies within $2K_0$ of either
$m$ or $m-\log_2(m e^{R/4})$, by definition of $L$.
On $M\le m\le2M$ the second center differs from
$m-\log_2(M e^{\sqrt{\ln M}/4})$ by $O(1)$.
If it has a prime factor above $P$, it is a prime
times an integer at most 11. On $M\le m\le2M$ at
most $O(M(\ln M)^{-.25})$ bit lengths admit such a
number in these intervals by prime counting.
Delete them. For identical $\sigma$ with larger indices
there are at most two prime divisors above $P$ of each
difference and none above $Q_0$.

For other offsets the probability of divisibility by
each $p$ under the pair and step average is $O(1/p)$
for $p\le m^2$, and $O(B/p+B/m^3)$ beyond.
If the difference uses $G$, this follows even with
the first bound throughout from Pair Law (2), by
Cauchy over keys and residue classes, since $p$ is
larger than the distinguished primes. This uses steps
chosen first without legality, which discards a vanishing
fraction uniformly in the gap by the prime count in
Disjoint. For differences using $h$ but no $G$, choose
the step prime and use Brun–Titchmarsh up to $m^2$ and
integer counting thereafter. There are $O(K_0)$ possible
differences for the short windows, so the first
failure probability is $O(K_0\ln(Q_0/P)/B)=o(1)$.
For either $Z=P,Q_0$ the total expected reciprocal mass
above $Z$ is $O(B^2(B/Z+B^2/m^3))$ by summing over the
label pairs. Markov gives both claims, first jointly and
then with the iterated exceptions in (14).

The same two assertions hold if we also include collisions
between two omitted offsets whose $h$ coefficients differ.
The argument for these is identical to the case of
different $\sigma$ above. Consequently
$$
                 \sup_t|\Im\mathbb E_r W(x)|\ll1/(mB).
                                                               \tag{16}
$$
In fact apply [Simultaneous §1, (2)](paired-intact-simultaneous.md).
For primes through $m^5$ and both indices at most $K_0$
use the second bound of §13 above $Q_0$. Otherwise at
least one weight is $O(e^{-cK_0})$, absorbing $B^5$
for the total mass. Primes above $m^5$ cost
$O(B^2Y^2\sum_{n>m^5}n^{-3})=o(1/(mB))$.

## 14. The linear term on those pairs

Uniformly at every start,
$$
               |\mathbb E_r T(x) W(x)|\ll1/(mB^2).             \tag{17}
$$
Use the Euler model in Simultaneous §1 through $J_0$
omitted positions, here truncating primes at $m^5$.
Keep $W(x)$ in its exact Euler form at these positions
and primes. Linearize only $T(x)$, as
$$
 \sum_{\sigma,j}\epsilon_\sigma
     \frac{t+vG}{X}F_P(t+\sigma+j)2^{-j}
        \sum_{\substack{P<p\le m^5,\ p\ne p_*\\
                         p\mid x+\sigma+j}} m/p ,
                 \qquad \sigma=u h+v G.                       \tag{18}
$$
For $T(x)$ the truncation, freezing and removal of $p_*$
cost $O(m^{-2})$ in mean, and linearization costs
$O(1/(m B^2))$ by counting pairs of distinct primes
as in §11. For $W(x)$ the prime and slot truncations
cost $O(Y m^{-4}+Y2^{-J_0})$ pointwise, by the trivial
prime factor count and geometric decay. This suffices
even multiplied by $O(m)$.

Freeze explicit linear factors in $W$ as in Simultaneous.
The model of independent prime residues has negligible
rounding errors here. For example the hit count mean is
$O(B)$ over all the labels. Truncate the mixed differences
of the bounded table for (18) times $W$, divided first
by $O(m)$, at order $\lceil B^2\rceil$. The factorial bound
of Poisson §3 makes the model error $o(m^{-10})$
and the CRT errors in both expansion and error
majorant are $\exp(O(B^3))/N$. Restore the normalization.

For a prime $p$ in (18), condition on its indicated hit.
Remove $p$ from $W$ temporarily. This gives the same
expectation on each such conditioning and hence zero
total by the opposite $u$ signs in (18), since $F_P$ agrees
on these two endpoints. Restoring the prime changes the
conditioned value only at omitted offsets colliding with
the early offset. The cost per collision, including
the probability of that hit, is
$$
         \ll \frac{m 2^{-j}}{p^2}
                           \min(1,Y 2^{-k}/p)
$$
for indices $j,k$ in the respective windows. For both
indices $\le K_0$ sum by the bound above $Q_0$ in §13.
Otherwise use $O(e^{-c K_0})$ times the full reciprocal
bound. This proves (17).

Put $T_m(s)=D_\infty(s)-D_m(s)$. We also have
$$
    \overline{|T(t)T_m(t)|}\ll1/(mB^2),
                \qquad \overline{|T_m(t)|}\ll1/(m B).         \tag{19}
$$
Indeed use the absolute prime upper bounds of §9,
now with primes through $m^5$ and depths through $J_0$.
For $T_m$ the bound has the additional factor $O(1/m)$
since $X2^{-m}\le1$.

An individual prime above $m^5$ costs at most its
reciprocal times the corresponding scale factor, so
all prime and depth tails here are negligible by the
same pointwise bounds. In the mixed product different
primes cost the product of reciprocal probabilities up
to an absolute factor by CRT on the start interval.
Equal primes require precisely the early and
reference-tail collisions. Their contribution is bounded by
$O(B^5/m^2)$ by §13, since $m/p\le10$ and the additional
$1/m$ factor is present. These estimates prove (19) and
remain true translating $t$ by $ih$ since the normalized
weight changes by $O(h/X)$ in total variation.

Finally $(m/X)(A_i-U_i)=T(x)-T(t+ih)+O(mY/X)$
and $e(U_i)=W(x)e(T_m(t+ih))$.
Discarding the rotation costs $O(1/(m B^2))$ by
(12), (19) and bounded weights. For the remaining terms
use (17) for $T(x)$ and (16) times the first moment
of $T(t+ih)$ for the other term. This proves (14).
