# Two adjacent high divisors past the square-root barrier

All results in [dilated matching](dilated-matching.md), Sections 1 and 5,
hold for
$$
                         0<\delta<13/48.
$$
The application assumes the same
[smooth-predecessor input](equal-fibers.md) used there.
In particular at every large scale there is one common value of
$\varphi(2n+1)$ on $X^{1-o(1)}$ odd centers in $[2.4X,2.7X]$,
with distinct pairs $(\varphi(n),\varphi(n+1))$ and a common odd
divisor $G=X^{\delta+o(1)}$ of all entries of all pairs. The exact
two-step and three-step returns and the strict-drop alternative of
that note follow with the enlarged range. We still do not force a
strict drop.

The analytic estimate below is unconditional. It treats CRT signs
chosen separately on the prime factors of the modulus. We use the
dispersion argument for Type II sums in
[D.H.J. Polymath, Sections 5.3–5.4](https://arxiv.org/pdf/1402.0811#page=45).
Here the two factors of the convolution are balanced. We remove small
conductors on only one part of each modulus. This gives exact
cancellation of the zero frequency for small overlaps and allows a
power saving without a Siegel–Walfisz assumption on the factors.

## 1. Projection on the smaller part of the modulus

Write $e_q(z)=\exp(2\pi i z/q)$. Let $MN\asymp X$ with
$M,N=X^{1/2+o(1)}$, and take $|\alpha_m|,|\beta_n|\le X^{o(1)}$
supported on $m\asymp M,n\asymp N$. Take dyadic
$r\asymp R,s\asymp S$ with $(r,s)=1$ and $s$ squarefree.
Fix a unit $a_r$ modulo $r$ and arbitrary units $b_{r,s}$ modulo $s$.
For a fixed $\xi>0$ and unit $b$ put
$$
 F_{s,b}(x)=1_{x\equiv b\pmod s}
 -\frac{1_{(x,s)=1}}{\varphi(s)}
 \sum_{\substack{f\mid s\\f\le X^\xi}}
             \sum_{\chi\bmod f}^{*}\chi(x\bar b),
$$
where the star means primitive characters, including conductor one.
Suppose for a fixed $\eta>0$ that
$$
 X^\eta\le R\le X^{-\eta}\min(M,N),\quad
 S^3 R^{5/4}\le X^{-\eta}M\sqrt N,\quad
 S^2\sqrt R\le X^{-\eta}M.                                  \tag{1}
$$
Then for some $\gamma>0$ depending only on $\eta,\xi$,
$$
 \sum_{r,s}\left|\sum_{m,n}\alpha_m\beta_n
    1_{mn\equiv a_r\pmod r} F_{s,b_{r,s}}(mn)\right|
                  \ll X^{1-\gamma}.                          \tag{2}
$$
The sum may be restricted arbitrarily. We can allow $X^{o(1)}$
possible $a_r$ per $r$ and $X^{o(1)}$ repetitions of each $(r,s)$
by numbering the choices and applying (2) separately at each index.

Two facts about $F$ will be useful. It sums to zero over each
residue class modulo each $g\mid s$ with $g\le X^\xi$, by orthogonality
on the units modulo $g$, since every character induced from this
group has been subtracted. Also
$$
                  \sum_{z\bmod s}|F_{s,b}(z)|\le 1+\tau(s)^2.
$$
Indeed on units the primitive sum modulo $f$ equals
$\sum_{d\mid f}\mu(f/d)\varphi(d)1_{z\equiv b\pmod d}$.
Each $d$ costs one after summing on the units and normalizing.

## 2. The zero frequency

Insert weights $|\lambda_{r,s}|\le1$ to remove the absolute values
in (2), and choose a nonnegative smooth compactly supported function
$\psi$ majorizing one on the scaled support of $\alpha$. By
Cauchy–Schwarz in $r,m$ the square of the sum is at most
$X^{o(1)}RM\Sigma$, where
$$
 \Sigma=\sum_{r,m}\psi(m/M)
   \left|\sum_{s,n}\lambda_{r,s}\beta_n
       1_{mn\equiv a_r\pmod r} F_{s,b_{r,s}}(mn)\right|^2.
$$
We seek a power saving over $MN^2/R$.

In the expansion the two $n$ variables must be $n_1=n$ and
$n_2=n+l r$ with $|l|\ll N/R$, including zero. Put
$g=(s_1,s_2), D=[s_1,s_2]$. Expand each $F$ over its unit residues
$z_i\bmod s_i$. We need $(n,r)=(n_i,s_i)=1$ and
$$
                  z_1(n+l r)\equiv z_2 n\pmod g.               \tag{3}
$$
Then $m\equiv a_r\bar n\pmod r$ and
$m\equiv m_0\pmod D$, the latter combining
$m\equiv z_i\overline{n_i}\pmod {s_i}$. Poisson summation over
this one progression gives
$$
 \frac M{rD}\sum_{h\in\mathbb Z}
  \widehat\psi\left(\frac{Mh}{rD}\right)
  e_r(a_r h\overline{Dn})e_D(hm_0\bar r).                     \tag{4}
$$

When $h=0$ and $g\le X^\xi$, the $z_1$ sum vanishes by (3).
Otherwise, for fixed $n,z_1,z_2$ the condition (3) fixes $l$
modulo $g$. Use absolute values, the two bounds for the sums of
$|F|$, at most $O(S^2/g^2)$ pairs of moduli with this gcd, and
$D\asymp S^2/g$. The entire zero frequency is bounded by
$$
 X^{o(1)}MN\sum_{X^\xi<g\ll S}\frac1g
  \left(1+\frac N{Rg}\right)
 \ll X^{o(1)} MN\left(1+\frac N{R X^\xi}\right).
$$
This saves a fixed power as required.

## 3. Completing the second moment in the other variable

Group $D\asymp E$ dyadically. For sufficiently small fixed
$\zeta>0$ keep only $0<|h|\le H=X^\zeta RE/M$ in (4).
Rapid decay gives arbitrarily small total power errors, and blocks
with $H<1$ have no terms. For fixed $r,l,E$, factor out $M/(RE)$.
What remains is a sum over $n\asymp N$ with common weights
$\beta_n\overline{\beta_{n+lr}}$. For each $D,h$ the summand,
apart from these weights, is a linear combination of functions
$$
 1_{(n,r)=1}\,e_r(a_r h\overline{Dn})\,
 1_{(n_1,s_1)=(n_2,s_2)=1}\,1_{\text{(3)}}\, e_D(hm_0\bar r),
                                                               \tag{5}
$$
defined to vanish if the unit or compatibility tests fail.
The sum of the absolute coefficients is $X^{o(1)}$, since
$s_1,s_2\mid D$ and each $F$ has that bound in $\ell^1$.
The coefficients are independent of $n$.

Apply Cauchy–Schwarz in $n$ and expand the unweighted square
over a single interval containing the support of $\beta_n$.
For (5) and a conjugate copy with $D',h'$ the correlation sum
is at most
$$
 X^{o(1)}\left(
 E\sqrt R\sqrt{(h,D)(h',D')}
       +\frac N R(hD'-h'D,r)\right).                          \tag{6}
$$
To prove this, use completion modulo $r t_0$,
$t_0=[D,D']$. The factor at $r$ is the reciprocal phase with
coefficient $A=a_r(h\bar D-h'\overline{D'})$. The zero harmonic
is bounded by $O(N/(r t_0))$ times $t_0(A,r)$ by the Ramanujan
sum at $r$, giving the second term. At nonzero harmonic $b$ the
complete sum at $r$ is at most
$X^{o(1)}\sqrt{r(b,r)}$ by the
[Kloosterman bound, equation (1)](https://arxiv.org/pdf/1103.2879#page=3).
CRT rescalings of $b$ are by units.

At a prime $p\mid(D,D')$ use the trivial bound $p$. At a
prime $p\mid D$, $p\nmid D'$, if $p$ divides both $s_i$,
(3) either forces at most one value of $n$ modulo $p$ or
holds identically. In the latter case $z_1=z_2$ and $l r=0$
modulo $p$, so there is just one reciprocal phase on the units.
When $p$ divides only one $s_i$ we also have one reciprocal
phase, possibly shifted by $l r$. In either case its coefficient
is $h$ times a unit, giving the bound $2\sqrt{p(h,p)}$ by the
same Kloosterman estimate. Use the analogous bound for $D'$.
Squarefreeness and $t_0(D,D')=DD'$ give the total bound at $t_0$
$$
                 X^{o(1)}E\sqrt{(h,D)(h',D')}.
$$
The normalized interval coefficients are $O(1/|b|)$ for
$0<|b|\le r t_0/2$. Summation costs $X^{o(1)}$ since
$\sum_{1\le b\le r t_0/2}(b,r)^{1/2}/b\ll X^{o(1)}$.
This proves (6).

The two needed averages are
$$
 \sum_{D,h}\sqrt{(h,D)}\ll EH,\qquad
 \sum_{D,h,D',h'}(hD'-h'D,r)\ll X^{o(1)} EH(EH+R).
$$
For the first sum over common divisors, using
$\sum_{d\ge1}d^{-3/2}<\infty$. For the second fix $h,D'$ and
the difference $j=hD'-h'D$. The nonzero integer $hD'-j=h'D$
has $X^{o(1)}$ factorizations and
$\sum_{|j|\ll EH}(j,r)\ll X^{o(1)}(EH+R)$, including $j=0$.

It follows from Cauchy–Schwarz and (6) that the contribution for
fixed $r,l,E$ is at most
$$
 X^{o(1)}\frac M{RE}NEH
 \left(\frac{E\sqrt R}N+\frac1R+\frac1{EH}\right)^{1/2}.
$$
There are $O(N)$ pairs $r,l$, and $E\ll S^2$. The nonzero
frequencies thus contribute at most
$$
 X^{\zeta+o(1)}N^2\left(
 \frac{S^3R^{1/4}}{\sqrt N}+\frac{S^2}{\sqrt R}
               +\sqrt{\frac M R}\right).
$$
Taking $\zeta<\eta/4$ gives the required saving by (1).
This proves (2).

## 4. Application to the two outer divisors

It suffices to cover $1/4\le\delta<13/48$. Write
$\kappa=13/48-\delta$ and fix $0<t<\kappa/4$ as small as
needed for the desired sample size. Follow
[Section 2 of dilated matching](dilated-matching.md#2-smooth-factors-on-both-sides-of-one-smooth-product)
with **unequal** exponents $1/2-t$ and $1/2$ for the product sets
$\mathcal U,\mathcal V$, respectively. Thus
$U=X^{1/2-t+o(1)}$, $V=X^{1/2+o(1)}$ and $T=5X/(UV)$.
All other requirements, including the disjoint prime pools, remain
unchanged. In particular the asserted main term $Z$ in (3) there
has the same lower bound.

Use $m=uw$, $n=v$ in (2), with the letter $n$ here local to
the analytic estimate. The weights are bounded by $\tau(m)$ and
one respectively. We have $M=UT,N=V$. Treat either the basic CRT
system or the same system with an extra odd prime $\ell\le X^\tau$
on either prescribed cofactor, for $0<\tau\le\kappa/8$.
With the same omissions as in
[Section 3](dilated-matching.md#3-distribution-for-an-arbitrary-residue)
the retained $u,v$ are units at all relevant moduli
$q=4cd'$ or $4cd'\ell$, and the retained sets are independent of
the pair $c,d'$.

Split $q=rs$ with $r$ containing $4$ and the whole power of $\ell$
if present. Insert successively the remaining prime factors, of
polylogarithmic size, until $r\ge X^{1/2-\kappa}$.
Thus $(r,s)=1$, $s$ is squarefree and on dyadic pieces
$$
 R=X^{1/2-\kappa+o(1)},\qquad
 S\le X^{2\delta-1/2+\kappa+\tau+o(1)}.
$$
The excess exponent of $S^3 R^{5/4}$ over $M\sqrt N$
is at most $-17\kappa/4+3\tau+o(1)$.
The other inequalities of (1) also hold with $\eta=\kappa/3$.
Each modulus occurs $X^{o(1)}$ times by the divisor bound.
For each $r$ its possible residues number at most $2^{\omega(r)}$,
since each odd prime power carries one of the two signs and the
class at four is fixed.

Apply (2) with $\xi=t/10$ to replace the class at $s$ by its
small-conductor projection, at a total cost $O(X^{1-\gamma})$.
Expand the class at $r$ fully in multiplicative characters.
The resulting characters modulo $q$ have conductor at most
$rX^\xi\le X^{1/2-\kappa/2}$. The principal terms are exactly
the same as for a full expansion. They give $Z$ in the basic
case and at most $Z/\ell$ with the extra condition, up to
$O(X^{1-t+o(1)})$ from counting $w$ coprime to $q$.

For nonprincipal conductors at most $X^\xi$, complete periods in
$w$ give $O(X^{1-t+3\xi+o(1)})$ in total as in Section 3 there.
For dyadic conductors $J<f\le2J$ above this cutoff, bound the $w$
sum trivially. The sums over $u,v$ are primitive sums, as all
retained products are units. Each primitive character receives
total weight $\le X^{o(1)}/f$ by summing $1/\varphi(q)$ over
multiples of $f$ with the stated multiplicities. Cauchy–Schwarz
and the [multiplicative large sieve](shifted-large-sieve.md)
give the bound
$$
 X^{o(1)}\frac TJ\sqrt{(U+J^2)U(V+J^2)V}
 \ll X^{1+o(1)}
 \left(\frac1J+\frac1{\sqrt U}+\frac1{\sqrt V}
                         +\frac J{\sqrt{UV}}\right).
$$
This saves a fixed power in the entire range.

After reducing $\gamma$ if necessary all errors are
$O(X^{1-\gamma})$ with $\gamma$ independent of $A$ and
$0<\tau\le\kappa/8$. Take $\tau<\gamma/4$, then $A$ sufficiently
large. The estimates now give exactly the hypotheses of
[Section 4 of dilated matching](dilated-matching.md#4-keeping-enough-distinct-pairs).
In particular the sum of the extra-prime errors is negligible
against $Z$ and fixing one middle totient costs at most
$X^{t+o(1)}$. Its injectivity proof uses $2-2\delta>1$, still
valid here. Taking $t$ arbitrarily small proves the stated
extension.
