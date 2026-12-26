# Uniform power saving for smooth alternating sums

The [smooth alternating estimate](paired-smooth-alternating.md) gives
power savings in mean square over starts. A reciprocal exponential
sum gives a power saving **at every start**. This estimate is unconditional
for the omitted sums. We transfer it to the centered integer labels
under rationality or local avoidance. It does not settle irrationality.

## 1. Statement

Use $X,m,P,\Pi,G,H,V,n,j,D_k$ from the
[disjoint progression](paired-disjoint.md), with the same strict pair.
Put $h=6H=X^{\rho+o(1)}$, $\rho=.1/\ln 2$. Take the original
$N=\lfloor X^{.8}\rfloor$ or more generally $N=\lfloor X^\theta\rfloor$
with $3/4<\theta<1-\rho$. Let $W$ be a fixed $C^2$ function compactly
supported in $(1,2)$. Keep the notation
$$
 \begin{aligned}
 E_r &=(D_m(2r)-D_\infty(2r))-(D_m(i)-D_\infty(i)),\\
 R_r &=\operatorname{center}_{2^m}\big(2^m(D_m(2r)-D_m(i))\big),\\
 A_W(Y)&=\sum_{N\le r<2N}(-1)^r W(r/N)Y_r,
 \end{aligned}
$$
where $i=0,1$ and the centered interval is $[-2^{m-1},2^{m-1})$.

**Theorem.** Uniformly in the allowed parameters, with $W,\theta$ fixed,
$$
 |A_W(E)|\le X^{-\sigma+o(1)},\qquad
 \sigma=\min\left(\theta-\frac34,\frac{1-\rho-\theta}{2}\right).    \tag{1}
$$
At $\theta=.8$ this gives $\sigma=.0278652\ldots$, in particular
$|A_W(E)|\ll X^{-.027}$. Within (1) the best exponent is
$(1/4-\rho)/3=.03524\ldots$, at $\theta=3/4+(1/4-\rho)/3$.

If $S$ is rational the same bound holds for $A_W(R/2^m)$ at all
sufficiently large scales. In fact $R_r/2^m=E_r$ since the infinite
differences agree modulo one, and the uniform truncation bound gives
$|E_r|<1/2$. If the five weights avoid forbidden outputs from each
involved start through $m+2$ further times, the same conclusion
holds with error $O(N8^{-m})$ in the sum, by the
[local estimate](paired-smooth-alternating.md#1-bounds).
The normalization by $2^m$ matters. The estimate still allows large
sums of the integer labels.

## 2. Reduction to a reciprocal phase

The reference term has weight sum $O_W(N^{-1})$ by taking two finite
differences. The remaining terms involve slots of the form
$$
 a+hr,\qquad
 a=3n-3+j+m+\ell+sG+3tH,\quad 1\le\ell\le 3m,\quad s,t\in\{0,1\},
$$
with coefficients $\pm 2^{-\ell}$ on $V(a+hr)/2^m$. The tail
$\ell>3m$ costs $O(N2^{-3m})$ by $V(v)\le v$. For the slots retained,
$2X<a\le a+hr<4X$.

Absorb $p_*$ into the small factors as in the
[linear expansion](paired-alternating.md#2-linear-expansion).
Indeed for $v=a+hr$ let
$F=\prod_{p\mid h,\ p\mid a}(1-1/p)$. Then
$$
 \varphi(v)=vF\sum_{\substack{d\mid v\\(d,h)=1}}\frac{\mu(d)}d .
$$
By $V(v)=vF_P(v)-\mathbf1_{(v,\Pi)=1}-\varphi(v)$ the terms outside
the $d>1$ sum are affine in $r$. After normalizing by $2^m$ they
have bounded size and cost $O_W(N^{-1})$ under the alternating weight.
We may add $d=1$ to the remaining sum at the same cost. Thus it
suffices to estimate
$$
 \sum_{\substack{d\le 4X\\(d,h)=1}}\frac{\mu(d)}d
     \sum_{r\in\mathbb Z}(-1)^r w(r/N)\mathbf1_{d\mid a+hr},
 \qquad w(y)=W(y)(a+hNy)/2^m .                                    \tag{2}
$$
The functions $w$ have uniformly bounded $C^2$ norm and common compact
support in $(1,2)$.

Write $e(x)=\exp(2\pi i x)$ and
$\widehat w(\xi)=\int_{\mathbb R}w(y)e(-\xi y)\,dy$.
Every $d$ in (2) is odd. Choose $t_d\equiv-a\overline{2h}\pmod d$,
where a bar means the inverse modulo the denominator in question.
Then $r=2t_d+du$ for $u\in\mathbb Z$ and $(-1)^r=(-1)^u$.
Poisson summation in $u$ gives (2) as
$$
 \sum_{\substack{d\le 4X\\(d,h)=1}}\frac{\mu(d)N}{d^2}
    \sum_{k\ {\rm odd}}
      \widehat w\left(\frac{kN}{2d}\right)
       e\left(\frac{ka\bar d}{2h}-\frac{ka}{2hd}\right).            \tag{3}
$$
Here $e(kt_d/d)$ was rewritten by
$\overline{2h}/d+\bar d/(2h)\equiv1/(2hd)\pmod1$, valid also for $d=1$
with zero as the residue modulo one. Both $\widehat w$ and its first
derivative are $O_W((1+|\xi|)^{-2})$ by two integrations by parts,
applied to $w$ and $y w(y)$. In particular the series in (3) converge
absolutely at each $X$.

## 3. A bound with arbitrary periodic coefficients

Fix $\epsilon>0$ small. Let $D\ge X^{3/4+\epsilon}$, $D\le 4X$ and
let $b$ have period $2h$ with $|b|\le1$. Suppose $A\ne0$ and
$T=|A|/D$ satisfies $hT\le X^{1/4-\epsilon}$. For every subinterval
$I$ of $[D,2D]$ we have
$$
 \left|\sum_{d\in I}\mu(d)b(d)e(A/d)\right|
                      \le D X^{o(1)}T^{-1/2}.                    \tag{4}
$$
For $T\le1$ the trivial bound suffices.

Write $\mu_0,\mu_1$ for the restrictions of $\mu$ to integers at most
$z=X^{1/4}$ and larger than $z$ respectively. With $*$ denoting
Dirichlet convolution and $\mathbf1$ the constant function one,
$$
    \mu=2\mu_0-\mu_0*\mu_0*\mathbf1+\mu_1*(\mu_1*\mathbf1).
$$
This follows by expanding $(\mu-\mu_0)*(\mu-\mu_0)*\mathbf1$
and using $\mu*\mathbf1=\mathbf1_{n=1}$. The first term is absent
from $I$.

For the second term fix $s,t\le z$. The remaining variable $l$
lies in an interval in $[L,2L]$ with $L=D/(st)>z$.
On each class of $l$ modulo $2h$ the factor $b(stl)$ is constant.
The phase $A/(stl)$ has monotone derivative in the progression index,
of absolute size $\asymp hT/L$ and hence less than $1/2$.
The first derivative estimate bounds this class sum by $O(L/(hT))$.
For clarity, a monotone derivative of fixed sign and magnitude in
$[\lambda,1/2]$ gives $O(1/\lambda)$ by telescoping the successive
differences of the exponential against $1/(e(\Delta f)-1)$.
The increments $\Delta f$ are monotone in the same range, and this
factor has size and total variation $O(1/\lambda)$. Endpoints cost
$O(1)$. Summing the class bounds and then summing over $s,t$ costs
$O(D(\ln X)^2/T)$.

For the last convolution use dyadic intervals $u\asymp U$, $v\asymp V$
with $u,v>z$, $U,V\gg z$, $UV\asymp D$. The sum on each block has
coefficients $\alpha_u=\mu_1(u)$ and $\beta_v=(\mu_1*\mathbf1)(v)$
of size $X^{o(1)}$ by the divisor bound. Apply Cauchy–Schwarz in
$u$, then expand the square of the $v$ sum. The square of the block
sum is at most
$$
 U X^{o(1)}\sum_{v,v'}\left|
   \sum_{u\in J(v,v')} b(uv)\overline{b(uv')}
        e\left(\frac A u\left(\frac1v-\frac1{v'}\right)\right)
                         \right|,
$$
where $J(v,v')$ is the common interval enforcing $uv,uv'\in I$
and the restrictions on $u$. Here the bar on $b$ denotes complex
conjugation. For $v\ne v'$ split the inner sum into classes of $u$
modulo $2h$. The derivative in the progression index now has size
$\asymp hT|v-v'|/(UV)$ and is again below $1/2$. The same argument
and the trivial bound give
$$
             \ll U\min\left(1,\frac{V}{T|v-v'|}\right)
$$
for the inner sum, with $O(U)$ on the diagonal. The sum of these
bounds over $v,v'$ is $O(UV+UV^2\ln X/T)$. Since $T\ll V$,
taking square roots and summing over the $O((\ln X)^2)$ blocks
proves (4).

## 4. Summing the frequencies

Take $d\in[D,2D)$ in (3) with dyadic $D$, cutting off at $4X$.
Group odd $k$ by dyadic bands $L\le |k|N/D<2L$ for all integer powers
of two $L$. Each nonempty band has $O(LD/N)$ frequencies and
$D>N/(2L)$. Choose a fixed $0<\delta<\theta-3/4$.

When $L>X^\delta$, the bound on $\widehat w$ gives total absolute
cost $O(1/L)$ per band at each $D$, so these terms cost
$O(X^{-\delta}\ln X)$ in all. For $L\le X^\delta$ use
$$
 b(d)=\mathbf1_{(d,2h)=1} e(ka\bar d/(2h)),\qquad
 A=-ka/(2h),\qquad T\asymp LX/(hN),
$$
setting $b$ to zero when the inverse does not exist. Now
$D\gg X^{\theta-\delta}$ and $hT\ll X^{1-\theta+\delta}$, so (4)
applies with some fixed $\epsilon>0$. For each $k$ the weight
$N d^{-2}\widehat w(kN/(2d))$ has supremum plus total variation
on the block at most
$$
                    \ll (N/D^2)\min(1,L^{-1})
$$
by the bounds on $\widehat w,\widehat w'$. Partial summation using
(4) gives a total over this band of at most
$$
 \begin{aligned}
 &\ll X^{o(1)}
       \frac{LD}{N}\frac{N}{D^2}\min(1,L^{-1})
       \frac D{\sqrt T}\\
 &\ll X^{o(1)}\sqrt{hN/X}\min(\sqrt L,1/\sqrt L).
 \end{aligned}
$$
Summing geometrically over $L$ and over $O(\ln X)$ blocks gives
$X^{o(1)}\sqrt{hN/X}$. The sum of this bound and the high-frequency
cost proves (1) by taking $\delta$ arbitrarily close to $\theta-3/4$.

## 5. Shorter progressions and a larger exponent

One can use a longer variable in the bilinear sum and take a second
derivative where the first derivative is too large. For
$$
           (1+\rho)/2<\theta<1-\rho
$$
the bound in (1) holds with
$$
 \sigma=\min\left(\frac{\theta-(1+\rho)/2}{3},
                        \frac{1-\rho-\theta}{2}\right).            \tag{5}
$$
This works down to $\theta>.57213475\ldots$ and gives the same exponent
as (1) at $\theta=.8$. The best exponent in (5) is
$(1-3\rho)/10=.056719\ldots$, at $\theta=(4-2\rho)/5=.742292\ldots$.

Here are details. Let $c$ be bounded by one with period $2h$,
$J\subset[U,2U]$ an interval, $B\ne0$ and $Z=|B|/U$. We use
$$
 \left|\sum_{u\in J}c(u)e(B/u)\right|
    \ll U\left(\min(1,1/Z)+\frac{h\sqrt Z}U\right).                \tag{6}
$$
The case $Z\le1$ is trivial. On a class modulo $2h$, put $Y=U/(2h)$.
The first and second derivatives in the progression index have
magnitudes comparable to $Z/Y$ and $Z/Y^2$. When $Z/Y$ is sufficiently
small the first derivative argument of Section 3 applies. Otherwise
it suffices to bound each class by $O(\sqrt Z)$ if $Y\ge1$.
For $Y<1$ the trivial bound for the whole interval suffices in (6).
If $\sqrt Z/Y\ge1/4$ use the length bound. In the remaining case set
$\lambda=\sqrt Z/Y$. The first derivative approaches within
$\lambda$ of at most $O(1+Z/Y)$ integers. For each, the corresponding
interval has length $O(\lambda Y^2/Z)=O(1/\lambda)$ by the second
derivative bound. These intervals cost $O((1+Z/Y)/\lambda)$ in total.
On each remaining interval subtract a linear phase of integer slope
and use the first derivative estimate, splitting at half-integers
of the derivative if needed. The total is again
$O((1+Z/Y)/\lambda)=O(\sqrt Z)$ since $Z/Y$ is bounded below.
This proves (6).

In Section 3 change the cutoff to $z=D^{1/4}$. The free variable for
the second convolution now has length parameter at least $\sqrt D$.
For the last convolution interchange the two variables when necessary
so $U\gg\sqrt D$ and $V\gg D^{1/4}$. Both coefficients are bounded by
$X^{o(1)}$. In the expanded square use (6) with
$Z\asymp T|v-v'|/V$ off the diagonal. This gives, instead of (4),
$$
 \left|\sum_{d\in I}\mu(d)b(d)e(A/d)\right|
   \le D X^{o(1)}
      \left(T^{-1/2}+D^{-1/8}
                        +\left(\frac{h\sqrt T}{\sqrt D}\right)^{1/2}\right).
                                                                    \tag{7}
$$
Indeed the diagonal gives a relative cost $1/V$ before the square
root, the first term of (6) costs $O((\ln X)/T)$, and the other term
costs $O(h\sqrt T/U)$. The free variable estimate in the second
convolution is sufficient by (6) directly, using the trivial bound if
the bracket in (7) exceeds one.

Set $\delta=(\theta-(1+\rho)/2)/3$ and repeat Section 4. For
$L\le X^\delta$ multiply the bracket in (7) by $\min(L,1)$.
Using $D\gg N/L$ gives a total bound over the bands and the high
frequencies of
$$
 X^{o(1)}\left(
       \sqrt{hN/X}+(X^\delta/N)^{1/8}
         +X^{\delta/2}(hX)^{1/4}/\sqrt N+X^{-\delta}\right).
$$
Here $\delta\le\theta/9$ because $\theta<1-\rho$ and $\rho>1/7$.
This gives (5).

## 6. A power saving for every fixed $\theta>2\rho$ in range

For each fixed $2\rho<\theta<1-\rho$ there is a $\sigma>0$
such that the bound in (1) holds with that exponent. This includes
$N=\lfloor X^{.3}\rfloor$. We give the argument without optimizing
the smaller exponents.

We first record a differencing estimate. With the notation of (6)
and $Y=U/(2h)$, fix an integer $k\ge1$ and a constant $\eta>0$.
If
$$
        Y\ge X^\eta,\qquad X^\eta\le Z\le Y^k X^{-\eta},
$$
then the sum in (6) is $O(UX^{-c})$ for some $c=c(k,\eta)>0$.
To see this, split into classes and write $f$ for the phase as a
function of the progression index. The interval has length $O(Y)$.
The derivatives of orders $1\le j\le k+1$ have fixed signs and
magnitudes comparable to $Z/Y^j$. We prove the class estimate
$O(YX^{-c})$ for this more general derivative condition, allowing
fixed comparison constants.

For $k=1$ use the first derivative estimate. For $k\ge2$ this also
suffices if $Z\le YX^{-\eta/8}$. Otherwise set
$$
           K=\left\lfloor X^{-\eta/4}\min(Y,Y^k/Z)\right\rfloor
                          \gg X^{3\eta/4}.
$$
Extending the summands by zero and applying Cauchy–Schwarz to the
average of their first $K$ translates bounds the square of the class
sum by
$$
       O\left(\frac{Y^2}{K}
             +\frac{Y}{K}\sum_{s=1}^{K-1}
                 \left|\sum_x e(f(x+s)-f(x))\right|\right).
$$
The inner sum uses the common interval of the two translates.
For $s<KX^{-\eta/8}$ use the trivial bound. On the rest the new
phase has derivatives of orders $1$ through $k$ with fixed signs
and magnitudes comparable to $Z'/Y^j$ in order $j$, where
$Z'=Zs/Y$. This follows by integrating the derivative of order
$j+1$. We have
$$
      X^{\eta/4}\le Z'\le Y^{k-1}X^{-\eta/4}.
$$
For the lower bound use
$Z'\gg X^{-3\eta/8}\min(Z,Y^{k-1})$ and $Z>YX^{-\eta/8}$.
Induction with $k-1,\eta/4$ gives a power saving on those sums,
which proves the claim after taking square roots.

Now fix $0<\delta<\min(\theta-2\rho,1-\rho-\theta)/4$.
For $L\le X^\delta$ we still have $D\gg NX^{-\delta}$.
The bands $L<X^{-\delta}$ cost $O(X^{-\delta}\ln X)$ by their
absolute bound $O(L)$ per $D$. In the remaining bands
$X^{-\delta}\le L\le X^\delta$ we have
$$
       X^{1-\rho-\theta-\delta+o(1)}\ll T
                     \ll X^{1-\rho-\theta+\delta+o(1)}.
$$
Use the decomposition from Section 5. In both applications the
variable being summed has length parameter $U\gg\sqrt D$, so
$Y\gg X^{(\theta-\delta)/2-\rho+o(1)}$. In the bilinear square discard
$|v-v'|\le VX^{-\delta}$ by the trivial bound, costing a relative
$O(X^{-\delta}+1/V)$ before taking a square root. Elsewhere
$Z\gg TX^{-\delta}$ and $Z\ll T$. For the free variable $Z\asymp T$.
Thus $Y$ and $Z$ are bounded below by fixed positive powers of $X$
and $Z$ is bounded above by a fixed power. Choosing $\eta>0$ small
and then $k$ large makes the differencing estimate applicable
uniformly. We obtain $O(D X^{-c'})$ in place of (7) for some
$c'>0$. As in Section 4 the cost of a band is then
$O(\min(L,1)X^{-c'})$, and summing the bands preserves a power
saving. This concludes the proof.
