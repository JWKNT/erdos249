# Predicting the error of a fixed two-factor formula

We determine how often a predictor must fail on the error of the
[two-factor Möbius formula](paired-mobius-error.md). Its information is
the full prime-power record through a chosen bound, a residue class
and a coarse location. The result also applies to predicting just
whether the error is zero. At the full Möbius cutoff it gives a
correction to the original paired estimate, allowing a substantially
smaller cutoff on a set of density one.

## 1. Result

Use Dirichlet convolution, write $\mathbf1$ for the constant one
and put $m=\lfloor\log_2 X\rfloor+1$. Let
$$
 (\ln m)^2\le r=o(\ln X),\qquad
 Y=\sqrt X e^{-r/2},\qquad M=\mu\mathbf1_{[1,Y]},\qquad
 F_Y=(2M-M*M*\mathbf1)*\mathrm{id},\qquad
 \Delta_Y=\varphi-F_Y .
$$
Here $\mathrm{id}(n)=n$. For integer $X\le n<2X$ observe
$$
 \frac r2\le w\le\frac{\ln X}{10},\qquad
 Z=\sqrt X e^{-w},\qquad
 D=\prod_{p\le Z}p^{v_p(n)}.
$$
Thus $D$ gives every valuation through $Z$, including zeros.
Fix $B\ge2$. Given $D$, the predictor may choose $1\le q,N\le m^B$
integral, then observe
$$
             n\bmod q,\qquad \lfloor Nn/X\rfloor .
$$
All choices may also depend on the public parameters $X,r,w$.

Write
$$
 \delta=1-\frac{1+\ln\ln 2}{\ln 2},\qquad
 f(v)=v^{-\delta}(\ln v)^{-3/2}\quad(v\ge2),\qquad
 E=\left(\frac w{\ln X}\right)^2 f(2+w/r).
$$
**Theorem.** The minimum number of errors in predicting $\Delta_Y(n)$
is $\asymp_B XE$. The same order holds for either of these losses.

* Count only errors of absolute size at least $e^{r/12}$.
* Predict the bit $\mathbf1_{\Delta_Y(n)\ne0}$ and count incorrect bits.

For $w\ge4r$ the predictor can also be told every prime factor except
the largest two, counted with multiplicity, before choosing $q,N$.
At $Z=Y$ the same orders hold even when only $D$ is available.
[Section 7](#7-the-leading-constant-at-the-full-cutoff) gives the
leading constants there.

For example, if $Z=X^{1/2-\epsilon}$ with any fixed
$0<\epsilon\le.1$, these errors have the same order as the number of
nonzero values of $\Delta_Y$ in [the original estimate](paired-mobius-error.md#6-the-full-logarithmic-factor).
At $Z=Y$ the fraction of errors drops to order $(r/\ln X)^2$.
The lower bound is for the specified observations. Access to the
whole integer $n$ can reveal more.

## 2. An upper bound using at most two Möbius factors

Write $M_u=\mu\mathbf1_{[1,u]}$ even for $0<u<1$ and
$A_u=\mu*\mathbf1-M_u*\mathbf1$. Then
$$
 A_u(l)=\sum_{\substack{d\mid l\\d>u}}\mu(d),\qquad
 \Delta_Y=A_Y*A_Y*\varphi.
$$
In particular $F_Y(l)=\varphi(l)$ through $Y^2$.
A nonzero error at $n$ requires a divisor in $(Y,2X/Y)$.

There are at most two prime factors above $Z$, with multiplicity.
Choose $q=1$, $N=m^2$ and put $n_0=X\lfloor Nn/X\rfloor/N$.
Our rule has the following cases.

* If $D\le Y$, predict zero.
* If $Y<D<X$, put $u=YD/n_0$ and predict
$$
 -2(A_u*A_Y*\varphi)(D)
   =-2\left[F_Y(D)-\big((M_u+M_Y-M_u*M_Y*\mathbf1)*\mathrm{id}\big)(D)\right].
                                                               \tag{1}
$$
* If $D\ge X$, then $D=n$. Take the least prime $p\mid D$ exceeding
$4e^r$, with $p^a\parallel D$. Predict
$p^{a-1}(p-1)F_Y(D/p^a)-F_Y(D)$. If no such prime exists, predict zero.

In the middle case $D\le 2X/Z<Y^2$ and $u\le Y$, proving the
displayed equality by expansion. The last case with $p$ available is
exact by multiplicativity since $D/p^a<Y^2$. These computations
use at most two Möbius factors in each term, with the additional
choice of one prime and its explicit prime-power factor in the last
case. When every prime of $n$ is at most $4e^r$, the last case may
fail. Such integers have frequency $O((r/\ln X)^2)$. Indeed the
second moment of
$\sum_{p\le4e^r}\sum_{j\ge1,\ p^j\mid n}\ln p$
is $O(r^2)$. Distinct primes contribute
$O((\sum_{p\le4e^r}\ln p/(p-1))^2)$, and equal primes contribute
$O(\sum_{p\le4e^r}(\ln p)^2/p)$ by summing $p^{-\max(i,j)}$.
On the exceptional integers this sum of logarithms is at least
$\ln X$. The resulting frequency is $O(E)$ since
$v^2 f(2+v)$ is bounded below for $v\ge1/2$.

For exactly one hidden prime $P$, write $n=DP$. The exact identity is
$$
             \Delta_Y(n)=-2(A_{Y/P}*A_Y*\varphi)(D).           \tag{2}
$$
Indeed in $A_Y*A_Y*\varphi$ the prime $P$ must occur in one of the
two $A_Y$ factors since $D<Y^2$. If the corresponding argument is $Pl$,
then $l<D/Y<Y$ and $A_Y(Pl)=-A_{Y/P}(l)$ since $P\nmid D$.
Thus when $D\le Y$ the error vanishes, and otherwise (1) can differ
from (2) only if some divisor $b\mid D$ has $Y/P<b\le YD/n_0$.
Then $bP\mid n$ and $Y<bP\le Y(1+1/N)$. Counting multiples gives
$O(X/N+X/Y)=O(XE)$ such integers. When $Z=Y$, use $u=1/2$ in (1)
without any cell, since then $Y/P<1$.

## 3. Two hidden primes

Write $n=DPQ$ with $P,Q>Z$, possibly equal. Here
$D\le2e^{2w}<Y$ and $PQ>2X/Y$. If $\Delta_Y(n)\ne0$ then a divisor
in $(Y,2X/Y)$ must have the form $Pd$ or $Qd$ with $d\mid D$.
Define $L(D)$ as the length of the union
$$
       \mathcal L(D)=\bigcup_{d\mid D}[-\ln d,\,r+\ln 2-\ln d].
$$
For the first orientation $\ln(P/Y)$ lies in this union. All possible
$P$ in the union are at least $Y/D\ge X^{.29}$ eventually. Each
connected component has length at least $r$. Splitting into intervals
of logarithmic length one and using the prime counting bound gives
a total reciprocal prime sum $O(L(D)/\ln X)$. Each $P$ allows
$O(X/(DP\ln X))$ choices for $Q>Z$, by the same bound. Thus both
orientations together cost at most
$$
    \ll \frac{X}{(\ln X)^2}\sum_{D\le2e^{2w}}\frac{L(D)}D .       \tag{3}
$$

To bound the sum, use an auxiliary scale $x=e^{20w}$ and
$y=\sqrt{x}e^{-r/2}$. For each $D\le2e^{2w}$ count **all** primes
$p$ with $\ln(p/y)\in\mathcal L(D)$, then primes $l$ with
$x<Dpl\le2x$. Both primes exceed $D$ since
$p\in[y/D,2x/y]$ and $l>x/(Dp)$ give $p,l\gg e^{7w}$.
The prime number theorem on full intervals of logarithmic length one
now gives a reciprocal sum $\gg L(D)/w$ for $p$, as each component
has length at least $r\to\infty$. For each $p$ there are
$\gg x/(Dpw)$ choices for $l$. The integer $Dpl$ determines $D$
by removing its two largest prime factors, so the overcount is at most
two. Every product has a divisor in $[y,2x/y]$. Apply
[Ford, Theorem 1(v)](https://arxiv.org/pdf/math/0401223#page=5)
with arguments $2x,y/2,2x/y$. The upper endpoint lies between twice
the lower endpoint and its square, and Ford's $u$ is comparable to
$r/w$. Thus
$$
       \frac{x}{w^2}\sum_{D\le2e^{2w}}\frac{L(D)}D
                   \ll x f(2+w/r).
$$
This makes (3) $O(XE)$, completing the upper bound.

## 4. Large errors with a prescribed visible record

We construct many inputs of each of two kinds giving the same
observations. Put $v=w/r$. Use squarefree $a\le e^{w/4}$ with every
prime factor above $e^{20r}$. Write $I(a)$ for the number of divisors
$d\mid a$ such that every other divisor $d'$ has
$|\ln(d'/d)|\ge20r$. Then
$$
    \sum_a \frac{I(a)}a\gg v^2 f(2+v),\qquad
    I(a)\le1+\frac{w}{80r}.                                    \tag{4}
$$
The upper bound is by spacing. For $v$ above a sufficiently large
absolute constant the lower bound follows from
[Ford, equation (5.5)](https://arxiv.org/pdf/math/0401223#page=29)
with his $y=e^w$, $\alpha=1/4$, $g=1$ and both logarithmic widths
$20r$. Indeed $20r/\ln y=20/v$ is sufficiently small there, while
$20r\to\infty$. For bounded $v$ use $a=d=1$.

Choose an integer $e^{r/5}\le s\le e^{r/4}$ and put $D=sa$. The
two parts of $D$ are recoverable by their prime ranges. We have
$D\le e^{(r+w)/4}\le X^{.075}<Z$. Take any of the $I(a)$ divisors
$d$ in (4), and choose distinct primes $P,Q$ with
$$
           Ye^{r/4}<Pd<Ye^{r/3},\qquad X\le DPQ<2X .             \tag{5}
$$
Both primes exceed $Z$, since
$P>\sqrt X e^{-r/4-w/4}$ and
$Qa/d>Ye^{5r/12}$, giving $Q>\sqrt X e^{-r/12-w/4}$.
Indeed $w\ge r/2$ gives $r/4+w/4<w$ and $r/12+w/4<w$.
Consequently $n=DPQ$ has visible record exactly $D$, even with the
extra observations about all but the two largest factors.

As in [the isolated divisor calculation](paired-mobius-error.md#5-the-signed-error-in-these-factorizations),
$$
                     \Delta_Y(n)=2\mu(a)\varphi(s).              \tag{6}
$$
Indeed in $A_Y(u)A_Y(u')\varphi(n/(uu'))$ with $u,u'>Y$ the primes
of $aPQ$ all occur in $uu'$ since $n/(uu')\le2e^r$.
The two large primes must be in opposite factors as $D<Y$.
Orient with $u=Pd's_1$, $d'\mid a$, $s_1\mid s$. Both $Pd$ and $u$
are in $(Y,2X/Y)$, so $|\ln(d'/d)|\le r+\ln 2+\ln s<20r$.
Thus $d'=d$. Every divisor of $u$ above $Y$ contains $Pd$ since
all its prime factors from $Pd$ exceed $2e^r$. Hence
$A_Y(u)=\mu(Pd)\mathbf1_{s_1=1}$, and similarly for $u'$.
The two orientations give (6), and at most two choices of orientation
and isolated divisor can yield any one $n$. In particular
$|\Delta_Y(n)|>2e^{r/12}$ eventually, since
$\varphi(s)\ge\sqrt{s/2}$ by the prime-power formula.

## 5. Matching the observations when the error vanishes

Fix $D$ as above and the associated $q,N$. Work in each of the $N$
cells of length $X/N$ and for each unit class $b\bmod q$, requiring
$n/D\equiv b\bmod q$. This fixes the observed residue of $n$ even
when $(D,q)>1$. We use the
[Siegel–Walfisz theorem, Montgomery and Vaughan, Corollary 11.21](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf#page=25).
For $X^{.39}\le A\le 2X$, an interval in $[A,2A]$ of length
$\asymp A/N$ contains $\gg_B A/(N\varphi(q)\ln X)$ primes in any
specified unit class. Indeed both $q$ and $N$ are bounded by a
fixed power of $\ln A$, and the exponential error in that corollary
is smaller than the main term after differencing.

For (5) the reciprocal sum on $P$ is $\gg r/\ln X$ by the prime
number theorem on dyadic intervals. For each such $P$, choose $Q$
in the desired cell for $DPQ$ and the class $b/P\bmod q$.
The preceding estimate applies with $A=X/(DP)$, and removing
$Q=P$ costs at most one choice. Thus for this $D$, cell and $b$,
summing over $d$ gives at least a constant times
$$
                     \frac{Xr I(a)}{D N\varphi(q)(\ln X)^2}      \tag{7}
$$
distinct inputs with the error in (6).

For zero error first take $n'=DP'$ with a single prime $P'$ in the
desired cell for $DP'$ and class $b\bmod q$. As $D\le X^{.075}$,
we have $P'>2X/Y$. There is no divisor in $(Y,2X/Y)$.
The prime estimate supplies $\gg_B X/(DN\varphi(q)\ln X)$ inputs,
enough for (7) by the spacing bound in (4). These inputs have the
same visible $D$, residue and cell.

When $w\ge4r$, we can preserve even the record after deleting the
largest two prime factors. Use instead $n'=DP'Q'$ with primes
$$
        \sqrt X e^{-.9w}<P'<\sqrt X e^{-.8w}.
$$
Here $D\le e^{5w/16}$, so $DP'<Y$ and $Q'\ge X/(DP')>2X/Y$
eventually. Both primes exceed $Z$, all other factors are in $D$,
and again $\Delta_Y(n')=0$. The reciprocal sum on $P'$ is
$\gg w/\ln X$. Select $Q'$ in the specified cell and class
$b/P'\bmod q$ as before. The resulting count is
$\gg_B Xw/(DN\varphi(q)(\ln X)^2)$, enough for (7) since
$rI(a)\ll w$ here.

In each group the predictor gives the same output on both kinds
of inputs, so it fails on at least a constant times (7) of them,
even for the two weaker losses. Different $D$, cells and classes
$b$ give disjoint inputs. Sum over cells and classes and then over
$s,a$, using $\sum_s1/s\gg r$ and (4). This gives
$$
                  \gg_B \frac{Xr^2}{(\ln X)^2}v^2 f(2+v)=XE
$$
up to a constant depending on $B$. This proves the theorem.

## 6. Applying the correction on the original pair

Keep the original strict pair, its gap $G$ and the scan
$t=3n-3+j$ of [the two-factor estimate](paired-mobius-error.md).
Use $Z=Y$, and let $C(D)$ be the rule of Section 2 with $u=1/2$
and no cell or residue. Put
$$
   D(l)=\prod_{p\le Y}p^{v_p(l)},\qquad
   F^*(l)=F_Y(l)+C(D(l)).
$$
For all but a fraction $O(r^3/m^2+e^{-r/2})$ of the starts,
$$
 2^t(2^G-1)S\equiv
  \sum_{h=1}^{2m}2^{-h}\big(F^*(t+G+h)-F^*(t+h)\big)
                      +O(e^{-r})\pmod1 .                       \tag{8}
$$
Thus $r=o(m^{2/3})$ suffices for density one with cutoff
$Y=\sqrt X e^{-r/2}$. This uses the same two-factor formula plus
a correction chosen from the prime-power record. It allows divisibility
tests on the original large inputs. It leaves the fractional part on
the right of (8) unresolved.

To see this, the same correction works on $X\le l\le4X$.
With one prime above $Y$, $D(l)\le4X/Y<Y^2$ and (2) is exact.
With at least two such primes we have $D(l)\le4e^r<Y$, so the
correction vanishes. The frequency of this case is
$$
      \ll \left(\sum_{Y<p\le4X/Y}1/p\right)^2\ll (r/m)^2
$$
by counting multiples of prime products, including squares.
With no prime above $Y$, the second moment in Section 2 still
bounds the fraction with no available $p>4e^r$ by $O((r/m)^2)$.
Consequently the remaining error at any input is either zero or
$\Delta_Y(l)$, and the fraction of nonzero errors is $O((r/m)^2)$.
Apply the union bound to both sides through $h=\lceil4r\rceil$.
For later slots the [same absolute tail estimate](paired-mobius-error.md#3-passing-to-the-original-pair)
applies unchanged, proving (8). The sharp prediction estimate is
for one slot. Correlations among successive errors and the dyadic
weights can affect the fraction of exceptional starts in (8).

## 7. The leading constant at the full cutoff

At $Z=Y$, even allowing the adaptive choice of $q,N$ in Section 1,
the minimum number of errors in predicting $\Delta_Y(n)$ exactly or
predicting the bit $\mathbf1_{\Delta_Y(n)\ne0}$ is asymptotic to
$$
                         X\left(\frac{r}{\ln X}\right)^2 .
$$
For a fixed $0\le\theta<1$, if we count errors of absolute size at
least $e^{\theta r}$, multiply this asymptotic by $(1-\theta)^2$.
The correction $C(D)$ from Section 6 attains all these asymptotics.

First, the inputs with every prime at most $4e^r$ have frequency
$O((r/\ln X)^3)$. Use the third moment in the argument of Section 2.
For a prime repeated $j$ times, $1\le j\le3$, summing the reciprocal
of the largest of the $j$ prime powers costs $O(1/p)$ since
$\sum_{h\ge1}h^{j-1}p^{-h}\ll 1/p$. Also
$\sum_{p\le4e^r}(\ln p)^j/p\ll r^j$. Thus each partition of the
three positions by equality of primes contributes $O(r^3)$.

It remains to consider $n=DPQ$ with $P,Q>Y$, $D\le2e^r$.
The correction is zero and
$$
                \Delta_Y(n)=(2-\mathbf1_{P=Q})\varphi(D).
                                                               \tag{9}
$$
Indeed the two large primes must occur on opposite sides in
$A_Y*A_Y*\varphi$. For $l\mid D$, we have
$A_Y(Pl)=-\mathbf1_{l=1}$ and likewise for $Q$. Equal primes give
one orientation. Their total frequency is $O(1/Y)$ by counting
multiples of squares.

Fix $D\le2e^r$ and the chosen $q,N$. In each cell and unit class
$b$ of $n/D\bmod q$, there are $\gg_B X/(DN\varphi(q)\ln X)$
inputs $DP'$ giving zero error, by the single-prime construction
in Section 5. The number with two large primes in this group is
$$
                \ll_B \frac{Xr}{DN\varphi(q)(\ln X)^2}.
$$
To see this, choose $Y<P\le2X/(DY)$ and apply the same
Siegel–Walfisz estimate to $Q$ in the class $b/P$, dropping the
lower cutoff on $Q$ for this upper bound. Here $X/(DP)\ge Y/2$
and the reciprocal sum on $P$ is $O(r/\ln X)$. Thus the zero
examples outnumber all two-prime examples in every group eventually.
For either exact task the predictor must incur at least as many
errors as there are two-prime examples. For tolerance $e^{\theta r}$,
the analogous lower bound counts just those examples with
$\Delta_Y(n)>2e^{\theta r}$.

Finally let $L=\ln X$. For each $1\le D\le2e^r$, the number of
inputs with two large primes is, up to the negligible total from
squares,
$$
 \frac{2X}{DL^2}
       \big((r-\ln D)_++O(1)+o(r)\big),\qquad
                      x_+=\max(x,0).                           \tag{10}
$$
The errors inside the parentheses are uniform in $D$.
Indeed for $Y<P\le X/(DY)$ the count of $Q$ is
$(2+o(1))X/(DPL)$ since both prime ranges have logarithms
$L/2+O(r)$. The reciprocal sum of these $P$ is
$(2/L)((r-\ln D)_++o(r))$ by partial summation of the prime number
theorem. The remaining $P$ with $X/(DY)<P\le2X/(DY)$ have reciprocal
sum $O(1/L)$. Divide by two for the orientations to get (10).

For exact prediction sum (10) over all $D$. For the tolerance loss
the upper bound using $C(D)$ needs only $D\ge e^{\theta r}/2$
by (9). For the lower bound all $D\ge e^{\theta r+\sqrt r}$
in (10) suffice, since $\varphi(D)\gg D/\ln(2D)$ by Mertens'
product bound. In either case the main sum uses
$$
 \sum_{\substack{1\le D\le2e^r\\\ln D\ge\theta r+o(r)}}
                 \frac{(r-\ln D)_+}{D}
          =\left(\frac{(1-\theta)^2}{2}+o(1)\right)r^2
$$
by integral comparison. This proves the stated constants.
