# Sharp concentration and translated products of Möbius residuals

Where is the real tail variance of the original odd comparison?
The smallest sets carrying a fixed positive fraction have
relative size $m^{-(2\ln 2-1)+o(1)}$. We give the full normal
transition in this exponent. The exceptional inputs have about
twice the usual number of distinct prime factors. We also
extend [Aggregate Energy](paired-intact-aggregate-energy.md)
to many translated inputs at once.

The results use the actual arithmetic at every shift. They
are real moment estimates and permit exact agreement of the
original actual and omitted angles.

## 1. Results

Use the notation of [Energy §1](paired-intact-aggregate-energy.md#1-statement).
Here $m=1+\lfloor\log_2 X\rfloor$, $B=\ln m$ and
$$
 F_D(n)=\frac{r_D(n)}U=\frac1U
         \sum_{\substack{d\mid n\\ d>D}}\mu(d)n/d,\qquad
 U=X/D,\qquad X^\delta\le D\le X^{1-\delta}.
$$
Take an interval $I$ of $\asymp X$ consecutive integers,
any bounded number of distinct integer shifts $\nu$ with
$I+\nu\subset[X,4X]$, and complex coefficients
$\sum_\nu|a_\nu|^2=1$.
Put $R(t)=\sum_\nu a_\nu F_D(t+\nu)$ and
$$
     \beta=2\ln 2-1,\qquad
     M_x=X m^{-\beta}2^{-x\sqrt{2B}}.
$$
For every fixed real $x$, uniformly over these trials,
$$
 \boxed{\displaystyle
    \sup_{\substack{E\subset I\\ |E|\le M_x}}
        \frac{\sum_{t\in E}|R(t)|^2}{\sum_{t\in I}|R(t)|^2}
                            =1-\Phi(x)+o(1),}                   \tag{1}
$$
with $\Phi$ the standard normal distribution function.
The same formula holds for the maximal proportion of the
actual real tail variance in Energy (3) lost by deleting
$M_x$ starts. We keep all eight shifts of the original
odd pairing.

For the second result take lists
$|\ln(D_i/D_j)|\ge\eta>0$ for $i\ne j$ with arbitrary
complex coefficients and put
$$
          F=\sum_i a_i F_{D_i},\qquad
                      \sum_i|a_i|^2=1.
$$
Let $F'$ be any other such combination. For every integer
$a\ne0$ and $\lambda=3-2\sqrt2=0.17157287\ldots$,
$$
       \boxed{\displaystyle
        \frac1X\sum_{n,n+a\in[X,4X]} |F(n)F'(n+a)|
                           \ll_{\delta,\eta}m^{-\lambda+o(1)}.} \tag{2}
$$
This extends Energy (1) to $m^{\lambda-\epsilon}$ shifts
for any fixed $\epsilon>0$, including the same choices
of cutoffs and deletion bounds. Indeed apply the diagonal
estimate separately at each shift. The absolute cross terms
have vanishing row sums by (2) after normalizing coefficients
separately at each shift, even on subsets.

We first prove two weighted moments by Mellin inversion.
The signed fourth moment gives (1) together with a
prime-factor count under the measure weighted by $|F_D|^2$.
A tilted second moment, also estimated on progressions,
will give (2).

## 2. Mellin formulas

Let $\omega(n)$ be the number of distinct prime divisors
and put $z=1/\sqrt2$. We will prove
$$
 \begin{aligned}
     \frac1X\sum_{X\le n\le4X}2^{-\omega(n)}|F_D(n)|^4
                  &\ll_\delta m^{-1}(1+B)^C,\\
     \frac1X\sum_{X\le n\le4X}z^{\omega(n)}|F(n)|^2
                  &\ll_{\delta,\eta}m^{2z-2}(1+B)^C
 \end{aligned}                                                   \tag{3}
$$
for an absolute $C$. Use a nonnegative smooth $\psi$
supported on $[-1,\ln8]$ and equal to one on $[0,\ln4]$.
Take $w$ a fixed smooth nonnegative unit-mass bump on
$[-1,1]$ rescaled to $[-1/T,1/T]$ for $T=m^{300}$. Put
$$
       F_{D,w}(n)=\int w(v)\frac1U
                 \sum_{\substack{d\mid n\\d>D e^v}}\mu(d)n/d\,dv,
       \qquad F_w=\sum_i a_i F_{D_i,w}.
$$
Prove (3) for these functions with weight $\psi(\ln(n/X))$
instead of the interval. This suffices because the differences
are supported on $O_\eta(mX/T)$ inputs. Indeed a divisor
must lie in some $[D_i e^{-1/T},D_i e^{1/T}]$, so sum over
divisors first. All readings are $\ll_\eta m^{1/2}\tau(n)$.
By Cauchy the normalized fourth-moment cost on this set
is $\ll_\eta m^2(m^{255}m/T)^{1/2}$ using the eighth divisor
moment from Energy §6.

Write $(k,b)=(4,1/2)$ or $(2,z)$, with $b^\omega$ the
weight. Expand the $k$ factors, each with complementary
divisor $u=n/d$. The smooth weight at
$x=\ln(n/X)$, $y_i=\ln(u_i/U_i)$ with the corresponding
scales in this term is
$$
     \Psi(x,y)=\psi(x)\prod_{i=1}^k
               \left(e^{y_i}\int_{-\infty}^{x-y_i}w(v)\,dv\right).
$$
All $U_i=U$ in the fourth moment.
By nonnegativity one can replace $1/X$ by
$8^{1+\sigma}X^\sigma/n^{1+\sigma}$ for $\sigma=1/m$.
Fourier inversion with angular frequencies gives for this
upper bound, apart from a bounded positive factor,
$$
  \int_{\mathbb R^{k+1}}\widehat\Psi(t)
                  J(t)\mathcal D(t)\,dt .
$$
For $k=4$ use
$J(t)=\exp(-\mathrm i(t_0\ln X+\sum_{j=1}^4 t_j\ln U))$.
For $k=2$ use
$$
       J(t)=e^{-\mathrm i(\ln X)t_0}A(t_1)\widetilde A(t_2),
       \quad A(s)=\sum_i a_i e^{-\mathrm i(\ln U_i)s},
$$
where $\widetilde A$ uses the conjugated coefficients.
The Dirichlet series is absolutely convergent and equals
$$
 \begin{aligned}
 \mathcal D(t)
    &=\sum_{n\ge1} b^{\omega(n)}n^{-1-\sigma+\mathrm i t_0}
                   \prod_{j=1}^k\sum_{u\mid n}\mu(n/u)u^{\mathrm i t_j}\\
    &=L(t)\prod_{E\subset\{1,\ldots,k\}}
        \zeta(1+\sigma-\mathrm i\ell_E)^{b(-1)^{|E|}},
       \qquad \ell_E=(1,1_E)\cdot t .
 \end{aligned}                                                   \tag{4}
$$
Use the branches given by absolute convergence. At valuation
one of $n$ at $p$, $E$ records the $u_j$ divisible by $p$
and the local sign is $(-1)^{k-|E|}=(-1)^{|E|}$.
Thus these zeta factors match every first-degree term.
At higher valuations there are still at most $2^k$ nonzero
choices of local divisor exponents. The factors of $L$
differ from one by $O(p^{-2})$ with first derivatives
$O(p^{-2}\ln p)$, so $L$ and its first derivatives are
uniformly bounded.

Use coordinates $s_0=t_0+\sum_{i=1}^k t_i$,
$s_i=t_i$ for $i\ge1$. Then
$$
 \widehat\Psi(t)=
    \left(\int\psi(x)e^{kx}e^{-\mathrm i s_0 x}\,dx\right)
      \prod_{i=1}^k\frac{\int w(v)e^{-(1-\mathrm i s_i)v}\,dv}
                                  {1-\mathrm i s_i}.
$$
Thus the transform and its first derivatives are bounded by
$$
      \ll_N(1+|s_0|)^{-N}
       \prod_{i=1}^k(1+|s_i|)^{-1}(1+|s_i|/T)^{-N}.              \tag{5}
$$

Set $h(\ell)=\min(1,\max(1/m,|\ell|))$. For $a=\pm b$ and
$j=0,1$ we use
$$
  \left|\partial_\ell^j\zeta(1+\sigma-\mathrm i\ell)^a\right|
             \ll \ln^C(2+|\ell|)\,h(\ell)^{-a-j}.                \tag{6}
$$
Near zero this follows by the simple pole. Away from zero
put $L_0=\ln(2+|\ell|)$. For $0<u\le1$ the zeta function
at $1+u-\mathrm i\ell$ and its first derivative are
$O(L_0)$ and $O(L_0^2)$, by truncating at $(2+|\ell|)^2$
and using the integral and bounded rounding error in the tail.
For the reciprocal use the Euler product and
$3+4\cos v+\cos(2v)\ge0$ to give
$$
    |\zeta(1+u-\mathrm i\ell)|\gg u^{3/4}L_0^{-1/4}.
$$
Through $u=c L_0^{-10}$ from above this is sufficient,
and below that point the derivative bound changes the
function by $O(c L_0^{-8})$, less than half the lower
bound there for small enough fixed $c$. This proves (6).

## 3. Estimating the integrals

Use a smooth dyadic partition in each $\ell_E$ between
$1/m$ and 1, including the innermost and outermost pieces.
Thus $h(\ell_E)\asymp H_E$ on each piece,
$1/m\le H_E\le1$, with partition derivative $O(1/H_E)$.
There are $(1+B)^{O(1)}$ pieces.

We integrate by parts once against $J$ in a direction
annihilating the smallest form (smallest $H_E$).
After differentiation of the other factors the majorant
from (5), (6) and $L$ is multiplied by at most $O(1/H_2)$,
where $H_2$ is the second-smallest scale. In absolute
values work on unit boxes in $s$. The sum of the suprema
on these boxes of (5) times the logarithmic factors in (6)
is $(1+B)^{O(1)}$, since $\ln T=300 B$. No differentiation
of the boxes is used.

### Four factors

The frequency vector of $J$ is at distance $\gg_\delta m$
from the span of each individual normal $(1,1_E)$ since
$\ln U/\ln X\in[\delta,1-\delta]$. Thus a unit direction
as required gives a primitive of $J$ bounded by
$O_\delta(1/m)$. Put
$$
     \theta_E=-\ln H_E/\ln m,\qquad
     \mathcal A_v=\{E:\theta_E\ge v\},\qquad
     d_v=\operatorname{rank}\{(1,1_E):E\in\mathcal A_v\}.
$$
Choose a basis greedily in decreasing order of $\theta_E$.
The sum of its $\theta_E$ is $\int_0^1 d_v\,dv$.
The volume in a unit box is at most a constant times
the product of $H_E$ over this basis, by using the basis
forms as coordinates. Thus after the integration by parts
the cost per piece, up to powers of $1+B$, is
$$
      \ll_\delta \frac{m^\gamma}{mH_2},\qquad
      \gamma=\int_0^1\left(
          \tfrac12\sum_{E\in\mathcal A_v}(-1)^{|E|}-d_v\right)dv .
$$
For $2\le d_v\le4$ there are at most $2(d_v-1)$ even
sets in $\mathcal A_v$. Indeed the even vertices $1_E$
of the four-cube, recentered at $(1/2,\ldots,1/2)$, are
the four opposite pairs of an orthonormal basis. The
vertices in $\mathcal A_v$ have affine span of dimension
$d_v-1$. If this span contains the center, at most
$d_v-1$ such lines occur. Otherwise at most one vertex
of each pair occurs and the even vertices in the span
are affinely independent, so there are at most
$d_v\le 2(d_v-1)$.

If $d_v=5$ at $v>0$ on a nonempty piece, five independent forms of
size $O(m^{-v})$ force all sixteen to be $O(m^{-v})$.
Applying this observation at the largest $v$ of full rank
shows that in the full-rank range all sixteen are in
$\mathcal A_v$ except on a set of length $O(1/B)$.
Thus the integrand for rank at least two is at most $-1$
outside that exception. At ranks zero or one it is
nonpositive. Since the first two forms are independent,
$d_v\ge2$ through $-\ln H_2/\ln m$. Thus $m^\gamma\ll H_2$,
proving the first estimate of (3).

### Two factors

Both $A$ and $\widetilde A$ have $L^2$ norm $O_\eta(1)$
on every interval of length one. Majorize the indicator
by a translate of a fixed smooth compactly supported
function and use bounded row sums of its Fourier transform
on separated frequencies.

For the smallest form in the list
$t_0,t_0+t_1,t_0+t_2,t_0+t_1+t_2$
use respectively the derivative
$\partial_1,\partial_2,\partial_1,\partial_1-\partial_0$.
A primitive of $J$ along this direction has the same
format, dividing the coefficients of just one of its sums
by $-\mathrm i\ln U_i$ or $\mathrm i\ln D_i$.
After taking out $1/m$ both sums still have the same
$L^2$ bounds up to constants depending on $\delta,\eta$.

Write $H_1\le H_2\le H_3\le H_4$ for the ordered scales.
On a unit box the absolute product of the two normalized
sums integrates over the first two restrictions to at most
a constant times
$$
         \begin{cases}
          H_1H_2,&\text{first two of the same parity},\\
          H_1 H_2^{1/2},&\text{opposite parity},
         \end{cases}
$$
where parity means parity of $|E|$. First fix the value
of the smallest form, costing $O(H_1)$, leaving coordinates
$t_1,t_2$. For matching parity the second restriction fixes
$t_1+t_2$ or $t_1-t_2$ up to $O(H_2)$, so use Cauchy on
each line. For opposite parity it restricts one coordinate
to length $O(H_2)$ and Cauchy there suffices. At size one
use the box itself.

Since any three forms span the fourth, $H_4\asymp H_3$.
If the first two are even, odd, or of opposite parity,
respectively, the product of powers $h(\ell_E)^{-a}$
from (6) is at most a constant times
$$
              (H_1H_2)^{-z},\qquad
                   1,\qquad (H_2/H_1)^z .
$$
Multiplying by the volume costs and dividing by $m H_2$
gives in the three cases at most
$$
          m^{-1}H_2^{1-2z},\qquad
          m^{-1} H_1,\qquad m^{-1} H_2^{1/2}.
$$
All are $O(m^{2z-2})$. This proves (3).

## 4. Prime factors under square bias

Let $J\subset[1,4]$ be an interval of length bounded below by
a positive constant and let $\mathbb P_D$ denote probability
on $XJ$ with weights $|F_D(n)|^2$. We show under $\mathbb P_D$
$$
              \frac{\omega(n)-2B}{\sqrt{2B}}
                        \ \Longrightarrow\ \mathcal N(0,1).      \tag{7}
$$
One may take $J$ depending on $X$. Energy (7) gives
the normalization on the scale $X$ bounded below.

For any prime $p\le X^{\delta/100}$ we have
$\mathbb P_D(p\mid n)\ll_\delta1/p$. Indeed use the exact
splitting from Energy §5, with $r'_D$ restricted to
summands whose divisor variable is coprime to $p$,
$$
                 r_D(pv)=p r'_D(v)-r'_{D/p}(v).
$$
The second case of Energy (7) gives bounded normalized
covariance at $Y=X/p$, cutoffs $D,D/p$. This upper bound
still holds for this range of primes. In its proof $q_0=1$,
$W_i\ge X^{.99\delta}$ and $H'\ge X^{.6\delta}$, and
the local restrictions need not be removed to get
boundedness.

Count only primes
$$
    \mathcal P=\{p:\ \exp(\exp(B^{1/4}))<p\le X^{1/B}\}.
$$
Let $N_*(n)=\sum_{p\in\mathcal P}1_{p\mid n}$ and
$\Lambda=\sum_{p\in\mathcal P}1/p=B+O(B^{1/4}+\ln B)$.
Omitting primes smaller than this range, those
between the upper endpoint and $X^{\delta/200}$, and the
$O_\delta(1)$ larger factors gives by the prime bound
$\mathbb E_D(\omega-N_*)=O_\delta(1+B^{1/4}+\ln B)=o(\sqrt B)$.

For any fixed $k$ and $A>0$, uniformly over products $q$
of at most $k$ distinct primes in $\mathcal P$,
$$
      q\mathbb P_D(q\mid n)
         =\frac1{\kappa(0)}
             \sum_{d,e\mid q}\mu(d)\mu(e)\kappa(\ln(d/e))
                     +O_{\delta,k,A}(B^{-A}).                    \tag{8}
$$
To justify this precision use Energy (7), second case, with
$Y=X/q$, $D'_1=D/d$, $D'_2=D/e$. Here $q=X^{o(1)}$,
$\tau(q)\le 2^k$, $\mathcal F(q)=O_k(1)$, so the same large
variable and rounding costs are $O_k(m^{-30})$.
The restriction cost $O(m\sum_{p\mid q}1/p)$ by absolute
values is negligible uniformly in the scale ratio.
For clarity on the Riemann sum, write
$w_j=W_j/(W_1 W_2)^{1/2}=X^{o(1)}$.
At $0<t<X^{-\delta/10}$, both integral and discrete
sum with step $1/(x\sqrt{W_1W_2})$ have cost $O_\delta(m^{-2})$
by (4) of Energy with $N=4$ and a harmonic sum.
On the remaining range $t S(w_1/t,w_2/t)$ has total
variation $O(X^{\delta/5+o(1)})$ by counting the pairs
$a,b\le X^{\delta/10+o(1)}$ separately, each giving
a linear function truncated at
$\min(w_1/a,w_2/b)\le1$. The step is at most
$X^{-.9\delta}$. This proves (8) including $q=1$.

Sum (8) with weights $1/q$ over ordered distinct $k$-tuples.
The diagonal contributes $(2\Lambda)^k+O_{k,A}(B^{-A})$,
since repeated primes are negligible. For any off-diagonal
term fix all primes except one belonging to exactly one of
$d,e$. By rapid decay of $\kappa$,
$$
   \sup_y\sum_{p\in\mathcal P}\frac1p|\kappa(y\pm\ln p)|
                   \ll \exp(-B^{1/4}).
$$
Indeed on each unit interval in log coordinates the reciprocal
prime sum is $O(\exp(-B^{1/4}))$ by the prime counting upper bound.
Thus every fixed factorial moment of $N_*$ differs from that
of a Poisson variable of mean $2\Lambda$ by $O_{k,A}(B^{-A})$
for arbitrary $A$ (use $A+k+1$ in (8)).
The normalized moments of $(N_*-2\Lambda)/\sqrt{2\Lambda}$
therefore tend to the standard normal moments, for instance
by expanding the Poisson moment generating function.
Moment determinacy of the normal law and the bound for
$\omega-N_*$ prove (7).

### Deleting the heaviest inputs

Fix $\epsilon>0$. On
$\omega\le 2B+(x-\epsilon)\sqrt{2B}$ the deleted energy
divided by $X$ at each shift is by Cauchy and (3) at most
$$
 \ll_\delta
    \left(\frac{M_x}X\,
           2^{2B+(x-\epsilon)\sqrt{2B}}
                \frac{(1+B)^C}m\right)^{1/2}
             =o(1).
$$
Above it use (7) with $J=(I+\nu)/X$ to bound the fraction
of energy deleted by $1-\Phi(x-\epsilon)+o(1)$.
By (2) of Energy, absolute cross terms are negligible
on every subset. This gives the upper bound in (1)
after letting $\epsilon$ decrease to zero.

Conversely delete all starts with any shifted input
satisfying $\omega\ge2B+(x+\epsilon)\sqrt{2B}$.
These cost $o(M_x)$ starts by
$\sum_{n\le4X}2^{\omega(n)}\le\sum_{n\le4X}\tau(n)\ll Xm$.
Apply (7) and the same control of cross terms for the
lower bound. For the real tail variance truncate first
at any fixed number of translates, whose shifts are
all distinct as before. The omitted norm is uniformly
small by Energy §6 on the full interval and hence on
every subset. This proves (1).

## 5. A bilinear estimate on progressions

For $y=\sqrt2=1/z$, Cauchy in the two directions reduces
(2) to
$$
 \frac1X\sum_{n,n+a\in[X,4X]}
           y^{\omega(n+a)}z^{\omega(n)}|F(n)|^2
                         \le m^{2z+y-3+o(1)}.                    \tag{9}
$$
Use the functions of §2 and put
$$
        b(n)=\psi(\ln(n/X))z^{\omega(n)}|F_w(n)|^2 .
$$
By the smoothed version of (3),
$\sum b(n)\ll_{\delta,\eta} X m^{2z-2+o(1)}$.

Let $\alpha=\delta/100$. Use $b_0(n)$ defined as $b(n)$
with both complementary divisors restricted
using smooth factors of $\ln(u/U)$ before squaring. Take
these equal to one from $-30B$ to $\ln 10$, zero below
$-31B$ and above $\ln 10+1$, between zero and one and
with bounded first two derivatives. On the entire support
the difference is $O_\eta(m^{-29}\tau(n)^2)$ pointwise.
For squarefree $q\le X^\alpha$ all of whose primes exceed
$m^{100}$, we claim
$$
 \sum_q\frac1{\varphi(q)}
       \sum_{\substack{\chi\bmod q\\\chi\ne\chi_0}}
                  \left|\sum_n b_0(n)\chi(n)\right|
                                             \ll_{\delta,\eta} X m^{-20}. \tag{10}
$$
Expand the square. By $\sum |a_i|\ll_\eta m^{1/2}$ we
lose at most $O_\eta(m)$ in bounding the sum by an
absolute estimate for a single pair of cutoffs.
For this pair use Energy §3 with $u=ga$, $v=gb$,
$n=gabh$. Here $a,b$ denote summation variables.
Apart from the smooth and support factors, the coefficient
is the four-variable multiplicative function
$$
  z^{\omega(gabh)}\mu(a)\mu(b)\mu^2(h)
                      1_{(a,b)=(a,h)=(b,h)=1}.
$$
It is the coordinatewise Dirichlet convolution of four
separate one-variable functions bounded by one and a
correction $\lambda(g_0,a_0,b_0',h_0)$ with
$$
                  \sum_{g_0,a_0,b_0',h_0}
           \frac{|\lambda(g_0,a_0,b_0',h_0)|}
                         {(g_0a_0b_0'h_0)^{3/4}}<\infty .
$$
Indeed use the four functions obtained by setting the other
three arguments equal to 1. The corresponding local power
series are $(1-(1-z)x)/(1-x)$, $1-zx$, $1-zx$,
$1+zx$ in their respective variables. After dividing by
these four series there is no linear term. The absolute
coefficient sum of the local quotient at radius $p^{-3/4}$
is $1+O(p^{-3/2})$, proving the assertion.

Put $G=g_0a_0$, $H=b_0'h_0$. Write $D,U$
for the first cutoff and its scale in this pair and
take $u$ from that factor. On the support
$u\le 10U$ and $bh=n/u\le8Dm^{31}$, so impose these
inequalities before Fourier inversion. Use the transform of
§2 with two copies and the additional smooth factors.
The $L^1$ norm is $O((1+\ln T)^2 B^2)$ by convolution,
since each smooth factor has Fourier $L^1$ norm $O(B)$
by two integrations by parts.
There is no Dirichlet denominator here. At fixed frequencies
and fixed convolution variables the sum factors, up to factors
of modulus at most one and the coefficient $\lambda$, into
$$
   \sum_{u'\le M} A_{u'}\chi(u')
       \sum_{d'\le N} C_{d'}\chi(d'),\qquad
   M=10U/G,\qquad N=8Dm^{31}/H,
$$
where $u'=ga/G$, $d'=bh/H$, with
$|A_{u'}|\le\tau(u')$ and $|C_{d'}|\le\tau(d')$.
Indeed the Mellin phases of $n,u,v$ split multiplicatively
and the lower restrictions on $ga,gb$ are both included
in the Fourier inversion.

For $GH>X^{\delta/4}$ use the trivial bound
$O(X^\alpha MNm^2)$ after summing the characters with
their weights. Summing over this tail of $\lambda$ gains
a factor $X^{-\delta/16}$ apart from $O(X^{1+\alpha}m^{33})$
and the transform cost. On the remaining range
$M,N\gg X^{.75\delta}$.
Write $q=rs$ with $r$ the conductor of $\chi$. Thus
$r>m^{100}$ and $\chi$ is the primitive character modulo
$r$ restricted to arguments coprime to $s$. At fixed $s$
absorb this restriction into both coefficient sequences.
For $R<r\le2R$ use the multiplicative large sieve
$$
   \sum_{r\le2R}\frac r{\varphi(r)}\sum_{\chi\bmod r}^*
       \left|\sum_{u'\le M}A_{u'}\chi(u')\right|^2
         \ll (R^2+M)\sum_{u'\le M}|A_{u'}|^2 \ll M^2m^3 .
$$
Here the star indicates primitive characters, and the last
step uses $R\le X^\alpha$ and the second divisor moment.
The large sieve in this form also follows by expanding
primitive characters in Gauss sums, applying character
orthogonality over all characters for each $r$, and the
additive large sieve on the fractions of denominator at
most $2R$.
By Cauchy with the corresponding second bound the dyad
costs $O(MN m^3/(R\varphi(s)))$. Sum over the dyads
from $m^{100}/2$ upwards and use
$\sum_{s\le X^\alpha}1/\varphi(s)\ll m^2$
by $s/\varphi(s)\le\tau(s)$. Including $\lambda$ and
the cost of the transform proves (10).

### Applying the progression bound

In (9) one may replace $z^{\omega(n)}|F(n)|^2$ by
$b_0(n)$ with error $O_\eta(m^{-10})$ in the mean.
For the initial smoothing use the exceptional set of
size $O_\eta(mX/T)$ in §2 and Cauchy with
$$
  X^{-1}\sum_{n,n+a\in[X,4X]} y^{2\omega(n+a)}\tau(n)^4
                       \ll m^{(3+255)/2}
$$
by Cauchy and $y^4=4$. Here we use
$\sum_{n\le4X}c^{\omega(n)}\ll_c X m^{c-1}$ for fixed
$c>1$, by expanding over squarefree divisors with
weights $(c-1)^{\omega(d)}$. For the smooth lower
restrictions use the pointwise comparison with $b$
and Cauchy with
$X^{-1}\sum y^{2\omega(n+a)}\ll m$ and
$X^{-1}\sum\tau(n)^4\ll m^{15}$.

In counting the primes of $n+a$ exclude those at most
$m^{100}$, those above $X^{1/B^2}$ and those dividing
$a$. These excluded primes through $4X$ have reciprocal
sum $O(1+\ln B)$. For each $\epsilon>0$ the factor from
them is at most $m^\epsilon$ outside $O_{\epsilon,A}(X m^{-A})$
inputs for each fixed $A$, by Markov using any sufficiently
large fixed moment and the single-input Euler product.
Similarly discard inputs where the $X^{1/B^2}$-smooth part
of $n+a$ exceeds $X^\alpha$. For $Y=X^{1/B^2}$ their
proportion is
$$
    \ll X^{-\alpha/\ln Y}
         \prod_{p\le Y}(1-p^{-1+1/\ln Y})^{-1}
           \le\exp(-\alpha B^2+O(B)).
$$
Both exceptional sets are negligible by the same Cauchy bound.

Expand $y$ to the power of the remaining prime count with
coefficients $(y-1)^{\omega(q)}\le1$ on squarefree $q$.
Only the $q$ in (10) occur and $-a$ is a unit modulo $q$.
Since $b_0\ge0$, the sum in (9) divided by $X$ as there
is bounded up to negligible error by
$$
     \frac{m^\epsilon}X\sum_q (y-1)^{\omega(q)}
                      \sum_{n\equiv-a\bmod q} b_0(n).
$$
Use character orthogonality. By (10) the nonprincipal cost
is $O(m^{-20+\epsilon})$. The principal terms give the bound
$$
        m^{\epsilon+2z-2+o(1)}
                   \prod_{p\le4X}\left(1+\frac{y-1}{p-1}\right)
        \ll m^{\epsilon+2z+y-3+o(1)}
$$
by (3) and the pointwise comparison of $b_0$ with $b$.
This proves (9) and hence (2).
