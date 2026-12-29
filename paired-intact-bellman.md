# A uniform first harmonic bound after each late cut

For every growing interval of consecutive starts, shortening
the four remote columns to a common prescribed depth
$m-s$ gives a first harmonic below $.83486$ when
$1.179\log_2 m\le s=o(m)$. This is below the original
omission mean $.83498887\ldots$. It applies even with a
real linear twist chosen separately at each start. On the
ordinary scan one can instead shorten all eight columns,
retaining both signed pairs at the same depth, with
$1.086\log_2 m\le s=o(m)$.

Farther from the cutoff the bound improves to $.67946$.
In the final $c\sqrt m$ slots this improved bound also
holds for **each** deterministic deletion pattern reaching
a depth $m-s$ with $\ln m=o(s)$, with the constants in
§§4 and 6. The empty deletion remains excluded. We compare
the changed readings with the original true omissions.
These estimates do not show a gain for the unchanged
turn.

## 1. Setup and the optimization over the initial angle

Use [High Window](paired-intact-high-window.md) and
[Prefix Spectrum §1](paired-intact-prefix-spectrum.md)
at any legal gap $G$ and step $h$. In particular
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad
 P=m/10,\quad \Pi=\prod_{q\le P}q,\quad H=2h=4p_*\Pi,\\
 N=\lfloor X^{.8}\rfloor,\quad N\le r<2N,\quad
 L=\lfloor\log_2(X/(m e^{\sqrt B/4}))\rfloor,\quad
 x=t+Hr,\qquad y=t+ih,\quad i=0,1,\\
 V(n)=\sum_{\substack{1<d<n,\ d\mid n\\(n/d,\Pi)=1}}\varphi(d),
 \quad
 D_J(x)=\Delta_h\Delta_G\sum_{j=1}^J2^{-j} V(x+j),\quad
 A_i=D_L(x)-D_m(y),
 \end{gathered}
$$
where $q$ runs over primes, $p_*$ is the legal step
prime, $\Delta_b f(x)=f(x+b)-f(x)$ and
$e(x)=\exp(2\pi\mathrm i x)$. The four terms of the
double difference at $x$ use the remote columns. Those
at $y$ use the reference columns. We use the original
signs throughout. The true omitted turn is
$O_i=A_i-D_\infty(x)+D_\infty(y)$ and
$\mathbb E_r e(O_i)=\rho+o(1)$ uniformly at every start
by [Prefix Spectrum §1](paired-intact-prefix-spectrum.md),
where $\rho=\exp(-1/(8\ln 2))$.

Write $d=m-s$, $\ln m=o(s)$, $s=o(m)$. Shorten any
prescribed nonempty subset of the eight columns to depth
$d$, leaving the others at their original cutoffs.
Write $Q$ for the resulting turn. Then on every original
row, with the mean over the ordinary consecutive scan,
$$
        \sup_\theta|\mathbb E_t e(Q+\theta t)|<.67946 .         \tag{1}
$$
Thus $\Re\mathbb E_{t,r}(e(O_i)-e(Q))>.15552$ at each
reference for large $X$. This includes the common prefix
and shortening a single column.

Write $C(x)=\cos(2\pi x)$, take independent uniform
turns $u_j$ and let
$$
      c_n=\frac1n\mathbb E\max_x\sum_{j=0}^{n-1} C(2^j x+u_j).
$$
For each fixed $n$ the limsup of (1)'s modulus is at most
$c_n$. Indeed align by a constant phase and average over
$t+j$ for $0\le j<n$. The unshortened columns square
on each advance up to $o(1)$ error in mean chord by
[Fixed Prefix §6](paired-intact-fixed-prefix.md).
The shortened columns supply increments
$$
      E_j=2^{-d}\sum_{\nu}\sigma_\nu V(t+b_\nu+d+j)
                                \qquad(1\le j<n),
$$
using their original signs and fixed physical offsets.
After including the twist and rotation these increments
each have an extra prescribed affine function of $t$.
They converge jointly to independent Haar by High Window
(1), since every fixed nonzero Fourier combination sees at
least one distinct active input. The total error relative
to doubling with these increments is $o(1)$ for fixed $n$.
Maximize over the initial angle before taking expectations.
The accumulated increments at times $1,\ldots,n-1$ are
independent Haar in the limit by the unit triangular map.
The missing random shift at time zero is immaterial since
it can be absorbed into the maximizer and translations of
those independent uniforms. The maximum is continuous in
the increments, proving the assertion.

We will also use this optimization when only some
of the shifts $u_j$ are independently uniform. Call a
step marked when its shift is fresh uniform conditional
on the past. One may first fix the entire mark pattern
and any external data. At other steps allow arbitrary
rotations determined by this information and earlier
shifts. In this optimization only, $V$ denotes a value
function and $G$ a squared norm.

## 2. The value functions

Start with $V_0=0$ on the circle and iterate
$$
      W(y)=\max_{2x=y}[V(x)+C(x+u)],
                   \qquad V=V_j,\quad W=V_{j+1},               \tag{2}
$$
using $u=u_j$ at step $j$. For all steps marked,
$n c_n=\mathbb E\max V_n$. Each $V_j$ is
$2\pi$-Lipschitz and $V_j''\ge-4\pi^2/3$ in distributions.
In fact it is locally a maximum of finitely many smooth
branch sums with derivative bounded by
$2\pi\sum_{r\ge1}2^{-r}$ and second derivative bounded below
by $-4\pi^2\sum_{r\ge1}4^{-r}$. Adding the corresponding
quadratic makes each branch convex.

Write
$$
 f(x)=(V(x)+V(x+1/2))/2,\quad g(x)=V(x)-f(x),
 \quad A=2/\pi,\quad F(a)=\mathbb E|a+C(u)|-A,
$$
where this expectation uses a uniform $u$. Then
$g(x+1/2)=-g(x)$ and
$$
          2|g(x)|\le\sum_{r\ge1}(1-\cos(\pi/2^r))<1.4.
$$
Indeed shift a maximizing path for the larger endpoint by
both $\pm1/2$ at that endpoint, with the corresponding
shifts $\pm2^{-r-1}$ at $r$ steps back. Average the two
resulting values at the other endpoint. The numerical
bound follows from the first two terms and
$1-\cos v\le v^2/2$ thereafter. For $|a|\le.7$ we have
$$
 F(a)=A(a\arcsin a+\sqrt{1-a^2}-1)\le .334a^2,
      \quad F'(a)=A\arcsin a.
$$
The ratio $F(a)/a^2$ increases with $|a|$ by monotonicity
of $F''$ there. Evaluate at $.7$ using
$\arcsin(.7)<.77540$, $\sqrt{.51}<.714143$ and
$\pi>3.14159$, with the first bound following from the
sine Taylor polynomial through degree seven.

Let $G=\int g^2$. The update is
$$
             W(2x)=f(x)+|g(x)+C(x+u)|.
$$
Consequently the growth of $\int V$ is at most
$A+\int |g|$ on every step and has conditional mean
$A+\int F(g)\le A+.334G$ at marked steps.

### A bound valid for every state

For every state $V$ from (2),
$$
              \int |g|\le1-A,\qquad G\le .175 .                \tag{3}
$$
For the proof put
$$
  k_r=2\pi/2^r,\quad P_r(x)=\cos(k_r\|x\|),\quad
  a_r=\int P_r,\qquad K(x)=-\|x\|^2/2 .
$$
Here $\|x\|$ is distance to the nearest integer.
On each branch of $V=V_j$ the reward $r$ steps back
is at most $P_r(x+\alpha_r)$ with a translation
independent of the branch, since its angle has the form
$(x+\alpha_r+l)/2^r$ with $l$ integral. Its second
derivative is the reward times $-k_r^2$. Taking a local
maximum preserves the common second-derivative lower
bound (add a common twice differentiable function
making all branches convex). Thus
$$
          V''\ge-\sum_{r=1}^j k_r^2 P_r(x+\alpha_r).
$$
Write $H_r=P_r-k_r^2 a_r K$. Then
$H_r''=k_r^2(a_r-P_r)$ since the jumps of the first
derivatives cancel at $1/2$. The function $H_r$ is
even and decreasing on $[0,1/2]$, by the decrease of
$\sin v/v$ on $[0,\pi]$. Consequently $V$ is, up to
a constant, the sum of these translates of $H_r$ and
a positive mixture of translates of $K$ with total
mass $\sum_{r\le j} k_r^2 a_r$. Indeed subtract the
$H_r$ and add $\sum k_r^2 a_r$ to the residual second
derivative to get this positive measure, then use
$K''=\delta_{1/2}-1$ and periodicity.

For even decreasing functions on this half-circle,
the differences from their half-translates divided
by two are again even decreasing. Their absolute
values are decreasing with distance to $\{0,1/2\}$.
The $L^1$ and squared $L^2$ norms of $g$ are therefore
bounded by the corresponding norms for $\sum_{r\le j}P_r$.
Indeed for $L^1$ use the triangle inequality. For $L^2$
apply it pointwise, expand the square, and align any
two factors by noting that the overlap of their absolute
superlevel sets is largest for zero translation.
Recombining $H_r$ with its aligned multiple of $K$ gives
$P_r$. All these aligned half-differences have the same
sign at each point.

For $P_r$ the $L^1$ contribution is $a_{r+1}-a_r$ by
integration on the nearest quarter of the circle.
Since $a_1=A$ this proves the first part of (3).
For $0\le x\le1/4$ put $v=1/4-x$. The aligned sum of
half-differences is bounded by
$$
 \sum_{r\ge1}\sin(k_r/4)\sin(k_r v)
                         \le \frac{\sin(\pi v)}{\sqrt2}+.808v
$$
since $(\pi/2)\sin(\pi/8)+\pi^2/48<.808$ by direct
evaluation. Squaring and integrating gives
$$
 G\le 4\int_0^{1/4}
       \left(\frac{\sin(\pi v)}{\sqrt2}+.808v\right)^2dv
   =\frac14-\frac1{2\pi}
       +4(.808)\left(\frac1{\pi^2}-\frac1{4\pi}\right)
       +\frac{.808^2}{48}<.175 .
$$
This proves (3). The update in (2) increases the
integral by at most $A+\int|g|\le1$ always, and by
$A+\int F(g)\le A+.334G<.696$ in expectation for
a marked update.

## 3. The transition immediately after a mark

Assume $u$ in (2) is uniform independent of $V$, and
put $g_W(y)=(W(y)-W(y+1/2))/2$. We prove
$$
     \mathbb E\int |g_W|<.308,\qquad
     \mathbb E\int g_W^2<.137 .                                \tag{4}
$$

Write $L_0=4\pi^2/3$. We use two consequences of the
second-derivative lower bound in §2. For a one-periodic
function with $V''\ge-L_0$, any difference at distance
$1/4$ is bounded by $3L_0/32$. For a half-periodic
function with the same bound its squared difference
at distance $1/4$ has integral at most
$L_0^2/(32^2\cdot3)<.0564$. Indeed up to constants such
a function of period $p$ is a positive mixture of mass
$L_0$ of translates of $p^2K(x/p)$ by the same derivative
argument as §2. The first bound follows from the maximum
difference for $K$. For the second use Jensen and integrate
the square of a triangular wave of amplitude $1/32$.

Put $x'=x+1/4$, $d=f(x)-f(x')$, $a=g(x)$, $b=g(x')$,
$X'=a+\cos v$, $Y'=b+\sin v$, with $v$ uniform on
$[0,2\pi]$. Then $2g_W(2x)$ has the law of
$d+|X'|-|Y'|$. We have $|a|,|b|\le.7$,
$|d\pm a\pm b|\le 3L_0/32$ as these are differences
of $V$ at a quarter shift, and $\int d^2\le.0564$.

### Absolute value

With $L(z)=\mathbb E|z+\sqrt2\cos v|$ one has
$$
 \frac12\mathbb E\left|d+|X'|-|Y'|\right|
 \le \frac14\sum_{\epsilon,\delta=\pm1}
                L(d+\epsilon a+\delta b)
             -A-\frac12(F(a)+F(b)).                           \tag{5}
$$
At $d=0$ this is equality by
$||x|-|y||=|x+y|+|x-y|-|x|-|y|$.
To integrate in $d$ we may interchange the sites so
$d\ge0$. For $0\le z\le d$ the event
$|Y'|>|X'|+z$ means that $Y'\pm X'$ are both above
$z$ or both below $-z$. The two coordinates form a
uniform circle of radius $\sqrt2$ centered at
$(b+a,b-a)$. For the first event the arcs on this
circle have angular half-lengths
$r_\pm=\arccos((z-b\pm a)/\sqrt2)$ and centers
$\pi/2$ apart. Their overlap has length at least
$r_++r_- -\pi/2$. To see this, note that $|r_+-r_-|\le\pi/2$.
For arguments of opposite sign this follows from
$(z-b)^2+a^2<1$ since $|z-b|<|a|\le.7$, and otherwise
it is immediate. All arguments are in $(-1,1)$ by the
bounds at $0$ and $d$. For the other event replace
$b$ by $-b$. Thus the derivative on the left in (5)
at $z$ is bounded by
$$
 \tfrac12-\Pr(|Y'|>|X'|+z)
 \ \le\ \frac1{2\pi}\sum_{\epsilon,\delta=\pm1}
         \arcsin((z+\epsilon a+\delta b)/\sqrt2),
$$
equal on the right to the derivative of the proposed
bound. This proves (5).

For $|y|\le.875$ use
$Ay^2/2\le F(y)\le.347 y^2$ as in §2, evaluating the
upper endpoint with $\arcsin(.875)<1.06544$,
$\sqrt{1-.875^2}<.48413$ (use the sine Taylor lower
bound through degree eleven). Since
$(3L_0/32)/\sqrt2<.875$, (5) gives
$$
 \mathbb E\int|g_W|
    \le(\sqrt2-1)A+
       \frac{.347}{\sqrt2}(.0564+2G)-\frac A2 G<.308 .
$$

### Second moment

Condition on $c=|\cos v|,\ w=|\sin v|$ and average
the two independent signs. Then
$$
 \mathbb E|X'Y'|
       =\mathbb E\max(c,|a|)\max(w,|b|)
       =A(1+a^2+b^2)/2 .
$$
Indeed the two replacement regions are disjoint
since $a^2+b^2<1$ and the integral of $(|a|-c)_+ w$
is $Aa^2/2$, likewise at the other site. Thus
$$
 4\mathbb E g_W(2x)^2
   =d^2+2d(F(a)-F(b))+(1-A)(1+a^2+b^2).
$$
The first two terms are bounded above by
$(d+F(a)-F(b))^2$. The half-periodic function
$f+F(g)$ has second derivative bounded below by
$-L_0$ since, up to a constant, it is the mean of
$\max(V(x)+\cos v,V(x+1/2)-\cos v)$ with $v$ fixed
while varying $x$. Hence the integral of this square
is at most $.0564$. We conclude
$\mathbb E\int g_W^2\le(.0564+(1-A)(1+2G))/4<.137$,
as claimed.

### Iterating the bounds

Assume independent marks with miss probability $b$,
allowing a deterministic initial step. Given the fixed mark pattern and
external data, at each stage bound the conditional
expected $G$ of the current state by $G_*$ initialized
at zero. Update it after an unmarked step to $.175$ by §2
and after a marked step to
$$
        T(G_*)=\frac{.0564+(1-A)(1+2G_*)}4
$$
by (4). This majorant depends only on past marks, whether
or not unmarked rotations depend on future marks.
With independent marks of miss probability $b$, its
expectation therefore tends to the solution of
$$
        g_*=.175 b+(1-b)T(g_*).
$$
The expected growth of the integral on a marked step is bounded by
$A+.334G_*$, and that on an unmarked step following
a mark by $U(G_*^{\rm prior})$ with
$$
 U(g)=\sqrt2 A+\frac{.347}{\sqrt2}(.0564+2g)-\frac A2 g ,
$$
where the argument is the majorant before that previous
mark. These bounds likewise involve no future marks.
Since $\max V_n-\int V_n=O(1)$ by the Lipschitz bound,
averaging the preceding estimates gives
$$
 \boxed{\displaystyle
  \limsup_{n\to\infty}\frac1n\mathbb E\max V_n\le
  (1-b)(A+.334g_*)+b\big(b+(1-b)U(g_*)\big)
           =:\mathcal C(b).}                                   \tag{6}
$$
The bound at each $n$ is uniform in the additional
data and rotations, using the stated mark law before
conditioning. For $b=0$ we get $\limsup c_n\le
\mathcal C(0)<.67946$, proving (1). Also
$\mathcal C(1.179^{-4})<.83486$ by substitution.
Both decimal bounds follow using
$3.14159265<\pi<3.14159266$.

## 4. Every nonzero late mask

Use the eight columns at a fixed row, and let
$A=A_i$ be the unchanged turn. Take deterministic bounded
integer changes $b_{\nu,j}$ at any of the slots from $m-s$
through the original cutoffs and put
$$
       Z(t)=\sum b_{\nu,j} 2^{-j} V(t+b_\nu+j).
$$
Assume a nonzero change at depth $m-s$ and
$\ln m=o(s)$, $s\le c\sqrt m$ for fixed $c<1/\sqrt{12}$.
Allow the entire record $\mathcal R$ of High Window §5
at all these slots, also at unchanged slots. Then
$$
   \boxed{\quad\sup_{|g|\le1,\theta}
       |\mathbb E_t e(A+Z+\theta t) g(\mathcal R)|
                    < .67946 .\quad}                         \tag{7}
$$
For changes and reports on the four remote columns alone
use $c<1/\sqrt6$. More generally the same conclusion holds
with $s=o(m)$ if the reported slots including all the changes
have $\sum_j((m-j)_++\ln m)=o(m)$, counting across columns.
This includes every prescribed nonempty set of boundedly
many single deletions. One may also replace $A$ by any
turn doubling up to $o(1)$ in mean chord from $t$ to $t+1$.

Indeed it suffices by linearity to take $|g|=1$. Repeat §1
with $n$ fixed, maximizing over the initial angle of $A$.
Now the random shifts are
$$
   e(Z(t+a)+\theta (t+a)) g(\mathcal R(t+a)),
                     \qquad 0\le a<n .
$$
They converge jointly to independent uniform units.
For any fixed nonzero integral Fourier vector $(l_a)$,
group the slots after translation by physical input.
At physical depth $j$ the new integer coefficient is
$$
                   \sum_a l_a 2^a b_{\nu,j-a}
$$
and hence bounded for fixed $n,l$. At $j=m-s+a_0$,
$a_0$ the first index with $l_{a_0}\ne0$, this is nonzero
on a column with a change at $m-s$. All earlier depths have
zero coefficients. Distinct columns
have separated physical inputs throughout this window.
The product of record factors is a bounded test of the
combined reports. At each resulting physical depth $j$
their prime cutoff is at most $2^n 2^{(m-j)_+}m^{10}$.
The constant factor and the $n$ extra depths affect the
budget by $o(m)$. High Window §5 therefore applies, giving
$o(1)$ for this Fourier coefficient. In the sublinear
case use §4 there since the total record budget after
taking $n$ translates is still $o(m)$ and at most
$O(\sqrt m)$ distinct slots occur by summing depths.
This proves the joint convergence and gives (7) by §§1–3.

The bound holds separately on every row with no exceptional
masks. In particular every such nonempty deterministic
deletion gives signed gain $>.15552$ against the true
omissions in ordinary mean. The empty deletion is excluded.

## 5. The row law from one private site

Write $B=\ln m$, $H=2h$, $N=\lfloor X^{.8}\rfloor$. At
fixed $t$ take $O(\sqrt m)$ distinct main translates
$n_i=t+Hr+b_i\in[X,5X]$ on $[N,2N)$.
Take $B=o(s)$, $s=o(m)$, $j_i\ge m-s$ and bounded
integer coefficients $l_i$, requiring $j_1=m-s$, $l_1\ne0$.
Give prime divisibilities at each main site through
$Y_i=m^{10}2^{(m-j_i)_+}$ and assume
$\sum_i\ln Y_i\le c_0\ln X$ with $c_0$ fixed.
Additionally give divisibilities at $O(m)$ translates
through cutoffs $2^{o(s)}$ of total logarithm $o(m)$.
Let $\mathcal R$ be these reports **except** the main
report at site one, retaining any additional tests there.
Then
$$
 \mathbb E_r g(\mathcal R)e\left(\theta(\mathcal R) r+
           \sum_i l_i 2^{-j_i}V(n_i)\right)=o(1)               \tag{8}
$$
uniformly for $|g|\le1$ and coefficients $l_i$ chosen
from $\mathcal R$. Allow arbitrary real $\theta(\mathcal R)$
if $3c_0<.4$, or any menu of $X^{o(1)}$ real values if
$3c_0<.8$.

### Twisted report transfer

Write $U$ for the full reports. Replace $V(n_i)$ by
$(t+b_i)(F_P(n_i)-F_{Y_i}(n_i))$, with $F_z$ the Euler
product at prime divisors through $z$. The uniform cost
$O(1+Xm/Y_i+HN)$ summed with weights $2^{-j_i}$ is $o(1)$.
Thus we test $F(U)e(\theta r)$ for a bounded table $F$.

Take $\kappa>3c_0$ strictly below $.4$ or $.8$ respectively,
$M=X^\kappa$. Use
[Affine Budget §4](paired-intact-affine-budget.md)
directly on $U$ with $c_0<\delta<\kappa/3$. Mertens
gives $\sum h_q\ln q/q\le(c_0+o(1))\ln X$ for the numbers
$h_q$ of hit classes, omitting deterministic tests.
The additional reports contribute $o(m)$ by
$\sum_{q\le Y}\ln q/q\ll\ln Y$. Split off full residues
at primes $\le m/\sqrt B$ at subpower cost. This gives
an expansion into terms with fixed candidate $U$ and a
single class modulo $D\le M$, with mean absolute error
$o(1)$ in both actual and independent models on all
bounded tables with free arguments. Coefficients satisfy
$\sum|c|/D=X^{o(1)}$.

At large primes $\sum h_q/q=o(m/B)$, by Mertens on
the main sites and the $o(m)$ budget on the additional
sites. Discard terms with more than $k=o(m/B)$ active
large primes for $k$ sufficiently large. Their weight
after division by $D$ is $o(1)$ by the exponential series
with parameter $\sum 4h_q/q$ over these primes, and this
also bounds the actual mean cost up to a constant since
$D<N$. At a fixed modulus the remaining total absolute
weight **before** division by $D$ is $X^{o(1)}$ by
the $(O(m))^k$ choices of large-prime residues and
allocations in Affine Budget §4.

When $\kappa<.4$, given $\theta$ take the reduced
rational $a/d$ modulo one with $d\le M$ and
$|\theta-a/d|\le1/(3dM)$ if present, unique by spacing.
Use the following table in the independent model, zero
if absent, with $Z$ the uniform profinite integer
generating $U$. Explicitly use
$$
              F(U)e(aZ/d)\mathbb E_{r\in[N,2N)}
                                   e((\theta-a/d)r).            \tag{9}
$$
Its model mean agrees with (8) up to $o(1)$. Indeed
compare the expansions term by term, using the same
candidate $U$ and $Z$ as a free argument.
If absent, $\|D\theta\|>1/(3M)$, and if present with
$d\nmid D$, $\|D\theta\|\ge2/(3d)$. Thus geometric
summation gives $O(M/N)$ on the class and the model
term is zero. If $d\mid D$ the rational character is
constant on the class. The remaining exponential sum
there differs from $1/D$ times the unrestricted sum
by $O(1)$ before normalization, by the geometric formula
since $D|\theta-a/d|\le1/3$. In detail compare both
to the integral divided by $D$, using
$1/(e(v)-1)=1/(2\pi i v)+O(1)$ for $0<|v|\le1/3$.
Total error is $O(M^2 X^{o(1)}/N)=o(1)$.

For the menu case take $\lambda>0$ with $\kappa<.8-4\lambda$.
For each possible $\theta$ choose a reduced Dirichlet
approximation with $d\le X^{.8-2\lambda}$,
$|\theta-a/d|\le2/(dX^{.8-2\lambda})$. Use (9) only
for $d\le X^\lambda$, zero otherwise. For small $d$
the preceding argument costs $O(M X^{\lambda+o(1)}/N)$.
For larger $d$, outside $\|D\theta\|\le D X^{-.8+\lambda}$
the class sum costs $O(X^{-\lambda}/D)$. In each dyad
$T\le D<2T$ the exceptions satisfy
$\|Da/d\|\ll T X^{-.8+\lambda}$. There are none below
$T<X^{\lambda/2}$ by spacing, and otherwise at most
$O((1+T/d)(1+dT X^{-.8+\lambda}))$ by counting residues.
After division by $T$ this saves a fixed power of $X$.
The per-modulus bound absorbs multiplicities, dyads
and menu size. This proves the model comparison.

### Erasure at the private site

Take $0<\epsilon<1/4$ fixed and primes
$2^{\epsilon s}<q\le2^{(1-\epsilon)s}$ omitting
divisors of $H$ or any difference from site one to
a distinct translate. These $O(m^2)=2^{o(s)}$ exclusions
cost $o(1)$ in reciprocal sum. Such primes can only
hit site one separately from every other site and are
invisible to its additional tests. By Mertens the model
probability of no such hit there tends to
$\epsilon/(1-\epsilon)$.

Hits there at these primes dividing $d$ cost $o(1)$.
Indeed condition on $\mathcal R$, so $d$ is fixed.
The conditional probability of a hit is at most
$1/(q-O(m))$ and $d$ has $O(m)$ prime factors.
Also discard records with more than $m^3$ hits in this
prime set, costing $o(1)$ by its $O_\epsilon(m)$ expected
count.

Erase the least such hit at site one with $q\nmid d$,
setting the prime state to no hit anywhere. Given the
erased record restore any prime in the indicated interval
below all remaining such hits, excluding occupied primes,
divisors of $d$ and the fixed exclusions. The cap on
total hits is independent of which allowed prime is
restored. The ratio of probabilities is $1/(q-h_q)$.
The conditional mean of $e(aZ/d)$ is unchanged since
$q\nmid d$ and all factors other than the phase at
site one and this weight are fixed. Replacing the ratios
by $1/q$ costs $o(1)$ in sum. The varying exponential is
$e(u/q)$ up to a common unit, with
$2^s/s\ll |u|\ll2^s$ by Mertens applied to the erased Euler
product. By
[Carry Density Lemma 1](carry-density.md#2-an-exponential-sum-over-primes)
and partial summation on dyads $Q\asymp q$ the sum
of $e(u/q)/q$ is $o(1)$ uniformly in interval endpoints,
since $|u|/Q$ lies between fixed positive powers of $Q$.
Polynomially many exclusions cost $o(1)$. Sum over erased
states of total probability at most one and let
$\epsilon\downarrow0$, proving (8).

## 6. Every growing block of starts

Let $\mathcal I$ be **any** interval of consecutive valid
starts of length tending to infinity. At each start $t$
allow the additional reports $\mathcal R_t$ of §5 through
cutoffs $2^{o(s)}$ of combined logarithm $o(m)$.
In the four remote columns only, take any bounded integer
changes $Z_t$ as in §4, now separately chosen at each
$t$ even from $\mathcal R_t$, with a nonzero change at
the common earliest depth $m-s$ for every report.
For $B=o(s)$ and $s\le c\sqrt m$,
$$
 \boxed{\displaystyle
    \mathbb E_{t\in\mathcal I}\sup_{|g|\le1,\theta}
         |\mathbb E_r e(A_i+Z_t+\theta(\mathcal R_t)r)
                           g(\mathcal R_t)| <.67946 .}          \tag{10}
$$
Use $c<1/\sqrt{15}$ for arbitrary $\theta(\mathcal R_t)$,
or $c<\sqrt{2/15}$ for a menu of $X^{o(1)}$ values,
including an arbitrary real twist at each $t$. One may
also take $s=o(m)$ for masks on prescribed supports of
$\sum_j((m-j)_++B)=o(m)$ at each start. Reference columns
may be retained or changed at will independently of $r$.
In particular the signed gain against the true omissions
is $>.15552$ in every such interval for these deletions.

Indeed the unchanged remote turn doubles on each advance
up to $o(1)$ in row mean chord, uniformly at every start.
Use Fixed Prefix §6 at depth $L$ with row hit probabilities
$\le1/q+1/N$ for primes $q>P$, except the step prime
$p_*\ge m^3$ whose contribution even on a hit is
$O(X2^{-L}/p_*)=o(1)$. The rounding errors cost
$O(X2^{-L}m/N)=o(1)$. All reference terms are fixed
rotations on rows.

Partition into blocks of fixed length $n$, discarding a
negligible remainder. At each start choose optimizing
witnesses and absorb the aligning phase into $g$, taking
$|g|=1$. As in §4 the $n$ random shifts consist of these
rotations, twists and changes. They converge jointly over
rows to independent Haar. Indeed at any fixed nonzero
Fourier vector $(l_a)$ group by physical sites as in §4.
If $a_0$ is its first nonzero index, the earliest term
at physical depth $m-s+a_0$ is nonzero on some column.
Split by the first such column, a function of the
additional reports. Apply (8) with $s-a_0$ in place
of $s$ and that private site. Reports from all $n$
starts are still of the allowed sublinear cost, and
combining fixed integer multiples of the twists preserves
the menu bound. The total main cost is at most
$(2c^2+o(1))\ln X$, or $o(m)$ for the sparse case.
Thus each mixed moment vanishes. Apply the maximum
argument in §§1–3 on each block then take $n$ sufficiently
large. This proves (10).

### One common late cutoff

For $B=o(s)$, $s=o(m)$, (10) still holds for shortening
any fixed nonempty subset of the remote columns to depth
$d=m-s$ leaving the others unchanged, with arbitrary
report-dependent twists. Use the recurrence in §1, with
the $n-1$ extra increments now also including the ratios
of the next rotation to the square of the preceding
rotation, and corresponding differences of the twists.
These increments are jointly Haar in the limit over rows
by (8) on the bounded number of distinct entering sites
at depth $d$, whose total cost is $o(m)$. Include the
initial rotations and twists in the maximized angle.
The same optimization gives the conclusion.

## 7. A cutoff closer to the original

Shorten all four remote columns to a common depth
$m-s$, $1<c\le s/\log_2 m$, $s=o(m)$, where $c$ is fixed.
Write $Q$ for the resulting turn. Then for every growing
interval of consecutive starts as in §6,
$$
 \boxed{\displaystyle
   \mathbb E_t\sup_\theta|\mathbb E_r e(Q+\theta r)|
                        \le \mathcal C(c^{-4})+o(1).}           \tag{11}
$$
The twist is real. In particular, taking $c=1.179$ gives
the first bound in the introduction.

On $n$ consecutive starts as in §6 the shifted angles
satisfy the recurrence of §1. Denote the $n-1$ increments,
including the differences of aligning rotations and
linear twists, by $E_j$. Choose fixed
$1/c<a<a'<1$ and mark index $j$ if any of its four
entering inputs is hit by a prime in
$(2^{as},2^{a's}]$ not dividing $H$ or any nonzero
difference between the $4(n-1)$ input offsets.
The marks converge jointly to independent Bernoulli
variables of miss probability $(a/a')^4$.
Indeed the transfer of §5 applies to all these reports
of cost $o(m)$ without the condition $B=o(s)$.
Excluded primes number $O_n(m)$, of negligible reciprocal
mass since $ac>1$. In the independent model the probability
that a given set of $k$ times are all unmarked is the
product of $1-4k/q$, which tends to $(a/a')^{4k}$ by Mertens.

In every subsequential limit conditional on the marks,
the marked increments are independent Haar, independent
also of the other increments. To see this take any mixed
integral Fourier mode with a nonzero coefficient at a
marked time, also testing its entire mark pattern.
The proof of §5 applies with this fixed coefficient
and an arbitrary fixed twist (the combined frequency).
Erase the least retained prime hitting any of the four
sites at this index, specifying also which site it hit.
All restorations at that site preserve the pattern.
The only cost changed from §5 is the number of exclusions.
Use a cap $s^2$ for hits in the marked range, of bounded
expected count. The combined reciprocal cost is then
$O_n((m+s^2)2^{-as})=o(1)$, also for the divisors of
the twist denominator. Carry Density still applies since
$a>0$ and $a'<1$. This gives the conditional assertion
by Fourier approximation.

In the maximization of §1 the shifts $u_j$ obey
$u_j=2u_{j-1}+E_j$ starting with $u_0=0$.
After conditioning on the marks and unmarked increments
in the limit, each marked shift is therefore fresh Haar.
An unmarked shift can be arbitrary given the past.
Iterate (2) in this order. Average the maximum over initial angles
as in §1. For each fixed $n$ we can take the limit along
any subsequence with a joint limiting law of the
increments and marks, by continuity of the maximum.
The limiting law obeys the hypotheses just proved.
Thus (6) gives the upper bound $\mathcal C((a/a')^4)$
upon taking $n$ to infinity. Let $a\downarrow1/c$,
$a'\uparrow1$ to obtain (11).

### A common cutoff for the original signed pairs

When all eight columns stop at depth $m-s$, at each
fixed row on the ordinary scan one instead has
$$
       \sup_\theta|\mathbb E_t e(Q+\theta t)|
                   \le \mathcal C(c^{-8})+o(1).
$$
For every $s\ge1.086\log_2 m$, $s=o(m)$, we may take
$c=\sqrt{1.179}$. This gives $<.83486$ for large $X$.

Indeed repeat the mark argument with all eight sites at
each advance, averaging over $t$ as in §1, at stride one
instead of $H$. Here the size factors in $V$ may not
be frozen over the entire scan. Divide it into consecutive
blocks of length $\lfloor X^{.8}\rfloor$ with negligible
remainder. On each block freeze the size factors at their
initial values, costing $O_n(2^s X^{-.2})=o(1)$ in turns.
Apply the transfer and erasure proof above over this
block, with $t$ the variable in place of $r$. All primes
are now variable and the reports still have cost $o(m)$.
The combined linear twist is arbitrary. Distinct labels
give disjoint residues for every retained prime after
the same exclusions. Thus the probability of misses at
$k$ specified advances tends to $(a/a')^{8k}$, and
the conditional assertion for marked increments follows
as before. These block comparisons prove the required
joint limit over the ordinary scan. The same optimization
then gives the claimed bound.

## 8. Adaptive twists after revealing all the later slots

In §5 allow arbitrary real $\theta(\mathcal R)$
also when $3c_0<.8$. This extends §6 to $c<\sqrt{2/15}$
for arbitrary report-dependent twists and permits every later slot report in all four remote columns.

### Transfer after fixing the visible hits

Keep §5 through the per-modulus bound preceding (9).
Include the row modulo the product $D_s$ of
all primes $\le m/\sqrt B$ as visible data.
At a visible assignment take
$$
      A=D_s\prod_{q\text{ large visible hit}}q ,
$$
using only nonconstant hit tests. Each listed assignment
specifies one class $a_0\bmod A$. Every expansion term
for this candidate enforces that class and has $A\mid D$
since the hit support is part of its modulus.
Conversely $A,a_0$ determine $\mathcal R$, since the
remaining visible large primes report no hits.

Use only terms with
$$
       A\le X^{\delta+o(1)},\qquad D/A\le X^{2\delta+o(1)}.
$$
Indeed all positive hits together cost at most $X^\delta$
in the listed patterns, and the two other supports use
at most $X^{2\delta}$. Require the product of the hidden
nonconstant positive hits to be $X^{o(1)}$ by an indicator on the
full tested table. Its log expectation is $O(\ln Y_1)=o(m)$
in both the actual and independent models by Mertens
and the single-class bound. Choose the little-oh threshold
slowly by Markov. Thus we lose $o(1)$ in both means,
and the stated bounds hold. Over the possible visible
states
$$
                \sum_{A,a_0}1/A
           \le\prod_{q>m/\sqrt B}(1+h_q/q)=X^{o(1)} .
$$

Write $r=a_0+A v$ on this class, with $N_A\asymp X^{.8}/A$
consecutive values of $v$. For each $A,a_0$ the new
twist $A\theta$ is fixed. Apply the menu argument of
§5 **with one frequency on this progression**.
Explicitly take $\lambda>0$ small with $3\delta<.8-6\lambda$,
choose $a/d$ reduced with
$$
     d\le N_A X^{-2\lambda},\qquad
   |A\theta-a/d|\le 2X^{2\lambda}/(dN_A).
$$
In place of (9) use zero when $d>X^\lambda$, otherwise
$$
   F(U)e(\theta a_0)e\left(\frac a d\frac{Z-a_0}A\right)
                        \mathbb E_v e((A\theta-a/d)v),
$$
with the same hidden-hit indicator in $F$. In the
independent model $(Z-a_0)/A$ is profinite integral
on the designated class. In using the expansion one
may give the table value zero off that class, since
each term with the candidate assignment imposes it.

For each term put $D'=D/A\le N_A X^{-5\lambda}$.
The progression correction in the outer density is
$O(1/N)$ per term and so negligible. For $d\le X^\lambda$
the class comparison of §5 on $v$ costs
$O(X^\lambda/N_A)$ normalized on the progression.
Summed over $D'$ this saves a fixed power by the
$X^{o(1)}$ coefficient bound at each $D$.
For $d>X^\lambda$ use $O(X^{-\lambda}/D')$
except at $\|D'A\theta\|\le D'X^\lambda/N_A$.
For $D'\asymp T$ the exceptions satisfy
$\|D'a/d\|\ll TX^\lambda/N_A$. There are none
for $T<X^{\lambda/2}$ and otherwise at most
$O((1+T/d)(1+dT X^\lambda/N_A))$. Dividing by $T$
again saves a fixed power. All these bounds sum over
the visible assignments with outer weights $1/A$.

Now undo the exceptional hidden-product indicator in the
model at cost $o(1)$ before erasure. At unlisted visible states
we may give the model table value zero, where here
unlisted means $A>D_s X^\delta$, a condition solely on
visible data. In fact expansion terms never use these
states. In the erasure of §5 the modulus $A$, class
$a_0$, denominator $d$ and character are unchanged
on altering a private prime $q\nmid d$ because $q\nmid A$.
Thus (8) there
holds without any menu condition.

### Revealing every later slot

In (10) allow $\mathcal R_t$ also to include
all divisibilities through $m^{10}2^{(m-j)_+}$ in all
four remote columns at every depth $m-s<j\le L$.
For the leading depth $m-s$ one may include three of
the four columns at this precision if a nonzero change
is guaranteed on the remaining column. All rotations,
masks and real twists can depend arbitrarily on these
reports. The bound holds for $c<\sqrt{2/15}$.

Indeed in the proof of §6 a nonzero Fourier vector has
first active time $a_*$. Thus **none** of the earlier
reports occur in the product. At $a_*$ the distinguished
site is still private from the permitted reports, and
every later time uses only deeper physical positions.
Keep $j$ indexed by physical depth and allow prime
cutoff enlarged by $2^n$ at a block of fixed length
$n$, since the original depth at a later time
is $j-a$. This costs $o(m)$ in additional budget,
easily absorbed in §5. The combined main cost is
$(2c^2+o(1))\ln X$ and the small reports still cost
$o(m)$. Thus the preceding adaptive estimate applies to each
nonzero Fourier mode in the proof of (10).

In particular the prefix ending just before $m-s$
satisfies (10) even after revealing every later
report, with one private site at the first missing depth.
By the frozen Euler products of §5 the revealed data
approximate the individual turns of all these later slots
with total error $o(1)$, uniformly on rows.

## 9. Bounded Fourier tests with all later reports

Use §§5, 6 and 8 and put $w=\min(s,m/s)\to\infty$. There is a constant
$\kappa>0$, for the prescribed asymptotic ranges, for which the left side of (10) remains
below $.67946$ when the factor
$g(\mathcal R_t)e(\theta(\mathcal R_t)r)$ is replaced by
any test
$$
       P_{\mathcal R_t}(r)=\sum_\nu c_\nu e(\theta_\nu r),
       \qquad \sum_\nu |c_\nu|\le\exp(\kappa w),\quad
            |P_{\mathcal R_t}(r)|\le1.                         \tag{12}
$$
Each report may choose all coefficients and real frequencies.
The unit bound is required on every row for each report
separately. Allow all the changes of §8, revealing all later
remote slot reports, and $c<\sqrt{2/15}$. This includes
the complete actual prefix ending just before $m-s$.
The exact intact gain remains open.

### Transfer with exponentially many coefficients

First replace $\exp(\kappa w)$ by $\exp(o(w))$. We show
that (8) in §5, with §8's stronger budget,
remains $o(1)$ with (12) in place of its test.
Fix $0<\epsilon<1/4$ as in the private prime erasure.
Restrict on the actual rows to at least one private hit
in that interval. This costs at most
$\epsilon/(1-\epsilon)+o(1)$ directly by row boundedness
and the actual report transfer applied to the indicator.
The same argument discards the excessive hit count
$>m^3$. Include the restrictions in the full table.

Use the §8 expansion on actual rows before splitting into
individual frequencies. Its mean absolute error is $o(1)$
since each candidate report gives a bounded test. For the
retained terms compare frequency by frequency with the
independent model. Candidate choices at fixed $A,a_0$ use
the same list of frequencies. Thus the power savings from
§8 absorb the additional factor $\exp(o(w))$.

The model table after this comparison can have size
$\exp(o(w))$. To undo the expansion, we need its model
mean absolute error on unit tests to be $\exp(-\Omega(w))$.
Here are the details. The total log product $Z$ of large
positive hits is a sum of independent terms in $[0,Cs]$
for fixed $C$, with mean $\le(c_0+o(1))\ln X$. For any
subfamily the tail
$$
                   \Pr(Z>\delta\ln X)\le\exp(-\Omega(m/s))
$$
follows by applying the exponential moment of parameter
$\lambda/s$ for sufficiently small fixed $\lambda>0$.
Indeed the log moment is at most
$(\lambda/s)(1+O_C(\lambda))\mathbb E Z$.
Consequently the independent means of the squares in
Affine Budget §4 have relative error $\exp(-\Omega(w))$
compared with the exact pattern probabilities, uniformly
over all listed patterns. The unlisted mass has the
same bound. The aggregate absolute error on unit tests
therefore has this bound by positivity. The hidden hit
product bound of §8 may use $X^{\delta'}$ for
fixed sufficiently small $\delta'>0$ inside the available
slack. Its log expectation is $O(s)=o(m)$, so the
independent tail above $\delta'\ln X$ has the same
exponential bound, and its actual tail is $o(1)$ as
required. When discarding terms by active prime count
in §5 take $k\ge m^{.7}$ in addition to the stated
conditions. The exponential-series tail then costs
$\exp(-\Omega(k))$ and $k\gg w$.
This justifies undoing the expansion in the model on
the combined table.

Now erase in each model term as in §8. Given the visible
reports every frequency and coefficient is fixed, and
terms with a private prime dividing the corresponding
denominator cost $O(m2^{-\epsilon s})$ per unit coefficient
in conditional mean. In the remaining terms Carry Density
gives a saving $\exp(-\Omega_\epsilon(s))$ on restoration,
since all polynomial losses are $\exp(o(s))$.
The visible assignments are unchanged by erasure, hence
the bound on the coefficient sum applies at each erased
state. The aggregate error is $o(1)$. Send
$\epsilon\downarrow0$ to prove the extension of (8).

### Unit rotations without revealing earlier reports

Choose witnesses on consecutive starts and absorb
aligning constants into the polynomials. For every actual
row and each time in the fixed block independently,
replace the polynomial value $z$ by a random unit
$\zeta$ with
$$
                 \mathbb E[\zeta^k\mid z]=z^k,\quad k\ge1.
$$
Use the point mass for $|z|=1$, otherwise the Poisson
density $(1-|z|^2)/|\zeta-z|^2$ against Haar.
This preserves the objective on averaging. In every
joint Fourier moment of the rotations times the change
units one now gets factors $P^k$ or $\bar P^k$ at its
nonzero indices, and **no** factor at a zero index.
Thus the first active index in §8 is still
private. Products of fixed powers of these tests are
bounded by one on every row and have coefficient sum
$\exp(o(w))$. Apply the preceding transfer to obtain the same independent
Haar limit. The same Bellman optimization yields
$\mathcal C(0)+o(1)$ in (10). Therefore a sufficiently
small positive fixed $\kappa$ works in (12) with the
threshold $.67946$. Otherwise take counterexamples
along an increasing sequence of scales with
$\kappa\downarrow0$, contradicting the strict margin.
All little-oh hypotheses are understood with prescribed
rates for this last uniform assertion.

### A true mean-square constraint in place of a pointwise bound

For the same (10) in §§6 and 8 let the test (12)
instead satisfy
$$
             \sum_\nu|c_\nu|\le\kappa w,
                  \qquad \mathbb E_r |P_{\mathcal R_t}(r)|^2\le 1,
                                                               \tag{13}
$$
where the coefficient condition holds at every report,
but the second bound is only in the actual row law at
each start. Then for some sufficiently small fixed
$\kappa>0$ the left side of (10) is below **$.75336$**.
In particular, for the changed unit $F_t=e(A_i+Z_t)$,
the combination of tests on translated Fourier grids
gives
$$
 \mathbb E_{t\in\mathcal I}\sup_{\xi,\ |J|\le\kappa^2 w^2}
         \left(\sum_{k\in J}|\widehat{F_t e(\xi r)}(k)|^2
          \right)^{1/2}<.75336 ,                              \tag{14}
$$
where $J$ is any subset of the $N$-point grid and
$\widehat F(k)=\mathbb E_r F(r)e(-kr/N)$. This
follows by duality and Cauchy. The frequency sets and
translations may be chosen separately at every start.
No omission of exceptional cutoffs is needed.

#### Independence of a single rotation from the future

As before first take coefficient bound $o(w)$.
Align the real parts on each start of a fixed block
of length $n$, including any fixed reference rotations
in the tests. At offset $a$ put
$$
       Z'_a=e(Z_{t+a}) P_{\mathcal R_{t+a}}(r).
$$
Take any subsequential limiting law of the complex
vector in the actual row measure. This is legitimate
by tightness and each coordinate has second moment at
most one. Then, in this limiting law,
$$
   (Z'_a,Z'_{a+1},\ldots,Z'_{n-1})
   \ \stackrel{\rm law}=\ (e(v)Z'_a,Z'_{a+1},\ldots,Z'_{n-1})
                                                               \tag{15}
$$
for each deterministic $v$. This does not assert
independence of the magnitudes.

To prove (15) it suffices to test products of smooth
compactly supported functions $f_k$ of the complex
coordinates with prescribed angular characters
$f_k(e(u)z)=e(ku)f_k(z)$, with a nonzero character at
$a$. Indeed smooth products determine the law and
their angular Fourier expansions converge absolutely
by bounded angular derivatives on compact supports.
In each such product take the changes $e(kZ_{t+j})$
outside the functions. Each remaining factor is of
the form $f_k(P_{\mathcal R_{t+j}}(r))$.

Use Fourier inversion on the plane, first cutting off
the integrable transform of $f_k$ on a fixed large disk,
with arbitrarily small uniform error. At fixed frequencies
the product is a unit exponential of a real linear
combination of real and imaginary parts of the $P$'s.
It is bounded by one on every row for every report, and
has an absolutely summable real Fourier expansion with
coefficient sum $\exp(o(w))$ by the exponential series
and convolution of coefficients. The expansions can be
truncated uniformly if finite sums are required. Thus the transfer above
applies by exactly the earliest active argument of
§8, since there are no factors from times before
$a$. Integrating the uniform $o(1)$ and removing the
cutoffs proves (15).

#### An exponential moment bound with weights chosen from the future

The unchanged remote turn doubles up to $o(1)$ in mean
chord as in §6. This approximation costs $o(1)$
even against (13) by Cauchy, since the chord is bounded.
Consequently the limiting upper bound on the sum of
the $n$ aligned real means is
$$
             \mathbb E\max_x
                    \sum_{a<n}\Re(e(2^a x) Z'_a).
$$
The maximum is continuous of linear growth so the
second moment bounds justify this passage to the
limiting law.

Take $\lambda>0$. Let $G(z)=I_0(\lambda\sqrt z)$ for
$z\ge0$, where $I_0(v)=\int_0^1\exp(v\cos(2\pi y))dy$.
Then $\ln G$ is concave. Indeed
$G(z)=\sum_{k\ge0}(\lambda^2 z/4)^k/(k!)^2$ and
$G'(z)/G(z)$ is $\lambda^2/4$ times the weighted mean
of $1/(k+1)$ with those weights. This decreases with
$z$ as the relative weight of larger $k$ increases.
Put $D=G'(1)/G(1)$. For each fixed $x$, integrating
rotations in (15) successively at $a=0,1,\ldots,n-1$
gives
$$
 \mathbb E\exp\left(\sum_{a<n}
       [\lambda\Re(e(2^a x) Z'_a)-D|Z'_a|^2]\right)
                     \le (e^{-D}G(1))^n.                      \tag{16}
$$
Indeed the first remaining factor is replaced under
rotation by $e^{-Dz}G(z)\le e^{-D}G(1)$ at $z=|Z'_a|^2$.

Replace $x$ by a point of the $2^n$-grid at expected
cost $O(\sum_{a<n}2^{a-n}\mathbb E |Z'_a|)=O(1)$
in the sum. Bound the penalized maximum by the log of
the sum of its exponentials over the grid and use
Jensen and (16). Returning the penalty costs at most
$nD$. Dividing by $\lambda n$ and then letting $n$
increase gives the bound
$$
            \frac{\ln(2I_0(\lambda))}{\lambda}.
$$
At $\lambda=2.4$ this is below $.75336$ by the displayed
series through degree ten and a geometric tail.
The same diagonal argument as above gives the result
with small fixed $\kappa$.
