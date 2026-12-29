# Gaussian fluctuations of the omitted cosines at every start

Over consecutive times on a common row, the true omitted
cosines have a Gaussian limit after centering by their exact
means and scaling by their standard deviation. This standard
deviation is of order $(\sqrt{\ln m}/w)^{1/2}$ on windows of
length $\sqrt{\ln m}\ll w\le m$ with $w/\sqrt{\ln m}\to\infty$.
Sections 2–4 give the variance and large deviations estimates.
Section 7 proves the Gaussian limit and all fixed moments.

The intact actual angles have the same one-step corrections.
Section 5 determines the sharp minimum temporal cosine loss
permitted by these corrections if the initial angle is free.
It gives an unconditional bound for the actual first harmonic
on almost every row, still above the predicted agreement level.
No departure of the intact readings from the omitted law has
been established.

Use [Critical Spectrum](paired-intact-critical-spectrum.md)
with the original odd pairing, strict gap $G$, legal step $h$,
both references and $r$ uniform on the original $N$ rows.
Write
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad R=\sqrt B,
 \quad b=\ln2,\quad u=1/4,\quad M=m e^{uR},\\
 P=m/10,\quad h=2p_*\prod_{p\le P}p,\quad
 N=\lfloor X^{.8}\rfloor,\quad L=\lfloor\log_2(X/M)\rfloor,
 \quad \rho=e^{-2u^2/b}.
 \end{gathered}
$$
Here $p_*\asymp m^3$ is the step prime and $N\le r<2N$.
Use $e(y)=\exp(2\pi\mathrm i y)$, $\Delta_h f(y)=f(y+h)-f(y)$,
$F_P(n)=\prod_{p\mid n,\ p\le P}(1-1/p)$ and
$$
 V(n)=nF_P(n)-\varphi(n)-\mathbf1_{(n,\prod_{p\le P}p)=1},
 \qquad
 D_k(y)=\sum_{1\le j\le k}2^{-j}\Delta_G\Delta_h V(y+j).
$$
At a fixed scan anchor $t$ and a fixed reference $i=0,1$ put
$$
 \begin{gathered}
 x_s=t+2hr+s,\qquad y_s=t+ih+s,\qquad
 A_s=D_L(x_s)-D_m(y_s),\\
 U_s=A_s-D_\infty(x_s)+D_\infty(y_s).
 \end{gathered}
$$
Thus $A_s$ and $U_s$ in this note denote $A_i(t+s,r)$
and $U_i(t+s,r)$ of Critical Spectrum.
Use the **same** row for all consecutive times $0\le s<w$.
Take $R=o(w)$ and $w\le m$, allowing $O(m)$ extra translates
at the scan endpoints. All estimates below are uniform. Put
$$
              n_w=\min(w/R,m/B),\qquad
              C_U(r)=\frac1w\sum_{s<w}\cos(2\pi U_s)
$$
and define $C_A$ analogously.

## 1. Results

For any deterministic $|a_s|\le1$ and $0<\eta<1$,
$$
 \begin{aligned}
 &\Pr_r\left(
  \left|\frac1w\sum_{s<w}a_s\big(e(U_s)-\mathbb E_r e(U_s)\big)\right|
                      >\eta\right)
             \ll_\eta \exp(-c\eta^2 n_w), \\
 &\operatorname{Var}_r\left(\frac1w\sum_{s<w}a_s e(U_s)\right)
                     \ll R/w .
 \end{aligned} \tag{1}
$$
For complex variables use the mean squared modulus convention.
In fact
$$
   \operatorname{Var}_r C_U\asymp R/w,\qquad
   \mathbb E_r|C_U-\rho|^2\ll R/w+(\ln B)^2/B.                \tag{2}
$$
Here $c>0$ is absolute. The bias estimate uses the uniform
[Poisson (1)](paired-poisson.md). For any subset of rows
$E$, even chosen after inspecting the whole trial,
$$
  \frac1w\sum_{s<w}\mathbb E_r\mathbf1_E\cos(2\pi U_s)
             =(\rho+O(\eta)+o(1))\Pr(E)+O_\eta(e^{-c\eta^2 n_w}).
$$
Thus the relative error is $o(1)$ simultaneously on all
subsets of proportion at least $\exp(-o(n_w))$, including
at $w=\lfloor m^{.49}\rfloor$ or $w=\lfloor m/k\rfloor$
for $k\to\infty,\ k\le\sqrt m$. The same estimate
holds for the average of the **absolute values** of the
individual discrepancies
$|\mathbb E_r\mathbf1_E(e(U_s)-\rho)|$, with main term
zero. Indeed choose $a_s$ in (1) to align these numbers
before taking absolute values. For every row set, the
variance bound in (1) gives in particular
$$
  \frac1w\sum_{s<w}|\mathbb E_r\mathbf1_E(e(U_s)-\rho)|
    \ll \sqrt{\Pr(E)R/w}+\Pr(E)\frac{\ln B}R.
$$

For the genuine intact units we have the following
unconditional consequence. Put
$$
  d_*=\sum_{j\ge1}\left(1-\frac{\sin(\pi/2^j)}{\pi/2^j}\right)
                      =.49712271759\ldots .
$$
For each fixed $\eta>0$,
$$
               \Pr_r(C_A>1-(d_*-\eta)/R)
                   \ll_\eta\exp(-c_\eta n_w).                \tag{3}
$$
In fact this is the sharp bound from the full sequence of
one-step corrections with a freely adjustable initial phase.
Uniformly for every fixed $\eta>0$ except for a proportion
$O_\eta(\exp(-c_\eta n_w))$ of the original rows,
$$
 \left|
    R\min_{\theta\in\mathbb R/\mathbb Z}
       \frac1w\sum_{s<w}(1-\cos(2\pi(U_s+2^s\theta)))-d_*
 \right|\le \eta .                                            \tag{4}
$$
The actual angles have this form with one **specific**
$\theta=A_0-U_0$ by exact doubling. An actual estimate
down to the level $\rho$ needs further information on this
initial phase. Section 6 gives one alternative.

## 2. The finite prime model

For shift $s$ let the four columns be indexed by
$c\in\{0,h,G,G+h\}$ with signs $\sigma_c=+,-,-,+$.
At label $l$ use
$$
 x_{s,c,l}=t+2hr+s+c+L+l,\qquad
 v_{s,c,l}=-\sigma_c 2^{-L-l} x^0_{s,c,l} F_P(x_{s,c,l}),
$$
where $x^0$ is at $r=N$. The small-prime factor is
constant on the rows. With $H_0=\lceil20B\rceil$, form
$$
 W_s=e\left(\sum_{c,\ 1\le l\le H_0}v_{s,c,l}
     \left(1-\prod_{P<p\le m^4}
                (1-\mathbf1_{p\mid x_{s,c,l}}/p)\right)\right).
$$
Treat the step prime $p_*$ deterministically throughout.
Up to a fixed rotation $\zeta_s$ satisfying
$|\zeta_s-1|\ll1/B$, we have
$$
                 e(U_s)=\zeta_s W_s+O(m^{-3/2}).             \tag{5}
$$
Indeed the endpoint indicators cancel between the columns
separated by $h$. The discarded prime tail at an input of
size $O(X)$ costs $O(m/m^4)$ in Euler factor by counting
its prime divisors. The total error is
$O(M(m^{-3}+Nh/X+2^{-H_0}))$, using the geometric tail
and $V(n)\le n$. The reference rotation follows from
[Disjoint (5)](paired-disjoint.md). In this model all
unforced primes are units of the stride. In the independent
model use one independent uniform residue of $r$ per prime
other than $p_*$. Each prime report specifies its hit residue
if any, and a miss otherwise.

The same approximation, with only label $l=1$ at twice
its weight, holds for the unit of the turn
$$
     \beta_s=2A_s-A_{s+1}=2U_s-U_{s+1}\pmod1.                  \tag{6}
$$
Indeed its remote part is
$-2^{-L}\Delta_G\Delta_hV(t+2hr+s+L+1)$ modulo one.
The deterministic reference correction is $O(1/B)$
in distance to zero.

### 2.1 Uniform transfer

For any sublist of labels and any sublist of model primes,
denote by $\lambda$ the expected number of positive reports
in the independent model. When $\lambda\le c_0 m/B$ for
a sufficiently small absolute $c_0$, the laws of the entire
report in the two models have total variation distance
$$
                            O(e^{-c_1m/B}) .                  \tag{7}
$$
To verify this take $d=\lfloor c_2m/B\rfloor$ with $c_2$
sufficiently small, then $c_0$ much smaller. Expand an
arbitrary bounded test of the reports into mixed differences
from all misses, retaining degrees below $d$. The error on
$J$ positive reports is at most $2\cdot3^d\binom Jd$ by
summing the bounds $2^l$ for the order $l$ terms, using
$\binom Jl\le\binom Jd\binom dl$ if $J\ge d$. Every
joint prescription of $d$ hit residues has probability at
most twice the model probability by CRT since
$m^{4d}\le N$. Thus the mean error in either law is at
most $4\cdot3^d\lambda^d/d!$. For retained terms the
absolute CRT rounding cost is at most
$N^{-1}(1+2m^8)^d$, by counting choices of primes,
residues and coefficients. This proves (7).

In particular for any two times in (5) the transfer is
valid since $\lambda=O(B)$ by Mertens. Hence in calculating
variances of temporal averages of the units we may use
the **single common independent model for the entire
window**, with error $O(m^{-3/2})$, by expanding into
individual pairs. No joint transfer over the whole window
is necessary for this conclusion.

## 3. Variances

Let
$$
   b_p=\sum_{l\ge1}\min(1,M2^{-l}/p).
$$
Then $b_p\ll1+\ln(M/p)$ for $p\le M$, $b_p\ll M/p$
for $p>M$, and
$$
      \max_{p>P} b_p\ll R,\qquad
      \sum_{p>P} b_p^2/p\ll R .
$$
Indeed below $M$ the reciprocal prime sum is $O(1/R)$,
and above $M$ use geometric decay on prime dyads.

In the independent model changing the residue at one
prime can change $\sum_{s<w} a_s\zeta_s W_s$ by $O(b_p)$.
For a fixed residue the number of distinct hit positions
per column in $1\le s+l\le w+H_0$ is $O(1)$ since
$w\le m$ and $p>P$. Each position has combined influence
$O(b_p)$ over the times by the Lipschitz bound on the
exponential and the trivial bound two. A prime is active
with probability $O((w+H_0)/p)$, which would suffice for
$w\ge B$. To include $w<B$, bound the expected absolute
change from the all-miss outcome at this prime by
$O(w b_p/p)$ by summing each label separately. The
martingale of conditional expectations as successive
residues are revealed therefore has conditional variance
bound $O(w b_p^2/p)$ per increment. Indeed the comparison
to the known value with that prime absent is valid uniformly
in the other residues. Summing gives variance $O(wR)$,
proving the upper bound in (1) and (2) by (7).

### 3.1 The matching lower bound

Use the independent model, including all primes of §2.
Fix $0<y_1<y_2<u$, say $y_1=.05,y_2=.1$, and take primes
in $(m e^{y_1 R}, m e^{y_2 R}]$. Put
$H=\lceil(u+2)R/b\rceil$. Remove primes where any two
of the $4H$ hit classes at a single shift coincide.
This condition is independent of the shift. The reciprocal
sum removed is $O(H e^{-y_1R}/B)$ because there are
$O(H)$ distinct nonzero differences of logarithm $O(m)$.
Write $\mathcal B$ for the remaining band. At each
$p\in\mathcal B$ let $E_p$ be the event of any hit on
these $H$ labels at **any** of the $w$ times. Then
$$
    \operatorname{Var}\left(\sum_{p\in\mathcal B}
                 \mathbf1_{E_p}\right)
              \le \sum_{p\in\mathcal B}\Pr(E_p)
              \ll (w+H)/R\ll w/R.                           \tag{8}
$$
Also $\max_p\Pr(E_p)=o(1)$ since $w\le m$.

Fix $s$. Subtract the unit with prime $p$ absent, which
is independent of $E_p$. In the difference keep only
the effect of $p$ on labels $l\le H$ and replace the
multipliers from the other large primes in that effect by
one. The mean absolute error is
$$
    O\!\left(\frac M{p^2}\left(
               2^{-H}+\frac1{P\ln P}+\frac1{p_*}\right)\right)
                      =o(1/p).
$$
This uses the probability $1/p$ of the named hit, independence,
and the sum of reciprocal prime squares for the other
factors. At a retained hit the event $E_p$ holds, and the
mean of $\zeta_sW_s$ with $p$ absent is $\rho+o(1)$
by (5), (7), Poisson and $H/p=o(1)$. Therefore
$$
 \operatorname{Cov}(\Re(\zeta_s W_s),\mathbf1_{E_p})
    =-\frac\rho p\sum_{c,l\le H}
          \left(1-\cos(2\pi v_{s,c,l}/p)\right)+o(R/p).
$$
The error is uniform. For any $l\le (u-y_2)R/(2b)$ the
sum over $p\in\mathcal B$ of $p^{-1}$ times that cosine
is $o(1/R)$, uniformly. Indeed restore the removed primes
and apply the prime integral argument of
[Poisson §4](paired-poisson.md). The absolute phase
throughout the band is between $e^{\Omega(R)}$ and
$e^{O(R)}$ by Mertens, giving an exponentially small
oscillatory integral and negligible prime-counting error.
The reciprocal sum of the band is
$(y_2-y_1+o(1))/R$. All other $1-\cos$ terms are nonnegative,
so the total covariance is negative and bounded away
from zero, uniformly for each $s$. Average over $s$ and
use Cauchy with (8), then transfer this variance lower
bound back by §2.1. This completes (2).

## 4. Large deviations

First consider a single interval of length
$$
                 R\ll w\le c_3 m/R
$$
with $c_3$ sufficiently small. Keep the labels through
$H_0$ but only the primes through $U=M e^{2R}$, still
allowing the deterministic $p_*$. The expected number
of positive reports is
$O((w+B)/R)$ by Mertens, so the entire record transfers
by (7).

Any omitted variable prime $U<p\le m^4$ which has a hit
affects the sum of units by $O(M/p)=O(e^{-2R})$ in total,
as in §3. If $J$ such primes have hits, then
$$
    \Pr(J>w e^R)\ll\exp(-c_4 n_w).
$$
Indeed the model mean is $O(w+B)$ by Mertens. For
$d'=\lfloor c_5\min(w,m/B)\rfloor$ with $c_5$ small,
the same CRT argument gives
$\mathbb E\binom J{d'}\le 2(O(w+B))^{d'}/d'!$,
and the claimed estimate follows by the factorial moment
bound since $B=R^2$. The same tail holds in the independent
model. In particular the effect of the omitted variable
primes on the sum is $O(w e^{-R})$ except at this cost.
Their mean contribution in absolute value is $O((w+B)e^{-2R})$
directly by first moments.

For the retained model use the martingale estimates of §3,
with increments bounded by $O(R)$ and total conditional
variance $O(wR)$. For a centered real increment $Z$ with
$|Z|\le K$, the conditional exponential moment at
$|\lambda|\le1/K$ is at most
$\exp(2\lambda^2\mathbb E[Z^2\mid\text{past}])$
by Taylor's inequality. Apply this to real and imaginary
parts at $\lambda=\pm c_6\eta/R$ for small fixed $c_6$.
This gives a tail $O(\exp(-c_7\eta^2 w/R))$ at level
$\eta w/2$. Transfer by (7), with the preceding truncation
and (5), to prove (1) on these intervals. For larger $w$
split into comparable intervals of lengths between
$c_3 m/(3R)$ and $c_3m/R$. Their number $O(R)$ is
absorbed in the exponent at each fixed $\eta$, and all
interval centered means within $\eta$ imply the same
for the weighted average. This proves (1).


## 5. The actual first harmonic

The one-step turn $\beta_s$ in (6) is a genuine observable
from the intact finite lists. We prove a limit for every
fixed window of these turns, at the scale of rare occurrences.

### 5.1 A local law

For fixed $a\ge1$ and any continuous real $F$ on the
$a$-torus with $F(0)=0$ which is Lipschitz near zero, put
$$
   \mathcal I(F)=4u\sum_{j=1}^a\int_0^1
                      F(0,\ldots,0,x,0,\ldots,0)\,dx
$$
where $x$ occupies slot $j$. Then for each fixed $\eta>0$
$$
 \Pr_r\left(
  \left|\frac Rw\sum_{s=0}^{w-a} F(\beta_s,\ldots,\beta_{s+a-1})
                        -\mathcal I(F)\right|>\eta\right)
                        \ll_{F,\eta} e^{-c_{F,\eta} n_w}.       \tag{9}
$$
The statement also holds for bounded functions continuous
away from the coordinate cuts $x_j=1/2$, still Lipschitz
in a neighborhood of zero, by continuous upper and lower
bounds agreeing with the function near zero. For instance
multiply by a continuous cutoff vanishing near the cuts
and add or subtract the supremum bound times one minus
the cutoff. The error in $\mathcal I$ tends to zero as the
cut neighborhoods shrink. For the proof it suffices to
treat Lipschitz functions. Indeed on a small closed
neighborhood of zero extend $F$ to a Lipschitz function
on the whole torus, using the infimum of its values plus
the Lipschitz constant times distance. Approximate the
remaining continuous function, vanishing near zero, by
Lipschitz functions also vanishing on a fixed smaller
neighborhood. Enclose the error between plus and minus
a small multiple of a Lipschitz cutoff vanishing near zero.
This permits squeezing in (9).

For a single fixed window retain only the primes $(P,U]$
as in §4. In the independent model its mean hit count is
$O_a(1/R)$, so two distinct positive primes cost $O_a(1/B)$.
Collisions between the $4a$ labels cost $O_a(1/B)$
as well since the distinct nonzero differences have logarithm
$O(m)$ in total, giving $O_a(m/B)$ prime divisors above
$P$. Their reciprocals sum to $O_a(1/B)$. The step prime
and the reference correction together cost $O_a(1/B)$ in turns. Thus
for the expectation of $F$ the only leading contributions
come from one prime at one label. These occur with weight
$1/p$ per label, up to $O_a(1/B)$ total error. The
single-label phase is $2v_{s,c,1}/p$ at the appropriate
time, with
$$
            M/B\ll|2v_{s,c,1}|\ll M .
$$
The primes above $M$ contribute $O_a(1/B)$ by the Lipschitz
bound at zero and $\sum_{p>M}M/p^2\ll1/B$.
The reciprocal sum of $(P,M]$ is $u/R+O(1/B)$, and their
phases tend to uniform for these normalized weights by
Poisson §4. Each fixed nonzero Fourier mode contributes
$O(\ln B/B)$ before normalization. This yields the mean
$\mathcal I(F)/R+o(1/R)$ uniformly.

For concentration use the same truncation and transfer
as in §4. Now each prime affects at most $O_a(1)$ summands
since each $\beta_s$ involves only one slot per column.
The total conditional variance bound for the retained
model is $O_F(w/R)$, by its hit probabilities and the
bounded change per prime. The contribution from the
primes above $U$ is $O_F(w e^{-R})$ outside the previous
exception, by Lipschitz continuity, and the other discarded
terms cost $O_F(w/B)$. Exponential moments at a sufficiently
small fixed parameter depending on $F,\eta$ give (9)
on the short intervals. For longer intervals split the
summation range into comparable pieces as in §4 with the
additional $a-1$ labels at the right of each piece.

### 5.2 Deterministic cost of an isolated correction

Write $g(x)=1-\cos(2\pi x)$ and
$$
         L_j(x)=\sum_{l=1}^j g(\|x\|/2^l),\qquad
         L_\infty(x)=\lim_{j\to\infty} L_j(x).
$$
These are uniformly Lipschitz functions, and
$L_\infty(x)\le\pi^2/6<2$ by $g(x)\le2\pi^2 x^2$.
Consider any sequence $z_s$ with $2z_s-z_{s+1}=\beta_s$
modulo one. For each fixed $j$ and $\epsilon>0$ there
are $H'\ge j+2$ and $\kappa>0$ with the following
property. If $\|\beta_{s+h}\|\le\kappa$ for
$0<|h|\le H'$, then
$$
         \sum_{v=s-j+1}^{s+H'}g(z_v)\ge L_j(\beta_s)-\epsilon.
                                                                    \tag{10}
$$

First take $\kappa=0$. If $\|z_{s+1}\|<\epsilon/(4\pi)$,
then the $j$ backward values $z_{s+1-l}$ satisfy
$2^l z_{s+1-l}=\beta_s+z_{s+1}$ for $1\le l\le j$.
They have distances to zero at least
$\|\beta_s+z_{s+1}\|/2^l$. Since $g$ is increasing on
$[0,1/2]$, their cost is at least $L_j(\beta_s)-\epsilon/2$.
Otherwise forward doubling starting at $z_{s+1}$ reaches
distance at least $1/4$ within boundedly many times
depending only on $\epsilon$. At that time and its
successor the cost is at least two, because
$g(y)+g(2y)=3-c-2c^2\ge2$ when
$c=\cos(2\pi y)\in[-1,0]$. Choose $H'$ large enough
to cover both times. Compactness of this finite torus
and continuity then give (10) for a sufficiently small
positive $\kappa$.

### 5.3 Proof of the sharp bound

Use a window of corrections from $s-2H'$ through $s+2H'$.
Choose a continuous Lipschitz cutoff $\psi$ on the
circle in $[0,1]$, equal to one near zero and zero at
distance $\ge\kappa$, and decrease $\kappa$ so that
$L_j(x)\le\epsilon$ on $\|x\|\le\kappa$. Sum the function
$$
 F=(L_j(\beta_s)-\epsilon)_+
       \prod_{0<|h|\le2H'}\psi(\beta_{s+h})
$$
over full windows. Its positive centers are more than
$2H'$ apart, so (10) pays these costs from disjoint
intervals of $g(z_v)$. By (9) this yields, outside the
stated exceptional set, a lower bound for
$(R/w)\sum_{v<w}g(z_v)$ arbitrarily close to
$$
        4u\int_0^1 L_\infty(x)\,dx=d_*
$$
by first taking $j$ large and $\epsilon$ small.
This holds simultaneously for every initial phase.

For the converse choose a specific real lift
$\widetilde\beta_s\in[-1/2,1/2)$ and use
$$
             z_v=\sum_{l\ge1}2^{-l}
                       \widetilde\beta_{v+l-1}
$$
where the corrections are set to zero at indices
$\ge w-1$. These values satisfy the required recurrence
on the window, so $z_v=U_v+2^v\theta$ for some $\theta$
modulo one. The summed cost changes on truncating at
$j$ by at most
$$
                2\pi\,2^{-j}\sum_{s<w-1}\|\beta_s\|,
$$
which is $O(2^{-j}w/R)$ at the required probability
by (9). Apply (9) also to
$F(x)=g(\sum_{l=1}^j2^{-l}\widetilde x_l)$ using its
allowed coordinate cuts. The right boundary costs $O(j)$
before normalization. Thus the normalized truncated
cost is arbitrarily close to $4u\int L_j$ for fixed $j$.
Letting $j$ be sufficiently large proves (4), hence (3).

## 6. An alternative for the actual sequence

Write $\theta_r=A_0-U_0$ modulo one. The subscripts here
denote the initial time, with the fixed reference $i$
still understood. Let
$$
 E(r)=\frac1w\sum_{s<w}
             \big(e(A_s)-\rho e(2^s\theta_r)\big),\qquad
 Z(r)=\lfloor 2^w\{\theta_r\}\rfloor .
$$
For every fixed $\eta>0$ and every set of integers
$\mathcal S$ we have
$$
   \Pr(|E|>\eta,\ Z\in\mathcal S)
        \ll_\eta |\mathcal S|\exp(-c'\eta^2 n_w) .             \tag{11}
$$
Indeed on one bin use (1) with the time weights
$e(2^s Z/2^w)$, since exact doubling gives
$e(A_s)=e(U_s)e(2^s\theta_r)$. The total error in the
average from bin rounding is $O(1/w)$, and the bias in
replacing $\mathbb E e(U_s)$ by $\rho$ is
$O(\ln B/R)$. Take a union bound.

In particular if the entropy of $Z$ is $o(n_w)$ then
$\mathbb E|E|^2=o(1)$. Indeed for any fixed $\eta$ all
but $o(1)$ probability lies in the at most
$\exp(c'\eta^2 n_w/2)$ bins of mass at least
$\exp(-c'\eta^2 n_w/2)$ by Markov on information.
Conversely a fixed positive proportion of rows with
$C_A>\rho+\eta$ requires entropy $\gg_\eta n_w$ in $Z$
and all but exponentially little of that event lies on
bins with individual mass $\le\exp(-c'\eta^2n_w/2)$.

Without any entropy condition the actual temporal average
satisfies
$$
 \left\|C_A-\rho\right\|_{L^2(r)}
   \le O\left(\sqrt{R/w}+\frac{\ln B}R\right)
     +\left(\frac2w\sum_{s<w} V_i(t+s)\right)^{1/2},           \tag{12}
$$
where $V_i(t+s)=\mathbb E_r(1-\cos(2\pi(A_s-U_s)))$.
This is (2) and Cauchy applied to the chord differences.
At reference zero, by [Excess (1)](paired-intact-excess.md), a fixed
positive failure of this law with $C_A$ in place of
$C_U$ on a positive proportion of interior anchors
therefore gives simultaneous gains of fixed positive
size on $\gg X$ starts for all but any fixed exceptional
proportion of legal step primes.

There is also a version for sparse row sets with smaller gains.
If $|C_A-\rho|>\eta$ on row proportion $\alpha$ at an
anchor, the original average $w^{-1}\sum_s V_i(t+s)$
is $\gg_\eta\alpha$ provided
$\alpha\ge\exp(-c''\eta^2 n_w)$ with $c''$ small.
Again take reference zero for the simultaneous conclusion.
In particular $X^{1-o(1)}$ such interior anchors give
$X^{1-o(1)}$ starts of simultaneous gains above $1/N$
for the indicated primes. These are implications from
a failure. Indeed each interior start occurs at most
$w$ times on summing over anchors. Use
$V_i\le2\pi\mathbb E_r\|A_s-U_s\|$ at that start
and sum Excess (1) over the original rows.
The exceptional row estimates for the omitted units
alone do not prove that failure.


## 7. Gaussian fluctuations around the exact means

In fact the row variable
$$
       \frac{C_U-\mathbb E C_U}{\sqrt{\operatorname{Var} C_U}}
$$
converges to the standard Gaussian at every anchor, uniformly
in the above range. All fixed moments converge as well.
The centering here is the exact mean, which need not be
replaceable by $\rho$ on this scale. More generally take
the real part of the weighted average in (1) whenever its
variance is $\gg R/w$.

### 7.1 The conditional variance in the prime model

For a fixed large integer $A$ replace $m^4,H_0$ in §2 by
$m^A,\lceil 10 A B\rceil$ respectively. The approximation
in (5) has error $O_A(m^{3-A})$, by the same proof.
The transfer (7) for any fixed number of times still
costs $O_A(\exp(-c_A m/B))$ since the mean number of
positive reports is $O_A(B)$ with the implied constant
also depending on that fixed number. Thus for
$$
        F=\Re\sum_{s<w}a_s\zeta_s W_s,\qquad
                       \sigma^2=\operatorname{Var} F
$$
in this larger independent model, $\sigma^2\asymp wR$ by
the stated hypothesis and transfer of first and second
moments.

For prime $p$ and residue $x$ put
$$
 \begin{aligned}
     d_{pl}&=\min(1,\max(1,M2^{-l})/p),\\
     u_{ps}(x)&=\sum_{c,l}d_{pl}
                      \mathbf1_{\text{label }(s,c,l)
                                      \text{ hit at }x},\\
     b'_p&=\sum_l d_{pl}\le b_p+H_0'/p ,
 \end{aligned}
$$
where $H_0'=\lceil 10 A B\rceil$ is the new label count.
For a uniform independent residue $X_p$,
$$
 \sum_s u_{ps}(x)\ll b'_p,\qquad
 \mathbb E u_{ps}(X_p)\ll b'_p/p,\qquad
               \sum_p (b'_p)^2/p\ll_A R .
$$
These estimates are the same as in §3.

For changes of residues at distinct primes $p,q$ write
$\bar u_{ps}=u_{ps}(x)+u_{ps}(x')$ for old and new
values, and similarly for $q$. The first and mixed
differences of an individual unit satisfy
$$
      |\Delta_p W_s|\ll\bar u_{ps},\qquad
      |\Delta_q\Delta_p W_s|\ll\bar u_{ps}\bar u_{qs}.
                                                                    \tag{13}
$$
For the mixed bound at a fixed label where both primes
can act, put $D=M2^{-l}$. If either $d_{pl}$ or
$d_{ql}$ equals one, bound the two first differences
with respect to the other prime. Otherwise the two
ordinary turn changes are $O(D/p),O(D/q)$ and the
mixed turn change is $O(D/(pq))$. Applying the product
rule for exponential differences costs
$O((D^2+D)/(pq))\ll d_{pl}d_{ql}$. If either prime
misses in both states the mixed difference vanishes.
Apply the two product rules over all labels and bound
the untouched unit factors by one. This proves (13)
for the exact frozen Euler products.

Reveal the primes in any fixed order and let $Z_p$ be
the increments of the martingale of conditional means
of $F$. Write $V_p=\mathbb E[Z_p^2\mid\text{past}]$,
$V=\sum V_p$. We already have
$$
          |Z_p|\ll b'_p\ll R,\qquad
          V\ll_A wR,\qquad \mathbb E V=\sigma^2.
$$
Changing just one previous residue $q$ changes $V_p$ by
at most
$$
              O\left((b'_p)^2 p^{-1}
                               \sum_s\bar u_{qs}\right).
$$
Indeed express the increment at $p$ as the average of
the difference from a fresh $p$ residue, also averaging
the later variables. Apply (13) to its change at $q$ and
average the absolute value in $p$ and its fresh copy.
The bound for $|Z_p|$ gives the other factor $O(b'_p)$
on differencing the square. The conditional variances
for primes through $q$ are unchanged. Thus the change
in $V$ is $O_A(R\sum_s \bar u_{qs})$. Squaring and
averaging at $q$ and a fresh copy, then summing over
$q$, gives
$$
              \operatorname{Var}V
              \ll_A R^2 w\sum_q(b'_q)^2/q\ll_A wR^3 .        \tag{14}
$$
Here the sum of expected squared changes bounds the
variance by writing the same conditional-mean martingale
for $V$ and using Jensen on each difference. In particular
$\mathbb E|V/\sigma^2-1|\ll_A\sqrt{R/w}$.

### 7.2 Convergence and transfer

For fixed real $t'$ multiply successive factors
$$
             \exp\left(\mathrm i t' Z_p/\sigma+
                           (t')^2 V_p/(2\sigma^2)\right).
$$
All partial products have modulus $O_{A,t'}(1)$.
Each factor has conditional mean
$1+O_{A,t'}((R/\sigma)V_p/\sigma^2)$ by Taylor
and $|Z_p|\ll R$. Telescoping their expectations and
using (14) on the final product proves
$$
 \mathbb E \exp\big(\mathrm i t'(F-\mathbb E F)/\sigma\big)
                   =e^{-(t')^2/2}+O_{A,t'}(\sqrt{R/w}).
$$
Thus the independent normalized sums converge in distribution
to the standard Gaussian. All fixed moments converge by
uniform integrability, since the exponential moment inequality
of §4 at $\lambda=\pm1/\sigma$ bounds both real exponential
moments of the normalized variable by $O_A(1)$.

For any fixed moment of degree $d$, take $A>2d+10$.
The raw moments through degree $d$ of the sums in the
original and independent models differ by at most
$$
               O_{A,d}\big(w^d(m^{3-A}
                                 +\exp(-c_A m/B))\big)
$$
by the finite-time transfer and (5), applied to products
and summed over tuples. The same bound holds for centered
moments by expanding each centered summand directly.
The two standard deviations have ratio tending to one
by the second-moment comparison. This transfers every
fixed normalized moment, proving also the distributional
claim since the Gaussian law is determined by its moments.
For instance one may approximate the characteristic function
through degree $2d-1$ and bound the limiting remainder
by $|t'|^{2d}/(2^d d!)$ using the Gaussian even moments.

### 7.3 A distributional test at the fluctuation scale

For the real cosine averages put $\mu=\mathbb E_r C_U$,
$\sigma_U^2=\operatorname{Var}_r C_U$. If the distribution
function of $(C_A-\mu)/\sigma_U$ differs from the standard
normal distribution function by a fixed $\delta>0$ in
supremum norm, then
$$
             \frac1w\sum_{s<w} V_i(t+s)\gg_\delta R/w.
$$
Indeed the corresponding distributional error for $C_U$ is
$o(1)$ by the Gaussian limit and continuity of the normal
distribution function. Since the normal density is bounded
by one, the event $|C_A-C_U|\ge\delta\sigma_U/3$ must have
probability at least $\delta/3$ for large scales. Apply
the same chord bound as in (12) and the lower bound in (2).
Thus a departure in distribution on a positive proportion of
interior anchors at reference zero would imply
$\gg_\delta XR/w$ total positive excess at all but any fixed
exceptional proportion of legal step primes, with constants
also depending on the two proportions. The centering in
this test is common to the two readings.
