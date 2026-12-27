# Prescribed frequencies for the intact comparison on the start scan

Here we keep all eight lists at their original positions and
signs. The same real coefficient multiplies every term. At every
fixed row we get a strict separation from the omitted phase at
$1\pm m^{1.07}/X$, and a stronger one at every
$1\pm 2^u/X$ with $\ln m=o(u)$ and $u=o(m)$. The argument also
gives an unconditional upper bound at the odd **integer**
frequencies $1\pm 2^u$, but these have a different omitted
prediction. The ordinary frequency one remains open.

## 1. The bounds

Use the [original disjoint trial](paired-disjoint.md#1-the-statistic)
and the whole [consecutive scan](paired-alternating.md#1-statement)
of $t$, with any fixed legal pair, gap, step, row $r$ and reference $i$.
Write
$$
 A_K=D_K(2r)-D_m(i),\qquad U_K=A_K-D_\infty(2r)+D_\infty(i),
 \qquad L\le K\le m,\qquad e(z)=\exp(2\pi i z).
$$
These are real values before reduction modulo one. Fix a bounded
integer $a$. Let $Z_t$ be either $\lambda A_K(t)$ or
$\lambda A_K(t)-a U_K(t)$.

* For $\lambda=a+\alpha$, let $w=\ln(X|\alpha|)=o(m)$ and
  $w/\ln m\to C\in(1,\infty]$. Then
  $$
    |\mathbb E_t e(Z_t)|\le .695+.305 C^{-8}+o(1).              \tag{1}
  $$
  At $C=1.1,1.5,\infty$ the bounds improve respectively to
  **$.8338,.6912,.6775$** for all sufficiently large scales.
  Section 9 further gives **$.79964$** at $C=1.1$ and
  **$.83404$** at $C=1.07$.
* For every integer $u$ with $\ln m=o(u)$ and $u=o(m)$,
  $$
    |\mathbb E_t e(Z_t)|<.6775,\qquad
    \lambda=a+b2^u+d2^{u-m},\qquad b,d\in\mathbb Z,\quad
    1\le\max(|b|,|d|)\le e^u,                                  \tag{2}
  $$
  for all sufficiently large scales. This includes a common odd
  integer frequency on the entire comparison when $a=1,d=0$.

For $a=1$ in (1), the omitted mean $\mathbb E_t e(\lambda U_K)$ is
$\rho+o(1)$ for $K=L$ and $1+o(1)$ for $K=m$ by
[the omitted calculation](paired-first-slot.md#3-the-omitted-law-survives-selection)
on the unselected scan. Indeed $|\alpha U_K|=o(1)$ uniformly by
the tail bound $|U_K|\ll m e^{\sqrt{\ln m}/4}$. At $C=1.07$ the
improved bound gives a modulus strictly below $.83404$ eventually, whereas
$\rho=\exp(-1/(8\ln 2))>.83498$. The integer part of $A_K-U_K$
can affect (1) even if $S=\sum_{n\ge1}2^{-n}\varphi(n)$ is rational.
For the rotated test the omitted counterpart is $e(\alpha U_K)$,
whose mean tends to one at both lengths.

## 2. The increment law for real frequencies

Write $J_t=Z_{t+1}-2Z_t$ on the circle. The full comparison
$A_K-U_K$ doubles exactly modulo one under a unit shift, so the
two choices of $Z_t$ differ in their increments only by an
ordinary omitted increment. Write the eight lists with shifts
$c_i$, signs $\sigma_i$ and lengths $K_i\in\{K,m\}$. For a column
starting at $t+c_i$, the finite weighted sum changes under shift
minus doubling by exactly
$$
      -V(t+c_i+1)+2^{-K_i}V(t+c_i+K_i+1).
$$

In (1) the consecutive increments $J_t=Z(t+1)-2Z(t)\bmod1$ converge in every fixed window to independent copies of
$$
                   C^{-8}\delta_0+(1-C^{-8})\,{\rm Haar}.
$$
Indeed, in case (1), modulo one,
$$
             J_t=-\alpha\sum_i \sigma_i V(t+c_i+1)+o_{\Pr}(1).
$$
The terminal terms are negligible since $X2^{-K_i}\le m^{1+o(1)}$. For fixed $\delta>0$ a site has a prime between $P=m/10$ and $m^{1+\delta}$ with probability $O(\delta)+o(1)$. Above that range the expected reciprocal sum of dividing primes is $O(m^{-1-\delta})$ by counting multiples. Apply [the elementary divisor bound](paired-disjoint.md#2-disjointness-and-exact-cancellation) and then decrease $\delta$.

Fix a window of $n$ increments. Use the local sieve of [Section 3](paired-upper-blocks.md#3-asymptotic-sieve-with-an-extra-frequency) on the $8n$ distinct inputs with $Y=e^{2w+4\ln m}$. Replace $\varphi(z)$ by $zF_Y(z)$ with error $O(e^w m/Y)$ in the phase. The scalar transfer works unchanged because $\ln Y=o(m)$, the site count is fixed and the slopes are $X^{-1+o(1)}$, so one takes rational approximant zero throughout. No word-length hypothesis is needed here.

At each site use the band $m^{1+\delta}<p<e^{(1-\delta)w}$ with $\delta$ small enough that this is nonempty. Exclude prime divisors of site differences, of reciprocal sum $O_n(m^{-\delta})$. Replace the band hits by independent Bernoulli hits as in [Section 4](paired-upper-blocks.md#4-an-unrevealed-prime-at-a-mark). The probability of no hit at a site tends to $(1+\delta)/((1-\delta)C)$ by Mertens. Call an increment active if one of its eight sites has a hit. Inactive increments are negligible outside probability $O_n(\delta)+o(1)$, allowing an error tending to zero in probability. The two bordering bands $(P,m^{1+\delta}]$ and $[e^{(1-\delta)w},e^{(1+\delta)w}]$ cost $O_n(\delta)+o(1)$ by Mertens, and the expected scaled tail is $O_n(e^{-\delta w})$.

For each fixed nonzero Fourier test on the increments, the contribution where some participating increment is active tends to zero. In the local model force a hit at one participating site with nonzero coefficient $h$, summing with weights $1/p$. Already present hits cost $O(\sum p^{-2})=o(1)$. Otherwise the slope changes by $\pm h\alpha F_Y(z)/p$ using the original hit pattern. Since $F_Y(z)\gg1/\ln Y$, the values of $1/p$ making the new slope smaller in magnitude than $e^{\delta w/2}/X$ lie in an interval of length $O((\ln Y)e^{-(1-\delta/2)w})$. Their reciprocal sum is
$$
          O(m^{-1-\delta}+(\ln Y)e^{-\delta w/2})=o(1).
$$
Indeed split $p$ into dyads $p\asymp R$ and count integers, costing $O(1/R+R\,\text{length})$ per dyad. The no-hit probability for all participating sites is the product in the independent model. For larger slopes the integral over the scan saves $O(e^{-\delta w/2})$. Thus for $k$ increments with nonzero test coefficients the limiting Fourier coefficient is $C^{-8k}$ after taking $\delta$ to zero. This proves the claimed joint law.

## 3. Simultaneous integer and real perturbations

In (2) the same identity gives
$$
 J_t=\sum_i\sigma_i\left(-d2^{u-m}V(t+c_i+1)
          +b2^{u-K_i}V(t+c_i+K_i+1)\right)+o_{\Pr}(1)
                       \pmod1 .                                \tag{3}
$$
The ordinary entering term is negligible by Section 2, and
the tiny perturbation on that term contributes at most
$X^{-1+o(1)}$. For each fixed $n$ the $n$ consecutive increments
converge jointly to independent uniform circle variables by
[the joint upper-bit law](paired-upper-blocks.md#1-general-statement).
Indeed the $16n$ sites are distinct by the original spacing and
auxiliary prime exclusion through $3m$. Choose one mark per
increment, departing if $d\ne0$ and entering otherwise.
The marked matrix is diagonal with nonzero diagonal, and
the exponents $m-u,K_i-u$ are between $m-2u$ and $m-u$ since
$m-L=O(\ln m)=o(u)$. Use arbitrarily large fixed output precision.

## 4. Accounting for the unknown initial angle

Set $T_0=0$, $T_{i+1}=2T_i+J_{t+i}$ on the circle. Then
$Z_{t+i}=2^i Z_t+T_i$. For fixed $n$, align the mean by a
rotation and translate it to each of $t+1,\ldots,t+n$ at
cost $O(n/X)$. Maximizing over the unknown initial angle bounds
the limiting modulus by
$$
 \frac1n\mathbb E\max_x\sum_{i=1}^n
          \cos(2\pi(2^i x+T_i+c)),
$$
with the limiting increments, uniformly over rotations $c$ by
continuity and compactness.

Write $g=C^{-8}$ in (1) and $g=0$ in (2). In radians put
$U_i=2\pi(T_i+c)$. At each step independently of the past the
increment comes from the Haar part with probability $1-g$,
in which case $U_i$ is fresh uniform. Otherwise $U_i$ is
determined by the past. For $x$ on the circle of length $2\pi$ put
$$
 B_0(x)=0,\qquad
 B_{n+1}(x)=\max_{2y=x}\{B_n(y)+\cos(y+U_{n+1})\}.
$$
Then $\max B_n$ is exactly the maximum of the sum of $n$
cosines above, taking the initial variable to be $4\pi x$.
Each $B_n$ on the real line is a
maximum of finitely many functions
$$
                  \sum_{j=1}^n \cos(2^{-j}x+\beta_j).
$$
Indeed enumerate the $2^n$ inverse itineraries. Each function
has derivative of absolute value at most one and second
derivative $\ge-1/3$. Consequently $B_n$ is 1-Lipschitz,
and the difference between its maximum and spatial mean
is at most $\pi$.

For $B=B_n$ put
$$
 M(y)=\tfrac12(B(y)+B(y+\pi)),\qquad
 D(y)=\tfrac12(B(y)-B(y+\pi)).
$$
Two bounds from an active cosine sum at $y$ will be useful.
First,
$$
 \frac{B(y+h)+B(y-h)}2\ge B(y)-\sum_{j\ge1}(1-\cos(2^{-j}h)).
$$
For $h=\pi$ this gives
$|D|\le(1+\pi^2/24)/2<1/\sqrt2$. For $h=\pi/2$,
applied at whichever of $y,y+\pi$ has larger value, it gives
$$
          M(y)-M(y+\pi/2)\le .395-|D(y)|.                       \tag{4}
$$
Indeed the loss is at most $\pi^2/24$ minus
$\sum_{j=2}^3((\pi/2^j)^4/24-(\pi/2^j)^6/720)$, below
$.395$ by Taylor's inequality. Second, at differentiability
points the active function has derivative $B'(y)$. Applying
the second derivative lower bound at $y\pm\pi$ gives
$$
                    |B'(y)|\le \pi/6-2D(y)/\pi .              \tag{5}
$$

Expectations below also average over the uniform space variable.
Put
$$
 E_n=\mathbb E (B_n')^2,\qquad V_n=\mathbb E D^2,\qquad
 G(d)=\frac{2}{\pi}(\sqrt{1-d^2}+d\arcsin d-1).
$$
At a fresh step, for fixed $y$ write $\theta=y+U_{n+1}$. We have
$$
       B_{n+1}(2y)=M(y)+|\cos\theta+D(y)|.
$$
Since $\mathbb E_\theta|\cos\theta+d|=2/\pi+G(d)$,
the mean growth in this step is $2/\pi+\mathbb E G(D)$.

## 5. Derivative and opposite-point energies

Differentiate the last recursion, first keeping $U_{n+1}$
fixed and then averaging. The sine cross terms vanish by
reflection of $\theta$, and the mean sign of $\cos\theta+d$
is $J(d)=2\arcsin(d)/\pi$. Thus
$$
 4 E_{n+1}=\tfrac12+E_n+\mathbb E[B'(y)^2 J(D(y))].
$$
Here $M'^2+D'^2$ has mean $E_n$ and $2M'D'J(D)$ has the
displayed last mean by shifting $y$ through $\pi$. The null
sets of nondifferentiability and ties cost nothing by Fubini.
For $0\le d\le1/\sqrt2$, $J(d)\le d/\sqrt2$ by convexity.
Since $D$ is antisymmetric, $D>0$ occupies at most half
the circle. Using (5), the last term is at most
$$
 \frac{1}{2\sqrt2}\max_{0\le d\le\pi^2/12}
 d(\pi/6-2d/\pi)^2=\frac{\pi^4}{5832\sqrt2}.
$$
Thus the conditional expected derivative energy at a fresh step
is bounded by $(.512+E_n)/4$. Continue to condition only on
the step being fresh, leaving the past with its original law.

Now put $\Delta M=M(y)-M(y+\pi/2)$ and $D_*=D(y+\pi/2)$.
By Fourier orthogonality, $\mathbb E(\Delta M)^2/4$
is the energy in frequencies $2\bmod4$, and $V_n$ is
that in odd frequencies. Thus
$$
                 \mathbb E(\Delta M)^2/4\le(E_n-V_n)/4.
$$
In the difference $B_{n+1}(2y)-B_{n+1}(2y+\pi)$ the two
absolute values are $|\cos\theta+D|$ and $|-\sin\theta+D_*|$.
At fixed $D,D_*$ the mean of their product is exactly
$$
                         (1+D^2+D_*^2)/\pi .
$$
To check this, average over quadrants to obtain the product
$\max(|\cos\theta|,|D|)\max(|\sin\theta|,|D_*|)$.
The two positive-part corrections never overlap since
$D^2+D_*^2\le1$. The uncorrected mean is $1/\pi$, and
the first correction is
$(2/\pi)\int_0^{|D|}(|D|-x)\,dx=D^2/\pi$, with the same
formula for $D_*$. This proves the identity.

Expanding the difference square divided by four gives
$$
 V_{n+1}\le
 \frac{E_n-V_n}{4}
 +\frac{1-2/\pi}{4}(1+2V_n)
 +\mathbb E[\Delta M\,G(D)].
$$
For the cross term we used the shift $y\mapsto y+\pi/2$,
which reverses $\Delta M$ and exchanges $G(D),G(D_*)$.
By (4) and nonnegativity of $G$,
$$
 V_{n+1}\le C_n+(1/4-1/\pi)V_n+
    \mathbb E[(.395-|D|)G(D)],\qquad
 C_n=(1+E_n-2/\pi)/4.                                           \tag{6}
$$

## 6. Bounds when the angle is determined by the past

We need two spatial estimates for **every** realization of
$B_j$. Use normalized circle measure. We claim
$$
                 \int |D|\le1-2/\pi,\qquad
                 \int D^2\le .174
$$
with $D$ formed from $B_j$. To prove these, rescale the variable
to turns. Write $F(x)=B_j(2\pi x)$, $z(x)=D(2\pi x)$ and take
$h$ even and convex.

Write $\|x\|$ for distance to an integer and $\alpha_l=2\pi/2^l$. On the circle, in the sense of distributions,
$$
              F''\ge -g_0,\qquad
 g_0(y)=\sum_{l=1}^j\alpha_l^2
       \cos(\alpha_l\|y+2^l U_{j+1-l}/(2\pi)\|).
$$
In fact, in each fixed inverse branch of depth $j$ the term at distance $l$ has second derivative $-\alpha_l^2$ times its cosine. That cosine is at most the maximum over all $2^l$ preimages, as displayed. Locally adding a double primitive of $g_0$ makes every branch convex and hence also their maximum. Thus $\mu=F''+g_0$ is positive of mass $M=\int g_0$.

For the periodic polynomial $\mathcal B_2(x)=\{x\}^2-\{x\}+1/6$ put
$$
     K(x)=-\tfrac14(\mathcal B_2(x)-\mathcal B_2(x+1/2)).
$$
Then $z=K*(\mu-g_0)$ because the polynomial has distributional second derivative $2-2\delta_0$. By Jensen,
$$
       \int h(z)\le\max_a\int h(MK(x-a)-(K*g_0)(x))\,dx.
$$
Here $j=0$ is immediate. The function $K$ is symmetric decreasing about $1/2$, and each term of $-K*g_0$ is symmetric decreasing about its own center. For the latter assertion, convolution of two even functions decreasing in $\|x\|$ preserves this property. Subtract their minima and integrate the overlap lengths of centered arcs, which decrease with separation.

The convex integral is bounded above by aligning **all** these centers at zero. Indeed for any set of fixed measure, the integral of the sum over it is at most that of the aligned sum over the centered arc of equal measure, term by term. Taking suprema after subtracting a constant gives the inequality for positive parts, then for all convex functions by piecewise linear approximation. The aligned sum is exactly
$$
       z_*(x)=\tfrac12(F_*(x)-F_*(x+1/2)),\qquad
                   F_*(x)=\sum_{l=1}^j \cos(\alpha_l\|x\|).
$$
The second derivative of $F_*$ uses the centered $-g_0$ with all the positive mass $M$ at $1/2$, as required. With $t=1-4x$ for $0\le x\le1/2$, symmetry and monotonicity of $h$ on $[0,\infty)$ now bound the integral for even convex $h$ by
$$
    \int_0^1 h\left(\sum_{l\ge1}\sin(a_l)\sin(a_l t)\right)dt,
                                  \qquad a_l=\pi/2^{l+1}.       \tag{7}
$$

For a rational check, the series inside (7) is bounded above on $[0,1]$ by
$$
              p(t)=.75683t-.06120t^3+.00180t^5\le .7 .
$$
Use $3.1416$ in place of $\pi$ and the upper sine polynomial through degree five for $l=1,2,3$, bounding the rest by $3.1416^2t/(3\cdot4^4)$. The resulting coefficients before rounding are $.75682858\ldots,-.06120780\ldots,.00179134\ldots$.
Thus for $h(t)=t^2$ the integral is at most
$\int_0^1 p(t)^2\,dt<.174$. For $h(t)=|t|$ use (7) directly.
Each integral of $\sin(a)\sin(at)$ is
$\operatorname{sinc}a-\operatorname{sinc}(2a)$ with
$\operatorname{sinc}a=\sin(a)/a$, so the series telescopes
to $1-2/\pi$. This proves both spatial estimates.

At a step with a prescribed angle the spatial mean growth
is therefore at most $2/\pi+\int|D|\le1$, by the triangle
inequality in the recursion. For the derivative energy in
radians use $B_n''\ge-1/3$. Since $B_n''+1/3$ is a positive
measure of normalized mass $1/3$, we have
$|\widehat B_n(k)|\le1/(3k^2)$ at every nonzero frequency.
Parseval bounds the spatial derivative energy by $\pi^2/27$.

## 7. Combining the bounds

Return to $g$ for the probability that the step is not fresh.
On $0\le d\le1/\sqrt2$ one has $G(d)\le .335d^2$, by the
nonnegative power series for $G$ and evaluation at the right
endpoint. Thus even without the derivative recurrence, fresh
steps have expected growth at most $2/\pi+.335\cdot.174<.695$.
This proves (1) upon summing and then letting the window length
grow.

On a fresh step the derivative recurrence gives conditional expected energy at most $(.512+E_n)/4$ after averaging the past. Thus
$$
 E_n\le E=\frac{.512(1-g)+4g\pi^2/27}{3+g}.
$$
Write $H_n$ for expected spatial mean growth. By (6) with $E$ replacing $E_n$ on fresh steps, for $a>0$
$$
\begin{aligned}
 H_n+a(V_{n+1}-V_n)&\le
 g+(1-g)2/\pi+a\left((1-g)(1+E-2/\pi)/4+.174g\right)\\
 &\quad+\max_{0\le d\le1/\sqrt2}
 \left[(1-g)(1+a(.395-d))G(d)
 -a\left(1+(1-g)(1/\pi-1/4)\right)d^2\right].
\end{aligned}
$$
Summing removes the potential and costs at most $\pi$ to restore the maximum. The
[integer and rational certificate](experiments/paired_intact_shifts.py)
checks the improved constants with
$(g,a)=((10/11)^8,.163),((2/3)^8,.282),(0,.294)$.
It bounds the maximum on $0\le d\le1/\sqrt2$ with cells of
width $1/5000$, taking left endpoints for the decreasing
multiplier and the negative square. For $G$ take right endpoints
in its series from integrating $2\arcsin(d)/\pi$ once, through
index eight with twice the final term. The true argument is at
most $1/\sqrt2$, so successive ratios in the tail are at most
$1/2$ before using monotonicity of the polynomial. Take $X$ to
infinity for each fixed window before letting its length grow.
This proves both improved bounds in (1) and the bound in (2).

The terms driving (3) both disappear at $b=d=0$. The proof gives
no corresponding ordinary upper bound.

## 8. Compatibility with rationality

If $S$ were rational we would have $A_K\equiv U_K\bmod1$
by the [infinite comparison](paired-poisson.md#5-offsets-and-the-comparison-with-the-observed-lists).
In fact when $u^2=o(m)$ both means in (2) would then be $o(1)$.
Modulo one
$$
     Z_t=(a'+b2^u)U_K(t)+d2^{u-m} A_K(t)
$$
with $a'=a$ or zero. In the omitted tails retain $8u$ slots
after each cutoff and in the small real perturbation retain
the first $8u$ slots of each original list. The remaining cost
is $O(m^{1+o(1)}e^u2^{-7u})=o(1)$. If $d\ne0$ mark the first remote slot, with
exponent $m-u+1$ and coefficient $d$ up to sign. If $d=0$
mark the first omitted remote slot with exponent $K-u+1$ and
coefficient $b$ up to sign, dropping only the ordinary term
of coefficient $a'$ at that slot since it is $o_{\Pr}(1)$.
Use coefficient $a'+b2^u$ at the original exponent on all
remaining omitted slots. The inputs are distinct by original disjointness through slot $2m$.
Apply the [joint law](paired-upper-blocks.md#1-general-statement) with a single
mark, parameter $u'=u-1$, $C=12$, and $O(u)$ sites. The
coefficients have magnitude at most $e^{2u'}$ for large $u$, and
$O(u)u'=o(m)$. This gives the asserted vanishing.

## 9. Short runs of doubled angles

There is a useful improvement to (1) when $C$ is close to one.
With $q=C^{-8}$ and $p=1-q$, one has
$$
 \limsup |\mathbb E_t e(Z_t)|
       \le 1-p(.305+.127q+.046q^2+.013q^3).                    \tag{8}
$$
Call the fresh steps successes and the others failures.
We keep the cosine on every step. In particular a failure doubles
the previous offset in turns **before** the common rotation $c$.

Conditional on any past and a run consisting of one success
and $\ell-1$ failures, the expected total spatial gain for
$\ell=2,3,4$ is respectively at most
$$
                2-.432,\qquad 3-.478,\qquad 4-.491.             \tag{9}
$$
We give a [short finite certificate](experiments/paired_intact_runs.py). Write $Q=2^\ell$,
use turns in this section, and put
$$
  P(x)=\pi^2/18-(2\pi^2/3)\|x\|^2,\qquad
  H(y,c)=\sum_{k=0}^{\ell-1}\cos(2\pi(2^k y+c)).
$$
From the inverse itineraries $B''\ge -1/3$ in radians.
Thus $B-\int B$ is a convex mixture of translates of
$P$, whose second derivative in radians is a mass of
$1/3$ at its minimum minus the constant $1/3$.
In detail convolve $P$ with the translate through $\pi$
of the probability measure $3B''+1$ in radians.

For the $Q$ preimages of the terminal point the old profile
is read at $x+j/Q$ for $0\le j<Q$. The success makes the
first argument of the cosine uniform, and the subsequent
failures double it before adding the same rotation $c$.
Thus Jensen for the maximum, followed by translation invariance,
bounds the gain by
$$
        \int_0^1\int_0^1\max_{0\le j<Q}
           \{P(x+j/Q)+H(y+j/Q,c)\}\,dx\,dy .
$$
The common uniform variable $y$ is independent of $x$.
One may integrate $x$ over a single interval of length $1/Q$
with normalized measure since shifting $x$ by $1/Q$ just
permutes the indices and translates $y$.

Use uniform grids of orders $64,64Q,256$ in $x,y,c$. The
integral for arbitrary $c$ is at most the greatest grid
average over the $c$ grid plus
$$
 \frac{\pi^2}{2}\left(\frac1{3\cdot64^2}
                  +\frac{Q^2-1}{3(64Q)^2}+\frac{\ell}{256^2}\right).
$$
This follows by linear interpolation one variable at a time.
Each negative second derivative is bounded above by the
corresponding numerator times $4\pi^2$. The upward corners
of $P$ preserve the lower bound on its second derivative.
Interpolation of an upper bound passes to the maximum.
The periodic trapezoidal averages are the indicated grid
averages. Reflection permits $0\le c\le1/2$.

The code reduces the cosine arguments by reflection to
$[0,\pi]$, uses the lower bound $3.14159$ for $\pi$ in them,
and then the upper Taylor polynomial through degree twenty.
The remaining alternating tail begins with a negative term
and decreases in absolute value. For $P$ use $3.1416$ in its
positive constant and $3.14159$ in the term being subtracted.
Each function value is rounded upwards to a multiple of
$10^{-7}$. The grid average uses $(64/Q)\cdot64Q=64^2$
points at each rotation.

For the sum of gains in the window, charge one per step
initially. At a success use the following savings on the block
starting there, ending just before the next success or after
four steps, whichever comes first. If a success immediately
follows, use the single fresh-step bound $.695$ from Section 7.
Otherwise use (9). Each bound holds conditionally on the past
and the flags specifying the block, since the fresh rotation is
independent of these flags. Every failure outside such blocks
has spatial mean gain at most one by Section 6. Ignore the last
three possible block starts at a cost bounded independently
of the window length. The expected saving per step, up to an
error tending to zero with inverse window length, is at least
$$
        p^2(.305)+p^2 q(.432)+p^2 q^2(.478)+p q^3(.491).
$$
Expanding gives (8) by the same maximum-to-mean bound and
order of limits as in Section 7. The right side decreases with
$C$ since the polynomial after multiplying by $1-q$ has only
negative nonconstant coefficients. Thus the separation persists
for every $C\ge1.07$ in (1) with $a=1$.
