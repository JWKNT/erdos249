# A weighted comparison at every gap and step

A common weight on physical starts makes each signed gain at
least **$1.19$ times the mean circular discrepancy**, up to
an exponentially small boundary error. At unbounded scales
the inequality holds without the error for every legal strict
gap and every legal step. Apart from a taper at the ends,
the weight lies between $.50$ and $2.60$ and has mean close
to one. It uses just the finite divisor lists near the two
references. The original odd pairing, frequency one, signs,
cutoffs, rows and equal row weights are unchanged.

[Keeping the sign in the transfer](#8-a-larger-coefficient-from-the-signed-transfer)
raises the coefficient to **$1.424$** with a modified common
weight between $.60$ and $2.76$. The improvement also applies
to all the row progressions in §1. It uses an
[integer certificate](experiments/paired_intact_transfer.py)
for two angles advancing by doubling.

Draw two independent rows. Given the sum of their displacements,
the middle vertex usually still moves on a long arithmetic
progression. At a middle vertex with a large omission we can
use that progression to average away a term by transferring
the complete phase to the final vertex. The resulting error
is paid by comparisons starting at the middle vertex itself.
Taking the same two steps in the opposite order gives a
parallelogram that controls the discrepancies even at the
large omissions.

## 1. Statement

Use [Disjoint §1](paired-disjoint.md#1-the-statistic)
and [Signed Mean §1](paired-intact-signed-mean.md#1-statement).
The physical starts $t=3n-3+j_0$ in the scan form an interval
$I$ of consecutive integers. At integer scale $X$ put
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\qquad B=\ln m,\qquad P=m/10,
 \qquad \Pi=\prod_{q\le P} q,\\
 h=2p\Pi,\qquad N=\lfloor X^{.8}\rfloor,\qquad T=Nh,
 \qquad L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}
                                                \right\rfloor .
 \end{gathered}
$$
The product runs over primes. Use any legal strict gap $G$
and prime $p\in[m^3,2m^3]$ with $p\nmid G+j$ for $|j|\le3m$.
With $\Delta_a f(s)=f(s+a)-f(s)$ let
$$
 \begin{aligned}
 V(x)&=\sum_{\substack{1<d<x,\ d\mid x\\(x/d,\Pi)=1}}\varphi(d),\\
 Z_k(s)&=\Delta_G\sum_{j=1}^k 2^{-j}V(s+j),&
 D_k(s)&=\Delta_h Z_k(s),\quad k=L,m,\infty,\\
 A_{r,i}(t)&=D_L(t+2rh)-D_m(t+ih),&
 Y_{r,i}(t)&=D_\infty(t+2rh)-D_\infty(t+ih),\\
 g_i(t)&=\mathbb E_r[\cos(2\pi(A_{r,i}-Y_{r,i}))
                          -\cos(2\pi A_{r,i})],&
 H_i(t)&=\mathbb E_r\|Y_{r,i}(t)\|.
 \end{aligned}
$$
Each $i=0,1$ uses the same uniform mean on $N\le r<2N$.
Here $\|\cdot\|$ is distance to the nearest integer.

### The weight and the estimate

Write
$$
 \rho=\exp(-1/(8\ln2)),\qquad c=2.09,\qquad
 a=1-c(1-\rho^{3/2}),\qquad b=a+c.
$$
Fix a sufficiently large integer $J$ and a sufficiently
small $\eta>0$. For a physical vertex $s$ put
$$
 \begin{aligned}
 Q(s)&=\frac1J\sum_{j=1}^J
     \mathbf1_{\max_{|k|\le j}\|D_L(s+k)-D_m(s+k)\|\le\eta},
          & D(s)&=1-Q(s),\\
 \omega(t)&=a+c\max(D(t),D(t+h)).
 \end{aligned}
$$
Here $D$ without a subscript is a real weight.
The same formulas define the neighboring lists just past
the ends if needed. Both references use the same
$\omega(t)\in[a,b]\subset(.50,2.60)$.

For any nonempty subinterval $I_0\subset I$ and sufficiently
large fixed $C$ use the taper
$$
 \lambda(t)=\exp\left(-\operatorname{dist}(t,I_0)/(C T)\right).
$$
Write $R$ for the distance of $I_0$ to the complement of $I$.

**Theorem.** At every sufficiently large integer scale, for
each legal strict gap and every legal step,
$$
 \boxed{\displaystyle
   \sum_{t\in I}\lambda(t)\omega(t)g_i(t)
      \ \ge\ 1.19\sum_{t\in I}\lambda(t) H_i(t)
                    - O\left(T e^{-R/(C T)}\right)
                 \qquad(i=0,1).}                                \tag{1}
$$
All constants are absolute. For
$I_0=[2.557X,2.633X]\cap\mathbb Z$ the boundary error can
be deleted at unbounded integer scales simultaneously for
all these gaps and steps. Here $T=X^{.8+.1/\ln2+o(1)}$
and $R\gg X$.

Both statements also hold **simultaneously** with the row
mean restricted to any arithmetic progression of $K$ rows
in $[N,2N)$ with
$$
            K\ge \exp(2B^2),\qquad
            q\ge1,\quad Z\sum_{\substack{\ell\mid q\\\ell>P}}
                 \frac1\ell\le B^{-1/2},\qquad Z=m e^{\sqrt B/4},
$$
where $q$ is the common difference and $\ell$ ranges over primes.
This includes all $P$-smooth strides and all but $O(B^{-1/2})$
of the strides in any initial interval of positive integers,
as a fraction of that interval. In fact the proportion with
a prime divisor in $(P,Z]$ is at most the reciprocal prime
sum on this range, $O(B^{-1/2})$ by Mertens' estimate.
The remaining part of the displayed prime sum including
its factor $Z$ has mean at most $Z\sum_{\ell>Z}1/\ell^2
\ll 1/B$ by the prime counting bound, so apply Markov's
inequality.

These estimates use the
same $\omega,\lambda$ as the full mean. In (1) one may also
divide the left side by $\sum_I\lambda\omega$ and the right
side by $\sum_I\lambda$, retaining the same constants in the
main term. Thus the weighted actual cosine mean is at most
the weighted omitted mean, which is $\rho+o(1)$ by
[Poisson §1](paired-poisson.md#1-statements), less
$1.19$ times the $\lambda$-mean of $H_i$, with the indicated
normalized boundary error.

The two assertions concern sums over starts. The individual
gains in them can have either sign. The bounds allow exact
agreement throughout, as happens eventually under rationality.

## 2. The omission on a moving progression

Let $e(x)=\exp(2\pi\mathrm i x)$ and
$$
 z(s)=e(D_\infty(s)),\qquad
 W(s)=e(D_L(s)-D_\infty(s)).
$$
Then $z(s+1)=z(s)^2$ exactly by integrality of $V$, and
$W(s)=e(D_L(s)-D_m(s))+O(1/B)$ uniformly by
[Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation).
In particular $Q(s)>0$ implies $|1-W(s)|\le2\pi\eta+o(1)$.
The nested tests in $Q$ give $|Q(s+1)-Q(s)|\le1/J$.

Fix $0<\epsilon<1/4$. Use any of the row progressions above,
including the full one with $K=N$, $q=1$.
Average a variable $s$ on a progression of step $2qh$ and
length between $\epsilon K$ and $K$ in the working range
$[2.5X,2.7X]$. Uniformly for $\delta=(2r-i)h$ from the
given rows we have
$$
 \begin{aligned}
   \mathbb E Q&=\rho+O(\eta)+o(1),&
   \mathbb E D W&=O(\eta)+o(1),\\
   \mathbb E\omega&=1+O(\eta)+o(1),&
   \mathbb E_s Q(s)Q(s+\delta)&=\rho^2+O(\eta)+o(1).
 \end{aligned}                                                   \tag{2}
$$
All $O(\eta)$ constants are independent of $J$.
The estimates also hold on reversing the progression.

Indeed any fixed number of units
$$
          e((Z_L-Z_m)(s-J+v h))
$$
at distinct integers $|v|\le10N$ have the joint limit of
independent units $w_v$ of law
$\sqrt\rho\,\delta_1+(1-\sqrt\rho)\,d\theta$ with $d\theta$
Haar probability. This is the proof of
[Grid Rank §2](paired-grid-rank.md#2-the-omitted-factors-on-finitely-many-translates)
using the shorter progression estimate of
[Poisson §§2–4](paired-poisson.md#2-reduction-to-individual-large-primes).
First remove from the large-prime product the primes
$\ell>P$ dividing $q$. Their contribution to the omitted
turns is $O(Z\sum_{\ell\mid q,\ \ell>P}1/\ell)=o(1)$
pointwise, by telescoping the product at each slot and
summing the geometric weights through depth $3m$, with
negligible further tail. The extra factor $2q$ is a unit
at the remaining tested primes. Restoring the removed
factors to the independent product costs at most
$O(\sqrt B\sum_{\ell\mid q,\ \ell>P}1/\ell)=o(1)$ by the
number of active slots. The logarithm of the number of progression
indices divided by $\ln m$ tends to infinity, so the rounding
argument there applies. In particular the rounding term
at degree $\lceil B\rceil$ is bounded by
$\exp(B^2+O(B^{3/2}))/(\epsilon K)=o(1)$. Freezing the linear prefactor costs
$O((Nh/X)m^{1+o(1)})=o(1)$ since $qK=O(N)$.
The nonzero label differences are covered by legality and
the same shift count. Each active coordinate uses two labels
per slot, giving half of the four-label Poisson exponent.
For fixed advances through $2J$ the units square with $o(1)$
errors in probability as in
[Poisson §5](paired-poisson.md#5-offsets-and-the-comparison-with-the-observed-lists).
For the entering slots use the reciprocal prime sum from $P$
to $m e^{\sqrt B}$, which is $o(1)$, and the reciprocal-square
tail with the progression rounding error for larger primes.

Thus at $s$ we use the $2^J$ power of
$w_1\overline{w_0}$. Its atom has probability $\rho$, and
outside that atom it is Haar. The ratio at the atom passes
every test in $Q$. Off the atom the probability of passing
even the central test is $2\eta$. The boundaries of all
the tests have measure zero. This gives the first line of
(2), since $QW$ differs from $Q$ by $O(\eta)+o(1)$ and
$\mathbb E W=\rho+o(1)$. At $s,s+h$ both ratios have
atoms precisely when all three input units have atoms,
up to null sets. This gives the mean of $\omega$. At
$s,s+\delta$ the two pairs of units are disjoint, giving
the last assertion.

In particular $\sum_I\lambda\omega/\sum_I\lambda
=1+O(\eta)+o(1)$, uniformly even for short plateaus.
Divide $I$ into blocks of length between $\epsilon T$
and $2\epsilon T$, then into classes modulo $2h$.
Use (2) for the full row range with $\epsilon/3$ in
place of $\epsilon$. On each block the relative variation
of $\lambda$ is $O(\epsilon/C)$. Let $\epsilon$ tend
to zero after the scale limit.

## 3. Ordinary advances and the two distances

For distance in turns $0\le x\le1/2$ use
$$
        n(x)=x,\qquad l(x)=2\sin(\pi x),\qquad
        d(x)=1-\cos(2\pi x),\qquad \sigma(x)=\|2x\| .
$$
For $f=n,l$ put
$$
 k_f=\frac{\sum_{j\ge1} f(2^{-j})}{\sum_{j\ge1}d(2^{-j})},
 \qquad V_f(y)=\sum_{j\ge1}
    \left(f(2^{-j}y)-k_fd(2^{-j}y)\right)\qquad(0\le y\le1).
$$
Both functions $V_f$ are Lipschitz and vanish at zero and
one. We claim
$$
 \begin{aligned}
 f(x)&\le k_f d(x)+V_f(\sigma(x))-V_f(x),\\
 k_n&<1/3.394,\qquad k_l<1.462 .
 \end{aligned}                                                    \tag{3}
$$
The series give equality for $x\le1/4$ by shifting indices.
For larger $x$ it suffices to show
$V_f(y)-V_f(1-y)\ge0$ for $0\le y\le1/2$, using $y=1-2x$.
This difference vanishes at both ends and is concave.
To check this, put $\alpha_j=\pi 2^{-j}$. The series of
derivatives converge uniformly, with one-sided derivatives
at the endpoints. For $n$ the second derivative of the
difference is
$$
 -4k_n\sum_{j\ge1} \alpha_j^2
       [\cos(2\alpha_j y)-\cos(2\alpha_j(1-y))]\le0 .
$$
For $l$ it is
$$
 2\sum_{j\ge1}\alpha_j^2
    [\sin(\alpha_j(1-y))-\sin(\alpha_j y)]
    [1-4k_l(\sin(\alpha_j(1-y))+\sin(\alpha_j y))].
$$
Here $k_l\ge1$ by $l\ge d$. For $j=1$ the first bracket
is at least $1-2y$ by concavity of sine applied to
$\sqrt2\sin(\pi(1-2y)/4)$, and the second is at most $-3$.
The remaining sum is at most $2(1-2y)\alpha_1^3/7$
by the Lipschitz estimate for sine. This proves concavity.
The two coefficients $k_f$ are sharp for such inequalities
by summing along $2^{-j},2^{1-j},\ldots,1/2,0$ and letting
$j$ grow. Section 7 checks the numerical bounds.

### Using the comparison under weights

Fix $i$. Write $s=t+ih$ and take independent uniform
displacements $\delta,\delta'$ of the form $(2r-i)h$.
Set
$$
 u=s+\delta,\qquad w=s+\delta',\qquad v=s+\delta+\delta'.
$$
For $f=n,l,d$ abbreviate
$f(s,u)=f(\|D_\infty(u)-D_\infty(s)\|)$, and likewise on
all other edges. Thus $l(s,u)=|1-\overline{z(s)}z(u)|$.
Write
$$
 \begin{aligned}
 \lambda_i(s)&=\mathbf1_{s-ih\in I}\lambda(s-ih),&
 \Omega(s)&=\omega(s-ih),\\
 \langle F\rangle&=\sum_s\lambda_i(s)\mathbb E_{\delta,\delta'} F,&
 B_\partial&=T e^{-R/(CT)},\\
 P_1&=\langle n(s,u)\rangle=\sum_I\lambda H_i,&
 P_Q&=\langle Q(u)n(s,u)\rangle,\\
 P_D&=\langle D(s)Q(u)n(s,u)\rangle,&
 L_Q&=\langle Q(u)d(s,u)\rangle,\\
 L_D&=\langle D(s)Q(u)d(s,u)\rangle .
 \end{aligned}
$$
In particular $\Omega(s)\ge a+cD(s)$ for either reference.

Below $\mathcal E$ denotes any quantity of modulus at most
$$
 \big(O(C^{-1}+J^{-1}+\eta+\epsilon)+o(1)\big)P_1
                       +O(B_\partial).                          \tag{4}
$$
The constants in the first $O$ are absolute. The $o(1)$
can depend on the fixed parameters, with $X$ tending to
infinity last. Occurrences of $\mathcal E$ may differ.

Translating a nonnegative bounded integrand in the sum by
at most $9T$ changes the weight by a relative $O(1/C)$,
apart from $O(B_\partial)$ at the ends. This also holds
separately for each displacement. Since
$d(x)\le l(x)\le 2\pi n(x)$, each of the three functions
on any edge of the parallelogram above has bracket
$O(P_1+B_\partial)$, and the same holds on the diagonal
$(s,v)$ by the triangle inequality. This justifies costs
(4) for such translations and for multiplying the distances
by any of the small errors in (2). All translated evaluations
are within $O(T)$ of the scan.

For any $0\le F(s,u)\le 3$ varying by $O(1/J)$ on
$(s,u)\mapsto(s+1,u+1)$ with absolute constant, (3) gives
$$
 \langle F(s,u) f(s,u)\rangle
          \le k_f\langle F(s,u)d(s,u)\rangle+\mathcal E
                       \qquad (f=n,l).                           \tag{5}
$$
Indeed the turns double exactly. Translate by one in the
term involving $V_f(\sigma(x))$, using $|V_f(x)|\ll x$.
In particular
$$
 P_Q\le k_n L_Q+\mathcal E,\qquad
 P_D\le k_n L_D+\mathcal E,\qquad
 \langle D(s)Q(u)l(s,u)\rangle\le k_l L_D+\mathcal E.
$$

## 4. Conditioning on the sum of two displacements

Write $M_i=\sum_I\lambda\omega g_i$. The reference omission
is $O(1/B)$ and multiplies a chord, so the signed gain
satisfies
$$
 M_i=\Re\langle\Omega(s) W(u)(1-\overline{z(s)}z(u))\rangle
                         +\mathcal E .
$$
Split at $u$ by $Q+D=1$. The $Q$ part is
$\langle\Omega(s)Q(u)d(s,u)\rangle+\mathcal E$
since $Q(u)>0$ implies $|W(u)-1|\le 2\pi\eta+o(1)$.
In the $D$ part insert $Q(v)/\rho$ in the integrand.
Indeed averaging over $\delta'$ gives $1+O(\eta)+o(1)$
by (2) at each $u$ uniformly, and the original integrand
is bounded by $b\,l(s,u)$. Write
$$
    1-\overline{z(s)}z(u)=
    1-\overline{z(s)}z(v)+\overline{z(s)}(z(v)-z(u)).
$$

In the first term, given $s,\delta+\delta'$, only $D(u)W(u)$
still depends on $\delta$. The permitted rows form a uniform
consecutive piece of the row progression. When this piece has
at least $\epsilon K$ terms, (2) applies. For shorter pieces
both displacements come from rows within $\epsilon K+1$
terms of the same end. Use $l(s,v)\le l(s,u)+l(u,v)$ there.
The first summand costs $O(\epsilon P_1)+O(P_1/K)$ by the
restriction on $\delta'$. For the second translate $s$ to $u$
first and use the restriction on $\delta$. Thus this whole
first term is $\mathcal E$.

The other term has modulus at most
$$
 \rho^{-1}\langle\Omega(s)D(u)Q(v)l(u,v)\rangle
      \le k_l L_D/\rho+\mathcal E .
$$
Indeed after shifting $s$ to $u$, average
$\Omega(u-\delta)$ in $\delta$ by (2), with the remaining
factors fixed, then apply (5). Since $\Omega(s)\ge a+cD(s)$
we obtain
$$
  \begin{aligned}
 M_i&\ge a L_Q+(c-k_l/\rho)L_D+\mathcal E\\
    &\ge 3.394\left[a P_Q+(c-1.462/\rho)P_D\right]+\mathcal E .
  \end{aligned}                                                   \tag{6}
$$

## 5. The other order of the steps

To control the missing distances take the path $s,w,v,u$.
At each $s,\delta$ the average of $Q(w)Q(v)$ over $\delta'$
is $\rho^2+O(\eta)+o(1)$ by (2). Thus
$$
 \rho^2 (P_1-P_Q)
 \le \big\langle D(u)Q(w)Q(v)
       \big(n(s,w)+n(w,v)+n(u,v)\big)\big\rangle+\mathcal E .
$$

* For $n(s,w)$ average $D(u)Q(v)$ over $\delta$ at fixed
  $s,\delta'$. Since $v=u+\delta'$, this gives
  $\rho(1-\rho)P_Q+\mathcal E$ by (2).
* For $n(w,v)$ translate the base to $w$. Now $u=v-\delta'$
  and at fixed $w,\delta$ we may average $D(v-\delta')$
  over $\delta'$. Keeping the factor $Q(w)=1-D(w)$ gives
  $(1-\rho)(P_Q-P_D)+\mathcal E$.
* For $n(u,v)$ translate the base to $u$. The weight
  $Q(w)=Q(v-\delta)$ has mean $\rho+O(\eta)+o(1)$ at fixed
  $u,\delta'$, giving $\rho P_D+\mathcal E$.

Collecting terms gives
$$
             \rho^2 P_1\le P_Q+(2\rho-1)P_D+\mathcal E .        \tag{7}
$$
Section 7 verifies that
$$
       3.394\rho^2 \min\left(a,\frac{c-1.462/\rho}{2\rho-1}
                       \right)>1.192 .
$$
Combining (6) and (7) and choosing $C,J$ large enough
and $\eta,\epsilon$ small enough gives (1) with $1.191$
in place of $1.19$. The same choices work in the normalized
bound after decreasing $\eta$ if needed by (2).

## 6. Absorbing the endpoints on an unbounded sequence of scales

Take $I_0=[2.557X,2.633X]\cap\mathbb Z$. Its distance
from the exterior of $I$ is at least $.0009 X$ for large $X$.
Suppose first that $S=\sum_{n\ge1}2^{-n}\varphi(n)$ is
irrational. At unbounded integer scales **every** legal gap,
step and row progression as in §1 has an integer $s$ in
$[2.5572X,2.6328X]$ with
$$
          \| D_\infty(s+2qh)-D_\infty(s)\|\ge1/3 .
$$
Indeed by [affine cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation)
the expression inside the norm equals $-2^s Q_* S$ modulo
one, with $Q_*=(2^G-1)(2^h-1)(2^{2qh}-1)$. Its bit length
is $\le .075 X+o(X)$ since $qh\le T$, strictly within
the interval length $.0756X+O(1)$.

As in [Disjoint §5](paired-disjoint.md#5-why-the-test-is-also-necessary-for-irrationality),
failure on all sufficiently large scales would give one
rational approximation per scale with denominator
$2^{\lceil2.5572X\rceil}Q_*$ and error at most
$2^{-\lfloor 2.6328X\rfloor}/(3Q_*)$. The nearest integers
double exactly when all centered distances are below $1/3$.
Clearing the denominators at consecutive scales with the
larger power of two and the product of the two odd factors
forces equality of those approximations, contrary to
irrationality.

At the two starts $t=s-ih,t+2qh$ the row lists overlap in
$K-1$ positions. By the triangle inequality
$$
          H_i(t)+H_i(t+2qh)\ge (1-1/K)/3 .
$$
Both starts are on the plateau, so the slack above $1.19$
absorbs the boundary term for both $i$ and every trial.
Under rationality all $Y_{r,i}$ vanish modulo one on the
scan for large scales, giving the error-free inequalities
with equality. This proves the assertion without deciding
the nonvanishing question.

## 7. Checking the constants

Here is a short rational check. Bound $\ln2$ by summing
$2\operatorname{arctanh}(1/3)$ with a geometric remainder.
For $\pi$ use the sum of arctangents at $1/2,1/3$
multiplied by four. Apply alternating Taylor bounds for
the exponential, sine and cosine. In the chord sum use
the exact first term and bound the tail after twelve terms
by $2\pi/4096$. For the cosine loss the first twelve terms
alone suffice.

```python
from fractions import Fraction as F
from math import factorial

def atan_lower(x):
    return sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(20))

pl = 4*sum(atan_lower(x) for x in (F(1, 2), F(1, 3)))
pu = pl + 4*sum(x**41/41 for x in (F(1, 2), F(1, 3)))
x = F(1, 3)
log_lo = 2*sum(x**j/j for j in range(1, 32, 2))
log_hi = log_lo + 2*x**33/(33*(1-x*x))

def exp_sum(y, n):
    return sum(y**j/factorial(j) for j in range(n))

r = F(".8349")
assert r < exp_sum(-1/(8*log_lo), 12)
assert exp_sum(-1/(8*log_hi), 13) < F(".835")

def sine_hi(x):
    return sum((-1)**i*x**(2*i+1)/factorial(2*i+1) for i in range(13))

def cosine_hi(x):
    return sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(13))

den = sum(1-cosine_hi(pl/2**(j-1)) for j in range(1, 13))
num = 2 + sum(2*sine_hi(pu/2**j) for j in range(2, 13)) + 2*pu/4096
assert den > F("3.3946") and num < F("4.9622") < F("1.462")*den
c = F("2.09")
assert F(".7628")**2 < r**3 and F(".835")**3 < F(".764")**2
a_lo = 1-c*(1-F(".7628"))
assert a_lo > F(".50") and 1+c*F(".764") < F("2.60")
assert F("3.394")*r*r*a_lo > F("1.192")
assert F("3.394")*r*r*(c-F("1.462")/r) > F("1.192")*F(".67")
```

## 8. A larger coefficient from the signed transfer

In §4 we paid the length of a chord to move the complete unit
from $u$ to $v$. Its contribution to the signed gain depends on
its direction. We keep track of this direction under doubling.
At vertices where the omission fails to square accurately we
retain the earlier bound and increase the weight of comparisons
starting there.

### The modified weight

Put
$$
 \begin{aligned}
 k_*&=1.066,\qquad \lambda_0=1-\rho^{3/2},\\
 a_*&=\frac{1-k_*\lambda_0/\rho}{1+(2\rho-1)\lambda_0},\qquad
 c_* = k_*/\rho+(2\rho-1)a_*,\qquad
 c_{\rm e}=\frac{1.462-k_*}{\rho}.
 \end{aligned}
$$
In addition to $Q,D$ of §1 use the finite unit
$W_0(s)=e(D_L(s)-D_m(s))$ and put
$$
 \begin{aligned}
 S_0(s)&=\frac1J\sum_{j=1}^J
   \mathbf1_{\max_{|d|\le j}|W_0(s+d+1)-W_0(s+d)^2|\le\eta},\\
 \omega_*(t)&=a_*+\max_{s\in\{t,t+h\}}
         D(s)\big[c_*+c_{\rm e}(1-S_0(s))\big].
 \end{aligned}                                                  \tag{8}
$$
As in §1, both references use the same weight. This requires
just one more ordinary advance in the neighboring lists. The
checks below give
$$
           .60<a_*\le\omega_*\le a_*+c_*+c_{\rm e}<2.76 .
$$

**Theorem.** With the same choices of trials and row progressions
as in §1, for sufficiently large $C,J$ and sufficiently small
$\eta>0$, we have
$$
 \boxed{\displaystyle
 \sum_{t\in I}\lambda(t)\omega_*(t)g_i(t)
      \ \ge\ 1.424\sum_{t\in I}\lambda(t)H_i(t)
                      -O\left(T e^{-R/(CT)}\right)
                                  \qquad(i=0,1).}             \tag{9}
$$
This holds simultaneously on the full row interval and on
all the progressions in §1. The normalized version, dividing
by $\sum_I\lambda\omega_*$ on the left and $\sum_I\lambda$
on the right, holds with the same coefficient. For the
central interval of §6 both estimates hold without the error
at unbounded scales simultaneously for every legal gap, step
and allowed row progression. All the discrepancies can still
vanish.

The nested tests give $|S_0(s+1)-S_0(s)|\le1/J$.
On the progressions in §2, $\mathbb E S_0=1-o(1)$ for fixed
$J,\eta$, by the same entering-slot estimates there through
$2J+1$ advances. In particular the primes dividing the row
stride above $P$ still cost $o(1)$ pointwise at every one
of these finitely many translates. Thus the correction with
$c_{\rm e}$ costs $o(1)$ in the mean of (8). Since
$a_*+c_*\lambda_0=1$, we retain (2) and its normalization
conclusion with $\omega_*$ in place of $\omega$.
Also $\omega_*$ varies by $O(1/J)$ on an ordinary advance.
At every point with $S_0(s)>0$ we have
$$
               |W(s+1)-W(s)^2|\le\eta+O(1/B)
$$
by the uniform reference estimate of §2.

### Controlling the direction

There is a real function $\mathcal V$ on pairs of units
such that for every $\xi,\zeta$
$$
 \Re\big[\zeta(1-\xi)\big]\le k_*(1-\Re\xi)
       +\mathcal V(\xi^2,\zeta^2)-\mathcal V(\xi,\zeta).
                                                               \tag{10}
$$
We will verify this below with the bounds
$$
 \begin{aligned}
 |\mathcal V(\xi,\zeta)|&\ll |1-\xi|,\\
 |\mathcal V(\xi,\zeta)-\mathcal V(\xi,\zeta')|
         &\ll |1-\xi|\,|\zeta-\zeta'|.
 \end{aligned}                                                 \tag{11}
$$
The factor $|1-\xi|$ in the second bound is important when
the total discrepancy is small.

Use the notation and error convention (4) of §3 with
$\Omega_*(s)=\omega_*(s-ih)$ and $M_{i,*}=\sum_I\lambda\omega_*g_i$.
The conditioning argument in §4 up to the last term applies
unchanged, since $\Omega_*(s)$ is bounded and independent of
the two displacements at fixed $s$. Put
$$
        \xi=\overline{z(u)}z(v),\qquad
        \zeta=W(u)\overline{z(s)}z(u).
$$
The last term there uses
$W(u)\overline{z(s)}(z(v)-z(u))=-\zeta(1-\xi)$, giving
$$
 M_{i,*}=\langle\Omega_*(s)Q(u)d(s,u)\rangle
     -\rho^{-1}\left\langle
       \Omega_*(s)D(u)Q(v)\Re\big[\zeta(1-\xi)\big]
                       \right\rangle+\mathcal E .             \tag{12}
$$

Split the subtracted term by $S_0(u)+(1-S_0(u))$.

* In the first part apply (10). On an ordinary advance $\xi$
  squares exactly. Wherever $S_0(u)>0$, the second unit
  $\zeta$ squares with error at most $\eta+O(1/B)$. Thus
  by (11) and $|1-\xi^2|\le2|1-\xi|$, replacing the terminal
  potential by its value on the actual next two units costs
  $O(\eta+1/B)l(u,v)$ pointwise. The difference of potentials
  now costs $\mathcal E$ in the bracket. Indeed shift the root
  by one, using (11), the $O(1/J)$ variation of
  $\Omega_*(s)D(u)Q(v)S_0(u)$ and the translation estimates in
  §3. The remaining angular cost is $k_*d(u,v)$.
* In the second part bound the real term above by $l(u,v)$.
  Apply (5) on this edge with the full factor
  $\Omega_*(s)D(u)Q(v)(1-S_0(u))$. The same proof applies
  with both displacements fixed when translating by one,
  since the factor lies in $[0,3]$, varies by $O(1/J)$ and
  $\langle l(u,v)\rangle\ll P_1+B_\partial$. This costs
  at most $1.462d(u,v)$ under that weight, up to $\mathcal E$.

For these two bounds translate $s$ to $u$ and average
$\Omega_*(u-\delta)$ over $\delta$ with $u,\delta'$ fixed.
This gives $1+O(\eta)+o(1)$ by (2). Relabeling $u,v$ as
$s,u$, the total subtracted term in (12) is bounded above by
$$
  \left\langle D(s)Q(u)
        \left[k_*/\rho+c_{\rm e}(1-S_0(s))\right]d(s,u)
  \right\rangle +\mathcal E.
$$
The first term of (12) pays the entire $c_{\rm e}$ correction
since $\Omega_*(s)\ge a_*+D(s)[c_*+c_{\rm e}(1-S_0(s))]$ for
both references. Consequently
$$
 \begin{aligned}
 M_{i,*}
    &\ge a_* L_Q+(c_*-k_*/\rho)L_D+\mathcal E\\
    &=a_*[L_Q+(2\rho-1)L_D]+\mathcal E\\
    &\ge (a_*/k_n)[P_Q+(2\rho-1)P_D]+\mathcal E\\
    &\ge (a_*\rho^2/k_n)P_1+\mathcal E,
 \end{aligned}
$$
using (5) and (7). Below we check
$a_*\rho^2/k_n>1.4244$. Thus after choosing $C,J$ sufficiently
large and $\eta,\epsilon$ sufficiently small, we obtain (9)
with $1.4242$ in place of $1.424$, including after normalization.
The remaining slack allows the endpoint argument of §6 for
both versions on the same sequence of scales.

### Verifying the two-angle inequality

Run the [integer verifier](experiments/paired_intact_transfer.py)
with NumPy and assertions enabled from the repository root.

~~~sh
python3 -B experiments/paired_intact_transfer.py
~~~

Write $\xi=e(x),\zeta=e(y)$ and
$$
 R_*(x,y)=\cos(2\pi y)-\cos(2\pi(y+x))-k_*(1-\cos(2\pi x)).
$$
Use $M=256$ locally. Divide the integer array produced by
the verifier by $10^9$ and interpolate bilinearly on the
periodic square mesh of side $1/M$. This defines
$\mathcal V(e(x),e(y))$. The row at $x=0$ vanishes, giving
the first bound in (11) by Lipschitz continuity. On each
strip between consecutive grid values of $y$, the slope
in $y$ varies piecewise linearly and continuously in $x$.
It vanishes at $x=0$ and hence has magnitude $O(\|x\|)$,
uniformly over the finitely many strips. This gives the
second bound in (11) since circular distances and chord
lengths are comparable.

On each cell of the finer mesh of side $h_*=1/(2M)$, both
potential terms in (10) are bilinear. At every fine vertex
with $x\ne0$ modulo one the verifier checks (10) with an
extra margin $30/M^2$ added to $R_*$. On the line $x=0$
there is equality. On cells disjoint from this line the
error in interpolating $R_*$ is at most
$(3+k_*)(2\pi)^2/(32M^2)$ by the two separate second
derivative bounds. For a cell touching the line take signed
$x$ with $|x|\le h_*$. Since
$$
          R_*(x,y)=x\int_0^1 \partial_x R_*(tx,y)\,dt,
$$
compare the integral with its values at the two vertices
on the opposite edge $x'=\pm h_*$. The interpolated
$R_*$ uses those values multiplied by $x$, because the
zero vertices vanish. The second derivatives in $x,x$
and $x,y$ bound the difference from $R_*(x,y)$ by
$$
 |x|(2\pi)^2\big[(1+k_*)h_*/2+h_*\big]
     \le (|x|/h_*)30/M^2 .
$$
The right side is exactly the interpolated margin. This
proves (10) on the whole torus.

For the integer checks the verifier bounds $\pi$ within
$10^{-18}$ of its lower truncation using 40 terms of each
arctangent in §7. The degree-30 cosine polynomial has error
at most $\pi^{32}/32!$ on $[0,\pi]$. Including argument
and rounding errors, each entry of the cosine table is
accurate to within two units of $10^{-9}$. Seven added
units cover the three cosine coefficients since
$2(2+k_*)<7$. Each midpoint or cell-center interpolation
rounds up, as does the margin. The 40 iterations only
construct the array. The final check compares the rounded
upper bound on $R_*$ plus the interpolated initial array
with the terminal array at every fine vertex, reducing
the two fine indices modulo $M$ to double the angles.
The resulting array has minimum zero and maximum
$850950406$. The range checks keep all products below
$2\cdot10^{12}$ in absolute value in signed 64-bit arithmetic.

Finally the verifier uses the logarithm and exponential
bounds of §7 and the first twelve terms in $1/k_n$, with
the degree-32 upper cosine polynomial, to check
$$
   .83498887<\rho<.83498888,\qquad 1/k_n>3.39464 .
$$
These suffice by rational interval arithmetic for the
bounds on (8) and $a_*\rho^2/k_n$ used above.
