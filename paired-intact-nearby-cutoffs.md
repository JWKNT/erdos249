# A strict loss with nearby sieve cutoffs at one physical scale

The loss here uses **one scale and one family of genuine
positions**. Varying the cutoff changes the base stride.
All lists use the proper-divisor rule and a single
true complete scalar. The original $N$ rows, frequency one,
both references, strict returns and odd pairing stay intact.

## 1. Result

At any sufficiently large integer scale $X$ take the retained
pairs of its cell in [Fixed linear §§1–6](paired-intact-fixed-linear.md).
Write $m=\lfloor\log_2 X\rfloor+1$, $P=m/10$, $M=m^3$,
$N=\lfloor X^{.8}\rfloor$, $H(y)=2\prod_{p\le y}p$ over primes,
$L=\lfloor\log_2(X/(m\exp(\sqrt{\ln m}/4)))\rfloor$. Use the
full consecutive scan $I$ of [Disjoint](paired-disjoint.md)
with endpoints $2.556X+O(1),2.634X+O(1)$. A retained pair
has gap $G$ and each prime $\ell\in[M,2M]$ with
$\ell\nmid G+j$ for $|j|\le3m$ is legal. Neither the
pairs nor the prime sets depend on the variant below.

Use one cutoff level per distinct primorial, represented by
$y=P$ and by each prime in $P<y\le P+m/\ln m$. Put $h=H(y)\ell$
and use either $V_y$ of Disjoint (2) with parameter $y$,
or the unchanged $V=V_P$. Define
$$
 D_k(t)=\Delta_h\Delta_G\sum_{j=1}^k 2^{-j}V_y(t+j),\qquad
 A_i(t,r)=D_L(t+2rh)-D_m(t+ih),\quad N\le r<2N,
$$
and take the score
$$
           B(G,\ell,y)=\max_{i=0,1}\mathbb E_r
                         |\mathbb E_{t\in I} e(A_i(t,r))| .
$$
Here $e(z)=\exp(2\pi\mathrm i z)$, $\Delta_h f(t)=f(t+h)-f(t)$
and the means are uniform. For unchanged $V_P$ substitute it
in $D_k$. The prime and reference may depend on the pair, and
the reference is fixed over the rows.

**Theorem.** Put $\rho=\exp(-1/(8\ln2))$,
$J=(1+\rho)^2/4=.84179604089\ldots$. For each fixed
$0<\delta,\eta<1$ there exist $c=c(\delta,\eta)>0$ and
$K=K(\delta,\eta)$ such that at every sufficiently large
scale, at all but at most $K$ cutoff levels, the following
holds. Apart from a $\delta$ fraction of the retained pairs,
at most an $\eta$ fraction of their legal primes have
$B(G,\ell,y)\ge J-c$.

There are two further versions.

* Replace the inner modulus by
  $\sup_F|\mathbb E_{t\in I}e(k A_i(t,r)+F(t))|$ for a
  fixed nonzero integer $k$, where $F$ may be a different
  real polynomial of fixed bounded degree on each residue
  modulo $h$, as in [Fresh scans §1](paired-intact-fresh.md).
  The constants may also depend on $k$ and the degree bound.
* Keep the original cutoff $P$ throughout and use
  $h=H(P)d\ell$ with $d$ any positive $P$-smooth integer
  up to $\exp(\sqrt m)$. The assertion holds except in at
  most $K$ dyadic bins for $d$. At every other bin it holds
  separately at **every** such integer $d$.

These bounds permit exceptions at the canonical level
$P$ itself or $d=1$. They use the extra strides in the
actual comparison. In the smooth version it suffices to try the
bounded multipliers $d=2^j$ with $0\le j\le K$.
Section 7 covers all legal primes with threshold
$J+\epsilon$ or with a further multiplier. Section 9
relates complete discrepancies back to the original step.
The constant loss here does not reach the rational
prediction $\rho$. See [Canonical wave](paired-intact-canonical-wave.md)
for a free-scalar obstruction to forcing even this result
at the canonical step through consecutive scales alone.

## 2. One raw field

Suppose the assertion fails. Take a sequence tending to
infinity with $K\to\infty$, $c\to0$ and violating levels,
or one violating integer from each of the violating bins.
Sample one such level uniformly, then a violating pair
uniformly among its at least $\delta$ fraction, then a
violating legal prime among the at least $\eta$ fraction.
In particular every conditional prime weight is
$O_\eta(\ln M/M)$ by the product test for legality.
The resulting gap marginal on occurrences is dominated
by $1/\delta$ times the full occurrence law. Sample the row
uniformly last.

In both versions $h=X^{.1/\ln2+o(1)}$ uniformly, since
$H(P+m/\ln m)/H(P)=X^{o(1)}$ by the prime number theorem.
The physical increment $h/3$ is still a multiple of four,
and all the arguments in Disjoint fit since $Nh=o(X)$.
An overlap across the gap would violate the test on
$\ell$. Both choices of $V$ in the first version give turns
differing by $O(h2^{-L})=o(1)$ pointwise. Indeed the term
$n(F_y(n)-F_P(n))-(\chi_y(n)-\chi_P(n))$ in their difference
becomes $h(F_y(n)-F_P(n))$ after the first $h$ difference,
constant on all translates by $h$. The discrepancy between
the two cutoff lengths therefore uses only slots $L+1$ to
$m$. The same reasoning cancels all these changes at
infinite length.

Take $y_*=P+m/\ln m$ in the first version and $P$ in the
second. Put
$$
 f(t)=e(-2^t S_\varphi),\qquad
 w(t)=e\left(-\sum_{j>L}2^{-j}V_{y_*}(t+j)\right),
 \qquad S_\varphi=\sum_{n\ge1}2^{-n}\varphi(n).
$$
The complete comparison always uses $f$ by Disjoint (3)
and affine cancellation. The omission at a raw site may be
replaced by $w$ at $o(1)$ cost in scan mean, uniformly in
every trial. In the first $O(\ln m)$ slots the probability
of a changed prime at each slot is bounded by
$\sum_{P<p\le y_*}(1/p+O(1/X))=O(1/(\ln m)^2)$
by the prime number theorem with the remainder used in
[Poisson §4](paired-poisson.md). A sufficiently large multiple
of $\ln m$ leaves
a vanishing geometric tail. At the reference use the
uniform $O(1/\ln m)$ error of Disjoint (5).

## 3. Projection

Use [Fresh scans §§3–4](paired-intact-fresh.md) with the
eight sites $t+\{0,G\}+\{0,h\}+\{0,b\}$, $b=(2r-i)h$,
after recentering the reference at $t$. All translates
are $o(X)$ since the fixed-walk gaps are $O(X/Y)$ with
$Y=(\ln\ln X)^a$ and fixed $a>0$. For precision these are
the checks on their projection for the present family.

1. Raw labels of fixed count separated by $10\ln m$ have
   the product law of $u\delta_1+(1-u)d\theta$ with
   $u=\rho^{1/4}$ and Haar $d\theta$, including in each
   residue of a common modulus for any fixed number of
   trials. Use $H(y_*)$ times their distinct step primes
   and, in the smooth variant, the product of the selected
   $d$'s. It has size $X^{.1/\ln2+o(1)}$ and only the
   step primes lie above $y_*$. Thus the subdivision,
   frozen factors, CRT estimate and induction for twists in
   Fresh scans §3 apply as stated. The displaced cutoff
   still has $\ln(X2^{-L}/y_*)=\sqrt{\ln m}/4+O(1)$.
   The one-step entering estimate is unchanged.
2. Every nontrivial difference of offsets gives vanishing
   probability to any interval of length $20\ln m$.
   For differences involving $b$ use the uniform row.
   For the remaining $h,G\pm h$ condition on level and
   pair and use the individual prime weight bound.
   For $G$ alone the gap modulus
   $Q=12\operatorname{lcm}(1,\ldots,\lfloor\sqrt{\ln((m+1)\ln 2)}\rfloor)$
   of Fixed linear exceeds $20\ln m$ eventually, and a fixed positive proportion
   supported on one gap contradicts (2) there. The same
   holds for differences between choices within a replicated
   trial. Thus translates attached to distinct labels in
   the repeated-label proof are separated with probability
   tending to one, by fixing the other trials and using
   one differing role.
3. Translation by one in the scan squares $f$ exactly
   and $w$ with $o(1)$ mean error. For each fixed number
   of powers the same projection can be used on their
   joint list. The optimized twist can be translated along
   with the comparison. The Fourier signs and conjugations
   do not affect the modulus bound.

Consequently, as in [Fresh blocks §2](paired-intact-fresh-blocks.md),
the selected mean score is bounded by the average of
$$
    \left(\prod_{v\in\{0,G\}+\{0,h\}}
                    U(t+v)V(t+b+v)\right)^{1/4},                 \tag{1}
$$
up to arbitrarily small error. Here $U,V$ are common
fields on the cyclic scan for all selected levels and trials.
At each site and each draw of the atom rotation they arise
for all successive doubling powers $j$ as
$$
 U=|u+(1-u)A|^4,\quad V=|u+(1-u)C|^4,\qquad
 A=\mathbb E R^{2^j},\quad C=\mathbb E(R')^{2^j},
$$
with $R,R'$ unit variables of Haar ratio. The average
includes the atom draws, powers, trials and starts. As in
that proof take limits first at fixed projection tolerance
and number of powers, then send the tolerance to zero and
the number of powers to infinity, or take a slow diagonal.

## 4. A real multiplier and its equality case

Let $\theta$ be a cyclic frequency in turns. Put
$$
 Q_\theta=\cos^2(\pi G\theta)\cos^2(\pi h\theta),\quad
 T_\theta=\mathbb E Q_\theta\, e(b\theta),\quad
 V_\theta=1-\mathbb E Q_\theta .
$$
The expectation includes the trial and row. Uniformly
$$
 \operatorname{dist}(T_\theta,[0,1])=o(1),\qquad
              V_\theta\to0\ \Longrightarrow\ T_\theta\to1 .      \tag{2}
$$

For the first claim write $h=d'H(P)$ with
$d'\le 2M X^{o(1)}$. Take fixed $0<\epsilon<1<A_0$.
When $N\|2h\theta\|>A_0$ the row mean has modulus
$O(1/A_0)$, since the reference is fixed. When
$N\|2h\theta\|<\epsilon$ the contribution is within
$O(\epsilon)$ of $[0,1]$, since an odd nearest integer
is killed by $\cos^2(\pi h\theta)$. For any two intervening
trials with nearest integers $a_1,a_2$,
$$
       |d'_2a_1-d'_1a_2|\le(d'_1+d'_2)A_0/N=o(1).
$$
Thus $a_1/d'_1=a_2/d'_2$ exactly, and the residuals
scale proportionally to $d'$. All intervening $d'$ lie
within a factor $A_0/\epsilon$ and have total probability
$o(1)$, since the base multipliers grow between levels by
at least $m/10$ or are taken from distinct dyadic bins and
the primes vary by at most a factor two. Now take
$\epsilon$ small and $A_0$ large.

For the second claim we have $\|G\theta\|,\|h\theta\|\to0$
in probability. On at least a fixed positive fraction
of the original pairs $\|G\theta\|=o(1)$ uniformly by
domination and Markov. Fixed linear (2) and its bounded
signed-walk conclusion give, for some fixed integer $D_0$,
$$
        \|jD_0 Q\theta\|=o(1)
            \quad\text{uniformly for }1\le j\le c X/(QY),
$$
where $c>0$ is fixed. Hence $\|D_0Q\theta\|=o(QY/X)$
by taking the first multiple crossing a fixed small arc.
In particular $\theta=a/(D_0Q)+o(Y/X)$ for an integer $a$,
with $NhY/X=o(1)$ uniformly.

Condition on a level and let the base stride (before
multiplication by $\ell$) times $a/(D_0Q)$ reduce to
$a'/q$. We have $q\le D_0Q=m^{o(1)}$. For $q>1$ there
is an absolute positive lower bound depending only on
$\eta$ for the conditional expectation of
$\|\ell a'/q\|^2$. For bounded $q$ this follows from
coprimality. Along any $q\to\infty$, at most a fraction
$2\epsilon+O(2^{\omega(q)}/\varphi(q))=2\epsilon+o(1)$
of the unit classes have distance at most $\epsilon$ by
inclusion-exclusion. Each class contributes at most
$O(M/(\varphi(q)\ln M))$ primes by Brun–Titchmarsh
since $q=M^{o(1)}$.
Use the individual weight bound and choose $\epsilon$
sufficiently small in terms of $\eta$. Thus the probability
of levels with $q>1$ tends to zero. On the remaining levels
$N\|h\theta\|=o(1)$, proving the second assertion.

## 5. The strict loss

Each geometric mean of four values in (1) is bounded
above by its arithmetic mean minus $.15$ times its
variance, since all entries lie in $[.691,1]$. Indeed
the logarithm is strongly concave with second derivative
at most $-1$, and $\exp(-v/2)\le1-v/4$ for $0\le v\le1$.
The product of the two geometric means is therefore at
most the product of arithmetic means minus $.1$ times
the sum of the two variances.

Averaging that last error and applying Parseval gives
$.1\sum_\theta V_\theta(|\widehat U|^2+|\widehat V|^2)$.
The product of arithmetic means has multiplier $T_\theta$,
up to conjugation. Replace it by its nearest point
$t_\theta$ of $[0,1]$ at cost $o(1)$ by (2).
Thus the mean in (1) is at most the mean of $(U+V)^2/4$
minus the average over powers and draws of
$$
 \sum_\theta \left(
 \frac{1-t_\theta}4|\widehat U+\widehat V|^2+
 \frac{t_\theta}4|\widehat U-\widehat V|^2+
 .1 V_\theta(|\widehat U|^2+|\widehat V|^2)\right)               \tag{3}
$$
up to $o(1)$. If (3) tends to zero then
$\mathbb E|U-V|^2\to0$ by (2). Indeed on frequencies with
$t_\theta<1/2$ the variance weight is bounded below by a
positive constant along our sequence.

We recall the angular bound, in this case with an explicit
stability term. Use exactly $\gamma,D,\lambda,L,\tau,S$
of [Fresh blocks §§2,4](paired-intact-fresh-blocks.md),
where $S=1+\rho$, $L=\tau/(2S)$ locally in this paragraph.
For the same laws through all doublings,
$$
 \gamma=\Re(A+C)-1,\quad
 D=1-(\Re A)^2-(\Re C)^2-\tfrac4{11}((\Im A)^2+(\Im C)^2),
 \qquad 0\le D\le1 .
$$
The pointwise expansion there, with no clipping or
step-variance cost, gives
$$
 \frac{(U+V)^2/4-J}{\tau S/2}
 \le q+Lq^2
 \le \gamma+.044\gamma^2-.066D-.0006D,\qquad q=\gamma-\lambda D.
$$
Indeed $U+V\le S+\tau q$ and completing the square in
$\gamma$ gives a positive error at most
$L\lambda^2\cdot.044 D^2/(.044-L)<.00463D^2$,
where $L<.04197$, $.07132<\lambda<.07133$.
Use (10) of Fresh blocks to average. Our assumption of
score at least $J-o(1)$ now forces both (3) and
$\mathbb E D$ to tend to zero.

This is impossible. Within any law with $D=0$,
Bessel for $R^{2^j}$ against the constant and the Haar
ratio forces $A,C$ real with $A^2+C^2=1$. Equality gives
$R^{2^j}=A+C Z$ for a Haar unit $Z$, hence $AC=0$ by
taking moduli. Therefore $U\ne V$. By compactness,
$D+|U-V|^2$ has a positive lower bound on all the laws
used above. This proves the theorem.

## 6. An obstruction to a loss uniform in the pair fraction

The constant $c$ cannot be bounded below independently
of $\delta$ by this free-scalar method. For each small
fixed $\delta>0$ choose a half period $P_0\asymp X^{1/2}$
such that a fraction at least $2\delta-o(1)$ of the retained
pairs have $d_G=\operatorname{dist}(G/P_0,2\mathbb Z)\le
2\delta$. This follows by choosing $1/P_0$ uniformly in
$[X^{-1/2},2X^{-1/2}]$, since $G\asymp X/Y$ uniformly.
Use the model of [Canonical wave §1](paired-intact-canonical-wave.md)
with every genuine omission of §1. Take a sparse sequence of
scales with disjoint intervals $[2X,4X]$, and on each interval
the square wave of half period $P_0$. Use the geometric
correction of [Canonical wave §4](paired-intact-canonical-wave.md)
on the resulting sequence of prescribed turns, taking any
values outside these intervals. The single resulting scalar
works at every selected scale up to errors tending to zero
by that proof. Here the prescription uses the common $w$ of
§2, replacing $e(W_X)$ there. Indeed the mean doubling error
still tends to zero on each interval by §3 and the interval
endpoints have negligible cost.

For clarity, the $O(X/P_0)$ pieces of constant wave values
now use the raw product law by splitting at length $X^{.4}$
in place of $X^{.8}$. After taking residues modulo $H(y_*)$
the pieces still have $\gg X^{.24}$ progression indices
and admit the same subdivision into chunks of length
$\lfloor X^{.2}\rfloor$. For $h=o(P_0)$ the colors at
$s,s+h$ agree except on negligible mass. Since $Nh/P_0$
tends uniformly to infinity, the sweep over $2rh$
averages a periodic step function of bounded variation
per period up to $O(h/P_0+P_0/(Nh))$. Thus the two factors
of [Canonical wave (4)](paired-intact-canonical-wave.md)
have product mean
$$
       (\mu-\kappa d_G)^2+o(1)\ge J-4\mu\kappa\delta-o(1),
   \qquad \mu=(1+\rho)/2,\quad\kappa=\mu-\sqrt\rho .
$$
Indeed each factor has mean $\mu-\kappa d_G$. The resulting
scalar must be irrational for small $\delta$, since rationality
would give $\rho+o(1)$ by the original gap modulus.
The bound holds simultaneously at both references, every
legal step prime, and every level of both versions. This
is a comparison construction only. It gives no information
identifying the free scalar with the totient series.

## 7. An upper bound with no prime exceptions

Theorem §1 with $J-c$ replaced by $J+\epsilon$ for fixed
$\epsilon>0$ holds for **all** legal step primes on each
retained pair in its conclusion. If a further multiplier
$Q$ from Fixed linear is inserted in $h$ and the same $V$
is used, one may keep **both** the strict improvement
$J-c$ and no prime exceptions. These claims include the
twists of §1.

For the first claim take one offending prime for each
selected pair. The first assertion of (2) in §4 uses no
prime diffuseness. In the projection $h$ alone has diffuse
law from the choice of levels. Indeed for fixed $h$ only
one cutoff level is possible by unique factorization.
For the smooth variant the factor $\ell>P$ again gives
uniqueness. For $G\pm h$ any fixed exceptional translate
forces $G$ to be among $X^{o(1)}$ possibilities, even
including a neighborhood of width $20\ln m$. The number
of possible $h$ is $X^{o(1)}$. A subfamily of fixed positive
proportion with this restriction contradicts Fixed linear
(2), since even its bounded-fold sumset has cardinality
$X^{o(1)}$. Thus the projection holds and dropping the
nonnegative loss (3) proves the first claim. For the second
claim the extra factor $Q=m^{o(1)}$ is $P$-smooth, so the
same projection works on multiplying the common modulus
by $Q$. All denominators $q$ in the second
assertion of §4 now divide the fixed $D_0$. Thus $q=1$
with probability tending to one by coprimality alone.
No prime distribution in residue classes is needed.

For the actual unchanged cutoff $P$ the smooth version of
§1 in particular gives one bounded multiplier $d=2^j$
with the asserted strict improvement at every sufficiently
large scale. One may use $0\le j\le K$ since these lie in
distinct bins. For the changing cutoff version it likewise
suffices to try $P$ and the first $K$ primes larger than
$P$. All extra multipliers in that application are polynomial
in $m$.

## 8. Sharpness without a positive prime fraction

In the free-scalar model the constant $J$ of §7 is sharp,
including the original canonical cutoff and all the nearby
levels in the first version of §1. In fact for **one**
irrational scalar, simultaneously at every sufficiently
large integer scale, at **all** such cutoff levels and
**every** legal strict gap, at least $m^{3-o(1)}$ legal
step primes give both ordinary signed means
$$
                              J+o(1).
$$
The omitted turns are the true ones and the whole original
list of rows is used. The fraction of primes here may go
to zero.

### A slowly growing period in the gap modulus

We use a periodic choice of colors which varies slowly
with the scale. For large $s$ put
$$
  j=j(s)=\left\lfloor \tfrac14\log_2(\ln\ln s)\right\rfloor,
  \qquad \lambda(s)=\left\{\tfrac14\log_2(\ln\ln s)\right\},
  \qquad q_j=2^j.
$$
Use $C_j(s)=\mathbf1_{\{s\bmod 4q_j<2q_j\}}$. Take
$c(s)=C_{j+1}(s)$ when $s\bmod q_j<\lambda(s)q_j$ and
$c(s)=C_j(s)$ otherwise. On $[2X,4X]$ one may freeze
$j,\lambda$ at $2X$ except for a fraction $o(1)$ of sites.
Indeed the argument of the floor varies by $o(1)$ and
the switching boundaries have density $O(1/q_j)$.
At a crossing the common intermediate color applies up
to this same vanishing error. For the frozen rule the
period $W=4q_{j+1}$ divides the gap modulus
$Q_X=\operatorname{lcm}(1,\ldots,\lfloor\sqrt{\ln\ln X}\rfloor)$
of Disjoint since $W\le\sqrt{\ln\ln X}$ eventually.
The color has mean exactly $1/2$ on each progression
modulo 8 over a period. To see this, condition on $s$
modulo $q_j$, a multiple of 8. This fixes the choice of
color rule while either color remains balanced. There
are $O(1)$ color changes in each period.

The base stride $H(y)$ has two-adic valuation exactly two
for every cutoff in §1. At the given level take
$$
                    (H(y)/4)\ell\equiv1\bmod q_{j+1}.
$$
This specifies one reduced residue class. Since
$q_{j+1}\ll(\ln m)^{1/4}$, the
[Siegel–Walfisz bound used in Cube](cube.md)
gives $\gg M/(\varphi(q_{j+1})\ln M)=m^{3-o(1)}$ primes
in this class. The $O(m^2)$ forbidden step primes are
negligible, uniformly in the gap. Thus a gap shift fixes
the frozen color, a step adds 4 modulo $W$ and hence
changes the color on a fraction $O(1/W)$ of sites, and
a uniform remote displacement adds $8r$ modulo $W$,
sampling the two colors equally up to $O(W/N)$ on each
initial residue. No equidistribution of gaps is needed.

### One scalar through all scales

Let $U_X(s)=-\sum_{j>L}2^{-j}V_P(s+j)$ be the single-site
omitted turn at the canonical $P$ and $L$, and put $v_s=-c(s)U_s(s)$,
using the integer $s$ itself as a scale in this last
definition. Define the initial segment arbitrarily and put
$$
    z_s=v_s+\sum_{j\ge0}2^{-j-1}
                       \operatorname{ctr}(v_{s+j+1}-2v_{s+j}).
$$
Here $\operatorname{ctr}$ takes a centered representative.
These turns double exactly modulo one, so $z_s=-2^s\alpha$
modulo one for a single scalar $\alpha$. On $[2X,4X]$
the mean circular distance between $U_s(s)$ and $U_X(s)$
is $o(1)$. Indeed only $O(1)$ primes and $O(1)$ slots
change. The changed prime cost uses a union bound over the
first $O(\ln m)$ slots and the remaining geometric tail.
Each changed slot costs $o(1)$ by the single entering
estimate. The same estimate applies to the ordinary
doubling error of $U_X(s)$. Consequently the one-step
defect of $v_s$ has mean distance $o(1)$, using the color
switch density too. Geometric truncation gives the same
conclusion for $z_s-v_s$. All of these estimates are uniform
on the translated full scan. By §2 the omission at any
nearby level can also be used. This constructs the common
model with the exact omissions.

For each fixed row, condition the start on its residue
modulo $W$. On this class the eight raw omission variables
have the independent law of §3 in the limit, uniformly.
Indeed split further into classes modulo $W H(y_*)$ and
apply the same proof. Off a vanishing fraction of sites
the four reference colors agree and the four remote colors
agree. The model mean at this row is therefore the average of
$\rho^{c(t)+1-c(t+2rh)}$ up to $o(1)$, with the frozen
rule and the reference shift absorbed. Averaging over the
rows now gives $J+o(1)$ by the two balance statements above.
If $\alpha$ were rational all complete comparisons would
vanish modulo one eventually by the gap modulus, forcing
mean $\rho+o(1)$ on the same tests by the true omitted
law. Thus $\alpha$ is irrational. No conclusion follows
about the arithmetic scalar $S_\varphi$ from this construction.

## 9. Transfer to the canonical steps

For a fixed legal $\ell$ write $h=H(P)\ell$. At any level
of §1 the new step is $dh$ with integer $d=X^{o(1)}$.
Let $Y_i^{(d)}$ denote $A_i$ from §1 with step $dh$ and
both finite lengths replaced by $\infty$. These complete
turns obey the exact relation
$$
 Y_i^{(d)}(t,r)=
   \sum_{a,b=0}^{d-1}
       Y_i^{(1)}(t+ah+(d-1)ih+b(2r-i)h,r)\pmod1.              \tag{4}
$$
Indeed use the complete scalar identity and telescope first
the $dh$ difference, then the displacement $(2r-i)dh$.
In particular the entire family is coupled to each
original canonical step through the same row $r$.

Use the interior $I_-=[2.5571X,2.6329X]\cap\mathbb Z$ and
central taper $\lambda$ on $[2.557X,2.633X]$ from
[Centered grades](paired-intact-centered-grades.md).
At fixed $r$ every shift in (4) takes $I_-$ into the plateau.
Thus for $H_i^{(d)}=\mathbb E_r\|Y_i^{(d)}(t,r)\|$ we have
$$
 \sup_d d^{-2}\sum_{t\in I_-}H_i^{(d)}(t)
                 \le\sum_{t\in I}\lambda(t)H_i^{(1)}(t)
$$
at all large scales, with no boundary error. The supremum
is over either full family in §1. Write $g_i$ for the
canonical row mean of $\cos(2\pi(A_i-Y_i))-\cos(2\pi A_i)$.
For the weight $\omega$ of Centered grades we have
$$
 \sum_{t\in I}\lambda(t)\omega(t)(g_0(t)+g_1(t))
   \ge 1.6708\sum_{i=0,1}\ \sup_d d^{-2}
                  \sum_{t\in I_-}H_i^{(d)}(t)
             -O(\exp(-X^{.05})),
$$
by applying its (1), since $Nh=X^{.8+.1/\ln 2+o(1)}$.
Thus a fixed positive lower bound for the interior mean
of $H_i^{(d)}$ at a bounded multiplier would transfer to
the weighted test at the original step.
The angular upper bound of §1 gives no such margin by itself.
