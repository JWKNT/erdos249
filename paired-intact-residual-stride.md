# Removing exceptional primes and the exact scale of the extra stride

Use [Nearby cutoffs §§1–5](paired-intact-nearby-cutoffs.md).
The exceptional primes in that result are controlled by
a much smaller integer than the gap modulus. At all but
boundedly many levels a common extra multiplier of this
size gives a strict bound at **all legal primes** on most
pairs. Section 4 shows the size is sharp in the model with
a free scalar.

Without the extra multiplier, §9 gives an alternative at
**every legal prime** on most pairs at all but boundedly
many levels. Either the modulus score is strictly below
$J=(1+\rho)^2/4$ by a fixed margin, or both actual
cosines are simultaneously below $-(1+\rho)/2+\epsilon$
on a positive fraction of starts. Here
$\rho=\exp(-1/(8\ln 2))$ and $\epsilon>0$ is fixed.

Sections 5–8 describe equality in the limit, including
tests of the genuine omissions at large dyadic powers.
For the ordinary modulus, near equality would force
the row means of the two actual finite lists to approach
the pairs of magnitudes $(1,\rho)$ and $(\rho,1)$ on
asymptotically equal fractions of the residue classes.
These conclusions use the original odd pairing and all
the original rows at each tested step. They still allow
the canonical step to be exceptional.

## 1. The residual modulus

Use the pairs and genuine gaps from [Fixed linear §§1–6](paired-intact-fixed-linear.md)
at each sufficiently large integer scale $X$, with
$$
 \begin{gathered}
  m=\lfloor\log_2 X\rfloor+1,\quad P=m/10,\quad
  H=2\prod_{p\le P}p,\quad
  R=\lfloor\sqrt{\ln((m+1)\ln2)}\rfloor,\quad
  Q=12\operatorname{lcm}(1,\ldots,R),\\
  g=(Q,H),\qquad \Lambda=Q/g .
 \end{gathered}
$$
Thus $Q\mid G$ for every retained pair of gap $G$. We have
$$
    \ln Q\sim R,\qquad
    \ln\Lambda\sim\sqrt R,\qquad \Lambda=m^{o(1)} .
$$
Indeed the first layer of primes in the lcm is absorbed
by $H$. For $\vartheta$ the first Chebyshev function,
$\ln\Lambda=\sum_{j\ge2}\vartheta(R^{1/j})+O(1)$, giving
the assertion by the prime number theorem.

Use $B(G,\ell,d)$ of Nearby cutoffs at step $h=dH\ell$
with the original $V_P$. Here $\ell$ is a legal
prime in $[m^3,2m^3]$. The reference is fixed over rows
and the average over the full interval of starts is taken
in modulus on each row.
Set $\rho=\exp(-1/(8\ln2))$, $J=(1+\rho)^2/4$.
The nearby levels $y$ are $P$ and every prime through
$P+m/\ln m$ above $P$, with $H(y)=2\prod_{p\le y}p$.
The theorem also allows the twists and fixed harmonics of
Nearby cutoffs §1.

**Theorem.** For each fixed $\delta,\eta\in(0,1)$ and
$\alpha>0$, there are $c>0,K<\infty$ such that the
following hold at all sufficiently large $X$.

1. At all but $K$ of the primorial levels $y$ of Nearby
   cutoffs, at least a fraction $1-\delta$ of the pairs
   satisfy
   $$
     B(G,\ell,\Lambda H(y)/H)<J-c
                      \quad\text{for every legal }\ell .
   $$
   This holds also with $V_y$. The same statement holds
   for $d=\Lambda 2^k$, $0\le k\le\lfloor\sqrt m\rfloor$,
   with at most $K$ exceptions among the $k$.
2. At least a fraction $1-\delta$ of the pairs have the
   following property for **every** legal $\ell$. Except
   in at most $K$ dyadic bins $[2^k,2^{k+1})$, every interval
   of $\ge\alpha\Lambda$ consecutive integers $d\le P$
   inside the bin has at most a fraction $\eta$ with
   $B(G,\ell,d)\ge J-c$. The exceptional bins can depend
   on the pair and the prime.
3. With **no** multiplier beyond $d=H(y)/H$, at all but
   $K$ of those primorial levels and on at least a fraction
   $1-\delta$ of the pairs there, the legal $\ell$ with
   $B(G,\ell,d)\ge J-c$ occupy at most a fraction $\eta$
   of the **unit classes modulo $\Lambda$**. This holds also
   with $V_y$. There is the same conclusion for $d=2^k$
   in the range of part 1.

Part 2 includes a choice $d=O_{\delta,\eta,\alpha}(\Lambda)$
for each such pair and prime, since one may start at the
first bin of width at least $\alpha\Lambda$ and take $K+1$
consecutive bins. Part 1 gives a common choice
$d=O_\delta(\Lambda)$ with no prime exceptions. Section 4
shows why the multiplier size cannot be reduced to
$o(\Lambda)$ by an argument valid for free scalars.

## 2. Necessary congruences under failure

Call a distribution on trials at each scale admissible
here if its pair marginal is bounded by $1/\delta$ times
the retained-pair law, and $d$ is a positive integer with
$dH=H(y)$ or $dH=\Lambda H(y)$ at one of the nearby levels,
or else is $P$-smooth and at most $\exp(\sqrt m)$. Require
also that every dyadic bin of $d$ has probability $o(1)$
uniformly. The row is uniform conditionally on the trial.

Suppose along such a sequence that the mean score is
at least $J-o(1)$. There is an integer $D_0$ depending
only on $\delta$ and for each scale a rational $a/q$ in
lowest terms such that
$$
     q\mid D_0\Lambda,\qquad q\to\infty,\qquad
          0<\|d\ell a/q\|\le o(1)
                       \quad\text{with probability }1-o(1).     \tag{1}
$$
Here $\|\cdot\|$ is distance to the nearest integer and
the upper bound tends to zero independently of the trial.

Indeed the projection of Nearby cutoffs §3 applies also
to these distributions. Use as common raw cutoff
$y_*=P+m/\ln m$ and for the finitely many replicated
trials multiply its stride by the distinct step primes
and by any needed small-prime powers. Translation errors
and sizes are unchanged. The number of possible $h$
is $X^{o(1)}$. Thus any concentration on an interval of
length $20\ln m$ for $G$ or $G\pm h$ contradicts Fixed
linear (2) just as in Nearby cutoffs §7. Concentration of
$h$ itself would force $d$ into boundedly many bins since
$\ell$ ranges over a factor two. Differences involving
$(2r-i)h$ use the uniform row.

The first assertion of Nearby cutoffs (2) follows by the
same comparison of nearest rational approximants. Indeed
the intermediate resonances force $d\ell$ into a fixed
multiplicative range and thus have vanishing mass. Apply
the angular estimate and the nonnegative loss (3) there.
Near equality forces both the mean $D$ in that argument
and this loss to tend to zero. But $D+|U-V|^2$ has a
strictly positive lower bound by the final compactness
argument there. Hence the average Fourier mass of $U-V$
is bounded below, and there must be some cyclic frequency
$\theta$ with both
$$
       t_\theta=o(1),\qquad V_\theta=o(1)
$$
in that notation. Indeed the sum of
$(t_\theta+V_\theta)|\widehat U-\widehat V|^2$
is bounded by a constant times (3).

Thus $\|G\theta\|,\|h\theta\|$ tend to zero in probability.
The fixed signed walks as in Nearby cutoffs §4 give
$\theta=A/(D_0 Q)+o(Y/X)$ for an integer $A$ and
$Y=(\ln\ln X)^{a_0}$ as there. Put $a/q=H A/(D_0Q)$ in
lowest terms, so $q\mid D_0\Lambda$ and
$N|h\theta-d\ell a/q|=o(1)$ uniformly. If $d\ell a/q$
is integral, the row multiplier is $1+o(1)$. In every
other case it is $o(1)$ in probability. Indeed outside
exceptions we have $\|h\theta\|=o(1)$ and in the
nonintegral case $N\|2h\theta\|\gg N/q\to\infty$, so use
geometric summation. Since $V_\theta=o(1)$ the factor
$\cos^2(\pi G\theta)\cos^2(\pi h\theta)$ can be replaced
by one in mean. Hence $t_\theta=o(1)$ forces the integral
case to have probability $o(1)$. This proves (1).

## 3. Removing exceptional primes

If any claim fails take violating scales with $c\to0$,
$K\to\infty$. In part 1 sample a violating level uniformly,
then a violating pair uniformly among its at least $\delta$
fraction, then one violating legal prime. This is admissible
since the levels have at most a bounded count in each
dyadic bin. But $\Lambda\mid d$, so the residual denominator
after multiplication by $d$ divides $D_0$, contradicting (1).

In part 2 sample a violating pair uniformly among its at least
$\delta$ fraction and fix the witnessing legal prime for that
pair. Sample a violating bin uniformly, and in one witnessing
interval of length $L\ge\alpha\Lambda$ sample uniformly among
the violating integers. This law is again admissible. Since
$\ell$ is coprime to $q$, each block of $q$ consecutive integers
gives at most $2\epsilon q$ values with
$0<\|d\ell a/q\|\le\epsilon$. Thus the conditional probability
is at most
$$
                 2\epsilon(1+D_0/\alpha)/\eta .
$$
This also contradicts (1). The proof works also for any
progression $d=sn$, $1\le n\le P$ in a bin with $n$ running
over an interval of length at least $\alpha\Lambda$, where
$s$ is $P$-smooth and $d\le\exp(\sqrt m)$. Reduce $sa/q$
before using the same count.

For part 3 sample the levels and pairs as in part 1. At
each, take a violating prime from each of the occupied
residue classes and sample uniformly among those primes.
Write $q'=q/(q,d)$. For $q'\to\infty$ the fraction of unit
classes modulo $q'$ mapped by the reduced numerator into
turn distance at most $\epsilon$ is at most
$$
       2\epsilon+O(2^{\omega(q')}/\varphi(q'))
                           =2\epsilon+o(1)
$$
by inclusion-exclusion. The same fraction applies to the
unit classes modulo $D_0\Lambda$, as reduction is onto
with fibers of constant size. The chosen primes are units
there and are in distinct classes. They occupy at least
an $\eta/D_0$ fraction of these classes. This contradicts
(1) on taking $\epsilon$ sufficiently small. For bounded
$q'$ the strict lower bound on distance in (1) already
excludes the event for small enough $\epsilon$, which
completes the proof.

## 4. A sharp size threshold with one free scalar

For any positive integer bound $L(X)=o(\Lambda)$, one
irrational scalar in the model of [Canonical wave §1](paired-intact-canonical-wave.md)
can give both signed full-scan means
$$
                         J+o(1)
$$
on unbounded scales simultaneously at **every**
$1\le d\le L(X)$ for one legal prime common to a fraction
$1-o(1)$ of all pairs. All true omissions are retained.

Indeed choose one prime legal for this many pairs by
averaging, since each pair excludes at most $O(m^2)$
primes. Fix it and take $1\le u\le\Lambda$ with
$$
             u(H/g)\ell\equiv 1\pmod\Lambda
$$
since $(H/g,Q/g)=1$. Give the sites $s\in[2X,4X]$ the color
$$
            c(s)=\mathbf1_{\{\,\{su/Q\}<1/2\,\}} .
$$
The period divides $Q$. The one-step color change density
is $O(1/g)=o(1)$, since $u/Q\le1/g$ and the phase grid
has order $Q/(Q,u)\ge g$. Its two colors are balanced up to
$o(1)$. The gap shift preserves color and the step $dH\ell$
shifts phase by $d/\Lambda=o(1)$ modulo one. The remote
shift $2rdH\ell$ samples a coset of a grid of order
$\Lambda/(\Lambda,2d)\to\infty$ as the row runs, uniformly
to error $O(\Lambda/N)$ in the period frequencies.
Thus the fraction of remote color one for each initial
site is $1/2+o(1)$.

Take disjoint intervals $[2X,4X]$ along a sparse sequence,
use this coloring and prescribe the negative omitted turn
times $c(s)$ at each site as in Canonical wave §4. Its
geometric correction gives a single doubling scalar. The
mean error tends to zero by the entering estimate and
vanishing color change density. On each start residue
modulo $Q$ use the raw product law of Nearby cutoffs §3,
splitting further modulo $QH$ if needed. The two reference
and remote factors give $\rho^{c(t)+1-c(t+2rh)}$ up to
$o(1)$ in the full mean, by the same calculation as Nearby
cutoffs §8. The two balance statements therefore give $J+o(1)$.
Rationality of the free scalar would give $\rho+o(1)$ by
the true omissions, so it is irrational.

## 5. Equality pins down the whole joint law at signed means

At ordinary frequency one, with the original $V_P$, write
$$
 A_i(t,r)=D_L(t+2rh)-D_m(t+ih),\qquad
 Y_i(t,r)=D_\infty(t+2rh)-D_\infty(t+ih),\qquad
 U_i=A_i-Y_i
$$
as in [Fixed linear §1](paired-intact-fixed-linear.md),
with the step $dH\ell$. Under the admissible trials of §2
choose the reference $i$ per trial. If
$$
                      \mathbb E\cos(2\pi A_i)\ge J-o(1),       \tag{2}
$$
then the limit law of $(e(Y_i),e(U_i))$ is exactly
$$
               (R^{-b} S^{-c},S),\qquad
 R,S\ \text{independent of law }\rho\delta_1+(1-\rho)d\theta,
 \quad b,c\ \text{independent fair bits independent of }R,S.   \tag{3}
$$
In particular $e(Y_i)$ has limit law $J\delta_1+(1-J)d\theta$.
Here $d\theta$ denotes unit Haar measure.

In the projection of Nearby cutoffs §3 include any fixed
number of joint character tests of the two coordinates.
This requires only finitely many products of the same raw
variables. As in that proof translate the tests by each of
a fixed number of ordinary advances and average, then take
a slow diagonal. Denote the two fourth-power fields there
by $U,V$, distinct from $U_i$. The equality argument in
§2 forces the mean $D$ to zero. The mean of $\gamma^2$
also tends to zero. Indeed the first quadratic bound in
Nearby cutoffs §5 becomes $\gamma+L'\gamma^2+O(D)$,
where $L'<.04197$ is the local coefficient there. The
averaged angular estimate with $.044$ in place of $L'$
forces the claim by the strict gap between these coefficients.

For the complementary pair of unit variables under each
projected law and doubling power, this means one of the
two variables is close to one in mean distance, averaged
over the laws. At $D=0$ the Bessel argument of Nearby
cutoffs §5 says the means form one of $(\pm1,0)$ or
$(0,\pm1)$, and $\gamma=0$ forces the positive sign.
Use compactness. Color a site zero if the first variable
is closer to one in mean distance, and one otherwise.
Thus with vanishing mean error $U=\rho^{\mathrm{color}}$
and $V=\rho^{1-\mathrm{color}}$. At color zero the
normalized complete unit is one up to this error, and at
color one it is the conjugate of the raw omission unit.

Each four-site group has identical colors outside a set of
vanishing probability by the two step variances in Nearby
cutoffs (3), since $1-\rho>0$. Call the common reference
and remote colors $b,c$. The product $Z$ of the atom
rotations with the original conjugations must tend to one in probability.
In fact the signed score now differs by $o(1)$ from
$\mathbb E\Re(Z)\rho^{b+1-c}$, and the corresponding
mean without $\Re(Z)$ is at most $J+o(1)$ by the angular
argument. The weight is at least $\rho^2$.

The zero Fourier mode in Nearby cutoffs (3) has $t_0=1$,
so the spatial means of $U-V$ tend to zero in mean
square over the laws. This gives fair marginals for both
colors. Since $\mathbb E\rho^{b+1-c}\to J$, the joint
mass at $b=c=1$ must tend to $1/4$ as well, by expanding
in the two bits. Conditional on the projected fields and
draws, the four-fold omission products at the reference
and remote sites are independent, each with the law stated
for $R,S$. Use the signs of $Y_i$ for both products. The
normalized complete factors then give (3), since the
reference omission at $m$ is negligible and the surviving
raw omissions in $U_i$ are the remote ones. This proves
the claim by the included character tests.

For the modulus or twisted score at the first harmonic,
near equality still gives the same colors and laws before
the atom rotation, but we drop the assertion $Z\to1$.
In particular for the same chosen reference
$$
             \left|\mathbb E e(kY_i)\right|\le J+o(1)
                                      \quad(0\ne k\in\mathbb Z
                                             \text{ fixed}). \tag{4}
$$
Indeed the absolute projected contribution given the
colors is at most $\rho^{b+c}+o(1)$ in mean, averaging
to $J+o(1)$. Here near equality means the chosen reference
has mean modulus score at least $J-o(1)$.

More generally put $m_0=1$ and $m_j=\rho$ for nonzero
integer $j$. For each fixed $k\ne0$, there are two complex
numbers $b_0,b_1$, allowed to vary with scale but independent
of $n$, such that for every fixed integer $n$
$$
 \mathbb E e(kY_i+nU_i)=b_0m_n+b_1 m_{n-k}+o(1),
               \qquad |b_0|,|b_1|\le (1+\rho)/4 .             \tag{5}
$$
Indeed take $b_l=\mathbb E[Z^k \rho^b \mathbf1_{c=l}]$,
adjusting by $o(1)$ to satisfy the bounds. Use a common
slow diagonal for the character tests. In (2) both
coefficients can be taken equal to $(1+\rho)/4$.

## 6. A restriction from the actual binary labels

This converts (5) to simultaneous tests using only the
true omissions and the small-prime factors. Write
$B_*=\ln m$, $\Delta=m-L$, $1\le j\le B_*/5$ integral and
$$
 \begin{aligned}
   F(n)&=\prod_{p\mid n,\ p\le P}(1-1/p),\\
   C_j(t)&=-h\sum_{s=j+1}^{j+\Delta} 2^{-s}
                              (F(t+s+G)-F(t+s)),\\
   E_{i,j}(t,r)&= C_j(t)-2^{L-j} U_i(t-L+j,r).
 \end{aligned}
$$
Use the actual lists by their formulas also within $m$
positions of the ends of the scan. We have
$$
                   e(E_{i,j}(t,r))=e(Y_i(t,r))                \tag{6}
$$
exactly on good row-start pairs, simultaneously for
all these $j$ and both references.
At each fixed row there is an exceptional fraction
$O(m^{-.001})$ of starts. The bound holds even on every
progression within the scan of at least $X^{.6}$ terms.

In fact, multiplying the finite turn $A_i(t-L+j,r)$
by $2^{L-j}$ gives, modulo one, the exact difference
$$
               D_j(t+2rh)-D_{j+\Delta}(t+ih),
$$
by integrality of all departing labels. At a good start all
totients in these sums are divisible by
$2^{\lfloor B_*/5\rfloor+\Delta}$. Thus using [Disjoint (2)](paired-disjoint.md)
the difference is exactly $C_j(t)$ modulo one.
The complete turn doubles exactly, proving (6).

For the exceptional bound fix one totient label $n$ on
the indicated progression. Use primes $p\le X^{1/B_*^2}$
coprime to its common difference, with weight
$w_p=\min(4,v_2(p-1))$ for odd $p$, and zero at 2.
Their sum on divisors of $n$ is at most $v_2(\varphi(n))$.
The reciprocal sum of weights is at least
$(1+1/2+1/4+1/8-o(1))B_*$ by the prime number theorem
in fixed progressions. Primes dividing the common
difference cost $O(\ln B_*)$ here, by summing reciprocals
through $m^2$ and counting larger primes in the step.
For $\lambda=.02$ the mean of
$\exp(-\lambda\sum_{p\mid n} w_p)$ is bounded by
$$
           \prod_p(1-(1-e^{-\lambda w_p})/p)+O(m^{-10}).
$$
Indeed expand by Bonferroni to even order $2\lceil50B_*\rceil$.
Progression rounding costs $X^{-.6+o(1)}$ in total, and the
independent factorial remainder is $O(m^{-10})$, since
$\sum_p(1-e^{-\lambda w_p})/p\le B_*$ eventually.
Use $1-e^{-\lambda w_p}\ge .96\lambda w_p$ to bound
the product by $m^{-.036+o(1)}$. Markov at $1.65B_*$
gives probability $O(m^{-.002})$. This threshold exceeds
$\lfloor B_*/5\rfloor+\Delta$ eventually, since
$\Delta=B_*/\ln2+O(\sqrt{B_*})$. The union bound on
$O(B_*)$ labels proves the assertion.

At **every fixed start**, letting the row vary, the same
proof gives a stronger version up to a common phase.
Uniformly on row progressions of length at least $X^{.6}$,
apart from $O(m^{-.001})$ of the rows, we have
$$
  e(-2^{L-j} U_i(t-L+j,r))=\zeta_{i,j}(t)e(Y_i(t,r))
                \quad(1\le j\le 1.65 B_*)                     \tag{7}
$$
for units independent of $r$. In fact the reference
term is constant in $r$ without any divisibility condition,
and the remote term has length $j$ so the same threshold
suffices. The prime-counting argument applies with the
common difference of the integer argument, including $2h$,
which has logarithm $O(m)$.

## 7. A test of genuine omissions with no exceptional primes

For fixed integers $k\ne0,n$, put
$$
   P_{k,n,j}(t)=
      \left|\mathbb E_r e\big(nU_i(t,r)
                    -k2^{L-j}U_i(t-L+j,r)\big)\right|,
      \quad \mu_{k,n}=\tfrac12(m_n+m_{n-k}).
$$
This uses **only true omissions**. At ordinary frequency
one, under the hypotheses of §5 for the modulus or twisted
score, in probability over the trials and uniform starts,
$$
       \max_{1\le j\le 1.65\ln m}
                   P_{k,n,j}(t)\le\mu_{k,n}+o(1).              \tag{8}
$$
For the signed hypothesis (2), all the terms here converge
to $\mu_{k,n}$ uniformly in $j$ in probability. The tests
are independent of the reference because the reference
parts cancel inside the modulus.

In particular fix $\epsilon,\delta>0$. At all sufficiently
large scales, at all but boundedly many of the **unmultiplied**
primorial levels of §1 and on at least a fraction $1-\delta$
of the pairs at each such level, every legal prime satisfies
one of the following alternatives, for some fixed $c>0$.
* The modulus score is below $J-c$.
* Except on an $\epsilon$ fraction of the starts,
  $\max_j P_{1,0,j}(t)\le(1+\rho)/2+\epsilon$.

One can use any fixed finite list of $(k,n)$ in the second
alternative with their respective $\mu_{k,n}$. This follows
from (8) by choosing one violating prime per violating
pair as in part 1 of §3. The same conclusion holds for the
levels $d=2^l$ without a factor $\Lambda$. With the signed
score choose the corresponding two-sided tests. Under
rationality, (7) would instead give
$P_{1,0,j}(t)=1+O(m^{-.001})$ at **every** start. The
second alternative would therefore amount to strong
separation if it occurs with small fixed $\epsilon$.

### Proof of (8)

By (7) it suffices to use
$$
       P(t)=\left|\mathbb E_r e(nU_i(t,r)+kY_i(t,r))\right|
$$
in place of every $P_{k,n,j}$. We claim for each fixed
integer $p\ge1$ that
$$
             \mathbb E P(t)^{2p}\le \mu_{k,n}^{2p}+o(1),
$$
with equality up to $o(1)$ in the signed case. Include
this moment in the projection of §5. In the expansion
the reference factors cancel, leaving $2p$ independent
row choices for the same gap and step, with half the
remote squares conjugated. The projection works unchanged.
For differences between two remote sites in different
squares use the free choice of one row with the others
fixed, giving $o(1)$ probability of any specified interval
of width $20\ln m$. Within a square use the argument of
§2. Overlaps within one test thus occur with vanishing
probability. For the repeated-label proof of [Fresh scans §3](paired-intact-fresh.md)
the same check applies when the two choices within a
replicated trial differ. Use the row tuple as the trial
variable in that test, and use the original single row
for the main score. The partition is common, using the
union of the fixed test lists in the energy increment.
With $L_0$ independent samples per correlation block
and $b_l$ neighbor roles in block $l$, the count of
labels is $E=\prod_l L_0 b_l^{L_0-1}$. The count of
translates per role is still at most
$(\max b_l)E/L_0$, sufficient for the same sign bound.

Conditional on the fields, start, level, gap and step,
the remote color is balanced in the row variable up to
$o(1)$ in mean square. In fact, with the notation of
Nearby cutoffs (2),
$$
     \mathbb E_{G,h,i}\left|\mathbb E_r e((2r-i)h\theta)\right|^2
                        \le t_\theta+V_\theta+o(1)
$$
uniformly in $\theta$. This follows by the same three
ranges of $N\|2h\theta\|$ there. For the small range the
row mean is $1+O(\epsilon)$ or the factor
$\cos^2(\pi h\theta)$ is $o(1)$, so after multiplication
by $Q_\theta$ the squared modulus agrees with the real
part up to $O(\epsilon)+o(1)$. The other two ranges give
a vanishing error in the iterated limits. Removing
$Q_\theta$ on the left costs at most $V_\theta$.
Apply Parseval to the field $U-V$ and use the vanishing
of the loss (3) of Nearby cutoffs, then replace this
field by $(1-\rho)(1-2\,\mathrm{color})$ as in §5.

Consequently the $2p$ remote colors are asymptotically
independent fair bits. Given color $c$ and the atom
rotations, a remote factor has projected modulus
$m_{n-kc}$ up to $o(1)$ in mean by §5. Their product
gives the asserted bound. Under (2) the atom rotations
in this product cancel up to $o(1)$ since the $2p$
signed products including their common reference each
tend to one. This proves the moment claim. Let $p$
grow after taking limits to obtain (8). In the signed
case use the first two moments of $P^2$ for concentration.

## 8. Splitting the actual rows at the residual modulus

Under the signed hypothesis (2) there is a sharper
arithmetic requirement on the **actual finite lists**.
Take $D_0$ from §2 and $T=D_0\Lambda$. Write
$$
 \begin{aligned}
  F_s(t)&=\left|\mathbb E_{r\equiv s\bmod T}
                            e(D_L(t+2rh))\right|,\\
  Z_s(t)&=\left|\mathbb E_{r\equiv s\bmod T}
                            e(D_m(t+2rh))\right| .
 \end{aligned}
$$
For every continuous function $\Phi$ on $[0,1]^2$ one has
$$
 \frac1T\sum_{s\bmod T}\Phi(F_s(t),Z_s(t))
                 \ \longrightarrow\
       \frac{\Phi(1,\rho)+\Phi(\rho,1)}2                        \tag{9}
$$
in probability over trials and uniform starts. In contrast
their unrestricted moduli both tend in probability to
$(1+\rho)/2$ by the proof of (8) with $(k,n)=(1,1),(1,0)$.
We use the uniform $o(1)$ error on replacing $D_\infty$
by $D_m$ throughout.

In particular take any $\epsilon,\delta>0$. At all but
boundedly many levels $d=H(y)/H$, on at least a fraction
$1-\delta$ of the pairs there and for **every** legal prime,
either both ordinary signed means are below $J-c$ for
some fixed $c>0$, or, except on an $\epsilon$ fraction
of the starts, the two tests
$$
  \left|\frac1T\sum_{s\bmod T}F_s(t)^2-\frac{1+\rho^2}2\right|
      \le\epsilon,\qquad
  \left|\frac1T\sum_{s\bmod T}(F_s(t)-Z_s(t))^2-(1-\rho)^2\right|
      \le\epsilon
$$
hold simultaneously. The same applies to $d=2^l$ over
the range of §1. This uses the same selection of a
violating prime per pair as in §7, applying (9) to the
two continuous functions and choosing the larger reference
mean. The tests involve only finite lists at frequency one.

To prove (9), take one or two independent uniform classes
$s\bmod T$, and within each class any fixed number of
independent row samples. Every single row has the usual
uniform marginal up to total variation $O(T/N)$, and the
probability of a short overlap between squares is still
$o(1)$ since each conditional row range has size
$\asymp N/T$. Include products testing the joint even
moments of $F_s,Z_s$ for each of the one or two classes as
in §7. All these moments use balanced numbers of positive
and negative exponents separately for each factor. Thus
the common reference always cancels.

We claim the projected remote colors for all samples from
a single class coincide with probability $1-o(1)$.
For the field $U-V$ almost all the Fourier mass in mean
is on frequencies with $V_\theta=o(1)$, by Nearby
cutoffs (3). Uniformly on such frequencies the argument
of §2 gives
$$
        \theta=A/(D_0Q)+o(Y/X)
$$
for some integer $A$. Here $D_0$ is the same common
multiple from Fixed linear for any group of pairs of
proportion at least $\delta/2$. The error is uniform by
the sequential argument of §2. Consequently
$\|2h(r-r')\theta\|=o(1)$ whenever $T\mid r-r'$,
since $Q\mid H\Lambda$ and $NhY/X=o(1)$ uniformly.
By Parseval in the start, the values of $U-V$ at the
two translated starts thus agree up to vanishing mean
square error. The claim follows as this field differs
from $(1-\rho)(1-2\,\mathrm{color})$ by $o(1)$ in mean.

The remote colors from different classes are asymptotically
independent fair bits by §7 since the classes are chosen
independently. For a given common color $c$, the projected
moduli of the remote means at lengths $L$ and $\infty$
are respectively $\rho^{1-c}$ and $\rho^c$. The atom
rotations cancel up to $o(1)$ as in §7. Thus the moments
of $(F_s,Z_s)$ with one and with two sampled classes agree
in the limit with the moments of one and two independent
draws from the two-point law in (9). This proves (9) by
vanishing variance and approximation by polynomials in
the squared coordinates.

For comparison, on the same classes the true omission
has mean modulus $\rho+o(1)$ in probability over the trial,
start and class. Indeed repeat the row-pair test with
$e(U_i)$ alone, also using two independent pairs to test
the fourth moment. This uses only the product law at the
separated sites.

### Exact arithmetic within the split classes

The large conditional means in (9) cannot be exact units.
For clarity, each of these residue lists at either length,
on its own grid of size $M$ with $M\asymp N/T$, has
$M\exp(-O(\sqrt{m\ln m}))$ or more Fourier coefficients
of magnitude at least $M^{-2^m}$. This uses the actual
integer labels in [Exact support §§1–6](paired-intact-exact-support.md).
Here are the changes needed in that argument.

Take the first representative $r_0$ in the class and
replace the original argument $t+2hr$ by
$t+2hr_0+2hT b$, $0\le b<M$. Thus the fixed stride for
the gcds and CRT is now $d_0=2hT$. The first difference in
the labels is still by $h$, so the affine cancellation and
the disjointness used there continue to hold. The primes
of $d_0$ are at most $P+m/\ln m$ apart from the one step
prime. In the estimate for $A$ of Exact support §2
restrict to the half of the consecutive addresses whose
input is odd. This discards the cost of any fixed power
of two, and summing over the larger prime range still
gives $A\ll\sqrt{m/\ln m}$. The odd prime powers do not
affect that bound. The cyclotomic automorphism still
fixes the grid since $M\le N$.

In the proof of Exact support (8), the extra valuation at
two has bounded mean for any fixed power in the stride.
It is either zero or has geometric tail by counting the
progression indices. For the final prime $q>U$ in that
proof, let $D'$ be the remaining CRT modulus,
$g_*=(n_*,d_0)$ at the target input, $H'=d_0D'/g_*$,
and $R'=\lceil C\ln m\rceil$ as there. If
$v_2(H')\le\lfloor R'/6\rfloor$, the count imposing
$2^{\lfloor R'/3\rfloor}\mid q-1$ costs
$O(U2^{-R'/6}/a+1)$ for the cofactor $a$ in
$n_*=g_* a q$. Otherwise this condition forces $a$ into
one class modulo $2^{\lfloor R'/6\rfloor}$, since
$n_*/g_*$ is fixed there. The sum of $1/a$ on this class
through $O(X/U)$ is $O(1+m2^{-R'/6})=O(1)$. For each $a$
the prime $q$ runs through one unit class modulo $H'$
in an interval of length $O(UH'/a)$, with
$U/a\gg X^{.3}$ since $U\ge X^{.65}$. By Brun–Titchmarsh
the count is $O((U/a)(H'/\varphi(H'))/m)$, and
$H'/\varphi(H')\ll\ln m$ by Mertens since $H'\le X^{O(1)}$.
Thus this case also has probability $o(1)$.

This gives the same zero progression and nonzero row.
The proof of Exact support (1) for a single term now
applies, and its magnitude threshold is at least
$M^{-2^m}$. This lower bound allows extremely small
coefficients. In particular it does not exclude (9), and
the estimates above do not force strict separation of
the actual intact phase from its omission.

## 9. Simultaneously small cosines at the two neighboring references

In the alternatives of §7 the second alternative can be
strengthened. Put
$$
     C_i(t)=\Re\mathbb E_r e(A_i(t,r)),\qquad
     g_i(t)=\Re\mathbb E_r e(U_i(t,r))-C_i(t),\qquad
     \mu=(1+\rho)/2,\quad \beta=\sqrt\rho.
$$
At the same steps, either the modulus score is below $J-c$
or a fraction at least $(1-\beta)^2/9$ of the starts satisfy
$$
          C_i(t)<\epsilon,\qquad g_i(t)>\rho-\epsilon
                                         \quad(i=0,1).         \tag{10}
$$
For the score $\max_i \mathbb E_t C_i(t)$ the second
alternative may be strengthened further to
$$
      C_i(t)<-\mu+\epsilon,\qquad
      g_i(t)>\rho+\mu-\epsilon\quad(i=0,1)                     \tag{11}
$$
on a fraction bounded below in terms of $\epsilon>0$.
For $0<\epsilon<1$ one can take this fraction to be
$$
       \frac{(1-\beta)^2}{4}
         \left(\frac{\arccos(1-\epsilon/(2\mu))}{\pi}\right)^2.
$$
The constants $c,K$ may change. These estimates still
allow the rational prediction in the first alternative.

It suffices to prove the claims in probability over the
admissible trials of §2 approaching $J$, using a
violating choice as in §7. We work in the original start
coordinate, with the references at $t,t+h$ and remote
site $t+2rh$. Write
$$
                  P_i(t)=\mathbb E_r e(A_i(t,r)).
$$
Under either near-equality hypothesis, the law of
$(P_0(t),P_1(t))$ in the limit has the following description
after passing to a subsequence. Let $a$ be a fair bit.
There is a complex $M$ with $|M|\le\mu$ and two units
$Z_0,Z_1$, with arbitrary dependence between these three
variables and $a$. Under signed near equality $|M|=\mu$.
Take three independent variables $W_0,W_1,W_2$ of law
$\beta\delta_1+(1-\beta)d\theta$, independent of the above.
Then the limiting pair has law
$$
      \left(M\overline{Z_i}
                  (W_{i+1}\overline{W_i})^{a}\right)_{i=0,1}.  \tag{12}
$$

To prove (12), include mixed moments of the two complex
row means and their conjugates in §7. Use independent
rows for each factor, keeping the shared reference
sites together. Thus in addition to the remote squares
there are at most six distinct reference sites
$t+\{0,h,2h\}+\{0,G\}$. At a repeated site use a
single function with the sum of its exponents. All
separation checks for the moment projection continue
to hold. For the extra differences $2h,G\pm 2h$ use
exactly the diffuseness argument of §2. Using the
original coordinate costs only a cyclic translation by
$ih$ in the main score, since that reference was fixed
over the rows.

After projection the union of the reference squares has
a single color $a$ up to $o(1)$ probability. This follows
from §5 at the selected reference and by translating by
$h$ or $-h$, which preserves the uniform measure. Its
law is balanced as in §5. The $Z_i$ are the two products
of atom rotations with the signs of $D_\infty$, and $W_i$
are the three raw omission ratios under the gap shift.
The latter are independent, since the six individual
raw omissions are independent with atom mass $\rho^{1/4}$
conditional on the fields and rotations. The projected
reference unit is consequently $Z_i(W_{i+1}\bar W_i)^{-a}$
up to vanishing mean error. For each remote square the
corresponding projected expectation of the actual unit
is $Z_r^* \rho^{1-c_r}$ up to vanishing mean error, where
$Z_r^*$ is its product of atom rotations and $c_r$ its
color. The remote rows are independent draws and the
common mean is therefore
$$
                       M=\mathbb E_r Z_r^*\rho^{1-c_r}.
$$
The row balance of §7 gives $|M|\le\mu+o(1)$ in probability.
For signed equality $Z_r^*$ agrees with the chosen
$Z_i$ up to vanishing mean error by §5, giving equality
in the limit. Take a common slow diagonal for the moments
and use compactness to obtain (12).

On $a=1$ with both outer variables $W_0,W_2$ drawn from
their Haar parts, the phases in (12) are independent Haar
rotations of $M$ even conditional on $M,Z_0,Z_1,W_1$.
This event has probability $(1-\beta)^2/2$. Hence the
limiting probability that both real parts are nonpositive
is at least $(1-\beta)^2/8$. In the signed case the
probability both are below $-\mu+\epsilon/2$ is at
least twice the displayed fraction by the same event and
the Haar arc length. The omitted means tend to $\rho$ in probability
by the product law as in §8, or by the same row-pair
test without conditioning on the residual classes.
Use the strict slack in (10) and (11) and convergence in
law. If the claimed fractions failed on a positive
proportion of trials, restrict to that proportion.
The pair domination only changes by a constant, the
bins remain diffuse and the mean score still tends to
$J$ since the complementary subfamily also has upper
bound $J+o(1)$ whenever it has positive limiting mass.
This proves both assertions.

### The ordinary modulus gives the signed conclusion

In fact (11) also holds as the second alternative for
the **untwisted modulus score**. In all the saturation
statements of §§5–9, approaching $J$ at that score forces
(2) for the chosen reference. Indeed before the ordinary
advance average take a scalar phase $\lambda_\tau$ of
modulus one at each trial and row so that the real part
of the rotated mean over starts equals its modulus.
Use this same phase at every ordinary advance. Translation
of the uniform cyclic start leaves the mean unchanged
up to vanishing errors. The proof of §5 now gives
$\lambda_\tau Z_j=1+o(1)$ in mean distance, with $j$
the ordinary advance index and $Z_j$ the signed product
of atom rotations. These draws are shared across powers,
so $Z_{j+1}=Z_j^2$ exactly. Consequently
$$
     |1-\lambda_\tau|
       \le |1-\lambda_\tau Z_{j+1}|+2|1-\lambda_\tau Z_j|.
$$
Average up to the penultimate advance. Thus
$\mathbb E |1-\lambda_\tau|=o(1)$ and removing the
scalar phases costs $o(1)$. This proves the assertion
for ordinary modulus. The start-dependent twists retain
the bound (10).
