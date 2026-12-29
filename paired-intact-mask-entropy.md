# How many global deletions can retain a large harmonic?

We give the sharp entropy bound over all unimodular targets,
and a distinct sharp bound for the true omission. The former
also bounds the **actual** finite harmonic at frequency one.
With no discrepancy between the intact and omitted phases
the second, stronger bound must hold. A corresponding lower
bound on the number of exceptions for the actual list is open.

The constants differ because the first problem permits the
target to depend on the directions of individual jumps.
For a single uniform circle jump the optimal average over
keeping and deleting is $2/\pi$, whereas an observer of the
omission alone obtains $1/2$.

## 1. Two entropy thresholds

Use [Small Divisor Masks §9](paired-intact-small-divisor-masks.md)
with $K=\lceil3\sqrt B\rceil$ in its late report $\mathcal R$
and any of the allowed residue moduli. Throughout, $t$ has
the ordinary uniform law on the starting scan, $r$ is uniform
on all $N$ original rows, and we keep both odd-pair positions.
All limits are uniform over legal steps and gaps.

Set $a=4e^{-\gamma_E}/\ln2$, with Euler's constant $\gamma_E$.
Use $B=\ln m$ and a width $f$ with $\sqrt B=o(f)$,
$f=o(B)$. Write $D=m e^f$. Take the set $\mathcal D$ of all
$d\le D$ with some prime factor above $P=m/10$, excluding
prime powers. For each subset $A\subseteq\mathcal D$ let
$Z_A$ denote the signed turn from these divisors in the
four **remote** columns, at all occurrences through $L$.

Fix $0<\delta<1$. For a common target $|F(t,r)|\le1$ define
$$
 \begin{aligned}
    b_F(A)&=\mathbb E\left|
       \mathbb E[F e(-Z_A)\mid t,\mathcal R]\right|,\\
    p_F&=\Pr_{A\subseteq\mathcal D}(b_F(A)>\delta),\qquad
    p_{\max}=\sup_{|F|\le1}p_F .
 \end{aligned}
$$
All subsets have equal probability. Thus $-\ln p_F$ is the
entropy loss in nats of restricting the uniform mask to the
exceptional family. The target $F=e(A_i)$ measures the actual
harmonics after deletion with the reference unchanged.
Deleting the same divisors from the reference leaves $b_F$
unchanged since that rotation depends only on the start.

**Theorem.** For $p=p_{\max}$ or $p=p_{e(U_i)}$ one has
$$
  \boxed{\displaystyle
   -\ln p=D\exp\left(-(c+o(1))B/f\right),\qquad
    c=\begin{cases}
       \ln(1/\delta)/(a(1-2/\pi))& (p_{\max}),\\
       2\ln(1/\delta)/a           & (p_{e(U_i)}).
    \end{cases}}                                                   \tag{1}
$$
Both constants are sharp. The first upper bound on the
exceptional probability holds in particular for $e(A_i)$.
If $\mathbb E_{t,r}|e(A_i)-e(U_i)|=o(1)$, the **second**
asymptotic holds for $e(A_i)$, by comparison at thresholds
$\delta\pm o(1)$. This is required under rationality at every
sufficiently large scale.

## 2. Where the mass lies

For fixed $h_0>0$ put
$$
     D_0=D\exp(-h_0 B/f),\qquad
     E=\mathcal D\cap(D_0,D],\qquad
     R(S)=\sum_{d\in S}1/d.
$$
We have $R(E)=h_0+o(1)$. Indeed $D<P^2$, so we are counting
$d=sp$ for $p>P$ and $s\ge2$. As $f^2/B\to\infty$, the
reciprocal prime sum in $(P,D_0]$ is $(1+o(1))f/B$ by
Mertens' estimate. For each such prime the reciprocal sum
over $s$ is $\ln(D/D_0)+O(1)$ by harmonic summation.
The primes above $D_0$ cost $O((1+\ln(D/D_0))^2/B)=o(1)$.

For the omission, uniformly in $A$,
$$
            b_{e(U_i)}(A)=\exp(-a R(A))+o(1)                   \tag{2}
$$
by [Small Divisor Masks §9](paired-intact-small-divisor-masks.md),
since the report predicts $e(U_i)$ to vanishing mean error.
For a uniform mask, $R(A\cap E)$ has mean $h_0/2+o(1)$.
Its fixed positive deviations in either direction have
probability $\le 2\exp(-\Omega(D_0))$ by Hoeffding's
inequality, since $\sum_{d\in E}d^{-2}\le R(E)/D_0$.

If $h_0>2\ln(1/\delta)/a$ this gives
$p_{e(U_i)}\le \exp(-\Omega(D_0))$. If $h_0$ is smaller,
take only masks contained in $E$, at cost at most
$D_0\ln 2$ nats. Almost all such masks work by (2).
Letting $h_0$ approach the threshold from both sides proves
the second line of (1), since $B/f\to\infty$.

## 3. Mixtures of the actual changes

Let $\mathcal H$ be any nonempty family of masks, with
the uniform law, and let $g_A=g_A(t,\mathcal R)$ be any
complex functions of modulus at most one. Consider
$$
               M=\mathbb E_{A\in\mathcal H} g_A e(-Z_A).
$$
Take independent variables $X_d$ on the circle for
$d\in\mathcal D$, of law
$$
     e^{-a/d}\delta_0+(1-e^{-a/d})\,\mathrm{Haar}.
$$
Keep $(t,\mathcal R)$ with its true distribution, independent
of these variables. Uniformly in the family and functions,
$$
 \mathbb E|M|=
 \mathbb E\left|\mathbb E_{A\in\mathcal H}
                 g_A e\left(-\sum_{d\in A} X_d\right)\right|+o(1).
                                                                    \tag{3}
$$
In fact compare any fixed moment $|M|^{2j}$ by expanding
over $2j$ masks. For each tuple the product of all weights
and conjugated weights is a bounded test of the report.
The conditional estimate (9) extended in Small Divisor Masks
§9 gives the model answer with uniform $o(1)$ error.
Indeed every $d$ having nonzero net coefficient contributes
$e^{-a/d}$ in the model and the others contribute one.
Averaging costs no factor for the number of masks. Approximate
the square root uniformly by polynomials on $[0,1]$ to get (3).
This step uses no law for the intact target $F$.

## 4. Testing a random collection of indices

Suppose
$$
        H=|\mathcal D|\ln2-\ln|\mathcal H|=o(D_0).
$$
We claim, uniformly for any such sequence,
$$
          \mathbb E|M|\le \exp(-a h_0(1-2/\pi))+o(1).           \tag{4}
$$
Use (3). Fix the report and all $X_d$ outside $E$. Absorb
the fixed phases into $g_A$ so we have just a function
$g(A)$ with $|g|\le1$. Inside $E$, the model can be sampled
as follows. Draw $k$ from a Poisson law of mean $aR(E)$,
then $k$ independent indices $d_j$ with probabilities
$1/(d R(E))$. Give each an independent uniform turn $x_j$
and add turns at repeated indices. This gives the required
law by Poisson splitting.

For a mask $A$ uniform on $\mathcal H$, write $I_d=\mathbf1_{d\in A}$.
Generate a pair $Y=(Y_1,Y_2)$ of signs, conditionally
independent given $A$, with means $\Re g(A),\Im g(A)$.
In a fixed order of the coordinates set
$$
     h_d=\ln2-\operatorname{Ent}(I_d\mid Y,(I_l)_{l<d}).
$$
By the chain rule $\sum h_d\le H+\ln4$. For a fixed set $S$
of selected indices the relative entropy of the joint law of
$(Y,(I_d)_{d\in S})$ against the product of the marginal law
of $Y$ and independent fair bits is at most $\sum_{d\in S}h_d$,
since dropping conditioning increases entropy. For the set of
indices drawn above, independently of $A,Y$, this bound has
mean at most
$$
                   \frac{k(H+\ln4)}{D_0 R(E)}=o(1)
$$
at each fixed $k$. Also the collision probability is $o(1)$.

By Pinsker's inequality, for fixed $k$ we may thus replace
the sampled indicators by independent fair bits independent
of $Y$ in
$$
 \mathbb E_{d_j,x_j}
 \left|\mathbb E_{A,Y}(Y_1+\mathrm iY_2)
              e\left(-\sum_{j=1}^k I_{d_j}x_j\right)\right|
$$
at cost $o(1)$. The result is
$$
        |\mathbb E_A g(A)|\left(\int_0^1
                   |(1+e(x))/2|\,dx\right)^k\le(2/\pi)^k.
$$
The Poisson means are bounded. Truncating $k$ and then
letting the truncation grow proves (4).

## 5. The upper bound and the extremizer

For the family with $b_F(A)>\delta$, take $g_A$ to rotate
$\mathbb E[F e(-Z_A)\mid t,\mathcal R]$ onto the nonnegative
real axis. Then
$$
       \delta<\mathbb E_{A\in\mathcal H} b_F(A)
                  =\mathbb E F M\le\mathbb E|M|
$$
when the family is nonempty. For $h_0>\ln(1/\delta)/(a(1-2/\pi))$
this rules out $H=o(D_0)$ along any sequence. Thus uniformly
$-\ln p_{\max}\gg D_0$ by subsequences.

Conversely take $h_0$ below the threshold and use all masks
contained in $E$ with $g_A=1$. In (3) the inner average
in the model now factors exactly over $d\in E$. Therefore
$$
   \mathbb E |M|=
       \prod_{d\in E}
          (e^{-a/d}+(1-e^{-a/d})2/\pi)+o(1)
        =\exp(-a h_0(1-2/\pi))+o(1)>\delta
$$
with fixed slack since $\sum_{d\in E}d^{-2}=o(1)$.
Choose the actual target $F=\overline M/|M|$, with value
one at zero. The mean of $b_F(A)$ over this family is
at least $\mathbb E F M=\mathbb E|M|$. Hence a fixed
positive fraction of the family works, proving
$-\ln p_{\max}\le D_0\ln2+O(1)$. This gives (1).
The extremizer uses the deletion phases themselves and
need not be the intact proper-divisor harmonic.

## 6. A strict improvement for the actual finite harmonic

At the intact target $F_i=e(A_i)$ the first constant in
(1) can be reduced. For $\lambda>0$ put
$$
 \begin{aligned}
     p&=1/\pi,\qquad q=3(1-\sqrt3/2)/\pi,\\
     P_\lambda&=e^{-(1-p-q)\lambda},\qquad Q_\lambda=e^{-(1-p+q)\lambda},\\
     B_2(\lambda)
       &=e^{-(1-2/\pi)\lambda}-P_\lambda+\tfrac12\sqrt{3P_\lambda^2+Q_\lambda^2}.
 \end{aligned}
$$
Let $\mathcal H$ be any family of entropy loss
$o(D\exp(-h_0 B/f))$ as in §4. Keep the same residue
modulus through the scan. We claim
$$
   \boxed{\displaystyle
    \mathbb E_{A\in\mathcal H} b_{F_i}(A)
          \le B_2(a h_0)+o(1) \qquad(i=0,1).}                   \tag{5}
$$
In particular take any $h_0$ with $B_2(a h_0)<\delta$.
Then $-\ln p_{F_i}\gg D\exp(-h_0 B/f)$, including the case
of an empty exceptional family with infinite entropy loss.
By continuity and $q>0$ we can take $h_0$ strictly below
$\ln(1/\delta)/(a(1-2/\pi))$.
The estimate is still consistent with the omission line
in (1). It uses the original measured phases at exact
frequency one and the relation between consecutive starts.

### Two measurements of the same direction

At $t,t+1$ use the two aligning multipliers $g_{A,0},g_{A,1}$
from §5. Their joint report is contained in the report
at $t$ with $K$ increased by one. Write the actual units as
$F_i(t,r)$. We have
$$
  F_i(t+1,r)=F_i(t,r)^2\,\zeta_i(t,r)+o(1),
  \qquad
  e(-Z_A(t+1,r))=e(-2Z_A(t,r))+o(1)
$$
uniformly, with $\zeta_i$ a unit read from the enlarged
report. In fact the exiting terms are integral, the entering
remote terms in slot $L+1$ with weight $2^{-L}$ are given to
$o(1)$ by the prime hits as in
[Small Divisor Law §1](paired-intact-small-divisor-law.md),
and the reference is deterministic. The entering deletion
costs only $O(2^{-L}D^2)$.

Absorb $\zeta_i$ into $g_{A,1}$ and put
$$
  M_l=\mathbb E_{A\in\mathcal H}g_{A,l}\, e(-2^l Z_A(t,r))
       \qquad(l=0,1),\qquad
  T(x,y)=\max_{|z|=1}\tfrac13\Re(2zx+z^2 y).
$$
Shifting the scan by one costs $o(1)$ at the endpoints.
Averaging the aligned tests with weights $2/3,1/3$ gives
$$
      \mathbb E_{A\in\mathcal H} b_{F_i}(A)
                     \le \mathbb E T(M_0,M_1)+o(1).             \tag{6}
$$

The transfer of §3 applies to $T$, by uniform approximation
on two unit disks by polynomials in the two variables and
their conjugates. Conditional on the report and model
directions outside $E$, apply §4 with four signs for the two
complex weights. The same entropy proof adds at most $\ln16$
to $H$. Thus for fixed $k$ we need only bound
$$
  \mathbb E_{x_1,\ldots,x_k} T(c_0 W_0,c_1 W_1),\qquad
  W_l=\prod_{j=1}^k (1+e(-2^l x_j))/2,
$$
where $|c_0|,|c_1|\le1$ are the means of the respective
modified weights over the family, independent of the
sampled turns. This replacement costs $o(1)$ by the
Lipschitz bound for $T$. The Poisson average of these
expectations is convex in the two complex coefficients, so
we can maximize it over $|c_0|=|c_1|=1$ with a common pair
for every $k$.

### The sign conflict

For $\alpha,\beta$ the unit directions of $x,y$, let
$\theta=|\arg(\beta\bar\alpha^2)|\in[0,\pi]$ in radians. Then
$$
    T(x,y)\le\frac{2|x|+|y|}3
      -\min(|x|,|y|)(1-\cos(\theta/3)).
$$
Indeed keep just the common magnitude when estimating the
loss from the triangle inequality. After rotation and if
necessary conjugation we maximize
$(2\cos u+\cos(2u+\theta))/3$. Stationary points have
$3u+\theta=0\bmod 2\pi$, giving at most $\cos(\theta/3)$,
or $u+\theta=\pi\bmod 2\pi$, giving at most $1/3$.
Zero entries need no angle convention since their loss
bound is zero.

For $x=c_0 W_0,y=c_1 W_1$, almost surely
$$
  \beta\bar\alpha^2=c_1\bar c_0^2
         \prod_j\operatorname{sgn}\cos(2\pi x_j),
   \qquad
   \min(|x|,|y|)\ge\prod_j\min(|\cos(\pi x_j)|,|\cos(2\pi x_j)|).
$$
The single-factor integral of this minimum over the
positive sign is $p$, and over the negative sign it is $q$.
In fact by reflection these are respectively
$$
 \frac2\pi\int_0^{\pi/4}\cos(2u)\,du,\qquad
 \frac2\pi\left(\int_{\pi/4}^{\pi/3}-\cos(2u)\,du+
                        \int_{\pi/3}^{\pi/2}\cos u\,du\right).
$$
At fixed $k$ the integrals of the product of the minima
on the two sign classes are $((p+q)^k\pm(p-q)^k)/2$.
The directions $c_0,c_1$ are independent of $k$ as well
as of the sampled turns, since we conditioned only on
the report and the model outside $E$. Thus we may first
average over Poisson $k$ of mean $\lambda=aR(E)$.
The resulting integrals are $P_\pm=(P_\lambda\pm Q_\lambda)/2$.
The replacement errors above still tend to zero by truncating
$k$ at any fixed bound and then letting it grow.

If the angle for the positive sign is $\theta$, for the
negative sign it is $\pi-\theta$. By projection at angle
$\theta/3$, the expected loss is therefore at least
$$
  P_++P_- - |P_++e^{\mathrm i\pi/3}P_-|
       =P_\lambda-\tfrac12\sqrt{3P_\lambda^2+Q_\lambda^2}.
$$
The triangle estimate itself has expectation
$\mathbb E (2/\pi)^k=e^{-(1-2/\pi)\lambda}$.
Since $\lambda=a h_0+o(1)$, this gives (5) by (6).
