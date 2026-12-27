# The intact lists at dyadic offsets and odd integer frequencies

Keep every term of the [disjoint trial](paired-disjoint.md),
the original two lengths, signs, odd pairing, and all $N$ rows.
At real frequencies $1\pm2^{-k}$ with $k$ close to $2\ln m$
we obtain a strict separation on average, taking the absolute
value at each individual start. The bound also allows the observer
to rotate the mean using prime records. It uses consecutive starts
and a range of exponents, without a selection on the first slots.

At the **integer** frequencies $2^j\pm1$ with $j\asymp\ln m$
the corresponding conditional bias tends to zero for almost all
start and exponent pairs. This holds on every growing interval
of starts. The omitted bias also tends to zero there. Neither
result proves a strict separation at the ordinary first harmonic.

## 1. The two estimates

Use $m=\lfloor\log_2 X\rfloor+1$, $B=\ln m$, $P=m/10$,
$\Pi=\prod_{p\le P}p$ and the legal gap $G$ and step $h=2p_*\Pi$
of the disjoint trial. Here $p_*\in[m^3,2m^3]$ is prime and
divides none of $G+e$, $|e|\le 3m$. The physical starts $t$
form the consecutive scan of length $.078X+O(1)$. Put
$$
 N=\lfloor X^{.8}\rfloor,\quad N\le r<2N,\qquad
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor ,
 \qquad e(x)=\exp(2\pi i x).
$$
For $\Delta_a f(x)=f(x+a)-f(x)$, $D=\Delta_h\Delta_G$, use
$$
 \begin{aligned}
 V(y)&=\sum_{\substack{1<d<y,\ d\mid y\\(y/d,\Pi)=1}}\varphi(d),
 &Y_k(x)&=\sum_{l=1}^k2^{-l}V(x+l),\\
 A_i(t)&=DY_L(t+2rh)-DY_m(t+ih),
 &F_i(t)&=DY_\infty(t+2rh)-DY_\infty(t+ih),\\
 U_i(t)&=A_i(t)-F_i(t),& i&=0,1 .
 \end{aligned}
$$
All these sums are real before taking a phase. At any fixed
$t$ use the uniform measure on $r$ and write
$$
            \mathcal C_t(W)=
            \mathbb E_r|\mathbb E_r[W\mid\mathcal R_t]|
$$
for the relevant record below. Both assertions also hold without
records by the triangle inequality. All limits are uniform in
the legal gap and step.

**Real frequencies.** Fix $0<p<1$ and write $z_p$ for the
standard normal quantile of order $p$. Take an interval
$\mathcal J$ of $d\to\infty$ consecutive exponents satisfying
$$
             k=2B+z_p\sqrt{6B}+o(\sqrt B)
                             \qquad(k\in\mathcal J).
$$
For $t$ uniform on the consecutive scan, or on any subinterval
of length $\asymp X$, put
$$
 q=1-(1-p)^4,\qquad \eta=4p(1-p)^3/q,\qquad
 C_*=\frac{15\pi}{64}-\frac1{10}\left(\frac{147\pi}{1024}
                                               -\frac25\right).
$$
Then
$$
 \mathbb E_{t,k\in\mathcal J}
  \max_{\substack{\pm,\ i=0,1\\ W=A_i,F_i}}
        \mathcal C_t(e((1\pm 2^{-k})W(t)))
                 \ \le\ 1-\eta(1-C_*)+o(1).                   \tag{1}
$$
Here and below the expectation over $t,k$ is the uniform product
average. For $p=.001$ the bound is **below $.732$** eventually.
Thus a positive proportion of these prescribed exponents have
a positive proportion of starts at which the moduli for both
references and both signs are all below $.74$. The two omitted
means at both signs are
$\rho+o(1)$, $\rho=\exp(-1/(8\ln 2))=.83498887\ldots$,
uniformly in $t,k$. Indeed the
[omitted mean theorem](paired-poisson.md#1-statements) applies
at frequency one and
$2^{-k}|U_i(t)|\ll 2^{-k}X2^{-L}=o(1)$.
The finite comparisons therefore have simultaneous cosine
gains above $.094$ on the indicated pairs.

**Integer frequencies.** Fix $0<c_0<c_1<\infty$. Take any
interval $\mathcal I\subset[c_0B,c_1B]$ of consecutive integers
with $|\mathcal I|\to\infty$, and any interval of $H\to\infty$
consecutive starts in the scan. Uniformly in integers
$1\le |l|\le m^{D_1}$ for any fixed $D_1>0$,
$$
 \mathbb E_{t,j\in\mathcal I}
    \max_{\substack{\pm,\ i=0,1\\ W=A_i,U_i}}
       \mathcal C_t(e(l(2^j\pm1)W(t)))
                 \ll |\mathcal I|^{-1/4}+H^{-1/2}.              \tag{2}
$$
In particular both genuine finite readings and both omissions
approach uniform distribution modulo one after multiplication
by $2^j\pm1$, in mean conditional arc discrepancy over the same
pairs. This follows by finite trigonometric approximation,
first fixing a finite grid of arc endpoints. For example one
may take $\mathcal I=\mathcal J$ of (1). The same bound holds
if $1$ in $2^j\pm1$ is replaced by any integer common to the
exponents, by (11) below. Section 8 gives a separate upper bound
on concentration in small arcs at **every** one of the indicated
integer harmonics and at frequency one.

**Records.** At a physical start $t$ call
$t+(2r+u)h+vG+n$, $u,v\in\{0,1\}$, the four remote inputs
at offset $n$. For (1) give the following information.

* Give $r\bmod 2^{\max\mathcal J}$ and the divisibilities at
  primes $m^{10}<a\le X^{1/B^5}$ of the four remote inputs
  at each offset $1\le n\le d$.
* Give the prime hits through $m^4$ at the remote inputs
  at offsets $L+1,\ldots,L+\lceil5\log_2m\rceil$.

For (2) give $r\bmod 2^{\lceil C B\rceil}$ for any fixed $C>0$
and the latter remote hits only through
$m\exp(2\sqrt B)$. In (1) these records determine $U_i$ to
$o(1)$ uniformly by
[the tail approximation in Activation](paired-intact-activation.md#2-when-a-totient-term-can-contribute).
In (2) they do so in mean absolute error by the same approximation
using [the large-prime bound (4)](paired-poisson.md#2-reduction-to-individual-large-primes)
at $m\exp(2\sqrt B)$. In particular the latter error from omitted
primes is
$$
 \ll X2^{-L}\big(1/(m\exp(2\sqrt B)\ln m)+B/N+m^{-3}\big)=o(1).
$$
This is accuracy for the ordinary omission before amplification.

## 2. Real offsets and adjacent physical starts

We prove (1) in the stronger form
$$
      \mathbb E_{t,k\in\mathcal J}\max_\pm
          \mathcal C_t(Z_t e(\pm 2^{-k}F_0(t)))
                    \le 1-\eta(1-C_*)+o(1),                    \tag{3}
$$
where $Z_t$ is **any** function of the row with $|Z_t|\le1$
common to the exponents. It may use all hidden data. For (1)
use $Z_t=e(F_0(t))$. The references differ by deterministic
rotations. The changes to the finite readings are record rotations
up to $o(1)$ by §1. For (3) we can assume $|Z_t|=1$ by convexity,
writing each value in the unit disk as the average of two unit
values.

Fix large integers $T,n$. Divide the start interval into blocks
of $T$ starts, losing a negligible endpoint, and enlarge the
conditioning record to the union $\mathcal R$ of all records
in the block. This only increases the conditional norms. At a
block starting at $t$ use a top exponent $k\in\mathcal J$ with
$k-n+1,k+T-1\in\mathcal J$. Put
$$
         x_s=2^{-k-s}F_0(t+s)\pmod1,\qquad 0\le s<T.
$$
Average the $n$ exponents $k+s-l$, $0\le l<n$, at $t+s$.
The phases in (3) thus use $2^l x_s$. Averaging the overlapping
windows in $k$ costs $O((T+n)/d)$ compared with the desired
uniform average. The order of limits is $X\to\infty$ first,
then $n\to\infty$ and finally $T\to\infty$.

Write $\sigma_{uv}=(-1)^{u+v}$ and
$y_{s,u,v}=t+s+1+(2r+u)h+vG$. Dropping the first term of
the complete sum gives the exact identity
$$
        x_{s+1}-x_s\equiv
        c_s+2^{-k-s-1}\sum_{u,v}\sigma_{uv}\varphi(y_{s,u,v})
                                                       \pmod1   \tag{4}
$$
with $c_s$ independent of the row. Indeed
$V(y)=y\prod_{a\le P,\ a\mid y}(1-1/a)
       -\mathbf1_{(y,\Pi)=1}-\varphi(y)$, with the product over
primes. The first two terms are affine under step translations
and cancel between remote and reference, as in
[the disjoint proof](paired-disjoint.md#2-disjointness-and-exact-cancellation).

Use the scores from [Activation](paired-intact-activation.md),
$$
          S_y=\sum_{\substack{m^{10}<a\le X^{1/B^5}\\a\mid y}}
                           v_2(a-1)
$$
over primes. Call the link $s,s+1$ type $0,1,2$ according as
zero, one, or at least two of the four scores are below $k+s+1$.
They are record measurable. We need the following three properties.

* For fixed $T$ the types converge jointly to independent choices
  of probabilities $1-q,q\eta,q(1-\eta)$, uniformly over the
  start block and top exponent. This is the
  [score law of Activation](paired-intact-activation.md#2-when-a-totient-term-can-contribute)
  at the $4(T-1)$ distinct addresses. All are ordinary slots
  of the common base $t-k$.
* At type zero the increment (4) is a deterministic rotation,
  since each score is a lower bound for $v_2(\varphi(y))$.
* At type one the increment is Haar conditional on $\mathcal R$
  in the following mean sense. For any fixed nonzero integer $a$,
  the mean absolute value of
  $\mathbb E_r[\mathbf1_{\rm type\ 1}e(a(x_{s+1}-x_s))\mid
               \mathcal R]$ is $o(1)$ averaged over blocks and
  top exponents. To see this use
  [Activation (6)](paired-intact-activation.md#3-from-one-active-address-to-one-whole-slot)
  at base $t-k$ and slot $k+s+1$, specifying the unique winner by
  the record. The other totients are integral after scaling.
  The record is a fixed union of allowable extra records of that
  estimate, which uses only the number of tested labels and primes
  per record. The input pairs of base and slot here have multiplicity
  one in the full average for each fixed $s$. The density loss
  from spacing the blocks is at most a fixed factor $O(T)$,
  and starts outside the original scan after translation cost
  $O(B/X)$.

We use no joint law of two active totients.

## 3. Two consecutive powers across a type-one link

On an atom of $\mathcal R$ put
$$
 u_s=\frac1n\sum_{l=0}^{n-1}
      \max_\pm\big|\mathbb E_r[
                Z_{t+s}e(\pm 2^l x_s)\mid\mathcal R]\big|.
$$
Join starts connected by type-zero links into groups. At a group
of size $w_i$ use the largest $u_s$ there, denoted $v_i$.
For consecutive groups $i,i+1$ separated by type one and any
fixed weights $a,b\ge0$ the upper bound is
$$
             a v_i+b v_{i+1}\le J(a,b)+\text{error},             \tag{5}
$$
where the positive error tends to zero in mean over records,
blocks and exponents, in the order of limits of §2. Here $J$
is the convex, positively homogeneous function
$$
 J(a,b)=\frac12\max_{|\alpha|=|\beta|=1}
   \int_0^1\max_{|y|=1}
      \Re\{y(a+b e(x))+y^2(a\alpha+b\beta e(2x))\}\,dx .
$$
Its symmetry in $a,b$ follows by exchanging the two summands
and changing $x$ to $-x$. We give the details of the averaging,
as the hidden factors need not be independent of the increments.

Fix the two representatives, say $s,s'$, by the record. Their
difference $\theta=x_{s'}-x_s$ has the type-one conditional law
of §2 up to a record rotation. For each $l$ align the conditional
means by record rotations. Conjugating the whole projected term
when the negative sign is chosen lets us write it with positive
$2^l$ and replace the unit factor $Z$ by $\overline Z$.
Thus its coefficient at a representative is a record unit times
$Z^{\pm1}$. Group the exponents into pairs $l,l+1$ with even $l$,
discarding a possible last one at cost $O((a+b)/n)$. Write
$P_l,Q_l$ for the two coefficients of the first exponent.
For the four projections of a pair take
$$
 y=P_l e(2^l x_s),\quad
 w=(Q_l/P_l)e(2^l\theta),\quad
 \alpha=P_{l+1}/P_l^2,\qquad
 \beta=Q_{l+1}/Q_l^2 .
$$
Their weighted sum is the expression inside the real part in
$2J$ with $e(x)=w$. Maximize over $y$.

In the average over pairs, we can replace this last maximum by
its integral in $w$ on the unit circle, at vanishing mean error.
Indeed subtract the integral and uniformly approximate the
continuous difference on the three unit circles by a trigonometric
polynomial with no zero power in $w$. For a monomial with power
$h\ne0$ there, the only dependence on hidden factors besides
$e(h2^l\theta)$ is through a bounded finite set of powers of the
two $Z$ values. Split according to these powers. In each part
the hidden multiplier is common to the selected $l$ and can be
removed by Cauchy. The remaining mean square for the normalized
sum of $e(h2^l\theta)$ with record coefficients of modulus at
most one is $O(1/n)+o_{T,n;X}(1)$. The diagonal gives the first
term. Every other frequency $h(2^l-2^{l'})$ is a fixed nonzero
integer for fixed $n$, so §2 applies. This also permits zeroing
the coefficients outside the specified record event. There are
only finitely many choices of representatives and group lengths
for fixed $T$. Letting the approximation error decrease after
the two limits justifies (5), including its positive part by
selecting the violating atoms.

## 4. Bounding the two-power integral

Put $I(a,b)=\int_0^1|a+b e(x)|\,dx$. For $a+b>0$,
$$
       J(a,b)\le I(a,b)-
          \frac{(a^2+b^2)I(a,b)-a^3-b^3}{10(a+b)^2}.            \tag{6}
$$
Indeed for fixed $\alpha,\beta,x$ write $G=a+b e(x)$,
$H=a\alpha+b\beta e(2x)$ and $g=|G|,h=|H|$. The two losses
$g-\Re(yG)$ and $h-\Re(y^2H)$ sum to at least
$$
         \frac{g^2 h-\Re(H\overline G^2)}{g(g+4h)} .
$$
For positive $g,h$, apply the triangle inequality to the unit
phases of $y^2 H$ and $(yG)^2$ measured from 1, bounding the
latter chord by twice that for $yG$. Weighted Cauchy and the
identity $|1-z|^2=2(1-\Re z)$ on the circle give the displayed
estimate. We can increase the denominator to $5(a+b)^2$,
which also handles zeros. Since $h$ has period $1/2$,
$\int g^2h=(a^2+b^2)I(a,b)$, and
$\Re\int H\overline G^2\le a^3+b^3$. This proves (6).

In particular, for $R$ of density $6x(1-x)$ on $[0,1]$,
$$
                      \mathbb E J(R,1-R)\le C_* .              \tag{7}
$$
To evaluate the integrals let $(u,v,w)$ be uniform on the unit
sphere. Then $w$ is uniform on $[-1,1]$ and the azimuth is
independently uniform. With $w=2x-1$ the half-angle formula
gives $I(x,1-x)$ as the conditional mean of $\sqrt{1-v^2}$
given $w$. Weight by $\frac32(1-w^2)$ to obtain the indicated
density for $x$. Given $v$, the moments of $w$ of orders two
and four are $(1-v^2)/2$ and $3(1-v^2)^2/8$. Consequently
$$
 \begin{aligned}
 \mathbb E I(R,1-R)
   &=\frac34\int_0^1(1+v^2)\sqrt{1-v^2}\,dv=\frac{15\pi}{64},\\
 \mathbb E[(R^2+(1-R)^2)I(R,1-R)]
   &=\frac34\int_0^1(1-\tfrac38(1-v^2)^2)\sqrt{1-v^2}\,dv
          =\frac{147\pi}{1024}.
 \end{aligned}
$$
Finally $\mathbb E[R^3+(1-R)^3]=2/5$.

## 5. Combining the groups

Split the weight of group $i$ between its right and left links
in proportion to $w_{i+1}$ and $w_{i-1}$. Thus on the link from
$i$ to $i+1$ the two weights are
$$
       a=\frac{w_i w_{i+1}}{w_{i-1}+w_{i+1}},\qquad
       b=\frac{w_i w_{i+1}}{w_i+w_{i+2}}.
$$
Use (5) at type one and $a+b$ at type two. Pay all boundary
parts lacking the required neighbors at full weight. For fixed
$T$ we can now use the limiting independent type law, as the
upper bound depends only on these types.

In an infinite sequence of these types the full group lengths
are independent geometric variables of parameter $q$ on
$1,2,\ldots$. The links between groups are independently type
one with probability $\eta$, also independent of the lengths.
As $T\to\infty$ the expected bound per start tends to
$$
            q\,\mathbb E[\eta J(a,b)+(1-\eta)(a+b)]
$$
using four consecutive full lengths. Indeed the number of groups
per start tends to $q$, and averages of full link costs obey
the strong law by splitting into four residue classes. The
clipped last group and boundedly many neighbors have weight
$o(T)$ almost surely by the geometric tail. The normalized
bound is at most one, so bounded convergence applies.

Put $X_0=w_{i-1}+w_{i+1}$ and $X_1=w_i+w_{i+2}$. By exchangeability
and independence $\mathbb E[w_iw_{i+1}\mid X_0,X_1]=X_0X_1/4$,
so $\mathbb E J(a,b)=\mathbb E J(X_0,X_1)/4$ by homogeneity
and symmetry. Similarly $\mathbb E(a+b)=1/q$. Given
$S=X_0+X_1$, the distribution of $X_0=z$ is proportional to
$(z-1)(S-z-1)$ for $2\le z\le S-2$. Equivalently draw $R$
as in (7) and then $K$ binomial with $S-4$ trials and success
probability $R$. Set $X_0=K+2$. The beta integrals give the
stated distribution and $\mathbb E[R\mid K,S]=(K+2)/S$.
By convexity of $J$ and (7),
$$
     \mathbb E[J(X_0,X_1)\mid S]\le S C_* .
$$
Using $\mathbb E S=4/q$ proves (3) and hence (1).

## 6. Integer frequencies and a terminal contraction

For (2) work on a block $t,\ldots,t+T-1$ of length $T=O(\sqrt B)$.
Use $\mathcal R$ for the union of the integer-frequency records
of §1 on this block. Set
$$
        R_s=2^{-L}DV(t+s+2rh+L+1)\qquad(0\le s<T-1).
$$
For $W=A_i$ or $U_i$ one has
$$
         W(t+s+1)\equiv2W(t+s)+R_s+b_s\pmod1,                  \tag{8}
$$
where $b_s$ is independent of the row. Indeed the dropped
terms are integral, the entering reference term is fixed,
and the complete comparison doubles modulo one.

Here is the arithmetic estimate used for the entering terms.
Suppose $0\le v<u<T$ and each integer $a_s$, $v\le s<u$, satisfies
$$
     m^{\delta_0}\le |a_s|\le m^{\delta_1}
$$
for fixed $0<\delta_0<\delta_1$. Set
$\kappa=\min(1,\delta_0)/4$. Then for some $\gamma<1$
depending only on the two constants,
$$
 \mathbb E_r\left|\mathbb E_r\left[
      e\left(\sum_{s=v}^{u-1}a_s R_s\right)
                          \,\middle|\,\mathcal R\right]\right|
                     \le\gamma^{u-v}+O(m^{-\kappa}).            \tag{9}
$$
No independence of $W(t)$ and the entering terms is assumed.

Write $Y=m^{1+2\kappa}$ and $Y'=m^{4+\delta_1}$. Enlarge
the record to include hits at the late labels through $Y$,
which exceeds $m\exp(2\sqrt B)$ eventually. At each
of the four inputs $z=t+s+(2r+w)h+bG+L+1$ use
$$
 V(z)=zF_P(z)\left(1-\prod_{\substack{a>P\\a\mid z}}
                                     (1-1/a)\right)-\chi(z)
$$
with $F_P$ the small-prime product of §2, $\chi(z)=\mathbf1_{(z,\Pi)=1}$
and $a$ prime. The small-prime data are constant in $r$.
In each term of (9) freeze $z$ in the linear factor at $t+bG$
and retain only primes through $Y'$ in the product. The phase
error is uniformly
$$
      O\big(Tm^{1+\delta_1+o(1)}
              ((Nh+m)/X+m/Y')\big)=O(m^{-1})
$$
since $Nh=X^{.8+.1/\ln2+o(1)}$ and each input has $O(m)$ prime
factors. Keep the product exactly at the retained primes.

The hit records at all these labels and the labels of $\mathcal R$
are within $O(m^{-1})$ in total variation of those from independent
uniform row residues at each odd prime, with independent dyadic
residue. This is the same
[truncated expansion as in Activation](paired-intact-activation.md#2-when-a-totient-term-can-contribute).
Explicitly the primes dividing $2h$ have deterministic divisibilities.
At the rest there are $O(B)$ marked classes per prime since
the late offsets in the union form one interval of length $O(B)$.
The expected number of nonempty prime states is $O(B\ln B)$ in
the independent model. Expand an arbitrary bounded test by
successive differences about the empty state through
$H_0=\lceil B^3\rceil$ hit primes. At $u_0$ nonempty prime
coordinates the error is bounded by
$2\cdot3^{H_0+1}\binom{u_0}{H_0+1}$, by summing the absolute
coefficients at degrees at most $H_0$ when $u_0>H_0$. The independent
expectation is at most
$2(O(B\ln B))^{H_0+1}/(H_0+1)!=o(m^{-1})$ by the factorial
moment estimate. Both the truncated test and this nonnegative bound
transfer by the Chinese remainder theorem with total rounding cost
$\exp(O_{C,\delta_1}(B^4))/N=o(m^{-1})$, including the dyadic
residues. This proves the claim. In particular we can use arbitrary
record rotations to realize the conditional norm in (9).

For primes $a>Y$ only the entering labels need be tested.
Delete, at cost $O(m^{-\kappa})$ in hit probability, all such primes
other than $p_*$ dividing a difference between distinct entering
labels. These differences are nonzero by the step and gap
conditions and have logarithmic size $O(m)$. The total reciprocal
weight of these primes is $O(T^2m/Y)$, giving hit probability
$O(T^3m/Y)$. Keep $p_*$ deterministic throughout. At each
remaining prime the hit classes are disjoint. Replacing them
by independent Bernoulli hits on individual labels costs
$O(T^2/a^2)$ per prime. We may restore the deleted primes as
independent hits at the same negligible cost. Thus all the hit
arrays above $Y$ apart from $p_*$ can be taken independent
between labels and independent of the record.

At an entering label belonging to $s$ put
$$
 \mu=1+\ln |a_s|/B,\qquad
 \tau=\min(1,\delta_0)/10,\qquad
              m^{\mu-2\tau}<a\le m^{\mu-\tau}.                \tag{10}
$$
This band is above $Y$ and below $Y'$. Exclude $p_*$.
Condition on the other primes at this label. By Mertens'
theorem the band has reciprocal sum
$\ln((\mu-\tau)/(\mu-2\tau))+o(1)$, bounded above and bounded
away from zero. Thus with probability bounded below exactly
one band prime hits, and then it has weights proportional to
$1/(a-1)$. On this event the phase contribution of the label
is a fixed translate of $\pm z_0/a$, where
$$
                         z_0=m^{\mu+o(1)}
$$
uniformly in the conditioning. In fact the coefficient uses
$|a_s|2^{-L}(t+bG)$ times a product bounded below by the product
over all primes through $Y'$, which is $\gg 1/B$.

There is a fixed arc length $\epsilon>0$ for which the probability
of this phase lying in any such arc, given exactly one hit, is
at most $1/2$. On a dyadic range $R\le a<2R$ intersecting
(10), the preimage under $z_0/a$ consists of at most
$O(z_0/R)$ intervals of length at most $O(\epsilon R^2/z_0)$.
Both $z_0/R$ and $R^2/z_0$ exceed fixed positive powers of $m$.
Extending short end pieces to that length and applying the
[interval upper sieve](paired-alternating.md#3-two-estimates-used-in-the-mean-square)
as in [the harmonic estimate](paired-intact-harmonics.md#4-a-band-of-primes-in-the-earlier-list)
gives
$O(\epsilon R/B)$ primes in total on the range, hence reciprocal
weight $O(\epsilon/B)$. There are $O(B)$ ranges, with constants
depending only on $\delta_0,\delta_1$ for any fixed $\epsilon$
and all sufficiently large $m$. Dividing by the total band
weight proves the claim on taking $\epsilon$ small. Projection
onto the mean direction now bounds the modulus for this label
away from one, even allowing all other hit counts at full cost.
Independence over the $4(u-v)$ labels proves (9).

## 7. Averaging along diagonals of the start and exponent array

In fact, with the records of (2) and $W=A_i$ or $U_i$, we have
$$
          \mathbb E_{t,j\in\mathcal I}
            \mathcal C_t(Z_t e(l2^j W(t)))
                  \ll |\mathcal I|^{-1/4}+H^{-1/2}             \tag{11}
$$
for any $|Z_t|\le1$ common to $j$, including a factor depending
on the entire row. Take $Z_t=e(\pm l W(t))$ and sum over the
finite choices to obtain (2).

Partition the interval of starts into blocks of lengths
$T\asymp\min(H,\sqrt{|\mathcal I|})$, with no leftover starts.
At the start $t+s$ use exponents
$j=k-s$, where $k$ ranges over the common interval with
$k,k-T+1\in\mathcal I$. Its length $D_0$ is asymptotic to
$|\mathcal I|$. The endpoint cost is $O(T/|\mathcal I|)$.
By (8), after absorbing deterministic rotations, the characters
in the block factor as
$$
    e(l2^{k-s} W(t+s))=
       e(l2^k W(t))\,M_{s,k}\cdot\text{constant},\qquad
    M_{s,k}=e\left(l\sum_{a=0}^{s-1}2^{k-a-1}R_a\right).
$$
Every coefficient used to multiply (8) is integral. This is
where the proof for integer frequencies differs from §2.

Enlarge the conditioning record to $\mathcal R$ as in §6.
Choose record units $b_{s,k}$ aligning each conditional mean,
including the deterministic rotations. Put $P_{s,k}=b_{s,k}M_{s,k}$.
For $s\ne s'$ we claim
$$
   \mathbb E_r\left|D_0^{-1}\sum_k
                     P_{s,k}\overline{P_{s',k}}\right|^2
        \le D_0^{-1}+\gamma^{|s-s'|}+O(m^{-\kappa}).            \tag{12}
$$
In the square the diagonal costs $D_0^{-1}$. At $k\ne k'$ the
entering terms shared by $s,s'$ cancel, leaving the consecutive
links between them with coefficients, up to sign,
$l(2^{k-a-1}-2^{k'-a-1})$. Their absolute values are between
$m^{c_0\ln2/2}$ and $m^{D_1+1+c_1\ln2}$ for large $X$.
Apply (9) with the four record rotations. This proves (12).

Take the absolute value inside the row expectation after summing
over $s$ for each $k$, removing the unknown unit $e(l2^kW(t))$.
Cauchy over $k$ and the rows bounds the square of the block
average by
$$
 \begin{aligned}
  \mathbb E_r D_0^{-1}\sum_k
       \left|T^{-1}\sum_s Z_{t+s}P_{s,k}\right|^2
  &\le T^{-2}\sum_{s,s'}\mathbb E_r
       \left|D_0^{-1}\sum_k P_{s,k}\overline{P_{s',k}}\right|\\
  &\le D_0^{-1/2}+O_\gamma(1/T)+O(m^{-\kappa/2}).
 \end{aligned}
$$
The last step uses (12), bounding the identical pairs by one
and summing a geometric series. This gives (11).

## 8. Narrow arcs at prescribed integer harmonics

Use the integer-frequency records of §1. Let $\nu$ be any
common integer harmonic with $1\le|\nu|\le m^{D_1}$ and put
$W=A_i$ or $U_i$. For arbitrary record-based target angles
$\alpha_t$ and fixed $\epsilon>0$, set $Q=\min(H,B)$. Then
$$
 \Pr_{t,r}\big(\|\nu W(t)-\alpha_t\|\le m^{-\epsilon}\big)
                  \ll_{\epsilon,D_1}\frac{\ln(2+Q)}{Q}.         \tag{13}
$$
Here $\|\cdot\|$ denotes distance to the nearest integer.
When $H\ge B$ there is also a simultaneous version. At each
start allow a prescribed list of at most $M_0$ such harmonics,
possibly repeated, each with its own record-based target.
The probability that **any** of these tests hits its target
to within $m^{-D_1-\epsilon}$ is
$O_{\epsilon,D_1}((\ln B+\ln M_0)/B)$.
For a single common harmonic and $M_0$ targets the same bound
holds at radius $m^{-\epsilon}$.
Thus one can use every $2^j+1$ and $2^j-1$ with
$1\le j\le c_1 B$, along with frequency one, by taking
$D_1>c_1\ln2$. The estimate also holds for the union over the
two references and $A_i,U_i$ by a fixed union bound.

For the proof partition the starts into blocks of lengths
$T\asymp_\epsilon Q$ with $2^T\le m^{\epsilon/4}$, enlarging
the record to the block union. The proof of (9) still holds
for $T=O(B)$, since the number of labels is still $O(B)$
and the discarded hit probability is $O(T^3m/Y)$.
We may assume $M_0\le m^{\kappa/4}$ for
$\kappa=\min(1,\epsilon/4)/4$, since larger lists already have
a trivial probability bound of the stated order.
If two tests hit at $s<v$ in the block, (8) gives
$$
  \left\|\nu\sum_{a=s}^{v-1}2^{v-a-1}R_a-\beta\right\|
                                      \le 2m^{-3\epsilon/4}
$$
for a record angle $\beta$. In the list version use the product
of the two prescribed harmonics in place of $\nu$, multiplying
the corresponding errors by at most $m^{D_1}$ first.
For $M=\lfloor m^{\epsilon/2}\rfloor$ the indicator of this
small arc is bounded by
$4|M^{-1}\sum_{j=1}^M e(jx)|^2$ at the indicated difference
$x$, by the geometric sum formula. In the expanded square
differences $|j-j'|\le m^{\epsilon/4}$ cost $O(m^{-\epsilon/4})$.
For all remaining differences the coefficients in (9) have
absolute values between $m^{\epsilon/4}$ and
$m^{2D_1+1+\epsilon}$. Thus the probability of two specific
hits is at most
$$
                    O(\gamma^{v-s}+m^{-\kappa}).
$$
Choose $D_2=\lceil C_2(\ln(2+T)+\ln M_0)\rceil$, using $M_0=1$
for (13), with $C_2$ sufficiently
large in terms of the fixed constants. The expected number
of pairs of hits at distance at least $D_2$ is bounded by one
for all large scales, even summing over the $M_0^2$ possible
test pairs in the list version, where $T\asymp_\epsilon B$.
The number of starts with hits is at most $D_2$ plus the
number of such pairs, by pairing later starts with the first
hit. Division by $T$ gives the claims.

For example at frequency one, let $Y_t$ be the bin of $W(t)$
modulo one among $\lceil m^\epsilon\rceil$ equal bins.
Then for $H\ge B$ the mean conditional entropy
$\mathbb E_t \operatorname{Ent}(Y_t\mid\mathcal R_t)$ is
$\gg_\epsilon B$ in nats.
Indeed the $\lfloor m^c\rfloor$ most likely bins at each record
have total mass at most $1/2$ on average, on choosing fixed $c>0$
sufficiently small. Every remaining probability is at most
$1/\lfloor m^c\rfloor$. This lower bound applies separately to
the unmodified reading and its true omission.

The distinction between actual and omitted readings remains
essential. Rationality of $\sum_{n\ge1}2^{-n}\varphi(n)$
would make $F_i$ integral at all sufficiently large scales by
[the disjoint identity](paired-disjoint.md#2-disjointness-and-exact-cancellation).
The real offsets in (1) still see this integer part. At the
odd integer harmonics of (2) the actual and omitted phases would
then agree exactly. The contraction proof applies equally to
both, so their small moduli do not contradict such agreement.
The record approximation to the ordinary omission in §1 does
not give the $m^{-\epsilon}$ precision of (13). The proof does
not justify using its exact value as a target there.
