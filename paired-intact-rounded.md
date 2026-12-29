# Large residue classes of the rounded intact comparison

Round the **real finite turn** of the actual disjoint comparison
to the nearest integer. Its mass in any nonzero class modulo
a specified power of two gives a lower bound, with no logarithmic
loss, for the discrepancy between actual and omitted turns.
The test can select the largest nonzero class separately on
each row. It gives a simultaneous signed gain at frequency one
by [Charge](paired-intact-charge.md).

The argument identifies every class of nonvanishing mass and
its two first harmonics. It does not establish such mass in any
nonzero class. Section 6 gives a second test using a short
sequence of rounded residues, including a certificate for
one row and start. The original odd pairing and every term are kept.

## 1. Statement

Use [Routes §1](paired-intact-routes.md) at any legal gap $G$
and step $h=2p_*\Pi$ with $m^3\le p_*\le 2m^3$. Put
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\qquad B=\ln m,\qquad
 P=m/10,\qquad \Pi=\prod_{p\le P}p,\\
 N=\lfloor X^{.8}\rfloor,\qquad
 L=\left\lfloor\log_2\frac X{m\exp(\sqrt B/4)}\right\rfloor .
 \end{gathered}
$$
Take the uniform mean over the full consecutive scan $I$ of
$t=3n-3+j$, $4\mid n$, $.852X\le n\le.878X$, $0\le j\le11$.
Fix a row $N\le r<2N$ and reference $i=0,1$. With
$\Delta_a f(t)=f(t+a)-f(t)$ set
$$
 \begin{aligned}
 V(n)&=\sum_{1<d<n,\ d\mid n,\ (n/d,\Pi)=1}\varphi(d),&
 D_s(t)&=\sum_{j=1}^s 2^{-j}\Delta_h\Delta_G V(t+j),\\
 A_t&=D_L(t+2rh)-D_m(t+ih),&
 Y_t&=D_\infty(t+2rh)-D_\infty(t+ih),\qquad U_t=A_t-Y_t .
 \end{aligned}
$$
Here $U_t$ is the true omitted turn. Write $e(y)=\exp(2\pi\mathrm i y)$
and $\|y\|=\operatorname{dist}(y,\mathbb Z)$.

For fixed real $u$ set
$$
 \begin{aligned}
 \beta&=\sqrt{6B/\ln B},&
 \alpha&=2B-\beta(\ln B-\ln\ln B+\tfrac12\ln(3/\pi)),\\
 k&=\lfloor\alpha+\beta u\rfloor,& Q&=2^k,\qquad
 p_u=\rho\exp(-8e^u),\quad \rho=\exp(-1/(8\ln2)).
 \end{aligned}
$$
For $b\bmod Q$ let $E_b$ be the event
$\lfloor A_t+1/2\rfloor\equiv b\bmod Q$ and $P_b=\Pr_t(E_b)$.
Uniformly over the indicated trials,
$$
 \boxed{\displaystyle
  \max_{b\ne0}P_b\le
      \min\left\{\frac{p_u-P_0}2,\
                \frac{3p_u}2\mathbb E_t\|Y_t\|\right\}+o(1).}   \tag{1}
$$
In particular let $\mu_i=\mathbb E_r\max_{b\ne0}P_b$ with the
original uniform row law. For one common bounded weight
$1\le\omega(t)\le K_*$ from Charge, using only the two lists
of finite cosine means,
$$
 \boxed{\displaystyle
  \frac{\sum_I\omega(t)\Re\mathbb E_r(e(U_t)-e(A_t))}
       {\sum_I\omega(t)}
       \ge \frac{2\cdot2.45}{3p_u}\mu_i-o(1)\qquad(i=0,1).}      \tag{2}
$$
Indeed apply [Charge (1)](paired-intact-charge.md) with
plateau $I$ and boundary cost $O(Nh/|I|)=o(1)$.

For a periodic point $x$ of doubling modulo one, equivalently
a rational of odd reduced denominator, put
$$
 d(x)=\min\{d\ge1:2^d x=x\bmod1\},\quad
 b(x)=\lfloor Qx+1/2\rfloor\bmod Q,\quad
 q_x=\Pr_t(\|Y_t-x\|\le1/Q).
$$
For every fixed such $x$,
$$
 \begin{aligned}
 P_{b(x)}&=p_u q_x+o(1),\qquad q_{2x}=q_x+o(1),\\
 \mathbb E_t\mathbf1_{E_{b(x)}}(e(U_t),e(A_t))
            &=P_{b(x)}(1,e(Qx))+o(1).
 \end{aligned}                                                  \tag{3}
$$
For every fixed integer $D\ge1$,
$$
       \max_{b\notin\{b(x):d(x)\le D\}}P_b
                      \le p_u/(D+1)+o(1).                       \tag{4}
$$
Thus (3) accounts for all atoms of any fixed positive size.
Under rationality $Y_t$ is integral for all sufficiently large
trials by [Disjoint (3)](paired-disjoint.md) and the strict gap
condition. Then $P_0=p_u+o(1)$ and every nonzero class has
probability $o(1)$.

## 2. The increments of the complete turn

Write
$\mathcal B(T)=(T^h-1)(T^G-1)(T^{2rh}-T^{ih})$,
$T$ the shift by one. The eight exponents $b$ with
coefficients $\sigma_b=\pm1$ are separated by more than
$10B$ by legality. By [Disjoint §2](paired-disjoint.md)
we have the real identities
$$
    \mathcal B V(t)=-\mathcal B\varphi(t)=-F_t,\qquad
                  Y_t=2Y_{t-1}+F_t.
$$
Indeed the affine and coprimality terms cancel on applying
the two differences of steps divisible by $\Pi$.
Define the minimum
$$
            M_t=\min_{0\le j\le 3B,\ b}
                           \{j+v_2(\varphi(t-j+b))\}.
$$

On any set of $O(B)$ distinct sites $t+w$ in the
range $[X,4X]$, the valuations of the corresponding totients
couple to independent variables $Z_w$ of
[Poisson Extremes](poisson-extremes.md) with parameter
$B$, to maximum error $O(\ln B)$ except on probability $o(1)$.
For clarity, take $Y=\exp(B^3)$, $Z=X^{1/B^5}$ and retain
just prime divisors in $(Y,Z]$. The CRT and Bonferroni
argument of [First Active §2](paired-intact-first-active.md)
applies unchanged to $t$
in our interval. Namely each prime has $O(B)$ possible
hit residues, total expected hits $O(B^2)$, and truncating
successes and the expansion of missing primes at $B^3$
costs $o(1)$ since $(O(B) Z)^{2B^3+O(1)}=X^{o(1)}$.
Removing primes of nonzero site differences and replacing
the other prime hits by independent Poisson variables
now works exactly as there.

Here are explicit tail bounds. For odd $p$ put
$w(p)=v_2(p-1)$. The primes of nonzero differences in
$(Y,Z]$ have $\sum 2^{w(p)/4}/p\ll B^2 m Y^{-3/4}$.
All omitted odd primes through $4X$ then have
$\sum 2^{w(p)/4}/p=O(\ln B)$ by
[Prime Poisson (3)](prime-poisson.md).
At any one site $n$ the expectation of
$2^{\sum_{p\mid n,\ p\ {\rm omitted}} w(p)/4}$
is at most a constant times
$\prod_{p\ {\rm omitted}}(1+2^{w(p)/4}/p)\le B^{O(1)}$.
Expand nonnegatively and bound the count of multiples
of $d$ by $4X/d$. The contribution from powers of two
is $O(\ln B)$ with high probability even after a union bound
over the sites. The retained Poisson means by mark differ
from $B2^{-l}$ by $O(\ln B)$ in the norm with weights
$2^{l/4}$ by the same prime estimate. Coupling common
parts leaves a difference with exponential moment at
$2^{1/4}$ bounded by $B^{O(1)}$. These estimates prove
the stated coupling.

In particular at a single $t$, by Poisson Extremes (3),(5),
$$
      \Pr(M_t\ge k)=\exp(-8e^u)+o(1).                         \tag{5}
$$
Also $M_t=\alpha+O_{\Pr}(\beta)$ with a unique minimizing
site off a set of probability $o(1)$. For uniqueness one
may first restrict to a fixed compact range of scaled
minima. There the probability of a pair within $O(\ln B)$
is $O(\ln B/\beta)$ by summing the independent tails and
the point bound from (3), then enlarge the compact range.
All these conclusions have uniform errors.

In particular $M_t\ge k-R$ with high probability for
$R=\lfloor B^{2/3}\rfloor$. If $M_t<k$ and the minimum
is unique, it is the exact valuation of
$\sum_{0\le j<k}2^j F_{t-j}$. When $M_t\ge k$ the sum
is divisible by $Q$. Truncating this minimum test to
$j\le C\beta$ costs $O_u(e^{-C})+o(1)$ by summing the
upper tail bound $\Pr(Z_w<k-j)\ll_u\beta^{-1}e^{-j/\beta}$
from Poisson Extremes (3) with the coupling above.

## 3. An atom of the omission in real turns

Put $T=\sqrt B$, $b_0=\ln 2$,
$\rho=\exp(-1/(8b_0))$. The reference omission is
uniformly $o(1)$ by Disjoint (5). For the remote terms put
$$
  H_j=2^{m-L-j},\qquad
  z_{\sigma,j}=t+2rh+\sigma+L+j,\qquad
    \sigma\in\{0,h,G,G+h\}.
$$
Thus $\ln H_j=B+T/4-b_0j+O(1)$.
Let $\mathcal P$ be the primes in $(mB^8,m\exp(T)]$,
and let $\mathcal E_t$ mean that no $z_{\sigma,j}$
for $1\le j\le T$ has a prime factor $p\in\mathcal P$
with $\ln(H_j/p)>0$. Then
$$
     \Pr(\mathcal E_t)=\rho+o(1),\qquad
     \sup_{y\in\mathbb R}\Pr(\mathcal E_t^c,\ |U_t-y|\le1)=o(1).
                                                               \tag{6}
$$
Moreover outside probability $o(1)$ we have $|U_t|\le2^R$
and on $\mathcal E_t$ we have $U_t=o(1)$.

The residue comparison of §2 can include these primes,
even though they are below $\exp(B^3)$. The hit mass
is still $O(B^2)$ and the maximum prime is unchanged.
Remove primes in $\mathcal P$ dividing nonzero differences
of the $O(B)$ sites at cost $o(1)$, since their number
is $O(B^2m)$, with at most $O(B)$ classes per prime.
The cost of replacing the other hit classes by independent
Poisson hits of mean $1/p$ is
$O(B^2\sum_{p>mB^8}p^{-2})=o(1)$. In particular these
hits are asymptotically independent of the scores in §2,
also when considering the corresponding joint tests for
any two translates within $2B^{3/4}$, taking one copy
of each distinct site.

By Mertens the mean number of positive hits is
$$
      \frac4B\sum_{1\le j\le T}\big((1/4)T-b_0j\big)_+
                 +O(T\ln B/B)=1/(8b_0)+o(1).
$$
Indeed each log interval has length $O(T)$ at log scale
$B+O(T)$, so the per-site error is $O((1+\ln B)/B)$.
This proves the first part of (6).
The entire set of hits of $\mathcal P$
among the $4\lfloor T\rfloor$ sites has bounded mean.
Any interval of length $10\ln B$ for the score
$\ln(H_j/p)$ has hit mass $O(T\ln B/B)$.
Thus with probability $1-o(1)$ there are at most $B$
hits, with scores separated from each other and from
$0$ by at least $10\ln B$, by first and second
factorial moments in the independent model.

Primes between $P$ and $mB^8$ hit none of the sites
with probability $1-o(1)$ by Mertens again. Primes
above $m\exp(T)$ in these slots contribute $o(1)$ in
mean absolute turns by Disjoint (4), using
$\Pr_t(p\mid n)\ll 1/p$ for each indicated input $n$
and summing $O(m e^{T/4})\sum_{p>m e^T}p^{-2}$.
The later slots $T<j\le m$ have total cost in mean
$O(m e^{T/4}2^{-T}/P)=o(1)$ by the same argument,
and slots beyond this are negligible by geometric decay.

Finally at the site of any leading hit of positive
score $v=\ln(H_j/p)$ the weighted value
$2^{-L-j}V(z_{\sigma,j})$ is $\gg e^v/B$.
Use Disjoint (2), since the Euler product through $P$
is $\gg1/B$ and the complementary product misses one
by at least $1/p$. Every other site costs at most
a constant times the sum of exponentials of its scores,
plus the negligible errors just bounded. Thus the
leading site dominates in absolute value even with
the actual signs. In particular $e^v/B\ll|U_t|\ll e^v$ if a positive hit
occurs, while $U_t=o(1)$ if none occurs. For
$|U_t-y|\le1$ on $\mathcal E_t^c$ the leading score
must lie within $O(\ln B)$ of $\ln |y|$ if $|y|\ge1$,
and $|y|<1$ is impossible. The short-interval bound
for scores proves (6).

## 4. Periodic targets

Fix $x$ of period $d$ and set $J=\lceil B^{3/4}\rceil$. Fix any position $t_0$.
For every integer shift $j$ put $x_{t_0+j}=2^j x$,
using the unique inverse within this finite orbit at
negative shifts. Then $Y_t-x_t$ doubles modulo one.
Thus for $l\asymp B$ and $w=o(B)$, the events
$$
        \|Y_t-x_t\|\le 2^{-l+w},\qquad
        \|Y_t-x_t\|\le 2^{-l-w}
$$
differ with probability $o(1)$ by the following counting argument.
Moreover the first event changes under a
single shift with probability $O(1/B)$ when $w=0$.
A maximal interval of success ends only when the
doubling distance crosses the threshold and it takes
$\gg B$ steps before another such departure is possible.
Indeed after an exit the distance is between $2^{-l}$
and $2^{1-l}$ and doubles exactly until it exceeds $1/4$.
The same argument applies to the larger radius with
$w=o(B)$. On each stretch of success at this radius,
at most $2|w|+O(1)$ positions lie between the two
thresholds since distances double until exit. This
gives the asserted $o(1)$ difference (use $|w|$ for
either ordering).

Apply these estimates on the $d$ residue classes of $t$
modulo $d$, choosing the orbit at each class so that
$x_t=x$ there. Consequently changing the radius $1/Q$
in $q_x$ by factors $2^{o(B)}$ costs only $o(1)$.
At a unit advance the center may be advanced to $2x$
with disagreement probability $O_d(1/B)$, proving the
second assertion in (3). Thus the indicator of the
event at fixed center $x$ changes with probability
$O_d(J/B)$ over any multiple of $d$ of size $\le J$.

### From a target residue to a periodic point

Retain $R=\lfloor B^{2/3}\rfloor$. For fixed periodic $x$
consider any $b$ with an integer representative satisfying
$|b-Qx|\le 2^{2R}$. A hit at this $b$ implies
$$
                 \|Y_t/Q-x\|\le 2^{-k+3R}                     \tag{7}
$$
except on probability $o(1)$ by §3. Also $M_t\ge k-R$
with high probability. Iterating the real recurrence
back $k-R$ steps in (7), the recent increments are
multiples of $2^{k-R}$, so
$$
               \|Y_{t-k+R}-2^R x\|\le 2^{-k+4R}.
$$
Except on probability $o(1)$ this implies
$\|Y_{t-k}-x\|\le 2^{-k-4R}$ by the radius and shift
bounds at the advancing center just proved. In the full
recurrence
$$
       Y_t=Q Y_{t-k}+\sum_{j=0}^{k-1} 2^j F_{t-j}
$$
the sum must therefore have distance $O(2^{3R})$ from
$Q\mathbb Z$, and since it is divisible by $2^{k-R}$
it belongs to $Q\mathbb Z$. By the uniqueness in §2
this forces $M_t\ge k$ up to exceptional probability
$o(1)$. Conversely $M_t\ge k$ guarantees the divisibility.

It follows that on a hit $Y_t-Qx$ is within $2^{-4R}$
of $Q\mathbb Z$ except with probability $o(1)$.
By (6) this forces $\mathcal E_t$ except on
probability $o(1)$. Indeed $U_t$ must be within one
of $b-Qx$ since the representative chosen above has
$|b-Qx|\le2^{2R}$ and $|U_t|\le2^R$ with high probability.
Hence $U_t=o(1)$ on the hit up to the same exceptions.
The number $Qx$ stays a fixed distance from half-integers
since $x$ has fixed odd denominator. Thus if $b\ne b(x)$
then $P_b=o(1)$ uniformly in the indicated neighborhood.
For $b=b(x)$ the first harmonic assertion in (3) follows,
and the event is equivalent up to probability $o(1)$ to
$$
       \{\|Y_{t-k}-x\|\le1/Q\}
                \cap\{M_t\ge k\}\cap\mathcal E_t .
$$
For sufficiency tighten the first radius by $2^{-4R}$
at negligible cost as above.

Let $Z_t=\mathbf1_{\{M_t\ge k\}\cap\mathcal E_t}$.
By §§2–3 the average of $Z_{t+l}$ over multiples
$1\le l\le J$ of $d$ equals $p_u+o_{L^2(t)}(1)$.
Indeed truncate the minima to $C\beta$ as in §2.
At separations greater than $3T$ all sites are distinct
between translates for each test since $\beta=o(T)$.
The independent prime model gives zero covariance there,
up to $o(1)$ coupling and threshold errors. Closer pairs
have proportion $O_d(T/J)$ and truncation costs
$O_u(e^{-C})+o(1)$, so let $C$ increase.
In the joint probability we may replace $Z_t$ by this
average since the first event changes with probability
$O_d(J/B)$ on these shifts and endpoints cost $O(J/X)$.
This proves (3).

## 5. A short return and the atom bounds

If some residue has mass at least $\delta>0$, then for
some $1\le l\le\lceil3/\delta\rceil$ there are two hits
at $t,t+l$ with $|U|$ bounded by $2^R$ at both.
Discard the exceptional positions
at cost $o(1)$ and use the spacing bound for the
remaining set. We will also need
$$
           F_{t+1},\ldots,F_{t+l}\equiv0\bmod Q,
$$
which we may impose as well. Indeed for any one site
$\Pr(v_2(\varphi(n))<k)=O_u(1/\beta)+o(1)$ by §2.
Impose this for the bounded number of sites following
each retained position. It follows that
$$
                  \|(2^l-1)b/Q\|\ll_\delta 2^R/Q .
$$
Consequently $b$ is within $2^{2R}$ of $Qx$ modulo $Q$
for a periodic $x$ of period at most $\lceil3/\delta\rceil$.
There are only finitely many such points. The preceding
analysis shows $b=b(x)$ whenever $P_b\ge\delta$ at large
scales. The bound $d(x)q_x\le 1+o(1)$ follows by summing
over its orbit, where the arcs are disjoint. This proves
(4), by taking $\delta$ smaller than $p_u/(D+1)$.

For $b=b(x)\ne0$ this orbit has length at least two and is
disjoint from zero, so $d(x) q_x+q_0\le1+o(1)$.
Also
$$
   \mathbb E_t\|Y_t\|
             \ge q_x\sum_{j=0}^{d(x)-1}\|2^j x\|+o(1)
             \ge (2/3)q_x+o(1).
$$
Indeed put $v_j=\|2^j x\|$ with cyclic indices.
Each $v_j\ge1/4$ contributes $2v_j+v_{j+1}=1$,
so two such indices suffice. If only one occurs, writing $d=d(x)$,
we have $\sum v_j=(2^d-1)/(2^d+1)$ by summing the
doubling progression from its least value. Here $d\ge3$
since the only nontrivial period-two orbit is the pair
$1/3,2/3$. At least one such index is necessary.
This proves (1) by first restricting to atoms of mass
at least any fixed $\delta$ and then letting $\delta$
decrease.

## 6. Recovering the discrepancy from small rounded residues

To include diffuse distributions of residues, we only need
a *shorter* modulus at a sparse set of starts.
For $s=\lfloor B/\ln B\rfloor$ and
$w=s+\lceil3\sqrt B\rceil$ choose any positive multiple
$D$ of $s$ with $D\le m$. Observe at $j=s,2s,\ldots,D$
just the $w$ low bits
$$
       b_j=\lfloor A_{t+j}+1/2\rfloor\bmod 2^w .
$$
Use the same formulas beyond the scan boundary if needed.
The total observation is $(1+o(1))D$ bits, with $w<k$.
Put $b_0=0$, and write $[a]_w$ for the representative modulo
$2^w$ in $[-2^{w-1},2^{w-1})$. Define
$$
                 Z_t=\sum_{j=s,2s,\ldots,D}
                         2^{-j}[b_j-2^s b_{j-s}]_w .
$$
Then on each fixed row with uniform starts we have
$$
 \Pr_t\big(\|Y_t-Z_t\|>e^{\sqrt B}2^{-D}\big)
                      \ll D m^{-1+o(1)}.                     \tag{8}
$$
Thus for $D=m^{o(1)}$ and $D\ge2B$ we also have (2) with
right side
$$
           2.45\,\mathbb E_{t,r}\|Z_t\|-O(m^{-1+o(1)}).
$$
A second version of (8) holds at **every fixed start** for
uniform rows, after subtracting the common reference integer
$$
       c_j=-\sum_{l=1}^j2^{j-l}\Delta_h\Delta_G\varphi(t+ih+l)
$$
in $b_j$ before reduction. No such correction enters the
first version or its signed consequence.

Indeed on either sample, any uniform-start input or fixed-start
remote input $n$ satisfies
$$
        \Pr\big(v_2(\varphi(n))<w\big)\le m^{-1+o(1)}.
$$
Use only primes $P<p\le Z=X^{1/B^3}$ coprime to $2h$,
and count their distinct hits $H$ at $n$. Then $v_2(\varphi(n))\ge H$.
For $z=1/\ln B$ the independent residue mean of $z^H$ is
$\prod_p(1-(1-z)/p)=\exp(-B+o(B))$ by Mertens.
Bonferroni through degree $2\lceil B^2\rceil$ in the factors
$1-(1-z)\mathbf1_{p\mid n}$ bounds the true mean above by
this plus $O(B)^{2\lceil B^2\rceil}/(2\lceil B^2\rceil)!$
and CRT rounding $Z^{O(B^2)}/N$, both negligible. Since
$z^{-w}=m^{o(1)}$ this proves the estimate.

With probability $1-O(m^{-2})$ every remote omission input
in its first $m$ slots at these sampled positions has
at most $B^2$ distinct prime factors above $P$.
At any one site primes above $X^{1/B}$ number at most $2B$.
For the others except possibly $p_*$ the expected binomial
coefficient of their hit count at order $l=\lfloor B/4\rfloor$
is at most $O(B)^l/l!+O(X^{1/4}/N)=e^{O(B)}$ by Mertens
and CRT. If the hit count exceeds $B^2/2$ then this binomial
coefficient is $\exp(\Omega(B\ln B))$, enough for the union
bound over $O(m^2)$ inputs. By Disjoint (4),(5) we therefore have
$$
    \epsilon_j=\lfloor A_{t+j}+1/2\rfloor-Y_{t+j},\qquad
               |\epsilon_j|\le e^{\sqrt B}
$$
simultaneously for the tested $j$, since
$m e^{\sqrt B/4}B^2/P=o(e^{\sqrt B})$.

Off the exceptional sets (by a union bound over $O(D)$
valuation tests), let $y_j=Y_{t+j}$ in the first
version or $Y_{t+j}-c_j$ in the second, with $c_0=0$.
By the recurrence of §2 we have
$y_j-2^s y_{j-s}\in2^w\mathbb Z$ at every tested $j$.
Therefore $2^{-s}b_s\equiv Y_t+2^{-s}\epsilon_s\bmod1$,
and for $j>s$,
$$
          [b_j-2^s b_{j-s}]_w= \epsilon_j-2^s \epsilon_{j-s}
$$
since the right side has absolute value at most
$(1+2^s)e^{\sqrt B}<2^{w-1}$. The sum defining $Z_t$
telescopes modulo one, leaving $Y_t+2^{-D}\epsilon_D$.
This proves (8).

### A certificate at one start

There is a pointwise sufficient condition for
$\|Y_t-Z_t\|\le e^{\sqrt B}2^{-D}$ in the uncorrected version.
Use only prime divisibilities as follows.

* At all eight inputs in every slot $1\le l\le D$
  require at least $w$ distinct primes in $(P,X^{1/B^3}]$.
* At all four remote inputs in the first $m$ omitted slots
  at each sampled start require at most $B^2$ distinct
  primes in $(P,X^{1/B}]$.

These tests hold jointly with probability $1-O(Dm^{-1+o(1)})$
on every fixed row, by the same estimates above. They
guarantee the divisibility and size bounds of the proof
deterministically, since primes larger than $X^{1/B}$
number at most $2B$ per input. Thus at *one* certified start
in the central plateau $[2.557X,2.633X]$ on *one* row, a value
$\|Z_t\|>2 e^{\sqrt B}2^{-D}$ forces the signed gain at the
corresponding reference to be positive with the central
weight and taper of Charge. Indeed the one contribution to
the tapered mean of $\|Y_t\|$ exceeds a constant times
$2^{-D}/(XN)$, whereas the boundary cost in Charge (1) is
$O(\exp(-X^{.05}))$, since $Nh=X^{.8+.1/\ln2+o(1)}$.
This is a test on finite data. No such witness is proved.
