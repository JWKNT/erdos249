# One fixed interior deletion and a common cutoff in two columns

At every legal gap and step, deleting **one complete input**
in any one remote column gives both signed gains above **.528**
for almost all positions in each sufficiently long interior
interval. The position is fixed for the entire scan and all rows.
For almost every legal step we can also keep **both near prefixes**
in full through one common deterministic cutoff with both signed
gains above **.0078**. The entire opposite side stays in the test.

These results average over starts. They use the original odd
pairing at frequency one, all rows, both original references
and the genuine omissions. The intact trial can still be exceptional.

## 1. Statements

Use [Burst §1](paired-intact-burst.md) with
$m=1+\lfloor\log_2 X\rfloor$, $P=m/10$, $\Pi=\prod_{q\le P}q$
over primes, $h=2p\Pi$ at the legal step prime $p$, gap $G$,
$N=\lfloor X^{.8}\rfloor$ and
$L=\lfloor\log_2(X/(m\exp(\sqrt{\ln m}/4)))\rfloor$.
Take the ordinary consecutive scan of starts $t$ and all
$N\le r<2N$, independently uniform. Write $x=t+2hr$,
$e(y)=\exp(2\pi\mathrm i y)$ and
$$
 \begin{aligned}
 V(n)&=\sum_{\substack{1<d<n,\ d\mid n\\(n/d,\Pi)=1}}\varphi(d),
 &D_j(y)&=\Delta_h\Delta_G\sum_{l=1}^j 2^{-l}V(y+l),\\
 A_i&=D_L(x)-D_m(t+ih),
 &U_i&= A_i-D_\infty(x)+D_\infty(t+ih),\qquad i=0,1 .
 \end{aligned}
$$
Here $\Delta_b f(y)=f(y+b)-f(y)$. The offsets $a=0,h,G,G+h$
have signs $+,-,-,+$ respectively. For a modified turn $A_i'$
its signed reading is $\Re\mathbb E_{r,t}e(A_i')$. Its gain
is the true omitted reading $\rho+o(1)$ minus this reading,
where $\rho=\exp(-1/(8\ln2))=.83498887\ldots$ by
[Poisson](paired-poisson.md) and [Disjoint §2](paired-disjoint.md).

Fix $0<\epsilon<1/2$ and take any interval $I$ of
$M=\omega(\ln m)$ positions inside
$[\epsilon m,(1-\epsilon)m]$.

**One deletion.** Put $F_d(t,r)=2^{-d}V(x+a+d)$ at a chosen
offset $a$. For arbitrary complex functions $|f_r(t)|\le1$,
common to all positions, and any fixed $\lambda>0$,
$$
 \boxed{\displaystyle
 \mathbb E_r\sup_{\theta\in\mathbb R}
 \left|\mathbb E_t f_r(t)e(F_d(t,r)+\theta t)\right|
              \le1-\ln2+\lambda}                              \tag{1}
$$
except at $O_{\epsilon,\lambda}(\sqrt{M\ln m})$ positions $d\in I$.
This also holds separately at each fixed row. In particular
take the intact unit or its conjugate as weight to remove
just this input at its true coefficient. By taking $\lambda$
sufficiently small and combining the two exception sets, the
gain exceeds $.528$ at both references. Section 4 gives
a bound below $.0176$ on the modulus in the last tenth
away from the endpoint, and vanishing estimates for almost
all subsets with growing size and growing complement.

**Two prefixes.** At every gap, for all but a bounded number of
legal step primes, let $C_i(d)$ be the signed reading keeping
exactly positions $1,\ldots,d$ of both near columns $0,h$,
and all positions of both opposite columns. Then
$$
 \boxed{\displaystyle
 \frac1M\sum_{d\in I} C_i(d)<.6867,\qquad
 \frac1M\sum_{d\in I}\max_{i=0,1} C_i(d)<.8271 .}              \tag{2}
$$
Thus some common cutoff in every such interval gives both
gains above $.0078$. One can instead keep the two suffixes
$d+1,\ldots,L$, or exchange the near and opposite sides.
The same bounds hold at **every** legal step and gap for
deleting just positions $d+1,\ldots,d+w$ of one column, for
all but a bounded number of widths $1\le w\le m$, provided
also $d+w\le(1-\epsilon)m$ throughout $I$.

The cosine upper bounds in (2) also hold at any fixed row
and after additionally subtracting the true omission from
the corresponding reading. Gain deductions use the original
mean over all rows. Section 6 compares the intact reading
directly with a change at just two physical addresses.

## 2. Two physical addresses through a sparse set of advances

We record the extension of [Burst §§3–4](paired-intact-burst.md)
needed below. Fix the row and use two distinct translates
$n_i=t+c_i$ in $[X,5X]$, differing by $h$ or by a nonzero
integer of magnitude at most $m$. Take interior depths $j_i$.
On a chosen set of starts suppose
$$
 n_i=A_i b_i,\quad (A_i,b_i)=1,\quad
 A_i=a_i R_i,\qquad A_1 A_2\le 25X^{1-\gamma}
$$
for some fixed $\gamma>0$. Here $A_i$ denotes a cofactor
only in this argument. Require the full $X^\delta$-smooth
part $a_i$ of $n_i$ to be at most $X^\sigma$, and $R_i$
squarefree with prime factors above $X^\delta$, at least one
at most $X^\sigma$. Take $\sigma<\min(\gamma,\epsilon)/100$
and $\delta>0$ sufficiently small. Thus $R_1,R_2$ are coprime.

Write $F_y(n)=\prod_{q\mid n,\ q\le y}(1-1/q)$ over primes
and $\chi(n)={\bf1}_{(n,\Pi)=1}$. Use on each cofactor line
either affine expression
$$
  V_i^*= n_i F_P(a_i)-\chi(a_i)
                -\varphi(A_i)(n_i/A_i-\tau_i),\qquad \tau_i=0,1.
$$
When $b_i>P$ is prime and $\tau_i=1$ this is the genuine
$V(n_i)$ by Disjoint §2. Let $Z=2^{-j_1}V_1^*-2^{-j_2}V_2^*$.
For any set $\mathcal K$ of nonnegative advances with
$\max\mathcal K=o(m)$, $|\mathcal K|=\omega(\ln m)$, and
any prescribed real $\theta_k,\beta_k$, on the chosen starts
apart from $o(X)$ exceptions,
$$
  \frac1{|\mathcal K|}\sum_{k\in\mathcal K}
      e\left(l(2^k Z+\theta_k t+\beta_k)\right)=o(1)             \tag{3}
$$
for any fixed nonzero integer $l$. The estimates are uniform
in all the choices. The exceptions may depend on the prescribed
twists and advances.

Indeed, the modulus of the line is
$[A_1,A_2]=l_0R_1R_2$ with $l_0=[a_1,a_2]$, brackets denoting
lcm. There are $O(X^{1-\gamma}\ln X)$ possible cofactor pairs
and the same reciprocal sum as in Burst (3). In Burst §3 let
$U$ be the product of the dyad scales of the primes of $R_1,R_2$.
The length parameter $H_0=X/(l_0U)\gg X^\gamma$ gives
$T=\lfloor H_0X^{-2\sigma}\rfloor>X^\delta$ in the positive
Fejér majorant, with $UT\gg X^{1-4\sigma}$. After isolating
a prime of size at most $X^\sigma$ the other side still has
a prime factor, the reduced denominator remains between
$X^{\epsilon-6\sigma}$ and $O(X^{1-\epsilon})$, and the remaining
product of scales is $\gg X^{1-5\sigma}$. These are precisely
the size conditions used for the power saving in Burst (4).
The choice of $\tau_i$ changes no slope. Any additional real
twist $\theta t$ adds $l_0R_1R_2\theta$ to the slope, changing
only the unrestricted top coefficient in that argument.

Use the positive product in Burst §4 on just $\mathcal K$.
Each nonconstant term has nonzero multiplier
$l\sum\pm2^k$ of size $X^{o(1)}$ and a prescribed linear
twist. Thus the normalized sum over all lines of the product
is $O(m^3)$, since $3^{|\mathcal K|}=X^{o(1)}$ costs less
than the saving. A deviation of fixed size in (3) makes
one of four rotated products exponentially large in
$|\mathcal K|$, as in Burst §4. This proves (3) by positivity,
also for any fixed finite collection of harmonics. In particular
continuous tests of the angle can be integrated against Haar,
by trigonometric approximation and then a diagonal limit.

Whenever each cofactor contains all prime factors of the
site through $X^\sigma$ with multiplicity, the small-part,
squarefree and marker conditions cost arbitrarily little
in scan probability by choosing $\delta$ sufficiently small.
Indeed the expected logarithm in base $X$ of the small part
is $\delta+o(1)$, repeated prime factors above $X^\delta$ are
negligible, and the prime count between $X^\delta$ and
$X^\sigma$ has mean $\ln(\sigma/\delta)+o(1)$ and variance
at most this plus $o(1)$ by counting products through
$X^{2\sigma}$. Apply Markov and Chebyshev.

## 3. Restricting each summand before squaring

For a fixed row let $G_d(t)$ indicate that $n=x+a+d$
has a prime above $X^{1/2+\eta}$ and that after removing
this prime the remaining cofactor satisfies §2 with
$\gamma=2\eta$. For any two positions the cofactor product
then satisfies the cap of §2. Choose $\eta>0$ sufficiently
small, then $\sigma,\delta$ as there, to have
$$
                        \mathbb E_t G_d(t)>\ln2-\lambda/2 .
$$
This follows by uniqueness of the large prime, counting
multiples and Mertens, which give $\ln(1/(1/2+\eta))+o(1)$
before the other conditions.

Let $S\subset I$ have size $s$ with
$s/\sqrt{M\ln m}\to\infty$. Take arbitrary prescribed
rotations $\beta_d$ and real twists $\theta_d$ and write
$W_d=G_d e(F_d+\theta_dt+\beta_d)$. We claim
$$
         \mathbb E_t\left|s^{-1}\sum_{d\in S}W_d\right|^2=o(1).
                                                                  \tag{4}
$$
Group pairs in the square by absolute difference $w>0$,
the diagonal costing $1/s$. For $S_w=\{d\in S:d+w\in S\}$
with $|S_w|=\omega(\ln m)$ we have
$$
         \frac1{|S_w|}\sum_{d\in S_w}\mathbb E_t
                               W_d\overline{W_{d+w}}=o(1).
$$
First suppose the diameter of $S_w$ is $o(m)$.
Set $j=\max S_w$ and translate the start in each summand
by $k=j-d$ at negligible cost on the scan. Both indicators
now refer to the same two physical inputs throughout.
The phase is
$$
    2^k(2^{-j}V(x+a+j)-2^{-j-w}V(x+a+j+w))
                                  +\theta'_k t+\beta'_k
$$
for prescribed parameters. Apply (3) on exactly these advances
with $\tau_1=\tau_2=1$. For general diameter partition $I$
into a slowly growing number of pieces of comparable lengths,
using $o(\sqrt{|S_w|/\ln m})$ pieces. Those with fewer than
$\sqrt{|S_w|\ln m}$ selected indices cost $o(1)$ in total.
Each other piece satisfies the previous conditions.

Finally discard widths with $|S_w|\le A\ln m$, where $A$
tends to infinity slowly enough that $AM\ln m=o(s^2)$.
This proves (4). Thus the mean over $d\in S$ of the moduli
in (1) restricted by $G_d$ tends to zero. Indeed choose
maximizing twists and aligning rotations and apply Cauchy
with (4), separately at each row. Charge the complements
at most $1-\ln2+\lambda/2$. If (1) failed with the asserted
exception bound we could take $S$ to be the exceptions on
a sequence with $s/\sqrt{M\ln m}\to\infty$, a contradiction.

## 4. Late positions and subsets of the interval

For $0<y<1/2$ with $d\ge(1-y)m$ throughout $I$, (1) holds
with $C(y)+\lambda$ in place of its bound, where
$$
 C(y)\le\min\left(1-\ln2-\tfrac12\ln^2(1/(2\max(y,1/3))),
                         \exp(-u\ln u+u-1)\right),
               \qquad u=1/(2y).                               \tag{5}
$$
In particular $C(.1)<.0175$.

Choose $y<y'<1/2$. Instead take $A$ to be the full
$X^{y'}$-smooth part of $n$, requiring $A\le X^{1/2-\eta}$
with $\eta>0$ small and imposing §2 with $\sigma<y'$.
Use $\tau_i=0$. The affine extension has the same slope,
and differs from $V(n)$ by
$$
          n\frac{\varphi(A)}A
                    \left(1-\frac{\varphi(n/A)}{n/A}\right)
                          \ll_{y'} X^{1-y'}.
$$
Thus after division by $2^d$ the error is uniformly $o(1)$.
Apply the argument of (4) to the extensions and replace them
by the actual values in the final first harmonics only.

The limiting probability that the sum of log-base-$X$
exponents of distinct primes above $X^{y'}$ dividing $n$
is below $b>0$ equals
$$
 \sum_{l=0}^{\lfloor1/y'\rfloor}
 \frac1{l!}\int_{\substack{v_i>y'\\\sum v_i\le1}}
   \left(\sum_{J\subseteq\{1,\ldots,l\}}(-1)^{l-|J|}
             {\bf1}_{\sum_{i\in J}v_i<b}\right)
                     \prod_i\frac{dv_i}{v_i}.
$$
Indeed expand by inclusion and exclusion over subsets of
prime divisors. A subset with product $D\le5X$ has weight
$1/D+O(1/X)$. For each fixed positive $l$ there are
$O_{y'}(X/\ln X)$ ordered tuples by prime counting in the
last variable and bounded reciprocal sums in the others.
Repeated primes contribute negligibly. Mertens gives the
integral, the boundary hyperplanes having measure zero.
This works also on $[1,X]$ and the formula is continuous
for $y',b>0$.

Define $C(y)$ by this formula at $y'=y,b=1/2$.
The failure probability of the size condition tends to
the value at $y',1/2+\eta$, since repeated large primes
are negligible. Take $y'$ close to $y$ and $\eta$ small.
For $y\ge1/3$ the extra successes beyond a single giant
are two primes with exponents in $(y,1/2]$. This gives
the first bound in (5), using monotonicity for $y<1/3$.
For the second take uniform integers on $[1,X]$ and
$T_y(n)=\sum_{q\mid n,\ q\le X^y}\log_X q$ over primes.
Repeated powers add $o(1)$ to this exponent in mean.
For $a>0$, nonnegative divisor expansion gives
$$
 \mathbb E\exp(a T_y)\le
 \prod_{q\le X^y}\left(1+\frac{\exp(a\log_X q)-1}{q}\right)
 \le\exp\left(\int_0^y\frac{\exp(av)-1}{v}\,dv+o(1)\right).
$$
The integral is at most $\exp(ay)-1$ by its series.
Use $a=(\ln u)/y$ and Markov at $1/2-o(1)$ to obtain (5).

### Any prescribed cardinality

For a uniform $k$-subset $S$ of $I$ and weights as in (1),
let $C=1-\ln2$, or $C=C(y)$ in the later range. Then
$$
 \mathbb E_S\mathbb E_r\sup_\theta
 \left|\mathbb E_t f_r(t)
       e\left(\sum_{d\in S}F_d(t,r)+\theta t\right)\right|
                   \le C^{\min(k,M-k)}+o(1).                 \tag{6}
$$
Reduce to $k\le M/2$ by absorbing the full sum in the
weight and conjugating. Mark $l=\min(k,L_0)$ uniformly
ordered members of $S$ for fixed $L_0$. Expand according
to the first marked member satisfying the indicator in
(4). In such a term fix the other $k-1$ positions and
their ordering. The remaining position is uniform among
$M-k+1\ge M/2$ choices. Absorb all other phases and earlier
indicator failures into the weight. By (4) and its alignment
argument the contribution is $o(1)$ in mean even with the
supremum.

It remains to bound the probability of $l$ failures by
the mean $l$th power of the fraction of failures in $I$,
using sampling without replacement. As in
[Literal Marks §2](paired-intact-literal-marks.md), use the
[short interval theorem of Matomäki and Radziwiłł](https://arxiv.org/pdf/1501.04585#page=1)
at length $M$ on $[2X,4X]$ with the multiplicative indicator
of $\sqrt X$-smooth integers. Their fraction tends to
$1-\ln2$ in mean absolute error over the translated scans.
For the later range apply the same theorem to the real
multiplicative functions $\exp(-k'D(n))$ for fixed integers
$k'\ge0$, where $D(n)$ is the sum of distinct prime exponents
above $X^{y'}$ used in §4. By polynomial approximation in
$\exp(-D(n))$ and continuity at $b=1/2+\eta$ the same
conclusion holds with the corresponding limiting probability.
In each case extra losses from the indicator conditions
can be made arbitrarily small in mean. Sending these losses
to zero at fixed $L_0$ gives $C^l+o(1)$. Taking $L_0$
arbitrarily large proves (6), also at a fixed row.

## 5. A lower bound on the pair event

Write $H=2\Pi$, $h=pH$ at the legal step prime $p$. Use $x$
uniform on the scan as in Burst. In this section only
$U,V$ are exponents of largest prime factors. Put $U=U(x)=\log_X P^+(x)$,
$V=U(x+h)$. We claim for all but a bounded number of legal step primes
$$
      \Pr_x(U+V>1.00005,\ \min(U,V)>.00004)>.629 .           \tag{7}
$$
The same bound holds after fixed translations by $o(X)$,
including $2hr$, and also on the opposite gap side by
applying the argument on its translated scan.
Changes by $O(1/\ln X)$ in a fixed positive exponent cost
$o(1)$ in probability by counting multiples and Mertens.

### Conditional moments

Let $Z=X^{1/\ln m}$ and $u_q=\log_X q$. Put
$$ A_y(n)=\sum_{Z<q\le X^y}u_q {\bf1}_{q\mid n} $$
with sums over primes. First allow a vanishing exceptional
proportion of step primes. For any bounded $F(x)$ independent
of $p$, and fixed $0<y\le 1/2$,
$$ \mathbb E_x F(x) A_y(x+h)= y\,\mathbb E_x F(x)+o(1). $$
For $y\le 1/4$ also
$$ \mathbb E_x F(x) A_y(x+h)^2=\tfrac32y^2\,\mathbb E_x F(x)+o(1). $$
Both assertions hold with $x,x+h$ interchanged, likewise
with continuous weights multiplying $u_q$ in the first moment
(integrate the weight on $[0,y]$).

Indeed for $P(n)$ equal to either polynomial, let $P_0$ be
its expectation in the independent model with probabilities
$1/q$. By Mertens the two values are $y+o(1)$ and
$y^2+\int_0^y u\,du+o(1)$. For distinct step primes $p,p'$
the ordinary scan mean of $(P(x+pH)-P_0)(P(x+p'H)-P_0)$
is $o(1)$ uniformly. No relevant prime divides $(p-p')H$.
Terms sharing a prime across translates thus have zero actual
joint incidence, with loss $o(1)$ against independent
translates using $\sum_{q>Z}q^{-2}$ and bounded weighted
moments of the remaining factors. Repetitions within a
translate are kept. Otherwise CRT rounding totals
$O(\pi(X^y)^{2d}/X)=o(1)$ at degree $d=1,2$ in the respective
ranges. The diagonal is bounded since $A_y(n)\le\log_X n$.
Average over step primes with arbitrary unit coefficients,
apply Cauchy and take the supremum over the coefficients.
The average over $p$ of the absolute error tends to zero
since the number of legal primes tends to infinity. This
proves the assertions for any fixed finite tests after
removing a vanishing proportion of step primes. Translation
handles the reverse orientation.

### Directed lower bound

Write $z=\min(y,1/4)$ and $A=A_z(x+h)$. On $V\le y$,
$$ A+\sum_{X^z<q\le X^y,\ q\mid x+h}u_q=1+o_{L^1}(1). $$
This uses the negligible normalized logarithm of primes through
$Z$ and repeated powers on the ordinary scan. For
$\alpha\le1/4$, up to $o_{L^1}(1)$,
$$
 {\bf1}_{V\le y}
 \le\frac{(A-\alpha)^2+
     \sum_{X^z<q\le X^y,\ q\mid x+h}
              u_q(2(1-\alpha)-u_q)}{(1-\alpha)^2}.              \tag{8}
$$
Indeed substitute $A=1-\sum u_q$ in the numerator on this
event, leaving $(1-\alpha)^2$ plus nonnegative cross terms.

Against a bounded nonnegative $F(x)$ the right side of (8)
has expectation up to $o(1)$
$$
  \mathbb E_x F(x)\,\frac{c(y)-2\alpha y+\alpha^2}{(1-\alpha)^2},
\qquad c(y)=
  \begin{cases}
    3y^2/2&y\le1/4,\\
    2y-3/8-y^2/2&y>1/4 .
  \end{cases}
$$
Choose $\alpha=(y-c(y))/(1-y)$, between zero and $1/4$.
Thus
$$
   \mathbb E_x F(x){\bf1}_{V>y}\ge f(y)\mathbb E_x F(x)-o(1),
\qquad f(y)=\frac{(1-y)^2}{1-2y+c(y)}.
$$
Set $b=.50005$ and partition $(b,1]$ into bins of length
$.00001$. For each left endpoint $s$ use $F={\bf1}_{s<U\le
s+.00001}$ and $y=1.00005-s$. Since $U$ has limiting measure
$dt/t$ here by uniqueness of a prime above $X^b$, this gives
$$
  \Pr_x(U>b,\ V>1.00005-U,\ V>.00004)
   \ge \sum_s \frac{.00001}{s+.00001} f(1.00005-s)-o(1)
   > .5646 .                                                \tag{9}
$$
Every $y\ge .00006$. The [integer verifier](experiments/paired_fixed_prefix.py)
rounds down each summand at precision $10^{-16}$.

### Overlap

Let $T(n)$ be the sum of exponents of primes exceeding $X^{1/2}$
dividing $n$. Then $T=1-A_{1/2}+o_{L^1}(1)$, so its mean
against the same tests is half their mean up to $o(1)$.
The arithmetic-geometric mean bound gives
$$
  {\bf1}_{U,V>b}\le
      \frac{{\bf1}_{U>b}T(x+h)}{2U}
     +\frac{{\bf1}_{V>b}T(x)}{2V}.
$$
The overlap between the events in (9) and its reverse is thus
at most $\tfrac12\int_b^1 dt/t^2+o(1)<.5$. Since
$2(.5646)-.5>.629$ this proves (7).

For the bounded exception count use either the shifts $pH$ or
the distinct positive shift widths $w\le m$. Indeed if the
number of failures tended to infinity along any sequence of scales,
average the preceding argument over just those failures.
Within either family no difference between shifts has a prime
factor above $Z$. Hence the same centered second moment forces
all but a vanishing proportion of these failures to satisfy
(7), a contradiction. Use a slightly stronger bound
$.6291$ there, still below $2(.5646)-.5$.

For uniformity in all translated scans note that the ordinary
scan has length $\gg X$, with an absolute constant, and all
its translates lie in $[2X,4X]$. Partition this interval into
a fixed number of equal subintervals, fine enough that losing
two pieces costs at most $.00002$ of any translated scan.
Apply the argument on each piece and take the union of the
bounded exception sets. This gives (7) with fixed slack
simultaneously on all translated scans. In particular the
width exceptions work simultaneously at every step and gap.


## 6. Adjacent cuts and the intact reading

Take a block of $K$ starts $t+k$, $0\le k<K$, where
$\ln m=o(K)$ and $K=o(m)$. For an interior $j$ put
$$
                       Z=2^{-j}(V(x+j)-V(x+h+j)).
$$
At a step satisfying (7), for each fixed row, the two
addresses satisfy §2 on at least $.629$ of the starts.
Indeed remove their largest primes. By (7) both exceed
$X^{.00004}$ and the cofactor product is at most
$25X^{.99995}$. Use $\gamma=.00005$ and choose
$\delta$ small enough relative to $\sigma$ to fit the
remaining costs within the fixed slack. Thus $2^k Z$
is asymptotically Haar on this event averaged in starts
and advances, by (3).

Write $A_{i,k}=D_L(x+k)-D_m(t+ih+k)$.
For either reference there is a direct comparison
$$
 \Re\mathbb E_{r,t,k}
     \left[e(A_{i,k})+e(A_{i,k}-2^k Z)\right]<1.3733 .         \tag{10}
$$
This compares the intact reading to deleting one physical
pair throughout the block. The same estimate holds after
subtracting from both turns any common term doubling modulo
one up to $o(1)$ in mean chord between advances. It holds
with either side of the gap marked, with its original sign.

Indeed $A_{i,k}$ itself doubles up to this error.
The reference turn differs uniformly from its infinite
version by $O(1/\ln m)$ and the latter doubles exactly by
integrality. For each remote column the additional input
at $L$ has mean chord $o(1)$, even on the ordinary starting
scan at a fixed row. A prime in $(P,m\exp(\sqrt{\ln m}/2)]$
hits it with probability $o(1)$ by Mertens. In the absence
of such a prime the extra turn at site $n$ costs at most
$$
      O\left(X2^{-L}\sum_{q\mid n,\ q>m\exp(\sqrt{\ln m}/2)}1/q\right)
$$
by the proper-divisor formula, summing over primes. Its mean
is $o(1)$ by counting multiples. These facts also show that
the true omission doubles up to the same error.

Restriction to the event costs at most $1/.629$. Its definition
is fixed through the block. By translating $k$ by one every
subsequential limiting joint law of the two angles on this
event is invariant under simultaneous doubling. Their difference
is Haar. By [Haar Cap (1)](paired-intact-haar-cap.md) the sum
of the expected cosines is at most $1.0036$. Use two on the
complement. This proves (10) since $2-.629\cdot .9964<1.3733$.

Apply this argument on $I$ of length $K=o(m)$, with
$j=\max I$. At advance $k$ compare depths $d=j-k$ and $d-1$
in (2). For prefixes their readings differ by $2^k Z$.
The omitted physical positions in the first reading are
$j+1,\ldots,L+k$, so their turn doubles up to the same
entering error. For suffixes the difference changes sign
and the position leaving slot one contributes an integer
upon doubling. For the width-$w$ deletion in §1 the difference
instead uses
$$
             Z=\pm(2^{-j}V(x+a+j)-2^{-j-w}V(x+a+j+w)).
$$
The deleted positions are physically fixed in both readings,
so their contributions double exactly. Use (7) with shift
$w$ and apply (3) with the two indicated depths.

Consequently in all cases (10) bounds the sum of the two
readings. Translating the scan by $k$ costs $O(K/X)$,
and the endpoints cost $O(1/K)$ in the average. This proves
the first inequality of (2). For larger $I$ divide it into
pieces of comparable lengths satisfying the same requirements.

There is also a modulus estimate for the prefix turns
$R_d=\sum_{a=1}^d2^{-a}(V(x+a)-V(x+h+a))$. At each fixed
row and for any common $|f(t)|\le1$,
$$
 \frac1M\sum_{d\in I}\sup_\theta
       |\mathbb E_t f(t)e(R_d+\theta t)|<.7715 .              \tag{11}
$$
Align each expected value by a constant rotation. In the same
adjacent comparison the average of the two real readings is
at most the absolute cosine of $\pi$ times the angle difference,
since the common weight has modulus at most one. This difference
is $2^k Z+\theta_k t+\beta_k$. Use (3) with the prescribed
twists and rotations, then the same translation and subdivision.
The resulting bound is $1-.629(1-2/\pi)+o(1)<.7715$.
The proof also applies to suffixes and the width-$w$ windows.

## 7. One deterministic cutoff for both references

We need a slight strengthening of (3). Given a predetermined
binary sequence $(s_0,\ldots,s_K)$, for each binary word
$b=(b_0,\ldots,b_6)$ the empirical law of $2^k Z$ on
$0\le k\le K-6$ with $(s_k,\ldots,s_{k+6})=b$ equals its
relative frequency times Haar up to weak $o(1)$ error on
the selection. Normalize each such restricted sum by $K$.
Indeed take the same positive product in Burst §4 over just
the indicated indices. A nonzero Fourier sum of size $>\eta K$
forces exponential growth as before, even on a subset, and
there are only 128 tests per harmonic. Remove the corresponding
exceptional mass in §6. This works uniformly in the particular
predetermined sequence, with the selection allowed to depend
on the sequence. No union over sequences is taken.

Put $s_k$ equal to the reference maximizing $C_i(j-k)$,
a deterministic choice before drawing the starts and rows.
Write $X_0,X_1$ for the two first angles in §6 at the current
advance $k$, and $w=2^k Z$. At the same advance the second
angles are $X_0-w,X_1-w$, respectively. The two first angles
double up to $o(1)$ in mean chord on each advance, and $w$
doubles exactly. Let $c(x)=\cos(2\pi x)$.
Taking the six-term moving average of the two readings, their
mean after choosing the references is at most
$$
 H_b(w)=\frac1{12}\max_{x_0,x_1}
   \sum_{l=0}^5\big[
       c(2^l x_{b_l})+c(2^l(x_{b_{l+1}}-w))
                \big]                                         \tag{12}
$$
up to $o(1)$ error in mean. For suffixes keep the order of
depths and replace $w$ by $-w$, so (12) is
unchanged after integration. The omissions may still be
subtracted. Shifting the index in the moving average costs
$O(1/K)$ at the endpoints. Thus on the retained pairs this
mean is at most the sequence average of
$\int_0^1 H_b(w)\,dw+o(1)$ by the preceding strengthening.

### Integer certificate

For every binary sequence, averaged over all windows of
length seven, the last sequence average is below $.725+o(1)$.
Run [the integer verifier](experiments/paired_fixed_prefix.py)
with Python and NumPy. Here are the error details.
For the maximum separate the expressions involving $x_0$
and $x_1$. Sample $x_0,x_1,w$ at multiples of $1/N$, $N=1024$
here. Linearly interpolate in each argument. For a function of
one variable with absolute second derivative at most $D$ the
error on a grid interval is at most $D/(8N^2)$. Iterating
the nonnegative interpolation in the three variables gives
total error at most
$$
              \frac{3\pi^2}{4\cdot6\cdot N^2}\sum_{l=0}^5 4^l
                       <.001608.
$$
Indeed the two summands at level $l$ use one and two arguments.
After interpolation, maximizing at each $w$ is bounded by
the linear interpolation in $w$ of the grid maxima. Its mean
is the arithmetic mean over the $w$ grid. The cosine table
in units of $1/Q$, $Q=10^6$, consists of upper bounds,
using the Taylor polynomial through degree 30, absolute error
at most $(22/7)^{32}/32!$ plus $4\cdot10^{-15}$ for the
argument. Machin's formula with 20 terms has omitted error
below $10^{-26}$. Symmetry in $w$ and exchanging the reference
names suffice to compute all 128 upper bounds in the array
of scores, normalized by $12QN$. Individual trigonometric sums use
at most $24Q$ in absolute value and the dynamic totals are
bounded by $1024\cdot24QN$, within the indicated signed
integer sizes.

Encode each word by putting its earliest bit in the units
position. Regard it as an edge from its first six bits to
its last six. For each target state the update maximizes the sum of
an incoming weight and the previous maximum ending at the
corresponding source state. Thus the maximum average over 1024 consecutive
edges is bounded by $.722517$ before the interpolation error.
Partition a longer sequence into such blocks, discarding at
most 1023 edges at vanishing average cost. This proves the
stated bound.

On the rest of the pairs use the trivial bound one. Hence the
average of the selected readings is at most
$1-.629(1-.725)+o(1)=.827025+o(1)$. Translation and subdivision
as in §6 prove the second part of (2). This uses no condition
on the distribution of the relative reference rotation.
