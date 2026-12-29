# Uniform attenuation across masks of proper divisors

Fix any legal gap and step in the original odd pairing.
For all but boundedly many disjoint bands of divisors, **every
subset** of a band multiplies the conditional first harmonic
by a prescribed real factor, to any fixed positive accuracy.
The estimate is simultaneous over all deletions in earlier
bands. It applies in particular to the actual intact target
at frequency one.

We obtain the entropy exponent in terms of the largest mask
response outside boundedly many intervals of widths. At every
width, including the exceptional ones, a bounded number of masks
gives a uniform approximation to all the responses. Finally we
bound the signed reading at **every** mask by using the true
omissions and all consecutive advances. The empty mask still
allows the prediction of rationality.

## 1. Notation and the conditional identity

Use [Mask Entropy §1](paired-intact-mask-entropy.md) with the
ordinary uniform starting scan $t$, the independent uniform row
$N\le r<2N$, both original positions and unchanged signs.
Write $m=1+\lfloor\log_2 X\rfloor$, $B=\ln m$, $P=m/10$,
$a=4e^{-\gamma_E}/\ln2$, $e(x)=\exp(2\pi\mathrm i x)$,
and use the legal shifts $h,G$ and cutoffs $L,m$ of
[Disjoint §1](paired-disjoint.md).
With $V$ the original proper-divisor sum there, write
$$
 \begin{aligned}
 D_k(s)&=\Delta_h\Delta_G\sum_{j=1}^k2^{-j}V(s+j),\\
 A_i&=D_L(t+2rh)-D_m(t+ih),\\
 U_i&=A_i-D_\infty(t+2rh)+D_\infty(t+ih),\qquad i=0,1 .
 \end{aligned}
$$

Fix $0\le f^*=o(B)$. Let $\mathcal D^*$ consist of
$d\le m e^{f^*}$ with a prime factor above $P$, excluding
prime powers. For a mask $A\subseteq\mathcal D^*$, let
$Z_A(s)$ be $D_L(s)$ with only summands $\varphi(d)$ for
$d\in A$ kept inside $V$. Abbreviate $Z_A=Z_A(t+2rh)$.
Thus $e(A_i-Z_A)$ deletes the selected terms everywhere
in the four remote columns and leaves the reference intact.
Set
$$
 R(A)=\sum_{d\in A}1/d,\qquad q(A)=\exp(-aR(A)).
$$

Let $\mathcal F$ be the information $(t,\mathcal R)$ of
[Small Divisor Masks §9](paired-intact-small-divisor-masks.md),
using $K=\lceil3\sqrt B\rceil$ late slots and the smooth
residue modulus there enlarged at $f^*$. For a common
$|F(t,r)|\le1$ define
$$
 m_F(A)=\mathbb E[F e(-Z_A)\mid\mathcal F],\qquad
 b_F(A)=\mathbb E |m_F(A)| .
$$
The target $F$ may be chosen for each trial. Both $F$ and
the masks can vary with scale. Each mask is fixed across
all starts and rows. All estimates are uniform over the
legal shifts and these choices.

The conditional comparison in Small Divisor Masks gives
$$
     \mathbb E[e(Z_A-Z_{A'})\mid\mathcal F]
                =q(A\triangle A')+o_{L^2}(1) .                  \tag{1}
$$
Indeed the nonzero coefficients on the symmetric difference
are $\pm1$, and boundedness upgrades the $L^1$ error to
$L^2$. In particular (1) holds for unbounded reciprocal sums.
The arguments in §§2–5 use only (1).


## 2. Simultaneous attenuation on disjoint bands

Let $E_1,\ldots,E_s$ be disjoint subsets of $\mathcal D^*$
in any order, with $s$ allowed to grow. Define
$$
 d_j=\sup_{U,V}\|m_F(U\cup V)-q(U)m_F(V)\|_2,\qquad
 U\subseteq E_j,\quad
 V\subseteq\mathcal D^*\setminus\bigcup_{k\ge j} E_k .
$$

**Theorem.** For every fixed $\epsilon>0$, at all sufficiently
large scales,
$$
             \boxed{\#\{j:d_j>\epsilon\}\le
                            \lfloor\epsilon^{-2}\rfloor.}        \tag{2}
$$
For each good band one can replace $\mathcal F$ by any
coarser information, by Jensen. In particular with $V$
empty this gives
$$
 \left|\mathbb E e(A_i-Z_U)-q(U)\mathbb E e(A_i)\right|
                            \le\epsilon
$$
simultaneously for every submask of the band, using
$F=e(A_i)$. Double the exception count for both references
at once. With $V$ present the estimate compares two
signals already altered by the same earlier deletion.

**Proof.** Choose any fixed number of indices, with maximizing
masks $U_j,V_j$, and put
$$
 Y_j=e(Z_{V_j})(e(Z_{U_j})-q(U_j)),\qquad
 C_j=\mathbb E[F\overline{Y_j}\mid\mathcal F].
$$
Then $\|C_j\|_2=d_j$ and
$$
 \mathbb E[Y_i\overline{Y_j}\mid\mathcal F]
    =\mathbf1_{i=j}(1-q(U_j)^2)+o_{L^1}(1).
$$
Indeed for $i<j$ the set $U_j$ is disjoint from
$U_i\cup V_i\cup V_j$. In (1) the extra factor
$q(U_j)$ therefore cancels in the expansion.
The diagonal follows directly from (1).

For $T=\sum_j C_jY_j$ we have, since $|C_j|\le2$,
$$
 \sum_j d_j^2=\mathbb E F\overline T\le\|T\|_2,\qquad
 \|T\|_2^2\le\sum_j d_j^2+o(1).
$$
Thus $\sum_j d_j^2\le1+o(1)$ over any fixed number of
indices. Applying this to $\lfloor\epsilon^{-2}\rfloor+1$
offending indices proves (2).


More precisely, for fixed $\tau>0$ one can divide each
$d_j^2$ by $\max(\tau,1-q(U_j)^2)$ in this last sum bound.
Use the same divisors on the coefficients $C_j$ of $T$.

## 3. The entropy exponent as the width varies

Consider all widths $f_*\le f\le f^*$, where
$\sqrt B=o(f_*)$ and $f^*=o(B)$. For a fixed threshold
$0<\delta<1$ write
$$
 \begin{aligned}
 D&=m e^f,\qquad D_v=D\exp(-vB/f),\qquad
      \mathcal D=\mathcal D^*\cap[1,D],\\
 \beta_f&=\max_{A\subseteq\mathcal D} b_F(A),\qquad
 p_f=\Pr_{A\subseteq\mathcal D}(b_F(A)>\delta).
 \end{aligned}
$$
All masks through $D$ have equal probability. One may
use a prescribed coarsening of the report at each width,
common to the masks at that width. This allows the
standard report at $f$ with a common base modulus, since
the enlarging factors $D_y$ of Small Divisor Masks §6.1
are increasing under divisibility.

Take $\kappa>0$ with $\delta+\kappa<1$ and fix
$$
 C>2\ln(1/\delta)/a,\qquad
 0<\eta<\min\big(C-2\ln(1/\delta)/a,\,
                         2\ln(1+\kappa/\delta)/a\big).
$$
**Theorem.** Except for boundedly many intervals of length
$2C$ in the variable $f^2/(2B)$, simultaneously for all
widths with $\beta_f\ge\delta+\kappa$,
$$
 \boxed{\displaystyle
 D_{c_f+\eta}\ll -\ln p_f\ll D_{c_f-\eta},
            \qquad c_f=\frac2a\ln(\beta_f/\delta).}             \tag{3}
$$
The first inequality alone holds if $\beta_f>\delta$.
The constants and number of intervals can depend on the
fixed parameters. The same statements hold on replacing
$b_F(A)$ throughout by the signed score
$\Re\mathbb E F e(-Z_A)$. Since $\beta_f\le1$, outside
these intervals the upper bound for the exceptional
probability is at least as strong in the exponent as
for the conditional modulus of the true omission.


**Proof.** Write $E_v=\mathcal D\cap(D_v,D]$.
At a width $f$ consider the simultaneous inequalities
$$
 \|m_F(U\cup V)-q(U)m_F(V)\|_2\le\epsilon,\qquad
 0<v\le C,\quad U\subseteq E_v,\quad V\subseteq
                                      \mathcal D\setminus E_v .
                                                               \tag{4}
$$
For large scales $D_C>m$. The interval of parameters
corresponding to $(D_C,D]$ has length at most $C$
in the variable $f^2/(2B)$. Choose failure points of
(4) greedily at distance greater than $C$ from previous
ones in this variable. Their witnessing bands are disjoint.
Ordering by increasing endpoints, their witnessing lower
masks are permitted in (2). Thus at most
$\lfloor\epsilon^{-2}\rfloor$ points can be chosen, and
their radius-$C$ neighborhoods cover every failure.

For $v$ in compact subintervals of $(0,C]$ the computation
in [Mask Entropy §2](paired-intact-mask-entropy.md) gives
$R(E_v)=v+o(1)$ uniformly. For a uniform subset $U$ of
$E_v$, Hoeffding therefore gives
$$
      \Pr(|R(U)-v/2|>\eta/4)\le \exp(-\Omega(D_v)),
$$
since $\sum_{d\in E_v}d^{-2}\le R(E_v)/D_v$.
Use a width where (4) holds. At $v=c_f+\eta$, outside
this probability, uniformly for all lower masks $V$,
$$
 b_F(U\cup V)\le q(U)\beta_f+\epsilon
                         \le \delta e^{-a\eta/4}+\epsilon<\delta
$$
for sufficiently small fixed $\epsilon$. This proves
the first inequality. At $v=c_f-\eta$, take a maximizing
mask through $D$ and let $V$ be its restriction through
$D_v$. Then $b_F(V)\ge\beta_f-\epsilon$ by (4).
For the same typical deviation,
$$
 b_F(U\cup V)\ge q(U)b_F(V)-\epsilon
                     \ge \delta e^{a\eta/4}-2\epsilon>\delta .
$$
Fixing $V$ costs at most $D_v\ln2$ nats, proving the
second inequality. The identical proof works for the
signed score since the lower portion of a successful
mask has positive score for $\epsilon<\delta$.


## 4. Approximating all responses by finitely many masks

At any fixed $\epsilon>0$ there are masks
$B_1,\ldots,B_s\subseteq\mathcal D^*$ and
$\mathcal F$-measurable coefficients $c_j$, with
$$
 s\le\epsilon^{-2},\qquad
 \sum_j\|c_j\|_2^2\le1,\qquad |c_j|\le2^{j-1},
$$
such that
$$
 \boxed{\displaystyle
    \sup_{A\subseteq\mathcal D^*}
      \left\|m_F(A)-\sum_{j=1}^s c_j q(A\triangle B_j)\right\|_2
                   \le\epsilon+o(1).}                         \tag{5}
$$

Indeed start with $F_0=F$. While there is a mask $B_j$
with $\|m_{F_{j-1}}(B_j)\|_2>\epsilon$, set
$$
  c_j=m_{F_{j-1}}(B_j),\qquad
  F_j=F_{j-1}-c_j e(Z_{B_j}).
$$
Then $\|F_j\|_2^2=\|F_{j-1}\|_2^2-\|c_j\|_2^2$
and $|F_j|\le2^j$. This gives the asserted stopping
time and coefficient bounds. Expanding the stopped
expression for $m_F(A)$ and using (1) proves (5).

For example, if $\delta>2\epsilon$, then at all large
scales every mask with $b_F(A)>\delta$ satisfies
$$
      R(A\triangle B_j)\le
             a^{-1}\ln\frac{1}{\epsilon(\delta-2\epsilon)}
$$
for some $j$, since $\sum_j\|c_j\|_2\le1/\epsilon$.
If one mask $B_0$ has $b_F(B_0)\ge1-\epsilon$,
the first projection at $B_0$ alone leaves squared
norm at most $1-(1-\epsilon)^2$. Hence
$$
 \sup_A\|m_F(A)-m_F(B_0)q(A\triangle B_0)\|_2
                           \le\sqrt{2\epsilon}+o(1).
$$
If $\beta_f\to1$, take $B_0$ maximizing through $D$.
Translation by $B_0$ preserves uniform masks through $D$.
Applying the proof for the omission in Mask Entropy at
neighboring thresholds gives
$$
      -\ln p_f=D\exp(-(2\ln(1/\delta)/a+o(1))B/f).
$$
This conditional modulus statement holds even at the
exceptional widths of §3.


## 5. An entropy criterion at every width

At any width in §3, with $v>0$ fixed, average uniformly
over $U\subseteq E_v$ and put
$$
  \overline m(V)=\mathbb E_U m_F(U\cup V),\qquad
  M(v)=\max_{V\subseteq\mathcal D\setminus E_v}
                                  \mathbb E|\overline m(V)|.
$$
This is a decreasing function in the weak sense, by
conditioning on the extra mask bits and using convexity.
For every fixed $\epsilon>0$,
$$
 \boxed{\displaystyle
 \Pr_U\left(\sup_{V\subseteq\mathcal D\setminus E_v}
      \|m_F(U\cup V)-\overline m(V)\|_2>\epsilon\right)
                  \le\exp(-\Omega_\epsilon(D_v)).}              \tag{6}
$$
Thus $M(v)\le\delta-\epsilon$ implies $-\ln p_f\gg_\epsilon D_v$,
and $M(v)>\delta+\epsilon$ implies $-\ln p_f\ll D_v$
by fixing a maximizing lower mask. Again this works for
the signed score with $\Re\mathbb E\overline m(V)$.

To see (6), use (5) at accuracy $\epsilon/8$, assuming
$\epsilon<1$. For each center the factor
$q((U\triangle B_j)\cap E_v)$ depends on uniform bits
after a fixed translation. Its underlying reciprocal sum
has mean $R(E_v)/2$ and fixed positive deviations cost
$\exp(-\Omega(D_v))$ by the same Hoeffding bound.
Thus with the indicated exceptional probability every
such factor is within $\epsilon^2/32$ of $e^{-aR(E_v)/2}$.
The sum in (5) changes by at most $\epsilon/4$ in
$L^2$ after making these replacements, uniformly for
all $V$, since the remaining factors have modulus at most
one and $\sum_j\|c_j\|_2\le8/\epsilon$. The resulting
approximation is independent of $U$, and on the exceptional
set the total error is bounded by $1+8/\epsilon$.
Averaging and using the triangle inequality proves (6).
All conclusions survive coarsening the common report.


## 6. A signed bound at every mask for the actual trial

We now use the two physical ends of the comparison in addition
to (1). Allow separate masks $A,A'\subseteq\mathcal D^*$ at
the remote and reference ends. Keep $A'$ empty for the original
deletion convention. Use $Z_{A'}^{(m)}(s)$ for the reference
deletion turn through $m$ instead of $L$. Write
$$
 \begin{aligned}
 C_i(A,A')&=\mathbb E_{t,r}
        e\big(A_i-Z_A(t+2rh)+Z_{A'}^{(m)}(t+ih)\big),\\
 \rho&=\exp(-1/(8\ln2)),\qquad u=\rho q(A\triangle A'),\\
 J(u)&=(1+u^2)/2,\qquad
 K(u)=J(u)+.0036u(1-u)-.063435(1-u)^2 .
 \end{aligned}
$$

**Theorem.** Uniformly over all legal choices and masks,
$$
 \boxed{\begin{aligned}
     |C_i(A,A')|&\le J(u)+o(1) \qquad (i=0,1),\\
     \Re\big((1-\xi)C_0(A,A')+\xi C_1(A,A')\big)
            &\le K(u)+o(1) \qquad (0\le\xi\le.68).
 \end{aligned}}                                                \tag{7}
$$
In particular if $R(A\triangle A')\ge.0055$ the second
bound is below $.8349$ for large scales, hence below the
original true omitted mean. The first bound is below
$.8349$ already at reciprocal mass $.0063$ and above.
Both bounds also hold for any fixed nonzero harmonic of the
displayed turn. The comparison with $\rho$ concerns frequency
one. At the empty masks $K(\rho)<.847372$ still exceeds
$\rho$. The bounds allow exact agreement of the original
intact and omitted phases.

### The ratio on short progressions

Use the paired site functions
$$
   X_1(s)=e(D_L(s)-Z_A(s)),\qquad
   X_2(s)=e(D_\infty(s)-Z_{A'}^{(m)}(s)).
$$
Replacing $D_m$ in the reference by $D_\infty$ costs
$O(1/B)$ uniformly by [Disjoint §2](paired-disjoint.md).
Take $M=\lfloor\sqrt N\rfloor$. For a uniform start $s$
on the original scan, let $\nu_s$ be the empirical law
of $(X_1,X_2)(s+2kh)$ for $0\le k<M$. We claim that for
every fixed nonzero integer $l$
$$
       \mathbb E_s\left|\int (X_1/X_2)^l\,d\nu_s-u\right|
                              =o(1).                           \tag{8}
$$


To prove (8), rebase the start at $t=s-2Nh$ and use
rows $N\le r<N+M$, losing $O(Nh/X)=o(1)$ from the
scan ends. On this shorter interval the joint character
estimate of Small Divisor Masks §9 applies with no
extra smooth modulus beyond $D_y$, $y=10e^{f^*}$.
Here are the details of the change of length.

* The CRT comparison there after fixing $r\bmod D_y$
  has rounding cost $O(D_y/M)$ per prescribed pattern,
  since the step prime is outside the deletion range.
  The bounded-test expansion at $O(B)$ early and late
  slots through $m^6$ has total coefficient cost
  $\exp(O(B^4))$ as in
  [Small Divisor Law §3](paired-intact-small-divisor-law.md).
  Thus the rounding still vanishes. The factorial bounds
  in the independent model do not change.
* The smooth averages in the shared-hit estimates and
  the exponent calculation use the whole interval of
  starts for each fixed row. Its translates have the
  same complete-period error. Hence the disjointness,
  lacunary estimates and variance calculation in Small
  Divisor Masks §§6–9 hold unchanged.
* The late report still predicts
  $e(l(D_L-D_\infty)(t+2rh))$ in mean chord to $o(1)$.
  In the tail estimate of §9 one replaces $B/N$ by $B/M$.
  The physical size variation $O(Nh/X)$ used for
  freezing remains sufficient. By [Poisson §1](paired-poisson.md)
  the mean of this last unit is $\rho+o(1)$ uniformly
  at each start.

The reference mask through $m$ differs from the same
mask through $L$ by $O((me^{f^*})^2 2^{-L})=o(1)$
uniformly. Applying the conditional estimate to the
two masks at powers $l,-l$ against the late unit gives
the factor $q(A\triangle A')$ with $o_{L^1_t}(1)$ error.
This proves (8).


### Passing to the laws of adjacent translates

Take any subsequence on which $u$ converges and denote
its limit by $u_0$. Follow
[Sharp Shifts §2](paired-intact-sharp-shifts.md).
With the reference chosen independently with
$\Pr(i=1)=\xi$, let $\ell=(2r-i)h$ and use $s$
uniform on the cyclic starting scan. Write $+$ and
$-$ for translates by $\ell$ and $-\ell$, respectively.
Pass to a joint weak limit of $\nu_-,\nu_s,\nu_+$.
Each limiting law has ratio distribution
$u_0\delta_1+(1-u_0)d\theta$ almost surely, by (8),
where $d\theta$ is Haar probability.

The three marginal distributions of laws are equal.
They are jointly invariant under simultaneous squaring
pushforward, since each mask unit squares on advancing
$s$ up to $O((me^{f^*})^2 2^{-L})$ and the unmasked
units have vanishing mean chord error by
[Poisson §5](paired-poisson.md). Cyclic end errors are
$o(1)$ since $Nh=o(X)$. Writing $\alpha,\beta$ for
the means of the first and second units within a law,
the limit of $(1-\xi)C_0+\xi C_1$ is
$\mathbb E\alpha_+\overline\beta$. Indeed inserting
independent shifts $2kh,2k'h$ at the two ends changes
$t$ by $2k'h$ and $r$ by $k-k'$, at mean cost
$O(Mh/X+M/N)=o(1)$.

For a fixed reference bound the absolute value by
$\tfrac12\mathbb E(|\alpha|^2+|\beta|^2)$.
By [Sharp Grid §1](paired-grid-sharp.md), with exponent
two and atom mass $u_0$, this is at most $J(u_0)$.
Indeed average the estimate over successive squarings
and use invariance. At $u_0=0$ use orthogonality of
the constant and the ratio in each law.


### Signed comparison

For $\xi\le.68$ use the argument of
[Scan Cap §§2–5](paired-intact-scan-cap.md). We detail why
the atom mass can change here. Let $x,y$ be the moduli
of the two means within the off-atom part of a law, and
write
$$
      D_*= \mathbb E(1-x^2-y^2),\qquad
      \Delta=\mathbb E(x_+-y)^2 .
$$
The estimate there gives
$$
                 D_*+\Delta\ge .24542-.11855 .                 \tag{9}
$$
Its six-squaring inequality uses only the Haar ratio
and stationarity of the off-atom laws. The directed
translate inequality uses only bounded fields on the
finite cyclic scan with the specified shifts. To see
that the required fields exist, replace the off-atom
restriction by a continuous cutoff vanishing at ratio
one and equal to one outside distance $\eta$ from one.
Use the resulting empirical means divided by $1-u_0$
with moduli clipped to $[0,1]$. Their joint laws pass
to the limit for each fixed $\eta$, and then to those
of $x,y$ by bounded convergence as $\eta\downarrow0$.
Thus the two inequalities and the local numerical check
giving (9) are unchanged.

In the expansion of $\Re\mathbb E\alpha_+\overline\beta$
the two atoms cost at most $u_0^2$. The two mixed terms
cost at most $1.0036u_0(1-u_0)$ by Scan Cap §2.
Indeed draw the common unit at each neighboring atom
and rotate the two coordinates off the central atom by
those respective units after translating one mixed
term. This preserves the Haar ratio and simultaneous
squaring invariance. At $u_0=0$ the mixed terms vanish.
The remaining term is at most
$$
       (1-u_0)^2\mathbb E x_+ y
             =(1-u_0)^2(1-D_*-\Delta)/2 .
$$
Adding gives $K(u_0)$ by (9), proving (7).
Every step also works on taking a fixed nonzero power
of both site units, since (8) holds at all fixed
nonzero frequencies.


For the numerical thresholds both $K$ and $J$ are
increasing on $[0,1]$. Use $\rho<.83498888$ from Scan
Cap and $a>3.239$. For the latter,
$$
  \gamma_E\le\sum_{j=1}^{128}\frac1j-7\ln2-\frac1{258}<.5773
$$
by summing
$\ln(1+1/j)-1/(j+1)\ge1/(2(j+1)^2)$ for $j\ge128$.
Now use $.693147<\ln2<.693148$ and the degree-seven
Taylor lower bound for $e^{-.5773}$. At reciprocal
mass at least $w$ use
$u\le .83498888(1-z+z^2/2)$ with $z=3.239w$.
This gives $K(u)<.834884$ at $w=.0055$ and
$J(u)<.834664$ at $w=.0063$.

In particular the signed version of (3) for $F=e(A_0)$
has $\beta_f<.847372$ at every sufficiently large scale,
uniformly over widths, since $K(\rho)<.847372$.
The signed omission prediction at mask $A$
is $\rho q(A)+o(1)$ by
[Mask Orbits §5](paired-intact-mask-orbits.md). The
estimates do not prove a discrepancy at any specific mask.
