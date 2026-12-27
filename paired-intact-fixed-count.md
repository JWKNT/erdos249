# Many separated starts with fixed linear gains at both references

In [Fixed Linear](paired-intact-fixed-linear.md) each signed
gain controls the sum of the two mean row discrepancies and
the variation between remote rows. We obtain this comparison
at many separated starts, with one fixed coefficient throughout
a cell of scales. The count is proportional to the scan length
divided by the distance to the remote rows.

We mark intervals around the successful starts. If too few
intervals suffice, most tests on each spatial progression
still give the periodic model of Fixed Linear. We recover
the same estimates on every residue class needed to compare
neighboring cells. A common lag with zero phase then recovers
a periodic approximation to the complete signal before we
take gap differences. We transfer this approximation through
changes of the base stride by an exact recurrence. This
eliminates the parity obstruction even when starts are missing.
The number of marks near a single unmarked interval then
lets us use the signed comparison there.

An [exact check](experiments/paired_intact_fixed_count.py)
tests the affine cancellation on small proper-divisor tables,
the change of stride, the vanishing at nested lags and the
cyclic correction in §4. The asymptotic estimates below are
independent of these finite tests.

## 1. The trial and the count

Use exactly the family of strict pairs retained in
[Fixed Linear §§2–6](paired-intact-fixed-linear.md#2-the-constrained-count-in-the-fixed-walk-construction).
As in [§1 there](paired-intact-fixed-linear.md#1-the-comparison-and-the-argument-across-scales),
partition each bit range $[2^{m-1},2^m)$ into $10^5$ consecutive
cells with nearly equal numbers of integer scales. Write $X$
for the first scale of the cell and $x$ for any scale in it.
Put
$$
 \begin{gathered}
 P=m/10,\qquad \Pi=\prod_{q\le P}q,\qquad H=2\Pi,\qquad M=m^3,\\
 N=\lfloor x^{.8}\rfloor,\qquad
 L_x=\left\lfloor\log_2\frac{x}{m\exp(\sqrt{\ln m}/4)}\right\rfloor,\\
 I=[2.56X,2.63X]\cap\mathbb Z,\qquad
 D_0=M\lfloor X^{.8}\rfloor,\qquad T=D_0H,\qquad
 W=\lfloor T^2/X\rfloor .
 \end{gathered}
$$
The product is over primes. The interval $I$ lies in the
[disjoint scan](paired-disjoint.md#1-the-statistic) at every
scale of the cell.

A retained pair has centers $n>v$ with gap $F=n-v$.
Use its original two positions, signs, depth and odd pairing
throughout the cell. The legal primes are $M\le p\le2M$
with $p\nmid F+j$ for $|j|\le3m$. Set $h=pH$ and write
$\Delta_b f(t)=f(t+b)-f(t)$, $e(y)=\exp(2\pi\mathrm i y)$
and $\|y\|$ for distance to the nearest integer. With
$\mathbb E_r$ the uniform mean over $N\le r<2N$, put
$$
 \begin{aligned}
 V(a)&=\sum_{\substack{1<d<a,\ d\mid a\\(a/d,\Pi)=1}}\varphi(d),
 & Z_k(t)&=\sum_{j=1}^k2^{-j}\Delta_F V(t+j),
 &D_k(t)&=\Delta_h Z_k(t)
 \end{aligned}
$$
for $k=L_x,m,\infty$. At reference $i=0,1$ use
$$
 \begin{aligned}
 A_{r,i}(t)&=D_{L_x}(t+2rh)-D_m(t+ih),\\
 Y_{r,i}(t)&=D_\infty(t+2rh)-D_\infty(t+ih),
          &U_{r,i}(t)&=A_{r,i}(t)-Y_{r,i}(t),\\
 H_i(t)&=\mathbb E_r\|Y_{r,i}(t)\|,\\
 g_{i,p}(t)&=\mathbb E_r\big(\cos(2\pi U_{r,i}(t))
                                -\cos(2\pi A_{r,i}(t))\big).
 \end{aligned}
$$

For the variation in [Spread §2](paired-intact-spread.md#2-a-stronger-comparison-on-the-intervening-sites)
prescribe for each $z\bmod H$ a probability law $\nu_{p,z}$
on the integers $0\le u\le3h$. Use $\nu_{p,t}$ for the law
at the residue of $t$. For $d_*=(2^H-1)(2^{2H}-1)$ and
$k\bmod d_*$ put
$$
 \begin{aligned}
 U_k(y)&=e(Z_\infty(y)-2^y k/d_*),\\
 G_{p,k}(y,u)&=\operatorname{diam}
     \{U_k(y+aH+u):a\in\mathbb Z,\ a\ge-2p,\ aH+u\le h\},\\
 \mathcal R_p(t)&=\min_k\mathbb E_r
      \sum_{u=0}^{3h}(\mathbf1_{u=0}+\nu_{p,t}(u))
                                      G_{p,k}(t+2rh,u).
 \end{aligned}
$$
The diameter uses chord distance, with value zero for at
most one point.

**Theorem.** Fix $0<\eta,\delta<1$. There is a constant
$c=c_{\eta,\delta}>0$ such that in arbitrarily late cells at
least a $1-\delta$ proportion of the retained pairs have the
following property. For all but at most an $\eta$ fraction
of the pair's legal primes, **at every scale in the cell
and for every prescription** there are at least $cX/T$
starts $t\in I$, at pairwise distances at least $W$, each
satisfying
$$
 \boxed{\displaystyle
          g_{i,p}(t)\ge c\big(H_0(t)+H_1(t)+\mathcal R_p(t)\big),
                          \qquad i=0,1 .}                     \tag{1}
$$
The same pairs and prime sets work throughout the cell.
The starts can depend on the pair, prime, scale and
prescription. The proportion of pairs is taken among
$X^{1+o(1)}$ retained pairs, counting each pair once even
when gaps repeat.

The lower bounds on the count and separation have respective
orders $X^{.2-.1/\ln2+o(1)}$ and $X^{.6+.2/\ln2+o(1)}$.
The two inequalities use all $N$ original rows with their
original weights. By [affine cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation),
$$
  Y_{r,i}(t)\equiv-2^t(2^F-1)(2^h-1)(2^{2rh}-2^{ih})S
           \pmod1,\qquad S=\sum_{a\ge1}2^{-a}\varphi(a).
$$
Thus irrationality of $S$ would make both gains strictly
positive at every counted start. The theorem permits equality
when the discrepancies and variation vanish.

## 2. A periodic model with intervals of marked starts

### Choosing the interval and the primes

Suppose the theorem fails for some $\eta,\delta$. Take
$c_m\downarrow0$ sufficiently slowly that in every sufficiently
late cell at least a $\delta$ fraction of the pairs fail
with $c_m$ in both (1) and the count. Indeed for each $1/j$
all sufficiently late cells must fail, so we can use
increasing bit thresholds for these coefficients.

Fix one such pair. More than an $\eta$ fraction of its
legal primes each admit a scale $x(p)$ and a prescription
where fewer than $c_m X/T$ successful starts can be chosen
with the required separation. Fix these choices, put
$N_p=\lfloor x(p)^{.8}\rfloor$ and take a maximal separated
set of successes for each prime. Mark the intervals of
radius $W$ around its members, intersected with $I$, and
denote their union by $B_p$. These intervals cover every
success at the chosen scale and prescription. Their maximum
number per prime is $b=o(X/T)$.

Keep a fixed positive fraction of these primes with the
same short cutoff $L=L_{x(p)}$, possible since there are at
most two cutoffs. We next choose an interval $J$ of $A_0T$
consecutive starts in the middle quarter of $I$, where
$A_0\to\infty$ is an integer with $A_0\le m$ and
$(1+b)A_0T=o(X)$. Use disjoint intervals of this length
tiling the middle quarter up to a final remainder. Each
marking interval meets at most two tiles since $W=o(T)$,
so the average proportion of primes having any marks in
a tile is $O(bA_0T/X)=o(1)$. Also count all marking
intervals, with their prime multiplicities, meeting the
enlargement of a tile by $10^8mT$ on either side. Each
meets $O(1+m/A_0)$ such enlargements, so their average
count is
$$
               O\big(Mb(1+m/A_0)A_0T/X\big)=o(mM).
$$
By Markov we can choose $J$ with at most $mM$ intervals
meeting this enlargement and only a vanishing proportion
of primes having any marks in $J$ itself.

Discard those primes with marks in $J$. By a bounded
partition into multiplicative intervals, retain a further
fixed positive fraction with
$\max pN_p/\min pN_p\le1.01$. Write $\mathcal P$ for
the resulting family and $D=M\max_{p\in\mathcal P}N_p$.
Thus $DH\asymp T$, $N_p\asymp D/M$ and
$|\mathcal P|\gg_\eta M/\ln M$ by the prime number theorem
and the $O(m^2/\ln m)$ exclusions from legality.
All estimates below are uniform along arbitrary sequences
of these choices.

At every $t\in I\setminus B_p$ a reference witnessing
failure of (1) has actual cosine mean
$C_i^p(t)=\mathbb E_r\cos(2\pi A_{r,i}(t))\ge\rho-o(1)$,
where $\rho=\exp(-1/(8\ln2))$. Indeed the right side of
(1) tends uniformly to zero and the omitted mean is
$\rho+o(1)$ by [Signed Mean §2](paired-intact-signed-mean.md#2-the-remote-mean-and-its-periodic-approximation).
For every integer $1\le d\le2M$ and any starting point $y$
we have
$$
     \#\{j\in\mathbb Z:y+jdH\in B_p\}
          \ll b\big(1+W/(dH)\big)=o(D/d).                   \tag{2}
$$
Here $bd/D=o(1)$ by the power bounds above and
$bW/(DH)\ll bT/X=o(1)$.

### The model on the full progression

Let $z=e(Z_\infty)$ and $w=e(Z_L-Z_\infty)$, common
throughout the family. Put $t_j=t+jH$ and
$f_p(y)=z(y+pH)/z(y)$. Work on arbitrary fixed strict
concentric interiors of $I$, using slightly larger ones
for intermediate estimates. First we have, for each
fixed $A>0$,
$$
 \sup_{|v|\le AD,\ v\ {\rm even}}
 \mathbb E_{p\in\mathcal P,\ |j|\le AD}
            |f_p(t_{j+v})-f_p(t_j)|^2=o(1)
$$
uniformly in the interior root $t$. This is (4) of
[Model](paired-intact-model.md#1-local-shift-invariance-and-a-genuine-periodic-model).
We verify its use with both the marks and the varying row counts.

If the estimate fails, a positive fraction of the primes
contributes a fixed positive amount at the same root and
shift. Bin those primes by $N_p$ in $O(\ln M)$ intervals of
relative width $O(1/\ln M)$. One bin has $M^{1-o(1)}$
primes. At a representative scale in that bin every remote
mean changes by $O(1/\ln M)$ by the symmetric difference
of the row intervals. Its cutoff is unchanged. We may
therefore use the localized argument of
[Many §8](paired-intact-many.md#8-localization-to-one-initial-residue-modulo-the-full-primorial)
through its weighted (18) and the difference argument.
Indeed at every fixed ordinary time offset, condition on
the primes and all translations other than the initial
exponentially distributed spatial index. Its largest atom
is $O(1/D)$, so (2) with $d=1$ makes the exceptional
probability $o(1)$ at the initial and remote blocks and
each of their finitely many translates. The boundary tails
are negligible since $DH=o(X)$. Thus the closed support
constraints and the nonnegative limiting mean excesses in
that argument hold at each fixed offset, hence jointly at
the countably many offsets in the limit. The translation
density ratios are unchanged. This gives the estimate for
the bin, since its spatial length is comparable with $D$
and the argument allows any fixed enlargement. This is
a contradiction.

Now use (5)–(8) of Model with the full family
$\mathcal P$, as in [Fixed Linear §7](paired-intact-fixed-linear.md#7-models-and-rational-approximations-at-prime-dependent-scales).
These steps use only the preceding mean square estimate,
the prime multiplier bound and exact identities on $z$.
They give a single $k\bmod d_*$ with
$$
 \begin{gathered}
 Z^*(y)=e(2^yk/d_*),\qquad U(y)=z(y)/Z^*(y),\qquad U_j=U(t_j),\\
 F_p(y)=Z^*(y+pH)/Z^*(y),\qquad
 x_p(y)=U(y+pH)/U(y),\qquad l_p=|1-x_p|,\\
 \xi_F=k/(2^H+1)\pmod1,\qquad \Xi(y)=e(2^y\xi_F),
 \end{gathered}
$$
such that uniformly on the interiors, for every fixed $A>0$,
$$
              \sup_{|v|\le20M}\mathbb E_{|j|\le AD}
                               |U_{j+v}-U_j|^2=o(1).
$$
Here $U=U_k$ in the variation of §1. The model identities
are $F_p(y+2H)=F_p(y)$,
$F_p(y+pH)=\Xi(y)F_p(y)$ and
$\Xi(y+H)=\overline{\Xi(y)}$.

### Every residue class

We claim the stronger estimate
$$
 \boxed{\displaystyle
   \sup_{\substack{1\le d\le2M,\ 0\le a<d\\ |v|\le2M}}
       \mathbb E_{\substack{|j|\le AD\\ j\equiv a\bmod d}}
                    |U_{j+v}-U_j|^2=o(1).}                     \tag{3}
$$
In particular $v$ need not preserve the class. Write
$\mathcal A_p f(y)=\mathbb E_{N_p\le r<2N_p} f(y+2rpH)$
and $M^p(y)=\mathcal A_p e(D_L)(y)$, using the indicated
prime's step in $D_L$. For each $q\in\mathcal P$, the
full progression estimate gives
$$
        \mathbb E_{|j|\le AD}|M^q(t_j)-\rho F_q(t_j)|^2=o(1).
$$
Indeed each remote term has complete factor
$F_q(t_j)x_q(t_{j+2rq})$. Replace $x_q$ by one in mean
square on an enlarged segment and use the uniform omitted
mean at the actual scale $x(q)$ of the prime. Sliding by
$2q$ indices changes $M^q$ by at most $2/N_q$ and leaves
$F_q$ unchanged. A fixed excursion on either parity of
a class modulo $q$ therefore costs $\gg N_q$ sites on
a slightly enlarged segment. Since $qN_q\asymp D$,
outside $o(q)$ classes modulo $q$ we have
$M^q(t_j)=\rho F_q(t_j)+o(1)$ uniformly. Take the tolerance
tending to zero slowly and use this on enlarged segments
as needed.

Fix $d,a,v$ in (3) and sample $j$ uniformly on the indicated
class. For $q\in\mathcal P$ with $q\nmid d$ the residue of $j$
modulo $q$ is uniform up to total variation $O(qd/D)=o(1)$,
also after any fixed translation of the index.
The marks for $q$ at the translated sites cost $o(1)$
by (2). Apply [Sparse §1](paired-intact-sparse.md#1-filling-a-class-with-sparse-exceptions)
at the two starts $t_{j-q},t_j$. Outside a vanishing
fraction of the sampled indices the witnessing references
give respectively
$$
 \begin{array}{ll}
 x_q(t_{j-q})=1+o(1)&\text{or }\Xi(t_{j-q})x_q(t_j)=1+o(1),\\
 x_q(t_j)=1+o(1)&\text{or }\Xi(t_j)x_q(t_{j+q})=1+o(1).
 \end{array}
$$
This uses the uniform $o(1)$ reference tail and the remote
approximation on the good classes. If both second options
are used, their parity factors cancel on multiplication.
Thus one of the three moves by $-q,q,2q$ preserves $U_j$
to $o(1)$.

Choose two primes $q,q'$ independently from $\mathcal P$
excluding divisors of $d$, a loss of at most one prime.
For both initial indices $j,j+v$ use the first move with
$q$ and a second move with $q'$ at all three possible
destinations. For fixed primes each translated index still
runs over one class modulo $d$. The preceding estimates,
the union bound and Markov show that for all but $o(1)$
of the sampled $j$, a proportion $1-o(1)$ of the prime
pairs allows both walks. All their endpoints lie in
$\mathcal B_j=[j-10M,j+10M]\cap\mathbb Z$.

From each initial index these walks reach $\gg_\eta M$
distinct endpoints. Indeed
for any fixed $s,s'\in\{-1,1,2\}$ the squared atom masses
of $sq+s'q'$ sum to $O_\eta(1/M)$ by the
[prime collision bound](paired-intact-model.md#3-filling-every-omitted-class-using-two-other-primes).
Apply Cauchy to the two scaled prime difference laws
as in Sparse §1. Adaptive choices are dominated by the
sum of these nine laws, so Cauchy gives the endpoint count.
On the other hand the pairwise mean square oscillation
of $U$ in $\mathcal B_j$ is $o(1)$ on average over the sampled $j$.
Before counting multiplicity the sum over all ordered
pairs is $o(DM)$ by the full progression bound through
shifts $20M$. Each pair belongs to $O(M/d)$ such blocks.
Divide by $\asymp(D/d)M^2$ to obtain the assertion.
Since positive fractions of the block are within $o(1)$
of $U_j$ and $U_{j+v}$ respectively, this proves (3).

Finally the actual remote indices $2rp$ form a positive
fraction of the class $0\bmod p$ in $|j|\le10D$.
By (3) with $d=p$, $v=p$, the mean square cost of
replacing $x_p(t_{2rp})$ by one is $o(1)$. The uniform omitted mean now gives the
pointwise estimate for the true finite remote mean. With the original
row interval of each prime we have, uniformly for
$p\in\mathcal P$ and all interior roots $t$,
$$
               M^p(t)=\mathcal A_p e(D_L)(t)
                         =\rho F_p(t)+o(1).                    \tag{4}
$$

## 3. A common lag with zero phase

For $1\le u\le 2M$ put
$$
     B_u(t)=e\big(-2^t(2^{uH}-1)^2 S\big),\qquad
     \epsilon_u=\mathbf1_{\{u\ {\rm odd}\}} .
$$
For every fixed $A>0$ and even $2\le d\le2M$ we have
$$
 \mathbb E_{|j|\le AD/d}
  \big|B_u(t+jdH+F)/B_u(t+jdH)-e(2^t\epsilon_u\xi_F)\big|^2
                   =o(1).                                    \tag{5}
$$
Indeed the ratio is $e(\Delta_{uH}^2 Z_\infty(t+jdH))$
by the affine cancellation in Fixed Linear §7. The normalized
vertex contributes $1+o(1)$ in mean square by (3), first
at $jd$ and then at $jd+u$, with shift $u$ on a slightly
larger segment. The model contributes the displayed constant,
since $2^H\equiv-1$ modulo the order of $\xi_F$ and
$$
     (1+2^H+\cdots+2^{(u-1)H})^2\xi_F
                  =\epsilon_u\xi_F\pmod1 .
$$

Recall the arithmetic input from Fixed Linear §1. Set
$Y=(\ln\ln X)^{a_0}$ with the fixed exponent of that
construction, and
$$
     Q=12\operatorname{lcm}
       (1,\ldots,\lfloor\sqrt{\ln((m+1)\ln2)}\rfloor).
$$
The failing gaps are at most $CX/Y$, and every multiple of
$a=D_{\rm c}Q$ through $CX/Y$ is a signed sum of a bounded
number of failing gaps. The positive integer $D_{\rm c}$
is fixed in terms of $\delta$, by the sumset assertion and
the bounded diameter argument there. We have $a=m^{o(1)}$.

The exact addition argument of Fixed Linear §1 applies.
In detail take adjacent cells, with $H'=sH$ where $s=1$
or a single odd prime $O(m)$. Use (5) with $u=s,d=2s$
in the earlier cell and $u=1,d=2$ in the later one.
The function being differenced is identical, as is the
physical progression. For a single list, take the largest
required radius in the index $j$ and cover by translates of
the shorter lists with bounded overlap. The physical radii
are $O(\max(DH,D'H'))=o(X)$, all roots lie in a common
interior and the targets stay constant along the progression.
The same procedure works within one cell.

Telescope along a bounded closed walk of signed gaps in
these cells. All partial sums are $O_\delta(X/Y)=o(X)$.
The resulting model product is $1+o(1)$ for every root
$t$ in a common interval of length $\gg X$. It is a doubling
orbit of period dividing $2H'$, so is exactly one. Indeed a
nontrivial periodic orbit attains centered norm at least $1/3$
in turns. Reversing a walk therefore proves that each lag
represented by a bounded walk has a well-defined scalar,
agreeing across neighboring cells on common lags. As in
Fixed Linear, concatenation gives
$$
             \xi_{v+w}=\xi_v+2^v\xi_w\pmod1
$$
when all three lags have bounded representations. This uses
inverse doubling on the odd-order group for negative shifts.
By choosing fresh bounded representations at each application
one can iterate the exact rule for all multiples in range.

In fact $\xi_a=0$ in every sufficiently late cell. Fix
a first late cell, with lag $a_1$ and order $r$ of its
scalar. The successive lags are nested by divisibility
and the next is always within the preceding sum range.
Thus in each later cell
$$
             \xi_a=\frac{2^a-1}{2^{a_1}-1}\xi_{a_1}\pmod1.
$$
The odd integer $r(2^{a_1}-1)$ eventually divides $2^a-1$
because $Q$ eventually contains every fixed factor, in
particular the order of two modulo that integer. This
proves the assertion. It gives zero at every available
multiple of $a$.

## 4. Recovering the phase before taking gap differences

### Concentration

Use $D_0$ from §1 to make averaging ranges independent
of the failing gap. For any $u$ in (5), any multiple
$d\le2M$ of $2a$ and any multiple $v$ of $a$ with
$|v|\le CX/Y$, we now have
$$
 \mathbb E_{|j|\le A D_0/d}
       |B_u(t+jdH+v)-B_u(t+jdH)|^2=o(1).                      \tag{6}
$$
Telescope (5) along one of the bounded representations
of $v$, using the same $u,d$ and translated roots. Its
model product is $e(2^t\epsilon_u\xi_v)=1$. The estimate is
uniform in these choices, including $v$ and the interior
root. All the finitely many estimates used per walk
remain valid with $D_0$ since $D\asymp D_0$.

Form
$$
        b_u(t)=\frac1V\sum_{j=1}^V B_u(t+ja),
        \qquad V=\lfloor CX/(Ya)\rfloor .
$$
For $|j|\le AD_0/d$, the two averaging lists for
$b_u(t+jdH)$ and $b_u(t)$ differ at a proportion
$O_A(T/(Va))=o(1)$ of their sites, because $a\mid d$.
Thus (6) and Jensen's inequality give
$$
   \mathbb E_{|j|\le AD_0/d}|B_u(t+jdH)-b_u(t)|^2=o(1).
$$
In particular $|b_u(t)|=1+o(1)$ uniformly. Also
$b_u(t+a)=b_u(t)+O(1/V)$ by translation and
$b_u(t+1)=b_u(t)^2+o(1)$ by applying this concentration
at consecutive roots and using exact squaring for $B_u$.

Normalize $b_u$ to unit modulus. Take any $a$ consecutive
values and close them cyclically. Writing $\theta_j$ for
their arguments in turns, the centered errors
$\delta_j=\theta_{j+1}-2\theta_j\bmod1$ are uniformly
$o(1)$, including at the seam. Add
$\sum_{v\ge0}2^{-v-1}\delta_{j+v}$ to $\theta_j$ with
cyclic indexing. This gives an exact periodic doubling
orbit within $o(1)$ of all the observed values. The fits
on adjacent windows agree to $o(1)$ throughout a full
period by the approximate shift relation at $a$. Their
quotient is therefore exactly one. Sliding the window gives
a single $\beta_u$ of order dividing $2^a-1$ with
$b_u(t)=e(2^t\beta_u)+o(1)$ throughout any slightly smaller
interior. Here the odd order allows indexing the orbit
from time zero.

We obtain for every admissible $d$ the same approximation
$$
   \mathbb E_{|j|\le AD_0/d}
          |B_u(t+jdH)-e(2^t\beta_u)|^2=o(1).                  \tag{7}
$$
Apply (7) with $u=1$ at $t,t+F$ and compare with (5).
The two model ratios agree to $o(1)$ over an interval
of length $\gg X$ and have common period $2aH=o(X)$.
This gives
$$
                        \xi_F=(2^F-1)\beta_1\pmod1.            \tag{8}
$$

### A recurrence across base strides

Set $B_0=1$, $\beta_0=0$. To change $H$ without accumulating
errors, put $P_u(x)=(x^u-1)^2$. The polynomial identity
$$
       P_{u+1}+xP_{u-1}=(1+x)P_u+x^{2u-1}(1+x)P_1
                  \qquad(u\ge1)
$$
at $x=2^H$ gives
$$
 B_{u+1}(t)B_{u-1}(t+H)
   =B_u(t)B_u(t+H)B_1(t+(2u-1)H)B_1(t+2uH).
$$
For $1\le u<2M$ apply (7) with $d=2a$ to the six factors
on the same list.
The resulting ratio of model products at the root is
$1+o(1)$ throughout an interval of length $\gg X$. Its
period divides $a$, so the model identity is exact.
Consequently the $\beta_u$ satisfy the same linear recurrence
as the $P_u$ modulo one. Induction now gives
$$
               \beta_u=(1+x+\cdots+x^{u-1})^2\beta_1\pmod1
                   \qquad(1\le u\le2M).                       \tag{9}
$$
This induction uses only exact identities.

Use primes on symbols in the next cell, so $H'=sH$ as
before. In (7) use $u=s,d=2sa'$ in the earlier cell
and $u'=1,d'=2a'$ in the next. These choices are admissible
since $a\mid a'$, $a'=m^{o(1)}$ and $s=O(m)$. The physical
strides coincide. Compare the true functions $B_s=B'_1$
on a common list as in §3. Translating the shorter lists
leaves the model targets fixed since each period divides
the common stride. We obtain $e(2^t(\beta_s-\beta'_1))=1+o(1)$
on a common interval of length $\gg X$. The period divides
$a'$, so $\beta'_1=\beta_s\bmod1$ exactly.

By (9) the orders of $\beta_1$ form a divisibility chain
and in particular are bounded on the whole tail of cells.
They are odd. Every legal gap $F$ is eventually divisible
by the order of two modulo any one of these finitely many
orders greater than one. Thus (8) gives $\xi_F=0$ at every
failure in all sufficiently late cells. This includes gaps
outside the subgroup $a\mathbb Z$.

## 5. A preliminary estimate allowing marked starts

We now have $\Xi\equiv1$. We first allow all the marks in
the enlargement of $J$ and obtain a small mean chord length
on $J$. This will suffice for a single application of the
local comparison inside $J$ itself.

### The inequality at an unmarked start

Fix one failing pair and the choices of §2. Average uniformly
over $p\in\mathcal P$, writing $h=pH$ and keeping the actual
$N_p\le r<2N_p$ in $\mathcal A_p$. With $U=U_k$, $x_p,l_p,w$
as in §2, use the notation of
[Fixed Linear §7](paired-intact-fixed-linear.md#7-models-and-rational-approximations-at-prime-dependent-scales)
and put
$$
 \begin{gathered}
  d_p(y)=l_p(y)^2/2,\qquad w_p(y)=w(y+h)/w(y),\qquad
  u_0(y)=\min(1,|1-w(y)|),\\
  E_p(y)=2(u_0(y)+u_0(y+h))l_p(y).
 \end{gathered}
$$
For each chosen prescription put
$$
 F_p^{\rm var}(y)=\sum_{u=0}^{3h}
     (\mathbf1_{u=0}+\nu_{p,y}(u))G_{p,k}(y,u).
$$
Then $\mathcal R_p\le\mathcal A_p F_p^{\rm var}$ since
the prescriptions have period $H$.

At every interior start $t$ unmarked for $p$, we have
$$
 \begin{aligned}
 \min(l_p(t),l_p(t+h))&=o(1),\\
 \mathcal A_p(d_p-E_p)(t)
 &\le o(1)\big(\mathcal A_p(l_p+F_p^{\rm var})(t)
                          +l_p(t)+l_p(t+h)\big).
 \end{aligned}                                                   \tag{10}
$$
Indeed, the reference $i$ witnessing failure of (1) has
cosine mean at least $\rho-o(1)$. By (4), the reference
tail bound and trivial parity, $Q_i=\overline{x_p(t+ih)}=1+o(1)$.
For the second line use Fixed Linear (12). More explicitly,
with $T_i=D_\infty(t+ih)-D_m(t+ih)$,
$W_p=\mathcal A_p w_p$ and $\Gamma_p=\mathcal A_p(w_p(x_p-1))$,
$$
 -g_{i,p}=\Re\big(e(T_i)Q_i\Gamma_p+
                            e(T_i)W_p(Q_i-1)\big).
$$
The second term contributes at most $o(1)l_p(t+ih)$ since
$W_p=\rho+o(1)$ and $T_i=o(1)$. Also
$|\Gamma_p|\le\mathcal A_p l_p$ and
$-\Re\Gamma_p\ge\mathcal A_p(d_p-E_p)$. For either reference
$e(Y_{r,i}(t))=x_p(t+2rh)Q_i$, so
$$
       H_0+H_1\ll\mathcal A_p l_p+l_p(t)+l_p(t+h).
$$
This proves (10) with a uniform vanishing coefficient. At a
marked start we can add an absolute constant to the second line.

### The weighted comparison

For $t_0\in J$ set $y=t_0+jH+s$. Use the time weights
$\omega$ of [Spread §4](paired-intact-spread.md#4-summing-future-observations)
at $t_0$, formed with the prime average of the prescriptions.
They satisfy $\omega(0)\ge1$, $\sum_{s\ge0}\omega(s)=400$ and
$$
 \omega(s)\le e^{.01}\omega(s+1),\qquad
 \sum_{s=0}^v\omega(s)\mathbb E_p\nu_{p,t_0+s}(v-s)
                                         \le400\omega(v).
$$
Take $S_0=6m^2MH$. The mass above $S_0/2$ is
$O(e^{-c_1m^2})$ for some $c_1>0$, by the geometric tail
and maximum jump $6MH$. For a spatial weight $\psi(j)$ of
finite support write
$$
       [f_p]=\sum_j\sum_{s=0}^{S_0}
                 \psi(j)\omega(s)\mathbb E_p f_p(y),\qquad
       \mathcal L=[l_p].
$$
First use $\psi(j)=e^{-.0001|j|/D}$ on $|j|\le10^6mD$ and zero
elsewhere. All sites used, including translations and block
enlargements, fit in the $10^8mT$ enlargement of $J$ inside
the controlled interior of $I$. Here $DH/T$ is between one
and two for large scales and $mT=o(X)$. End strips of any
fixed width in units of $D$ cost $O(D e^{-90m})$.

Put $\mathcal E=mM(M+W/H)$. For each fixed $s$ tile the
spatial indices by blocks of $M$ sites. Call a block
exceptional if its enlargement by $20M$ indices on either
side meets any mark of any retained prime. Each of the at
most $mM$ marking intervals in the enlargement of $J$
meets consecutive indices on this list and so accounts
for $O(M+W/H)$ sites in exceptional blocks. Since the time
weights have bounded sum, the entire weighted mass of these
blocks is $O(\mathcal E)$.

We claim
$$
 \begin{aligned}
   {[d_p]}&\ge .49\mathcal L-o(1),\\
   {[E_p]}&\le .32\mathcal L+O_\eta(\mathcal E)+o(1),\\
   {[F_p^{\rm var}]}&\ll_\eta\mathcal L+\mathcal E+o(1).
 \end{aligned}                                                  \tag{11}
$$
We detail how the marks enter the estimates of
[Signed Mean §§5–6](paired-intact-signed-mean.md#5-controlling-short-intervals)
and [Spread §§3–4](paired-intact-spread.md#3-a-local-diameter-estimate).

* Exact doubling $x_p(y+1)=x_p(y)^2$ gives
  $2l_p(y)-l_p(y+1)\le l_p(y)^2$. The forward weight
  ratio gives the first line since $(2-e^{.01})/2>.49$.
  As in Signed Mean (15), the contribution to $\mathcal L$
  from chords of length at most a small fixed $\theta$ is
  $O(\theta^{1-.01/\ln2})\mathcal L+o(1)$, by advancing
  $\lfloor\log_2(1/(4\theta))\rfloor$ ordinary times.
  Both estimates lose only terminal layers in $s$.
* A nonexceptional block with either incident chord
  $l_p(y)$ or $l_p(y-h)$ above $\theta$ somewhere costs
  $\gg_{\eta,\theta}M$ in the sum of $\mathbb E_p d_p$
  on an enlargement by $O_{\eta,\theta}(M)$ sites, by
  Signed Mean (13). The same holds by Spread (3) if
  $G_*(y)=\operatorname{diam}\{U(y+aH):a\in\mathbb Z,\ |a|\le4M\}$
  reaches $.4$. Indeed a move by $\pm q$ from index $j$
  uses the first line of (10) at index $j-q$. Two moves
  require sources at most $4M$ indices away from the
  initial vertex. The $20M$ margin covers these sources
  for both estimates. The longer taper in the Parseval
  argument uses no witnesses. By bounded overlap,
  $d_p\le l_p$ and relative weight variation $o(1)$ on
  the enlarged blocks, the weighted mass of these blocks
  is $O_{\eta,\theta}(\mathcal L)+o(1)$.
* Translate the second endpoint in $[E_p]$ by $p$ indices.
  The resulting expression is
  $2[u_0(y)(l_p(y)+l_p(y-h))]+o(\mathcal L)+o(1)$.
  On nonexceptional blocks active at threshold $\theta$,
  replace the two chords by $|U(y+h)-U(y-h)|$ with error
  $o(1)$ per site by (10) at $y-h$. Apply Signed Mean (12)
  on the whole block and reverse the replacement. Its
  local omission estimate uses the common $w$ and only
  the size and range of the retained prime family.
  The active contribution is at most
  $(4\cdot .076+o(1))\mathcal L+o(1)$ by the block bound.
  On inactive blocks use the small-chord estimate, also
  after translating the second chord. Take $\theta$ small
  and charge exceptional blocks in full to obtain $.32$.
* The mass of sites with $G_*\ge .4$ is
  $O_\eta(\mathcal L+\mathcal E)+o(1)$. Advance a diameter
  chord to its first such threshold as in Spread (5).
  A delay of $v$ costs a factor $O(2^{-v}e^{.01v})$,
  summable over $v$, so $[G_*]$ has the same bound.
  Since $G_{p,k}(y,u)\le G_*(y+u)$, the last expression
  is independent of the prime at fixed $y,u$. The incoming
  weight inequality for $\omega$ now proves the last line
  of (11). The terms beyond $S_0$ and the chords never
  reaching the threshold cost $O(D e^{-c_2m^2})$ for some
  $c_2>0$.

Sum the second line of (10) in these brackets. The direct
charge for marked sources is $O(\mathcal E)$. Each remote
shift is by $2rp\le8D$ indices, with weight ratio between
$e^{-.0008}$ and $e^{.0008}$ off the end strips. Hence
$$
     e^{-.0008}[d_p]\le e^{.0008}[E_p]+o(\mathcal L)
                              +O_\eta(\mathcal E)+o(1).
$$
Since $.49e^{-.0008}>.32e^{.0008}$, (11) gives
$\mathcal L\ll_\eta 1+\mathcal E$. Fix $\sigma=.005$.
Keeping just $s=0$ and varying $t_0$ in $J$ yields
$$
  \Delta(J):=\sup_{t_0\in J}\frac1D
        \sum_{|j|\le\sigma D/2}\mathbb E_p l_p(t_0+jH)
         \ll_\eta\frac{1+mM(M+W/H)}D=o(m^{-2}).                 \tag{12}
$$
Indeed $W/(DH)\ll T/X$ saves a fixed power of $X$.

## 6. One local improvement and the last row

Use [Local Gain §3](paired-intact-local-gain.md#3-a-local-improvement-step)
and [Spread §§4–5](paired-intact-spread.md#4-summing-future-observations)
inside the unmarked interval $J$. The initial indicator of
Local Gain is identically one, with $\kappa=1$, $e_0=0$,
and we take $A=3m$ immediately since $A^2\Delta(J)=o(1)$.
We give the weight details for unequal row counts.

Take $t_0$ in the middle half $J'$ of $J$, and keep the
same $y=t_0+jH+s$, $\omega$ and $S_0$ as in §5. Set
$a=-12.5D$, $a'=12.5D$ and $P_p=N_p p$. Use the source
and receiving intervals of spatial indices
$$
  \mathcal S_p=[a-2P_p-\sigma D,a'-4P_p+\sigma D],
        \qquad \mathcal B=[a-\sigma D,a'+\sigma D].
$$
All source shifts by $2rp$ land in $\mathcal B$. The
ranges, all block enlargements and time advances used below
fit in $J$ since $|J|/(DH)\to\infty$ and $S_0=o(DH)$.
At a source $t$ keep the indicator $\mathcal C_p(t)$ of
$$
      l_p(t+v),\ l_p(t+h+v)\le .4\qquad (0\le v\le A).
$$
There $l_p(t)+l_p(t+h)\ll2^{-A}$ by real doubling of the
small lifted arguments. For fixed $j\in\mathcal B,s,p$
the fraction of all rows with $j-2rp\in\mathcal S_p$
and $\mathcal C_p(y-2rh)=0$ is $O_\eta(A\Delta(J))$. Indeed at
each $v$ both chords are incident at $y+v-(2r-1)h$ and
at most one such vertex per block of $M$ indices occurs
as $r$ varies. The active block estimate of §5 and bounded
overlap give $O_\eta(D\Delta(J)/M)$ such blocks, covering
the enlarged range by $O(1/\sigma)$ density intervals from
(12). Divide by $N_p\asymp D/M$ and sum over $v$.

Let $\lambda=2A/(\sigma D)$ and write
$$
 \begin{aligned}
 \chi_p(j)&=\exp(-\lambda\operatorname{dist}
                       (j,[a-2P_p,a'-4P_p])),\\
 \psi_p(j)&=\frac{1}{2P_p}\int_0^{2P_p}
            \exp(-\lambda\operatorname{dist}
                         (j-u,[a,a'-2P_p]))\,du .
 \end{aligned}
$$
Use $\psi=\psi_p$ for the smallest $P_p$, restricted to
$\mathcal B$, in the brackets of §5. On $\mathcal B$
we have $\psi/1.01\le \psi_p\le\psi$ by the band choice. Indeed
on the left half only the left endpoint matters in the
integral and the integrand decreases weakly in $u$. Use
reflection on the right half. Uniformly on $\mathcal B$,
$$
 .97 \psi(j)-e^{-2A}\le
 \mathbb E_r \mathbf1_{\mathcal S_p}(j-2rp)\chi_p(j-2rp)\mathcal C_p(y-2rh)
                  \le 1.01 \psi(j).                              \tag{13}
$$
Before both restrictions this is the Riemann sum for
$\psi_p(j)$ with relative error $O_\sigma(A/N_p)$. The maximum
term is $O_\sigma(A \psi_p(j))$ by integrating within distance
$1/\lambda$ of a maximizer. Thus the relative deletion cost
within the source interval is $O_\eta(A^2\Delta(J))=o(1)$.
Outside the source interval the weight is at most $e^{-2A}$.

The estimates (11) now apply to these brackets with no
exceptional blocks and additive errors $O_\eta(D e^{-A})$.
Indeed $\psi$ varies by a relative $o(1)$ over any fixed
multiple of $M$ indices away from the cut, and the strips
of that width at the ends of $\mathcal B$ have weight
$\le e^{-A}$. The time tail remains $O(D e^{-c_2m^2})$.
Sum (10) over the sources with weights
$\chi_p(j)\omega(s)\mathcal C_p(y)$ and average over $p$. The local
terms cost $O(D2^{-A})$. Change variables in each remote
term and use (13) on the nonnegative quantities separately.
The absolute incoming error costs $O(D e^{-2A})$. Thus
$$
       .97[d_p]\le 1.01[E_p]+o(\mathcal L)+O_\eta(D2^{-A}).
$$
Since $.97\cdot.49>1.01\cdot.32$, and $\psi=1$ on
$|j|\le\sigma D/2$, the $s=0$ layer gives
$$
                 D\Delta(J')\ll_\eta D2^{-3m}=o(1).           \tag{14}
$$
A chord bounded away from zero anywhere in the middle
quarter of $J$ would cost $\gg M$ in the sum defining
$D\Delta(J')$ by Signed Mean (13). Hence $x_p=1+o(1)$
uniformly there for every retained prime.

### The final comparison

Apply [Spread §6](paired-intact-spread.md#6-the-last-row-controls-the-extra-cost)
on this last interval. Its proof uses two distinct retained
primes to express a shift by $H$ by a Bézout path of
$O(M)$ signed steps with displacement $O(M^2H)=o(T)$.
The small centered arguments of $x_p$ double without wrapping,
so they are exponentially small in $|J|$ on a smaller interior.
The same holds for $U(t+H)/U(t)$ by the path. Telescoping
these ratios between the endpoints in each diameter gives
$\mathcal R_p(t)\ll H_0(t)$ on a further interior of length
$\gg |J|$, using the upper endpoint restriction $aH+u\le h$
in the diameter. This holds for each actual row count.

Fix one retained prime. With $v(t)$ the centered argument
of $x_p(t)$ in turns and $R=2N_p-1$, trivial parity gives
$$
      Y_{r,i}(t)\equiv a_{r,i}(t)
           =(2^{2rh}-2^{ih})v(t)\pmod1 .
$$
All these lifts are exponentially small on the working
interior, have a common sign and satisfy
$|a_{r,0}|/2\le |a_{r,1}|\le |a_{r,0}|$. In particular
$H_1\le H_0$. By [Signed Mean §7](paired-intact-signed-mean.md#7-both-gains-at-one-start),
on a progression of $N_p$ starts of stride $2h$ there
is a start where the last-row omitted sines at both
references have the common sign and magnitude greater
than $.1$. Use either sign when the lifts vanish. The
progression fits since $2N_ph\le4DH=o(|J|)$. At this start
$$
 N_p g_{i,p}=2\pi a_{R,i}\sin(2\pi U_{R,i})
            +O(2^{-2h}|a_{R,i}|+|a_{R,i}|^2).
$$
The preceding rows form a geometric tail, so both gains
are $\gg |a_{R,0}|/N_p\gg H_0$. Together with the bounds
on $H_1$ and $\mathcal R_p$ this gives (1) for the proposed
coefficients tending to zero. It also gives (1) when
$H_0=0$, since all terms then vanish. The start lies in
$J$, where no retained prime has a success. This contradiction
proves the theorem.
