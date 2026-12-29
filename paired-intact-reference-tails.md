# Simultaneous comparison through long finite reference tails

One start works for both **true** omissions and for many finite
reference tails, including no reference tail at all. Every finite
comparison has a strictly positive margin. The true comparison
retains a linear gain in the phase discrepancy. On unbounded
windows of scales it also has a discrete margin whenever either
discrepancy is nonzero.

All statements use the original odd pairing at frequency one.
Neither actual list changes. The remote omission is exact even
in the finite tests.

## 1. Statement

Use the [original trial](paired-disjoint.md#1-the-statistic) at
scale $X$, with legal strict gap $G$, $m=1+\lfloor\log_2X\rfloor$,
$B=\ln m$, $U=\sqrt B$, $b=\ln2$,
$P=m/10$, $\Pi=\prod_{q\le P}q$, $M=m^3$, $h_0=2\Pi$,
$h=p h_0$ for a legal prime $p\in[M,2M]$,
$N=\lfloor X^{.8}\rfloor$ and
$L=\lfloor\log_2(X/(m e^{U/4}))\rfloor$. Here and below
$q$ ranges over primes. Use the full consecutive scan of physical
starts $t=3n-3+j$ there and every row $N\le r<2N$ with uniform
weight. Write $e(y)=\exp(2\pi\mathrm i y)$,
$\Delta_a f(t)=f(t+a)-f(t)$ and
$$
 \begin{aligned}
 V(z)&=\sum_{\substack{1<d<z,\ d\mid z\\(z/d,\Pi)=1}}\varphi(d),
 &D_k(t)&=\Delta_h\Delta_G\sum_{j=1}^k2^{-j}V(t+j),\\
 x&=t+2rh,&A_i&=D_L(x)-D_m(t+ih),\\
 C_i&=\Re\mathbb E_r e(A_i),&
 H_i&=\mathbb E_r\|D_\infty(x)-D_\infty(t+ih)\|,\quad i=0,1 .
 \end{aligned}
$$
The norm is distance to the nearest integer. For an extra
length $d\ge0$, allowing infinity, put
$$
 \begin{aligned}
 W_p(t)&=\mathbb E_r e(D_L(x)-D_\infty(x)),\\
 T_{i,d}&=D_{m+d}(t+ih)-D_m(t+ih),\qquad T_i=T_{i,\infty},\\
 O_{i,d}&=\Re(e(T_{i,d})W_p(t)).
 \end{aligned}
$$
Thus $O_{i,\infty}-C_i$ is the original signed gain.

For $\mathcal D\subseteq[0,2m]\cap\mathbb Z$ count the slots
$$
 s(\mathcal D)=\left|\bigcup_{d\in\mathcal D}
             \{d+1,\ldots,d+\lceil20B\rceil\}\right|.
$$
Allow every menu with $s(\mathcal D)\le m^{.25}$. Allow also
$s(\mathcal D)\le c_*m/U$, for a sufficiently small absolute
$c_*>0$, when
$$
  \sum_{\substack{m e^U\le q\le m e^{1.5U}\\
                  q\mid G+j\ \text{for some }|j|\le3m}}1/q
                          \le .1/U.                             \tag{1}
$$
This includes all but $o(1)$ of the strict pairs of
[Pair Law](paired-intact-pair-law.md), by §4 below.
In particular the menu can be a full interval of comparable
length beginning at zero or at any prescribed later cutoff
within range.

**Theorem.** Fix $a>\sqrt{2\ln2}$ and $0<\eta<1$.
There is $c>0$ such that, with
$$
  \mu=\frac Bm e^{-a\sqrt{\ln B}},\qquad
  Z_0=c H_0,\qquad Z_1=c(H_0+H_1^2)+\mu H_1 ,
$$
at every sufficiently large scale and every legal gap, at least
a $1-\eta$ fraction of the legal step primes have the following
property. For every permitted menu there is **one** start $t$
satisfying
$$
 \boxed{\begin{aligned}
 O_{i,\infty}-C_i &\ge Z_i ,\\
 O_{i,d}-C_i &\ge Z_i+2^{-d}m^{-3}\qquad(d\in\mathcal D)
 \end{aligned}}\qquad(i=0,1).                                \tag{2}
$$
Equivalently one may take any $c=c_m\downarrow0$ and exceptional
proportion $o(1)$.

On unbounded windows $[X,(1+10^{-6})X]$ of integer scales one may
add to **all** right sides of (2)
$$
             \frac{1.101}{N}\mathbf1_{\{H_0+H_1>0\}} .         \tag{3}
$$
Here $c$ may decrease, staying positive. For each gap the
same prime set works at every scale of this window where
the gap is legal. The start may depend on the scale, gap,
prime and menu.

By [Disjoint (3)](paired-disjoint.md#2-disjointness-and-exact-cancellation),
irrationality of $S=\sum_{n\ge1}\varphi(n)2^{-n}$ makes $H_0>0$
at every start. Under rationality both $H_i$ vanish identically
at all sufficiently large scales, and the true gains vanish
with them. The extra finite margins exploit the remaining
terms beyond each specified cutoff. They allow this same
exact equality at infinity. The theorem does not force a
nonzero discrepancy or prove irrationality.

## 2. Reduction to a common periodic model

We argue by contradiction using $c_m\downarrow0$. Failure
at fixed exceptional proportion supplies such a sequence
by taking successive coefficients $1/j$. For the window
assertion use the cells of
[Fixed Linear §1](paired-intact-fixed-linear.md#1-the-comparison-and-the-argument-across-scales),
partitioning each bit range into $10^5$ nearly equal cells.
Take the window at the first scale $X$ of each cell. Under
failure we can let $j$ grow slowly enough that **every**
sufficiently late cell fails. Keep one failing gap per cell,
and for a positive fraction of the legal primes choose a scale
and menu failing at every start. In the single-scale argument
take just the failing scales in the sequence and omit (3).

In both cases keep a positive fraction with common $L$,
since there are at most two choices. Denote the actual counts
by $N_p$, put $D=M\max_p N_p$, and use the common interval
$$
             I=[2.5564X,2.6336X]\cap\mathbb Z ,
$$
where $X$ is the window root or the single scale. Each scan
extends from $2.556$ to $2.634$ times its scale up to $O(1)$.
All $O(m^2 D h_0)$ displacements are $o(X)$.

Uniformly $T_{i,d}=O(1/B)$ by Disjoint (4)–(5) and
$W_p=\rho+o(1)$ by [Poisson](paired-poisson.md), with
$\rho=e^{-1/(8b)}$. Failure gives $\max_i C_i\ge\rho-o(1)$
throughout $I$. Use the [periodic model](paired-intact-model.md)
with the prime-dependent counts as in
[Fixed Linear §7](paired-intact-fixed-linear.md#7-models-and-rational-approximations-at-prime-dependent-scales).
Its single-model argument needs only this high-cosine estimate,
a common interval of length $\gg X$, a common cutoff and bounded
count ratios. On any fixed strict concentric interior of $I$
use the resulting units
$$
 \begin{aligned}
 z(t)&=e\left(\sum_{j\ge1}2^{-j}\Delta_G V(t+j)\right),&
 \mathcal U(t)&=z(t)/Z^*(t),\\
 x_p(t)&=\mathcal U(t+h)/\mathcal U(t),&
 l_p(t)&=|1-x_p(t)|,\qquad d_p(t)=l_p(t)^2/2 .
 \end{aligned}
$$
Here $Z^*$ is the common model vertex. Its edge $F_p(t)$
has period $2h_0$, and $F_p(t+h)/F_p(t)=\Xi(t)$ with
$\Xi(t+2h)=\Xi(t)$. We have $x_p(t+1)=x_p(t)^2$ and
$$
 e(D_\infty(x)-D_\infty(t+ih))=x_p(x)Q_i,\qquad
 Q_i=\overline{\Xi(t)}^{\,i}\overline{x_p(t+ih)} .
$$
Put $w_p(t)=e(D_L(t)-D_\infty(t))$ and write $\mathcal A_p$
for averaging over $x=t+2rh$. The uniform remote model
gives $\Gamma_p=\mathcal A_p(w_p(x_p-1))=o(1)$.
At any failing index $Q_i=1+o(1)$ since
$C_i=\Re(e(T_i)Q_i(W_p+\Gamma_p))$. Consequently
$\min(l_p(t),l_p(t+h))=o(1)$ as in Fixed Linear (10).
When $\Xi$ stays away from one, the model already gives
$l_p(t)=o(1)$.

Retain a positive proportion with $|\Im W_p|=o(\epsilon)$,
where $\epsilon=m^{-1}e^{-c_0 U}$ for sufficiently small
fixed $0<c_0<.1$, by
[Simultaneous §1](paired-intact-simultaneous.md#1-a-nearly-real-remote-omission-on-most-steps).
Its coincidence estimates use only the uniform bound
$X2^{-L}\le3m e^{U/4}$ and the common cutoff. After the
$o(1)$ step exclusions of §4 take a prime band of ratio
$\le1.00005$, still of positive relative density. Now
$N_p p$ varies by a factor below $1.0001$. Denote the
retained family by $\mathcal P$.

## 3. Selecting starts for each length

We treat the following stages in order, for a sufficiently
large fixed $A$ to be chosen later.
$$
 n_-=\lceil A U\rceil,\qquad n'=\lceil10 B\rceil,\qquad
             n_0=\lceil10^5 B\rceil,\ n_0+1,\ldots,2m .
$$
At stage $n$ consider all prescribed $d\le n$. Use signs
$\sigma_0=-\sigma_1$, $\sigma_1=-\operatorname{sgn}\Im\Xi$
with a fixed choice on zeros. We need nonnegative weights
$a_p(t)$, called source weights, satisfying uniformly at
every interior $y$, on **every** subinterval of at least
$N_p/m^8$ consecutive rows,
$$
 \begin{gathered}
      \mathbb E_r a_p(y-2rh)=1+o(1),\\
      \sup a_p\le
      \begin{cases}
        O_{A,c_0}(1)& n=n_-,\\
        e^{C U}& n=n',\\
        m^{.2+o(1)}& n=n_0,\\
        e^{.684n}& n>n_0 .
      \end{cases}
 \end{gathered}                                                \tag{4}
$$
Here $C$ is independent of $A$. At positive weight require
$$
 \begin{aligned}
  \sigma_i T_i&\ge10\epsilon,&
  \sigma_i T_{i,d}&\ge-o(\epsilon),&
  \sigma_i(T_i-T_{i,d})&\ge 2^{-d}m^{-1.3}
                         \quad(d\in\mathcal D,\ d\le n),\\
   |T_i|&\le m^{-1/2}\quad(n=n_-),&
   \sigma_1 T_1&\ge 10\mu\quad(n\ge n_0).
 \end{aligned}                                                \tag{5}
$$
The conditions without $d$ apply even for an empty menu.

In the single-scale case only, we will need one separate final
choice $t=y-2rh$ with $y$ fixed at the scan midpoint, satisfying
(5) at $n=2m$ and $|T_i|\le m^{-1/2}$. For either prescribed
sign require also
$$
     \Im w_p(y_*)\ \text{of that sign and of magnitude }\ge .6,
                \qquad y_*=t+(4N-2)h.                         \tag{6}
$$

### Monitored labels

Let $J=\lceil20B\rceil$ and take the union $\mathcal S$ of
the next $J$ slots after $0$ and each prescribed $d\le n$.
At $n_-$ instead use all slots $1\le s\le n_-+\lceil10U\rceil$.
Write $S_0=|\mathcal S|$. Consider the labels
$$
          z_{s,u,v}=t+m+s+uh+vG,\qquad u=0,1,2,\quad v=0,1 .
$$
In $\sigma_i T_i$ a column has the same sign wherever it
occurs since $\sigma_0=-\sigma_1$. Three are unfavorable and
three favorable. One column with $u=1$ is favorable for both.

Use regime I at $n_-,n',n_0$ and throughout if (1) of §1
holds. Otherwise use II beyond $n_0$. Write $R$ for the upper
sieve cutoff, $\tau$ for a residual tolerance and $w$ for a
block length.

| | $R$ | $w$ | Regular band | $\tau$ |
| --- | --- | --- | --- | --- |
| I | $m e^{8U}$ | $\lfloor U\rfloor$ | $[m e^U,m e^{1.5U}]$ | $m^{-1}e^{-5U}$ |
| II | $m^{1.255}$ | $\lfloor .001B\rfloor$ | $[m^{1.251},m^{1.252}]$ | $m^{-1.254}$ |

Monitor all six columns at $\mathcal S$ in I. In II monitor
all three unfavorable columns, all of slot one, and each
additional marked input below. For (6) monitor all six
and the four last-row columns $y_*+L+s+uh+vG$ at $1\le s\le J$,
$u,v=0,1$. All monitored labels are distinct. The offsets
apart from $h,G$ differ by at most $3m$, and a cancellation
involving both shifts would violate $p\nmid G+j$ for
$|j|\le3m$.

## 4. Prescribing prime factors

A mark is a prime divisor of a monitored input hitting no other
monitored input. All prescribed primes are distinct in $(P,R]$,
hence different from $p$. We require the following marks and
no other hits of primes in $(P,R]$ on monitored inputs.
Use $F_P(z)=\prod_{q\mid z,\ q\le P}(1-1/q)$.

**Initial marks.** Use $[m e^{c_0U/8},m e^{c_0U/4}]$.
At $n_-$ require one mark anywhere in slots
$1\le s\le c_0U/10$ in the shared favorable column.
Otherwise choose a side $v$ as specified below. If $u=1$
there is favorable, mark this label at slot one. Otherwise
mark both $u=0,2$ there at slot one, one prime each.

**Regular marks.** For each block $[jw,(j+1)w)$ meeting
$\mathcal D\cap[0,n]$, require a regular-band mark in the
shared favorable column. In I allow any of the $w$ slots
$(j+1)w<s\le(j+2)w$. In II use just the first of these.
These disjoint ranges lie within $\mathcal S$ and there are
at most $S_0/w$ such groups.

**Additional marks for $n\ge n_0$.** Put $A_0=\ln B$,
$k=\lfloor .1B/A_0\rfloor$. Use the band
$[m A_0^2,2m A_0^2]$ at a common side $v$ as specified below.
Choose $u=1$ or $2$ there favorable for reference one, thus
also favorable or unused at zero. In slots $1\le s\le10A_0$
choose the earliest maximizer of $2^{-s}F_P(z_{s,u,v})$.
Require exactly $k$ marks from this band on that one input,
in addition to any initial mark. The maximum is at least
$$
                        \gg e^{-\sqrt{2b A_0}}                 \tag{7}
$$
by the single-column argument of [Wiener §6](paired-intact-wiener.md#6-variation-over-the-scan).
Indeed $d=\min_{s\ge1}(bs-\ln F_P(z_{s,u,v}))$ is
$\le A_0+O(1)$ by Mertens at $s=1$. Summing $-\ln F_P$
through $s\le d/b$ gives at least $d^2/(2b)-O(d)$.
Primes above $d/b$ hit at most once and cost at most
$A_0+O(1)$ together. The others cost $O(d+1)$ by counting
multiples. This proves (7), with the maximizing slot in range.

**Last-row mark for (6) only.** Put
$Y=X2^{-L}$ and $F=F_P(y+L+1)$. Use one mark in
$[2Y F y/X,4Y F y/X]$ at $y_*+L+1+uh$, choosing $u=0,1$
for negative or positive sign respectively. This band is
independent of $p$ and lies between $\gg Y/B$ and $O(Y)$
by Mertens. The four mark bands are disjoint eventually.

### Avoiding simultaneous hits of a prime

In II the regular band has reciprocal mass bounded below
by a positive constant. Per proposed label, the differences
from other monitored labels exclude $O(S_0m/B)=O(m^{1.25}/B)$
primes by size, costing $o(1)$ in reciprocal mass.
For the other bands, including regular in I, first eliminate
collisions between labels with different $h$-coefficients.
Exclude primes $q$ dividing
$$
                     a'h+v'G+j,\quad |v'|\le1,\quad |j|\le3m,
$$
for nonzero differences $a'$ of the coefficients $0,1,2$
and, for (6) only, $4N-2,4N-1$. Primes dividing such $a'$
may be excluded outright, at most $O(m/B)$ primes. At each
remaining $q$ the forbidden proportion of steps is $O(m/q)$
by [the prime progression bound](paired-intact-steps-primes.md#1-the-variable-prime-and-its-active-divisors),
since $q=m^{1+o(1)}$. This tends uniformly to zero.
Averaging and Markov thus lose a vanishing fraction of
each band's reciprocal mass after discarding $o(1)$ of
the legal steps. The exclusions are independent of the menus.
In the window argument they use no row count.

For equal $h$-coefficients only opposite sides can collide,
as all mark primes exceed $6m$ eventually. At $n_-$ the
$O_A(U)$ possible offsets exclude $O_A(Um/B)$ primes,
negligible in the initial band. The same counting proof
applies to the regular band in I through stage $n_0$
and the last-row band, with $O(B)$ offsets. Beyond $n_0$
in I use (1), leaving mass $\gg1/U$ in the regular band
of original mass $(.5+o(1))/U$ by the prime number theorem
on dyadic intervals and partial summation. To verify (1)
for typical pairs, each $G+j\equiv0\bmod q$ has probability
$O(1/q)$ by [Pair Law (2)](paired-intact-pair-law.md#2-an-upper-count-with-an-extra-modulus).
Apply Cauchy to the two translated residue lists for each
pair of distinguished primes and sum the resulting
$\lambda_\ell\lambda_{\ell'}$ bounds there. Both orders cost
a constant factor. Thus the expected excluded mass is
$o(1/U)$ and Markov applies.

For the other initial and additional marks, first exclude
$q\mid G+j$ for $|j|\le10A_0$, at most $O(m A_0/B)$
primes. Each remaining $q$ admits a side safe at every
slot $s\le10A_0$. Only a later slot on the other side
can collide, and $q$ cannot divide both $G+e$ and $G-e'$
for $1\le e,e'\le3m$. For each band choose the side
with larger safe reciprocal mass. This leaves $\gg_{c_0}1/U$
for initial marks and $\gg 1/B$ for additional marks.
The last-row band likewise retains $\gg1/B$.

## 5. Counting the selections and bounding the tails

On $t=y-2rh$ all choices above, including the signs and
small prime factors, are constant. Model the hits by one
independent uniform residue of $t$ per prime. Let $\kappa$
be the probability of the required event. If $b_q$ counts
the distinct monitored classes at $q$, then $\max b_q/q=o(1)$
and $\sum_{P<q\le R}b_q/q\ll W_0$, where $W_0=S_0/U$ in I
and $S_0$ in II. In II outside (6) at most
$3S_0+S_0/w+7$ labels are monitored, so the sum is
$\le(3\ln(1.255)+o(1))S_0<.682S_0$.

Each assignment contributes the product of its $1/q$
factors times the no-hit product $\prod(1-b_q/q)$ over
unassigned primes, and assignments are disjoint. In summing,
each regular group supplies a fixed positive factor from
its available input-prime pairs. In I this uses $w$ targets
of mass $\gg1/U$ each, in II a single target of mass
$\gg1$. Excluding previously chosen regular primes costs
$O((1+S_0/w)w/P)=o(1)$ per group. The same reasoning gives
a positive constant for the initial group at $n_-$, and
at worst $B^{-O(1)}$ for all other initial and last-row
groups together. The additional $k$ marks, when required,
supply at least $(c'/B)^k/k!=m^{-.2+o(1)}$ with $c'>0$
absolute by assigning in sequence then forgetting the order.

Thus $\kappa^{-1}$ satisfies the maximum bounds in (4).
At $n_-$ the cost is bounded since $W_0=O_A(1)$.
At $n',n_0$ the log cost apart from additional marks is
$O(U)$, and later in I it is $O((n+J)/U)$.
In II use $.682(n+J)+.21B<.684n$ and $S_0/w=o(n)$.
We need no maximum for (6).

**Transfer to rows.** These probabilities hold to relative
error $o(1)$ on every specified row subinterval, even after
prescribing residues at up to $K=\lceil10^5 U\rceil$ extra
distinct primes in $(R,m^6]$ other than $p$, each with
its extra reciprocal factor. For each assignment impose
the no-hit conditions by inclusion-exclusion to adjacent
degrees near $C_1(W_0+U)$ with $C_1$ a sufficiently large
absolute constant. The factorial error at degree $j$
is at most $(\sum b_q/q)^j/j!$, negligible relative to
the no-hit product. Each row slope is invertible. The CRT
rounding cost in counts is $\exp(O_{C_1}(B(W_0+U)))$ by
counting all choices of primes and classes, and the assigned
and extra moduli together have log $O(B(W_0+U+k))$.
Here $BW_0=o(m)$ in II and $\le c_*m+o(m)$ in I. Take
$c_*$ so small that even the product of the rounding
and modulus bounds is below $N_p^{1/2}$. This proves the
relative estimate for each assignment, hence for their sum.

Conditionally on the event, the reciprocal sum of divisors
at a given input from the extra prime range has $K$th
moment at most $(O(K)/R)^K$. In its expansion a pattern
of $j$ distinct primes costs $O(1)^j R^{-j}R^{j-K}$
by the extra prescription estimate and $\sum_{q>R}q^{-2}\ll1/R$.
There are at most $K^K$ patterns. Since
$(O(K)/(R\tau))^K=o(m^{-3})$, require all those reciprocal
sums at monitored inputs to be at most $\tau$ with relative
loss $o(1)$. The step prime and primes above $m^6$ add
$O(m^{-3})$ by size.

**Consequences.** At a monitored label $z$, by Disjoint (2),
$$
      V(z)=z F_P(z)\left(1-\prod_{q\ \mathrm{marked\ at}\ z}
                              (1-1/q)\right)+O(X\tau).
$$
The main term is comparable to $z F_P(z)$ times the
assigned reciprocal sum. Unmonitored columns in the
monitored range can only help the signed lower bounds.
Beyond the $J$ slots after $d$ (also $d=0$), the residual
cost is $O(2^{-d-J})$ by $V(z)\le z$.

At $n_-$ instead require that the sum of absolute tail
contributions after $s_0=n_-+\lceil10U\rceil$ be at most
$2^{-n_-}\tau$. This loses $o(1)$ relatively since
$\kappa\gg_{A,c_0}1$ and the unconditional mean is
$$
   \ll 2^{-s_0}\left(1/(mB)+1/p+B m^8/N_p\right)+2^{-3m}.
$$
Indeed count hits through slot $3m$ by $1/q+m^8/N_p$
except at $p$, using $V(z)\le z\sum_{q>P,q\mid z}1/q$,
then bound the geometric tail. Dividing the resulting
event indicator by $\kappa$ proves (4).

Each initial mark contributes $\gg m^{-1} B^{-1}
e^{-c_0(1/4+b/10)U}$ at its reference. The additional
marks at one contribute $\gg B e^{-\sqrt{2b A_0}}/(m A_0^3)$
by (7), dominating $\mu$. For each $d\le n$ in the menu,
a regular mark lies in the next $2w$ slots in I and
$w+1$ in II. In units of $2^{-d}$ its contribution is
$$
  \gg
  \begin{cases}
      m^{-1}B^{-1}e^{-(1.5+2b)U}&\text{in I},\\
      m^{-1.252} B^{-1}e^{-.001 b B}&\text{in II}.
  \end{cases}
$$
Both dominate $\tau+2^{-J}+m^{-1.3}$. This proves the
lower bounds of (5), including the prefix estimate by
the adverse error bound after zero. Where all columns
are monitored, $|T_i|\ll(1+k)/m$. For (6) the first
last-row mark gives an angle of the prescribed sign
and magnitude in $[1/8-o(1),1/4+o(1)]$ since its
smooth factor equals $F$ and $y_*/y=1+o(1)$. The
remaining error $O(Y(\tau+2^{-J}))$ is $o(1)$.
This completes the selections.

## 6. A signed inequality on the selected starts

At $a_p(t)>0$, write $V_i=e(T_i)W_p$ and
$v=\arg W_p/(2\pi)=o(\epsilon)$ near zero. For each
tested $d\le n$,
$$
 O_{i,d}-O_{i,\infty}
    =2|W_p|\sin(\pi(T_i+T_{i,d}+2v))
                  \sin(\pi(T_i-T_{i,d}))
     \ge4\cdot 2^{-d}m^{-3}.
$$
Both sines have sign $\sigma_i$ and magnitudes
$\gg\epsilon$ and $\gg2^{-d}m^{-1.3}$ by (5).
For $d>n$ the difference is at worst $-O(2^{-n})$.
Failure at this start implies for some $i$
$$
 \begin{aligned}
  -Z_i-1.101/N_p-O(E_n)
 &\le C_i-O_{i,\infty}
   =\Re(e(T_i)\Gamma_p Q_i+V_i(Q_i-1)),\\
 E_n&=\begin{cases}
   2^{-n}+\mu^2 & n=n_-,n',\\
   2^{-n} & n_0\le n<2m,\\
   0&n=2m .
 \end{cases}
 \end{aligned}                                                \tag{8}
$$
We have allowed the $\mu^2$ cost needed below.

Put $l_i=l_p(t+ih)$, $\xi=|1-\Xi|$ and $A_p=\mathcal A_p l_p$.
The model identity and the positive real part of $V_i$ give
$$
 \begin{aligned}
 4H_i&\le A_p+l_i+i\xi,\\
 \Re[V_i(Q_i-1)]&\le
     -.4|1-Q_i|^2+i\Im V_i\Im\Xi+|\Im V_i|l_i .
 \end{aligned}
$$
For reference one use $\xi\le|1-Q_1|+l_1$. Hence
$c_m H_1^2+\mu H_1$ costs at most
$o(1)(A_p+l_1+|1-Q_1|^2)+\mu\xi/4$.
At the first two stages use
$\mu\xi/4\le .05|1-Q_1|^2+\mu l_1/4+O(\mu^2)$.
Thereafter $\Im V_1\Im\Xi\le-\mu|\Im\Xi|$ by (5),
so $\xi\le|\Im\Xi|+\xi^2/2$ absorbs this last term without
additive error. The sign term is nonpositive at every stage.

Put $R_p=\Re(w_p(1-x_p))$. As $|\Gamma_p|\le A_p$,
$-\Re\Gamma_p=\mathcal A_p R_p$ and $Q_i=1+o(1)$ at
the failing index, (8) now gives
$$
 \mathcal A_p R_p\le1.101/N_p+o(1)(A_p+l_0+l_1)+O(E_n).
$$
Apply [Discrete §4](paired-intact-discrete.md#4-clipping-before-changing-the-row-count)
at $b_*=1.101$. Namely put
$$
 B_p=(d_p-b_*)_+,\quad u(t)=\min(1,|1-z_L(t)/z(t)|),\qquad
 E_p=(u(t)+u(t+h))(l_p+B_p)
$$
with $z_L$ the truncation of $z$ at $L$. Then
$\tau_*(R_p)\ge B_p-E_p$ for $\tau_*(v)=v-\min(b_*,v_+)$
by the Lipschitz estimate there, and
$\sum_j\tau_*(v_j)\le(\sum_j v_j-b_*)_+$ absorbs
the entire discrete term. We obtain
$$
       \mathcal A_p B_p\le\mathcal A_p E_p+
                     o(1)(A_p+l_0+l_1)+O(E_n).                 \tag{9}
$$

## 7. Increasing the length while removing large reference errors

Use $V=\lceil B^2\rceil$ through stage $n_0$, then $V=m^2$.
For interior centers define
$$
 Q_R(y)=\mathbb E_{p\in\mathcal P}
     \sum_{|j|\le RD}\sum_{s=0}^V q_0^s l_p(y+jh_0+s),
                         \qquad q_0=.9999 .
$$
This notation is separate from $Q_i$ at a reference.
From the second stage onward restrict the source weights
to $l_0,l_1\le e^{-V}$. We claim that the normalization
in (4) persists on subintervals of length at least
$N_p/V^4$, and that
$$
  Q_{20}(y)\le \mathbf1_{n=n_-}o(1)Q_{40}(y)
                         +O(D(E_n+e^{-.00004 V})).             \tag{10}
$$

### Contraction assuming the normalization

Apply [Simultaneous §§5–6](paired-intact-simultaneous.md#5-compact-estimates-in-two-coordinates)
to (9) with radius $20$. Here are the changes to that proof.

* In the source and receiving ramps use $V$ instead of $m^2$
  and $N_p p$ instead of $Np$. Take the common receiving ramp
  at $\min_p N_p p$, giving comparison factor $1.0001$ by
  the same one-sided monotone integral estimate. Partition
  rows into pieces of lengths $N_p/V^{3.5}$ to twice that.
  The log variation is $O(V^{-2.5})$. Thus (10) of Simultaneous
  has coefficient $1+o(1)$ by the normalization and positivity.
  No supremum bound on the weights is paid in this comparison.
* At fixed $p,s$ the sum of the source weights over the
  entire source range of $j$ is $O(D)$. Split into classes
  modulo $2p$ and blocks of $N_p$ terms in each, covering
  a short end by a full block, and apply the normalization.
  Thus the additive term costs $O(D E_n)$. At $n_-$ the
  reference term costs $o(1)Q_{40}$ by bounded weights.
  Thereafter it costs $O(D e^{-V})$ by restriction.
  The discarded ramps at cost $O(D e^{-V})$ may pay
  $\sup a_p=e^{o(V)}$ from (4).
* With receiving brackets as in Simultaneous §5, its local
  estimate (6) applied to $l+(l^2/2-b_*)_+$ gives
  $$
   1.0001\langle E_p\rangle
      \le .1512\big(\langle B_p\rangle+\langle l_p\rangle\big)
                           +O(D e^{-.00004 V}).
  $$
  Indeed the common $L$ allows a representative scale for
  $u$. The same active-block replacement by the chord
  between opposite neighbors uses $\min(l_0,l_1)=o(1)$.
  The local coefficient is below $.151$ as in
  [Discrete §6](paired-intact-discrete.md#6-the-contradiction-at-1101-rows),
  leaving slack for inactive small chords by the forward
  shift argument there. The receiving ramp changes by a
  factor $1+o(1)$ on each fixed enlargement of an $M$-block.
  The same section's weighted doubling inequality (16)
  at every fixed spatial site gives
  $$
      \langle B_p\rangle\ge .179\langle l_p\rangle
                               -O(D e^{-.00004 V}),
  $$
  since truncation costs $O(q_0^V)$ per site.

Summing (9) with these weights now proves (10), since
$(1-.1512)\cdot .179>.1512$ and the receiving ramp is one
on the inner box.

### Preserving the normalization

At $n_-$ cover the $Q_{40}$ box by two translates of
the $Q_{20}$ box at $y\pm20Dh_0$. Iterate (10) $m$ times
from the trivial $O(D)$ bound to get $Q_{20}\ll D2^{-n_-}$.
For any one retained prime, any fixed $i$ and center $y$,
$$
 \Pr_r(l_p(y-2rh+ih)>1/2)\ll Q_{20}(y)/D .                    \tag{11}
$$
Indeed a chord above $1/2$ makes its $M$-block in the
$j$ coordinate active at $s=0$. By the proof of Simultaneous
(8) it costs $\gg M$ in the sum of $\mathbb E_{p'} d_{p'}$
over an enlargement by $O(M)$, using the full retained
family for the cost. These enlargements overlap boundedly
because the sampled spacing is $2p\ge2M$. They lie inside
$[-20D,20D]$, and $d_{p'}\le l_{p'}$. This proves (11).

A chord above $e^{-V}$ exceeds $1/2$ within $\lceil2V\rceil$
forward unit shifts by exact doubling. Therefore on every
required subinterval the restriction loses at most
$$
      O\left(V^5\sup a_p\max_{0\le j\le 2V+1}
                      Q_{20}(y+j)/D\right)                    \tag{12}
$$
using the **preceding** estimate for $Q_{20}$, whose $s=0$
terms suffice. For $n'$ this is $o(1)$ by (4) on choosing
$Ab>C+1$. Applying (10) then gives $Q_{20}\ll Dm^{-1.9}$
because $\mu^2=m^{-2+o(1)}$. This permits the maximum
$m^{.2+o(1)}$ at $n_0$, giving $Q_{20}\ll D2^{-n_0}$.
At each subsequent $n$ the loss is
$O(m^{10}e^{.684n}2^{-(n-1)})=o(1)$. Thus (10) yields
$Q_{20}\ll D2^{-n}$ until the final stage. The constant
can be fixed uniformly since the previous bound enters
only in the vanishing loss (12), and (10) has a fixed
constant once that loss is sufficiently small.

The total buffer used is $O(m(Dh_0+m^2))=o(X)$.
At $2m$ we get $Q_{20}\ll D e^{-.00004m^2}=o(M)$.
By Simultaneous (12) each retained prime has $l_p=o(1)$
uniformly on every strict interior. On a slightly smaller
one write $x_p(t)=e(\alpha(t))$ with centered arguments.
These now double as real numbers, so
$$
      \alpha(t+1)=2\alpha(t),\qquad |\alpha(t)|\le2^{-c'X}
                                                               \tag{13}
$$
for some $c'>0$.

## 8. Contradictions

### At a single scale

Fix one retained prime and take the separate final choice
(6) with the sign of $\alpha$, arbitrary if identically
zero. Put $\alpha_*=\alpha(y_*)$ and $d_*=|\alpha_*|/N$.
Every earlier remote argument has magnitude at most
$2^{-2h}|\alpha_*|$, and the reference arguments are smaller
still. Hence $H_0\ll d_*$ and $4H_1\le\xi+O(d_*)$.
Taylor expansion of the identity in (8) gives
$$
 \begin{aligned}
 O_{i,\infty}-C_i={}&\Re[V_i(1-\overline\Xi^{\,i})]
   +\frac{2\pi\alpha_*}{N}\Im(e(T_i)\overline\Xi^{\,i}w_p(y_*))\\
   &+O(|\alpha_*|2^{-2h}+\alpha_*^2/N).
 \end{aligned}
$$
At zero the first term vanishes. At one it is at least
$.4\xi^2+10\mu|\Im\Xi|$ by (5). The second term gives
$\gg d_*$ at zero and also at one if $\xi\le .1$ by (6)
and $|T_i|\le m^{-1/2}$. For larger $\xi$ at one the
quadratic term dominates it. Since
$\xi\le|\Im\Xi|+\xi^2/2$, both genuine gains meet (2)
with $c=c_m$. The sine estimate of §6 supplies all finite
inequalities at this same start. This contradicts failure.

### On windows

Here take one retained prime and its gap per cell.
At $t,t+2h_0$ the fitted edge units coincide. By (13)
and the affine cancellation of Disjoint (2)–(3),
$$
 \begin{gathered}
     \|2^t A' S\|=o(1),\qquad A'=(2^G-1)(2^h-1)(2^{2h_0}-1),\\
     a_1=\lceil2.557X\rceil\le t\le b_1=\lfloor2.633X\rfloor .
 \end{gathered}
$$
Both times lie in a strict interior of $I$. The nearest
integers double exactly, giving a rational approximation
$u/(2^{a_1}A')$ with error $\le1/(2^{b_1}A')$.
The full scan width matters here because we only know
$\log_2 A'\le .075(1+10^{-6})X+o(X)$. With tildes for
the next cell, clearing $2^{\max(a_1,\tilde a_1)}A'\tilde A'$
from the difference gives an integer of absolute value
at most
$$
        2^{\max(a_1,\tilde a_1)-b_1}\tilde A'
             +2^{\max(a_1,\tilde a_1)-\tilde b_1}A'=o(1),
$$
since neighboring roots have ratio at most $1.0001$ and
$1.0001(2.557+.075(1+10^{-6}))<2.633$. All late approximants
therefore agree, forcing rationality.

Under rationality the order of two modulo the odd part
of the denominator eventually divides every legal gap
by [the lcm restriction](paired-one.md#1-the-test).
Then $2^t$ absorbs the dyadic part and Disjoint (3)
gives $H_0=H_1=0$ at every late trial, so both genuine
gains equal zero. At a retained prime choose any positive
source from (4)–(5) for $n=2m$. The sine estimate of §6
gives every finite inequality strictly, while both genuine
ones hold with equality including (3). This contradicts
failure and completes the proof.
