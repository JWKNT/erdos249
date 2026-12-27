# Fixed linear gains at both references for strict pairs

For a large family of strict pairs, each original signed gain
controls **both** mean row discrepancies with a fixed positive
coefficient. Both gains also control variation between remote rows.
The conclusion holds on arbitrarily large windows of scales,
with the same pairs and the same step primes throughout each
window. It permits equality when the discrepancies vanish.

The proof uses the gaps between strict returns in two ways.
A congruence condition in the [fixed walk](chen-fixed-walk.md)
gives a long interval of multiples represented by bounded
signed sums of gaps, even after retaining only a fixed positive
fraction of the pairs. Failure of the signed comparison gives a periodic model whose phases add exactly
along these sums. Transferring them between neighboring scales
bounds their orders. We then use one rational approximation
per window. Each actual test keeps the two positions, odd
pairing, step, signs and row weights of the original trial.

## 1. The comparison and the argument across scales

### Trial and statement

Use the [disjoint trial](paired-disjoint.md#1-the-statistic)
at an integer scale $x$. Write
$$
 \begin{gathered}
 m=\lfloor\log_2 x\rfloor+1,\quad P=m/10,\qquad
 \Pi=\prod_{q\le P}q,\quad H=2\Pi,\quad M=m^3,\\
 N=\lfloor x^{.8}\rfloor,\qquad
 L_x=\left\lfloor\log_2\frac{x}{m\exp(\sqrt{\ln m}/4)}\right\rfloor,
 \qquad Q_x=\operatorname{lcm}(1,\ldots,\lfloor\sqrt{\ln\ln x}\rfloor).
 \end{gathered}
$$
Products over $q$ use primes. A legal strict pair has centers
$n>v$, gap $F=n-v=3g$, $Q_x\mid g$, $4\mid g$ and
$m^{1.08}\le F\le .075x$. We specify the strict return and
its odd pairing in §§2,6. Choose a legal prime $p\in[M,2M]$,
so $p\nmid F+j$ for $|j|\le3m$, and use $h=pH$.
The starts $t=3u-3+j_0$ with $4\mid u$, $.852x\le u\le.878x$
and $0\le j_0\le11$ form the consecutive scan.

Write $e(z)=\exp(2\pi\mathrm i z)$, $\|z\|$ for distance
to the nearest integer, $\Delta_b f(t)=f(t+b)-f(t)$ and
$\mathbb E_r$ for the uniform mean on $N\le r<2N$. Use
[Signed mean §1](paired-intact-signed-mean.md#1-statement)
with
$$
 \begin{aligned}
 V(a)&=\sum_{\substack{1<d<a,\ d\mid a\\(a/d,\Pi)=1}}\varphi(d),&
 Z_k(t)&=\sum_{j=1}^k2^{-j}\Delta_F V(t+j),&
 D_k(t)&=\Delta_h Z_k(t)
 \end{aligned}
$$
for $k=L_x,m,\infty$. At each reference $i=0,1$ put
$$
 \begin{aligned}
 A_{r,i}(t)&=D_{L_x}(t+2rh)-D_m(t+ih),\\
 Y_{r,i}(t)&=D_\infty(t+2rh)-D_\infty(t+ih),\qquad
 U_{r,i}=A_{r,i}-Y_{r,i},\\
 H_i(t)&=\mathbb E_r\|Y_{r,i}(t)\|,\\
 g_{i,p}(t)&=\mathbb E_r
      \big(\cos(2\pi U_{r,i}(t))-\cos(2\pi A_{r,i}(t))\big).
 \end{aligned}
$$

We include the variation of [Spread §2](paired-intact-spread.md#2-a-stronger-comparison-on-the-intervening-sites).
For each residue $z\bmod H$ prescribe any probability law
$\nu_{p,z}$ on the integers $0\le u\le3h$. Write
$\nu_{p,t}$ for the law at the residue of $t$.
With $d_*=(2^H-1)(2^{2H}-1)$ and $k\bmod d_*$ define
$$
 \begin{aligned}
 U_k(y)&=e(Z_\infty(y)-2^yk/d_*),\\
 G_{p,k}(y,u)&=\operatorname{diam}
    \{U_k(y+aH+u):a\in\mathbb Z,\ a\ge-2p,\ aH+u\le h\},\\
 \mathcal R_p(t)&=\min_k\mathbb E_r
       \sum_{u=0}^{3h}(\mathbf1_{u=0}+\nu_{p,t}(u))G_{p,k}(t+2rh,u).
 \end{aligned}
$$
The diameter uses chord distance, with value zero for at most
one point.

**Theorem.** Fix $0<\eta,\delta<1$. There is $c_{\eta,\delta}>0$
such that on arbitrarily large windows of integer scales
$[X,(1+10^{-6})X]$ at least a $(1-\delta)$ proportion of the
strict pairs retained in §§2–6 have the following property.
For all but at most an $\eta$ fraction of the pair's legal
primes, at every scale of the window and for **every**
prescription above, some common start satisfies
$$
 \boxed{\displaystyle
      g_{i,p}(t)\ \ge\ c_{\eta,\delta}
          \big(H_0(t)+H_1(t)+\mathcal R_p(t)\big),
           \qquad i=0,1 .}                                      \tag{1}
$$
The same pairs, positions, original depths and prime sets work
throughout a window. The start may depend on the pair, prime,
scale and prescription. There are $X^{1+o(1)}$ retained pairs,
counting each pair once even when gaps repeat. The proportion
is relative to this construction. Pairs may share centers.

In particular one may include the terms $J_i$ and
$\Lambda_{\rm a}H_i$ of [Joint rate §1](paired-intact-joint-rate.md)
after a constant adjustment, since $J_i\le H_i$ and its finite
formula gives $\Lambda_{\rm a}=O(1)$. As in Signed mean, the
complete turn modulo one equals
$-2^t(2^F-1)(2^h-1)(2^{2rh}-2^{ih})S$ for
$S=\sum_{a\ge1}\varphi(a)2^{-a}$. Thus irrationality would
make both gains in (1) positive. The theorem allows exact
agreement under rationality.

### A sumset of normalized gaps

Partition each bit range into $10^5$ consecutive cells
of nearly equal numbers of integer scales. Denote the first
scale of a cell by $X$. The cell contains the stated window.
Any two scales in the same or neighboring cells, including
across a bit boundary, have ratio at most $1.0001$ for large $X$.

For the construction write $L=\ln X$, $B=\ln L$,
$Y=B^a$ for a sufficiently large fixed constant $a$,
and use the nested modulus
$$
       Q=Q(m)=12\,\operatorname{lcm}
       (1,\ldots,\lfloor\sqrt{\ln((m+1)\ln2)}\rfloor).
$$
Thus $12Q_x\mid Q$ at every scale of this bit length,
$Q=L^{o(1)}$ and $Q(m+1)/Q(m)$ is an integer of size $O(\sqrt B)$.

**Sumset assertion.** In each sufficiently late cell take
the retained pairs of §§2–6, legal throughout the cell.
Let $\mathcal A$ be the set of their normalized gaps $(n-v)/Q$
from any subfamily of proportion at least $\delta$. With
absolute constants $C,k>0$, $c_0=c_0(\delta)>0$ and
$R=X/(QY)$, we have
$$
       \mathcal A\subset[1,CR]\cap\mathbb Z,\qquad
                |k\mathcal A|\ge c_0 R .                       \tag{2}
$$
Here $k\mathcal A$ denotes sums of $k$ elements with repetition.

To see its consequence put $a_0=\max\mathcal A$ and
$d_0=\gcd(\mathcal A)$. Then $a_0\gg_\delta R$. The image of
$k\mathcal A$ modulo $a_0$ has size $\gg_\delta a_0$ since each
residue has at most $k+1$ lifts in the sum range. Consequently
$d_0=O_\delta(1)$. In the Cayley graph of the subgroup
generated by $\mathcal A\bmod a_0$ with steps $\pm\mathcal A$,
each ball of radius $k$ contains $\gg_\delta a_0$ vertices.
The balls centered at every $(2k+1)$st vertex of a shortest
path are disjoint, so the diameter is $O_\delta(1)$. Lifting
a representative and correcting by boundedly many copies
of $a_0$ now represents every multiple of $d_0$ of size
at most $CR$ by $O_\delta(1)$ signed terms from $\mathcal A$.
Choose one fixed integer $D_{\rm c}$ divisible by every
possible $d_0$.

### Exact addition from approximate models

Suppose the theorem fails. We can take $c_m\downarrow0$
slowly enough that in every sufficiently late cell at least
a $\delta$ fraction of the retained pairs fail for coefficient
$c_m$. Indeed for each $1/j$ all sufficiently late cells
must fail, and we can take increasing bit thresholds for
these successive coefficients. For each such pair more than
an $\eta$ fraction of the legal primes admit a scale and
prescription with no successful start. These choices may
vary with the prime. Use these pairs as the subfamily in (2).

We give the needed consequences of §7. Each failing gap
$F$ has a scalar $\xi_F\in\mathbb R/\mathbb Z$ of order
dividing $2^H+1$. In neighboring cells take $b$ equal to
the larger base stride. At each cell $b/H$ is one or a single
odd prime $\le M$, since the bit lengths differ by at most
one. For any such $b$ use the same true function
$$
          R_{b,F}(t)=e\big(-2^t(2^b-1)^2(2^F-1)S\big).
$$
By §7, on a common list $t+jb$ with $j$ even and
$|j|\le\lceil 2M X^{.8}\rceil$, this function differs in
mean square by $o(1)$ from $e(2^t\xi_F)$. This holds for
every $t$ in the middle half of $[2.56X,2.63X]$, with $X$
here taken from the smaller cell if comparing two. For the
larger cell use any fixed slightly wider interior. These
estimates are uniform by application to arbitrary sequences
of failures. A bounded number of translations by $O(X/Y)$
still fit, since $Y\to\infty$ and the scans overlap with
a fixed margin.

Take a closed walk of bounded length with signed steps
$\sigma_i F_i$ from either cell. Let $s_i$ be the smaller
of the two partial sums at the ends of step $i$. Then
$$
       \sum_i\sigma_i2^{s_i}(2^{F_i}-1)=0 .
$$
Thus $\prod_i R_{b,F_i}(t+s_i+jb)^{\sigma_i}=1$ exactly.
The mean-square estimates give
$e(2^t\sum_i\sigma_i2^{s_i}\xi_{F_i})=1+o(1)$ uniformly
over the allowed roots $t$. Negative powers use inverse
doubling on the odd-order roots. The orbit has period
dividing $2b=o(X)$ since $2^H+1\mid2^b+1$. A nontrivial
periodic doubling orbit reaches centered norm at least $1/3$
somewhere on a period, as smaller centered arguments double
without wrapping if their successors also have norm below
$1/3$. Thus $\sum_i\sigma_i2^{s_i}\xi_{F_i}=0$ exactly.

It follows that any lag represented by a bounded signed
sum of failing gaps has a well-defined scalar, the same
weighted sum over the walk starting at zero. Indeed compare
two walks by reversing the second. This proves agreement
between neighboring cells on common lags as well. Concatenation
gives
$$
                  \xi_{F+G}=\xi_F+2^F\xi_G\pmod1               \tag{3}
$$
whenever all three lags have bounded representations.
We can iterate (3) as often as needed by using fresh bounded
representations at each equality. No approximation errors
are iterated.

### Bounding the orders

Each cell now has scalars at all multiples of $d_0Q$
through $CX/Y$, including $D_{\rm c}Q$. The latter scalar
is unchanged between cells of the same bit length. By (3)
the order at every listed multiple of $D_{\rm c}Q$ divides
the order at $D_{\rm c}Q$. In passing to the next bit length
$D_{\rm c}Q(m+1)$ is one of these multiples within range,
so its order divides the previous order. Hence these orders
are bounded along the entire sequence.

Put $a_*=d_0Q$, $r=D_{\rm c}/d_0$. Then
$$
 \xi_{D_{\rm c}Q}=
      \left(1+2^{a_*}+\cdots+2^{(r-1)a_*}\right)\xi_{a_*}.
$$
Let $d$ be the gcd of the order at $a_*$ with the displayed
geometric sum. Then $2^{a_*r}\equiv2^{2H}\equiv1\pmod d$.
The odd part of $2H$ is squarefree and its two-part is eight.
As $D_{\rm c}$ is fixed, $Q$ is eventually divisible by
eight and by all prime factors of $D_{\rm c}$. Hence
$(2H,a_*r)=(2H,a_*)$. This gives $2^{a_*}\equiv1\pmod d$,
so $d\mid r$. Therefore the order at $a_*$ divides $r$
times the order at $D_{\rm c}Q$. It too is bounded. By (3)
every failing gap in the subfamily has bounded order.

### Rational approximations on overlapping intervals

Choose one failure per cell. By the bounded-order conclusion
of §7 there are positive integers $A=2^{o(X)}$ and integers
$u$ with
$$
 \left|S-\frac{u}{2^{a_1}A}\right|\le\frac1{2^{b_1}A},
 \qquad a_1=\lceil2.58X\rceil,\qquad b_1=\lfloor2.61X\rfloor .
$$
Use primes on the symbols for the next cell. The difference
between their approximants, multiplied by
$2^{\max(a_1,a_1')}AA'$, is an integer of absolute value at most
$$
       2^{\max(a_1,a_1')-b_1}A'+2^{\max(a_1,a_1')-b_1'}A=o(1).
$$
Thus all sufficiently late approximants agree, forcing
$S$ rational.

In that case the odd denominator part divides $2^F-1$ for
every late legal gap, since the order of two modulo that
part eventually divides $Q_x$. Both discrepancies and gains
therefore vanish throughout the scan. The totient term of
$Z_\infty(y)$ also vanishes modulo one there and at all
relevant translates. The remaining terms are affine along
progressions of stride $H$ by [Disjoint (2)](paired-disjoint.md).
Thus $e(\Delta_H^2 Z_\infty(y))=1$. As the vertex
$e(Z_\infty(y))$ doubles at each ordinary advance, its
value at an initial input before all observations is a
$(2^H-1)^2$-th root of unity. This order divides $d_*$
and doubling is invertible modulo $d_*$. Hence some single
$k$ makes $U_k=1$ at every observation, giving
$\mathcal R_p=0$. There are no failures, a contradiction.

## 2. The constrained count in the fixed-walk construction

Use [Gap walk §§2–4](chen-gap-walk.md) and
[Fixed walk §§1–4](chen-fixed-walk.md) with rounding
parameter one. We follow their notation, reserving $Q$
for the prescribed modulus and calling the determinant
there $D_0$. In §§2–6 $G$ is their
common divisor of the weighted center values.
The symbols $H,\Pi,V$ in these five sections are also
local to the matching calculation. Put
$$
 \mathcal R=Q\prod_{\substack{p\mid Q\\p>2}}(1-2/p),\qquad
 \mathcal U=\prod_{p\mid Q}(1-1/p)^{-4}.
$$
Here are the parameters for the supply. Use $s=\lfloor B/8\rfloor$
and one of the prime sets of [Sums §3](chen-sums.md).
Thus $G=2^sG_o$ with $G_o$ the product of the set of
$\lfloor s^2/(20\ln s)\rfloor$ primes in $[s^2/8,s^2/2]$.
Each of $c,d_1$ is a product of $s$ ordinary slot primes
specified in §4, and the second multiplier is $2\ell d_1$
for $\ell\equiv3\bmod4$ prime in $(Y,2Y)$. Write $\mathfrak P$
for the sum of $1/(2c\ell d_1)$ over the multiplier pairs
in Gap walk. Use the same auxiliary primes $z_1,z_2,z_3$
and the same prefix condition
$$
  2^{R_0}\mid P_{n-1},\qquad R_0=\lfloor2B-B^{4/5}\rfloor,
  \qquad P_2=0,\quad P_i=2P_{i-1}+a_i,\quad a_i=\varphi(i)/2\ (i\ge3).
$$
There are $\gg X\mathfrak P/L^2$ centers of one type
$$
 n=cp,\qquad n+1=2\ell d_1 z_1z_2z_3 w_0
$$
where $p$ is prime and $w_0$ is either prime or the product
of two distinct primes, with the size restrictions of
Gap walk §2. Keep that type throughout the construction. Work
in $[2.45X,2.65X]$ so the positions fit at every scale
of the cell. This is a fixed proportional subinterval
for [the large multiplier estimate](chen-large-uniform.md)
at scale $2X$, applied as in [Short §2](chen-short.md).
Use the same conductor exclusions, shrinking the
fixed semiprime upper band width first if necessary. The
predecessor and other upper counts apply on the original
larger interval.

All primes of the first multiplier $c$ and of the odd
part of the second multiplier exceed every prime of $Q$.
Both large-prime tests also avoid these primes. Thus
$n,n+1$ avoid zero modulo every odd prime of $Q$.
Group by $W_n=2a_n+a_{n+1}$ and $n\bmod Q$, with at most
$O(X\mathcal R/G)$ keys since $G\mid2W_n$. The surplus in Gap walk from
[the supply equation (3)](chen-sums.md) is exponential
in a fixed positive multiple of $B^2/\ln B$, so Cauchy
gives $\gg E_0/\mathcal R$ pairs oriented by $n>v$, with
$Q\mid n-v$, where $E_0=XG\mathfrak P^2/L^4$.
The level, tail and fixed-power deletions of Gap walk §2
still cost $o(E_0/\mathcal R)$ since $\mathcal R=L^{o(1)}$.
Use the visibility deletion there as well. Thus
$$
  W_n=W_v,\qquad
  1+v_2(a_n-a_v)<R_0<1+v_2(P_{n-1}-P_{v-1})\le .9X,
  \qquad a_n\ne a_v .
$$
The three prefix levels are the entering level
$1+v_2(P_{n-1}-P_{v-1})$, the lower middle level
$1+v_2(a_n-a_v)$ and the entering level plus two.
This follows by applying the recurrence twice and using
$W_n=W_v$. We defer removing nearby $\ell,\ell'$ until
after imposing the congruence in the upper count.

In the notation of Fixed walk an earlier tuple on each
side gives the data
$$
    c,\ C_*=\varphi(c)/G,\quad
    u=2\ell d_1\prod_{i\le j}z_i,\quad b_*=\varphi(u)/G .
$$
For the prime type take $j=2$, $t=z_3$, $q=w_0$.
For the other type take $j=3$, $w_0=tq$ with $t<q$.
Apply primes on symbols to the second tuple with center $v$.
For fixed $t,t'$ use
$$
 \begin{split}
 H&=(2C_*u+cb_*)t-cb_*,\qquad g=(H,H'),\\
 E&=cutH'-c'u't'H,\qquad V=Xg/(GHH'),\\
 T(n)&=2C_*(n/c-1)+b_*(t-1)((n+1)/(ut)-1).
 \end{split}
$$
This $H$ is now the arithmetic step in the weighted-sum
coordinate. On each contributing line $T(n)=2W_n/G=T'(v)$
and the gap changes by $E/g$ per unit parameter. We have
$4\Vert g$, $g\mid D_0\ne0$, $|D_0|\le T_{\min}^{.001}$,
$V\ge X^{\delta_1}$ for a fixed $\delta_1>0$, with $t,t'\ge T_{\min}$
in fixed power ranges. Choose the hierarchy of Gap walk §4.1
with slack, so $V/Q\ge X^{\delta_1}$,
$T_{\min}\le X^{\delta_1/10}$ and $HH'\le X^{1-3\delta_1/2}$.
This is possible by taking $\delta_1$ strictly below
the semiprime band saving, taking $T_{\min}=X^{\delta_1/10}$
in that case, and then choosing the auxiliary exponents
sufficiently small. Explicitly with
$A_*=2C_*u+cb_*$ the determinant of Fixed walk §1 is
$$
 D_0=(cA_*)(c'A_*')(\mathcal D-\mathcal D'),\qquad
 \mathcal D=2C_*(1+1/c)-2C_*ub_*/A_* .
$$
Use $\mathbb E_*$ as in Fixed walk, the sum over the two
tuples before $t,t'$ with weights
$1/(\mathfrak P^2cuc'u')$.

Define $P_Q$ on a line as the fraction of its parameter
classes modulo $Q$ with $Q\mid n-v$ and $p\nmid n(n+1)$
for every odd $p\mid Q$. Write $\Pi$ for the
product of slopes and pairwise determinants of the four
prime forms on the original line, and put
$$
       S_A^\circ(w)=
          \prod_{\substack{p\mid w\\p>8,\ p\nmid Q}}(1+A/p).
$$
For any fixed $A>0$ and positive integer $w\le T_{\min}^{.1}$
we will prove
$$
 \mathcal R\mathcal U\,
 \mathbb E_*\sum_{t,t'}\frac{g}{tt'}P_Q S_A^\circ(\Pi)
                       \mathbf1_{w\mid E}
          \ll_A w^{-1/4}.                                    \tag{4}
$$
Only contributing lines enter. At $w=1$ the right side
can be multiplied by $O(\tau)$ if $|\ell-\ell'|<\tau Y$
for any sufficiently small fixed $\tau>0$, for large scales
depending on $\tau$. An $o(1)$ error is allowed there.

The normalization uses an upper bound for the joint
distribution of $(c,C_*)$ at the small primes of $Q$,
in the **upper counting measure**. The actual Chen
centers need no such equidistribution.

## 3. Localizing the line weight at primes of the modulus

It suffices to prove (4) for $w\le L^{10}$. For larger
$w$ omit $P_Q$, use (5) of Fixed walk with exponent
$.1$, and absorb $\mathcal R\mathcal U=L^{o(1)}$.
Write $w=w_s w_b$, with $w_s$ supported on primes of $Q$
and $(w_b,Q)=1$. For each $p\mid Q$ write
$e=v_p(Q)$ and put
$$
   K_p=\lceil 40B/\ln p\rceil,\qquad
   r_p=K_p+e+10,\qquad R_*=\prod_{p\mid Q}p^{r_p},\qquad Q_*=2R_*.
$$
Then $\ln Q_*=O(B^{3/2})$. Discard the lines with
$v_p(g)>K_p$ for some $p\mid Q$ at normalized cost
$O(L^{-30})$. Indeed at odd primes sum over $d=g/4$
dividing $D_0$. Each constraint $d\mid H,H'$ costs
$O(1/\varphi(d)^2)$ in the reciprocal prime sums by
Brun–Titchmarsh and the primitivity $(2C_*u+cb_*,cb_*)=4$.
For $p^{K_p}\mid d$ the sum of $d/\varphi(d)^2$ over
these divisors is $\ll p^{-K_p} B^{O(1)}$ by the Euler
product and Mertens. Use the pointwise sieve bound
$S_A^\circ(\Pi)\ll_A B^{O_A(1)}$, and sum over $p$.
The two-part of $g$ is already fixed.

Write $g_s$ for the part of $g$ on primes of $Q$, $g_b=g/g_s$.
To compute the local weight including at two, set
$x=(n+1)/2$, $y=(v+1)/2$, $u=2d$ and
$$
 \begin{aligned}
  A_c&=C_*/c,\qquad B_t=b_*(t-1)/4,\\
  f(x)&=T(2x-1)/4=
     \frac{(2x-1)A_c-C_*}{2}
                  +B_t\left(\frac{x}{dt}-1\right),\\
  \lambda&=A_c+B_t/(dt)=\frac{H/4}{cdt},\qquad
  E=8(cdt)(c'd't')(\lambda'-\lambda).
 \end{aligned}
$$
The denominators $cdt$ are units at all primes of $Q$.
The first numerator in $f$ is even, and $B_t$ is integral
since $v_2(b_*)=3j+1$. Thus $f$ is affine over the local
rings. Its values modulo $R_*$ are determined by the tuple
residues modulo $Q_*$. In particular, in $B_t$ divide two
factors $z_i-1$ by two before multiplying, using $j\ge2$.
Use the explicit products throughout when upper bounds
allow tuples without the original coprimality filters.

Let $Q_1=Q/2$, $Q_o$ the odd part of $Q$ and
$W=w_s/(w_s,8)$, so $W\mid R_*$. On every remaining
contributing line we have the exact identity
$$
 \begin{aligned}
 g_sP_Q\mathbf1_{w_s\mid E}
 &=\mathcal L,\\
 \mathcal L
 &=4R_*\,\mathbb E_{x,y\bmod R_*}
   \mathbf1_{\substack{x\equiv y\bmod Q_1,\ (x(2x-1),Q_o)=1\\
                f(x)\equiv f'(y)\bmod R_*,\
                \lambda\equiv\lambda'\bmod W}} .
 \end{aligned}                                                   \tag{5}
$$
Indeed the common factor of the two slopes at $p\mid Q$
is $p^{v_p(g/4)}$. The equation is consistent on a
contributing line, so its probability modulo $R_*$
is $(g_s/4)/R_*$. After division by the common factor
the solution modulo $p^{r_p-v_p(g/4)}$ has primitive
direction
$$
                   (cdtH'/g,\ c'd't'H/g).
$$
These are the actual increments of $x,y$, with at least
one coordinate a unit. The remaining precision covers
$Q_1$ at every prime. Thus the solution law reduced
modulo $Q_1$ is uniform on the original line. This is
also the law induced by a uniform line parameter modulo
$Q$, and the gap and unit tests in (5) depend only on
this reduction. The slope test is equivalent to $w_s\mid E$.
In the upper bound $\mathcal L$ remains a nonnegative
function of tuple residues even without line consistency.

## 4. Mixing the first multiplier

An allocation in [Sums §3](chen-sums.md) partitions
the primes of $G_o$ among $s$ boxes of products $u_i\le e^{6s}$.
In each box choose a prime $1+2u_i v_i$ in $[Z_0,Z_0^2]$,
$Z_0=X^{\epsilon_0/s}$, where $\epsilon_0>0$ is the small
fixed exponent of that construction and all prime factors
of $v_i$ exceed $L^{100}$. Thus
$$
       c=\prod_i(1+2u_i v_i),\qquad C_*=\prod_i v_i .
$$
All $u_i$ are odd units modulo $Q_*$. Fix the allocations
and all slots of the first tuple except eight such slots,
which are available for large $X$. For these eight the
normalized reciprocal choices are majorized, on residues
modulo $Q_*$, by an absolute constant times the independent
uniform $v_i$ with both $v_i$ and $1+2u_i v_i$ units.

Here is a direct check. In a full dyadic interval for the
slot prime of size $Z$, prescribe an allowed class of
$v_i$ modulo $Q_*$. Sieve $v_i$ through $L^{100}$ and
$1+2u_i v_i$ through $Z^\sigma$ for sufficiently small
fixed $\sigma>0$, excluding primes of $Q_*$. The elementary
upper sieve of [Collision §2](chen-collision.md) gives
$$
    \ll \frac{Z}{u_i Q_*\,B\ln Z}
                \prod_{\substack{p\mid Q\\p>2}}(1-2/p)^{-1}.
$$
Indeed before the first cutoff two classes are removed
apart from primes of $2u_i$ (with bounded product loss),
then one class. The same band truncations with at most
two classes per prime have negligible rounding error since
$Q_* u_i=Z^{o(1)}$. Divide the reciprocal sum by the
slot lower bound $\gg1/(B u_i)$ from
[Short §1](chen-short.md). This gives the asserted
bound, since the number of allowed classes is
$(Q_*/2)\prod_{p\mid Q,\ p>2}(1-2/p)$.
As in Fixed walk, one can remove the coprimality filters
when majorizing independent slots, at bounded cost on the
whole allocation, with the same permutation multiplicities.
The absolute constant for eight slots is incurred once.

### A joint density bound

Under the uniform residue choices, $(c,C_*)$ has density
bounded by an absolute constant relative to two independent
uniform units modulo $Q_*$. To prove this, work at $p^r\Vert Q_*$.
A nonconstant character on the two unit groups gives the
one-slot Fourier coefficient
$$
             \mathbb E_x\chi(x)\psi(1+a x),\qquad a=2u_i ,
$$
with the two unit conditions. Let $p^b$, $b\ge1$, be the
larger conductor. Reduce to $p^b$ and extend characters
by zero on nonunits. We claim
$$
            \left|\sum_{x\bmod p^b}\chi(x)\psi(1+a x)\right|
                        \ll p^{b/2}.
$$
If only $\chi$ is primitive modulo $p^b$ and $b\ge2$,
summing the last digit of $x$ gives zero. If $b=1$ and
$\psi$ is trivial, the sum has modulus at most one.
Otherwise $\psi$ is primitive. In the absolute square
substitute $x=vy$ and $z=y/(1+ay)$ to get
$$
 \sum_{v\ {\rm unit}}\chi(v)
   \sum_{\substack{z\ {\rm unit}\\1-az\ {\rm unit}}}
                         \psi(1+a(v-1)z).
$$
Write $h=\min(b,v_p(a(v-1)))$, using $h=b$ for $v=1$.
If $h\le b-2$, varying the digit of $z$ at $p^{b-h-1}$
preserves the unit conditions and sums $\psi$ over all
last digits of its argument. This gives zero, by primitivity
on a unit and by the extension elsewhere. At odd $p$ the
case $h=b-1$ costs $O(p^{b-1})$ per $v$. For $b\ge2$
this is a nontrivial additive character sum modulo $p$
missing two classes and repeated $p^{b-1}$ times. For
$b=1$ it is a nontrivial multiplicative character sum on
an affine argument missing two classes. There are at most
$p$ such $v$ and just one with $h=b$ at odd $p$. At two,
$v_2(a)=1$ leaves at most four $v$ in the last two cases
together, so the trivial inner bound suffices. This proves
the claim.

The number of allowed $x$ modulo $p^b$ is $\gg p^b$.
There are at most $p^{2b}$ pairs of characters of larger
conductor $p^b$. After eight independent factors, the sum
of moduli of nonconstant coefficients is therefore
$O(\sum_{b\ge1}p^{-2b})=O(p^{-2})$ uniformly in $r$.
Fourier inversion and the Chinese remainder theorem give
the claimed bound. Fixed unit multipliers in the remaining
slots only translate the distribution.

### Averaging the local expression

Apply this majorization independently to the first multiplier
of **each tuple**. Under the resulting uniform measure,
$(A_c,C_*,A_c',C_*')$ are independent uniform units modulo
$Q_*$ since $(c,C_*)\mapsto(C_*/c,C_*)$ is bijective.
Fix all other tuple data. In (5) the gap and unit tests
on $x,y$ have probability $Q_1^{-1}\prod_{p\mid Q_o}(1-2/p)$.
Condition on any such $x,y$ and write $p^r\Vert R_*$,
$j'=v_p(W)$.

At odd $p$ with $j'=0$, multiplying the equation in (5)
by two gives a prescribed sum of four independent uniform
units modulo $p^r$, since $2x-1,2y-1$ are units. Its
probability times $p^r$ is at most $1+(p-1)^{-3}$.
Indeed a nonconstant additive character on the units has mean
zero except at order $p$, where the mean is $-1/(p-1)$.
Use orthogonality for the sum of four draws.

For $j'>0$ first constrain $A_c$ given $A_c'$ by the
slope test, at probability at most $1/\varphi(p^{j'})$.
The remaining equation at odd $p$ determines $C_*$
given $C_*'$ with probability at most $1/\varphi(p^r)$.
At two, with $A_c,A_c',C_*'$ fixed, the first term
of $f(x)$ is uniform modulo $2^r$ since $C_*$ is uniform
odd modulo $2^{r+1}$. This works also at $j'=0$.
Multiplying these bounds and using $W\ge w_s/8$ gives
for every fixed $\beta>0$
$$
 \mathbb E\mathcal L
   \ll Q^{-1}\prod_{p\mid Q_o}(1-2/p)\,
        W^{-1}\left(\frac W{\varphi(W)}\right)^2
   \ll_\beta w_s^{-1+\beta}Q^{-1}\prod_{p\mid Q_o}(1-2/p).
                                                               \tag{6}
$$
Here the expectation is over the designated ordinary slots.
After multiplication by $\mathcal R\mathcal U$ the local
factors at odd $p\mid Q$ apart from the $w_s$ bound are
$(1-2/p)^2(1-1/p)^{-4}=1+O(p^{-2})$.

## 5. Combining the complementary sieve with the local bound

We detail the order of summation in (4). We only use
$w_b\le L^{10}$ below. The following is the calculation
of Fixed walk §§2–3 with primes of $Q$ omitted and
the local factor $\mathcal L$ of (5) retained. This factor
depends only on residues modulo
$Q_*$. In this section a uniform unit average modulo $Q_*$
can always replace the actual reciprocal prime sum of
a free prime on a fixed power range when applying the stated upper
bounds, with a bounded factor per free prime. The initial
tuple through the ordinary slots need not be uniform.

First fix both earlier tuples. In the complementary part
sum over $d=g_b\mid D_0$ coprime to $Q$, with weight $d$.
The two congruences $d\mid H,H'$ and $w_b\mid E$ have
fraction among unit classes mod $[d,w_b]$ at most
$$
      \frac1{\varphi(d)^2}\frac{w_b}{\varphi(w_b)}
                   \frac{(w_b,B_0)(d,w_b)}{w_b},
                \qquad B_0=cuc'b_*' .
$$
This is [Fixed walk (4)](chen-fixed-walk.md) (dropping
$C_2$ from the numerator gcd). To include the remaining
sieve factor put $D_*=D_0 c C_* u b_* c'C_*'u'b_*'$.
Omit the primes of $w_bD_*$ in $S_A^\circ(\Pi)$ at cost
$S_A^\circ(w_bD_*)$. Primes above $L^2$ have total cost
$1+o(1)$ by $\ln(2|\Pi|)=O(L)$. At all other primes $p\le L^2$
outside $Q$ a forbidden pair $(t,t')$ has relative size
$O(1/p)$ by the two linear Laurent coefficients in
Fixed walk §3. Expand the product over these primes,
truncating squarefree divisors at $X^\xi$ for small fixed
$\xi$ as there. The tail is $o(1)$ pointwise. Apply
Brun–Titchmarsh to the two primes in their fixed power
ranges at the combined modulus, also fixing their unit
classes modulo $Q_*$. This is valid since the additional
factor $Q_*=X^{o(1)}$ preserves the strict size margin,
and the complementary modulus is coprime to $Q_*$. In the tail
bound keep the other congruences. The resulting product
costs $\prod_p(1+O_A(1/p^2))$. Summing over $d$ as in
Fixed walk (3), on the lines remaining after §3 we have
$$
 \sum_{t,t'}\frac{g}{tt'}P_Q S_A^\circ(\Pi)
        \mathbf1_{w\mid E}\ll_{A,\beta} w_b^{-1+\beta}
    S_{A'}^\circ(D_*) (w_b,B_0)
       \ \mathbb E_{t,t'\ {\rm units}\bmod Q_*}\mathcal L       \tag{7}
$$
for any fixed $\beta>0$. The harmless $w_b$ divisor and
Euler factors fit in $w_b^\beta$. This estimate keeps
$D_0\ne0$ on the earlier tuples. The initial majorization
used only the necessary divisibility of $g_b$ and the
local factor dominating $g_sP_Q\mathbf1_{w_s\mid E}$.

Next fix the allocations, all ordinary slots, and both
$\ell,\ell'$. Average over the bounded number of auxiliary
primes $z_i,z'_i$ in the earlier tuples, allowing the
unrestricted reciprocal choices on their fixed power
ranges. We claim that for every prescribed list of unit
classes modulo $Q_*$ their reciprocal weight with factor
$S_{A'}^\circ(D_*)(w_b,B_0)$ is at most
$$
  \frac{O_{A,\beta}(1)}{\varphi(Q_*)^{2j}}
                     w_b^\beta (w_b,\ell(\ell'-1)) .          \tag{8}
$$
For clarity, the denominator here counts the $2j$ auxiliary
primes before $t,t'$ in the common type. Extra congruence
conditions at two and other exclusions
can be dropped in this upper bound.

To verify (8), the factors other than $D_0$ in $D_*$
through $L^2$ involve only $\ell,\ell-1,z_i,z_i-1$ and
their primed versions. The product $S_{A'}^\circ$ on
$\ell,\ell-1$ is bounded **pointwise**, since their size
is $O(B^a)$ and all primes up to $\lfloor\sqrt{\ln((m+1)\ln2)}\rfloor$
are omitted. Ordinary slot primes and rough residuals
have no factors through $L^2$. For the others the
expansion from Fixed walk §2 outside $Qw_b$ uses CRT
in the auxiliary primes exactly as in the preceding
paragraph. For $D_0$ condition on everything except
$z_j,z'_j$ as there. Outside primes in the earlier
factors the determinant is a nonzero polynomial of
bounded degree in this pair, so its zero set costs
$O(1/p)$. The resulting bound has every fixed moment,
also after prescribing classes at any further modulus
dividing $w_b$, with the corresponding unit-class
fraction. Keep $D_0\ne0$ when estimating the pointwise
truncation error. The expansions use primes away from
$Qw_b$, the omitted primes of $w_b$ cost $w_b^{o(1)}$,
and the modulus $Q_*w_b X^\xi$ fits below the square
root of every relevant lower endpoint. The determinant
test may be dropped at primes in the earlier factors at
the cost of increasing their Euler weight, precisely as
in Fixed walk (1).

Finally at primes of $w_b\le L^{10}$ the only possible
factors of $B_0$ outside $\ell(\ell'-1)$ come from
$\prod_i(z'_i-1)$, since all other slots or residuals
are too large or rough, and $2\nmid w_b$.
Expand the gcd by majorizing it by the divisor sum,
distribute each divisor among these boundedly many
slots and use the extra congruences $z'_i=1$ at the
assigned moduli. The product of the unit-class fractions
for a divisor $d'$ is $\ll_\beta (d')^{-1+\beta/3}$.
The number of assignments, the divisor count and the
Euler loss fit in the remaining $w_b$ power by choosing
the auxiliary exponents sufficiently small. This proves
(8), including split prime powers.

After (8) the average in (7) can thus use uniform
auxiliary residues, with the indicated upper factors.
The local costs (6) now apply to the ordinary slots
without any other dependence on their first multipliers
in the majorant. They are uniform in all remaining
residues. Average $(w_b,\ell(\ell'-1))$ with the
normalized reciprocal weights of $\ell,\ell'$ at
cost $\ll_\beta w_b^\beta$, by the two small-prime
estimates in Fixed walk §2. Indeed a divisor of $\ell'-1$
costs $O(1/\varphi(d'))$ through $Y^{1/3}$, and
$O((\ln Y)/d')$ above, and a nontrivial divisor of
$\ell$ costs $O((\ln Y)/d')$ with $d'>Y$. At $w=1$
the further constraint $|\ell-\ell'|<\tau Y$ costs
$O(\tau)$ directly by Brun–Titchmarsh for fixed $\tau$.
No divisibility modulus has been imposed on these two
small primes during the local calculation. This proves
(4) with room to spare, for example by taking $\beta=.05$.

## 6. Fourier bound in the normalized gap

Use the fixed-walk nonnegative line sieve on each allowed
parameter class modulo $Q$, **omitting primes dividing
$Q$**. At frequency zero its total, normalized by
$E_0/\mathcal R$, is bounded by (4). Indeed a class has
parameter interval of length $O(V/Q)$, and the independent
mean is $O(L^{-4}\mathcal U S_A^\circ(\Pi))$. Summing over
$QP_Q$ classes gives the factor $VP_Q$. As usual one
may pad the parameter intervals to length comparable
to $V/Q$. By the nearby-$\ell$ part of (4) we can
discard all edges with $|\ell-\ell'|<\tau Y$ at the
cost of less than half the supply for small enough
fixed $\tau$. Hence
$$
        |E|\asymp GHH'/Y,\qquad n-v\asymp X/Y
$$
by [Fixed walk (7)](chen-fixed-walk.md), and the coefficient
of $tt'$ in $E$ is nonzero. These are the retained edges
of §1. Their count is $\asymp E_0/\mathcal R=X^{1+o(1)}$.
All remaining gaps are
positive multiples of $Q$, larger than $m^{1.08}$ and
smaller than $.075X$. The positions and admissible odd
pairings are those of Gap walk. For each pair choose a
depth $K\in[1.01X,1.02X]$ by the translated-prime
argument of [Strict rectangles §2](strict-rectangles.md),
so $n-1-K$ is prime $3\bmod4$ and $v-1-K$ has even
half-totient. The fixed positions are $+(n-1-K)$ and
$-(v-1-K)$ at the three depths $K,K+1,K+2$.
The same prime lower bound $\gg X/L$ holds on this
fixed subinterval, with the original upper counts for
the second site. Thus the odd pairing and visible levels
through $.9X+2$ fit throughout the cell. The scan uses
depth $K+3u+2-v$ on the same positions, in the ranges of
[the two-position scan](mobius-digit.md#1-the-two-positions).
The test in
[Disjoint §1](paired-disjoint.md) uses the size of the
whole gap $F\ge m^{1.08}$, with $4\mid F/3$ and $Q_x\mid F/3$.

Let $\nu$ be the sum of these line majorants on the
integer variable $(n-v)/Q$, normalized by $E_0/\mathcal R$.
On a fixed class the increment of this variable is
$E/g$, just as for the old unconstrained gap. The
uniform probability measure on the retained edges,
pushed forward to their normalized gaps, is dominated
by $O(1)\nu$. We obtain
$$
                 \int_0^1|\widehat\nu(\alpha)|^{2k}\,d\alpha
                                     \ll QY/X                  \tag{9}
$$
for a fixed $k$.

Here are the parameter changes from Fixed walk §4.
By §2 every $V/Q$ is at least $X^{\delta_1}$, with slack in
the original power margins for $HH'$. The line Fourier estimate there
holds with $V$ replaced by $V/Q$, the new independent
mean above, and unchanged factor
$h^{-1/2}(1+(V/Q)|\zeta|)^{-1}$ for the reduced approximant
$\alpha E/g=h_1/h+\zeta$. Use $0<\gamma<\delta_1/20$,
$h\le (V/Q)X^{-\gamma}$ and $|\zeta|\le 2QX^\gamma/(hV)$.
Indeed prescribing primes of $h$ in the band truncations
costs at most the original $O(C_1^{\omega(h)}/h)$, with
zero main term if the required primes were omitted.
Total line errors are negligible even paying $Q=X^{o(1)}$,
by the original length bound. For $2\le R\le X^\rho$
with $0<\rho<\gamma$ sufficiently small that
$X^\rho\le T_{\min}^{.001}$, the terms with $h$ or
$(V/Q)|\zeta|$ exceeding $R^{1/64}$ cost $O(R^{-1/128})$
by (4). The rest have
$$
             \|h\alpha E\|\le R^{1/32} QGHH'/X .
$$
Approximate $\alpha$ by a reduced $z/q$ with
$q\le X^{1-\delta_1/2}$ and error $\le2/(qX^{1-\delta_1/2})$.
For $q\ge T_{\min}^{.1}$ the large-denominator count
in [Gap walk §4.2](chen-gap-walk.md) is unchanged up
to $X^{o(1)}$ from $Q$. The normalization also costs
$X^{o(1)}$. Its fixed power saving still beats $R^{-1/128}$.
Otherwise the small-denominator calculation gives
$$
          q\mid hE,\qquad
          |\alpha-z/q|\ll R^{1/32} QY/X.
$$
For $q>R$ apply (4) at $w=q/(q,h)>R^{63/64}$ and sum
over $h\le R^{1/64}$. This again costs $O(R^{-1/128})$.
The remaining arcs have measure $O(R^{2+1/32}QY/X)$.
Use the mass bound on the first arcs, then sum dyadically.
For $k=\lceil1000/\rho\rceil$ the series with exponent
$2+1/32-2k/128$ converges and the last complement costs
$o(X^{-1})$, proving (9).

For any subfamily of fraction $\ge\delta$ the probability
measure on normalized gaps is dominated by $O(1/\delta)\nu$.
By positivity and Fourier inversion two independent
$k$-sums from this measure collide with probability
$O_\delta(QY/X)$. This gives (2) by Cauchy.

## 7. Models and rational approximations at prime-dependent scales

Return to the notation of §1. Let a sequence of cells and
pairs be given, each with at least an $\eta$ fraction of
legal primes failing (1) for coefficients tending to zero,
each prime at a scale of the cell and with a prescription
at which no start succeeds. All these scales
have the same bit length and legal prime set. They have
at most two short cutoffs, so pass to a fixed positive
fraction with the same cutoff. Thus the functions
$z=e(Z_\infty)$, $w=e(Z_{L_x}-Z_\infty)$ of
[Signed mean §2](paired-intact-signed-mean.md) are common. Use the interval
$I=[2.56X,2.63X]$ inside every scan, with $X$ the first scale.
Let $N_p$ be the row count at the chosen scale for $p$,
$D=M\max_p N_p$, $M=m^3$. All $N_p\asymp D/M$.
The retained prime family $\mathcal P$ has size
$\gg_\eta M/\ln M$ by the prime number theorem and
$O(m^2/\ln m)$ exclusions from the step condition.

### A single model

At each $t\in I$ the reference witnessing failure has actual
cosine mean $C_i^p(t)=\mathbb E_r\cos(2\pi A_{r,i}(t))\ge\rho-o(1)$.
Indeed the right hand side of (1) is $o(1)$ and the omitted mean
is $\rho+o(1)$, $\rho=\exp(-1/(8\ln2))$, by Signed mean §2.
The [periodic model](paired-intact-model.md)
applies with $N_p$ in place of a common $N$. Here are details
since an additive error in row counts would be inadmissible
in (1).

First obtain (4) of that proof with $T=D$. If it fails,
a positive proportion of the family contributes a fixed
positive amount at the same offending root and even shift.
Bin these primes by $N_p$ into $O(\ln M)$ bins of relative
width $O(1/\ln M)$. One such bin has $M^{1-o(1)}$ primes.
In this bin use one representative scale. Every remote
mean changes by $O(1/\ln M)$ by the symmetric difference
of the row intervals. The hypothesis of
[Many §8](paired-intact-many.md) holds on $I$ with
common row count at that scale. Its localized (18) and
difference argument give (4) of the model for the bin,
a contradiction. The fixed factor in $T$ is harmless since
that estimate allows any fixed enlargement.

The remaining proof of the model uses the full positive
fraction. In (5)–(8) there, the common $D$ is unchanged.
In (9)–(11) use the actual $N_p$ for each prime, the
omitted mean at its own scale and sliding cost $2/N_p$.
A fixed excursion on one class still costs $\gg D/M$
sites, a class has size $\asymp D/M$, and the actual
remote list is a positive fraction of such a class in a
sufficiently enlarged segment. All counting and mean-square
estimates therefore continue to hold.

To spell out the conclusions used below, write
$\mathcal A_p f(t)=\mathbb E_r f(t+2rh)$ for each original
row average. The model gives a single $k\bmod d_*$, with
$$
 \begin{gathered}
        Z^*(t)=e(2^tk/d_*),\quad U(t)=z(t)/Z^*(t),\\
        F_p(t)=Z^*(t+h)/Z^*(t),\quad
        x_p(t)=U(t+h)/U(t),\qquad l_p=|1-x_p|,\\
        \xi_F=k/(2^H+1)\pmod1,\qquad \Xi(t)=e(2^t\xi_F).
 \end{gathered}
$$
Thus $U$ equals $U_k$ in §1. On strict concentric interiors
of $I$ the model gives, uniformly,
$$
 \mathcal A_p e(D_{L_x})(t)=\rho F_p(t)+o(1),\qquad
         x_p(t)=1+o(1)\quad\text{if }|1-\Xi(t)|
                             \text{ stays bounded below}.
$$
Here $F_p(t+2H)=F_p(t)$ and $F_p(t+h)=\Xi(t)F_p(t)$ by
the geometric sum. In particular, as in Signed mean (5),
$$
                 \min(l_p(t),l_p(t+h))=o(1).                 \tag{10}
$$
Indeed if $\Xi(t)=1+o(1)$, the witnessing cosine bound and
the $o(1)$ reference tail force one of $e(D_\infty(t))$,
$e(D_\infty(t+h))$ to be $F_p(t)+o(1)$, and both model
targets are within $o(1)$ of that value. Otherwise pass
to a subsequence of positive separation and use the model.

### Comparing the same second differences across strides

Fix an interior root $t$, put $U_j=U(t+jH)$, and let
$1\le d\le M$ be odd. By (8) of the periodic model, for
every fixed $A>0$,
$$
  \sup_{|v|\le12M}\mathbb E_{|j|\le AD}
                        |U_{j+v}-U_j|^2=o(1).
$$
We need this on the class of multiples of $d$. For each
$|i|\le\lfloor D/d\rfloor$ let $B_i$ be the interval of
indices of radius $6M$ about $id$ and $a_i$ the pairwise
mean squared oscillation of $U$ in $B_i$. Each ordered
pair lies in $O(M/d)$ such intervals. Summing the preceding
bound over the shifts first, the total before multiplicity
is $o(DM)$. Dividing by $|B_i|^2$ after counting multiplicity
gives $\sum_i a_i=o(D/d)$.

At any individual index $j$ and for each prime $q\in\mathcal P$,
(10) at $t+(j-q)H$ supplies a move by $q$ or $-q$ preserving
$U_j$ to $o(1)$. Two such moves with independent primes
reach $\gg_\eta M$ distinct sites by the prime collision
bound of the periodic model §3. In detail each of the four
signed sum laws has squared atom masses summing to
$O_\eta(1/M)$, and the law with adaptive signs is dominated
by their sum. Apply this at $id$ and $id+d$. Both sets of
sites lie in $B_i$, so
$|U_{id+d}-U_{id}|^2\ll_\eta a_i+o(1)$.

Take $b=dH$. Then $R_{b,F}(t)=e(\Delta_b^2 Z_\infty(t))$,
since the small-prime part is affine on every $b$-progression
and the full totient part gives exactly the displayed scalar
in §1 after dropping integer prefixes. The model second
difference is $e(2^t\xi_F)$, because
$$
  \frac{k(2^{dH}-1)^2}{d_*}
      =\frac{k}{2^H+1}
        \big(1+2^H+\cdots+2^{(d-1)H}\big)^2
         \equiv \xi_F\pmod1
$$
for odd $d$. The model is constant at $t+ib$ for even $i$.
Using two consecutive chords in the class estimate gives
$$
 \mathbb E_{\substack{|i|\le\lfloor D/d\rfloor\\ i\ {\rm even}}}
          |R_{b,F}(t+ib)-e(2^t\xi_F)|^2=o(1) .                \tag{11}
$$
The end cost is $O(d/D)$. This remains true on a longer
centered list by covering with such blocks at even offsets
with bounded overlap, provided their roots stay in a
controlled interior. In §1 the list radius
$\lceil2M X^{.8}\rceil$ is sufficient for both cells even
if $M$ changes at a bit boundary. Its physical displacements
are at most $X^{.8+.1/\ln 2+o(1)}=o(X)$ by the prime
number theorem. This proves the uniform estimate used there.

### A weighted comparison for trivial parity

Suppose $\Xi\equiv1$. We need $x_p=1+o(1)$ **pointwise**
for the rational approximation. We give the changes to
[Signed mean §§4–6,8](paired-intact-signed-mean.md) and
[Spread §§3–4](paired-intact-spread.md) with the prescriptions
and prime-dependent scales above. Write
$$
 \begin{aligned}
 w_p(t)&=w(t+h)/w(t),& W_p(t)&=\mathcal A_p w_p(t),\\
 T_i(t)&=D_\infty(t+ih)-D_m(t+ih),&
 Q_i(t)&=\overline{x_p(t+ih)},\\
 d_p(t)&=l_p(t)^2/2,&
 u_0(t)&=\min(1,|1-w(t)|),\\
 E_p(t)&=2(u_0(t)+u_0(t+h))l_p(t),&
 R_p(t)&=\Re(w_p(t)(1-x_p(t))).
 \end{aligned}
$$
At the model's $k$ and the failing prescription for $p$ use
$$
   F_p^{\rm var}(y)=\sum_{u=0}^{3h}
          (\mathbf1_{u=0}+\nu_{p,y}(u))G_{p,k}(y,u).
$$
We have
$\mathcal R_p\le\mathcal A_p F_p^{\rm var}$ since translating
by $2rh$ preserves the residue of the prescription.

At every interior start we claim
$$
 \mathcal A_p(d_p-E_p)(t)
 \le o(1)\big(\mathcal A_p(l_p+F_p^{\rm var})(t)+
                               l_p(t)+l_p(t+h)\big).          \tag{12}
$$
Indeed at the witnessing reference $Q_i=1+o(1)$ by the
model, and $R_p\ge d_p-E_p$. With
$\Gamma_p=\mathcal A_p(w_p(x_p-1))$ we have exactly
$$
 -g_{i,p}=\Re\big(e(T_i)Q_i\Gamma_p+
                              e(T_i)W_p(Q_i-1)\big).
$$
Since $W_p=\rho+o(1)$ and $T_i=o(1)$, the real part of the
second term is at most $o(1)l_p(t+ih)$. For the first,
$|\Gamma_p|\le\mathcal A_p l_p$ and
$-\Re\Gamma_p=\mathcal A_p R_p$. Finally
$e(Y_{r,i}(t))=x_p(t+2rh)Q_i(t)$ gives
$H_0+H_1\ll\mathcal A_p l_p+l_p(t)+l_p(t+h)$.
Strict failure with a vanishing coefficient proves (12)
without any selection of starts.

Fix $t_0$ in the middle half of $I$. In brackets use a
uniform prime mean summed over $j,s$ with weights
$$
 e^{-.0001|j|/D}\omega(s),\qquad
 y=t_0+jH+s,\qquad
 |j|\le10^6mD,\quad 0\le s\le S_0=6m^2 MH .
$$
Take precisely $\omega$ of Spread §4 for these prescriptions
at $t_0$, averaging over the retained primes. Thus
$\omega(0)\ge1$, $\sum_s\omega(s)=400$,
$\omega(s)\le e^{.01}\omega(s+1)$ and
$$
   \sum_{s\le w}\omega(s)\mathbb E_p\nu_{p,t_0+s}(w-s)
                                        \le400\omega(w).
$$
Its mass above $S_0/2$ is
$O(e^{-c_1 m^2})$ for some fixed $c_1>0$, by the geometric
tail and maximum jump $6MH$. All shifts fit since $mDH=o(X)$.
Strips of fixed width in $D$ units at the spatial ends
cost $O(D e^{-90m})$.

Put $W=[l_p]$. Then
$$
 [d_p]\ge .49W-o(1),\qquad [E_p]\le .32W+o(1),\qquad
 [F_p^{\rm var}]\ll_\eta W+o(1).
$$
For the first two bounds use (14)–(17) of Signed mean,
with the time-weight substitution in Spread §4. Those
estimates use only the forward ratio bound, bounded total
time weight, vanishing terminal cost and relative $o(1)$
variation across any $O_\eta(M)$ spatial block. The local
omission bound applies at a representative scale since
$w$ is common. For the third use (3) and (5) of Spread
with the same weights. The active-block argument is unchanged,
and $G_{p,k}(y,v)\le G_*(y+v)$ there permits taking the prime
mean with the indicated averaged prescription.

In summing (12), each remote shift is by at most $8D$
spatial indices at fixed prime and time. Its weight ratio
is between $e^{-.0008}$ and $e^{.0008}$ off the end strips.
The local shift is smaller. Consequently
$$
  e^{-.0008}[d_p]\le e^{.0008}[E_p]+o(W)+o(1).
$$
Hence $W=o(1)$. At the root a chord of fixed positive
length would cost $\gg M$ by Signed mean (13) and
$\omega(0)\ge1$. Thus $x_p=1+o(1)$ uniformly throughout
the middle half.

### The rational approximation for bounded order

When the order of $\xi_F$ is bounded and nontrivial,
$|1-\Xi|$ stays uniformly bounded below, so the model
itself gives $x_p=1+o(1)$. Thus in either case of bounded
order $e(D_\infty(t))$ differs by $o(1)$ from the model
edge $F_p(t)$ of period $2H$ throughout the middle half.
For one retained prime use $t$ and $t+2H$ there, with
$a_1\le t\le b_1$ as in §1. The affine terms vanish in
$\Delta_{2H}\Delta_h Z_\infty$. Consequently
$$
      \|2^t A S\|=o(1),\qquad
      A=(2^F-1)(2^h-1)(2^{2H}-1)=2^{o(X)}.
$$
The size bound uses $F\ll X/Y$ and $h\le2MH=o(X)$.
The nearest integers to $2^t A S$ double exactly on this
interval. Taking the first such integer as $u$ gives
the approximation in §1 and completes the proof.
