# One fifth at a prescribed scale by comparing first events

**Theorem.** Fix $0<a_0<1/5$. At every sufficiently large
integer scale and every legal gap, a proportion $1-o(1)$
of the legal primes have more than $X^{a_0}$ starts on the
full scan satisfying both
$$
 C_i^{o,p}(t)-C_i^p(t)\ge
   \min(2^{-h_0},2^{|I|/8}\Delta_i(I))\qquad(i=0,1).           \tag{1}
$$
Use [the original odd pairing](paired-disjoint.md), frequency
one, the actual $N=\lfloor X^{.8}\rfloor$ rows in every trial
and the two original cutoffs. Here $I$ is the contributing tile
and $\Delta_i(I)$ is the maximum circular row discrepancy for
that reference over **all** legal primes, rows and starts on the
middle half of $I$, as in [the moments proof](paired-intact-moments.md).
The starts may depend on the prime. This counts both sizes of
gain together. Both gains are positive if $S$ is irrational.
Eventual exact agreement under rationality is still allowed.

Put
$$
 M=m^3,\quad h_0=2\Pi,\quad D=NM,\quad T=Dh_0,\quad
 \gamma=.1/\ln2,\quad f=.2-\gamma,\quad B=\ln m .
$$
Tile the scan by disjoint intervals of $m^4T$ starts, ignoring
a remainder. Write $g_p=\min_i(C_i^{o,p}-C_i^p)$. On the
complete tiles let $K_p$ count starts with $g_p>1/N$ and
$B_p$ count starts satisfying (1) with $g_p<1/N$.

Here is a more precise version. Fix also $0<a_1<.8+f$.
At least one of the following holds for a proportion $1-o(1)$
of the primes, with a common choice of bullet.

* $K_p>X^{a_0}$.
* $B_p>X^{a_0}$ or $K_p>X^{a_1}$, with this inner choice
  allowed to depend on $p$.

One can replace $a_1$ by $\max(a_1,a_0)$ to deduce the
first assertion. This does not separate a common size of
gain at exponent arbitrarily close to $1/5$.

We look backwards from the first occurrence of a row
error on each of two nested intervals. At the outer one,
the signed mean can be estimated by summing just its largest
errors. Two medians then bound the **absolute** remote mass
in terms of the mass inside the smaller interval. This bound
survives changing the time origin to the inner first event.
There, a near match to one of two possible reference errors
would force local periodicity of one of the two incident
edges at most vertices. The [receiver lemma](paired-intact-receiver.md)
rules this out.

## 1. Two families on a tile

Fix $.14<k<\gamma$ with $k+f>a_0$ and $0<\eta<.1$
with $.8-\eta+f>a_1$. Put $r_0=\gamma-k$. Suppose on a
contrary sequence that a positive fraction fails the first
bullet and another positive fraction fails the second.
There are $X^{f+o(1)}$ tiles. For each failing prime only
a vanishing fraction of tiles can violate the corresponding
local bounds below. Hence some tile $I$ has a positive
fraction in each family, using counts on $I$ alone,
$$
 \mathcal A:\quad K_p\le X^k,\qquad
 \mathcal B:\quad B_p\le X^k,\quad K_p\le X^{.8-\eta}.
$$
We do not assume any intersection.

There are at most $O(m)$ additional starts per prime with
$g_p=1/N$. Indeed in [the algebraic estimate §1](paired-intact-ties.md)
replace the right hand side of (3) by $2$ for the reference
attaining this value. The leading and constant coefficients
after clearing negative powers are unchanged and the bound in
(4) becomes $4N+1$. Under irrationality, (5)–(6) there give
$2^{t_2-t_1}\ll X\log(4N+1)$ for any two such times at
this prime. Under rationality there is eventual exact agreement
by the choice of gap. Thus in $\mathcal B$, even counting
both gains at least $2^{-h_0}$ without a size restriction,
we have at most $X^{.8-\eta+o(1)}$ successes per prime.

By [the angular estimate §§1–4](paired-intact-angular.md)
applied to $\mathcal A$ as in [the adjacent-start proof §1](paired-intact-adjacent.md),
on the middle $19/20$ there is a common model with
$$
 x_p(t)=e(D_\infty^t(0))/F_p(t)=U(t+h)/U(t),\qquad
 \Xi(t)=F_p(t+h)/F_p(t),\qquad h=ph_0,\quad e(v)=e^{2\pi\mathrm i v}.
$$
Both $x_p$ and $\Xi$ square on a unit advance and
$\Xi(t+h_0)=\overline{\Xi(t)}$. There are at most
$X^{k+o(1)}$ events $|1-x_p(t)|>.1$ **at every legal prime**.
Screen $\mathcal B$ for the imaginary estimate and (1)
of the adjacent-start proof for a sufficiently small fixed
$c>0$. Keep a band $[P_0,1.01P_0]$ of screened primes with
$\asymp M/\ln M$ members. Reserve the two largest, write
$\mathcal P$ for the remaining primes and $q_*=\max\mathcal P$.
Take an event $y$ of a band prime in the middle $9/10$.
If none exists, [the moments proof §5](paired-intact-moments.md)
with $D_0=h_0$ already gives $\gg Nh_0$ starts counted by
$B_p$ per band prime, a contradiction.

## 2. A pair of intervals and one set of test times

Use physical starts $y+jh_0+n$ for $|j|\le R D$, $|n|\le4h_0$,
with $R$ a sufficiently large fixed constant. This fits since
$|I|=m^4T$. Count event triples $(p,j,n)$ and let $C(n)$
count the pairs $(p,j)$ contributing to $B_p$ at offset $n$.
Both totals over the band are $\le X^{k+o(1)}$ by bounded
multiplicity. For each event offset $v$ let $D(v)$ count
all event triples in $[v,v+20m]$. Choose an integer
$w\in[-h_0/2,-h_0/4]$ with
$$
  v-w\ge10X^{r_0/2}D(v)\quad(w<v\le0),\qquad
  \sum_n\frac{C(n)}{1+|n-w|}\le X^{-r_0+o(1)}.               \tag{2}
$$
Also avoid events at $w$. This is possible since
$\sum_vD(v)\le X^{k+o(1)}$ and the average of the second
expression has the indicated bound.

Use a common left endpoint $a$ near $-100D$ and a sufficiently
long fixed sequence of right endpoints starting near $30D$
with spacing $4N(q_*+1)$. Require no event index within
$2W$, $W=DX^{-.15}$, of $a$, of each right endpoint $b$,
or of $b-p+4Np$ for any $p\in\mathcal P$. Also require, at
each band prime $p$, a total of at most $X^{.65-\eta+o(1)}$
starts counted by $K_p$ on each of the two strips
$$
       [a-2Np,a-2Np+W/2],\qquad
       [b-4Np-W/2,b-4Np]
$$
over the full ordinary range. To choose $a$ and the initial
right endpoint, take $\gg X^{.15}$ candidates spaced by
$5W$ inside intervals of length $.01D$. For each fixed
translation the event exclusions cost $O(X^{k+o(1)})$
candidates and the strips are disjoint. Average the strip
counts and apply Markov with a sufficiently large power of
$m$ over all the primes and translations. This gives the
requirements simultaneously. The weak and equality counts
fit the same strip bound. Thus the larger success allowance
in the receiver lemma applies with $\eta/2$.

For each $b$ let $v_b$ be the first event offset in $(w,0]$
on $[a,b]$ at any band prime, and put $z_b=y+v_b-1$. It
exists because of $y$. At $z_b+jh_0$ take centered lifts
of $x_p$ on $[a,b]$. They have magnitude $<.016$, and
going back $s$ steps as far as offset $w$ divides them by
$2^s$ exactly. Let $D_b$ count those of absolute value
at least $X^{-7}$. Each forces an event within $20m$ steps,
so $1\le D_b\le D(v_b)$. The padded sites have lifts
smaller than $X^{-7}$. Set
$$
 H_b=\left\lfloor X^{r_0/4+(r_0/8)\lfloor8\log_X D_b/r_0\rfloor}
        \right\rfloor,\qquad
 D_b X^{r_0/8}/2\le H_b\le D_b X^{r_0/4}.
$$
There are boundedly many possible lengths. We have
$w+3H_b<v_b-1$ by (2), and $\mathbb E_n C(n)\le X^{-r_0+o(1)}$
on $[w+H_b,w+2H_b]$.

Call $b$ exceptional if at any such test offset $n$,
$$
 X^{-5}\le N 2^{v_b-1-n}\|\arg\Xi(y+n)/(2\pi)\|\le X^5.       \tag{3}
$$
For a fixed $H_b$ all these readings double without wrapping
up to $w+2H_b$ since $v_b-1>w+3H_b$. Thus exceptional $v_b$
for this length span at most $10m+O(1)$. As $v_b$ is
nonincreasing, we can fix consecutive $b,b'$ with
$$
       \Delta=v_b-v_{b'}\le .4m\quad\text{or}\quad
                     b'\text{ nonexceptional}.
$$
Otherwise each length accounts for at most 27 steps. This
specifies how many endpoints and how large an $R$ suffice.

Write $z=z_b$, $z'=z_{b'}$, $D'=D_{b'}$, $H=H_{b'}$.
Use only $n\in[w+H,w+2H]$ with the uniform measure. Put
$s=v_b-1-n$, $s'=s-\Delta$, so $H<s'\le s<h_0/2$.
Write $a_{p,j},a'_{p,j}$ for the respective untruncated lifts
at the two endpoints in time. Define
$$
 A_p=\sum_{a\le j\le b}|a_{p,j}|,\qquad
 A'_p=\sum_{a\le j\le b}|a'_{p,j}|=2^{-\Delta}A_p,\qquad
 A=\sum_{p\in\mathcal P} A_p .
$$
The equality uses the absence of events through $z$ on the
inner interval. By the bounds for $D_b$ we have
$A,A_p\le X^{k+o(1)}$. Also $A\ge m^{-O(1)}$.
Indeed the event at $v_b$ has preceding chord $>.05$.
Express its step by $O(M)$ signed copies of two distinct
primes of $\mathcal P$ by Bézout. The resulting path has
excursion $O(M^2)$ within the available space by the padding.
Telescope the ratios of $U$ along it and use the triangle
inequality. At $v_{b'}$ the same argument with the **two
reserved primes** gives a reserved prime with some
$|a'_{p,j}|\ge m^{-O(1)}$ in $[a,b']$.

## 3. Ordinary signs and the small displacement case

Let $t=y+jh_0+n$ and use
$$
 w_p(t)=e(D_L^t(0)-D_\infty^t(0)),\quad
 W_j=N^{-1}\sum_{\ell=N}^{2N-1}w_p(t+2\ell h),\qquad
 T_i(t)=D_\infty^t(i)-D_m^t(i).
$$
Here $L$ is the original remote cutoff. For all cuts used
below, $j,j+p\in[a,b]$ and all remote indices are in
$[a,b']$. Their turns at the tested offsets are
$2^{-s}a_{p,j},2^{-s}a_{p,j+p}$ at the two sources and
$2^{-s'}a'_{p,j+2\ell p}$ on the remote rows. Reference one
has the additional factor $\Xi(t)$. Reference zero therefore
has gain of magnitude $O(2^{-H})=o(1/N)$. Every simultaneous
gain at least $2^{-h_0}$ here contributes to $C(n)$.

For a fixed cut, prescribe any four imaginary signs for
$e(T_i(t))W_j$ at both references at offsets $n,n+J_0$,
$J_0=\lceil20\sqrt B\rceil$, using the corresponding $W_j$
at each offset. Restrict to pairs inside the test interval, losing
$O(J_0/H)$ of the offsets. A fixed positive fraction realize
them with all four imaginary magnitudes between $m^{-1-o(1)}$
and $m^{-1/2}$. Indeed use the two outer sign certificates
of [the adjacent-start proof §3](paired-intact-adjacent.md)
at both offsets. Their leading slots through cost $c/2$
are disjoint by the spacing. The other label differences
are nonzero by the gap size and legality. The two-list
calculation for (7) there applies with unit stride and
length $H$, a fixed positive power of $X$ or larger. It
gives limiting probability $\nu^2>0$. The extra hit-count
conditions cost $o(1)$ by Markov. They also give the stated
upper bound by summing at most $\exp(c\sqrt B/20)$ terms
of size $O(1/m)$ with the same negligible remainders.

Suppose first $\Delta\le .4m$. For every $p\in\mathcal P$
and $j,j+p\in[a,b]$ all remote indices fit. Their effect on
either gain compared to taking all remote lifts zero is
$$
   \ll 2^{-s'} X^{k+o(1)}/N \le 2^{-s}X^{-.25}.
$$
Write $\epsilon=X^{-.22}$. We claim
$$
 |1-e(a_{p,j})|>\epsilon\quad\Longrightarrow\quad
        |1-\Xi(z+jh_0)e(a_{p,j+p})|\le\epsilon.              \tag{4}
$$
Indeed, if both chords exceed $\epsilon$, take the first
imaginary sign opposite to $a_{p,j}$ twice and the two
second signs opposite to each other. Avoid $C(n)>0$ at
both offsets, possible by (2). With the remote lifts zero
the gain from an effective source argument $\beta$ is
$$
   \Re(e(T_i)W_j)(1-\cos\beta)-\Im(e(T_i)W_j)\sin\beta .
$$
The real coefficient is $\rho+o(1)$, and forward doubling
gives chord at least $2^{-s}\epsilon$ at the earlier offset,
with the corresponding bound at the later one. The first
gain therefore beats the cap at both. A second chord larger
than $20m^{-1/2}$ wins directly by the real term. Otherwise
the two second arguments have the same sign, since
$2^{J_0}=m^{o(1)}$ precludes a wrap. One of the two signs
then gives a second gain $\gg m^{-1-o(1)}2^{-s}\epsilon$,
more than the remote error and cap, a contradiction.

The magnitude of $1-\Xi(z+jh_0)$ is constant in $j$.
If it exceeds $2\epsilon$, (4) propagates a first chord
larger than $\epsilon$ in steps of $p$ into the empty
right strip, which is impossible. Otherwise the smaller
of the incident chords at every interior vertex is at most
$3\epsilon$. Thus the smaller incident quantity
$\min(1,2^t|a_{p,j}|)$ or $\min(1,2^t|a_{p,j+p}|)$
is uniformly $o(1)$ through $\lfloor.19m\rfloor$ advances.
This contradicts [the receiver lemma §1](paired-intact-receiver.md)
with $z_0=z$ and no exceptional blocks.

## 4. The outer comparison

Hence $b'$ is nonexceptional. For each prime in the band
use cuts
$$
      a\le j\le b_p=\min(b-p,b'-4Np),\qquad d=2Np.
$$
For $p\in\mathcal P$ we have $b_p=b-p$, and for the
reserved primes $b_p+2d=b'$. In either case $b_p+2d$
is padded. Put
$$
 c_i=N^{-1}a'_{p,i}\mathbf1_{|a'_{p,i}|\ge X^{-7}}
 \quad(a\le i\le b_p+2d),\qquad C_p=\sum_i |c_i|,
$$
using zero extension. With $t=y+jh_0+n$ define
$$
 \begin{aligned}
 F'_j&=\sum_{\ell=N}^{2N-1} c_{j+2\ell p} w_p(t+2\ell h),
       & S'_j&=\sum_{\ell=N}^{2N-1} c_{j+2\ell p},\\
 V'_j&=\Im(F'_j\overline W_j), &R'_j&=\Re(F'_j/W_j).
 \end{aligned}
$$

For $J=\lceil m^{C_0}D'\rceil$ with $C_0$ any sufficiently
large fixed constant, let $\|Z\|_{[J]}$ be the sum of the
largest $J$ absolute values over the cuts for one prime,
or over all if fewer. We will prove
$$
      C_p+\|\mathbb E_n|V'_j|\|_{[J]}
             \le X^{-f+o(1)} A'_p+O(X^{-2}).                 \tag{5}
$$
Here $A'_p$ uses only the **inner** interval. This distinction
will bound $\Delta$ without first estimating a largest entry.

### The signed mean

Put $E_j=|\mathbb E_n F'_j\overline W_j-c^0_j S'_j|$ with
the real $c^0_j\gg1$ below. On each line modulo $2p$ take
the prefix $P(x)=\sum_{i<x,\,i\equiv x\bmod 2p} c_i$. With
$e_j=j+2d$ write
$$
 L_j=|P(e_j)|+|P(e_j-d)|+
             N^{-1}\sum_{\ell=1}^{N-1}|P(e_j-2p\ell)|.
$$
Then
$$
 E_j\le X^{-f+o(1)} L_j+
                 X^{o(1)}(X^{-.16}+H^{-1}) C_p.              \tag{6}
$$
Apply the two-copy calculation of
[the consecutive-cuts proof §3](paired-intact-cuts.md)
with a single length $N$. The shift interval has length
$H+1$ and all row displacements are $O(T)$. Translate the
ordinary progression to its first tested offset. Dropping
the numerical time displacement from $z'$ in the affine
prefactors costs at most $X^{o(1)}h_0/X$ per unit mass
even when $s'$ exceeds $H$. The congruence records retain
the full translated time. Specifically
(6) there gives the shared-record expectation of
$(\sum_{\ell} c_{j+2p\ell}\mu_\ell)\bar\nu$, with
$\nu=N^{-1}\sum_{\ell}\mu_\ell$ the average conditional
free mean on this window. We use absolute coefficient mass
$C_p$ by homogeneity. The transfer and Taylor errors are
$X^{o(1)}(H^{-1}+X^{-.2}+X^{-3f}) C_p$, with $3f>.16$.
Take $c^0_j=\mathbb E_*|\nu|^2\gg1$ as there.
In the quadratic approximation the sequence $\mu_\ell-\nu$
has size $X^{-f+o(1)}$ and successive differences
$X^{-f+o(1)}/N$ in absolute value. Summing by parts on the
line gives (6).

For $x\le b_p$, $|P(x)|\le A'_p/N$. For an endpoint or
interior argument $x>b_p$ in $L_j$, subtract the window
$S'_{x-2d}$, and if needed $S'_{x-3d}$, leaving a prefix
up to $b_p$ or earlier. Each subtracted cut is allowed by
$b_p-2d>a$ and $x\le j+2d$. For each fixed translation
this operation on the cut indices is injective wherever
used. Thus
$$
 \begin{aligned}
 \|L\|_{[J]}&\ll\|S'\|_{[J]}+J A'_p/N,\\
 \|E\|_{[J]}&\le X^{-f+o(1)}(\|S'\|_{[J]}+J A'_p/N)
              +X^{o(1)}J(X^{-.16}+H^{-1}) C_p .              \tag{7}
 \end{aligned}
$$
In particular $J(X^{-.16}+H^{-1})$ saves a fixed power.

### Testing two projections

Use $\lambda'=2\pi 2^{-s'}$. In these angular units the
two source targets are
$$
     a'_{p,j},\qquad a'_{p,j+p}+u,\qquad
                          u=\arg\Xi(t)/\lambda'.
$$
Use a common principal argument on each residue modulo $2p$.
For each tested offset $|u|<X^{-5}/N$ or $|u|>X^5/N$ by
nonexceptionality. The latter dominates $1+C_p$.
In the gain formula of [the adjacent-start proof §2](paired-intact-adjacent.md)
the remote multiplier is
$$
  Z_j=1+\mathrm i\lambda' F'_j/W_j+O(\lambda' X^{-6}),
$$
since the deleted lifts are below $X^{-7}$ and
$s'>H$. Its loss in modulus divided by $\lambda'$ is
$V'_j/|W_j|^2+O(X^{-6})$ and its argument divided by
$\lambda'$ is $R'_j+O(X^{-6})$. The cap divided by
$\lambda'$ is $o(X^{-6})$.

From a cut $j$ take an inward list of $K=m^{O(1)}$ cuts
of stride $4p$ as in (6) of the adjacent-start proof.
Let $U'_j$ sum absolute entering and leaving coefficients
in a neighborhood of radius $10K$ steps of size $2p$,
plus $K C_p/N$. Let $Y_j$ sum the absolute values of both
unadjusted source lifts on the list. Let $\epsilon_j$
be the probability that any listed cut contributes to $C(n)$.
Sliding on the list changes $V',R'$ by $O(U'_j)$, and
$$
 \sum_j U'_j\le m^{O(1)}C_p,\quad
 \sum_j Y_j\le m^{O(1)}A'_p,\quad
 \sum_j\epsilon_j\le X^{-r_0+o(1)}
$$
by counting incidences and using (2). Outside a fraction
$O(B/H)+\epsilon_j$ of offsets, the list is free of these
successes and supplies simultaneous certificates for
**all** threshold pairs in the sense of (6) there.

First prescribe the signs of $R'_j$ minus the two actual
targets along the list. At the matching cut apply (5) of
the adjacent-start proof, with $c_i$ in place of its
coefficients, hence with the factor $1/N$ already included
and the angular unit changed accordingly. Slide back to get
$$
                 (V'_j)_+\ll U'_j+X^{-3}.
$$
This is an upper bound only. In particular it has **no**
$Y_j$ cost. For the second test choose constant signs as if
both source lifts were zero and the tiny parity term absent.
Use $\operatorname{sgn} R'_j$ at both references except for
large parity, where the second sign is $-\operatorname{sgn}u$.
This gives
$$
 \left(V'_j+m^{-1-o(1)}|\Re(F'_j\overline W_j)|\right)_+
                    \ll U'_j+Y_j+X^{-3}.
$$
Indeed in the gain projection the matched sine term divided
by $\lambda'$ supplies at least $m^{-1-o(1)}|R'_j|$ up
to the sliding error. For large parity use $|u|\gg1+C_p$
if $|\arg\Xi|\le1$, and the real loss bounded away from
zero otherwise. Restoring the two lifts costs $O(Y_j)$
and restoring small parity costs $O(X^{-5}/N)$.
The positive coefficients of the radial term $V'_j$
are bounded above and away from zero in the small-angle
test, as $\Re(e(T_i)W_j)=\rho+o(1)$. If the second angle
is large, the first reference must fall below the cap.

On excluded offsets use $O(C_p)$ on the left of both
bounds. Take expectations, using $|\mathbb E V'_j|\le E_j$
and $\mathbb E|V'_j|=2\mathbb E(V'_j)_+-\mathbb E V'_j$.
Sum over any $J$ cuts. Since $JB/H=o(1)$, this gives
$$
 \begin{aligned}
 \|S'\|_{[J]}&\le m^{O(1)}(\|E\|_{[J]}+A'_p+C_p+JX^{-3}),\\
 \|\mathbb E |V'|\|_{[J]}
        &\le m^{O(1)}(\|E\|_{[J]}+C_p+JX^{-3}).
 \end{aligned}                                               \tag{8}
$$
Substitute the first bound in (7) and absorb the coefficient
of $\|E\|_{[J]}$. For some fixed $\xi>0$ small enough,
$$
 \|E\|_{[J]}\le X^{-f+o(1)} A'_p+
                         X^{-\xi} C_p+O(X^{-5/2}).            \tag{9}
$$

## 5. Recovering absolute coefficient mass

At each retained $i>b_p$ through $b_p+2d$ use the cut
$j=i-2d$ where this coefficient is just about to enter.
Write $\mathcal J$ for these cuts, so $|\mathcal J|\le D'$.
Each has polynomial neighborhoods on both sides, by
$b_p-2d>a$ with room to spare and the pad at $b_p+2d$.
In particular
$$
 u_j=|c_{j+d}|+|c_{j+2d}|,\qquad
 \sum_{\mathcal J}u_j\ge C_p-A'_p/N,\qquad
 \sum_{\mathcal J} \sum_{|\ell|\le 4l}u_{j+2p\ell}\ll l C_p
 \quad(l\ge1).
$$
Use the two medians of [the adjacent-start proof §§4–5](paired-intact-adjacent.md)
on each line. We record the summation since here $D'X^{-f}$
can be large and $C_p$ need not have a polynomial lower bound.
For some $c_2>0$ the result is
$$
   -\sum_{\mathcal J}\mathbb E V'_j
       \ge c_2\sum_{\mathcal J} u_j-\tfrac12 c_2 C_p
                                        -O(X^{-5/2}).         \tag{10}
$$

Indeed use the left and right lists of fixed odd length $l$
and stride $4p$ there. In the limiting distribution the
right changes all contain the common independent term from
the two coefficients in $u_j$, absent on the left.
Thus the expected larger of the two medians is at least
$c_2u_j$ by Jensen and symmetry. In (10) there the
normalization uses the local sum within $4l$ steps plus
$C_p/\sqrt N$. The certificate comparison applies since
the targets $a'_{p,j},a'_{p,j+p}$ are fixed across offsets
and parity supplies just a common translation of a threshold
on the line. This costs in total
$$
 O((l+1)^3 e^{-c_3 l})C_p+o_l(C_p)+O_l(D'C_p/\sqrt N).
$$
The assertion is trivial if $C_p=0$.

At a match use (11) there **before sliding back** to $j$.
The matched value is at most
$$
     o_l(1)\sum_{|\ell|\le4l}u_{j+2p\ell}
                          +O_l(X^{-3}+C_p/N).
$$
Indeed the cost of moving the real projection multiplies
the uniform $o(1)$ imaginary part of the reference mean,
as in (5) there. Keeping the change in $V'$ itself on
the left preserves the median contribution. The same search
at dyadically increasing lengths through the polynomial
list costs
$$
 O(C_p)\sum_{l'\ge l/2}(l'+1)^3 e^{-c_0 l'}+o(C_p)
$$
by the displayed incidence bound and the small-list
estimate (6) there. Failures on the last list cost
$O(D' B C_p/H)=o(C_p)$, and the total probability of a
nearby success summed over $\mathcal J$ is
$X^{-r_0+o(1)}$, again by bounded polynomial incidence
and (2). Each such failure costs $O(C_p)$. The additive
projection errors sum to $m^{O(1)} D' X^{-3}=O(X^{-5/2})$.
Choosing $l$ large and fixed before taking $X$ large gives
(10).

As $|\mathbb E V'_j|\le E_j$ and $D'\le J$, (9) and (10)
now bound $C_p$ by $X^{-f+o(1)}A'_p+O(X^{-5/2})$ after
absorption. Substituting in (8)–(9) proves (5).

## 6. Changing the time origin

For the reserved prime supplied by the outer witness, the sum
defining $C_p$ reaches $b'$. Thus (5) gives
$$
 X^{-.8-o(1)}\le C_p\le X^{-f+k+o(1)}2^{-\Delta}+O(X^{-2}).
$$
Here we used $A'_p=2^{-\Delta}A_p$ on the inner interval.
Consequently
$$
                    \Delta\le(.8-f+k+o(1))m<.90m .            \tag{11}
$$

From now on use only $p\in\mathcal P$, so all cuts
$a\le j\le b-p$ are available. For the **same** tested offset
$n$, write
$$
 \begin{aligned}
 s&=v_b-1-n=s'+\Delta,\qquad \lambda_s=2\pi2^{-s},\\
 F_j&=2^\Delta F'_j,\qquad
 V_j=\Im(F_j\overline W_j)=2^\Delta V'_j,\qquad
 R_j=\Re(F_j/W_j).
 \end{aligned}
$$
Indeed $\lambda_s F_j=\lambda' F'_j$, and at the two
source sites the exact turns are $2^{-s}a_{p,j}$ and
$2^{-s}a_{p,j+p}$. This changes only the units of the
projection. In particular no further averaging of the remote
rows is needed.

In the rest of the proof $L=m^{C_1}$ denotes the block length in the
[receiver lemma](paired-intact-receiver.md). Choose $C_1\ge300$
sufficiently large after fixing the tolerances there, and take
$C_0>C_1+10$ in $J=\lceil m^{C_0}D'\rceil$. With $d=2Np$ and the outer
coefficients $c_i$ of (5), put
$$
 U_j=2^\Delta\left(
  \sum_{\substack{a\le u\le b-3p,\ u\equiv j\bmod 2p\\
                  |u-j|\le30L}}
       (|c_{u+d}|+|c_{u+2d}|)+30L C_p/N\right).
$$
For cuts $j,j'$ in one residue modulo $2p$ within $30L$ of
each other, $|R_{j'}-R_j|\ll U_j$ at every test offset.
Indeed one step from $u$ to $u+2p$ removes $c_{u+d}$ and
adds $c_{u+2d}$ with their unit factors. The change of $W$
is at most $2/N$ and $|W|\gg1$. Each endpoint occurs
$O(L)$ times in the sum over $j$, and there are $O(NM)$
cuts. Hence $\sum_j U_j\ll m^{O(1)}2^\Delta C_p$.

Multiplying (5) by $2^\Delta$ and summing therefore gives
$$
 \sum_{p\in\mathcal P}\left(\|\mathbb E_n|V|\|_{[J]}
                             +\sum_j U_j\right)
                         \le X^{-f+o(1)} A.                   \tag{12}
$$
The additive errors cost $O(X^{-1})$ in total by (11), absorbed
since $A\ge m^{-O(1)}$. Also $|F_j|\le 2^\Delta C_p
\le X^{\gamma-f+o(1)}$. Every inner site with
$|a_{p,j}|\ge X^{-5}$ has $|a'_{p,j}|\ge X^{-7}$ by (11),
so all such pairs $(p,j)$ are counted in $D'$.

## 7. The projections on a spatial block

Partition $[a,b]$ into the blocks $I$ of the receiver lemma.
We need only those with $|a_{p,j}|\ge X^{-5}$ for some
$p\in\mathcal P$ and $j\in20I$. By the pads all their fixed
enlargements used below lie inside every source range. Put
$$
 E_I=\sum_{p\in\mathcal P}\sum_{j\in 12I}
                (\mathbb E_n|V_j|+U_j).
$$
There are $O(D')$ such blocks and their enlargements have
bounded overlap. For each prime their union contains at most
$J$ cuts. Thus $\sum_I E_I\le X^{-f+o(1)}A$ by (12).

Take $b_1=.58$, $\sigma=-\log_2 b_1$ and
$t_0=\lfloor.19m\rfloor$. At each $0\le t\le t_0$ set aside
the blocks with $E_I>2^{-t}X^{-.003}$. Their total cost in (1)
of the receiver lemma is at most
$$
 L X^{.003}\sum_I E_I\sum_{t=0}^{t_0}(2b_1)^t
 \le X^{.003+.19(1-\sigma)-f+o(1)}A=o(A/|\mathcal P|),
$$
since the exponent before the $o(1)$ is below $-.012$.

Fix a remaining $I,t$. Outside a fraction $O(X^{-.0015})$
of the offsets we have $|V_j|\le 2^{-t}X^{-.0015}$ on
$12I$ at every prime, by Markov applied to their sum.
Exclude also offsets with $C(n)>0$, of proportion
$\le X^{-r_0+o(1)}$ by (2). As in §3, this excludes all
simultaneous gains at least $2^{-h_0}$ at the tested cuts.
The exclusions concern one block and time. Within each residue modulo $2p$ on
$12I$, the real projections vary by $O(2^{-t}X^{-.003})$.

### Signs at the two references

Write $\tau_j=y+jh_0+n$, $Y_i=e(T_i(\tau_j))W_j$ and
$\phi_j=\arg\Xi(\tau_j)$ in centered radians. Put
$G_i=C_i^{o,p}(\tau_j)-C_i^p(\tau_j)$. The exact identity of
[the simultaneous proof §3](paired-intact-simultaneous.md)
and expansion of the remote factors give
$$
 G_i=\Re\left[Y_i\left(1-
   \exp(-\mathrm i(\lambda_s a_{p,j+ip}+i\phi_j))
                       (1+\mathrm i\lambda_s F_j/W_j)\right)\right]
            +O(\lambda_s X^{-2}),\qquad i=0,1 .                \tag{13}
$$
Here $\mathrm i$ is the imaginary unit. The discarded outer
turns cost at most $2^\Delta X^{-7}$ in the new units.
All quadratic remote errors divided by $\lambda_s$ are
$O(2^\Delta 2^{-s'})$ since $s'\gg H$. Also
$2^{-h_0}/\lambda_s$ is exponentially small since
$s<h_0/2+O(1)$.

By (3), nonexceptionality and the change of units,
$|\phi_j|/\lambda_s<X^{-4}/N$ or
$|\phi_j|/\lambda_s>X^5/N$. In the first case for either
reference, and always for the first reference,
$$
 \frac{G_i}{\lambda_s}
   =\frac{\Re Y_i}{|W_j|^2}V_j+
       \Im Y_i(R_j-a_{p,j+ip})+O(X^{-2}).                    \tag{14}
$$
In the large case a sign of $\Im Y_1$ opposite to $\phi_j$
with $|\Im Y_1|\ge m^{-1-o(1)}$ suffices for
$G_1>2^{-h_0}$. In fact for $|\phi_j|\le1$ the favorable
sine term is $\gg m^{-1-o(1)}|\phi_j|$, dominating
$O(\lambda_s(1+|F_j|))$. For $|\phi_j|>1$ the cosine term
alone gives a positive constant since $\Re Y_1=\rho+o(1)$
and $\Im Y_1=o(1)$. The parity angle is constant along
each residue modulo $2p$ at a fixed offset.

### A common real target on each progression

Fix a sufficiently small $\delta>0$. For each $p$ use the
progressions of step $2p$ on $I-p$, $5I$ and $9I$. On
one such progression let $R$ be the value of $R_j$ at its
first site. We claim that after further excluding $o(1)$
of the offsets, on every progression all but a fraction
$\delta$ of its sites satisfy
$$
          \min(|a_{p,j}-R|,|a_{p,j+p}-R|)
                         \le \eta_t,\qquad
                \eta_t=2^{-t} X^{-.00075}.                    \tag{15}
$$
The target may vary with the progression and offset.

Indeed if (15) fails on more sites, a single pair of signs
works on at least a fraction $\delta/4$ of the progression.
Take the signs of $R-a_{p,j}$ and $R-a_{p,j+p}$ in the
small parity case. In the large case replace the second sign
by the one opposite to $\phi_j$. At any of these sites with
both prescribed imaginary signs and magnitudes at least
$m^{-1-o(1)}$, (14) gives gains above the cap for all references
using that formula. The main terms in the new units are
$\gg m^{-1-o(1)}\eta_t$, larger than the imaginary projection,
the variation of $R_j$ and the remainder. For the second reference
in the large case use the estimate after (14).

For completeness the required sign test on a fixed subset
follows from (7) of [the adjacent proof §3](paired-intact-adjacent.md).
Retain every other site, choosing the parity with larger
subset density, so the spatial stride is $4p$. On this list
let $I_n$ be the certificate for the specified pair, of limiting
mean $\nu>0$. Its imaginary magnitudes are at least $m^{-1-o(1)}$
by the prescribed first hits. If the certificate is absent on
the retained subset $E$, then
$\mathbb E_j\mathbf1_E(\nu-I_n)\ge\nu\delta/4$.
For $q$ such offsets avoiding the $O(B)$ forbidden pairwise
differences, Cauchy and (7) there give
$$
             (q\nu\delta/4)^2\le q+q^2\zeta .
$$
Choose $\zeta<(\nu\delta/4)^2/2$ and then $C_1$ sufficiently
large, since the list length is $\gg L/M$. A greedy selection
now bounds the number of missing offsets by $O_\delta(B)$.
As $R$ varies, all possible subsets above are obtained by
sorting the endpoints $a_{p,j}\pm\eta_t,a_{p,j+p}\pm\eta_t$
and allowing the finitely many sign choices. There are only
polynomially many subsets, progressions and primes on the block.
Their total loss is $o(1)$ since $H$ exceeds a fixed power of $X$.
This proves (15) even though $R$ depends on the remote rows.

## 8. The two receiver properties

Take one surviving offset. For vertices $j\in I$ use the target
on the progression of $j-p$ in $I-p$, and set
$c_{p,j}=e(2^t R)$ on that residue of the vertices modulo $2p$.
These values extend periodically. By (15) and exact doubling,
one of $x_p(z+(j-p)h_0+t),x_p(z+jh_0+t)$ differs from this
value by at most $2\pi 2^t\eta_t=o(1)$, apart from at most
$\delta L$ vertices per prime. This gives property 1 with
$\delta$ as small as required.

For property 2 let $d_{p,j}(t)=\min(1,2^t|a_{p,j}|)$.
Fix $0<\theta<1$ and a residue in $5I$ or $9I$. Suppose
both $d_{p,j}(t),d_{p,j+p}(t)$ exceed $\theta$ at a site $j$,
but on more than half the sites of this residue their maximum
is at most $\theta/10$. Since $\delta<1/4$, (15) at one of
these latter sites implies
$$
         |R|\le 2^{-t}\theta/10+\eta_t
$$
at **every** surviving offset. In particular at the specified
site $j$ we have $|R_j|\le 2^{-t}\theta/5$ for large $X$.

Use §3 at this single site for the two offsets $n,n+J_0$,
$J_0=\lceil20\sqrt B\rceil$. At both prescribe the first
imaginary sign opposite to $a_{p,j}$, and prescribe opposite
second imaginary signs at the two offsets. A fixed positive
proportion realize the four signs with magnitudes between
$m^{-1-o(1)}$ and $m^{-1/2}$. Both offsets may be required
to survive, since the previous losses are $o(1)$ and
$J_0=o(H)$. By (14) both first gains exceed the cap. Hence
both second gains must be below it.

At either offset let $\beta$ be the centered argument of
$\Xi(\tau_j)x_p(\tau_j+h)$. By (13) the small second gain
implies
$$
  1-\cos\beta\ll m^{-1/2}|\sin\beta|
                       +\lambda_s(1+|F_j|)+2^{-h_0}.
$$
Thus $|\beta|\ll m^{-1/2}$. Since $2^{J_0}=m^{o(1)}$,
doubling from the earlier offset to the later one gives
exact multiplication by $2^{J_0}$ without wrap. Both arguments
are nonzero. In the small parity case $\beta/\lambda_s$ differs
from $a_{p,j+p}$ by at most $X^{-4}/N$, and in the large
case $\phi_j$ dominates the source correction. Thus the
two arguments have the same sign. At one offset the second
imaginary sign is opposite to this sign. In the small case
(14) now gives $G_1>2^{-h_0}$ by the bound on $R_j$. In
the large case $|\beta|=o(1)$ forces $|\phi_j|<1$ and the
sign is that of $\phi_j$, so the estimate after (14) gives
the same conclusion. This is a contradiction. The proof
applies to every fixed threshold needed in property 2.

All the hypotheses of the [receiver lemma](paired-intact-receiver.md)
now hold with $z_0=z$ and the larger success allowance verified
in §2. The cost of the excepted blocks was charged only at
their indicated times, leaving all earlier chords available
to that lemma. Its contradiction rules out the two families
of §1 on the same tile and proves the theorem.

## 9. Widely spaced large gains

In the second bullet of the precise theorem one may require
that the $>X^{a_1}$ starts with $g_p>1/N$ be pairwise at
distance at least $h_0$. Here are the changes.

Partition the scan into bins of length $h_0$, shortening the
last one if needed. Count bins containing such a gain.
Choosing alternate occupied bins gives a separated set
of size at least half this count. Each occupied bin meets
at most two tiles. Thus if the strengthened conclusion
fails, §1 again supplies a tile and two families, now with
at most $X^{.8-\eta}$ occupied bins on the tile per prime
of $\mathcal B$. Keep the actual counts for $\mathcal A$
and for weak successes. Including bins with simultaneous
gains at least $2^{-h_0}$ still leaves at most
$X^{.8-\eta+o(1)}$ bins per prime by the equality bound.

Count spatial indices $j$ with some such success at
$y+jh_0+n$, $|n|\le4h_0$. Each bin contributes at most
ten indices. Repeat the selection of the two strips using
these indices. On the whole array and in the strips at every
fixed offset, the number of successes has the respective
bounds used in the receiver lemma. This suffices since in
§2 of that lemma the deletion estimate for successes only
counts sources of the form $z+jh_0+t$ for one fixed $t$ at
a time. Everything else in §§2–8 uses only the original
weak count or the events from $\mathcal A$. This proves
the strengthened claim.
