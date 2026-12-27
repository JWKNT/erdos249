# A discrete margin for both signed gains on windows of scales

We strengthen [Fixed linear](paired-intact-fixed-linear.md) in
three ways. When a complete discrepancy is nonzero, each signed
gain can exceed $1.1/N$ in addition to the two linear bounds.
A bounded list of starts covers a whole window of scales, including
every intermediate row count. At the same starts a finite test
separates this case from exact agreement by a gap of order $1/N$.

The test uses the original two positions, odd pairing, step,
frequency one and all the original row weights. The finite approximation concerns the
true omission. It leaves both actual lists unchanged. The result
allows exact agreement and does not establish irrationality.
An [exact rational check](experiments/paired_intact_discrete.py)
verifies the numerical bounds in §§2 and 6. Section 7 gives
a second test using only the original depth-$m$ references.

## 1. Statement

Use [Fixed linear §1](paired-intact-fixed-linear.md#1-the-comparison-and-the-argument-across-scales)
at integer scale $x$, with strict gap $F$, bit length $m$,
$H=2\Pi$, $M=m^3$, legal prime $p$, $h=pH$ and
$N=\lfloor x^{.8}\rfloor$. Thus
$$
 \begin{aligned}
 V(a)&=\sum_{\substack{1<d<a,\ d\mid a\\(a/d,\Pi)=1}}\varphi(d),
 & Z_j(t)&=\sum_{s=1}^j2^{-s}\Delta_F V(t+s),&
 D_j&=\Delta_h Z_j,\\
 A_{r,i}(t)&=D_{L_x}(t+2rh)-D_m(t+ih),&
 Y_{r,i}(t)&=D_\infty(t+2rh)-D_\infty(t+ih).
 \end{aligned}
$$
Here $\Delta_d f(t)=f(t+d)-f(t)$ and
$L_x=\lfloor\log_2(x/(m\exp(\sqrt{\ln m}/4)))\rfloor$. For $i=0,1$, with the uniform mean over $N\le r<2N$, put
$$
 \begin{aligned}
 H_i(t)&=\mathbb E_r\|Y_{r,i}(t)\|,\\
 g_{i,p}(t)&=\mathbb E_r\left[
   \cos(2\pi(A_{r,i}(t)-Y_{r,i}(t)))-\cos(2\pi A_{r,i}(t))\right],
 \qquad \chi_p(t)=\mathbf1_{\{H_0(t)+H_1(t)>0\}} .
 \end{aligned}
$$
The norm denotes distance to the nearest integer.

### Variation at a common displacement of the rows

As in Fixed linear divide each bit range into $10^5$ consecutive
cells of nearly equal sizes. Let $X$ be the first scale of one cell.
Write $Q=2^H$, $d_*=(Q-1)(Q^2-1)$, $e(z)=\exp(2\pi\mathrm i z)$
and
$$
 Z_k^*(y)=e(2^yk/d_*),\qquad
 U_k(y)=e(Z_\infty(y))/Z_k^*(y),\qquad
 F_{q,k}(y)=Z_k^*(y+qH)/Z_k^*(y).
$$
Fit one $k$ for the whole cell and pair as follows. At scale
$X$ use the two smallest legal primes $q$ and the $2H$ consecutive
starts from $\lceil2.59X\rceil$. For each of them take the unit
direction of the finite remote mean
$$
               M^q(t)=\mathbb E_r e(\Delta_{qH} Z_{L_X}(t+2rqH))
$$
at that scale, using one for a zero mean. Choose $0\le k<Q^2-1$
minimizing the maximum chord distance between these directions
and the corresponding $F_{q,k}(t)$, breaking ties by least index.

At scale $x$ let
$$
 \mathcal X_p(t)=\max_{|w|\le X/(128m)}
   \mathbb E_r\operatorname{diam}
       \{U_k(t+2rh+w+jH):0\le j\le M\}.                       \tag{1}
$$
All offsets and indices are integers. The diameter is in chord
distance. The displacement $w$ may be chosen after seeing the
start and prime and is common to the rows. For example,
$\mathcal R_p(t)$ of Fixed linear is at most $12\mathcal X_p(t)$
for **every** prescription there. Indeed at this $k$ each
window of offsets spans at most $3p\le6M$ steps of length $H$.
Split it into at most six windows sharing endpoints and use
the triangle inequality. All required starting displacements
are $O(MH)=o(X/m)$ and the prescribed mass is two.

### The comparison

**Theorem.** Fix $0<\eta,\delta<1$. There exist $0<c<1$
and a positive integer $K$, depending only on $\eta,\delta$,
such that the following holds on arbitrarily large windows
$[X,(1+10^{-6})X]$ of integer scales. At least a $1-\delta$
proportion of the strict pairs of Fixed linear §§2–6 have the
conclusion for all but at most an $\eta$ fraction of their legal
primes. The same pairs, positions, original depths and prime
sets work throughout the window.

For each such pair and prime, at every scale there is a start
satisfying both inequalities
$$
 \boxed{\displaystyle
    g_{i,p}(t)\ \ge\ \frac{1.101}{N}\chi_p(t)
         +c\big(H_0(t)+H_1(t)+\mathcal X_p(t)\big),
                           \qquad i=0,1 .}                     \tag{2}
$$
More precisely, divide the window into $K$ consecutive intervals
of nearly equal numbers of scales and split at any change of $L_x$.
There are at most $K+1$ resulting intervals. For each good pair
and prime, on each such interval one of the following holds.

* A single start has $\min_i g_{i,p}(t)>4c$ throughout, hence
  satisfies (2) for large $X$ since $H_0+H_1+\mathcal X_p\le3$.
* At least $cD_*$ starts in one progression
  $t_*+jH$, $0\le j<D_*=M\lfloor X^{.8}\rfloor$, satisfy (2)
  throughout the interval.

All the starts and the whole progression can be taken in
$I=[2.56X,2.63X]$, inside every scan. This gives a list of at
most $K+1$ starts per prime covering the window. Within each
interval every integer row count between the endpoint values
occurs, since $\lfloor x^{.8}\rfloor$ increases by at most one.

## 2. The finite test

Let $N_{\max}$ be the largest row count on the window and put
$$
       B_0=\lfloor(\log_2 m)/2\rfloor,\qquad
       J=m+\left\lceil\log_2(N_{\max}/B_0)\right\rceil+30 .
$$
Write hats on $H_i,g_{i,p},\mathcal X_p$ when $Z_J$ replaces
$Z_\infty$ in their definitions. The fitted index stays fixed.
All the finite quantities use only the same proper-divisor
table. The fit uses comparisons of algebraic numbers.

**Corollary.** At each start supplied by the theorem and at every
corresponding scale, one of the following two conditions holds. The same case
applies throughout each sufficiently late such window.

* Both $|\widehat g_{i,p}|$, both $\widehat H_i$, and
  $\widehat{\mathcal X}_p$ are below $10^{-5}/N$.
* Both $\widehat H_i>.175/N$, and
  $$
      \widehat g_{i,p}>
              \frac{1.1005}{N}
                +c(\widehat H_0+\widehat H_1+
                          \widehat{\mathcal X}_p),\qquad i=0,1 .
  $$

At these witnesses either test $\widehat H_i>.175/N$ therefore
recovers $\chi_p$ by integer arithmetic after clearing denominators.
Moreover, at any trial here the two finite inequalities
$\widehat g_{i,p}>1.1005/N$ certify $g_{i,p}>1.1/N$ for both
references once $X$ is sufficiently large. Finding the finite
discrepancy $\widehat H_i>.175/N$ even once at each of unbounded
scales would suffice for irrationality. The theorem supplies
such witnesses under irrationality.

To verify the corollary, the complete turn modulo one is
$$
     Y_{r,i}(t)\equiv
        -2^t(2^F-1)(2^h-1)(2^{2rh}-2^{ih})S,\qquad
        S=\sum_{a\ge1}2^{-a}\varphi(a),                        \tag{3}
$$
by [Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation).
For irrational $S$ every turn is nonintegral. For rational $S$
every turn is integral at sufficiently large scales by the
gap divisibility, and §3 below shows $\mathcal X_p=0$ as well.

At each needed address the first $m$ slots beyond $J$ have
arguments below $4x$. For $a\le4x$ the same reference gives
$$
 V(a)\le a\sum_{q>m/10,\ q\mid a}1/q
       \le\frac{40x\ln(4x)}{m\ln(m/10)}\le\frac{50x}{\ln m}
$$
for large $m$, with the sum over primes. Use $V(a)\le a$ after
these $m$ slots. Uniformly
$$
              |Z_\infty-Z_J|\le64x\,2^{-J}/\ln m
                                     <6\cdot10^{-8}/N.
$$
The errors on $H_i,g_{i,p},\mathcal X_p$ are at most $4,8\pi,4\pi$
times this bound respectively by the triangle inequality and
the Lipschitz bound for the cosine. The two cases now follow
from (2), using $g_{i,p}\le2\pi H_i$ and $1.101/(2\pi)>.1752$.

## 3. The fit and the reduction across cells

We first record how the fit identifies a model. Suppose for a
single index $k_0$ the calibration means satisfy
$M^q(t)=\rho F_{q,k_0}(t)+o(1)$ uniformly, where
$\rho=\exp(-1/(8\ln2))$. Then
$$
                      k\equiv k_0\pmod{Q^2-1}.                \tag{4}
$$
Indeed $F_{q,k}$ depends only on this residue. The fitted
directions are within $o(1)$ of $F_{q,k_0}$ throughout a full
period of $2H$ starts. Their ratios are doubling orbits, so
are identically one. A nontrivial periodic doubling orbit has
centered norm at least $1/3$ somewhere, since smaller centered
arguments double without wrapping if their successors also
have norm below $1/3$. Thus
$$
       (Q^2-1)\mid(k-k_0)(1+Q+\cdots+Q^{q-1})
$$
for both primes. The two geometric sums are coprime. A common
divisor divides $Q-1$ by the gcd of the two powers minus one,
so must divide both primes. This proves (4). Changing the lift
multiplies $U_k$ by a factor constant on each class modulo $H$.

If $S$ is rational, the odd part of its denominator divides
$2^F-1$ for every sufficiently late legal gap, and $2^{2X}$
absorbs its dyadic part. By the affine formula in Disjoint §2,
$\Delta_H^2 Z_\infty$ vanishes modulo one from $2X$ onward.
The vertex $e(Z_\infty)$ doubles at each ordinary advance
because the departing slot is integral. Thus its value at
$2X$ is a $(Q-1)^2$-th root of unity. Since $(Q-1)^2\mid d_*$
and $d_*$ is odd, some $k_0$ makes $U_{k_0}=1$ at all the
required addresses. The calibration means are exactly
$F_{q,k_0}$ times the remote omission means since $F_{q,k_0}$
has period $2H$. The [omission law](paired-poisson.md)
gives the hypothesis of (4). Hence $\mathcal X_p=0$ and
every start satisfies (2) with equality.

### What failure implies

Suppose the theorem fails. For each fixed $j\ge2$, all sufficiently
late cells then fail with $K=j,c=1/j$. Increase $j$ sufficiently
slowly over bit lengths so that $j\to\infty$ and **every**
sufficiently late cell fails with the corresponding parameters.
In each cell at least a $\delta$ fraction of the retained pairs
fail, each on more than an $\eta$ fraction of the legal primes.
For each such prime choose a failing subinterval separately.
For each pair pass to a positive fraction of these primes
with a common short cutoff $L_x$, denoted by $L$. Write
$\mathcal P$ for this family, $n_p$ for the smallest row count
of its prime's subinterval and $\Delta_p$ for the difference
between the largest and smallest counts. Then
$$
 D=M\max_{p\in\mathcal P}(n_p+\Delta_p)\asymp D_*,
 \qquad n_p\asymp D/M,\qquad
                  \max_p\Delta_p/n_p=o(1).                    \tag{5}
$$

Failure of the first alternative gives, at **every** $t\in I$,
a scale and a reference with gain at most $4c=o(1)$.
Consequently the actual cosine there is at least $\rho-o(1)$,
by the uniform omission and reference estimates of
[Signed mean §2](paired-intact-signed-mean.md#2-the-remote-mean-and-its-periodic-approximation).
In this preliminary high-cosine bound we may replace the row
count by $n_p$ at cost $O(\Delta_p/n_p)=o(1)$ in the mean.
This gives exactly the hypothesis used to obtain (10) and (11)
of [Fixed linear §7](paired-intact-fixed-linear.md#7-models-and-rational-approximations-at-prime-dependent-scales).
Its argument applies with the fixed counts $n_p$ in (5).
Only bounded ratios to $D/M$ are required.

In particular there is a common model index $k_0$ on strict
concentric interiors of $I$. With $U=U_{k_0}$ put
$$
 \begin{gathered}
    x_p(t)=U(t+h)/U(t),\qquad l_p=|1-x_p|,\qquad d_p=l_p^2/2,\\
    \xi_F=k_0/(Q+1)\bmod1,\qquad \Xi(t)=e(2^t\xi_F).
 \end{gathered}
$$
The complex remote means are $\rho F_{p,k_0}(t)+o(1)$,
and
$$
 \min(l_p(t),l_p(t+h))=o(1),\qquad
 x_p(t)=1+o(1)\quad\text{if }|1-\Xi(t)|
                              \text{ stays bounded below}.      \tag{6}
$$
The complex mean estimate persists throughout each prime's
subinterval by (5). Also (4) applies even if the calibrating
primes or cutoff were not retained. Indeed the class estimate
(11) of the [periodic model §3](paired-intact-model.md#3-filling-every-omitted-class-using-two-other-primes)
applies to every legal prime. On an enlarged class the
calibration list has positive relative size. Hence its complete
edge factors can be replaced in mean by $F_{q,k_0}$ at cost
$o(1)$, and the omission law applies with the calibration
cutoff at $X$. All calibration starts are in the common interior.
We may therefore evaluate (1) with $U$.

### Reduction to trivial parity

Apply the sumset assertion (2) and the closed-walk argument of
Fixed linear §1 to these failing subfamilies in every cell.
Its analytic input is precisely the approximation (11) there
in §7, obtained above. In particular this step needs only the
preliminary high-cosine bound. To recall why this suffices,
products of the true second differences along a closed walk
cancel. Their periodic models therefore give exact addition
$\xi_{F+G}=\xi_F+2^F\xi_G$ for lags represented by bounded
signed sums, and agreement on common lags of neighboring cells.
The nested lag $D_{\rm c}Q(m)$ in that proof has orders
nonincreasing by divisibility at successive bit changes.
Here $Q(m)$ is the nested gap modulus of Fixed linear, distinct
from $Q=2^H$. The gcd argument there bounds the orders of
**all** the failing gaps uniformly.

We will prove that throughout the middle half of $I$,
$$
                   l_p(t)=o(1)\qquad(p\in\mathcal P) .         \tag{7}
$$
For bounded nontrivial parity order this already follows from
(6), since the order is odd and $|1-\Xi|$ is uniformly bounded
below. It suffices to handle sequences with $\Xi\equiv1$.

Once (7) holds choose one failing pair and one retained prime
per cell. The model edge has period $2H$. Applying (7) at
$t,t+2H$ gives
$$
       \|2^t A S\|=o(1),\qquad
       A=(2^F-1)(2^h-1)(2^{2H}-1)=2^{o(X)}
$$
for $a_1=\lceil2.58X\rceil\le t\le b_1=\lfloor2.61X\rfloor$,
by the affine cancellation and $F=o(X)$ in Fixed linear §7.
Nearest integers double, giving an approximation
$u/(2^{a_1}A)$ to $S$ with error at most $1/(2^{b_1}A)$.
Successive cell roots have ratio at most $1.0001$. Clearing
the larger dyadic denominator and both odd factors therefore
makes the difference of consecutive approximants an integer
of size $o(1)$. All late approximants agree and converge to
$S$. This forces rationality, which we already saw precludes
any failure. Thus (7) will finish the proof.

## 4. Clipping before changing the row count

Assume $\Xi\equiv1$. Write $\mathcal A_{p,n}$ for the mean
at $t+2rh$, $n\le r<2n$, and $\mathcal A_p=\mathcal A_{p,n_p}$.
Use the common functions
$$
 w(t)=e(Z_L(t)-Z_\infty(t)),\quad w_p(t)=w(t+h)/w(t),\qquad
 R_p(t)=\Re(w_p(t)(1-x_p(t))).
$$
Let $S_p\subset I$ be the starts satisfying (2) at all scales
of this prime's chosen subinterval. By failure of the second
alternative every progression of $D_*$ consecutive $H$-spaced
starts inside $I$ contains $o(D_*)$ points of $S_p$, uniformly.

For $t\notin S_p$ in the working interior let $n$ be the actual
row count at a failing scale and $i$ a failing reference. Set
$Q_i=\overline{x_p(t+ih)}$ and $T_i=D_\infty(t+ih)-D_m(t+ih)$.
By trivial parity we have exactly
$$
 e(Y_{r,i})=x_p(t+2rh)Q_i,\qquad
 H_0+H_1\ll\mathcal A_{p,n} l_p+l_p(t)+l_p(t+h).
$$
In particular $Q_i=1+o(1)$ since the actual cosine at the
failing reference is at least $\rho-o(1)$ and the complex
mean estimate holds there. Put $W_p=\mathcal A_{p,n}w_p$
and $\Gamma_p=\mathcal A_{p,n}(w_p(x_p-1))$. As in Fixed
linear §7,
$$
 -g_{i,p}=\Re\big(e(T_i)Q_i\Gamma_p+e(T_i)W_p(Q_i-1)\big).
$$
The second term is at most $o(1)l_p(t+ih)$ after taking
real parts since $W_p=\rho+o(1)$ and $T_i=o(1)$.
Also $|\Gamma_p|\le\mathcal A_{p,n}l_p$ and
$-\Re\Gamma_p=\mathcal A_{p,n}R_p$. Hence with $b=1.101$,
$$
 \mathcal A_{p,n}R_p
   \le b/n+o(1)\big(\mathcal A_{p,n}l_p+l_p(t)+l_p(t+h)
                                      +\mathcal X_{p,n}(t)\big), \tag{8}
$$
where $\mathcal X_{p,n}$ is (1) at count $n$.

Put
$$
 \begin{aligned}
   \tau_b(u)&=u-\min(b,u_+),&
   B_p&=(d_p-b)_+,\qquad u_0(t)=\min(1,|1-w(t)|),\\
   f(l)&=l+(l^2/2-b)_+,&
   E_p(t)&=(u_0(t)+u_0(t+h))f(l_p(t)).
 \end{aligned}
$$
Then $\tau_b(R_p)\ge B_p-E_p$ by the Lipschitz bound as in
[Simultaneous §3](paired-intact-simultaneous.md#3-a-signed-estimate-on-the-selected-starts).
In fact $|R_p-d_p|\le l_p(|1-w(t)|+|1-w(t+h)|)$, and if
either endpoint is capped at one use $\tau_b(R_p)\ge-l_p$.
For real $u_j$,
$$
                 \sum_j\tau_b(u_j)\le(\sum_j u_j-b)_+ .
$$
If the positive parts total at most $b$, the left side is
nonpositive. Otherwise the amount subtracted is at least $b$.

Multiply (8) by $n$ and apply this inequality to the actual
$n$ rows. The whole $b$ is absorbed. Only now replace the
row range by $[n_p,2n_p)$. Its symmetric difference with
the original range is contained in
$$
  \mathcal B_p=[n_p,n_p+\Delta_p)\cup[2n_p,2n_p+2\Delta_p).
$$
Since $B_p\le l_p$, $E_p\le4l_p$ and $n/n_p=1+o(1)$,
division by $n_p$ gives
$$
 \begin{split}
 \mathcal A_p B_p\le{}&\mathcal A_p E_p+
       O\left(\frac1{n_p}\sum_{r\in\mathcal B_p}l_p(t+2rh)\right)\\
     &+o(1)\big(\mathcal A_p l_p+l_p(t)+l_p(t+h)
                             +\max_n\mathcal X_{p,n}(t)\big).   \tag{9}
 \end{split}
$$
The maximum is over the chosen subinterval. The row change
costs the chords on the changed rows. An absolute error of
order $\Delta_p/n_p$ in (9) would be too large.

## 5. A weighted comparison at a maximizing start

Suppose (7) fails at a center $t_c$ in the middle half of $I$
along a subsequence. For a root $y$ in the middle three
quarters, put $R_0=10^4$, $q=.9999$ and use brackets
$$
 [f]_y=\sum_{|j|\le m^2D}\sum_{s=0}^{m^2}
          e^{-|j|/(R_0D)}q^s
             \mathbb E_{p\in\mathcal P} f_p(y+jH+s),
        \qquad W(y)=[l_p]_y .
$$
The shifts fit in strict interiors since $m^2DH=o(X)$.
End strips of any fixed multiple of $D$ in $j$, or of fixed
width in $s$, cost $O(X^{-10})$ on bounded functions by the
exponential weights.

The [active-block estimate, Signed mean (13)](paired-intact-signed-mean.md#5-controlling-short-intervals)
applies by (6). At fixed $s$, a block of $M$ consecutive $j$
with any incident $l_p$ above a fixed positive threshold
costs $\gg M$ in the sum of $\mathbb E_p d_p$ on its enlargement
by a fixed multiple of $M$. Thus $W(t_c)\gg M$. Choose $y$
maximizing $e^{-128m|y-t_c|/X}W(y)$ over the indicated roots.
It lies within $.006X$ of $t_c$ since $W(y)\ll D$ and
$\ln(D/M)=(.8\ln2+o(1))m<.768m$. Hence we have room to use
$$
             W(z)\le e^{128m|z-y|/X} W(y)                     \tag{10}
$$
at all roots below. Abbreviate $W=W(y)\gg M$ and omit the
subscript on brackets. The total bracket weight of all sites
in active blocks of a tiling is $O(W)$, by bounded overlap
of enlargements, $d_p\le l_p$ and relative weight variation
$1+o(1)$ over bounded multiples of $M$. The constant may
depend on the threshold.

### A maximum over ordinary displacements

Use $G_*(t)=\operatorname{diam}\{U(t+iH):|i|\le4M\}$.
For each required root $z$ tile $[0,9D]$ by blocks $C$ of
$M$ sites, completing a final block if necessary. Then
$$
       \sum_C M\max_{j\in C}G_*(z+jH)
                      \ll W(z)+O(X^{-10}).                   \tag{11}
$$
Indeed take a maximizing chord in each block and advance
until its length reaches $.4$. If this takes $v$ ordinary
steps, the initial length was $O(2^{-v})$ by exact doubling
of the small lifted arguments. At the new time the whole
block costs $\gg M$ on a fixed enlargement by
[Spread (3)](paired-intact-spread.md#3-a-local-diameter-estimate),
which allows arbitrary initial vertices. For each $v\le m^2$
the enlargements have bounded overlap, and the spatial weight
is bounded below throughout them. The time weight $q^v$
dominates $2^{-v}$. Chords still below threshold at all these
times cost $O(D2^{-m^2})$. This proves (11).

For a source $t=y+jH+s$ and any displacement $w$ in (1)
take $z=t+w$. Then $|z-y|\le X/(128m)+o(X/m)$, so (10)
bounds $W(z)$ by $O(W)$. The receivers at that displacement
have indices $2rp\in[0,8D]$ at root $z$, with at most one
per block. Each diameter is at most $G_*$ at its receiver.
Since $Mn\asymp D$, (11) bounds the row mean by $O(W/D)$
uniformly over **both** $n$ and $w$. The total bracket mass
is $O(D)$, proving
$$
                       [\max_n\mathcal X_{p,n}]\ll W.          \tag{12}
$$

### Recovering the reverse rows

Sum (9) over sources outside $S_p$. Every remote translation
has spatial size at most $8D$, so its weight ratio is between
$e^{-8/R_0}$ and $e^{8/R_0}$ off negligible end strips.
Thus the changed rows cost $O(\max_p\Delta_p/n_p)W+O(X^{-10})$
by translation. All terms with vanishing coefficients cost
$o(W)$ by the same argument and (12).

For the lower bound on the left, we must restore the sources
in $S_p$. Fix $p,s$ and one receiving block $C$. Its preimages
$$
           y+(j-2rp)H+s,\qquad j\in C,\quad n_p\le r<2n_p
$$
are distinct since $2p>M$. All lie on one $H$ progression
of length at most $9D$, coverable by $O(1)$ progressions
of $D_*$ sites inside $I$. Only $o(D_*)$ of the preimages
can belong to $S_p$. After division by $n_p$ their unweighted
cost is $o(M)$, uniformly even before averaging the primes.
This cost occurs only if the block is active at threshold
$.4$, since $B_p>0$ requires a larger chord. With the weight
ratios above and the active-block bound, the loss is $o(W)$.
Counting the preimages of a whole block is what permits
$o(NM)$ omitted starts on one progression.

Dropping the source restriction on the nonnegative upper terms
and changing variables to receivers now gives
$$
                   [B_p]\le e^{16/R_0}[E_p]+o(W).              \tag{13}
$$

## 6. The contradiction at 1.101 rows

### Upper bound from the true omission

The local estimate (6) of
[Simultaneous §4](paired-intact-simultaneous.md#4-a-local-bound-against-arbitrary-neighbors)
gives
$$
 [E_p]\le \lambda (W+[B_p])+o(W),\qquad
 \lambda=\frac1{8\ln2}
          \left(\frac23+\frac4\pi(1-\sqrt3/2)\right)<.151 .
                                                                  \tag{14}
$$
We give the weight details. Translate the second endpoint of
$E_p$ to its own site, with relative weight change $1+o(1)$.
This leaves $u_0(t)$ times $f(l_p(t))+f(l_p(t-h))$.
On blocks active at fixed small threshold $\theta$, one of the
two incident chords is $o(1)$ by (6) at $t-h$. Thus the sum is
$f(|U(t+h)-U(t-h)|)+o(1)$ uniformly. Apply the local estimate
to this continuous nonnegative $f$ on each whole active block,
using the common $L$ at a representative scale. It bounds the
average with $u_0$ by $\lambda/2$ times the average without it,
up to $o(1)$. Reverse the replacement and use the global weight
of the two incident terms, at most $(2+o(1))(W+[B_p])$.
The block errors cost $o_\theta(W)$ by §5.

On inactive blocks both chords are at most $\theta$.
Their contribution is $O(\theta^{1+\ln q/\ln2})W+O_\theta(X^{-10})$.
Indeed advance $\lfloor\log_2(1/(4\theta))\rfloor$ ordinary
times. No small angle wraps, and each chord grows by a factor
$\gg1/\theta$ at time-weight cost at most
$q^{-\log_2(1/(4\theta))}$. Translate the incident edge as
above. Only a bounded terminal strip for fixed $\theta$ is
lost. Letting $\theta$ decrease gives (14).
Since $e^{16/R_0}\cdot.151/(1-e^{16/R_0}\cdot.151)<.1783$,
(13) implies
$$
                         [B_p]\le .1783 W                     \tag{15}
$$
for sufficiently large scales.

### Lower bound from ordinary doubling

We show $[B_p]\ge .179 W-O(X^{-10})$. Write $a=\arcsin(l_p/2)$,
$L_0=\pi/2$, $\alpha=.179$. At the next ordinary time $a$
becomes $T(a)=2\min(a,L_0-a)$ since $x_p(t+1)=x_p(t)^2$.
Define on $[0,L_0]$
$$
 h_1(a)=2\alpha\sin a,\quad
 P(a)=\sum_{j\ge1}q^{-j}h_1(a/2^j),\quad G=P+h_1 .
$$
The series is uniformly bounded since $2q>1$. Consider
$$
       (2\sin^2 a-b)_+-h_1(a)+qP(T(a))-P(a).                 \tag{16}
$$
It vanishes for $a\le L_0/2$ by $qP(2a)=G(a)$.
For $a\ge L_0/2$ put $z=2a-L_0$. Then (16) equals
$$
     (\sin z-.101)_+-
                 \big(G((L_0+z)/2)-G((L_0-z)/2)\big).
$$
The difference in parentheses is at most $.596z-.01z^3$.
Indeed its series is
$$
           4\alpha\sum_{j\ge0}q^{-j}\cos(t_j)
                         \sin(z/2^{j+1}),\qquad
           t_j=\pi/2^{j+2}.
$$
Using $\sin v\le v$ gives linear coefficient at most
$$
    2\alpha\left(\sum_{j=0}^2 (2q)^{-j}\cos t_j+
                  \frac{(2q)^{-3}}{1-(2q)^{-1}}\right)<.5959 .
$$
In the first term alone use
$v-\sin v\ge v^3(1/6-(\pi/4)^2/120)$ for $v=z/2$.
The cubic saving is at least $.01z^3$.

Let $A(z)=(\sin z-.101)_+-.596z+.01z^3$. On
$[L_0/3,L_0]$ it is concave and positive at both ends.
If $0\le z<L_0/3$, the next angle is $L_0-z$ and the next
parameter is $L_0-2z\ge L_0/3$. Pair the two increments.
Their weighted lower bound
$$
                       A(z)+qA(L_0-2z)
$$
is concave on each side of $\arcsin(.101)$ in this interval.
Indeed its second derivative is at most
$-4q\cos(2z)+.06z+.24q(L_0-2z)<0$ on both pieces.
At $0,\arcsin(.101),L_0/3$ the values exceed
$.0015,.028,.176$ respectively, by substitution using
$.10117<\arcsin(.101)<.10118$.
These pairs are disjoint and all remaining increments are
nonnegative. Sum (16) with weights $q^s$ along the infinite
orbit. The potential contributes $-P(a_0)\le0$, so the
weighted sum of $(2\sin^2a-b)_+$ dominates that of $h_1(a)$.
Truncation at $m^2$ costs $O(q^{m^2})$ per spatial site.
After summation this proves the required lower bound.
It contradicts (15) since $W\gg M$, proving (7) and the theorem.

## 7. Reading the margin from the original two references

There is a version of (2) using only the original depth $m$ to
determine whether to include the term $1.101/N$. It also gives
an actual cosine test simultaneously over the window at nearly
every step prime if that term is present.

For a legal prime $q$, write $D_{m,q}=\Delta_{qH} Z_m$ and put
$$
       B_q(y)=D_{m,q}(y+qH)-D_{m,q}(y)=\Delta_{qH}^2 Z_m(y).
$$
At prime $q$ this is exactly $A_{r,0}(y)-A_{r,1}(y)$ for every
row, since the remote term cancels. Put $R=2N-1$.
At each witness $t$ in §1 and at each corresponding scale,
$$
 \boxed{\displaystyle
  \chi_p(t)=\mathbf1\!\left\{
      \max_{\substack{0\le k<2R\\0\le s\le2\lceil\log_2 N\rceil+4}}
                \|B_p(t+kh+s)\|>1/4
                    \right\}.}                                \tag{17}
$$
This is an integer test modulo $2^m$. All shifted starts are
in the scan throughout the window since $t\in I$ and all the
shifts are $o(X)$.

Indeed let $B_q^\infty$ use $Z_\infty$. The tail estimate of
§2 at depth $m$ gives $|B_q-B_q^\infty|\le256/\ln m$.
Also
$$
   B_q^\infty(y)\equiv -2^y(2^F-1)(2^{qH}-1)^2 S\pmod1.
$$
For rational $S$ every such norm eventually vanishes, so the
test is zero. Otherwise (2) gives $H_0>.175/N$. Since
$$
         Y_{r,0}(t)=\sum_{k=0}^{2r-1} B_p^\infty(t+kh),
$$
some $k$ in (17) has $\|B_p^\infty(t+kh)\|>.04/N^2$.
Whenever two successive norms are both below $1/3$, the
second is twice the first. Thus one of the ordinary advances
$s$ in (17) gives complete norm at least $1/3$. The finite
error is $o(1)$, proving (17).

### A common start for the smaller cosine over the whole window

If (17) is one, at one of its shifted starts $y$ the two
actual cosine means satisfy
$$
 \min_{i=0,1} C_i^p(y)
       \le |\cos(\pi B_p(y))|\le\tfrac12+o(1)                 \tag{18}
$$
**at every scale of the window**, even across a change in
the short cutoff. Indeed take the site of complete norm at
least $1/3$ found above. The half-sum of the two cosines
on each row is bounded above by the first right side,
which uses only the unchanged references.

In fact put $T=NMH$ at this witness. For every legal
prime $q$ of the gap with at most one exception there
is a $y\in[t,t+9T]$ giving (18) with $q$ in place of $p$
throughout the window. Suppose two distinct primes
$q_1,q_2$ both have complete norm below $1/3$ on this whole
interval. At $t$ the two norms are $O(2^{-9T})$ by doubling.
The integer multipliers $(2^F-1)(2^{q_jH}-1)^2$ have gcd
$G=(2^F-1)(2^H-1)^2$. The quotients are coprime and bounded
by $2^{4MH}$. A Bézout combination therefore gives
$$
                \|2^t G S\|\ll 2^{-9T+4MH}.
$$
But each multiplier in (3) is a multiple of $G$ with
quotient at most $2^{8T}$, since $(2r+1)h\le8T$.
This would imply $H_0(t)=o(1/N)$, a contradiction.

These tests distinguish the two cases at the witnesses.
They give no guarantee that the reading in (17) is one
on any unbounded sequence of windows.
