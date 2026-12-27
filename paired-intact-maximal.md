# Simultaneous control of every residue in the remote interval

The two signed gains in [Spread](paired-intact-spread.md)
can control the variation throughout **any** residue modulo
$h_0$ at the same successful start. One periodic factor,
fitted using just two primes, works throughout the interval.
This allows the displacement in Spread to be chosen after
seeing the start. The gains use the original two
references and the original $N$ equally weighted rows at
frequency one.

## 1. The maximal comparison

Use [Signed Mean §1](paired-intact-signed-mean.md#1-statement).
In particular $m$ is the bit length, $M=m^3$, $N=\lfloor X^{.8}\rfloor$,
$D=NM$, $h_0=2\prod_{q\le m/10}q$ with primes in the product,
$h=ph_0$ and $T=Dh_0$. The step prime $p$ is legal and
$M\le p\le 2M$. Write $g_{i,p}$ for the true omitted cosine
mean minus the actual cosine mean, and $H_i,J_i$ for the means
of $\|Y_{r,i}\|,\|Y_{r,i}\|^2$ with the complete turns $Y_{r,i}$.
Here $\|x\|$ denotes distance to the nearest integer.

### Fitting the common phase

Let $I$ be the interval of physical starts in the theorem below.
Write $Q=2^{h_0}$, $d_*=(Q-1)(Q^2-1)$, $e(x)=\exp(2\pi{\rm i}x)$
and $\rho=\exp(-1/(8\ln 2))$. For a legal prime $q$ put
$$
 \begin{aligned}
 F_{q,k}(y)&=e\big(2^y(Q^q-1)k/d_*\big),\\
 M^q(y)&=\mathbb E_{N\le r<2N}
     e\big(\Delta_{qh_0}Z_L(y+2rqh_0)\big).
 \end{aligned}
$$
Here $Z_L$ is the actual finite sum from Signed Mean. Use
the first two legal primes in increasing order and the central
$2h_0$ consecutive starts of $I$, taking the earlier ones in
case of a tie. Choose an integer $0\le k<Q^2-1$ minimizing
$$
                   \max_{q,y}|M^q(y)-\rho F_{q,k}(y)|
$$
on these pairs, breaking ties by the smallest integer.
An additive error at most $1/m$ in the minimum is harmless,
so finite precision suffices. With this one $k$ set
$$
                       U(y)=e(Z_\infty(y)-2^y k/d_*).
$$

### Spatial blocks

For $t,p$ form the physical interval
$$
         \mathcal I_p(t)=[t+2Nh-T/m,\ t+(4N-1)h].
$$
For each $z\bmod h_0$ list in order all its integer sites
of residue $z$. Split this list from the left into blocks
$C$ of $M$ sites, allowing a shorter last block. Adjoin up
to $8M$ sites of the list at each end of $C$, stopping at
the list boundaries, to obtain $C^+$. Use chord diameter
on the unit circle. Define
$$
 \boxed{\displaystyle
 V_p(t)=\max_{z\bmod h_0}\frac1N
              \sum_{C\text{ in the list for }z}
                         \operatorname{diam}\{U(y):y\in C^+\}.}
                                                               \tag{1}
$$
Each list has $O(N)$ blocks, so $V_p(t)=O(1)$.

**Theorem.** For $0<\eta,\epsilon<1$ there are $C_0,c>0$
depending only on $\eta,\epsilon$ such that the following
holds for every sufficiently large scale and every legal
strict gap. For $0<\lambda\le1$ set
$n=(\log_2^* m-\log_2^*(1/\lambda))_+$. On any interval
$I$ of at least $(C_0+(4-2\eta+\epsilon)n)T$ consecutive
physical starts in the scan, all but at most an $\eta$
proportion of legal primes have a start $t\in I$ with
$$
 \boxed{\displaystyle
       g_{i,p}(t)\ge c\big(V_p(t)+\lambda H_0(t)+J_i(t)
                                      +\Lambda(t)H_i(t)\big)
                     \qquad(i=0,1).}                          \tag{2}
$$
Here $\Lambda$ is (3) of Signed Mean. The larger coefficient
of [Local Gain §6](paired-intact-local-gain.md#6-a-larger-coefficient-for-controlled-gaps)
works for controlled gaps. At $\lambda=1/m$ the required
interval length is just $C_0T$. As in Spread, all the terms
on the right can vanish.

## 2. Adaptive choices and finite readings

For each integer $0\le v\le3h$ use the diameter in
[Spread §2](paired-intact-spread.md#2-a-stronger-comparison-on-the-intervening-sites)
with the fitted $k$. Then
$$
 \max_{0\le v\le 3h}\mathbb E_r
     \operatorname{diam}\{U(t+2rh+ah_0+v):
                          -2p\le a,\ ah_0+v\le h\}
                                                \le V_p(t).    \tag{3}
$$
In fact the $v$'s may vary by row provided they are congruent
modulo $h_0$. Write $w$ for their common least nonnegative
residue. The sites in one row are in $\mathcal I_p(t)$ since
$2h\le T/m$, and are within $2p$ spatial steps of
$t+2rh+w$. The latter sites belong to different blocks as
$r$ varies. Their enlarged blocks therefore cover the sets
in (3) with each diameter used at most once. At $v=0$ this
also bounds twice $K_p(t)$ of Spread, by its triangle
inequality and the $2h_0$-periodicity of $F_{p,k}$. The
same holds for any coupling of two uniform rows.

More generally let $B$ be any nonempty set of integer
offsets in $[-T/m,h+T/m]$, all congruent modulo $h_0$.
Write $w=\max B-\min B$ and $b=(\max B-h)_+$. Then
$$
 \mathbb E_r\operatorname{diam}\{U(t+2rh+a):a\in B\}
                   \ll (1+w/(Mh_0)+2^b)V_p(t).                 \tag{4}
$$
For rows inside the interval, sum the block diameters
along the span of the set, using the overlaps of consecutive
enlargements. Each block meets at most $O(1+w/(Mh_0))$
such spans by row spacing. If a row exceeds the right end by
$b_r>0$, shift the whole set to the left by $b_r$. It now
fits since its span is at most $h+2T/m$. Even with a new
residue, its diameter is at most $NV_p(t)$ by the same
chain argument. Returning to the original set costs a factor
at most $2^{b_r}$ by $U(y+1)=U(y)^2$. These factors sum
to at most $2^{b+1}$ since successive excesses differ by
$2h$. This proves (4) simultaneously for every $B$.

For a finite version let $V_p^{(a)}$ use $Z_a$ in place of
$Z_\infty$, with the same fitted $k$. For an absolute $C_1$
both
$$
         (V_p^{(2m)}-C_1/X)_+,\qquad
         (V_p^{(m)}-C_1/\ln m)_+
$$
are lower bounds for $V_p$. Indeed the first tail is
$O(X2^{-2m})$ by $V(n)\le n$ for the arithmetic function
in Signed Mean, and the second is $O(1/\ln m)$ by
[Disjoint (5)](paired-disjoint.md#2-disjointness-and-exact-cancellation).
Each change of diameter costs at most twice the maximum
change of a unit, and the number of blocks is $O(N)$.

## 3. Reduction to a local comparison

Argue by contradiction along failures with $C_0\to\infty$
and $c\to0$. As $V_p$ is bounded, the failing primes satisfy
$\max_i C_i^p(t)\ge\rho-o(1)$ on $I$, where $C_i^p$ are the
actual cosine means. Apply the reduction of
[Local Gain §1](paired-intact-local-gain.md#1-statement).
We retain a positive proportion of the primes, in a band
$P_0\le p\le1.01P_0$ with $M\le P_0$ and $p\le\alpha M$,
where
$$
       \alpha=\min(2,2-\eta+\epsilon/10),\qquad
       \sigma=\epsilon/100 .
$$
Prime averages in the proof are uniform on this family.
All implicit constants may depend on $\eta,\epsilon$.

### Identifying the fitted index

The [periodic model](paired-intact-model.md) on a fixed
strict interior gives $M^q(y)=\rho F_{q,k_*}(y)+o(1)$
for one index $k_*$ and **all** legal $q$. It therefore
holds on the two-prime fitting sample, and the fitted $k$
has error $o(1)$ there as well. For each of the two primes
the ratio $F_{q,k}/F_{q,k_*}$ is a doubling orbit with
period dividing $2h_0$. Its centered arguments are $o(1)$
throughout a period, so double without wrapping and vanish.
Since $Q^2-1$ is odd we get
$$
       Q^2-1\mid(k-k_*)(1+Q+\cdots+Q^{q-1})
$$
for both primes. The two geometric sums are coprime.
A common divisor divides $Q-1$ by the gcd identity for
$Q^q-1$, so divides both primes. Hence $k=k_*\bmod Q^2-1$.
Changing the lift by $Q^2-1$ multiplies $U$ by a factor
constant in each residue modulo $h_0$. Every diameter in
(1) and every ratio below is unaffected.

### Source estimates

Use $x_p(y)=U(y+h)/U(y)$, $l_p=|1-x_p|$, $d_p=l_p^2/2$.
On the working interior,
$$
    \min(l_p(y),l_p(y+h))=o(1),\qquad x_p(y+1)=x_p(y)^2
$$
by [Signed Mean §2](paired-intact-signed-mean.md#2-the-remote-mean-and-its-periodic-approximation).
Write $\mathcal A_p f(y)=\mathbb E_r f(y+2rh)$.
With $w(y)=e(Z_L(y)-Z_\infty(y))$ use the error
$$
    E_p(y)=2(u_0(y)+u_0(y+h))l_p(y),\qquad
                u_0(y)=\min(1,|1-w(y)|).
$$
Keep the density
$$
       \delta(J)=\sup_{y\in J} D^{-1}\!
               \sum_{|j|\le\sigma D/2}\mathbb E_p l_p(y+jh_0)
$$
of Local Gain. It is $o(1)$ on the initial concentric
interval $J_0$ of length $(1-\sigma)|I|$ rounded inward.

Use the two indicators $S_p$ from
[Local Gain §2](paired-intact-local-gain.md#2-two-tests-for-the-sources).
Their parameter pairs $(\kappa,e_0)$ are
$(1,m^{-1.96})$ and $(m^{-.2+o(1)},0)$ respectively, using
the exact density $\kappa$ specified there. At fixed $y$ the reverse mean
of $S_p(y-2rh)$ on each interval of at least $N/m^7$
consecutive rows is $(1+o(1))\kappa$. On $S_p(y)=1$ we have
$$
 \mathcal A_p(d_p-E_p)(y)\le
    o(1)\big(\mathcal A_p l_p(y)+V_p(y)\big)
           +O\big(l_p(y)+l_p(y+h)+e_0\big).                   \tag{5}
$$
Indeed at the reference witnessing failure, the extra
right side in Local Gain (2) is just $cV_p(y)$, as in
[Spread §5](paired-intact-spread.md#5-the-improvement-step-and-iteration).
The same reasoning applies to the first test in the
shorter-interval argument of Local Gain §5, giving the
alternative last error $O(m^{-1.96}+\lambda)$ without
a condition on the local chords.

### The step to be proved

Take $J\subset J_0$ of length at least $40T$. Remove
$\lceil(2\alpha+5\sigma)T\rceil$ sites on the left and
$\lceil5\sigma T\rceil$ on the right to give $J'$. For an
integer $1\le A\le3m$ satisfying $A^2\delta(J)\le c_0\kappa$
with $c_0$ sufficiently small, we will prove
$$
                  \delta(J')\ll e_0+\kappa^{-1}2^{-A}.         \tag{6}
$$
We will also prove $\delta(J')\ll m^{-1.96}+\lambda$
without that condition using the first test at $A=3m$.

Fix $t_0\in J'$. As in
[Local Gain §3](paired-intact-local-gain.md#3-a-local-improvement-step)
choose $a,a'$ with
$$
 \begin{gathered}
   a'-a=25D,\qquad a\le-\sigma D,\qquad a'\ge\sigma D,\\
   [t_0+(a-(2\alpha+3\sigma)D)h_0,\
                 t_0+(a'+3\sigma D)h_0]\subset J .
 \end{gathered}
$$
Use the coordinates and ranges
$$
 \begin{aligned}
 y_{j,s}&=t_0+jh_0+s,\qquad 0\le s<h_0,\\
 \Delta&=2Np,\quad \Delta_0=2NP_0,\\
 \mathcal S_p&=[a-\Delta-\sigma D,a'-2\Delta+\sigma D],\qquad
 \mathcal R=[a-\sigma D,a'+\sigma D].
 \end{aligned}
$$
The source index $j\in\mathcal S_p$ gives receiving indices
$\ell=j+2rp\in\mathcal R$. Use integer sites in these ranges.
On sources restrict $S_p$ further by requiring
$$
       l_p(y+v),\,l_p(y+h+v)\le .4 \quad(0\le v\le A).
$$
Write $\widetilde S_p$ for the resulting indicator. These
local chords at $v=0$ are then $O(2^{-A})$ by doubling.
At any receiver this removes a proportion $O(A\delta(J))$
of the $N$ reverse rows by Local Gain (6). Its proof
still fits since $s+A<h_0+3m=o(T)$. For the version of
(6) with no density condition use $\widetilde S_p=S_p$
and the alternative error in (5).

The issue in averaging (5) is that $V_p(y)$ can use a
different maximizing residue at each source, even at
nearby sources for the same prime. We split the receiving
range according to the weight of sources that can reach
it. Each part will have its own choice of ordinary residue,
shared by all primes.

## 4. Spatial weights near the ends

Put $A'=2A/\sigma$ and use the basic weights
$$
 \begin{aligned}
 B_p(j)&=\exp\big(-A'\operatorname{dist}
                           (j,[a-\Delta,a'-2\Delta])/D\big),\\
 \Omega_p(\ell)&=\frac1{\Delta}\int_0^\Delta
       \exp\big(-A'\operatorname{dist}
                           (\ell-v,[a,a'-\Delta])/D\big)\,dv,
                     \qquad \Omega=\Omega_{P_0}.
 \end{aligned}
$$
The second is the continuous reverse average of the first
before selection or truncation. Local Gain §3 gives
$\Omega/1.01\le\Omega_p\le\Omega$, and $\Omega\ge\sigma/8$
on $|\ell|\le\sigma D/2$.

Measure the approach to either end in the coordinates
$$
 \begin{array}{ll}
 x_-(\ell)=\ell, & x_+(\ell)=a+a'-\ell,\\
 z_{p,-}(j)=j+\Delta, & z_{p,+}(j)=a+a'-j-2\Delta .
 \end{array}
$$
For $\ell=j+2rp$ we have
$x_\pm(\ell)-\Delta\le z_{p,\pm}(j)\le x_\pm(\ell)$.
Define
$$
 b(x)=e^{-A'(a-x)_+/D},\qquad
 \mathcal L(x)=D^{-1}\int_{-\infty}^x b(w)\,dw
       =\begin{cases}
          e^{A'(x-a)/D}/A' & x\le a,\\
          1/A'+(x-a)/D    & x\ge a .
        \end{cases}
$$
In both coordinates $B_p(j)\le b(z_{p,\pm}(j))$. The
logarithms of $b,\mathcal L$ are $A'/D$-Lipschitz.

Use a central cell with both $\mathcal L(x_\pm)\ge1/8$
and side cells $E$ given by
$$
       u\le\mathcal L(x_\pm(\ell))<2u,\qquad
                    u=2^{-n},\quad n\ge4 .                    \tag{7}
$$
These partition $\mathcal R$, as the two sides are disjoint.
There are $O_\epsilon(A+1)$ nonempty cells since
$\mathcal L\ge e^{-2A}/A'$ there. Denote the size parameter
by $u_E$, using one for the central cell.

### Source and receiver weights for each cell

For the central cell let $B_{p,E}=B_p$, $\Omega_E=\Omega$.
For each side cell put
$$
 f(w)=\min(w^2,w^{-2}),\qquad
 m_u(x)=\int_0^{\mathcal L(x)}f(v/u)\,dv .
$$
Then $m_u\ll\min(u,\mathcal L)$ and $m_u(x)\gg_c u$
if $\mathcal L(x)\ge cu$ for fixed $c>0$. Its logarithm
has Lipschitz constant $O(A'/D)$, as follows by integrating
the two powers. Let $\chi$ be one up to $a+D/2$, decrease
linearly to zero at $a+D$, and stay zero thereafter. Use a
sufficiently large fixed $C_*$ and set
$$
 \begin{aligned}
 B_{p,E}(j)&=B_p(j)\big(C_*u+
                      f(\mathcal L(z_{p,\pm}(j))/u)\big),\\
 \Omega_E(\ell)&=C_*u\Omega(\ell)
             +\frac D{\Delta_0}\chi(x_\pm(\ell))m_u(x_\pm(\ell)).
 \end{aligned}                                                 \tag{8}
$$
Each of these weights is used on its **whole** range of
sources or receivers. They satisfy
$$
    \sum_E B_{p,E}(j)\ll B_p(j),\qquad
    \sum_E\sum_{\ell\in\mathcal R}\Omega_E(\ell)\ll D.         \tag{9}
$$
The first bound holds also for real $j$, since the dyadic
sum of $f(v/u)$ is bounded for every $v>0$. The second
uses $m_u\ll u$. All logarithms of the weights have
Lipschitz constants $O_\epsilon(A/D)$, using $\Omega\gg1$
on the transition strip of $\chi$ in either coordinate.
On any fixed multiple of $M$ sites near either end of
$\mathcal R$ each $\Omega_E\ll_\epsilon e^{-2A}$, by
$m_u\le\mathcal L$ at the near end and $\chi=0$ at the
far one.

Let $E^+$ be $E$ enlarged by $\lceil D/m\rceil+20M$
sites at each end, intersected with $\mathcal R$. On $E^+$
and a further fixed multiple of $M$ sites inside $\mathcal R$
we have
$$
                         \Omega_E\gg_\epsilon u_E .            \tag{10}
$$
For a side cell, $\chi=1$ there and $\mathcal L$ has changed
by at most a bounded factor since $A\le3m$. For the central
cell the long plateau in $\Omega$ gives the bound directly.

### Reverse averages

With $j=\ell-2rp$ inside the average, for every
$\ell\in\mathcal R$ and $s$ we have
$$
 \begin{aligned}
 .96\kappa\Omega_E(\ell)-O_\epsilon(e^{-2A})
 &\le\mathbb E_r\mathbf1_{\mathcal S_p}(j) B_{p,E}(j)
                             \widetilde S_p(y_{j,s})\\
 &\le1.04\kappa\Omega_E(\ell)+O_\epsilon(e^{-2A}).             \tag{11}
 \end{aligned}
$$
First take the full continuous average before testing
and truncation. For a side cell the basic term gives
$C_*u\Omega_p$. The added term integrates in the coordinate
$z=z_{p,\pm}(j)$ from $x-\Delta$ to $x$, where
$x=x_\pm(\ell)$, with density $1/\Delta$. For $x\le a+D$
the profile $B_p$ equals $b(z)$ throughout that interval.
The resulting extra term is
$$
                     \frac D\Delta(m_u(x)-m_u(x-\Delta)).
$$
The second summand costs $O(e^{-A'})$ since $\Delta\ge2D$.
This compares the weights when $\chi=1$, using
$\Delta_0\le\Delta\le1.01\Delta_0$.

For $a+D/2\le x\le a'-D$ we have $\Omega\gg1$ and both
the actual and proposed extra terms are $O(u)$ by
$B_p\le b(z)$. For $x>a'-D$ all $z\ge a'-5D$, so the
extra term is $O(u^2\Omega_p)$ by the decreasing power in
$f$. Choose $C_*$ so these discrepancies are at most
$.005 C_*u\Omega$. This proves the continuous comparison
with room to spare.

The Riemann sum and the reverse test by $S_p$ give a
relative error $o(1)$ after including $\kappa$, by splitting
the rows into intervals of length between $N/m^7$ and
$2N/m^7$ as in Local Gain §3. The relative variation on
such an interval is $O_\epsilon(A/m^7)$. The maximum
source weight over the rows is at most $O_\epsilon(A)$
times its continuous average, by integrating within
distance $\gg_\epsilon D/A$ on one side of a maximizer.
Thus removal of the future failures on $\mathcal S_p$
costs a relative $O_{\eta,\epsilon}(A^2\delta(J)/\kappa)$
against the full tested mass, made at most $.01$ by
choosing $c_0$ small. This removal is omitted in the
unconditional first step. Cutting to $\mathcal S_p$ costs
$O_\epsilon(e^{-2A})$ absolutely by (9), proving (11).

## 5. Choosing the ordinary residue in each cell

Write
$$
 G_*(y)=\operatorname{diam}\{U(y+ah_0):|a|\le20M\}.
$$
Tile the receiving indices $\mathcal R$ from the left by
blocks $J_1$ of $M$ integers, with a possible shorter last
block. Define
$$
 Z_E=\max_{0\le s<h_0}
       \sum_{J_1:\,J_1\cap E^+\ne\varnothing}
                    M\max_{\ell\in J_1} G_*(y_{\ell,s}).
$$
Choose a maximizing $s_E$ and take
$\pi_{E,s}=.995^{(s-s_E)\bmod h_0}$ using the least
nonnegative residue. For the central cell add $.995^s$ to
this weight. For every $E$ its total over $s$ is at most
$400$ and
$$
     \pi_{E,(s+1)\bmod h_0}\ge .995\,\pi_{E,s}.
$$
Write
$$
 [F]_E=\sum_{\ell\in\mathcal R}\sum_{0\le s<h_0}
        \Omega_E(\ell)\pi_{E,s}\mathbb E_p F_p(y_{\ell,s}),
       \qquad W=\sum_E[l]_E .
$$
The central cell at $s=0$ gives
$$
            W\ge(\sigma/8)
             \sum_{|j|\le\sigma D/2}\mathbb E_p l_p(t_0+jh_0).
                                                               \tag{12}
$$

### The two weighted estimates

For the error $E_p$ in (5), write $[E_p]_E$ for its
bracket with prime average. Then
$$
 \begin{aligned}
     [d]_E   &\ge .49[l]_E-O_{\eta,\epsilon}(D e^{-2A}),\\
     [E_p]_E &\le .32[l]_E+O_{\eta,\epsilon}(D e^{-2A}).        \tag{13}
 \end{aligned}
$$
These are the estimates of
[Signed Mean §6](paired-intact-signed-mean.md#6-a-weighted-comparison-at-each-interior-root)
with cyclic ordinary weights. At $s=h_0-1$ the next
ordinary step sends $(\ell,s)$ to $(\ell+1,0)$. Thus a
forward step costs at most $(1+o(1))/.995<e^{.01}$ in
the weights, except on a spatial end strip. Each fixed
multiple of $M$ sites at the ends costs $O(D e^{-2A})$.
Consequently the argument with $2l-l'\le l^2$ for the
next chord $l'$ gives the first inequality. Advancing
a fixed number of times as in (15) there gives a bound
$O(\theta^{1-.01/\ln 2})[l]_E+O_\theta(D e^{-2A})$ on
the contribution of chords at most $\theta$.

At each fixed $s$ the spatial weights change by a ratio
$1+o(1)$ on every fixed multiple of $M$ sites. Hence by
Signed Mean (13), the total weight of active blocks at a
fixed threshold $\theta$ is $O_\theta([l]_E+D e^{-2A})$.
After translating the second endpoint in $E_p$, replace the
sum of incident chords on these blocks by the distance
between the two neighbors up to $o(1)$ per site, using the
small minimum in §3. Apply Signed Mean (12) and undo
the replacement. This costs at most $(4\cdot .076+o(1))[l]_E$
plus the end errors. The small-chord estimate applies on
the remaining blocks, giving the second bound of (13) by
taking $\theta$ small. All estimates are uniform in $E$.

### Controlling the chosen maxima

We claim
$$
                    \sum_E u_E Z_E\ll W+D2^{-A}.               \tag{14}
$$
At a fixed ordinary residue a block containing a site
with $G_*\ge .4$ has a bounded enlargement by $O(M)$
indices with sum of $\mathbb E_p d_p$ at least a fixed
multiple of $M$. This is
[Spread (3)](paired-intact-spread.md#3-a-local-diameter-estimate)
with the initial radius increased to $20M$. Indeed two
near-preserving moves enlarge the radius to $24M$,
and the multiplier estimate there applies to all
differences up to $49M$ with a fixed change of constant.

For each block in $Z_E$ take a pair realizing its maximum
at $s_E$. Follow its chord forward to the first ordinary
advance $v\le A$ at which it reaches $.4$, including
$v=0$. If it reaches the threshold then its original
length is $O(2^{-v})$ by doubling below the threshold.
At that later time the block estimate just given applies,
with a shift of at most one spatial index from wrapping
since $A<h_0$. By (10) and the choice of ordinary weights,
this charges $u_E$ times the initial block contribution
to the sum of weighted $\mathbb E_p l_p$ on that enlargement
at a cost $O(2^{-v}(.995)^{-v})$. For each $v$ the enlargements
overlap boundedly, and these costs are summable. Blocks
whose enlargements reach outside $\mathcal R$ cost
$O(D e^{-2A})$ by the end bound and (10).

If the threshold is never reached the initial length
is $O(2^{-A})$. Thus for each cell
$$
 u_E Z_E\ll [l]_E+
      2^{-A}\sum_{\ell\in\mathcal R}\Omega_E(\ell)+D e^{-2A}.
$$
Here a partial last block is again covered by the end bound.
Now use (9) and $(A+1)e^{-2A}\ll2^{-A}$ to obtain (14).

## 6. Charging the maximal term

For each $j\in\mathcal S_p$ take the set of receiver cells
containing at least one $\ell_r=j+2rp$ for $N\le r<2N$.
For a side cell $E$ to belong to this set, we must have
$$
                 \mathcal L(z_{p,\pm}(j))\le 2u_E .            \tag{15}
$$
This follows from $z_{p,\pm}(j)\le x_\pm(\ell_r)$ and (7).
Write $I_{p,E}(j)$ for this necessary condition as an
indicator, identically one for the central cell.

### Covering the whole physical interval

Fix a source $t=y_{j,s}$, a prime $p$ and any physical
residue $z\bmod h_0$. In the coordinates $y_{\ell,s'}$
the entire list in (1) uses one $s'$, the least
nonnegative residue of $z-t_0$. Its first and last
indices lie in
$$
           [j+\Delta-D/m,\ j+2\Delta-p] .
$$
Indeed $(s-s')/h_0$ has absolute value less than one,
and $D/m$ is integral. Assign each block $C$ of this
list by its first index $\ell'$.

* For $\ell'\ge j+\Delta$ use the nearest $\ell_r$,
  breaking ties by smaller $r$. The distance is at most
  $p$, also at the right end since $\ell_{2N-1}=j+2\Delta-2p$.
* For $\ell'<j+\Delta$ use the nearest point of the
  translated list $\ell_r-D/m$, with the same rule.
  This list spans the left extension, so the distance
  is again at most $p$. Assign the block to the
  **untranslated** index $\ell_r$.

Each list has bounded multiplicity in this assignment
since the first indices are spaced by $M$ and $p\le2M$.
In both cases if $\ell_r\in E$ and $\ell'\in\mathcal R$,
then $\ell'\in E^+$. Moreover $C^+$ lies within $9M$
spatial steps of $y_{\ell',s'}$, so its diameter is
bounded by $G_*(y_{\ell',s'})$. Distinct first indices
inside $\mathcal R$ lie in distinct blocks $J_1$. Thus
the contribution in (1) from all such blocks assigned
to $E$ is at most $Z_E/(MN)=Z_E/D$.

If any first index lies outside $\mathcal R$, the source
$j$ is within $D/m+2M$ of an outer end of $\mathcal S_p$.
There $B_p(j)\ll_\epsilon e^{-A}$ by its definition.
Write $I_{\rm end}(j,p)$ for this last end-strip indicator.
Bounding the escaped contribution trivially by $O(1)$,
the preceding estimates give
$$
            V_p(y_{j,s})\ll I_{\rm end}(j,p)
                      +D^{-1}\sum_E I_{p,E}(j) Z_E .           \tag{16}
$$
This bound is independent of $z$. The maximizing residue
in (1) is free to change with all the source data.

### Total source weight for a given receiver cell

For each prime and each $E$ we have
$$
 \sum_{E'}\sum_{0\le s<h_0}\pi_{E',s}
 \sum_{j\in\mathcal S_p} B_{p,E'}(j)\widetilde S_p(y_{j,s})
                   I_{p,E}(j) \ll \kappa D u_E .              \tag{17}
$$
For a side cell majorize the indicator by
$$
         \psi_{p,E}(j)=\min\left(1,
                  \left(\frac{2u_E}{\mathcal L(z_{p,\pm}(j))}
                  \right)^2\right),
$$
using one for the central cell. For each $E'$ the logarithm
of $B_{p,E'}\psi_{p,E}$ has Lipschitz constant
$O_\epsilon(A/D)$. At fixed $s$ split $\mathcal S_p$
on each residue modulo $2p$ into strings of between
$N/m^7$ and $2N/m^7$ sites. There is enough length
for such a partition since the source interval has length
at least $21D$. In reverse order each string is a translate
of a row subinterval of the required kind. Drop the future
deletions and apply the reverse bound for $S_p$. The weights
vary by a ratio $1+o(1)$ on a string, so the spatial sum
in (17) is at most a constant times
$$
             \kappa\int_{\mathbb R} B_{p,E'}(j)
                                         \psi_{p,E}(j)\,dj .
$$
We passed to the integral by the same variation bound over
one site. This estimate is independent of $s$. Sum in $s$
using the bounded mass of $\pi_{E',s}$, then in $E'$ by
(9) **inside the integral**. For a side cell, $B_p\le b(z_{p,\pm})$
and $v=\mathcal L(z_{p,\pm})$ give
$$
         \int_{\mathbb R} B_p(j)\psi_{p,E}(j)\,dj
           \le D\int_0^\infty \min(1,(2u_E/v)^2)\,dv
           \ll D u_E .
$$
For the central cell the integral of $B_p$ is $O(D)$.
This proves (17) with no loss proportional to the number
of cells or residues.

Use (16)–(17) and then (14). The end-strip term can
be summed without any test, using (9) and the bounded
ordinary masses. We obtain
$$
 \sum_{E'}\sum_{0\le s<h_0}\pi_{E',s}
 \sum_{j\in\mathcal S_p} B_{p,E'}(j)\widetilde S_p(y_{j,s})
                         V_p(y_{j,s})
       \ll D e^{-A}+\kappa\sum_E u_E Z_E
       \ll \kappa W+D2^{-A}.                                 \tag{18}
$$

## 7. Iteration and the right endpoint

Multiply (5) by the source weights
$B_{p,E}(j)\widetilde S_p(y_{j,s})\pi_{E,s}$ and sum over
sources, ordinary residues and cells, averaging in $p$.
The extra term $o(1)V_p$ costs $o(\kappa W)+O(D2^{-A})$
by (18). The local errors cost $O(D(2^{-A}+e_0))$ by (9)
and bounded ordinary masses. In the row means change
variables to $\ell=j+2rp$ and apply (11) separately to
$d_p,E_p,l_p$, which are nonnegative and bounded. Its
additive errors sum to $O((A+1)D e^{-2A})$. We conclude
$$
      .96\kappa\sum_E[d]_E
      \le1.04\kappa\sum_E[E_p]_E+o(\kappa W)
                            +O(D(2^{-A}+e_0)).
$$
By (13) and $.96\cdot .49>1.04\cdot .32$ this bounds
$W/D$ by $O(e_0+\kappa^{-1}2^{-A})$, since $e_0=0$
unless $\kappa=1$. Now (12) proves (6). In the first
step without future deletions, use the alternative local
error from §3. The same proof gives
$\delta(J')\ll m^{-1.96}+\lambda$ at $A=3m$.

Thus [Local Gain §§4–5](paired-intact-local-gain.md#4-iteration-and-the-simultaneous-gains)
give the same iteration and length bound. Briefly, after
the initial step the reciprocal fourth root of the density
tends to infinity and has iterated logarithm at least
$\min(\log_2^* m,\log_2^*(1/\lambda))-O(1)$. It grows by
at least exponentiation up to $m^{.47}$ by the first
test, using at most $n+O(1)$ steps. The second test at
$A=\lfloor m^{.6}\rfloor$ and then $A=3m$ gives
$D\delta=o(1)$. The total length lost after forming
$J_0$ is at most
$$
            (n+O(1))((2\alpha+10\sigma)T+2).
$$
The length remaining divided by $T$ tends to infinity
by the slack in (2)'s hypothesis and $C_0\to\infty$.
By the active block bound of Signed Mean (13) we have
$l_p=o(1)$ there uniformly for every retained prime.

### Bounding every block by the last row

As in [Spread §6](paired-intact-spread.md#6-the-last-row-controls-the-extra-cost)
the centered lifts $v_p$ of $x_p$ in turns double without
wrapping on this interval. They are exponentially small
in its length on its middle half. Two distinct retained
primes give a Bézout path for one spatial step with
$O(M)$ moves and excursion $O(M^2h_0)=o(T)$. Telescoping
along the path gives the same exponential smallness on a
slightly smaller interval for the centered lift $v_1$ of
$U(y+h_0)/U(y)$. It too doubles as a real number. Work on
the middle quarter so that all sites in (1) fit within
these estimates. With $R=2N-1$ we have
$$
       v_p(t)=\frac{Q^p-1}{Q-1}v_1(t),\qquad
       \|Y_{R,0}(t)\|=(Q^{2Rp}-1)|v_p(t)|.
$$
The first identity telescopes adjacent sites, and the
second uses the $2h_0$-periodicity of $F_{p,k}$.

Let $b_C$ be the last physical site in $C^+$. Telescoping
the ratios between any two sites of $C^+$ gives
$$
 \operatorname{diam}\{U(y):y\in C^+\}
       \le \frac{2\pi}{Q-1}\,2^{b_C-t}|v_1(t)|.
$$
At a fixed residue the successive distinct last sites
differ by at least $h_0$. Only the rightmost site of
the list can repeat and its multiplicity is bounded
by ten, including the possible partial block. Hence
the sum of $2^{b_C-t}$ is bounded by a constant times
$2^{(4N-1)h}=Q^{(2R+1)p}$, uniformly over residues.
This uses the precise upper endpoint of $\mathcal I_p(t)$. It follows
that
$$
                    V_p(t)\ll\frac{\|Y_{R,0}(t)\|}{N}
                                  \le H_0(t).
$$

Finally [Signed Mean §7](paired-intact-signed-mean.md#7-both-gains-at-one-start)
gives a start in this quarter where $g_{0,p}\gg H_0$.
With trivial parity factor it also gives $g_{1,p}\gg H_0$
and $H_1\le H_0$. Otherwise the same start has $g_{1,p}>1.25$.
These estimates contradict failure of (2) since $J_i\le H_i$,
$\lambda\le1$ and $\Lambda$ is bounded. The reasoning
includes $H_0=0$ and completes the proof.
