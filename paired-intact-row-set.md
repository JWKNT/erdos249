# A common set of rows at the start of both signed gains

The [signed comparison](paired-intact-joint-rate.md) controls
two full cosine means at one start. On individual rows the
sets giving positive contributions to the two gains could
in principle be disjoint. We obtain both signed bounds
and at least $N(\ln m)^{1-o(1)}/m$ **common rows at that same
start**, with a linear bound at each reference on every
counted row. This also holds at each of the separated
starts in [Fixed Count](paired-intact-fixed-count.md) and
[Centered](paired-intact-centered.md).

The proof uses two bounds for exceptional ordinary times. In the
limiting argument a whole parity may fall short of the usual
projection bound at one time. The atom of the omission then
restricts the direction of an edge one time earlier. In the
finite comparison we allow the individual row count to fail
at any two times in a fixed long window. The two exceptions
can depend on the start of each row average.

## 1. Statements

Use the original gap, odd pairing, scan, step and cutoffs
of [Joint Rate §1](paired-intact-joint-rate.md#1-the-trial-and-the-bounds).
Write
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\quad B=\ln m,\quad b=\ln B,\quad
 P=m/10,\quad \Pi=\prod_{q\le P}q,\quad h_0=2\Pi,\\
 M=m^3,\quad N=\lfloor X^{.8}\rfloor,\quad D=NM,\quad
 T=Dh_0,\quad L=\lfloor\log_2(X/(m e^{\sqrt B/4}))\rfloor.
 \end{gathered}
$$
Products over $q$ are over primes. Take any legal strict gap
$G=3g$, so $4\mid g$, $m^{1.08}\le G\le .075X$ and
$\operatorname{lcm}(1,\ldots,\lfloor\sqrt{\ln\ln X}\rfloor)\mid g$.
Take a legal prime $p\in[M,2M]$ so $p\nmid G+j$ for $|j|\le3m$,
and put $h=ph_0$. The scan consists of the consecutive starts
$t=3n-3+j_0$ with $.852X\le n\le.878X$, $4\mid n$ and
$0\le j_0\le11$. Use $e(x)=\exp(2\pi\mathrm i x)$,
$\Delta_a f(t)=f(t+a)-f(t)$, distance $\|x\|$ from the integers,
and the representative $\operatorname{ctr}(x)\in[-1/2,1/2)$.
Put
$$
 \begin{gathered}
 V(y)=\sum_{\substack{d\mid y,\ 1<d<y\\ (y/d,\Pi)=1}}\varphi(d),
 \qquad
 Z_k(t)=\sum_{a=1}^k2^{-a}\Delta_G V(t+a),\qquad D_k=\Delta_h Z_k
 \quad(k=L,m,\infty).
 \end{gathered}
$$
For $N\le r<2N$ and $i=0,1$ write
$$
 \begin{aligned}
 A_{r,i}(t)&=D_L(t+2rh)-D_m(t+ih),\\
 Y_{r,i}(t)&=D_\infty(t+2rh)-D_\infty(t+ih),
       & U_{r,i}(t)&=A_{r,i}(t)-Y_{r,i}(t),\\
 g_{i,p}(t,r)&=\cos(2\pi U_{r,i}(t))-\cos(2\pi A_{r,i}(t)),
       &g_{i,p}(t)&=\mathbb E_r g_{i,p}(t,r),\\
 H_i(t)&=\mathbb E_r\|Y_{r,i}(t)\|,
       &J_i(t)&=\mathbb E_r\|Y_{r,i}(t)\|^2 .
 \end{aligned}
$$
All means are uniform on the original $N$ rows.

Use the finite coefficient $\Lambda_{\rm a}(t)$ of Joint Rate
(1)–(2). Explicitly let $J=\lceil4B\rceil$,
$F_P(y)=\prod_{q\le P,\ q\mid y}(1-1/q)$, and
$$
 \begin{aligned}
 a_{v,j}(t)&=2^{-j}F_P(t+vG+m+j)(t+vG)/2^m
                          &&(v=0,1,\ 1\le j\le J),\\
 A_q(t)&=\frac m q\max_{c\bmod q}
    \left|\sum_{vG+j\equiv c\bmod q}(-1)^v a_{v,j}(t)\right|
                          &&(P<q\le m B^3),\\
 R_t(x)&=\sum_{q:A_q(t)\ge x}1/q,\qquad
 \Lambda_{\rm a}(t)=\frac Bm
      \max_{\substack{x>0\\R_t(x)>0}}\frac{x}{\ln(B/R_t(x))}.
 \end{aligned}
$$
By [Joint Rate §2](paired-intact-joint-rate.md#2-size-of-the-coefficient),
$m^{-1}=o(\Lambda_{\rm a})$ and
$\Lambda_{\rm a}\ll B/(mb)$ uniformly.

For an absolute constant $c_*>0$ chosen in §9 put
$$
     f_m=c_*\frac{B\exp(-\sqrt{2(\ln 2)b})}
              {m b^2\lceil\sqrt{2b/\ln2}\rceil}
          =\frac{(\ln m)^{1-o(1)}}m.
$$

**Theorem 1.** For fixed $0<\eta,\epsilon<1$ there are
$c,C>0$ depending only on these parameters for which the following
holds at all sufficiently large scales, for every legal strict
gap. Take $0<\gamma\le1$, possibly varying with the scale,
and any interval $I$ in the scan of length at least
$$
   \left(C+(4-2\eta+\epsilon)
       (\log_2^*m-\log_2^*(1/\gamma))_+\right)T ,
$$
where $\log_2^*$ counts iterations to reach a value at most one.
All but at most an $\eta$ proportion of the legal primes have
a start $t\in I$ with both bounds
$$
 \boxed{\displaystyle
       g_{i,p}(t)\ge c\big(\gamma H_0(t)+J_i(t)
                  +\Lambda_{\rm a}(t)H_i(t)\big)\qquad(i=0,1)}
                                                               \tag{1}
$$
and at least $f_m N$ rows $r$ satisfying
$$
 \boxed{\displaystyle
       g_{i,p}(t,r)\ge c\Lambda_{\rm a}(t)\|Y_{r,i}(t)\|
                                \qquad(i=0,1).}                 \tag{2}
$$
In particular for $\gamma=1$ one may take length
$(4-2\eta+\epsilon)T\log_2^*m$ by first using $\epsilon/2$.

**Theorem 2.** One may impose (2) on at least $f_m N$
rows at **each counted start** in
[Fixed Count §1](paired-intact-fixed-count.md#1-the-trial-and-the-count),
decreasing its positive constant. For every fixed
$0<\eta,\delta<1$, in arbitrarily late cells at least a
$1-\delta$ proportion of its retained pairs have the
following property. For all but an $\eta$ fraction of
the pair's legal primes, at every scale
in the cell and for every prescription of
[Spread §2](paired-intact-spread.md#2-a-stronger-comparison-on-the-intervening-sites),
there are at least $cX/T$ starts in $[2.56X,2.63X]$ at pairwise
distances at least $\lfloor T^2/X\rfloor$ with the stated
row count and
$$
        g_{i,p}(t)\ge c\big(H_0(t)+H_1(t)+\mathcal R_p(t)\big)
                         \qquad(i=0,1).                        \tag{3}
$$
Here $X,T$ in the interval, count and spacing refer to the
first scale of the cell. The trial uses the actual scale and
row length. The constant depends only on $\eta,\delta$.
In §12 we obtain both counts in Centered with the same
row requirement, on the same cells, pairs and primes. All
sets of starts may depend on the prime and, where applicable,
the scale and prescription.

By [affine cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation),
$Y_{r,i}$ modulo one is the totient series
$\sum_{n\ge1}2^{-n}\varphi(n)$ times the nonzero integer
$-2^t(2^G-1)(2^h-1)(2^{2rh}-2^{ih})$. Thus all counted row
gains and both signed gains are positive under irrationality.
The estimates permit equality when the discrepancies vanish.

## 2. Failure and the limiting law

For Theorem 1 argue by failure with proposed constants
$c\to0$, $C\to\infty$. For now we need only $f_m\le B/m$.
Keep a set of failing primes of
size $\gg_{\eta,\epsilon} M/\ln M$ as in
[Joint Rate §4](paired-intact-joint-rate.md#4-proof-of-the-signed-comparison),
with
$$
   P_0\le p\le(1+10^{-11})P_0,\qquad
   p\le\alpha M,\qquad \alpha=\min(2,2-\eta+\epsilon/10).
$$
This is a bounded further partition. Impose also the exclusions
of Joint Rate §3, losing $o(1)$ of the legal primes. In particular,
with
$$
 \begin{aligned}
 z(t)&=e(Z_\infty(t)), & w(t)&=e(Z_L(t)-Z_\infty(t)),\\
 w_p(t)&=w(t+h)/w(t),&
 \mathcal A_p F(t)&=\mathbb E_r F(t+2rh),\\
 T_i(t)&=D_\infty(t+ih)-D_m(t+ih),&
 W_p(t)&=\mathcal A_p w_p(t),\qquad
 M_p(t)=\mathcal A_p e(D_L(t)),
 \end{aligned}
$$
we have uniformly
$$
  |T_i|\ll 1/B,\qquad W_p=\rho+o(1),\qquad
  |\Im W_p|\le1/m,\qquad \rho=\exp(-1/(8\ln 2)).
$$
The omission law of the remote unit $w_p$ is asymptotically
$\rho\delta_1+(1-\rho)\mathrm{Haar}$ by [Poisson](paired-poisson.md).
The omitted cosine mean is $\Re(e(T_i)W_p)$.

### A pair of ordinary times

Write $v(t)=\operatorname{ctr}(D_\infty(t+h)-D_\infty(t))$
and $W(t,r)=(D_L-D_\infty)(t+2rh)$ in real turns.
Fix two times $s<t$ at bounded distance and any sufficiently
small fixed $\delta>0$. If $|v(t)|>8\delta$, then at one
of these times $\gg_\delta N/\sqrt B$ rows have both
individual gains bounded below by a fixed positive multiple
of the corresponding distances. Constants may depend on
the bound for $t-s$.

Indeed program the remote omissions at $s,t$ near
$2^{s-t}\delta,-\delta$, respectively, to relative precision
$.1$ in centered turns. This costs $\gg 1/\sqrt B$ in
probability by [Row Signs §2](paired-intact-row-signs.md#2-opposite-signs-at-two-consecutive-times).

Put $d=t-s$. In detail use
its first hit in slot 1 past $t-d+L$, the second in
$d+1\le j\le\lfloor.10\sqrt B\rfloor$. With the notation
there, prescribe $R_2$ near $2^{-d}\delta$ and $R_1$ near
$-2^{1-d}\delta$ modulo one, both with error
$<.02\cdot 2^{-d}\delta$. The two approximations are $-R_1-R_2$ and
$-2^d R_2$. The reciprocal interval estimates hold for
every fixed interval by exactly the Fourier proof there.
All additive approximation errors are multiplied by at
most a fixed factor. For a centered discrepancy $y$ and omitted turn $u$
the row gain equals
$$
                      2\sin(\pi y)\sin(\pi(y+2u)).                 \tag{4}
$$
Since $T_i=o(1)$, any failure of the stated individual
bound at time $j=s,t$ requires a nonzero discrepancy of
sign opposite to the specified turn, of magnitude below
$4\delta 2^{j-t}$. For matching signs, or larger magnitudes
of the adverse sign, the formula gives the bound directly.
By integrality of the departing slot, discrepancies double
modulo one. The small lift at $s$ thus doubles without
wrapping through $t$. Failures on the same row at both
times require different references with opposite discrepancies
at $t$, giving $|v(t)|<8\delta$. This proves the assertion.

### The initial and translated blocks

We claim that failure of the joint conclusion gives the
weighted (18) of [Many §8](paired-intact-many.md#8-localization-to-one-initial-residue-modulo-the-full-primorial).
This step uses only boundedness of the quantities multiplied by
$c$ in the signed comparison. It will apply also to Theorem 2.
We give the proof since simply taking the better of the two
mean projections cannot account for individual row counts.

Use the construction of Many §§1–4,8 through the conditional
product law. In a narrow bin of $M^{1-o(1)}$ primes of relative
width $O(1/\ln M)$ with left endpoint $P_*$, start at any
interior root translated by $J_*h_0$ where $J_*$ has weights
proportional to $\exp(-\tau |J_*|/D)$, $\tau=.00001$. The
translated block is obtained by adding $\ell h_0$ for uniform
$\ell\in[2NP_*,4NP_*)$. Both blocks have
$\lfloor X^{.2}\rfloor$ indices of step $h_0$. We use the
joint limit over all fixed ordinary shifts $k\in\mathbb Z$,
keeping the same spatial indices and prime. Here $|I|/T\to\infty$,
so the boundary probability tends to zero. The law of the
initial block dominates that of the translated block by
the factor $\sigma_0=e^{-8\tau}$. Ordinary time need not be
stationary. The translated path has nine vertices of indices
$j+ip$ about a uniform block index $j$, $-4\le i\le4$,
and its marginals are invariant under shifting along this
path whenever both configurations fit. Parity flips at each
step.

We add the following data to the law. On each block, for each
prime and parity, take the remote empirical law $\mu$ on an
edge of the pair of units
$$
       (w_{\rm edge},z_{\rm edge})=
     (\overline w_j w_{j+p},\overline z_j z_{j+p})
$$
through every fixed ordinary time $k\in\mathbb Z$. This is
the row law using edge indices $j=j_0+2rp$ for each start
$j_0$, averaged over the starting indices of that block
on the given parity. Record it on both the initial and translated
blocks as a prime coefficient, including it in the construction
of Many §4. Thus $b=\int w_{\rm edge}z_{\rm edge}\,d\mu$
at the current time. Many (4),(6),(8) apply to any continuous
test of these pairs in place of the product of finite units.
Indeed on monomials one still has a product of one bounded
vertex function and its conjugate on the other endpoint.
Use uniform approximation and pass to a countable dense family.
In particular the row law at the sampled starting index equals
the recorded $\mu$ in the limit. Here the initial record
means the two empirical laws on the initial block, given
its own two parity labels, before any translation. In
particular it contains no information from the translated
block beyond these laws. Also on the **translated path**
the edge law conditional on the initial coefficient record and
the corresponding initial parity equals the initial $\mu$.
For this latter assertion use the multiplicity proof of Many
(6),(8), testing against continuous functions of the initial
record. The representative row interval changes by $o(1)$
in normalized length, and replacing the uniform long index
by $\ell+j$ costs $O(X^{.2}/D)$. As in Many (8) the initial parity is obtained by adding
the block translation to the path parity. These statements
also hold at each fixed translate of the path.

The marginal law of $w_{\rm edge}$ is the uniform omission
limit with atom $\rho$ at one. Let $\mathcal A$ be the support
of $z_{\rm edge}$ conditional on that atom under $\mu$. On the
translated path let $S_i$ denote the conditional support of
$z_i$ at path position $i$ given its vertex record in Many §4.
Each $w_i$ has conditional law $\beta\delta_1+(1-\beta)\mathrm{Haar}$,
$\beta=\sqrt\rho$, and the pairs $(z_i,w_i)$ are conditionally
independent given the records and coefficient tuple by Many §4.
Use the independent conditional draws of the complete units
$\zeta_i$ at vertex atoms, with
$$
        E_i=\overline\zeta_i\zeta_{i+1},\qquad
        D_i=\operatorname{dist}(E_i,E_{i+2})\in[0,\pi] .       \tag{5}
$$
Use shorter radians in (5). These draws can be made through all integer
times and satisfy squaring. Indeed $w'=w^2$ almost surely
by the departing-slot estimate below, and
the vertex atom has no other preimage of positive mass.
Condition on the whole time record at each vertex and on $w=1$.
The product argument in Many §4 works for the trajectories by
including their finite translates in the tests.

For the departing-slot estimate, at a fixed
vertex position discard primes from $P$ to $m e^{\sqrt B/4}$
dividing either departing label, at probability $o(1)$ by
reciprocal summation on this block. Above that cutoff apply
the reciprocal-square estimate of [Poisson §2](paired-poisson.md)
with interval length $\asymp X^{.2}$ and step $2h_0$.
After multiplication by $O(m e^{\sqrt B/4})$ the bound is
$O(1/B+m e^{\sqrt B/4}B/X^{.2})=o(1)$.
Hence $w'=w^2$ in the limiting law.

The law of $E_i$
given the initial coefficients and parity is the conditional
atom law just defined. In fact the event $w_{\rm edge}=1$
coincides almost surely with both vertex atoms, of constant
conditional probability $\rho$ by the product law.
In particular $E_i$ belongs to the initial $\mathcal A$.
Write $D'=2\min(D,\pi-D)$ for the evolution of a distance.

### Two facts about a source triple

Call a triple of vertices, with edge units $u_0,u_1$ of the
complete phase, clean when
$$
              \max_i\Re(\overline u_i b)\ge\rho ,                  \tag{6}
$$
where $b$ is the remote coefficient **of this source block**
for the starting parity. On the actual jointly sampled triples
at either block the following hold almost surely.

* If a triple is unclean, then $\mathcal A\subset\{u_0,u_1\}$
  and $u_0\ne u_1$.
* A triple can be unclean at only one ordinary time.

Indeed a strict deficit in the displayed projection forces both
signed gains bounded below, and hence a deficient row count.
Positive atom mass separated from both reference units would
give a positive fraction of rows with both individual gains
bounded below. This follows also by testing an open neighborhood
of the separated atom with a continuous function. If the two
units coincide in the limit, then the two row gains differ
by $o(1)$ uniformly in the row by the cosine Lipschitz bound
and $T_i=o(1)$. Their positive means again give a positive
fraction of common successful rows. For the second assertion,
at a later unclean time the reference separation stays bounded
below. The two opposite omissions above, at a sufficiently
small fixed amplitude, rule out deficient counts at both times.
These implications pass to the limiting law, for instance by
using a coupling with almost sure convergence of the recorded
laws, reference units and the individual empirical row laws.
There are only countably many clock pairs.

Write $B_e=|b_e|$ with parity $e$. A time with $B_e<\rho$ is
called missed on that parity. At most one such time occurs on
each parity of each block since every triple there is unclean
at that time. If there is a miss, at **all other times on that
parity every sampled triple is clean**. At the miss the atom
support has one or two points. The missed times are determined
by data of the block itself.

### Arc radii and the preceding time

In §§2–5 put $g(D)=1-\cos(D/2)$ and $h(D)=\sin^{11/8}(D/2)$,
using the argument to distinguish these functions from the
gain and the step. Here $D$ as angle denotes an edge distance.
We choose a center direction and radius $x_e$ for each
source parity. At each time every triple has at least one
edge in that arc. It suffices to prove this for the sampled
triples. On the translated block the conditional product law
and closedness then give the property for **all** triples in
the three conditional supports, as in Many (9).

1. At a miss use a single point of $\mathcal A$, radius zero.
2. At a clean time on a parity with a miss, ordinarily use
   $b_e/B_e$ with radius $\theta=\arccos(\rho/B_e)<.59$.
   There is one modification immediately before a miss. If
   at the miss the atom set has two points $A,B$ separated
   by more than $2.36$ radians, every source pair there is
   exactly $\{A,B\}$. At the previous time both edges are
   square roots of these two points. The four possible roots
   are pairwise separated by more than $1.18$, so the
   radius-$\theta$ arc contains exactly one of them, say $u$.
   Use $u$ with radius zero at this preceding time.
3. On a parity without a miss, start with the radius-$\theta$
   arc. Take $A$ a point of $\mathcal A$ closest to $b_e/B_e$,
   at angle $\alpha$. Include $A$ in the arc, shifting the
   center if necessary, with radius
   $x_e=\max(\theta,(\theta+\alpha)/2)$. This covers both
   alternatives for a triple. One has $\alpha<.65$, since
   $B_e\le\rho\cos\alpha+1-\rho$.

All choices can be made measurably from the block record,
using the first argument in $[0,2\pi)$ in case of a tie.
Bounds and arc properties are needed only almost surely.


## 3. The pressure on each parity

Use the following three types, separately on each parity of
the **initial block**. The time preceding a miss always has
type P, whether or not the radius-zero improvement applies.
Other times have type N, except the miss S.
$$
\begin{array}{c|ccc}
 \text{type} & w & U & a\\ \hline
 \mathrm N&1&1&.330\\
 \mathrm P&1.4&1&.405\\
 \mathrm S&0&1.2&.260
\end{array}                                                     \tag{7}
$$
Here $w$ is a nonnegative weight unrelated to the omitted unit.
At each parity use a target direction $u=b_e/B_e$ except in
the radius-zero modification of case 2, where the target is
the specified root. At S the target can be arbitrary.

Set $\beta=\sqrt\rho$ and as in Many §5 let
$$
 H_i^*=\int\max_{z\in S_i}\Re(vz)\,dv,\qquad
 \lambda_i=\beta+(1-\beta)H_i^*,\qquad L_i=\lambda_i^2-\rho,
$$
where $S_i$ is the conditional support of the translated vertex
and $dv$ is normalized Haar measure. An edge has its initial
parity weight $w$. Write $\bar w$ for the average of the two
initial parity weights. With the central edge at position zero,
Many (10) and the conditional law of the edge give
$$
 \mathbb E\bar w L_0
    \ \ge\ \mathbb E w\big(\Re(\bar u b_e)-\rho+
                   \rho(1-\Re(\bar u E_0))\big).               \tag{8}
$$
Indeed the vertex terms from both ends combine by path
translation, each vertex incident to the two different weights.

The right hand side pays at least $.612\,x_e^2/1.5$ in mean
for the **initial** parity arc, together with the following
amount $F$ evaluated at $D=D_0$.
$$
\begin{array}{c|l}
 \text{parity and time}&F\\ \hline
 \text{no miss anywhere}&.549\,g(D)\\
 \text{a miss occurs, type N}&.834\,g(D)\\
 \text{type S}&0\\
 \text{type P}&
 1.4\cdot.834\,\max\{g(D),\tfrac12 g(D')\mathbf1_{D'>2.36}\}.
\end{array}                                                     \tag{9}
$$
To see this, pair the losses at the two same-parity edges
$0,2$ by translation. Their average is at least $g(D)$.
In the special case of the exact root $\Re(\bar u b_e)\ge\rho$
and the radius is zero. If $D'>2.36$, those squared edges
are $A,B$ in some order. At least one unsquared angle from
$u$ is $\ge D'/2$, giving the additional lower bound in (9).
If a miss occurs and the ordinary radius is used, then
$B_e-\rho=\rho(\sec\theta-1)\ge\rho\theta^2/2$.

On a parity with no miss spend $.34$ of the angular loss on
the arc. Its cost together with the modulus surplus is at least
$$
 \rho\big(\theta^2/2+.34\cdot.48\,\alpha^2\big)
                  \ \ge\ (.612/1.5)x_e^2,
$$
by the definition of $x_e$, Cauchy and $\alpha\le .65$.
Here both atom angles are at least $\alpha$. The remaining
$.66\rho>.549$ suffices for (9).

Translate the squared arc costs to the remote block by the
bounded density ratio of Many §8. They depend only on the
respective block record, not on the target of an incoming
edge. The radius choice includes information at all integer
times, which is allowed since the density ratio holds on
the entire limiting record by approximation with continuous
functions of finitely many coordinates. Thus, writing $x,y$
for the two **translated** radii in either order, (8) gives
$$
       \mathbb E\bar w L_0\ge
          \mathbb E\{.61(x^2+y^2)/3+F\}.                       \tag{10}
$$

## 4. Charging variation with one miss

On an entire orbit $D'=f(D)=2\min(D,\pi-D)$ with types (7),
the cost $F$ of (9) pays $a h(D)$. Here and below summation
on a finite interval allows the two end terms described next.
Set
$$
 P(D)=.230h(D)-.060h(D)^2,\qquad
 Z(D)=.834g(D)-.33h(D)-P(D)+P(f(D)).
$$
At an ordinary N clock the slack
$F-a h(D)-P(D)+P(f(D))$ dominates
$$
         .549g(D)-.33h(D)-P(D)+P(f(D))\ge0,                    \tag{11}
$$
strictly for $D>0$. With a miss on this parity the ordinary
slack is $Z(D)$. Group P,S together with the three preceding
and three following N clocks. Their **sum** of slacks is
nonnegative, strictly positive if $D>0$ at P.
Thus any finite interval incurs the telescoping end terms
of $P$, and an additional bounded error only if it cuts the
group around a miss. A type S occurs at most once on the
entire orbit.

Here are details of the numerical certificate. Divide
(11) at $D>0$ by $h(D)$ and write $c=\cos(D/2)$,
$s=\sqrt{1-c^2}$. The first loop checks
$$
 .549s^{5/8}/(1+c)-.560+.230(2c)^{11/8}
                   +.060s^{11/8}(1-(2c)^{11/4})>0
$$
by outward bounds on intervals of length $.0001$ in $c$.
Arguments are scaled by $K=10^{10}$, with another factor
$1000$ on coefficients. The function `h` in this code takes
the power $11/8$ of the scaled input, rounded down.

Let $a_0$ be the P angle and $b_0=f(a_0)$ the S angle.
If $0<a_0\le.1$, then $h(4a_0)/h(a_0)>6.6$,
$P(4a_0)\ge.218h(4a_0)$ and $h(2a_0)/h(a_0)<2.6$.
Thus $P(4a_0)>.405h(a_0)+.260h(2a_0)+P(a_0)$.
At $a_0=0$ the weak inequality holds. For larger arguments
use the lower grid endpoint $a\pi/n$, $n=32768$.
The $j$th preceding clock has angle at least $a_0/2^j$,
so use suffix minima of $Z$. For the following three use
$f^j(a_0)$, $j=2,3,4$. Only take the threshold term in
(9) if $b_0>2.36$ throughout the grid interval.

The check has margin $.007$. Lipschitz constants for
$g,h,P,Z$ are $.5,.6875,.159,1.13$ respectively. The
combined P,S expression with threshold choice fixed has
constant below 4. Thus grid rounding costs at most
$(4+1.13(3+4+8+16))\pi/n<.004$. Sine and cosine use
Taylor sums through powers $17,16$ at the half angle, with
remainder below $10^{-10}$, argument error below $2/K$,
and accumulated division errors below $30/K$ in each sum.
The power and subsequent integer roundings give total
numerical error below $.0001$ for the full group.

[Integer certificate for §4](experiments/paired_intact_row_set.py#L7)


## 5. The spatial inequality

Write $d=d_i$ for the diameter of $S_i$ in shorter radians,
and $d'$ for its next diameter. Define on each initial parity
$$
       u_k=\sum_{j\ge1}2^{-j}w_{k-j},\qquad
       u_{k+1}=(u_k+w_k)/2 .
$$
Thus $0<u_k\le U$ of (7) since there is at most one P,S pair.
Use bars to average these two parities. We prove
$$
 \mathbb E\{\bar w L_0+.0505(\bar u_k d_0-
                           \bar u_{k+1}d'_0)\}
       \ \le\ \mathbb E\{.61(x^2+y^2)/3+a h(D_0)\},            \tag{12}
$$
where $a$ is the incoming coefficient on the parity of
edge zero. The proof has strict slack bounded below on
$d_0\ge c>0$ unless $\bar w=0$.

For $d\le\pi/2$, the expression inside the left expectation
is at most $-.0001\bar w d$. Indeed $d'=2d$ and
$L_i\le.0504d$ by the first polynomial in
Many (15), whose ratio to $d$ is at most $.0504$.
For $d>\pi/2$, call $i$ a center. Centers are separated
by at least three positions, by the large-endpoint
argument of Many §5, since both radii are $\le.65$.
Assign to a center its own arc budget and those of its
two neighbors, giving $.61(x^2+y^2)$, and the two charges
$a_1 h(D_{i-2})+a_2 h(D_{i-1})$ on the indicated edges,
one in each initial parity. These groups are disjoint
within each type of cost. Translation of the path therefore
gives (12) if the pointwise charges suffice at every center.

### Local geometry

Let $x$ be the radius for the starting parity of the center,
$y$ the other radius. Put
$\delta=\operatorname{dist}(E_{i-1},E_i)$.
By Many §5, $S_i$ is covered by two arcs of radius $y$
with centers $C_1,C_2$ whose product has angle $\delta$
from $\zeta_i^2$. The other two edges $E_{i-2},E_{i+1}$ are
within $2x$ of each other. Choosing the diameter endpoint
in the other arc from $\zeta_i$ as in Many (12), at distance
$r$ from $\zeta_i$, yields
$$
 \begin{gathered}
   d-2y\le r\le d,\qquad
   d'\ge f_0=2\max(\pi-d,\min(r,\pi-r)),\\
   \delta\ge r-2y,\qquad 2x+D_{i-2}+D_{i-1}\ge\delta .
 \end{gathered}                                                \tag{13}
$$
The usual bounds on $L_i$ are
$$
  H(y)=.1035+.1065y-.044y^2,\qquad
  .0504d\quad\text{if }d+y<\pi .
$$
Indeed the two current covering arcs have radius $y$,
so one may use that radius throughout the three-gap
and perimeter arguments of Many §5.

For the first bound, put $b_*=2(1-\beta)/\pi$ and use
$\cos y\le1-.47y^2$ on $[0,.65]$. Expanding
$(\beta+b_*+b_*(y-.47y^2))^2-\rho$ gives the stated
bound since $(y-.47y^2)^2\le y^2$.

### Certificate for (12)

Write $V=\bar w$ and $U_*=\bar U$. As $d'\le2d$, an upper
bound for the cost is
$$
       V L_i+.0505(U_*d-(U_*+V)d'/2).                         \tag{14}
$$
Use angles scaled by $K=10^6$, with $p/K<\pi<q/K$.
For each of the six unordered pairs of incoming types,
the two convolutions lower bound
$$
     .61 x^2+a_1 h(D_{i-2})+a_2 h(D_{i-1})
$$
at the index $j=\lfloor K(r-2y)_+/500\rfloor$ or any
lower index. Indeed round both distances down to grid indices,
losing at most two grid lengths in $2x$ by (13). If the two
indices sum above $j$, they can be shortened to sum $j$ since
$h$ is increasing. The sine table uses the degree-seven
Taylor lower bound at the half angle. All arrays use integers
scaled by $K$.

Subdivide the remaining variables $y,r$, bound $d$ from
above by $\min(\pi,r+2y)$, and use the first inequality
for $d'$ in (13). The tested upper bound for (14) minus
the available charge, including $.61 y^2$, is multiplied
by $40K^2$. The six counts of boxes are
307, 676, 1445, 117, 255 and 56.

[Integer certificate for §5](experiments/paired_intact_row_set.py#L56)

### Equality in the limiting law

Sum (10),(12) on $-n\le k\le n$.
Let $R_k\ge0$ be the expected spatial slack from §5.
After the time charging of §4 we obtain, up to a bounded
error tending to zero,
$$
       \sum_{|k|\le n} R_k + \mathbb E\sum Z_k^*
       \ \le\ \mathcal P_{n+1}-\mathcal P_{-n},\qquad
       \mathcal P_k=\mathbb E(.0505\bar u_k d_0+P(D_0)) .
$$
Here the sum of $Z_k^*$ consists of nonnegative ordinary
time slacks outside the groups and the nonnegative sums of
slacks on entire groups lying inside the interval. Only
groups meeting an end without fitting have been omitted,
and their probability tends to zero as each parity has
at most one such group on the entire time axis.
The bounded potential therefore implies that the expected
ordinary slacks and spatial slacks tend to zero at both ends.
As the probability of being inside a group also tends to
zero, the strict bounds in §§4–5 give $D_0,d_0\to0$ in
probability at both ends. Thus $\mathcal P_k\to0$ there.
Summing once again forces every spatial slack to vanish.

Consequently $d_0=0$ whenever $\bar w>0$. At a time with
$\bar w=0$ both parities have missed, so both had positive weight of type P one clock earlier. Squaring gives
$d_0=0$ there as well. With the supports now singletons,
$L_0=0$ throughout. By (8), at every positive-weight
time the angular loss vanishes and the initial target
equals $E_0$ almost surely. The initial target also pins
the full translated edge, because the complete vertex is
deterministic given the conditional record. At a miss,
squaring that preceding edge therefore still makes the
complete translated edge deterministic given the initial
coefficient record and parity. By the conditional law
of §2 and its omission marginal, $|b_e|=\rho$ at that
time. This contradicts the definition of a miss.
Thus all weights are positive and the complete edge
equals the initial unit target at every time.

Thus the target is $b_e/|b_e|$, with $|b_e|=\rho$, almost
surely. The normalization is continuous there. Passing back
to the finite targets gives the weighted (18) of Many.

### From the model to the pointwise disjunction

Apply the difference argument of Many §§7–8 and
[Model §1](paired-intact-model.md#1-local-shift-invariance-and-a-genuine-periodic-model)
through its (8). These use only that weighted approximation,
the prime multiplier estimate and the identities of the
complete units. In particular for $Q=2^{h_0}$ there is a
common integer $k_0$ and, writing
$$
 \begin{aligned}
 Z^*(t)&=e(2^t k_0/((Q-1)(Q^2-1))),&
 \Xi(t)&=e(2^tk_0/(Q+1)),\\
 F_p(t)&=Z^*(t+h)/Z^*(t),& U(t)&=z(t)/Z^*(t),\\
 x_p(t)&=U(t+h)/U(t),& l_p(t)&=|1-x_p(t)|,
 \end{aligned}                                                 \tag{15}
$$
we have for each fixed $A>0$, uniformly at interior roots,
$$
  \sup_{|d|\le 20M}
    \mathbb E_{|j|\le AD}|U(t+(j+d)h_0)-U(t+jh_0)|^2=o(1).
$$
Here and below a fixed strict interior suffices, allowing
slightly larger fixed interiors for all intermediate uses.
Exactly,
$$
 \begin{gathered}
 \Xi(t+h_0)=\overline{\Xi(t)},\quad F_p(t+2h_0)=F_p(t),\quad
 F_p(t+h)=\Xi(t)F_p(t),\quad x_p(t+1)=x_p(t)^2,\\
 e(Y_{r,i}(t))=x_p(t+2rh)Q_i(t),\qquad
 Q_i(t)=\overline{\Xi(t)}^{\,i}\overline{x_p(t+ih)}.
 \end{gathered}
$$

For each $p$ the list average $\mathcal A_p l_p^2$ has
spatial mean $o(1)$ on the indicated segment by (15) on
an enlargement. It slides by $O(1/N)$ under a shift by
$2p$ indices. Hence it is uniformly $o(1)$ on all but
$o(p)$ classes modulo $p$, since a fixed excursion on one
parity costs $\gg N$ indices on a larger segment.
Wherever this list average is $o(1)$, $M_p=\rho F_p+o(1)$
by Cauchy and the omission law. Moreover **one of the
two reference units $e(D_\infty(t+ih))$ is within $o(1)$
of $F_p(t)$**. Otherwise both signed gains have fixed positive
lower bounds, and on a fixed positive fraction of rows the
omission is arbitrarily close to zero modulo one and the
complete remote unit arbitrarily close to $F_p(t)$. Both row
gains there also have fixed positive lower bounds, impossible.

This gives exactly the disjunction used for Model (10) on the
good classes. The propagation there and the two auxiliary steps
in Model §3 give its (11) on every class of each prime. Thus
$\mathcal A_p l_p^2=o(1)$ everywhere on the interior, by using
the $N$ remote indices in that class. The same disjunction now
holds everywhere. As at the end of Model §3,
$$
 \min(l_p(t),l_p(t+h))=o(1),\qquad
 x_p(t)=1+o(1)\quad\text{if }|1-\Xi(t)|\text{ is bounded below}.
                                                               \tag{16}
$$


## 6. An angular inequality with two missed times

We now work on finite windows of ordinary starts. Each
window will have at most two times at which the row count
may fail. Weights immediately before a missed time or a
pair of misses protect the signed sum under doubling.

Let $K$ be a fixed positive integer. For any set $P'$ of at
most two indices in $\{0,\ldots,K+1\}$, assign weights
$a_s(P')$ for $s=0,\ldots,K-1$ by
$$
 a_s=\begin{cases}
 0 &s\in P',\\
 5.4 &s+1,s+2\in P',\\
 2.4 &s+1\in P',\ s+2\notin P',\\
 1 &\text{otherwise}.
 \end{cases}
$$
The cases are in order. Write $e(z)=\exp(2\pi\mathrm i z)$,
and set
$$
  x_s=2^s x,\quad l_s=|1-e(x_s)|,\quad d_s=l_s^2/2,\quad
  R_s(x,w)=\Re[e(2^s w)(1-e(x_s))].
$$
Define
$$
 \begin{aligned}
  F_x(w)&=\min_{P'}\sum_{s<K} a_s(P')R_s(x,w),&
  D_x&=F_x(0),\\
  B_x(w)&=D_x-\min(F_x(w),F_x(-w)),&
  H_x(w)&=\max\{B_x(w),\tfrac12\max_{v}B_x(v)\}.
 \end{aligned}
$$
Here and for all windows indices start at zero. The function
$H_x$ is nonnegative, even in each argument, continuous, and
bounded by $C_K l_0$. Any two of its values sum to at least
its maximum. Put $\mu=1/(8\ln 2)<.1804$.

We claim
$$
 D_x-\mu\int_0^1 H_x(w)\,dw
       \ge .0005\sum_{s<K}l_s -100(l_0+l_K).                \tag{17}
$$

### Complete pulses

First consider a full finite dyadic pulse, extended infinitely
backward by the smaller inverse, and by zeros at the end.
At times $-j$, $j=1,2,\ldots$, let its angle be $n/2^j$,
with $n$ odd, and use zero angles from time 0 onward.
Allow the two missing times anywhere on this whole orbit.
Compute the angular averages by truncation in the past and
doubling a uniform angle through the retained interval.
The omitted terms are uniformly summable. Estimates involving
both an integral and a maximum are unchanged in the limit,
since multiplying the initial angle by any power of two
preserves Haar measure and maps onto the full circle.
We prove (17) for this orbit with no end term. Use
$D=\sum d_s$, $Y=\sum l_s$ and $D_x$ as above.

First $Y\le1.65D$. Indeed let $l'=2l\sqrt{1-l^2/4}$ and
$P(l)=l-l^2/4$. We have
$$
           l-1.65l^2/2\le P(l')-P(l).
$$
On putting $z=l/2$ this reduces to
$z/(1+\sqrt{1-z^2})\le z^2+.075$. Up to $z=1/2$ the left
side is at most $.536z$. Above $1/2$ the convex function
$1/(1+\sqrt{1-z^2})$ is at most $z+.036$ by its endpoints.
Summation proves the assertion.

The reduction in $D$ from one isolated miss is
$d_s-1.4d_{s-1}\le2.6^2/8=.845$ by $d_s=4u-2u^2$ for
$u=d_{s-1}$. Two nonconsecutive misses cost at most $1.69$.
Two consecutive misses cost
$$
         d_s+d_{s+1}-4.4d_{s-1}
               =5v-2v^2-4.4u<1.75,\qquad v=4u-2u^2 .
$$
For $0\le u\le .4$, the quadratic in $v$ is bounded by its
tangent at $v=.875$. Substitution gives
$1.53125+1.6u-3u^2\le1.74459$. For $u\ge .4$ use
$5v-2v^2\le25/8$. Hence $D_x\ge D-1.75$.
Also $H_x\le D_x+Y+8.8$ by $|R_s|\le l_s$ and the two
weight increases. Thus
$$
     D_x-\mu\int H_x
        \ge (1-\mu)\big(D-1.75-.221(Y+8.8)\big).             \tag{18}
$$
This proves the claim with room for $D\ge5.9$.
The exceptional nonsingle pulse $|n|=3$ has $D>5.54$ and
$Y<7.6$, so also satisfies the claim by (18). For example
sum the first eight terms for $D$, and for $Y$ add the tail
bound $6\pi/256$ to those terms of $Y$.

For all other $|n|>1$ we have $D\ge5.9$. To see this,
the first two distances from zero are $.5,.25$. If the first
larger inverse occurs at $j\ge4$, that distance and the next
two have lower bounds $7/16,7/32,7/64$ in addition to the first
three distances $.5,.25,.125$. Their six energies sum to
more than 5.9. If the first larger inverse occurs at $j=3$,
the first three energies already sum to $4+1/\sqrt2$.
Any later larger inverse contributes at least 1 with the
following term at least $1-1/\sqrt2$. Without one, $|n|=3$.

### The single pulse

It remains to handle $|n|=1$. Truncate the orbit to the last
10 possibly nonzero terms. Keep two extra zero terms at the
end for possible weight increases. For this truncation
$$
                D_x>1.683,\qquad \int H_x<9.19 .             \tag{19}
$$
Here is a finite certificate, with only integer arithmetic.
If $d$ is an array of the real parts in time order, the score
is their sum minus the largest reduction by either two
nonadjacent misses or one adjacent pair. Indices before the
first term have value zero. In the loop, the variable
`mx` contains the best single reduction through index $i-2$.
The extra zero entries allow all one-miss and empty patterns.
The array is scaled by $5Q$.

[Integer certificate for §6](experiments/paired_intact_row_set.py#L107)

For the cosine table, $|62831853072/Q-2\pi|<3\cdot10^{-11}$.
The argument rounding, the 11 integer floors divided by $Q$,
and Taylor's bound on the first quadrant together cost
less than $3\cdot10^{-9}$ per cosine. Thus the score error
is less than $10^{-6}$ uniformly, since the largest weight
is $5.4$. The checks above give $D_x>1.683$ and grid bounds
$\max B_x<14.019$ and
$\operatorname{mean}\max(7.01,B_x)<9.132$.
Rounding to the nearest grid point adds at most
$2\pi\cdot5.4\cdot 2(2^{10}-1)/(2N)<.034$ to the error
in $B_x$. The continuous half-maximum is then below $7.027$.
These estimates give (19).

Restoring the earlier terms changes $F_x$ by at most
$5.4\cdot 2\pi/1024<.0332$, and cannot decrease $D_x$,
since the added terms at zero angle are nonnegative.
Consequently $\int H_x<9.257$ for the complete pulse and
$D_x-\mu\int H_x>1.683-.1804\cdot9.257>.012$.
Since $Y\le2\pi$, this proves the desired inequality.

### The finite window

Round $x$ to the nearest multiple of $2^{-K}$. The sum of the
chord errors through $K-1$ is at most
$2\pi\|2^K x\|\le(\pi/2)l_K$. Prepend the successively smaller preimages of the
rounded value. Their total chord mass is at most
$(\pi/2)(l_0+(\pi/2)2^{-K}l_K)$. This gives either the zero
orbit or a translate of a pulse above, after factoring out
powers of two. To compare to the full-orbit scores one can
allow all miss sets on the finite sequence padded by zero
entries on both sides. Further misses outside the range $0,\ldots,K+1$
have no effect on the padded sequence. The sum $E$ of the two
chord errors above bounds the change in $Y$. It bounds the
change in every $F_x$ and $D_x$ by $5.4E$, and in every $H_x$
by $10.8E$ by the Lipschitz property of maxima. Compare using
the same uniform trajectory of omitted angles as before.
These errors are covered by the end term in (17).

## 7. Integrating the omission on the actual vertices

Use (15)–(16) and put $R_p=\Re(w_p(1-x_p))$. Write $y=t_*+jh_0$ and
$$
     e(x)=x_p(y),\qquad e(w)=w_p(y)=w(y+h)\overline{w(y)} .
$$
Here $w$ without an argument on the left denotes the turn.
For a miss set allowed in §6,
$$
      \sum_{s<K}a_s R_p(y+s)
       \ge D_x-H_x(w)-O_K\left(
           \sum_{s<K}|w_p(y+s)-w_p(y)^{2^s}|\right).         \tag{20}
$$
Use the two separate endpoints and the
[local endpoint estimate](paired-intact-simultaneous.md#4-a-local-bound-against-arbitrary-neighbors)
on $M$-site blocks. We give the details of the modification
because applying that estimate directly with weights depending
on the missed clocks need not be valid.

Let $H^*(j,x)$ be the sum of $H_x(\vartheta)$ on all active
prime hits at vertex $j$, with labels, cutoff and angles
exactly as in that estimate. A hit here uses primes
$P<q\le X2^{-L-a}$ at the $a$th omitted slot of either column.
Then
$$
    H_x(w)\ \text{in (20) may be replaced by}\
                H^*(j,x)+H^*(j+p,x)                          \tag{21}
$$
with an extra nonnegative error bounded on each edge by $C_K$
and of mean $o(1)$ on every $M$-site block, uniformly over $p$.
Indeed use the linearized sum of the active angles at the
two endpoints. Its mean circular error is $o(1)$ by the
tail, product and freezing estimates in the linked proof.
If at least two hits occur their costs cover the maximum of
$H_x$ by definition. One hit suffices with equality for the
frozen angle by evenness. In the case of no hits use $F_x(0)=D_x$
directly in (20), since $H_x(0)$ need not vanish. For the
error term involving the later clocks in (20), at each of
the fixed $K$ advances the departing omitted slot costs
$o(1)$ on such a block. To see this, the probability of any
prime in $(P,m e^{\sqrt B}]$ dividing the slot is
$O(B^{-1/2}+m^{1+o(1)}/M)$ by prime summation and invertibility
of $h_0$ at these primes. Above the cutoff the mean absolute
cost is $O(X2^{-L}(m^{-1}e^{-\sqrt B}+B/M))=o(1)$.
Telescoping the squarings proves the assertion for fixed $K$.
The implicit endpoint errors can also always be capped by
$C_K l_p(y)$ since the score has this bound.

On summing (21) over edges first translate the second endpoint
to its vertex $j$. The two costs at $j$ now have angles coming
from $x_p(y)$ and $x_p(y-h)$. Their product is
$U(y+h)\overline{U(y-h)}$. At least one of them is uniformly
$o(1)$ from one. Since $H_x$ is continuous with $H_0=0$,
the sum of the costs at that vertex can therefore be replaced
by the cost at this product, with $o(1)$ error per hit.
The number of hits at a vertex is bounded in mean, uniformly
on these blocks, by elementary counting. We use the following
version of (6) in the linked endpoint estimate. If
$e(x')=U(y+h)\overline{U(y-h)}$, then
$$
   \mathbb E_{j,p} H^*(j,x')
    = \frac1{16\ln2}\mathbb E_{j,p}\int_0^1 H_{x'}(v)\,dv+o(1).
                                                               \tag{22}
$$
Indeed uniformly approximate $H_x(v)$ by a fixed finite
trigonometric polynomial in both circle variables. For every
term the factor in $x'$ is a product of two neighbor functions.
For the hit sum with the factor in $v$ use (7) there and the final
Cauchy estimate in that same proof, unchanged because every
summand on a hit has bounded weight. Its constant coefficient
is the uniform integral times $1/(16\ln2)+o(1)$ by the prime
cancellation there, including the zero mode by prime summation.
The mean hit bound justifies removing the approximation.
Reverse the replacement on the right of (22) and translate
back. Both endpoints together now cost just
$\mu\int H_x$ in the edge sums, up to the block errors.

For clarity, these replacements are needed only on active
blocks. At each spatial vertex use both incident chords and
all retained primes to declare a block active, at a sufficiently
small fixed threshold $\theta$ as in [Local Gain §3](paired-intact-local-gain.md#3-a-local-improvement-step). For a vertex
on an inactive block one can avoid paying any hit count by
using the bounded direct cost $C_K l_p$ on small edges.
One implementation is to omit both endpoint charges on an edge
whose initial chord is $\le\theta$, paying this direct error.
Every remaining endpoint is in an active block. On active
blocks extend the charges to **all** incident edges by
nonnegativity before applying (22). The resulting integrated
nonnegative charges after (22) can again be extended to every
edge. The additive block errors are $o_{K,\theta}(1)$ times
the mass of active blocks. This procedure uses no independence
of the miss choices and the omitted turns.


## 8. Choosing the reference tails at all times of a window

Take $K=10^7$, $\beta_0=.05$ and $\kappa=m^{-\beta_0}$.
Fix a center $t_0$. In the range $|t-t_0|\le 40T$ prescribe
a sign $\zeta(t)$ depending only on $t\bmod 2h_0$.
There is an indicator $S_p(t)$ supported on starts such that,
for $0\le s<K$ and $T_{i,s}=T_i(t+s)$,
$$
 \begin{gathered}
 \max_i|T_{i,s}|\le B^2/m,\qquad
 \zeta(t) T_{1,s}\gg_K\Lambda_{\rm a}(t+s),\qquad
 |T_{0,s}|=o(\Lambda_{\rm a}(t+s)).                            \tag{23}
 \end{gathered}
$$
Uniformly on every interval of at least $N/m^7$ consecutive
rows inside $[N,2N)$ with $t=y-2rh$ in the range, the mean
of $S_p(y-2rh)$ is $(1+o(1))\kappa$.

### A vector of contributions at one prime

Use absolute labels $t+vG+m+j$, $1\le j\le J$, $v=0,1$.
Freeze only the linear factors in $a_{v,j}$ at $t_0$,
retaining the Euler factors at the individual labels.
For $P<q\le m B^3$ remove the primes dividing any
$e'p h_0+vG+d$, $1\le |e'|\le2$, $|v|\le1$, $|d|\le J$.
By [Joint Rate §3](paired-intact-joint-rate.md#3-a-signed-reference-tail-on-a-prescribed-fraction-of-rows)
the reciprocal loss is $O(m^{-.9})$ on the retained family.
There are at most two labels in each class $C$ modulo $q$ of
$vG+j$. Put
$$
          V_{q,C}(s)=\frac m q\sum_{(v,j)\in C,\ j>s}
                                     (-1)^v2^s a_{v,j},
                             \qquad 0\le s<K.
$$
Classes are viewed as sets of labels. At each clock the
maximum in absolute value over classes is the weight $A_q(t+s)$
of §1 up to the freezing error and the tail
$O_K(2^{-J})$. Truncating to the same absolute end in all clocks
and freezing therefore change $m\Lambda_{\rm a}(t+s)/B$
by a negligible relative error by the Lipschitz bound of
Joint Rate §2. Use $\mathcal L_s$ for this frozen,
truncated value, computed before removing primes.

Divide the primes into multiplicative bins of ratio $1+1/B$.
A group $g$ specifies one bin and one nonempty exact set $C$
which occurs as a class. It consists of all surviving primes
with that class in that bin, so groups may overlap.
Write $V_g$ for the vector using the right end of its bin
in place of $q$, and
$$
          \mu_g=\sum_{q\in g}1/q,\qquad d_g=\ln(B/\mu_g).
$$
Keep the groups with $d_g\le B^{1/4}$. Then
$$
          \mathcal L_s\asymp\max_g |V_g(s)|/d_g.              \tag{24}
$$
The lower bound follows from the whole group's mass.
For the upper bound a maximizing threshold in the definition
of $\mathcal L_s$ has mass at least $\exp(-B^{o(1)})$ by
Joint Rate (7). Losing $O(m^{-.9})$ is negligible.
Group according to a maximizing class and bin. There are
$O(J^2 B^2)$ choices. The largest part therefore gives a group
with denominator increased by $O(b)$ at most, which is kept
since the original denominator is $B^{o(1)}$. All denominators
are at least $b-O(1)$.

### The dual inequality

For arbitrary nonnegative $\eta_0,\ldots,\eta_{K-1}$ put
$$
        A=\max_g|\langle\eta,V_g\rangle|/d_g,\qquad
        c_{v,j}=a_{v,j}\sum_{0\le s<\min(j,K)}2^s\eta_s .
$$
We claim $A\gg_K\sum_s\eta_s\mathcal L_s$.
First
$$
                         \max_{v,j\le K}c_{v,j}\ll_K b A .   \tag{25}
$$
In fact repeat the shift argument of Joint Rate §2 with the
two arrays $c_{v,j}$. The argument needs only nonnegativity and zero extension beyond the array.
After excluding primes dividing $G-d$ for at most one
exceptional shift $d$ there is reciprocal mass $\gg1/B$
in $[20m,40m]$ with a signed class sum of magnitude at least
$\max_{v,j\le K}c_{v,j}/(3K)$. Remove the same negligible
cross-endpoint loss and pigeonhole among the polynomially many
groups to obtain (25).

For any kept group, bound $\eta_s |V_g(s)|$. If both labels of
a class (or its only label) have $j>K$, the full dot product
in absolute value dominates this quantity, since the multiplier
in the sum defining $c_{v,j}$ is then common. If every label
is early, use (25) directly, since $m/q\le10$. With one early
and one late label, the late weighted contribution is bounded
by the full dot product in absolute value plus the magnitude of
the early contribution. Thus in every case
$\eta_s |V_g(s)|\ll_K A d_g$ because $d_g\gg b$.
Now (24) and summation over $s$ give the claim.

By separation the convex hull of $\{\pm V_g/d_g\}$ contains
a vector $v$ with $v_s\ge c_K\mathcal L_s$ for every $s$,
for some $c_K>0$. Indeed if this compact convex hull misses
$c_K(\mathcal L_s)_s+[0,\infty)^K$, a separating functional
must be nonnegative and contradicts the dual inequality
for small $c_K$. Keep at most $K+1$ vectors in the combination
by Carathéodory's theorem. Negate the vector if required by the
prescribed sign $\zeta(t)$. All choices may be made deterministically
on the frozen data, hence are fixed on each reverse list.

### Simultaneous arithmetic realization

In the two coordinates $(T_0,T_1)$, prescribing a hit on $C$
at endpoint $e=0,1,2$ gives linear contributions proportional to
$$
                 (V_g,0),\quad(-V_g,V_g),\quad(0,-V_g)
$$
respectively, with common factor $1/m$ and the bin error.
Thus a positive copy of $V_g$ in the second coordinate alone
uses **two** groups of hits at endpoints 0 and 1. A negative
copy uses endpoint 2. This freedom prevents cancellation in
the prescribed sign of $T_{1,s}-T_{0,s}$.

For each vector in the combination with coefficient $\theta_g$
use $k_g=\lfloor \beta_0 B\theta_g/(8d_g)\rfloor$ hits in
each required endpoint pool. Drop zero quotas. Index all
resulting pools by $i$, writing $k_i,d_i,\mu_i$ for their
parameters, including both copies for a positive vector.
Then
$$
          Z=\sum_i k_i d_i\in[\beta_0 B/9,\beta_0 B/4]
$$
eventually, since the total rounding cost is $O_K(B^{1/4})$.
Trim to disjoint pools of reciprocal masses
$$
          \nu_i=(k_i!)^{1/k_i}\exp(-\beta_0 B d_i/Z)+O(1/m).
$$
Indeed these targets before rounding lie between
$\exp(-9 B^{1/4})$ and $B\exp(-4d_i)=o(\mu_i)$.
Trimming in increasing order of $\mu_i$ therefore works even
with overlap, since the number of pools is fixed. For each
pool impose its count at a representative absolute label of
the chosen class at the designated endpoint. Its slope is
invertible on the reverse list.

The binomial moment calculation now gives common density
$(1+o(1))m^{-\beta_0}$ by multiplying $\nu_i^{k_i}/k_i!$.
All repetition and rounding errors remain negligible since
$\min_i\nu_i\ge\exp(-O(B^{1/4}))$ and $\sum k_i=O(B)$.
The linear terms from a prescribed set of primes in $T_{1,s}$
sum to
$$
        \frac{\beta_0 B}{8m}\left(v_s+o(\mathcal L_s)\right).
$$
Indeed bin errors cost a relative $O(1/B)$ on each term,
and $|V_g(s)|\ll d_g\mathcal L_s$ by (24). All integer
roundings together cost $O_K(B^{1/4}\mathcal L_s/m)$.
The first coordinate is $o(\Lambda_{\rm a}(t+s))$ by the
same estimates. To see that the errors from the other primes
and from linearization are harmless, condition on a specified
set of hits meeting all quotas. There are $O_K(B)$ hits.
Replacing their Euler losses by reciprocal sums and undoing the
freezing costs
$O_K(B^2/m^2+B(T+m)/(mX)+2^{-J}+2^{-m})$ at each clock.
The later labels are included in this geometric error.
All unprescribed primes together cost in conditional absolute
mean
$$
        O_K\big(1/(mB)+1/p+m^7 e^{O_K(B^2)} B/N\big)
                           =o(1/m),
$$
by the conditional progression bound of Joint Rate (10).
This includes the possibility of extra hits from any pool.
The binomial moment calculation here is the product of those
in Joint Rate §3. At each pool use order $k_i$ and then
$k_i+1$ to bound the excess multiplicity, costing relatively
$O(\sum_i\nu_i)=o(1)$. The absolute CRT errors
$m^7 e^{O_K(B^2)}/N$ are negligible. The selected linear
terms have magnitude $O_K(B/m)$. By Markov's inequality and
$m^{-1}=o(\Lambda_{\rm a})$, imposing (23) on these counts
loses relative $o(1)$ only. This proves the assertion on
the indicators.


## 9. Common rows at one of three ordinary times

Reserve $c$ for the last of three ordinary times $s<t<c$
with $c-s\le K$. Put $Y=X2^{-L}$ and
$$
   e_0=B^{3000}/m,\qquad
   \delta_*=c_K\frac{B\exp(-\sqrt{2(\ln2)b})}
                      {m b\lceil\sqrt{2b/\ln2}\rceil}.
$$
By Joint Rate (7) and (23), choose the fixed $c_K>0$
small enough that on (23) we have
$\delta_*\le |T_0(j)-T_1(j)|/20$ at every time of the
window. Note that $1/m=o(\delta_*)$ and
$f_m=\delta_*/b=o(\delta_*)$, taking $c_*=c_K$.
Call a time **deficient** if fewer than $f_m N$ rows
satisfy (2) for a proposed coefficient tending to zero.

### Reduction to independent labels

Use all four remote labels over the physical slots from
the earlier time $s$ plus $L+1$ through
$c+L+J'$, with $J'=\lceil20B\rceil$, and primes through
$m^6$. There are $O(B)$ slots. Products through $P$ are
fixed. Freeze each linear prefactor at the same value for
both step endpoints, dropping $2rh$ and $uh$. The deterministic
step prime $p$ can be ignored, including when it hits.
These approximations and the geometric tail cost
$O(m^{-2+o(1)})$ in each needed omission, uniformly, since
$Y/p=m^{-2+o(1)}$, $YNh/X=X^{-.2+.1/\ln 2+o(1)}$, and the
cutoff error is $O(Ym/m^6)$. Even multiplication by
$2^K=m^{o(1)}$ leaves this error $o(1/m)$.
Use [Poisson §2](paired-poisson.md#2-reduction-to-individual-large-primes)
with its exact product for $V$. The subtracted indicator
cancels between step endpoints. All label differences are
nonzero by the disjointness argument in Poisson §3.

The joint labels above $P$ transfer from the rows to
independent uniform residues prime by prime (excluding $p$) with error
$O(m^{-10})$ in total variation. For example their summed
hit probabilities are $O(B)$, so the stopped expansion of
[Poisson §3](paired-poisson.md#3-which-primes-can-have-two-labels)
through $C B$ hits with large fixed $C$ costs this much,
with rounding $e^{O_C(B^2)}/N$. For a bounded function of
the hit data use the finite differences on subsets of prime
hits with coefficients bounded by $2^k$ at order $k$.
The truncated formula is exact up to fewer than $K'=\lceil CB\rceil$
hits and otherwise its error is at most
$2\cdot3^{K'}\binom{n}{K'}$ for $n$ hits, by binomial expansion.

Put $A_0=mB^{10}$. At primes $P<q\le A_0$ impose
the separate conditions below. Above $A_0$ require
misses at primes dividing a nonzero label difference.
This costs $1-o(1)$ since there are $O_K(mB^2)$ such
primes by the $O_K(B^2)$ pairs and the size $O(X)$ of
each difference. At every other prime above $A_0$ the
label hits are exclusive. We compare from below to
independent Bernoulli hits at every label with parameter
$1/q$ at prime $q$. On configurations having **no repeated
prime across labels**, the exclusive model gives at least
$1-o(1)$ times their Bernoulli probability. For a hit
the ratio is at least one, and for a miss its logarithm
is $O_K(B^2/q^2)$, summable to $o(1)$.

### The real test

With probability $\gg_K B/m$ we can prescribe
$|W(c,r)|\le .005e_0$ and, in real turns,
$$
 .9e_0\le 2^{c-s} W(s,r)\le1.1e_0,\qquad
 -1.1e_0\le 2^{c-t} W(t,r)\le-.9e_0 .                         \tag{26}
$$
Indeed require no hits for $P<q\le A_0$. This costs at least
$B^{-1000}$, since there are
at most $(80+o(1))B$ labels and reciprocal prime mass
$(10+o(1))\ln B/B$ in this range by prime summation.
The quadratic errors in the logarithm are $o(1)$.

For the slots $j\ge1$ beyond $c+L$ the Bernoulli expression
is $Z-Z'$ with independent identical laws by the common frozen
prefactors and equality of the $F_P$ factors across a step.
For each copy require misses through $YB^4 2^{-j}$ at both
gap labels of each slot. This costs only a constant because
there are $O(\sqrt B)$ affected slots and each has reciprocal
prime mass $O(1/\sqrt B)$ in this range. The remaining
absolute expectation for a copy is $O(1/B^4)$, since in each
of $O(B)$ slots it is bounded by
$$
    O\left(Y2^{-j}\sum_{q>\max(mB^{10},YB^4 2^{-j})}q^{-2}\right)
                                             \ll B^{-5}.
$$
Restrict the real values to $[-1,1]$ and the hit counts
to $B^2$, keeping a positive mass by Markov's inequality.
Bins of length $.001e_0$ and Cauchy's inequality on their
masses give probability $\gg e_0$ of agreement in one bin.
The raw probability of a repeated prime on the slots is
$O_K(B^2/(mB^{10}))=o(1/m)$, so we can discard repetitions.

For the two earlier times use the exact recursion
$$
 2^{c-t} W(t,r)=W(c,r)-\sum_{j=t+1}^c
             2^{c-j-L}\Delta_h\Delta_G V(j+2rh+L).
$$
Program one prime at $j=t+1$ and a second at $j=s+1$,
in that order, asking for no other hits in the earlier
slots through $m^6$. Use the two $h$ endpoints for the two
sign choices at each position. The changes in the scaled turns have
magnitudes comparable with $e_0$ and the absolute reciprocal
numerator at either slot is between $c'_K Y/B$ and $C_KY$.
Target each change to accuracy $.03e_0$, using the frozen
data after fixing the later hits. This requires primes
$m^{2+o(1)}$ in intervals of relative width bounded below
in terms of $K$. The odds mass is $\gg_K 1/B$ each, also
after the previous exclusions and removal of occupied primes.
The remaining earlier labels cost a constant in all-miss
probability. Thus the total probability is
$\gg_K B^{-1000}e_0/B^2$, sufficient for (26) on restoring
the true rows by the approximation bounds above.

Suppose both reference tails have magnitude at most
$B^2/m$ throughout a window of $K$ consecutive starts.
On a row satisfying (26), failure of the individual
comparison for reference $i$ at $j=s,t$ requires
$\operatorname{ctr}Y_{r,i}(j)$ of sign opposite to $W(j,r)$
and of magnitude strictly between zero and $4e_0 2^{j-c}$.
This follows from the sine formula in §2 since both $B^2/m$
and $\Lambda_{\rm a}$ are $o(e_0 2^{-K})$. If the row
fails at both earlier times the small lifts double without
wrapping to $c$. The failing references must be different.
At $c$ write $y_i=\operatorname{ctr}Y_{r,i}(c)$.
They have strictly opposite signs and
$$
                  v(c)=y_0-y_1,\qquad 0<|v(c)|<8e_0.
$$

If $s<t$ are deficient times use the real target with
$c=t+1$, allowing the extra time
after the window. Since $f_m=o(B/m)$, there is a row failing at both
earlier times. The same two lifts at $t$ imply $|v(t)|<8e_0$.
Thus at most one deficient time can have $|v|>8e_0$.
At every deficient time with $|v|\le8e_0$ the individual
gains differ by $O(e_0)$ on every row by Lipschitz
continuity, since $U_{r,0}-U_{r,1}=T_0-T_1$. Off the
successful rows one gain is at most $O(\Lambda_{\rm a})$.
Hence both signed gains are at most $O(e_0)$,
using $f_m\le B/m$.

### Choosing the primes for a circle target

For the primes between $P$ and $A_0$ require misses
only on the earlier positions and on slots through
$\lfloor\sqrt B/2\rfloor$ after $c+L$. This costs $1-o(1)$,
since the number of labels involved is $O_K(\sqrt B)$.
Condition on the other small-prime outcomes with at most
$B^2$ total occurrences, keeping probability $1-o(1)$ by
the first moment. Their total background cost is at most
$$
               O_K(B^2Y\,2^{-\lfloor\sqrt B/2\rfloor}/m)=o(1).
$$
As above require no hits by larger primes dividing differences
of labels and then compare with the independent Bernoulli
model on the remaining primes above $A_0$. The cost of the
exclusion is $1-o(1)$. The lower likelihood ratio on
collision-free configurations is $1-o(1)$ as before.

At slot $j\ge1$ after $c+L$ use the cutoff
$H_j=Y B^4 2^{-j}$. Require no hits through $H_j$ above
$A_0$, with the following exceptions. Draw at exactly $k$
distinct slots among the first $\lfloor .1\sqrt B\rfloor$,
where $k$ is a sufficiently large **fixed** integer. At each
of these slots use the same step endpoint and gap side zero,
and prescribe exactly one prime in any one of the disjoint
dyadic bands $[Q,2Q)$ contained in
$$
     \mathcal Q=[m e^{.05\sqrt B},\,m e^{.10\sqrt B}].
$$
All these bands are below $H_j$ at the chosen slots.
There are $\gg \sqrt B$ available bands. The probability
of the no-hit pattern before the exceptions is bounded
below by a constant, since the sum of hit probabilities
over the slots is $O(1)$ as above. Relative to it the cost
of each slot-band specification is its sum of odds
$\sum 1/(q-1)\asymp1/B$ by the prime number theorem.
There are $\gg_k B^k$ disjoint specifications. In this
count one may first sum the weights without forbidden
primes removed, then reject the forbidden draws below.

Independently fix the background above $\max(A_0,H_j)$
at each slot with at most $B^2$ hits in total, bounded real
cost and no repetitions, retaining a fixed positive mass
by the estimate for the real test above. No other
condition is put on those background hit variables. At a drawn label the
exact Euler product now yields a constant plus a signed
reciprocal $R_j/q$ with
$$
     R_j=2^{-L-j}(c+L+j) F_P(c+L+j)
               \prod_{\text{background hits there}}(1-1/q').
$$
The last factor is $1+O(B^2/m)$ and $F_P\gg 1/B$.
Hence for every selected band
$$
              e^{.07\sqrt B}\le R_j/Q\le e^{.3\sqrt B}
$$
eventually. The available randomness conditional on a
specification consists of $k$ independent prime draws
with weights proportional to $1/(q-1)$, subject to the
subsequent rejections.

### A circle estimate with boundedly many prime draws

For any one draw over a full band $[Q,2Q)$ write
$\psi(n)=\mathbb E e(n R_j/q)$ and $L_0=\lfloor m^{.1}\rfloor$.
Uniformly we have
$$
 \sup_{1\le n\le L_0}|\psi(n)|\le1-c_0,\qquad
                  \sum_{1\le n\le L_0}|\psi(n)|^2\ll1.         \tag{27}
$$
In fact put $R=R_j/Q$. Pulling back an arc of fixed small
radius $\epsilon$ under $nR_j/q$ gives $O(nR)$ intervals
of length at most $C\epsilon Q/(nR)$. By enlarging each
to that length and using Brun–Titchmarsh, its mass is
$O(\epsilon/(nR))$, since $Q/(L_0R)\ge Q^{.8}$ for large
$m$. This proves the first assertion by considering the
arc about the mean direction. The same argument with
$n=1$ and radius $1/L_0$ gives mass $O(1/L_0)$ on every
arc of that radius. For independent copies $Z,Z'$ of
$R_j/q$ modulo one, use the Fejér kernel of order $2L_0$.
Its bound $\ll L_0/(1+L_0^2\|Z-Z'\|^2)$ and the last
arc estimate give expectation $O(1)$ by summing intervals
of length $1/L_0$. Its nonnegative Fourier weights are
at least $1/2$ through frequency $L_0$, proving (27).

At $L_0<n\le m^3$ use [Carry Density Lemma 1](carry-density.md#2-an-exponential-sum-over-primes)
and partial summation for the weights $1/(q-1)$. Here
$nR_j/Q=nR$ is between $Q^{.05}$
and $Q^4$. The bound is $O(m^{-c_1})$ with an absolute
$c_1>0$. For a target $x$ on the circle take the periodic tent
$(1-\|z-x\|/r)_+$ with $r=\delta_*/2$. It has integral
$r$ and coefficients bounded in magnitude by
$r\min(1,(rn)^{-2})$ away from zero. The relative low frequency error
is $O((1-c_0)^{k-4})$ by (27), applying Cauchy to two draws
even after any two deletions. The relative middle error
is $O(m^3(Cm^{-c_1})^{k-2})$. Choose $k$ fixed large
so the first error is below $1/4$ and the second vanishes.
The tail beyond $m^3$ is $O((\delta_*m^3)^{-1})=o(\delta_*)$
in absolute terms. This gives a lower bound $\gg\delta_*$
for any target, and an upper bound $O(\delta_*)$ even
after two draws are specified, by also using a wider tent.
These bounds hold with $\delta_*$ scaled by any fixed
positive factor, with constants allowed to depend on it.

A given draw is at a forbidden or already occupied
prime with probability $o(1)$ by the atom bound $O(B/Q)$,
since there are $O_K(mB^2)$ forbidden primes. The probability
of any repeated draw is $o(1)$ too. Conditioning on the one
or two offending draws and using the upper estimate above
loses $o(\delta_*)$ jointly with the target. Thus (27) gives
a uniform lower bound $\gg_K\delta_*$ for any target after
summing the disjoint specifications and integrating the
admissible backgrounds.

### Three deficient times after the reference selection

Now suppose the window starting at $t'$ satisfies (23)
and has both local chords $l_p(j),l_p(j+h)=O(2^{-A})$
at each time $j$, with $A\ge\lfloor m^{.1}\rfloor$.
Use in (23) the negative sign of the centered turn of
$\Xi$ at any time of the window where its absolute value
is strictly between zero and $2^{-K-10}$, and $+1$ if
there is none. This is well defined by exact doubling and
has period $2h_0$ in $t'$.

Write $\mu_j=-(T_0(j)+T_1(j))/2$, $E_j=T_0(j)-T_1(j)$
and $W_j=W(j,r)$ for the real remote omission at row $r$.
Suppose $s<t<c$ are deficient times in this window.
We use (23) and the chord bounds only at these three times,
with the given sign rule. In particular $|v(t)|\le8e_0$
by the real test above. Thus $v(c)=2^{c-t}v(t)$ in centered
turns. The signs of the three $E_j$ agree by (23).
The first choice of remote omissions restricts $v(t)$.
The second rules out three deficiencies under the additional
density estimate (27b) below.

**First choice.** Put $a=\exp(-.02\sqrt B)$. With probability
$\gg_K B/m$ we have, in real turns,
$$
   |W_s-\mu_s|\le\delta_*,\quad
   .9a<2^{c-t}W_t<1.1a,\quad -1.1a<W_c<-.9a .                \tag{27a}
$$
Two earlier changes cost a factor of order $B^{-2}$.
On drawing at scale $a$, the narrow target has relative
width $\delta_*/a$, enough to pay for both changes. Use the
exclusions and Bernoulli comparison of the real test
(26), with no hits at $P<q\le A_0$. In the frozen
expressions write
$$
   2^{c-s} W_s=W_c+b_t+b_s,\qquad 2^{c-t} W_t=W_c+b_t.
$$
Here $b_s,b_t$ are the changes from the slots between the
successive times in the recurrence after (26).
Require just one hit at each of $t+L+1,s+L+1$ and no
others from $s+L+1$ through $c+L$. Choose the step endpoints
at gap side zero to have $|b_t-2a|<.005a$ and $|b_s+a|<.005a$.
Each hit uses an interval of fixed relative width at prime
size $m\exp(.27\sqrt B+O_K(\ln B))$ by the numerator
bounds in (26). Each interval has odds mass $\gg_K1/B$
after exclusions. Choose distinct primes. The other earlier
misses above $A_0$ cost a fixed factor.

For a sufficiently large fixed $k$, use the first $k$
slots past $c+L$. At each such slot require one hit at
each of the two step endpoints of gap side zero and no
other hits. Draw the two primes independently on the band
$[P_j,2P_j]$ with odds $1/(q-1)$, where
$$
      P_j=2^{-L-j}(c+L+j) F_P(c+L+j)/a.
$$
Here $P_j=m\exp(.27\sqrt B+O_{K,k}(\ln B))$, as before.
Thus the combined cost including the no-hit factors
above $A_0$ is $\gg_{K,k} B^{-2k}$. Reject forbidden,
occupied and repeated draws at the end. Beyond $k$ require
misses above $A_0$ through $Y B^4 2^{-j}/a$ whenever this
cutoff exceeds $A_0$. As in (26), this costs a constant
and leaves absolute expected contribution $O(a/B^4)$.
Keep backgrounds of absolute cost below $.005a$ with
at most $B^2$ hits, no repetition and no use of either
earlier prime. Markov's inequality and the union bound
retain a positive fixed mass.

The random part of $W_c$ in units of $a$ is now, up to sign,
$$
                 Z=\sum_{j=1}^k(P_j/q_j-P_j/q'_j)
$$
by equality of the frozen data at the two step endpoints.
Aim for $W_c$ within $\delta_*/2$ of
$2^{c-s}\mu_s-b_t-b_s$. It suffices to obtain
$|Z-x|\le r_0$ with $|x|\le2$, $r_0=\delta_*/(2a)$, since
$2^K B^2/m=o(a)$ and the background was fixed. In fact the target
for $W_c$ differs from $-a$ by at most $.01a+o(a)$.
Thus $W_c$ and $W_c+b_t$ meet their two requirements
with room to spare.

For unrestricted draws this real interval has probability
$\gg_k r_0$. There is a bound $O_k(r_0)$ at any center,
even with any two draws fixed. To see this, take the
periodic tent of radius $r_0$ and period $L'=4k+20$ about
$x$. It detects only the desired real interval on the
support of $Z$ for $|x|\le2$. The constant coefficient
is $r_0/L'$ and the unshifted coefficients are nonnegative,
at most $(r_0/L')\min(1,(L'/(r_0n))^2)$ for $n\ne0$.
Writing $\psi_j(n)=\mathbb E e(nP_j/(L'q_j))$, the
characteristic function is $\prod_j|\psi_j(n)|^2$.
Thus the frequencies $|n|\le L'/12$ have nonnegative
net contribution after translation, since
$2\pi |nx|/L'\le\pi/3$ there.

As in (27), for $L'/12<|n|\le L_0$ we have
$|\psi_j(n)|\le1-c_0$ with $c_0>0$ absolute. Indeed
the preimage of a small fixed arc of radius $\epsilon$
is covered by $O(1+|n|/L')$ intervals of length
$O(\epsilon L'P_j/|n|)$, of total mass $O(\epsilon)$
by Brun–Titchmarsh. For $n=1$ an arc of radius $1/L_0$
has mass $O(L'/L_0)$ by the same calculation. The Fejér
estimate of (27) gives
$\sum_{1\le n\le L_0}|\psi_j(n)|^2\ll L'$ with an absolute
constant. Hence the relative cost above $L'/12$ up to
$L_0$ is $O(L'(1-c_0)^{2k-4})$ even with two draws fixed,
using two remaining draws and Cauchy's inequality.
Choose $k$ large enough for this to be below $1/4$.
For $L_0<|n|\le m^3$ the power saving used after (27) applies
since $P_j^{.05}\le |n|/L'\le P_j^4$. The relative
cost tends to zero by enlarging the fixed $k$ if necessary,
and the relative tail is $O((L'/r_0)^2/m^3)=o(1)$.
For the upper bound use twice the radius and bound the
first $O(L')$ modes trivially. This proves both claims.

The unrestricted probability of a forbidden draw or
repetition is $o(1)$ by the atom bound $O(B/P_j)$ and
the $O_K(m B^2)$ forbidden primes. Conditioning on the
one or two offending draws, the upper estimate just
proved bounds the joint loss with the target by $o(r_0)$.
Thus the total probability before restoring the rows is
$\gg_{K,k} B^{-1002-2k}\delta_*/a\gg_K B/m$ since
$1/a$ dominates every fixed power of $B$. The total
variation error is negligible and the uniform arithmetic
errors are $o(\delta_*)$. This proves (27a). In particular
there is a row satisfying (27a) and failing at all three
times, since $f_m=o(B/m)$.

Set $y_i(j)=\operatorname{ctr}Y_{r,i}(j)$ for any row $r$.
On the row just obtained, failure at $s$ requires a reference
$i$ with $y_i(s)$ nonzero and $O(B^2/m)$, by (4) and (27a).
For that reference it doubles without wrapping through $c$.
At $t$ the other lift is also small since $|v(t)|\le8e_0$.
Both remain $O_K(e_0)$ through $c$. Since $e_0=o(2^{-K}a)$
and $\Lambda_{\rm a}\ll B/m$, (4) forces a negative nonzero
lift at $t$ and a positive nonzero lift at $c$.
Thus the failing references differ at the two later times,
and the two lifts have strictly opposite signs at $t$.
Consequently the sign of $y_i(s)$ is the sign of
$(-1)^i v(t)$ for the failing reference at $s$.
But the omitted turn at $s$ differs from $(-1)^i E_s/2$
by at most $\delta_*$ modulo one. Matching signs would
give the individual gain with a fixed positive multiple
of $\Lambda_{\rm a}(s)$ times the distance. Therefore
three deficiencies require $v(t)\ne0$ of sign opposite
to $E_s$.

By (15), $\Xi(t)=e(v(t))+O(2^{-A})$. Its centered turn
tends to zero. The sign choice makes $E_s$ have the sign of
that turn whenever it is nonzero. The mismatch just proved
therefore implies $|v(t)|\ll 2^{-A}$, including
the case $\Xi(t)=1$. In particular $|v(c)|=o(|E_c|)$ and
$v(c)$ has sign opposite to $E_c$.

**Second choice.** We now rule out three deficiencies
under the further condition
$$
        \Pr_r\{|y_0(s)|>\epsilon'_K\}=o(\delta_*)              \tag{27b}
$$
for a sufficiently small fixed $\epsilon'_K>0$. For
the circle estimate (27), impose no hits at earlier positions
through $c+L$, costing a fixed factor. We have
$W_j=2^{j-c} W_c$ for $j=s,t$ in the frozen model.
We can target $2^{s-c}W_c$ modulo one with probability
$\gg_K\delta_*$ at the tolerances used below. Indeed the
reciprocal numerators change only by a fixed factor.
The arithmetic errors and the total variation loss are
$o(\delta_*)$. The union of the exceptional rows in (27b)
and the successes at the three times has proportion at most
$o(\delta_*)+3f_m=o(\delta_*)$. Thus each target admits a
row outside this union.

Put $d=t-s$, $d'=c-t$. Since $|v(t)|\ll2^{-A}$, we
have $v(s)$ within $O_K(2^{-A})$ of a multiple of
$2^{-d}$ modulo one. If that multiple is zero modulo one,
both lifts at $s$ are small enough for $K$ doublings
without wrapping. Choose $w_t\in[.12,.38]$ with
$2^{d'} w_t\equiv\mu_c+1/2\bmod1$. Such a preimage
exists since $\mu_c=o(1)$. Target
$W_s$ at $2^{-d}(w_t-1)$ within $2^{-K-1}\delta_*$
modulo one, leaving room for the arithmetic errors.
Thus $\Im e(W_s)$ is negative and $\Im e(W_t)$ positive,
both bounded away from zero in terms of $K$, and
$\|W_c-\mu_c-1/2\|\le\delta_*$. Taking $\epsilon'_K$
sufficiently small, failures at $s,t$ force a positive
and a negative lift respectively by (4). The two lifts
at $c$ therefore have opposite signs and are both
bounded in size by $|v(c)|=o(|E_c|)$. Their signs are
opposite to $(-1)^iE_c$. Since the omitted turn at $c$
is within $\delta_*$ of $1/2+(-1)^iE_c/2$ modulo one
and $\delta_*\le |E_c|/20$, (4) gives both individual
inequalities at $c$, a contradiction.

Otherwise $|v(s)|\ge2^{-d}-o(1)$. Put
$\sigma'=\operatorname{sgn} v(t)$ and choose
$z\in[.15,.4]$ with
$\Im e(z)>.55$ and $\Im e(2^{d'}z)<-.55$.
Use $3/8$ for $d'=1$ and a preimage of $3/4$ between
$.15$ and $.375$ for $d'\ge2$. Target $W_s$ at
$\sigma' 2^{-d}z$ within $\delta_*$ modulo one.
Then $\sigma'\Im e(W_t)>.5$ and
$\sigma'\Im e(W_c)<-.5$. By (27b) and doubling, $y_0$
at $t,c$ is arbitrarily small in terms of $K$, and so is
$y_1$ since $|v(t)|,|v(c)|\ll_K2^{-A}$. Failures at $t,c$
force opposite nonzero lifts, with $y_0(t)$ of sign
$\sigma'$. Thus $y_0(s)$ has that sign too and the first
reference passes (2) at $s$. At the other reference,
$$
 |y_1(s)|\ge2^{-d}-\epsilon'_K-o(1),\qquad
 2|\operatorname{ctr} U_{r,1}(s)|\le .82\,2^{-d}+o(1).
$$
Consequently $y_1(s)+2\operatorname{ctr} U_{r,1}(s)$
has the sign of $y_1(s)$ and absolute value between
$.1\cdot2^{-d}$ and $.92$. Formula (4) gives a fixed
positive multiplier on the distance. This again contradicts
deficiency and proves the assertion under (27b).

## 10. The two tests and the local estimate

Take $\sigma=\epsilon/100$ and use the model on the middle
$1-\sigma$ fraction $\mathcal J_0$ of $I$, rounded inwards,
with room on a slightly larger fixed interior. For an interval
$\mathcal J\subset\mathcal J_0$ use
$$
 \delta(\mathcal J)=\sup_{t\in\mathcal J}
     D^{-1}\sum_{|j|\le\sigma D/2}\mathbb E_p l_p(t+jh_0).
$$
By (15) and Cauchy, $\delta(\mathcal J_0)=o(1)$.

### Signed failure where the count holds

At a nondeficient time either reference witnessing failure of
(1) has $Q_i=1+o(1)$ by $M_p=\rho F_p+o(1)$, since the
omitted cosine mean tends uniformly to $\rho$. Write
$V_i=e(T_i)W_p$ and $L_i=|1-Q_i|$. Then [Joint Rate (11)](paired-intact-joint-rate.md#4-proof-of-the-signed-comparison)
gives
$$
 \mathcal A_p R_p
    \le o(1)(\mathcal A_p l_p+\gamma l_p(t)
                  +L_i^2+\Lambda_{\rm a}L_i)+\Re(V_i(Q_i-1)).
$$
This uses only the witnessing failure at the indicated time.

The two tests are applied to sources $t$ and their entire
windows of $K$ starts. We impose the local restrictions
$l_p(t+v),l_p(t+h+v)\le .4$ for $0\le v\le A+K$
except for one initial application. Thus the two local
chords are $O(2^{-A})$ throughout the window by doubling.
Take $f'=0$ unless otherwise specified. Except for at
most two times $j$ in the window we have
$$
 \mathcal A_p R_p(j)
       \le o(1)\mathcal A_p l_p(j)+O_K(2^{-A}+e_0+f').       \tag{28}
$$

* In the first test require both $|T_i|\le B^2/m$ throughout.
  Before the local restrictions this has reverse frequency
  $1-o(1)$ on the lists of §8 by Joint Rate (10) without
  prescriptions and a union bound. Use $\kappa=1$ and
  $e_0=B^{3000}/m$. In the signed inequality
  $\Re(V_i(Q_i-1))\le-.4L_i^2+O(B^2/m)L_i$.
  Complete the square using $\Lambda_{\rm a}\ll B/m$.
  At deficient times, with at most one exception,
  §9 gives $g_{0,p}\le O(e_0)$. For this reference
  substitute $Q_0=1+O(2^{-A})$ directly into
  $g_{0,p}=\Re\mathcal A_p(e(T_0)w_p(1-Q_0x_p))$,
  with $T_0,Q_0$ evaluated at the source. This proves
  (28). In an initial application without the local
  restrictions take $A=3m$ and add $\gamma$ to $e_0$.
  For a nondeficient time use $l_p(t)\le2$. At a
  deficient time with the same small upper bound for
  $g_{0,p}$, the remote estimate implies $Q_0=1+o(1)$.
  Hence the same expansion as in the signed inequality
  gives the sufficient bound
  $$
       \mathcal A_p R_p\le o(1)\mathcal A_p l_p+
                           O(B^{3000}/m)+\Re(V_0(Q_0-1)).
  $$
* In the second test take $A\ge\lfloor m^{.1}\rfloor$,
  $e_0=0$ in (28), $\kappa=m^{-.05}$ and use (23)
  with the sign from §9. The separate threshold $B^{3000}/m$
  in the proof of (27a) stays unchanged. Whenever (27b)
  holds on each tested triple, §9 permits us to omit all
  deficient times. Consider first the nondeficient times.
  For $i=0$ we have $L_0=O(2^{-A})$.
  For $i=1$ note that $\Xi=1+o(1)$ at a witnessing time
  since $Q_1=1+o(1)$ and the second local chord is small.
  Thus if $\Xi\ne1$ then $\Im V_1$ has sign opposite to
  $\Im\Xi$ and magnitude $\gg_K\Lambda_{\rm a}$ by
  (23) and $|\Im W_p|\le1/m$. Also
  $|\Im Q_1+\Im\Xi|=O(2^{-A})$ and
  $|\Im Q_1|\ge L_1-L_1^2/2$. This gives
  $$
     \Re(V_1(Q_1-1))\le-.3 L_1^2-c_K\Lambda_{\rm a} L_1+
                                      O_K(2^{-A}),
  $$
  also when $\Xi=1$ since then $L_1=O(2^{-A})$.
  Absorption proves (28).

  For one preliminary use of this second test without
  (27b), put $f'=f_m$. If there are three or more deficient
  times, take the first three as $s,t,c$ in §9.
  The argument using (27a) gives $|v(t)|\ll 2^{-A}$
  and thus $|v(j)|\ll_K 2^{-A}$ for all $j\ge t$ in
  the window. At these times both $Q_i=1+O_K(2^{-A})$.
  At any such deficient time $j$ put $y=j+2rh$. Except
  on a fraction at most $f_m$ of the rows some reference
  fails (2), hence
  $$
       g_{i,p}(j,r)\le o(1) l_p(y)+O_K(2^{-A}).
  $$
  Also $g_{i,p}(j,r)=R_p(y)+o(1)l_p(y)+O_K(2^{-A})$
  by the bounds for $Q_i$ and $T_i$. Bound $R_p$ by
  two on the remaining rows. This proves (28) with
  $f'=f_m$ at all deficient times from $t$ on, so
  at most two exceptions still suffice.

### Summing on the spatial interval

Use [Local Gain §3](paired-intact-local-gain.md#3-a-local-improvement-step)
with the above $\sigma$ and $\alpha$ from §2. For
$|\mathcal J|\ge40T$ remove $\lceil(2\alpha+5\sigma)T\rceil$
starts at the left and $\lceil5\sigma T\rceil$ at the right
to get $\mathcal J'$. At each $t_0\in\mathcal J'$ take the
source and receiving intervals $\mathcal S_p,\mathcal R$,
the weights $B_p,V_p,V$ and the indicator $\widetilde S_p$
of that proof, using the test and local restrictions just
specified to define the indicator. Here $V(j)$ denotes the
common spatial weight, distinct from the arithmetic function
of §1. All the reverse lists even before the source restriction
lie in the range of §8 since the spatial interval has length
$(25+2\sigma)D$ and contains zero and reverse shifts cost
at most $8T$. The ordinary offsets below are $O(m^2+K)$,
absorbed by the spare margins.

Put $\epsilon_0=10^{-10}$. If $1\le A\le3m$ and
$A(A+K)\delta(\mathcal J)\le c_0\kappa$ for a sufficiently
small constant $c_0>0$, we have for $y=t_0+jh_0+n$,
$j\in\mathcal R$, $|n|\le m^2$,
$$
 (1-\epsilon_0)\kappa V(j)-e^{-2A}
 \le\mathbb E_r\mathbf1_{\mathcal S_p}(j-2rp) B_p(j-2rp)
                      \widetilde S_p(y-2rh)
 \le(1+\epsilon_0)\kappa V(j).                              \tag{29}
$$
Indeed before the range and local cuts the middle term is
$(1+o(1))\kappa V_p(j)$ by the reverse frequency on
subintervals of length at least $N/m^7$, with
$V_p/V\in[(1+10^{-11})^{-1},1]$. Applied through $A+K$
steps, Local Gain (6) bounds the discarded fraction by
$O((A+K)\delta)$. The ratio of maximal to average weight is $O(A)$, giving
the asserted precision on choosing $c_0$. The same spatial
end errors hold. In the initial application without the local
cuts the density condition is omitted.

At a fixed tested source in $\mathcal S_p$, each time
$s$ of its window has, for fixed $\theta>0$,
$$
   \Pr_r\{l_p(s+2rh)>\theta\}\ll_{\eta,\epsilon,\theta}
                                    \delta(\mathcal J).
$$
This is the forward form of Local Gain (6). Every such
receiver lies in $\mathcal R$ at its ordinary offset.
On each residue modulo $h_0$, blocks of $M$ spatial
indices contain at most one site from the forward list.
Each block with a violation costs $\gg_\theta M$ in
mean energy on a bounded enlargement by Signed Mean (13).
Those enlargements overlap boundedly and their union is
covered by a bounded number of density intervals inside
the available margins. Divide their total cost by $MN=D$.
Since $Q_0=1+O(2^{-A})$ at locally restricted sources,
this gives (27b) whenever $\delta(\mathcal J)=O(f_m)$,
by choosing $\theta$ sufficiently small depending on $K$.

Let the ordinary index of the window origin run over
$-m^2\le n\le m^2$ with weight $e^{-\tau|n|}$,
$\tau=10^{-10}$. We use both directions for the window
origins to avoid a temporal end loss at the root. All shifts
fit the same physical margins. In brackets sum over these
$n$, the receiving range of $j$ with weight $V(j)$ and the
uniform step family, with $y=t_0+jh_0+n$. Write
$$
 W=[l_p(y)],\qquad W_K=\left[\sum_{s<K}l_p(y+s)\right].
$$
By translating in $n$,
$$
    .99 K W-O_K(D e^{-\tau m^2/2})\le W_K
       \le 1.01 K W+O_K(D e^{-\tau m^2/2}),\qquad
    [l_p(y)+l_p(y+K)]\le 3W+O_K(D e^{-\tau m^2/2}) .           \tag{30}
$$
Here $D=NM$ is again the spatial scale.

For each surviving source use its set of missed clocks as
$P'$ and sum (28) with the weights $a_s(P')$. Weights on the
exceptions to (28) are zero. Then sum with the
source weights $B_p(j)e^{-\tau|n|}$ exactly as in Local Gain.
In the remote terms the change of variables gives a receiving
point $y$ and the **same** missed set for all the clocks
of an incoming row. This set can be different across rows.
Bound the left side below by (20)–(21) before applying (29).
All nonnegative quantities in this lower bound, including
the endpoint costs and the errors, are functions of the
receiving site and step alone. In particular the minimum
defining $F_x$ allows the actual missed set to depend arbitrarily
on the source. Use (29) separately on these quantities and
on the right side of (28).

For clarity the integrated omission estimate used here is
$$
   [\text{total error paid against }D_x]
     \le \mu\left[\int H_x\right]+10^{-6}W_K
                       +O_K(D e^{-A}+D e^{-\tau m^2/2}).      \tag{31}
$$
The error includes the capped error in (20)–(21). To justify
this version with no unscaled additive error, on each ordinary
layer tile the spatial interval by blocks of length $M$.
A block active at threshold $\theta$ has a fixed positive
density of energy on an enlargement averaged over steps,
by (13) of Signed Mean §5. The enlargements have bounded
overlap, the spatial weight varies there by $1+o(1)$, and
the outer strips have weight $O(e^{-A})$, since
$A M/D=o(1)$. The total mass of active blocks over all layers
is therefore $O_\theta(W+D e^{-A})$. Apply §7 on these
blocks and use the endpoint translations there, at cost
$o_{K,\theta}(W)+O_{K,\theta}(D e^{-A})$ in the estimates.
For the small edges charged directly by $C_K l_p(y)$ use
(15) of Signed Mean §6 with the present time weights.
Indeed advancing $v$ clocks changes them by a factor at
most $e^{\tau v}$, so the resulting small-chord cost is
$O_K(\theta^{1-\tau/\ln2})W$ plus the terminal error.
Choose $\theta$ small after $K$, then increase the scale,
to give (31). The stated spatial strip bound also holds for
a fixed number of step translates, increasing its constant.

After division by $\kappa$, (29)–(31) give
$$
     [D_x]-\mu\left[\int H_x\right]
        \le 10^{-5} W_K
             +O_K\left(D\kappa^{-1}
                   (2^{-A}+e_0+e^{-\tau m^2/2})\right)
             +O_K(Df').                                      \tag{32}
$$
Indeed $D_x\le\sum_{s<K}l_s$ by the empty miss set,
$H_x\le6.4\sum_{s<K}l_s$, and $a_s\le5.4$. Thus the
relative losses $\epsilon_0$ and the $o(1)$ in (28) fit the
displayed tolerance. The terms involving $2^{-A}+e_0$
cost $O_K(D(2^{-A}+e_0))$ before dividing.
For the additional $f'$ term insert an average of one
over all rows at each source. Every shift lands in
$\mathcal R$. The change of variables and the upper bound
in (29) show that the total source weight including the
selector and cuts is $O_K(\kappa D)$. Thus this new error
costs only $O_K(D f')$ after division by $\kappa$.

On the other hand (17) and (30) give a lower bound
$.0005W_K-300W-O_K(D e^{-\tau m^2/2})$ on the left.
Since $K=10^7$ this proves
$$
                    W/D\ll_K\kappa^{-1}(2^{-A}+e_0)+f'.
$$
The $n=0$ term controls the density at the root, as in Local
Gain (4).  Thus
$$
             \delta(\mathcal J')\ll_K\kappa^{-1}(2^{-A}+e_0)+f'.
$$

### Iteration and conclusion of Theorem 1

First use the initial application, obtaining density
$O(\gamma+B^{3000}/m)$, still $o(1)$ by inclusion. Use the
first test repeatedly with
$A=\lfloor\min(3m,\sqrt{c_0/(2\delta)})\rfloor$, with
$3m$ at zero. This satisfies the hypothesis for all
sufficiently large scales since $K$ is fixed. For
$u=\delta^{-1/4}$, with infinity allowed, the next value
is at least $\min(m^{.13},\exp(u))$ once $u$ and $m$
are large. Indeed the new density is
$O(B^{3000}/m+\exp(-c'/\sqrt\delta))$ for a fixed $c'>0$.
Since initially
$\log_2^*u\ge\min(\log_2^*m,\log_2^*(1/\gamma))-O(1)$
after the first application, at most
$(\log_2^*m-\log_2^*(1/\gamma))_++O(1)$ further steps
give $\delta\le m^{-.52}$. Here one may stop immediately
upon reaching zero density.

Use the preliminary second test with $A=\lfloor m^{.1}\rfloor$
and $f'=f_m$, permitted since $m^{.2-.52}=o(m^{-.05})$.
The output density is $O(f_m)$, so (27b) now applies.
Use the second test with $f'=0$ first at this same $A$,
then at $A=3m$. The former gives exponentially small
density in $m^{.1}$, retaining (27b) and permitting the
latter step. We conclude that
$D\delta\ll Dm^{.05}2^{-3m}=o(1)$. The cost per application
is at most $(2\alpha+10\sigma)T+2$, and
$2\alpha+10\sigma\le 4-2\eta+.3\epsilon<(1-\sigma)(4-2\eta+\epsilon)$.
As $C\to\infty$, the
remaining length divided by $T$ tends to infinity.

A single chord bounded away from zero on this interval
would contradict $D\delta=o(1)$ by the
[active block estimate of Signed Mean](paired-intact-signed-mean.md#5-controlling-short-intervals).
Thus $x_p=1+o(1)$ there for all retained primes. We now use
[the last-row argument of Joint Rate §4](paired-intact-joint-rate.md#finishing-at-one-start).
On the middle quarter, writing $x_p=e(v_*)$ in centered
turns, the lifts $a_{r,i}=(2^{2rh}-2^{ih})v_*$ are
exponentially small and of one sign, or all zero.
The last row dominates the first gain on a positive
fraction of a progression of $N$ starts with stride $2h$.
When $\Xi=1$ the same is true for the second gain, and
otherwise the progression may be chosen so the centered
turn of $\Xi$ has magnitude at least $1/3$. This proves
(1) at these starts as in that argument.

At every such start a fixed positive fraction of the remote
omissions $W(t,r)$ have centered turns of the common sign
at distances $.02$ to $.03$ from zero by the omission law,
taking either sign for zero lifts. For the first reference
and for the second when $\Xi=1$, the sine formula gives
a fixed positive multiplier on each distance there, using
$T_i=o(1)$. For the remaining case the second distance
is at least $1/3-o(1)$ and the cosine gain is bounded below
on the same rows. This proves (2) with a positive fraction
at the final comparison, contradicting failure. The count
guaranteed by Theorem 1 is $f_mN$, because in earlier
parts of the proof successful starts were excluded already
at that threshold.

## 11. Separated starts with prescribed variation

We prove Theorem 2. Follow [Fixed Count §§1–2](paired-intact-fixed-count.md#2-a-periodic-model-with-intervals-of-marked-starts),
using $H=h_0$, $F=G$, the actual lengths $N_p$ and
$D=M\max_p N_p$. A success now requires (3) and the count
in Theorem 1 for (2), both at the same proposed coefficient.
As there, take coefficients tending slowly to zero throughout
all late cells, fixing one failing scale and prescription per
failing prime. The §8 arithmetic construction is uniform in these choices,
since the removed primes and class partitions depend on the
gap and bit length. No bound on $\Im W_p$ is needed in
this application.

Mark intervals around a maximal separated family of **joint**
successes as in Fixed Count §2. Preselect the $1+10^{-11}$
band in $pN_p$ for the later two-miss estimate, and delete
the $o(1)$ fraction of cross-endpoint exceptional primes
in §8 before that fixed-width selection. In the
argument for Model (4) replace the pointwise projection
hypothesis by §§2–5 above. This is legitimate with the
marks because at every fixed ordinary translate and at every
initial or remote sampling position the marked probability is
$o(1)$ by Fixed Count (2). This applies jointly to any finite
set of positions. A strict limiting two-gain deficit still
forces a deficient row count off the marks, because every term
multiplied by the vanishing coefficient is bounded. In a narrow
bin in $N_p$ one may use the representative count for the
limiting empirical laws only. Their total variation change
is $o(1)$, and the two-clock contradiction uses the original
row count at the two clocks.

To recover Fixed Count (3), average the squared distance
from the complete remote edge to its model value on each
row list. As in §5 it is $o(1)$ in spatial mean
and slides by $O(1/N_p)$ per $2p$ indices, so it is uniformly
$o(1)$ on all but $o(p)$ residue classes. At an unmarked
source on these good classes the two-reference disjunction
must hold. If both references stayed separated from the
model, each signed gain would be bounded below, and the
remote omission atom and complete-edge concentration would
give a fixed positive fraction of common successful rows.
Use the three moves of Fixed Count §2 on these same classes
to obtain Fixed Count (3). It now gives complete-edge concentration
on every actual row list, so the same disjunction holds at
**every unmarked source**. Fixed Count §§3–4 apply unchanged,
giving trivial parity on every late failing gap.

### A preliminary inequality for deficient rows

Use Fixed Count §5, writing $R_p(y)=\Re(w_p(y)(1-x_p(y)))$,
$Q_i=\overline{x_p(t+ih)}$, $l_i^*=|1-Q_i|$, and $y=t+2rh$.
Take $f=f_m\le B/m$. We claim
at each unmarked source
$$
 \mathcal A_p R_p(t)\le
 \left(\frac{1-\rho}{\pi}+o(1)\right)(l_0^*+l_1^*)
 +o(1)\mathcal A_p(l_p+F_p^{\rm var})(t)+2f .                 \tag{33}
$$
If a signed comparison fails this follows exactly as in
Fixed Count (10), retaining $R_p$ before bounding it below.
Otherwise fewer than $fN_p$ rows satisfy (2). On all rows,
$$
  g_{i,p}(t,r)=R_p(y)+\Re\big(w_p(y)(1-Q_i)\big)
       +O\big(|T_i|l_p(y)+(|T_i|+l_p(y))l_i^*\big).
$$
Here $|T_i|=o(1)$ and $\mathcal A_p l_p=o(1)$ uniformly by
the complete-edge concentration. Take the minimum in $i$,
charging the two negative parts separately. By the uniform
remote omission law, for any complex $z$ with $\Re z\ge0$,
$$
   \mathcal A_p (\Re(w_p z))_-\le
                 ((1-\rho)/\pi+o(1))|z| .
$$
Indeed the atom contributes zero and the Haar integral of
the negative part of a unit cosine is $1/\pi$. Uniformity in
the direction follows by compactness. Use $z=1-Q_i$.
On rows outside the successful set the minimum is bounded
above by $c\Lambda_{\rm a}(t)(\|Y_{r,0}\|+\|Y_{r,1}\|)$, and
elsewhere by two. This proves (33).

Sum with the original preliminary weights of Fixed Count §5,
using $R_p\ge d_p-E_p$ and the unmarked disjunction. The
only extra costs beyond that proof are
$(2(1-\rho)/\pi+o(1))\mathcal L$ and $O(D f)$. In particular
$$
       .49e^{-.0008}>.32e^{.0008}+2(1-\rho)/\pi .
$$
The spatial local shift by $p$ changes the weight by
$1+o(1)$. Thus on the clean tile
$$
           \Delta(J)\ll_\eta f+(1+\mathcal E)/D
                      \ll_\eta f_m .
$$
The last estimate uses the fixed power saving in the marked
cost. This leaves room for both final improvements.

### Incorporating the variation in both compact estimates

Apply §§8–10 on the clean tile, using $K=10^7$,
$\beta_0=.05$. Take first
$A=\lfloor m^{.1}\rfloor$ and then $A=3m$. At each
root use its own frozen profile on all the needed reverse
lists, and the actual $N_p$ for every prime. The step
band above gives precisely the required ramp ratio with
$P_p=pN_p$ as in Fixed Count §6. The loss from the local
cuts is $O(A(A+K)\Delta/\kappa)=o(1)$ at the first step
by the preliminary estimate and $\kappa=m^{-\beta_0}$,
and at the next step by the exponential density improvement.
Take the middle half of the current clean interval at
each step. All windows fit since $|J|/T\to\infty$.
In particular the forward estimate after (29) applies to
the entire receiving list on the clean tile. Thus (27b)
holds already at the first step by the preliminary bound
and at the second by the exponential improvement. Use
$f'=0$ throughout.

At each retained source window, the selector of §8
gives (2) on all but at most two clocks by the three-clock
argument of §9. On every nondeficient clock the signed comparison
must fail. Both local chords are $O(2^{-A})$ and $\Xi=1$.
The only new term on the right of (28) is therefore
$o(1)\mathcal A_p F_p^{\rm var}$, with the prescription
of the actual prime. No imaginary part estimate is needed.

Use the following two-sided replacement of the ordinary
weights in §10 to pay for all prescribed displacements.
Let $\tau=10^{-10}$,
$G(n)=c_\tau e^{-\tau|n|}$ the probability kernel on the
integers and $P(n,n+v)=\mathbb E_p\nu_{p,t_0+n}(v)$.
Use the same letter $G$ for the translation-invariant
kernel with these increments, and put
$$
        \omega=\sum_{j\ge0}2^{-j}\delta_0 G(PG)^j .
$$
Then $\sum\omega=2$, $\omega(0)\ge c_\tau>0$, and
$$
   e^{-\tau |v|}\le\omega(n+v)/\omega(n)\le e^{\tau|v|},
         \qquad (\omega P)(n)\le 2\omega(n)/c_\tau .
$$
The last inequality follows from
$\omega=\delta_0 G+\tfrac12\omega P G$. Truncate at
$|n|\le S_0=6m^2MH$. The mass outside half this range
is $O(e^{-c_1m^2})$. Indeed the exponential moment at
$1/(30MH)$ of the absolute geometric increment is $1+o(1)$
and every other jump is at most $6MH$, giving a summable
series with ratio at most $(1+o(1))e^{.2}/2$.
All the translated comparisons (30) still hold
since $\tau K=.001$. The active and small-chord bounds
use only the same weight ratios, summability and terminal
errors, so (31) holds with the new terminal error.

The variation is now absorbed directly. At each retained
clock sum its new term with weights at most $5.4$. After
moving each row to its receiver use the upper bound in
(29), then translate the ordinary weight by at most
$K$ places at bounded ratio. After division by $\kappa$
the cost is $o(1)[F_p^{\rm var}]+O_K(D e^{-c_2m^2})$,
where $K$ is fixed. As in Fixed Count (11), use
$G_{p,k}(y,v)\le G_*(y+v)$ before the prime mean, and
$\omega P\le2\omega/c_\tau$ afterwards. This bounds
$[F_p^{\rm var}]\ll_{\eta,\tau}[l_p]+D(e^{-A}+e^{-c_2m^2})$.
Thus the extra term fits the existing margin in (32).
The density bound after each step is
$\ll_{K,\eta}\kappa^{-1}2^{-A}$ since the origin weight
is bounded below. The second step gives $D\Delta=o(1)$.

Finish with Fixed Count §6. At the last-row start both
discrepancies on all rows have tiny lifts of one sign, or
both vanish identically. In the former case take remote
omission turns of that sign at distances $.02$ to $.03$
from zero. This is a positive fraction by the uniform
omission law, and both reference tails are $o(1)$.
The sine formula gives the individual gains with an
absolute fixed multiplier on those rows, hence (2).
If both lifts vanish all rows pass. This contradicts
the choice of the clean interval and proves the extension.
The argument permits exact agreement.

## 12. Programmed counts with the same row requirement

**Theorem 3.** Both counts in
[Centered §1](paired-intact-centered.md#1-the-improved-counts)
hold with the additional requirement of at least $f_mN$
common rows satisfying (2) at each counted start, decreasing
the fixed constant if necessary. The cells, retained pairs
and primes may be chosen in common with Theorem 2 for any
fixed overlap bound $b_0$ in Programmed. The sets of starts
for the different comparisons may differ.

Explicitly, put $Z=m\exp(\sqrt B/4)$, $n_*=(Z/B)^{2/3}$,
$K_*=m^2 n_*$, $W_*=\lfloor H/n_*\rfloor$, $R=2N-1$,
$d=\lceil\log_2 N\rceil$ and use the cell conventions of
Theorem 2. Prescribe sets $\mathcal L_p(t)\subset[N,R]$
of rows with at most $b_0$ preimages $(t,a)$ at each
integer $t+2ah$ for $a\in\mathcal L_p(t)$. With separation
$W_*$ one has at least $cK_* X/T$ starts if the sets exclude
$R$, and at least $cK_*$ in general, where along with the
row requirement both means satisfy
$$
      g_{i,p}(t)\ge c\left(H_0(t)+H_1(t)+
            \max_{a\in\mathcal L_p(t)}\|Y_{a,0}(t)\|
                     +\|Y_{R,0}(t-d)\|\right).
                                                               \tag{34}
$$
An empty maximum is zero. All prescriptions are allowed
as in Programmed, including ones using the actual rows.
Here $H=h_0$, $D_0=M\lfloor X^{.8}\rfloor$ and $T=D_0H$.
The constant depends only on $\eta,\delta,b_0$. For any
larger spacing $W$ retain every $\lceil W/W_*\rceil$th
start, beginning with the first. This retains at least
$W_*/(2W)$ of the count, so the statement includes the
counts at spacing $\lfloor H/\sqrt{Z/B}\rfloor$ with
$K_*$ replaced by $m^2\sqrt{Z/B}$.

### Marking and a preliminary bound

For the joint assertion again use a contrary sequence on
all late cells. At a failing pair first keep a fixed positive
fraction of its failing primes with the same one of the three
failed count assertions, and retain a common cutoff and
narrow band as in §11. The failed assertion may depend on
the pair. The model and transport in §11 hold throughout
the sequence. Indeed they only use boundedness of the
quantities multiplied by $c$ and the sparse mark bound on
each residue in Fixed Count (2). For the two assertions
of this section mark as in [Programmed §2](paired-intact-programmed.md#2-the-high-cosine-model),
using **joint** successes of (34) with the row requirement.
Here the total length of marks for each prime is already
$o(m^2X/D_0)=o(N_p)$ by the proof of Programmed (3),
since $K_* W_*\le m^2H$. Thus all late failures have
trivial parity. Any failure retained with the assertion
of Theorem 2 is now impossible by the rest of §11.

Use the notation and tile $J$ of
[Programmed §3](paired-intact-programmed.md#3-a-bound-on-every-residue-class),
including the weighted mean $k_1=o(K_*)$ of the number
of marking intervals near $J$, the weights $\alpha(t)$,
the maximum residue sum $\mathcal L_*$ and exceptional
vertices $\mathcal B$. We use $R_p$ for the last row here
as in Programmed. At an unmarked source the second term
on the right of (33) is replaced by
$$
             o(1)(\mathcal A_p l_p(t)+P_p(t)),\qquad
 P_p(t)=\max_{a\in\mathcal L_p(t)}l_p(t+2ah)
           +l_p(t-d_p')+l_p(t-d_p'+2R_p h)
$$
where $d_p'=\lceil\log_2 N_p\rceil$. This follows by
Programmed (7) in case of signed failure, using the
real part $\Re(w_p(1-x_p))$ before bounding it below.
In case of deficient rows the argument of (33) applies
directly. The incident term and $2f_m$ in (33) remain.

Sum on a maximizing residue as in Programmed (9).
The bound for $[P_p]_s$ there uses the overlap hypothesis
and at most two destination residues from the shifts by
$d_p'$. The new incident terms cost at most
$(2(1-\rho)/\pi+o(1))\mathcal L_*$ by translation.
In either assertion one must handle the total weight of
the residue here. In the second assertion $J$ has length
comparable with $X$. To bound the local density use
**separately** every tile of length $200T$ centered within
$200T$ of $J$ or inside $J$, in either assertion, with
the same weight formula centered on that tile. Its residue
weight is $O(D)$. All these weights have negligible tails
at the ends of the middle three quarters of the scan
interval, and their weighted mark counts are $O(k_1)$
by comparison with $\alpha(t)$. On each tile Programmed
(10)–(12) still apply by the unmarked disjunction, since
those estimates use no further signed failure. As
$$
      .49 e^{-.001}>.32 e^{.001}+2(1-\rho)/\pi ,
$$
the maximum residue sum for each such weight is
$O(k_1+Df_m+X^{-90})$. Thus the density $\Delta$ of
Fixed Count (12) on $J$ enlarged by $200T$ is $O(f_m)$
since $k_1/D$ saves a power of $X$.

### The two local improvements in the presence of marks

Keep the spatial weights of Fixed Count §6 as used in §11,
with $\sigma=.005$ and the two-sided ordinary time weights
of §10. Write $J^{+b}$ for $J$ enlarged by $bT$ on each
side. First bound $\Delta(J^{+100})$ using the input
$\Delta(J^{+200})$ and $A=\lfloor m^{.1}\rfloor$, then
$\Delta(J)$ using $\Delta(J^{+100})$ and $A=3m$.
Only the second test of §10 is needed. We prove at either
application
$$
     D\Delta_{\rm out}\ll
                D\kappa^{-1}2^{-A}+k_1+X^{-80}.               \tag{35}
$$
All sites used including enlargements and prescribed
translations lie within the input interval since
$DH\le1.01T$, $2R_p h\le9T$ and the two margins are
$100T$. Constants can depend on $\eta,\delta,b_0,K$.

On every layer in the relevant range the mean number
over primes of marked sites in a fixed residue modulo
$H$ is $O(k_1+X^{-90})$ by Programmed (8) and $2W_*<H$.
The number of exceptional vertices $\mathcal B$ there
is also $O(k_1+X^{-90})$ by Programmed (10), since the
original weight is bounded below in $J^{+200}$. At a
single prime the first bound may be multiplied by $M$,
which still gives a polynomial. We take the following
further deletions on each reverse list $t=y-2rh$.

* Delete sources with any marked time among their $K$
  starts. This deletes only polynomially many rows.
* At each of the $K$ times require not only the local
  chords but also **all** the chords in $P_p$ to be
  $\le.4$ through $A$ further ordinary advances. The
  lags and prescriptions are those of that time, kept
  fixed during the advances.

The second deletion has relative cost among all $N_p$
rows at most
$$
                O\big((A+1)\Delta_{\rm in}
                             +m^{O(1)}/N_p\big).
$$
Indeed at a fixed time and advance, for each type of
shift the tested origins lie on one progression of step
$2h$, with multiplicity bounded by $b_0$ for the prescribed
rows and one for the others. For the prescribed rows apply
the overlap condition **before** adding the common advance.
The endpoints in $\mathcal B$ cost polynomially many
positions. Each remaining violation activates an $M$-site
block costing $\gg M$ in local energy by Programmed (11),
since both endpoints are outside $\mathcal B$. Use bounded
overlap and the input density, covering the relevant range
by a bounded number of density intervals. This gives
$O(D\Delta_{\rm in}/M)$ positions, as claimed. The loss
in (29) is negligible even after multiplication by
$O(A/\kappa)$ at the first step and, by (35), at the
second.

The same counting with a fixed threshold $\theta>0$
on a **forward** list gives
$$
 \Pr_r\{l_p(s+2rh)>\theta\}
       \ll_\theta \Delta_{\rm in}+m^{O(1)}/N_p
$$
for every tested source time $s$. Indeed discard the
polynomially many addresses incident to $\mathcal B$
and use Programmed (11) on the remaining violations,
as in the forward estimate after (29). Thus (27b) holds
at the first application by the preliminary $O(f_m)$
bound and at the second by (35). Use $f'=0$.
On surviving windows all extra terms in (34)
are $O(2^{-A})$. Thus (28) follows on all but two times
by §§8–9 and signed failure there.

We justify the extra error in (35) from (31) in detail.
In the receiving sum, first omit from the angular lower
bound every edge with an endpoint in $\mathcal B$, or
with either endpoint a vertex where the incident pair
cannot be combined because its preceding source is marked
for that prime. Charge a bounded direct error $O_K(1)$
per such edge. These errors total $O_K(k_1+X^{-90})$
in the receiving brackets by the layer counts and
translations, **after** dividing by $\kappa$, since
the upper bound in (29) applies separately to the error.
The criterion depends only on the receiving site and prime.

For the remaining edges of initial length $>\theta$,
both endpoint blocks have the active energy lower bound
of Programmed (11). Use (21) on these edges and the direct
$C_K l_p$ error on shorter ones. On an active block extend
charges at a vertex only if its preceding source is
unmarked for that prime. There the two incident charges
can be replaced by the single product charge as in §7.
After the replacement extend this nonnegative product
charge to **all** vertices and primes of the block, then
use (22). In the resulting integral reverse the substitution
off the marks and bound the remaining integrals by $O_K(1)$
per exception. Thus no count of prime hits at a marked
vertex multiplies the error. The active mass bound and
the treatment of small chords are unchanged. Consequently
(31) and then (32) hold with the extra additive error
$O_K(k_1+X^{-90})$. This proves (35).

In particular $D\Delta(J)=o(M)$ since $K_*=o(M)$.
This gives exactly the energy bound needed in place of Programmed (13) in
[Programmed §4](paired-intact-programmed.md#4-locating-the-large-chords).
An energy cost $\gg M$ on an enlargement with center
in $J$ is impossible. The counts of boxes and of exceptional vertices in
that section use $k_1=o(K_*)$ and
$(2W_*+1)k_1=o(m^2 H)$. The argument choosing the first
vertex after a run of small mean change still applies
because $K_*=o(M/B)$ and $K_*H=o(T)$. Averaging the
incidences of nonzero aligned boxes then gives
$o(K_*m/M)=o(n_*)$ boxes and $o(m^2 Hm/M)=o(H)$
exceptional vertices in them.

### Programming three consecutive starts

Suppose Programmed (14) fails. Use its §4 to obtain the
vertex $y_*$, prime $p$, index set $\mathcal J$ of size
$n=o(n_*)$ and offset interval $\mathcal I$ satisfying
Programmed (15). For any fixed signed weights $c_j$ on
the even subset $\mathcal S\subset\mathcal J$ with
$\sum|c_j|=1$ we can choose a **single** $s$ with
$s,s+1,s+2\in\mathcal I$ such that
$$
 \sum_{j\in\mathcal S}c_j\Im w_p(y_*+jh+s+v)>.1
                                   \qquad(v=0,1,2).           \tag{36}
$$
Use the prime assignment of [Centered §§2–6](paired-intact-centered.md#2-the-contribution-of-one-assigned-prime).
We explain the changes since the same offset must work three
times, and an unintended hit in one of the first two slots
disappears from later tails.

Take the free interval of length at least $\exp(.099m)$
as in Centered §1 and reserve the last two offsets of its
first half. Keep $Q=m\sqrt{n_*}=mZ/(Bn_*)$, $D'=\lceil B\rceil$,
the small-prime congruence and the coefficients $A_{i,u,v,a}$
of Centered §2. Use **three** designated labels per column,
indexed by $d=(j,b)$, $j\in\mathcal S$, $1\le b\le3$,
$$
          z_d=z_{j,1,0,b},\qquad A_d=A_{j,1,0,b}\asymp Z.
$$
Their small-prime products are respectively $1,1/2,2/3$
and all the designated signs are positive. Form $g_{id}$
as in Centered §2 excluding $z_d$. For the linear contribution
$f_{ikd}$ at time $k=0,1,2$ use the formula for $f_{ij}$
there with $z_j$ replaced by $z_d$, keeping $k<a\le D'$
and multiplying by $2^k$. The omitted terms are precisely
the departing slots. Thus $|f_{ikd}|\ll g_{id}$ and the
bounds of Centered (3)–(4) hold, using one pool
$\mathcal Q_d$ per designated label with weights $|c_i|$.

Write $\bar r_d=\mathbb E_{\mathcal Q_d}q^{-1}$,
$\beta_{ik}=\sum_d\mathbb E_{\mathcal Q_d} f_{ikd}/(A_d\bar r_d)$
and $\sigma_i=\operatorname{sgn} c_i$, taking either sign
at zero. Solve
$$
       2^k\sum_{b=k+1}^3\alpha_{i,b}+\beta_{ik}
                         \equiv\sigma_i/4\pmod1
                         \qquad(k=2,1,0)
$$
in this order in $[0,1)$, since each new coefficient is
a nonzero integer. Use the independent lifts $\lambda_d$
of mean one from Centered (5), preserving all congruences.
Take its fractional assignments $t_{qd}$, replacing its
designated column by $d$. There is still spare mass at
each prime since $3nB/Z=o(1)$. Use
$$
 \begin{aligned}
 L_{ik}(t)&=\sum_{q,d=(j,b)} t_{qd}
             (f_{ikd}(q)+\mathbf1_{i=j,\ b>k}2^k A_d/q),\\
 G_i(t)&=\sum_{q,d=(j,b)} t_{qd}
             (g_{id}(q)+\mathbf1_{i=j} Z/q).
 \end{aligned}
$$
In Centered (6)–(7) the intended term is now
$2^k\sum_{b>k}\lambda_{i,b}$. The variance of the rest
about $\beta_{ik}$ is still $O(nm^2/Q^2)=o(1)$.

Apply the vertex argument of Centered §4 with at most
$7n$ constraints preserving the $3n$ forms $L_{ik}$,
the $n$ forms $G_i$ and the $3n$ masses $\sum_q t_{qd}$.
Thus at most $7n$ primes require independent rounding.
Centered (8)–(10) follow with the same orders. Indeed
the weighted variance after rounding still costs
$O(nZ^2m/Q^3+Z/Q)=o(1)$, summing over three times
and using the three preserved masses per column in the
designated terms. The number of used primes is
$O(n Q/Z)=o(m/B)$. Centered (11) holds since every
designated incidence has weight at most $Z/q$.
Consequently the weighted expected absolute error bounds
of Centered §5 apply at all three times, increasing constants
by at most the sum of $2^k$ over those times. In particular
the neglected slots and nonlinear errors still cost $o(1)$.

Use **one** exceptional event per column for all three times.
In Centered (12) keep the same $2D'$ residues and in (13)
replace $z_a'$ by $4x2^{-L-a}$ at the initial slots.
This constant factor does not change the limiting bound
or the reciprocal-square estimate for larger primes.
Thus the exceptional probability per column is at most
$.041+.181+o(1)$. Off that event use the Lipschitz
bound and sum the three absolute errors, with unconditional
weighted expectation $o(1)$. We obtain
$$
 \mathbb E\sum_i |c_i|\min_{0\le k\le2}
             \sigma_i\Im w_p(y_*+ih+s+k)
                  \ge 1-2(.041+.181)-o(1)>.54 .
$$
This proves (36) on a single offset.

### Producing joint successes

Use [Programmed §6](paired-intact-programmed.md#6-turning-a-large-chord-into-many-successes)
to partition the choices of $r$ into $O(n)$ intervals
of constant $\mathcal S$ after deleting $O(n)$ rows.
On each interval apply (36) with its fixed normalized
coefficients. Thus the signed estimate there, including
the uniform Taylor expansion of that section, holds at all
three times
$$
                 t+v=y_*+s-2rh+v,\qquad 0\le v\le2 .
$$
The three normalizing sums are $2^v\tau_s$. The local
chords at $t+v,t+h+v$ are smaller than $2^{-3m}$
by Programmed (15), since the indices $-2r,1-2r$
were excluded from $\mathcal J$.

Discard intervals shorter than $N/m^7$, at a loss of
$O(nN/m^7)=o(\kappa N)$. In each remaining interval take
the selector (23) on the reverse list with $y=y_*+s$,
centered there. Its sign is $+1$ since $\Xi=1$.
This retains $(1+o(1))\kappa N$ rows in total. The
three-time proof in §9 now gives the individual count
at one of the three times for every retained choice of
$r$. Only those three times need the small chord assumption.
Here (27b) holds even without deleting rows. In the array
of Programmed (15) all angles are uniformly $o(1)$
through the three selected offsets. The source and all
its forward addresses lie in this array, so every
$|y_0|=o(1)$ at each of the three times.

Delete sources violating the bound
for prescribed endpoints in Programmed §6 at **any**
of the three times. There are $O_{b_0}(HK_*)=o(\kappa N)$
deletions by the box count and bounded multiplicity there,
summing over the three fixed offsets. Thus (34) holds
at all three remaining times by the Taylor estimate
and we obtain $\gg\kappa N$ distinct joint successes,
since the offset range is shorter than $2h$. This is
impossible by the bound $|B_p|=o(m^2X/D_0)=o(\kappa N)$
from the marking step. This proves Programmed
(14) in the present setting.

Finally apply [Programmed §7](paired-intact-programmed.md#7-the-last-row-and-the-two-counts).
For its first assertion the last-row starts again have
a positive fraction satisfying (2) by the argument at
the end of §11. This rules out that type of failure.
Consequently any remaining late failures throughout
all cells must be of the second type. The consecutive-cell
rational approximation there forces rationality, in
which case all discrepancies and gains eventually vanish
and all rows pass (2). This rules out the last type of
failure and proves Theorem 3.
