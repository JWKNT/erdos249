# A fixed discrete margin at many separated starts

We obtain the $1.101/N$ margin of [Discrete](paired-intact-discrete.md)
at many starts for at least **3% of the legal primes** at each
cutoff. At least **0.5%** work through a change of cutoff.
Both results include a fixed linear comparison for both
references and for prescribed individual rows **including the
last one**. These are estimates for the intact odd pairing at
frequency one. The margin is multiplied by an indicator of
nonzero discrepancy. The proof does not show that the
indicator is ever one.

We locate a vertex where the complete phase changes by half
a turn for many prime steps simultaneously. This happens in
the proof by contradiction unless we already have a long
interval of uniformly small changes. We then use the two
neighbors at each prime step. An exact relation between
two consecutive omitted tails makes a common set of favorable
primes possible even at two cutoffs.

## 1. The trial and the bounds

Use [Programmed §1](paired-intact-programmed.md#1-the-count),
including its strict pairs, cell of scales with first
scale $X$, interval $I$, legal prime steps $h=pH$ and
prescriptions $\mathcal L_p(t)\subset[N,R]$ with multiplicity
bound $b_0$. Recall
$$
 m=\lfloor\log_2 X\rfloor+1,\quad B=\ln m,\quad M=m^3,\quad
 P=m/10,\quad H=2\prod_{q\le P}q,\quad Z=m e^{\sqrt B/4}
$$
with products over primes. For a scale $x$ in the cell put
$N=\lfloor x^{.8}\rfloor$, $R=2N-1$, $d=\lceil\log_2N\rceil$
and $L=\lfloor\log_2(x/Z)\rfloor$. Use gap $F$ and
$$
 \begin{gathered}
 V(z)=\sum_{\substack{1<a<z,\ a\mid z\\(z/a,H)=1}}\varphi(a),
 \quad Z_k(t)=\sum_{a=1}^k 2^{-a}\Delta_F V(t+a),\quad
 D_k(t)=\Delta_h Z_k(t),\\
 A_{r,i}(t)=D_L(t+2rh)-D_m(t+ih),\qquad
 Y_{r,i}(t)=D_\infty(t+2rh)-D_\infty(t+ih),\\
 H_i(t)=\mathbb E_r\|Y_{r,i}(t)\|,\qquad
 \chi_p(t)=\mathbf1_{\{H_0(t)+H_1(t)>0\}},\\
 g_{i,p}(t)=\mathbb E_r
  [\cos(2\pi(A_{r,i}-Y_{r,i}))-\cos(2\pi A_{r,i})],\\
 C_p(t)=H_0(t)+H_1(t)+\max_{a\in\mathcal L_p(t)}
            \|Y_{a,0}(t)\|+\|Y_{R,0}(t-d)\|.
 \end{gathered}
$$
Here $\Delta_a f(t)=f(t+a)-f(t)$, $\|\cdot\|$ denotes
distance from the nearest integer, empty maxima are zero
and $\mathbb E_r$ is the uniform mean on $N\le r\le R$.

**Theorem.** Fix $0<\delta,\xi<1$ and $b_0$. There is
$c=c(\delta,\xi,b_0)>0$ such that in arbitrarily late cells
at least a $1-\delta$ fraction of the retained strict pairs
have the following property on **each** interval of length
at least $\xi M$ in $[M,2M]$.

* For each short cutoff attained in the cell, at least $.030$
  of the legal primes in the interval work at every scale
  with that cutoff.
* At least $.005$ of the legal primes in the interval work
  throughout the entire cell.

A prime works at a scale if, for every allowed prescription,
there are at least $cM/B$ starts in $I$ separated by at least
$H$ satisfying
$$
       \boxed{\displaystyle
       g_{i,p}(t)\ \ge\ \frac{1.101}{N}\chi_p(t)+c\,C_p(t)
                           \qquad (i=0,1).}                    \tag{1}
$$
The starts may depend on the prime, scale and prescription.
The [rational checks](experiments/paired_intact_prime_margin.py)
verify the numerical constants in §§3 and 5.
As in Programmed, rationality gives $\chi_p=0$ and
$C_p=g_{i,p}=0$ throughout every sufficiently late trial.
Irrationality would imply $\chi_p=1$ everywhere.

## 2. Testing two neighbors of an arbitrary point

Put $e(z)=\exp(2\pi\mathrm i z)$ and
$w_L=e(Z_L-Z_\infty)$. Fix $y\in I$ and draw a uniform
legal prime from any subinterval of $[M,2M]$ of length at
least $\xi'M$, for fixed $\xi'>0$. For each sign $\sigma$
give a union $\mathcal D_\sigma$ of a bounded number of arcs
of total length $a$ in turns. With $\mu=1/(16\ln 2)$,
$$
 \Pr\{w_L(y+\sigma pH)\in\mathcal D_\sigma
                    \text{ for at least one }\sigma=\pm1\}
            \ \ge\ 2a\mu(1-6\mu)-o(1).                       \tag{2}
$$
This is uniform in the arc endpoints and the data. One may
also move $y$ by any fixed bounded amount, or change $L$
by one, whether or not the second cutoff occurs in the cell.

### The labels and their prime moments

We specify the changes to the
[prime step estimate §§1–3](paired-intact-steps-primes.md#1-the-variable-prime-and-its-active-divisors).
At one sign our labels are
$$
     C_{v,j}+\sigma pH,\qquad C_{v,j}=y+vF+L+1+j,
                         \qquad v=0,1,\quad j\ge0 .
$$
Use the active primes $P<\ell\le P\exp(\sqrt B/4)2^{-j}$
at this label, with a hit meaning divisibility. The slope
$\sigma H$ is invertible modulo $\ell$. Discard primes
$\ell\le m B^5$ and any dividing an active intercept or any
nonzero difference or sum of active intercepts. Opposite
signs use the sums. All required differences for one
sign are nonzero since $F\gg m$ and $j=O(\sqrt B)$.
These exclusions cost $o(1)$ in both model mass and hit
probability by §2 there, since the product of the nonzero
integers used has logarithm $O(Bm)$. Distinct surviving
labels at the same prime occupy distinct reduced residues
of $p$.

Use the angles
$$
 \theta_{v,j,\ell}=(-1)^v 2^{-L-1-j}C_{v,j}
         \prod_{\substack{q\le P\\q\mid C_{v,j}}}(1-1/q)\big/\ell
$$
with the product over primes. Adding $\sigma pH$ preserves
the product, and the change in the prefactor costs $o(1)$.
The signs follow by expanding the negative tail of
$\Delta_F V$. The bounds of §1 there apply with no
fixed hits and with a smaller movement of each intercept.
In particular on the event of one or two hits at a sign,
up to a set of probability $o(1)$,
$$
            w_L(y+\sigma pH)=e\Big(\sum_{\rm hits}\theta\Big)+o(1).
$$
The nonlinear product correction for these hits costs
$O(Z/P^2)=o(1)$. There is no condition on the opposite
sign. The contribution from any one fixed initial slot
is $o(1)$ in probability, since the probability of any
active hit there, including discarded primes, is
$O(1/\sqrt B)$ and the inactive contribution is $o(1)$
in mean. These estimates include both signs
and any fixed number of adjacent times or cutoffs.

At each sign the model measure of angles with mass
$1/(\ell-1)$ per label converges to $\mu$ times Haar measure.
This is the same signed sum as in
[the prime step estimate §2](paired-intact-steps-primes.md#2-resolving-collisions-and-first-moments),
with two sites per slot instead of four. In particular the
total mass is half of $2(1/4)^2/\ln2$, and the signed weights
in the [nonconstant Fourier estimates](paired-poisson.md#4-the-poisson-exponent-and-cancellation)
still have magnitudes between $\gg1/B$ and $O(1)$ after
removing $x2^{-L-1-j}/\ell$. The expected count of hits
against any bounded label test agrees with this measure
up to $o(1)$ by [Bombieri–Vinogradov](https://kskedlaya.org/18.785/bombieri.pdf)
at both interval endpoints, exactly as there. There are
$O(\sqrt B)$ labels per prime and all moduli are
$m^{1+o(1)}$. In the cited version with von Mangoldt
weights, prime powers of exponent at least two contribute
at most $m^{5/2+o(1)}=o(M)$ in total over the labels
by the trivial count. On primes the remaining weights
satisfy $\ln p/\ln M=1+O(1/B)$ uniformly. For distinct primes $\ell,\ell'$ the joint
hit probability is at most
$(6+o(1))/((\ell-1)(\ell'-1))$ by the interval
Brun–Titchmarsh estimate (3) there, also across the two
signs. We take these moments before deleting the
$O(m^2/B)$ illegal primes, which cost $o(1)$ in (2).

### Counting one or two hits

At each sign let $b_j$ indicate that a realized hit angle
belongs to the target, and $b_{jk}$ that the sum of two
hit angles belongs. Here $j,k$ enumerate hits, and we
shrink the target slightly to cover the phase errors.
Put
$$
       R_\sigma=\sum_j b_j-
              \sum_{j<k}(b_j+b_k)(1-b_{jk}/2).
$$
This is at most one. It can be positive only with one or
two hits of that sign, their total in the target, and at
least one individual hit in the target. In fact at three
or more hits every $b_j$ is deducted at least once. Thus
a lower bound for the indicator of the union of the two
successful label events is
$$
          R_++R_--\sum_{j\text{ on }+,\,k\text{ on }-} b_j b_k.
$$
Indeed if both terms are positive we subtract at least
one. As in [the two-hit inequality](paired-intact-steps-primes.md#3-a-two-hit-inequality-for-a-fixed-arc)
each sign contributes in expectation at least
$\mu a-3\mu^2(2a-a^2)-o(1)$, since a single uniform
angle and its sum with an independent uniform angle are
independent. The mixed cost is at most $6\mu^2a^2+o(1)$.
These estimates use nonnegative pair costs. The bounds
are uniform by compactness of the endpoints and the null
boundaries under product Haar measure, so the shrinkage may
tend to zero. Summing and allowing for the $o(1)$ probability
of phase errors proves (2).

## 3. Finding a sparse set of large changes

We use the proof of [Programmed §§2–4](paired-intact-programmed.md#2-the-high-cosine-model)
with a modification to pay for the entire discrete
term. Write $K=\lfloor M/B\rfloor$, $T=MH\lfloor X^{.8}\rfloor$.
Assume failure and take $c_m\downarrow0$ on the tail of
cells as in Programmed. At each failing pair choose the
failing assertion and prime interval. For the first assertion
also choose the failing cutoff. Subdivide this interval
into 200 equal bands. In at least one band a proportion at least
$.970$ for the first assertion or $.995$ for the second
of the legal primes fail. Use all those failing primes
as $\mathcal P$, fixing one failing scale and prescription
per prime. Partition endpoints can be assigned to either
neighbor. We have $|\mathcal P|\gg_\xi K$ and
$\max pN_p/\min pN_p\le1.01$ by the width of a band
and the relative width of a cell. There is no further
restriction on the primes in this set.

Take a maximal $H$-separated set of successful starts at
each prime. Their intervals of radius $H$ cover every success.
There are $o(K)$ intervals per prime, with union $B_p$ of
size $o(KH)=o(N_p)$. Off this union the witnessing reference
has actual cosine at least $\rho-o(1)$, since the extra
$1.101/N_p$ tends to zero. The common model with trivial
parity, Programmed (4)–(6), applies also with both possible
cutoffs. Indeed in the proof of
[Fixed Count §2](paired-intact-fixed-count.md#the-model-on-the-full-progression)
bin any offending positive fraction by $L$ as well as row
count. This still gives $M^{1-o(1)}$ primes in the chosen
bin. After the first mean-square assertion there the
argument uses the complete field on the entire family.
In filling individual classes use each prime's own cutoff
in the remote mean and its omission estimate. None of
the transport relations involves $L$. Thus each prime
retains its own cutoff $L_p$. In particular $x_p(t)$
is the ratio $U(t+h)/U(t)$ for a single field $U$ of units,
$l_p(t)=|1-x_p(t)|$, $x_p(t+1)=x_p(t)^2$, and
$$
   w_p(t)=w_{L_p}(t+h)/w_{L_p}(t),\qquad
   e(Y_{r,i}(t))=x_p(t+2rh)/x_p(t+ih).
$$
Each mark now meets at most three points per residue modulo
$H$ and at most three consecutive boxes of length $H$.
Use $J$ equal to the middle half of $I$, and $I'$ equal
to the middle three quarters. In the notation of Programmed
§3, $k_1=o(K)$. All marked contributions there still
cost $o(K)$ on each residue, including (10).

### Clipping before summation

Let $b=1.101$, $d_p=l_p^2/2$, $u(t)=\min(1,|1-w_{L_p}(t)|)$,
and define
$$
 \begin{aligned}
 R_p^*(t)&=\Re(w_p(t)(1-x_p(t))),\\
 B_p^*(t)&=(d_p(t)-b)_+,\qquad f(l)=l+(l^2/2-b)_+,\\
 E_p^*(t)&=(u(t)+u(t+h))f(l_p(t)).
 \end{aligned}
$$
Let $\mathcal A_p$ average over $t+2rh$ in the chosen trial.
Programmed (7) now gives
$$
 \mathcal A_p B_p^*(t)
    \le \mathcal A_p E_p^*(t)+2\mathbf1_{B_p}(t)
    +o(1)(\mathcal A_p l_p(t)+l_p(t)+l_p(t+h)+P_p(t)),           \tag{3}
$$
where $P_p$ is the sum of endpoint charges there.
Indeed the unmarked upper estimate on $\mathcal A_p R_p^*$
before replacing $R_p^*$ by $d_p-E_p$ now has an extra
$b/N_p$. Put $\tau_b(u)=u-\min(b,u_+)$. Then
$\sum_j\tau_b(u_j)\le(\sum_j u_j-b)_+$, and
$\tau_b(R_p^*)\ge B_p^*-E_p^*$ as in
[Discrete §4](paired-intact-discrete.md#4-clipping-before-changing-the-row-count).
This gives (3) on every unmarked start. On marks use
$B_p^*\le2$. There is no change of row count here.

### Combining residues over ordinary time

Use the brackets $[\,\cdot\,]_s$ of Programmed §3 with
$\alpha(t)=\exp(-\operatorname{dist}(t,J)/(10^4T))$ on $I'$.
Put $q=.9999$. For each residue $s\bmod H$ define
$$
    \langle f\rangle_s=\sum_{v=0}^{m^2} q^v [f]_{s+v}.
$$
Maximize $\langle l_p\rangle_s$ over $s$, calling this
maximum $W$, and omit the subscript at a maximizing $s$.
Then every $[l_p]_{s'}\le W$. The total cost of the charged
endpoints in (3) is $O_{b_0}(W+X^{-90})$ by the same
translation and multiplicity argument as in Programmed (9),
since $\sum q^v\le10^4$. Each remote displacement is at
most $9T$ and preserves the residue. Taking brackets gives
$$
  \langle B_p^*\rangle
         \le e^{.002}\langle E_p^*\rangle+o(W)+o(K).          \tag{4}
$$
We claim
$$
 \begin{aligned}
 \langle B_p^*\rangle&\ge .179 W-o(K),\\
 \langle E_p^*\rangle&\le .151(W+\langle B_p^*\rangle)
                                                  +o(W)+o(K).
 \end{aligned}                                                  \tag{5}
$$

For the first line apply the
[ordinary doubling inequality](paired-intact-discrete.md#lower-bound-from-ordinary-doubling)
to each $x_p(t)$ with $t\equiv s\bmod H$. Its finite sum
through $m^2$ has error $O(q^{m^2})$ per initial site.
When we sum over $t$ and change variables to $t+v$,
the weight ratio differs from one by $O(m^2/T)$.
For both sides this costs $o(K)$ since $W\ll X/H$,
$m^2X/(TH)=o(1)$, $B_p^*\le l_p$,
the end strips have exponentially small weight, and
$Xq^{m^2}=o(1)$.

For the second line we give the changes to
[the upper bound there](paired-intact-discrete.md#upper-bound-from-the-true-omission).
At each residue in the bracket translate the second endpoint
of $E_p^*$ to its own site at weight cost $1+o(1)$. The
integrand becomes
$$
       u(t)\big(f(l_p(t))+f(l_p(t-h))\big).
$$
Use the exceptional set $\mathcal B$ and active blocks of
Programmed §3 for a fixed small threshold $\theta$. On
active blocks the incident sum equals
$f(|U(t+h)-U(t-h)|)+o(1)$ when $t-h\notin B_p$, by the
pointwise disjunction Programmed (6). The remaining marked
sites cost $o(K)$. The weighted size of the active blocks
is $O_\theta(W+X^{-90})$ by Programmed (11). Thus we
can use the local omission bound
[Simultaneous (6)](paired-intact-simultaneous.md#4-a-local-bound-against-arbitrary-neighbors)
with this continuous $f$ and reverse the replacement.
Apply that bound separately in each cutoff class occupying
a positive limiting fraction of $\mathcal P$, passing to a
subsequence for the two proportions. A class of vanishing
proportion costs $o(1)$ per active site after restoring
the full normalization.
This gives a factor below $.151/2$ on the unweighted
incident sum, whose bracket over all sites is at most
$(2+o(1))(W+\langle B_p^*\rangle)+o(K)$.
On inactive blocks large chords have an endpoint in
$\mathcal B$, costing $o(K)$ by Programmed (10). Chords
of size at most $\theta$ cost $O(\theta W)+o(K)$ by
advancing $\lfloor\log_2(1/(4\theta))\rfloor$ ordinary
steps in each residue as in Programmed (12) and using
$[l_p]_{s'}\le W$ at the destination. The sum of the
coefficients $q^v$ is bounded independently of $\theta$.
Letting $\theta$ decrease proves the second line of (5).

Since
$$
       \frac{.151 e^{.002}}{1-.151 e^{.002}}<.179 ,
$$
(4) and (5) give $W=o(K)$. Thus the conclusion of Programmed
(13) holds with $K=\lfloor M/B\rfloor$. In the interior of $J$ with padding
$2T$ we can now use both implications of Programmed §4.
Writing $A(y)=\mathbb E_{p\in\mathcal P}l_p(y)$ and
$\tau=10^{-5}$, these give
$$
 A(y)>\tau\ \Longrightarrow\ y\in\mathcal B,\qquad
 l_p(y)>.01\ \Longrightarrow\ \max(A(y),A(y+h))>\tau .
                                                               \tag{6}
$$
Indeed there are only $o(K)$ boxes of length $H$ meeting
$\mathcal B$ in $J$, whereas any fixed positive fraction
of the prime steps leads to $\gg K$ distinct boxes. The
cost in Programmed (11) is of order at least $M$, which
still contradicts $W=o(K)$.

## 4. Two edges at the last large change

We claim that throughout the middle three fifths of $J$
we have $l_p(z)\le .1$ for all retained primes. Suppose
there is a violation on a subsequence. By (6) a nearby
vertex has $A>\tau$. To its right lies an interval of
length $50T$ with no such vertex, still with padding
$50T$ in $J$. Indeed there are only $o(K)$ exceptional
boxes, and $KT=o(X)$. Take $y$ to be the last vertex
with $A(y)>\tau$ before that interval. By (6) no $l_p$
exceeds $.01$ for $y<z\le y+30T$. The centered arguments
double without wrapping. Consequently
$$
      l_p(z)\ll2^{-T}\qquad(y<z\le y+20T,\ p\in\mathcal P).
$$
For any two retained primes, the two paths from $y-v$
to $y-v+(p+p')H$ give
$$
 x_p(y-v)x_{p'}(y-v+pH)=x_{p'}(y-v)x_p(y-v+p'H).
$$
For $v=0,1$ the second factors are $1+O(2^{-T})$.
At $v=0$ the first factors have squares $1+O(2^{-T})$
and their mean distance from one is above $\tau$. Thus
for both $v$ we have
$$
     x_p(y-v)=x_v^*+O(2^{-T}),\qquad
          x_0^*=-1,\quad x_1^*\in\{\mathrm i,-\mathrm i\},     \tag{7}
$$
with a common sign by the path identity.

Take the boxes centered at $y+aH$. For all but $o(K)$
retained primes, every box of nonzero index $jp$ with
$|j|\le2K+4$ is free of exceptional vertices. Each exceptional nonzero index in this range
has $O(1)$ prime divisors of size $\ge M$. Hence all edges
at $y+jh-v$, $v=0,1$, $-2K-2\le j\le-2$ are exponentially
quiet by doubling for $H/4$ steps. So are all the needed
edges to the right by the preceding estimate.

For the incoming edge we also have
$$
                x_p(y-h-v)=\overline{x_v^*}+O(2^{-H/5})
                                   \qquad(v=0,1).              \tag{8}
$$
To see this, compare $A_-=y-h-v$ to $A_+=y+h-v$. Choose
$q\in\mathcal P$, $q\ne p$, for which the boxes of indices
$q-p,2q-p$ are free of exceptional vertices. Only $o(K)$ choices are forbidden.
The first two positive $q$ steps from $A_-$ are exponentially
quiet by (6) and doubling through $H/4$, since their
endpoint boxes avoid $\mathcal B$. Now
$2q-p>0$, so the next two $p$ steps are quiet by the right
interval. This reaches exactly $A_++2qH$, also accessible
from $A_+$ by two quiet $q$ steps. Therefore the values at
$A_-,A_+$ agree to $O(2^{-H/5})$, proving (8).

## 5. The simultaneous arc

For the assertion across the cell take $L$ to be its
smaller cutoff, or its only cutoff if there is just one. At either sign put
$$
             z_\sigma=\frac{w_{L+1}(y-1+\sigma h)}
                                  {w_{L+1}(y-1)}=e^{\mathrm i\theta}.
$$
For the outgoing edge ($\sigma=+$) use its left endpoint
$y-v$ as receiver, and for the incoming one ($\sigma=-$)
use $y-h-v$. In the latter case both the omission ratio and
the complete ratio are conjugated by (8) relative to their
orientation from $y-v$. Thus the same real formula applies
with $z_-$.

At cutoff $L$ take $v=0$. At cutoff $L+1$ take $v=1$.
By shifting the summation index in the **real tail**,
$Z_{L+1}(y-1)-Z_\infty(y-1)$ is half of
$Z_L(y)-Z_\infty(y)$, so $w_{L+1}(y-1)^2=w_L(y)$. Therefore the two respective
receiver contributions $R_p^*$ are, up to exponentially small
errors,
$$
             2\cos(2\theta),\qquad
             \sqrt2\cos(\theta\mp\pi/4),                     \tag{9}
$$
where the upper sign is for $x_1^*=\mathrm i$. No replacement
of an arbitrary fixed rotation is used. Reflect $\theta$
if necessary. Both expressions exceed $b'=1.102$ on the arc
$$
 \pi/4-\arccos(b'/\sqrt2)<\theta<\tfrac12\arccos(b'/2).
$$
The normalized length is $a>.06136$. In fact the maximum
common value in (9) is $\sqrt7/2$, attained when
$\cos\theta-\sin\theta=1/2$ in $(0,\pi/4)$.
Indeed the two expressions are $2(\cos\theta-\sin\theta)
(\cos\theta+\sin\theta)$ and $\cos\theta+\sin\theta$,
and the squares of the two factors in parentheses sum
to two. By (2) the proportion of
legal primes in the chosen band with one neighbor in the displayed arc is
at least
$$
           2\mu a(1-6\mu)-o(1)>.00507-o(1).
$$
With (2) applied at $y-1$ and cutoff $L+1$, this favorable
set thus meets the retained family even after its $o(K)$
further exclusions.

For the single-cutoff assertion take its own $L$ in (9).
The test $v=0$ is unchanged. At $v=1$ for this same cutoff,
the second expression has an arbitrary extra rotation
independent of $p$ and of the sign, up to $o(1)$ outside
$o(K)$ primes. Indeed
$$
  \frac{w_L(y-1+\sigma h)}{w_L(y-1)}
     =z_\sigma\,
         e(2^{-L-1}\Delta_F V(y+L))\,
         e(-2^{-L-1}\Delta_F V(y+L+\sigma h)).
$$
The last factor is $1+o(1)$ in probability by the single
slot estimate in §2 (active probability $O(B^{-1/2})$).
For $a_0=\arccos(b'/2)/\pi$, $a_1=\arccos(b'/\sqrt2)/\pi$,
the first good set consists of two antipodal arcs of length
$a_0/2$ each. The second is one arc of length $a_1$ with
$a_0/2<a_1<1/2-a_0/2$. Their union has length
$\ge a_0/2+a_1>.3727$ regardless of the extra rotation.
Hence (2) gives $>.0308-o(1)$, again sufficient.

## 6. Recovering the starts

Use a retained prime just selected, at its fixed failed scale
and prescription. Let $z$ be its selected receiver with the
appropriate $v$ for that scale. Set $t=z-2rh$,
$N\le r<N+K$. At every other receiver the edge is exponentially
quiet. Indeed its column index is $2(r'-r)$ or $-1+2(r'-r)$,
which avoids both $0,-1$ for $r'\ne r$, and fits the negative
range or the quiet right interval. As in [Moving §5](paired-intact-moving.md#5-placing-the-change-near-the-first-row),
discard a source if $l_p$ exceeds $2^{-H/5}$ at any of
$$
        t,\quad t+h,\quad t+2ah\ (a\in\mathcal L_p(t)),\quad
                      t-d,\quad t-d+2Rh.
$$
Such a chord would reach
$.01$ within $H/3$ steps and be covered by $o(K)$ exceptional
boxes or their step translates with the indicated enlargement.
All addresses use at most two fixed residues modulo $h$,
and the prescriptions have bounded preimage multiplicity.
This costs $o(K)$ sources.

For each surviving start the reference ratios are
$1+O(2^{-H/5})$ and only the selected receiver has a
nonnegligible discrepancy. By Programmed (4)–(5) the
reference tail rotates this contribution by $O(1/B)$
turns. Summing over the rows gives, for both references,
$$
  N g_{i,p}(t)= R_p^*(z)+O(1/B+N2^{-H/5})\ge 1.102-o(1),
  \qquad N C_p(t)\ll 1+N2^{-H/5}.
$$
Thus $(1-o(1))K$
starts spaced by $2h$ satisfy (1) with the contrary coefficient
$c_m$, a contradiction. This proves Programmed (14) on every
late failure. The second assertion of its §7 now forces
rationality by overlap, and in that case the gains, $\chi_p$
and charges all vanish eventually. Failure is impossible.

The two cutoffs use adjacent receiver times. This proves a
common **prime** conclusion across the cutoff change, without
requiring a common start for those two tests.
