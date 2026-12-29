# A simultaneous factor 2.45 from the two neighboring references

At every legal gap and step one bounded weight gives at least
**$2.45$ times each discrepancy** in the corresponding signed
gain. It uses only the two finite measured cosine means on the
scan and the prescribed taper. The original odd pairing,
frequency one and all rows are unchanged.

The proof uses the omitted law on fixed fractions of a row
interval. Small gains on a sufficiently large neighborhood
force countably many possible complete directions in limiting
blocks. This removes the continuous part of the omitted law
from late remote means. Matching the remaining directions
between the two parities then controls the discrepancy.

The discrepancy can still be zero. This does not establish
irrationality.

## 1. Statement

Use the [intact trial](paired-intact-routes.md#1-result-at-the-original-cutoffs)
and the notation of [Adaptive Pair §1](paired-intact-adaptive-pair.md#1-statement).
At sufficiently large scale $X$ take any strict gap $G$ and
legal step $h$. Write $c(x)=\cos(2\pi x)$, $e(x)=\exp(2\pi\mathrm i x)$
and $\rho=\exp(-1/(8\ln2))$. With the uniform row mean over
$N\le r<2N$, put for $i=0,1$
$$
 \begin{aligned}
 A_i(t,r)&=D_L(t+2rh)-D_m(t+ih),\\
 Y_i(t,r)&=D_\infty(t+2rh)-D_\infty(t+ih),\qquad U_i=A_i-Y_i,\\
 C_i(t)&=\mathbb E_r c(A_i),\qquad
 g_i(t)=\mathbb E_r c(U_i)-C_i(t),\qquad
 \widehat g_i(t)=\rho-C_i(t),\\
 H_i(t)&=\mathbb E_r\|Y_i\|,\qquad V_i(t)=\mathbb E_r(1-c(Y_i)).
 \end{aligned}
$$
Here $\|\cdot\|$ is circular distance to zero in turns.
For a nonempty subinterval $I_0$ of the consecutive scan $I$
take $R_0=\operatorname{dist}(I_0,\mathbb Z\setminus I)$,
$T=Nh$ and a sufficiently large fixed absolute $C_{\rm tap}$.
Use
$$
 \lambda(t)=\exp(-\operatorname{dist}(t,I_0)/(C_{\rm tap} T)),
 \quad\bar F=\frac{\sum_I\lambda F}{\sum_I\lambda},
 \quad [F]_\omega=\frac{\overline{\omega F}}{\bar\omega},
 \quad\mathcal B=\frac{T e^{-R_0/(C_{\rm tap} T)}}{\sum_I\lambda}.
$$

**Theorem.** There is a weight $1\le\omega\le K_*$ for an
absolute constant $K_*$, determined by the lists $C_0,C_1$
and the taper, such that
$$
          \boxed{[g_i]_\omega\ge2.45\,\bar H_i-O(\mathcal B)
                         \qquad(i=0,1).}                       \tag{1}
$$
The bound holds also with denominator one. The central
plateau $I_0=[2.557X,2.633X]\cap\mathbb Z$ permits dropping
the boundary cost at unbounded scales simultaneously over
all legal trials. Section 7 gives variants for changed inputs
and for cosine loss.

Write $F_{(\theta)}=\theta F_0+(1-\theta)F_1$ and
$s=\max(\theta,1-\theta)$, $q=1-s$ for $0\le\theta\le1$.
Call a reference of weight $s$ dominant. Define
$$
 \begin{aligned}
 E_\theta&=\{t\in I:t<\max I,\ \widehat g_{(\theta)}(t)>.60298\},
   & q_\theta&=\overline{\mathbf1_{E_\theta}},\\
 \ell(t)&=\|D_\infty(t+h)-D_\infty(t)\| .
 \end{aligned}
$$
The main estimate is that for every fixed $\epsilon>0$
$$
 \begin{array}{ll}
 \bar H_0\le C(q_\theta+\mathcal B),&s\ge.543,\\
 \bar H_0\le C_\epsilon(q_\theta+\mathcal B)+\epsilon\bar\ell,
                                                &s\le.543 .
 \end{array}                                                    \tag{2}
$$
The constants are uniform in the mixtures. Keeping the last
term small independently of $C_\epsilon$ will be important.

## 2. Angular tests

For a random complex unit $Z$ let $B_j=\mathbb E Z^{2^j}$.
For fixed unit directions $x,y$ consider the projections
$$
       P_j=\Re\big(\overline{B_j}(s x^{2^j}+q y^{2^j})\big).
$$
Use $\operatorname{dist}(x,y)$ for the distance in turns
between directions.

### Two times

Suppose $s\ge.543$ and $P_0,P_1\ge a=.23$. Then
$\Re(\overline{B_0}x)$ is bounded below by an absolute
positive constant. Rotate so $x=1$ and reflect so that
$y=c_0+\mathrm i g$ with $g\ge0$. Suppose
$\mu=\mathbb E Z=u+\mathrm i v$ has $u\le0$. Necessarily
$qg>0$ and
$$
                   v\ge\frac{a+(s+qc_0)|u|}{qg}.
$$
Put $D=s+q\bar y^2$, $H=|D|$, $K=\Re D$. Then
$H^2=1-4sqg^2$, $K=1-2qg^2$, so $1>H\ge|c_0|$ and
$K\ge H^2$. We can assume $H>0$ by the second projection.
Since $|\mathbb E Z^2-\mu^2|\le1-|\mu|^2$,
$$
 P_1\le H(1-|\mu|^2)+\Re(D\mu^2)
       \le H-\left(\sqrt{H+K}\,v-\sqrt{H-K}\,|u|\right)^2 .
$$
Moreover $(s+qc_0)/(qg)\ge(1-|c_0|)/g\ge\sqrt{(H-K)/(H+K)}$
since $K\ge H|c_0|$. Consequently
$$
 \begin{aligned}
 P_1&\le H-\frac{a^2(H+K)}{q^2g^2}\\
    &=H-4(s/q)a^2\frac H{1-H}-2(s-q)a^2/q\\
    &\le (1-2a\sqrt{s/q})_+^2-2(s-q)a^2/q < a .
 \end{aligned}
$$
The last upper bound decreases in $s$ and is below $a$ at
$.543$. This contradiction proves positivity, uniform by
compactness of the laws and parameters.

For $s\le.543$, $P_j\ge.23$ implies that the same projection
with equal weights is above $.156$. Indeed the original
projection is $2q$ times the equal one plus $s-q$ times the
dominant one, and $2q\cdot.156+s-q\le.228584$.

### Three times with equal weights

If the equal projections at $j=0,1,2$ are all at least $b$,
then
$$
 \begin{array}{c|c}
   b & \operatorname{dist}(x,y)\\ \hline
   .156 & <7/17\\
   .171 & <.4
 \end{array}                                                    \tag{3}
$$
To prove both assertions take $d=\operatorname{dist}(x,y)$,
$u=\cos(\pi d)$, and rotate $Z$ by the inverse of the
shorter bisector. The antipodal case is impossible by the
first projection. Writing $R$ for the real part of the
rotated sample, the three values are
$$
 u\mathbb E R,\qquad
 (2u^2-1)\mathbb E(2R^2-1),\qquad
 (1-8u^2+8u^4)\mathbb E(1-8R^2(1-R^2)).
$$
A counterexample has $b\le u\le.274$ or $b\le u\le.31$
respectively. Write $r=|R|$. The last two tests imply
$$
 Q=\mathbb E r^2\le q_*(u)=\frac{1-b/(1-2u^2)}2,\qquad
 \mathbb E[r^2(1-r^2)]\le t_*(u)=\frac{1-b/(1-8u^2+8u^4)}8 .
$$
Under the probability reweighted by $(1-r^2)/(1-Q)$ the
mean of $r$ is at most $v=\sqrt{t_*(u)/(1-Q)}$. Apply Jensen
to $r/(1+r)$ there and use $r=r^2+(1-r^2)r/(1+r)$ to obtain
$\mathbb E r\le (Q+v)/(1+v)$. Both $q_*,t_*$ decrease.
On each interval $[l,w]$ in the following partitions the
[verifier](experiments/paired_charge.py) checks
$$
 b>wq_*(l),\qquad
 (b-wq_*(l))^2(1-q_*(l))>t_*(l)(w-b)^2 .
$$
The cuts for $.156$ are $.156,.25,.27,.273,.274$. For
$.171$ take steps of $.02$ up to $.31$, clipping the last
step. Thus $u\mathbb E R<b$, a contradiction.

If the first test in (3) holds at every advance, the possible
initial signed differences form a countable set. In fact the
distances $d_j$ evolve by $d_{j+1}=\min(2d_j,1-2d_j)$.
If $d_j\in[.4,7/17)$ then $d_{j+3}=8d_j-3\in[.2,5/17)$,
which must be below $1/4$ or $d_{j+4}>7/17$. Hence
$d_{j+4}-.4=16(d_j-.4)$, forcing $d_j=.4$ by iteration.
If all distances are below $.4$, once a distance is at
least $1/4$ it must stay above $1/4$ since a drop into
$(.2,.25]$ gives a forbidden next value. Expansion by
$d\mapsto1-2d$ forces $1/3$ at that point. A distance
remaining below $1/4$ forever is zero. These alternatives
give countability, and a positive distance can never
merge to zero because the only other preimage is $1/2$.

### Four times

For any $1/2\le s\le1$ we have
$$
      P_0,P_1,P_2,P_3\ge.2777
            \quad\Longrightarrow\quad
       \Re(\overline{B_0}x)>.171 .                             \tag{4}
$$
Use the four-time method of [Adaptive Pair §2](paired-intact-adaptive-pair.md).
For every $s$ and $0\le d\le1/2$ there are
$\lambda_0,\ldots,\lambda_3\ge0$ summing to one and $v\ge0$
such that for every $w$ in turns
$$
 \sum_{j=0}^3\lambda_j
      \big(s c(2^jw)+q c(2^j(w-d))\big)+v(.171-c(w))<.2776 .
$$
Rotate and reflect as needed so $x=1$, $y=e(d)$. Integrate
with $e(w)=Z$ to obtain (4).

The [table](experiments/paired_charge.csv) has 259 rectangles
with endpoints in $s$ in units $1/512$, endpoints in $d$
in units $1/1024$, then the four $\lambda_j$ and $v$ in
units $10^{-5}$. At both endpoints in $s$ the
[verifier](experiments/paired_charge.py) checks all vertices
in $(w,d)$ at spacing $1/1024$. Successive linear interpolation
costs at most
$$
       5\left((2-s)\sum_j4^j\lambda_j+v\right)/1024^2
$$
by the separate second derivative bounds. The expression
is affine in $s$. Cosine bounds use the degree-24 upper
Taylor polynomial with a lower bound for $\pi$ on the folded
interval, shifting by half a turn to bound $-c(w)$. At scale
$10^8$ the integer sums have absolute value at most
$8\cdot512\cdot10^5(10^8+1)<2^{62}$. The verifier checks
coverage and gives an upper bound below $.277584$ including
interpolation.

## 3. Two chains of directions

Consider two doubly infinite chains of complex units
$(x_l)_{l\in\mathbb Z}$ and $(x'_l)_{l\in\mathbb Z}$. For each
parity $i=0,1$ take the moments $B_{i,j}$ of one probability
on the circle at powers $2^j$. Suppose for each edge $(x,y)$
at indices $l,l+1$ in either chain, with $i=l\bmod 2$, that
$$
    \Re\big(\overline{B_{i,j}}(sx^{2^j}+qy^{2^j})\big)
             \ge A=.2777\qquad(j\ge0).                         \tag{5}
$$
We claim $\operatorname{dist}(x_0,x'_0)<1/4$.

Indeed (4) on every four successive times gives individual
projections above $.171$ at all sites as first endpoints.
For any two directions of the same parity in the union of
the chains, average their individual bounds. By (3) their
distance stays below $.4$. Thus it is eventually zero or
$1/3$. If the distinguished distance starts at least $1/4$
it equals $1/3$ forever.

Take a subsequential limit along ordinary advances, retaining
both chains and the corresponding pushforwards of both laws
under squaring. Use diagonal compactness for the countably
many indices. The limit still satisfies (5) and all distances
of a given parity now belong to $\{0,1/3\}$. Hence at each
parity all directions belong to one cube-root coset. There
are at most two since three would sum to zero, contradicting
positive individual projections. At parity zero there are
two by the distinguished distance.

### Two directions against two

If parity one also has two directions, the edges from even
to odd index give a bipartite graph with two vertices on
each side and no isolated vertex, hence a perfect matching.
Average (5) over the two matched edges. Writing $u,v$ for
the missing third directions at the two parities gives
$$
       -\tfrac12\Re\big(\overline{B_{0,j}}
                    (s u^{2^j}+q v^{2^j})\big)\ge A
$$
since squaring permutes the cube roots. But for every unit
$w$ the numbers $X_j=-\Re w^{2^j}$ satisfy
$X_{j+1}=1-2X_j^2$. Averaging and using Cauchy gives
$K^{-1}\sum_{j<K}X_j\le1/2+O(1/K)$. Applying this under the
remote law bounds the average of the left side by
$1/4+O(1/K)$, a contradiction.

### Two directions against one

Consider the parity where the dominant site has two
directions. Both must be paired with the singleton. Divide by
the missing third cube-root direction, so the dominant
directions are $e(\pm1/3)$ and the singleton is a unit $x$.
The same description persists at each advance with $x$ squaring.
Write $\mu=-u+iv$ for the corresponding rotated remote mean.
At successive times these are power-of-two moments of a
single probability.

Taking the lesser of the projections at the two edges gives
$$
   A\le (s/2-q\Re x)u+qv\Im x-\sqrt3\,s|v|/2,
                    \qquad A>1/4 .                            \tag{6}
$$
We must have $u>0$ at every advance. Indeed if $u\le0$,
the unexpanded expression on the right is at most
$(q-s/2)|\mu|\le1/4$ since $-u+\sqrt3|v|\ge|\mu|$.
The next value of $u$ is at most $1-2u^2$ by Cauchy, so
$0<u<1/\sqrt2$.

We claim $\Re x<0$ at every time. Suppose otherwise. If
$q>\sqrt3 s/2$, then (6) gives
$$
         A\le s/(2\sqrt2)+q-\sqrt3 s/2<1/4 ,
$$
by $s\ge1/2$. If $q\le\sqrt3 s/2$, (6) gives $A\le su/2$.
At the next time (6) gives $u'\ge A/(s/2+q)$, hence
$$
 \frac{s u}{2}\le\frac s2\sqrt{\frac{1-A/(1-s/2)}2}
             \le\frac14 .
$$
Indeed $A>1/4$ and $s^2(3-2s)\le2-s$ on $[0,1]$.
This contradiction proves the claim.

A unit with all successive real parts negative under
squaring is one of the two nontrivial cube roots. Indeed
each turn distance lies in $(1/4,1/2)$ so the distance
iterates by $r\mapsto1-2r$, forcing $r=1/3$.
Therefore one of the two dominant directions coincides
with $x$. Write $X$ for its projection onto the remote
mean and $Y$ for the projection of the other direction.
The two edge tests give $X\ge A$ and $qX+sY\ge A$.
But $X+Y=u$, so
$$
                s u\ge A+(s-q)X\ge 2sA .
$$
This forces $u>1/2$ at all advances, impossible since
$u'\le1-2u^2$. This proves the claim.

## 4. From the full rows to late remote moments

Put
$$
 z(t)=e(D_\infty(t)),\quad f(t)=e(D_L(t)),\quad
 W(t)=f(t)\overline{z(t)},\quad b(t)=\mathbb E_r f(t+2rh).
$$
We use the following facts from [Poisson §§1,5](paired-poisson.md)
and [Threshold (4)](paired-intact-threshold.md).

* $z(t+1)=z(t)^2$ exactly. Uniformly in the start,
  $C_i(t)=\Re(\overline{b(t)}z(t+ih))+o(1)$ and
  $\widehat g_i(t)=g_i(t)+o(1)$.
* For every fixed $j\ge0$, $b(t+j)$ equals the row mean
  of $f(t+2rh)^{2^j}$ up to $o(1)$ by the entering-slot
  bound. On any consecutive portion of fixed positive
  fractional length the $W(t+2rh)$ have limiting law
  $\rho\delta_1+(1-\rho)\mathrm{Haar}$.
* Sliding the window gives $|b(t+2kh)-b(t)|\le2|k|/N$.

Fix $\delta=10^{-6}$. The [verifier](experiments/paired_charge.py)
checks
$$
                a=\rho-.60298-2\delta>.2778\rho>.23 .
$$
For an integer $K$ call a start $t$ good if all
$t+lh+j$, $|l|\le K$, $0\le j\le K$ are before the final
start in the scan and avoid $E_\theta$. Call it very good
if in addition at most a fraction $1/K$ of its remote
starts $t+2rh$ fail goodness. Work away from boundary
strips of width $O(T)$ whenever a translate is needed.
For each fixed $K$ these strips can have absolute implied
constant at all sufficiently large scales.

Consider a sequence with $K\to\infty$, $X\to\infty$ and
$t,t'=t+2kh$ very good, $|k|\le\delta N$, with initial
distance $\operatorname{dist}(z(t),z(t'))\ge1/4$. Pass to
limits with the dominant index $i$ fixed, weights convergent,
and staying in one of the two ranges in (2). In this section
write $s,q$ also for their limits. Orient $e_*=(1-2i)h$,
so that the neighboring site of the dominant reference
at $u$ is $u+e_*$ and the physical start is $u-ih$.

Take limiting directions on the chains of sites
$$
                  t+le_*,\qquad t'+le_*,\qquad l\in\mathbb Z .
$$
For $d=0,1$ take limits $b_{d,j}$ of
$b(t+de_*-ih+j)$ at every ordinary advance $j\ge0$. Such
limits exist along a joint subsequence by compactness.
By sliding, for each fixed $l$ of parity $d$ we may use
these same means on both chains, at cost at most $2\delta$
in the limit. Thus at every edge $(x,y)$ starting at $l$,
$$
     \Re\big(\overline{b_{d,j}}(sx^{2^j}+qy^{2^j})\big)
                   \ge a\qquad(j\ge0).                         \tag{7}
$$
The $b_{d,j}$ are moments of a single law for each parity
by the entering-slot bound.

### Removing the continuous part of the omitted law

We claim there is a probability $\nu_d$ for each parity with
$$
         b_{d,j}=\rho\int x^{2^j}\,d\nu_d(x)+o_{j\to\infty}(1).
                                                                  \tag{8}
$$
To see this, split the row window at $t+de_*-ih$ into a
fixed number $J$ of equal blocks, omitting at most $J$
rows, with $a-2/J>.23$. Within a block use
$v=t+de_*-ih+2rh$. Take the limiting joint law of
$(z(v),z(v+e_*),W(v))$ and limits of $b(v_0-ih+j)$ for the
first site $v_0$ of the block and all fixed $j\ge0$.
Again the latter limits are moments of a single probability.
Very goodness at $t$ supplies all fixed translated tests at
$v-ih+j$ except on a vanishing fraction of rows. Sliding
costs at most $2/J$ within the block. Hence every supported
pair of directions satisfies (7) with these block means and
threshold $a-2/J$, simultaneously at all fixed $j$.

For $s\ge.543$ the first part of §2 puts all supported first
directions raised to $2^j$ in a common arc of length
$\le1/2-\sigma$ at each $j$, for some $\sigma>0$.
For $s\le.543$ the equal projection exceeds $.156$ at every
advance. Thus (3) allows only countably many signed differences.
For each fixed difference the mixed direction at time $j$
is $x^{2^j}$ times a common factor of modulus at most one.
This gives the same arc assertion within each such class.

The arc assertion permits only finitely many first directions
in a class. Indeed partition the circle into a fixed number
of arcs of length below $\sigma$ at any late time $j$. Two
points ending in the same arc must halve their distance
at each backward step, since their preceding distance is
at most $1/2-\sigma$, excluding the other inverse branch.
Thus each final arc accounts for an initial set of diameter
at most $2^{-j}\sigma$. Letting $j$ grow proves finiteness.

Consequently $z(v)$ has countable support in the limiting
block law. The restriction of the $W(v)$ marginal to $W\ne1$
is absolutely continuous, and remains so after restriction
to each value of $z(v)$. By Riemann–Lebesgue the moments of
$zW$ on $W\ne1$ tend to zero at powers $2^j$, summing over
the possible $z$ by absolute summability of their masses.
The atom has mass $\rho$ on each block. Average the conditional
laws of $z$ given $W=1$ over the blocks to obtain $\nu_d$.
Since $f=zW$, the entering-slot bound gives (8). No independence
between the complete and omitted phases has been used.

### The two distinguished directions

Let $d_j$ be the limiting distance between the two directions
at index zero after $j$ ordinary advances. There are only
finitely many $j$ with $d_j\ge1/4$. Otherwise pass to a
limit along those advances, retaining both chains and the
pushforwards of the two laws $\nu_d$ under the corresponding
powers. By (8), after dividing (7) by $\rho$, the limiting
chains satisfy (5) at every advance since $a/\rho>.2778$.
The distinguished distance is at least $1/4$, contradicting
§3. It follows that $d_j$ eventually vanishes by doubling.

For $s\ge.543$ this is impossible. The two distinguished
directions are both first endpoints at parity zero. By (7)
and the two-time test they have positive projection onto
the same mean at each advance. Thus they cannot become
antipodal, as required for merging from $d_0\ge1/4$.

For $s\le.543$ let $\ell_j,\ell'_j$ be the limits of
$\ell(t+j),\ell(t'+j)$. At least one of $\ell_0,\ell'_0$
is positive. Otherwise both references at each physical
start $t,t'$ would coincide at all times. Equation (7) for
these physical starts would then give positive projections
of both distinguished directions onto the same mean, again
excluding merging. Each of the two adjacent distances stays
below $7/17$ by (7) and (3), so the positive one never
vanishes. Its sum over all advances is infinite, since a
summable distance would eventually stay below $1/4$ and
double there.

## 5. Counting the exceptional starts

Return to finite scale. For all $|k|\le\delta N$ put
$t'=t+2kh$ and $d_j=\operatorname{dist}(z(t+j),z(t'+j))$.
In the range $s\ge.543$, §4 implies there is a fixed $K$
such that $t,t'$ very good forces $d_0<1/4$ at all sufficiently
large scales. In the range $s\le.543$, fix any $M_*>0$.
There is a fixed $K$ such that if $t,t'$ are very good and
$d_0\ge1/4$ then for some $1\le L\le K$
$$
 \sum_{j<L}\big(\ell(t+j)+\ell(t'+j)\big)
           \ge M_*\sum_{j<L}\mathbf1_{d_j\ge1/4}.              \tag{9}
$$
Indeed failure of either assertion would permit a sequence as
in §4. For the second one, at every fixed $L$ the limiting
left sum would be at most $M_*$ times the limiting count
on the right by closedness of $d_j\ge1/4$. This contradicts
the infinite sum and finite count just proved.

The normalized taper mass of starts failing goodness is
$O_K(q_\theta+\mathcal B)$ by translating and taking a union
bound. A translate by $O(T)$ changes the taper by at most
a fixed factor away from the ends, and strips of width
$O(T)$ cost $O(\mathcal B)$. Failure of very goodness has
the same bound by translating and averaging over the remote
rows, then using the threshold $1/K$.

For each fixed $k$ in range this controls the mass with
$d_0\ge1/4$ when $s\ge.543$. For $s\le.543$, scan forward
in ordinary time. At each first uncovered large distance
$d_0\ge1/4$ with both starts very good, select an interval
as in (9) and skip that whole interval. The selected intervals
are disjoint and the taper varies by a factor tending to one
within each. Translated by $2kh$ they remain disjoint.
The remaining large distances cost $O_K(q_\theta+\mathcal B)$.
Thus for either range
$$
      \overline{\mathbf1_{d_0\ge1/4}}\le
             O_K(q_\theta+\mathcal B)+O(\bar\ell/M_*),
$$
with the last term omitted for $s\ge.543$. Its implied
constant is independent of $K,M_*$.

Since $d_0\le d_1/2+\mathbf1_{d_0\ge1/4}/2$, a unit translation
of the taper gives the same bound for $\bar d_0$. Express
every row $r$ as a sum of $O(1/\delta)$ such $k$, translating
by $O(T)$ and using the triangle inequality. Average over
$r$. The resulting coefficient of $\bar\ell$ can be made
arbitrarily small by increasing $M_*$ since $\delta$ was
fixed independently. This proves (2).

## 6. Choosing a common weight

We give the construction for the main result and two variants
at once. Use $F_i=H_i$ or $V_i$ as in the table. Each row
gives a separate weight with
$[g_i]_\omega\ge\gamma\bar F_i-O(\mathcal B)$ for $i=0,1$.

| Comparison | $F_i$ | $\gamma$ | $a_*$ | $b_*$ | $p_*$ | $c_*$ |
| --- | --- | --- | --- | --- | --- | --- |
| Original | $H_i$ | 2.451 | 5.13 | .6575 | .2455 | .60298 |
| Split over two starts | $H_i$ | 2.191 | 5.13 | .6575 | .224 | .4915 |
| Cosine loss | $V_i$ | .6303 | 1 | .3527 | .955 | .60298 |

Put $d_i=\bar g_i-\gamma\bar F_i$. Up to $O(\mathcal B)$ we have
$$
       d_0\ge-C_0\bar H_0,\qquad
       d_1\ge c_0\bar\ell-C_0\bar H_0                          \tag{10}
$$
for some $c_0>0$. Indeed $|g_0|,V_0\le2\pi H_0$, and
[Adaptive (8)](paired-intact-adaptive-weight.md) gives
$$
 |g_1-\rho(1-c(\ell))|\le2\pi H_0+o(1)\ell,\qquad
 H_1\le H_0+\ell,\qquad |V_1-(1-c(\ell))|\le2\pi H_0 ,
$$
where the last inequality is also the chord bound.
The doubling estimate there is
$\overline{1-c(\ell)}\ge3.39\bar\ell-O(\mathcal B)$.
Use $3.39\rho>2.451$ for $H_i$ and $\rho>.6303$ for $V_i$.

For the mass
$$
      Q=\overline{\mathbf1_{(\widehat g_0+\widehat g_1)/2>.6255}}
$$
we have $\bar H_0+\bar\ell\ll Q+\mathcal B$ by Adaptive (2)
and $\ell\le H_0+H_1$. Conversely $Q\ll\bar H_0+\bar\ell$
by uniform proxy accuracy and $|g_i|\le 2\pi H_i$.
Set
$$
          q_c=\min_{s\le.543}q_\theta,\qquad
          q_d=\min_{s\ge.543}q_\theta .
$$
Only finitely many different events occur on the scan.
By (10) and (2), both $d_i$ are at least $-Cq_d$ up to
boundary costs. Moreover $d_1\ge c_1 Q-C_1\bar H_0-O(\mathcal B)$
for $c_1>0$. Inserting the second bound of (2) with sufficiently
small $\epsilon$ and using $\bar\ell\ll Q+\mathcal B$ gives,
with $b=c_1/2$ and some fixed larger $C$,
$$
        d_0\ge-Cq_c-.1bQ,\qquad d_1\ge-Cq_c+bQ
$$
up to the boundary costs.

### Larger discrepancies

We also have at all sufficiently large scales
$$
                  \bar g_i\ge a_*\bar F_i-b_*+.0002 .
$$
For $H_i$ this is [Adaptive §2](paired-intact-adaptive-weight.md)
at each reference separately, as used in
[Adaptive Pair §3](paired-intact-adaptive-pair.md). The
doubling-invariant limiting law and its omission marginal
are valid at each fixed reference. For $V_i$ this is Adaptive
Pair (12). Thus by $|\widehat g_i-g_i|<10^{-5}$ eventually,
we have $\widehat P_i\ge\bar F_i$ and $D_i\le d_i+O(\mathcal B)$
for the finite quantities given by
$$
 \begin{aligned}
   \widehat P_i&=(\overline{\widehat g_i}+b_*-.0001)/a_*,\\
   D_0&=\max\{-Cq_d,-Cq_c-.1bQ,(a_*-\gamma)\widehat P_0-b_*\},\\
   D_1&=\max\{-Cq_d,-Cq_c+bQ,(a_*-\gamma)\widehat P_1-b_*\}.
 \end{aligned}
$$
For every mixture $D_{(\theta)}\ge-Cq_\theta$. In the
central range both weights are at least $.457$, so the
combined $Q$ terms are nonnegative.

### The finite rule

Take $\alpha_t=0$ except in the split variant. There take
$\alpha_t$ from Adaptive Pair §5 as detailed below. In all
cases $\alpha_{\max I}=0$. Set
$$
 \begin{aligned}
 h_i(t)&=(1-\alpha_t)\widehat g_i(t)+\alpha_t\widehat g_i(t+1),\\
 R_{i,\theta}&=\overline{\mathbf1_{E_\theta}
                      (h_i-\gamma\widehat P_i-.0001)} .
 \end{aligned}
$$
Suppress the successor term at the final start. On $E_\theta$
we have $h_{(\theta)}>c_*$ by definition for the unsplit
weights and by §7 for the split weight.

The convex hull of $D$ and all $D+4000C R_{\cdot,\theta}$
contains a vector with both coordinates nonnegative.
Indeed for any probability mixture $\theta$, if
$\widehat P_{(\theta)}\ge p_*$ then the first vector works
since $(a_*-\gamma)p_*>b_*$. Otherwise
$$
    R_{(\theta),\theta}
         \ge (c_*-\gamma p_*-.0001)q_\theta\ge.0005 q_\theta ,
$$
so the augmented vector works. The [verifier](experiments/paired_charge.py)
checks the arithmetic for each row of the table. There are
only finitely many different vectors. Separation from the
nonnegative quadrant would contradict this mixture test.

Take a successful finite convex combination, for instance
one maximizing the smaller coordinate. With $b_\theta$ its
masses on the augmented vectors, put
$$
 B_t=4000C\sum_\theta b_\theta\mathbf1_{E_\theta}(t),\qquad
 \omega(t)=1+(1-\alpha_t)B_t+
       \frac{\lambda(t-1)}{\lambda(t)}\alpha_{t-1} B_{t-1},
$$
omitting the last summand at the initial start.
Then $\bar\omega=1+\bar B$ since $B_{\max I}=0$, and
$1\le\omega\le K_*$ for a fixed $K_*$. Reindexing gives
$$
      \overline{(\omega-1)(g_i-\gamma\bar F_i)}
             \ge4000C\sum_\theta b_\theta R_{i,\theta}.
$$
The proxy error is paid only on the boosted events.
Adding $d_i$ and using the chosen convex combination gives
both asserted inequalities with the same weight for each row
of the table. Either normalization follows from boundedness
and $\omega\ge1$.

## 7. Changed inputs and cosine loss

Use the marked trials and admissibility condition of
[Adaptive Pair §1](paired-intact-adaptive-pair.md#1-statement)
with $m_R(t)=|\mathbb E_r e(A_i-R_t)|$. For the original
weight in (1), either both $[g_i]_\omega>.27$ or every
sequence of marked trials satisfies $[m_R]_\omega\le.8346$.
This is the positive-weight dichotomy of Adaptive Pair §4.
Also with this same weight, for the absolute matched
differences $D_{i,K}$ of Adaptive Pair §7 at each fixed
$K\ge100000$,
$$
              [g_i]_\omega\ge.5351\,\overline{D_{i,K}}
                                          -O_K(\mathcal B).
$$
Indeed $\overline{D_{i,K}}\le4.58\bar H_i$ there and
$4.58\cdot.5351<2.451$.

For the split weight $\omega'$ and every admissible sequence,
$$
       [g_i]_{\omega'}\ge2.19\,\bar H_i-O(\mathcal B),\qquad
       [m_R]_{\omega'}\le.8346+o(1).
$$
For completeness, take $u=.8346$, $b=.82876$, $L_*=4.331$
and, before the final start,
$$
  x_t=\frac{L_*-\max_i(2C_i(t)+C_i(t+1))}{3.75},\qquad
  \alpha_t=\begin{cases}
     0 & x_t\le u,\\
     (x_t-u)/(3(x_t-b)) & x_t>u .
  \end{cases}
$$
Then $0\le\alpha_t<1/3$. Adaptive Pair §§4–5 give
$m_R(t)\le x_t$ and $2m_R(t)+m_R(t+1)\le3b$, so
$(1-\alpha_t)m_R(t)+\alpha_t m_R(t+1)\le u$. The original
unboosted mean is at most $b+o(1)$ by the latter two-time
bound. Reindexing proves the split modulus claim, including
the unmarked cases of Adaptive Pair §6.

To finish the split comparison, put $a=.60298$, $d=.4915$.
If $t\in E_\theta$ and $\alpha_t>0$, the two-time proxy
mixture with proportions $2/3,1/3$ is at least
$\rho-L_*/3+1.25x_t$. Consequently $h_{(\theta)}(t)>d$
follows from
$$
    (a-d)(x-b)-(x-u)(a-.83498+L_*/3-1.25x)>0 .
$$
The verifier checks its negative discriminant. For
$\alpha_t=0$ the same claim is immediate.

Finally the cosine loss weight $\omega_V$ gives
$$
             [g_i]_{\omega_V}\ge.630\,\bar V_i-O(\mathcal B)
                       \qquad(i=0,1).
$$
The weights here can differ from each other and from the
sum weight of Adaptive (1).

For the endpoint assertions, under irrationality
[Weighted §6](paired-intact-weighted.md#6-absorbing-the-endpoints-on-an-unbounded-sequence-of-scales)
gives $\sum_I\lambda H_i\ge(1-1/N)/3$ on the central plateau
at unbounded scales simultaneously for every legal trial.
Also $\bar V_i\ge3.39\bar H_i-O(\mathcal B)$ by Weighted §3.
Thus the fixed slack in each stated coefficient absorbs
the boundary cost since $T e^{-R_0/(C_{\rm tap}T)}=o(1)$
there. Under rationality the intact gains and discrepancies
eventually vanish.
