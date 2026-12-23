# A cubic logarithm in the interval length

The distance and coefficient bounds (2)–(4) of [the nearly linear interval proof](near-linear-distance.md) hold under the weaker hypothesis
$$
 3\le B\le\lceil N/2\rceil,\qquad N\ge C K\log^3(2K)
 \tag{1}
$$
for a sufficiently large absolute $C$. In particular the least Euclidean error in predicting $T_{n+K}$ from $a_{n+1},\ldots,a_{n+K}$ on $B\le n\le N$ is $\asymp N^{3/2}/\sqrt K$. The case of $3K$ columns remains open for the lower bound.

We retain the notation and equation numbers of the linked proof, citing them below as “previous”. Put $J=\log(2K)$ and now take
$$
 Q=\lceil\sqrt{A K}\,J\rceil,\qquad L=\eta N/\log(2N),
$$
with a large absolute $A$ and the previous small $\eta$. Choose $C$ sufficiently large after $A$. We may assume $K$ sufficiently large by increasing $C$ for bounded $K$. As before let $W$ be a nonzero polynomial of degree $k\le K+1$, $R=W(E)a$ on $[B,N-1]$, $D>\sqrt K\,N^{-3/2}\|R\|_2$, and
$$
 w(x)=\log(|W(e(x))|/D),\qquad u=w_+,\qquad Y=4\log J.
$$
Our goal is $\int u\ll1$. The new ingredients are a shorter mean distance to enough samples, interpolation from both sides of a point, and localization around the peaks of $u$.

## 1. Inputs that persist

We have $L\gg \eta C KJ^2$ and $Q^2\log(2N)/N\ll A/C$ for large $K$, by monotonicity in $N$. For the set $\mathcal A$ of reduced fractions of squarefree denominator at most $Q$, the previous sampling inequality (10) gives
$$
 \sum_{\alpha\ {\rm good}}\frac{|W(e(\alpha))|^2}{q_\alpha^4}
 \ll D^2/K .
 \tag{2}
$$
Here $q_\alpha$ is the reduced denominator and “good” means $S(\alpha)\le L$ for the root sum in previous Section 1. Previous Sections 2–3 only need $N\ge Q^2$ and $Q^2\log(2N)/N$ sufficiently small to absorb the other frequencies in previous (11).

The count of omitted samples is needed only for $q_\alpha\le Q_0=\lfloor\sqrt K J^{1/4}\rfloor$. In that range the argument after previous (7) bounds it by $O(K+KQ_0^2 J/L)=O(K)$. All denominators used in previous Section 4 are at most $Q_0$, since $t\le J^{1/25}$. Thus
$$
 \int\min(u,Y)\ll1,\qquad \max u\ll K .
 \tag{3}
$$
For the second bound, $\max w\le\int w+k\log 2$ since each reflected root $\rho$ contributes $\log|e(x)-\rho|$ of mean zero and maximum at most $\log 2$. Also $\int u\le O(1)+O(1/Y)\max u$ by the first bound.

Previous Section 5.1 applies with $\log Q\ll J$, so there is an absolute $A_0$ such that
$$
 \mathcal G=\{x:S_Q(x)\le A_0 KJ\},\qquad
 \int_{\mathcal G^c}u\le\tfrac14\int u .
 \tag{4}
$$
The truncated sum is $S_Q(x)=\sum_\rho 1/\max(Q^{-2},|e(x)-\rho|)$ over the reflected roots with multiplicity. Here and in the sample counts below the constants are independent of fixed $A$ for sufficiently large $K$.

## 2. Finding samples on both sides

Use radii $\delta$ starting at $Q^{-2}$, doubling and capping the final radius at $1/8$. Let $\delta(x)$ be the first radius with at least $c\delta Q^2$ distinct points of $\mathcal A$ in **each** of the arcs
$$
 [x-\delta,x-\delta/2],\qquad [x+\delta/2,x+\delta]
$$
for a small absolute $c>0$. We claim this exists for every $x$ and
$$
 \int\delta(x)\,dx\ll J^2/Q^2 .
 \tag{5}
$$

First count all numerator grids of squarefree denominators $q\le Q$, allowing repeated fractions. In either moving arc the mean is $\asymp M=\delta Q^2$ by the elementary squarefree count in previous Section 5.2. The variance is
$$
 \ll \sum_{d,l\le Q}dl\sum_{j\ge1}\min\big(\delta^2,(j[d,l])^{-2}\big)
 \ll\delta\sum_{d,l\le Q}(d,l)\ll M J ,
$$
where $[d,l]$ is the least common multiple. Indeed the full grid contributes $d$ at frequencies divisible by $d$ and zero elsewhere. Apply Parseval and drop the squarefree conditions in the upper bound. The final sum uses $(d,l)\le\sum_{h\mid d,\,h\mid l}h$. Thus the count is at least $c_0 M$ outside measure $O(J/M)$ for some $c_0>0$.

Fix a large constant $H$ and small $c_1>0$. The arc contains a reduced fraction of denominator $\le H Q/M$ only on a set of measure $O(H^2/M)$ by a union bound. Otherwise the total multiplicity from reduced denominators below $c_1Q$ is $O(M/H+c_1 M)$. Indeed denominators in $[U,2U)$ give $O(1+\delta U^2)$ distinct points by separation, each of multiplicity at most $Q/U$. Sum over dyadic $U$ meeting $(H Q/M,c_1 Q)$. Choose $H,c_1$ so the loss is at most $c_0 M/2$. The remaining points have multiplicity at most $1/c_1$ and belong to $\mathcal A$. At the final fixed radius the full grids have counting error $O(Q)$ uniformly, and $H Q/M<1$, so the desired count holds everywhere. At any earlier radius $r$ we have $|\{\delta(x)>r\}|\ll J/(rQ^2)$ by the two arc estimates. Summing over $O(J)$ radii proves (5).

## 3. Interpolation with a second-order error

Fix $x\in\mathcal G$ and put $\delta=\delta(x)$. At least half the samples in each arc have $S_Q(\alpha)\le A_1 KJ^2$ for an absolute $A_1$. Indeed roots at distance above $4\pi\delta$ from $e(x)$ contribute at most $2S_Q(x)$ at each sample. There are $O(\delta S_Q(x))$ other roots, each contributing $O(Q^2 J)$ summed over all samples by previous (7). Divide by the count in each arc. Take $A>2A_1$ and $C$ large so $A_1 KJ^2<\min(Q^2,L)$. These samples are therefore good and have every root distance at least $Q^{-2}$.

Average uniformly over the retained samples separately in each arc. Combine the two averages with positive weights adding to one so that the mean signed displacement from $x$ is zero. Each resulting weight is $O(1/(\delta Q^2))$. Write $d_\rho(x)=|e(x)-\rho|$. We obtain
$$
 (u(x)-Y)_+\ll
 \frac{1}{\delta Q^2}\sum_{\substack{\alpha\ {\rm good}\\\|\alpha-x\|\le\delta}}
 (u(\alpha)-Y)_+
 +\sum_\rho \frac{\delta^2}{(\delta+d_\rho(x))^2} .
 \tag{6}
$$
For $d_\rho(x)>4\pi\delta$ the second derivative of $\log d_\rho$ on this neighborhood is $O(d_\rho(x)^{-2})$. Taylor's formula and the zero mean displacement give the stated error. For a closer root the loss in replacing its logarithm by the average is bounded above by the average of $\log^+(4\pi\delta/d_\rho(\alpha))$, which is $O(1)$. In fact for $r\ge Q^{-2}$ at most $O(rQ^2)$ samples have $d_\rho(\alpha)\le r$ by separation, and below that radius there are no retained samples. Integrate this count for $r=4\pi\delta e^{-t}$ over $t\ge0$ and use the weight bound. Summing the errors bounds $w(x)$ by the average of $w(\alpha)$ plus the stated root error. Taking positive parts after subtracting $Y$ proves (6).

The integral of the sample term in (6) is bounded. At each radius a given sample occurs on measure at most $2\delta$, so the total is
$$
 \ll \frac{J}{Q^2}\sum_{\alpha\ {\rm good}}(u(\alpha)-Y)_+
 \ll \frac{J}{Q^2}e^{-2Y}\frac{Q^4}{K}\ll1
 \tag{7}
$$
by (2).

## 4. Covering the peaks

We use the Poisson convolution $P_t$ at radius $e^{-t}$ and the sum $\nu$ of root measures of previous Section 5.1. The previous identity (13) implies, where $u(x)>0$ and $0<t\le1$,
$$
 u(x)=P_t w(x)+kt/2-\tfrac12\int_0^t P_s\nu(x)\,ds
 \le P_t u(x)+kt/2 .
 \tag{8}
$$
The identity holds pointwise off the boundary roots by continuity there.

Set $r(x)=\lambda u(x)/K$ for a fixed small $\lambda>0$ so that $r(x)\le1/100$ by (3). Call a point with $u(x)>Y$ dominant if $u(y)>2u(x)$ implies $\|x-y\|>r(y)$. Every point with $u(x)>Y$ lies within $2r(z)$ of a dominant $z$ with $u(z)\ge u(x)$. Indeed otherwise one can step to a point of more than twice the height at distance at most the new radius. This stops by boundedness, with total distance at most twice the last radius.

Select disjoint arcs $I_i$ centered at dominant $x_i$ with radii $r_i=r(x_i)$ by successively taking a remaining radius at least half the supremum and removing all intersecting arcs. The process is finite since the radii are bounded below by $\lambda Y/K$. Write $u_i=u(x_i)$. Each $x$ with $u(x)>Y$ is in some $7I_i$ and satisfies $u(x)\le2u_i$ for that $i$, by applying the selection to the arc of the preceding $z$. Here $7I_i$ denotes the concentric arc of seven times the radius.

We need
$$
 \sum_i r_i\big(u_i+P_{r_i}u(x_i)\big)\ll\int u .
 \tag{9}
$$
For $0<\gamma\le1$ the kernel at time $\gamma r_i$ is $O(\gamma r_i/((\gamma r_i)^2+\|x_i-y\|^2))$. In $P_{\gamma r_i}u(x_i)$ the part on $I_i$ is at most $O((\gamma r_i)^{-1}\int_{I_i}u)$. Outside $I_i$ the part with $u(y)\le2u_i$ is $O(\gamma u_i)$. For each remaining $y$, dominance gives $\|x_i-y\|>r(y)>2r_i$. Hence
$$
 \sum_{i:\,2u_i<u(y)}\frac{r_i^2}{\|x_i-y\|^2}
 \ll r(y)\int_{\|z-y\|\ge r(y)/2}\frac{dz}{\|z-y\|^2}\ll1
$$
for $r(y)>0$, by integrating over the disjoint $I_i$. Thus the high values outside the arcs contribute $O(\gamma\int u)$ to the sum weighted by $r_i$. Combining the three parts gives
$$
 \sum_i r_i P_{\gamma r_i}u(x_i)
 \ll \gamma^{-1}\int u+\gamma\sum_i r_i u_i .
$$
Use (8) at $t=\gamma r_i$ and $kr_i\le 2\lambda u_i$ with a sufficiently small fixed $\gamma$ to absorb the last term and bound $\sum_i r_i u_i$. Then use $\gamma=1$ to prove (9).

## 5. The integrated root error

Fix a small constant $\epsilon>0$. On $\mathcal G$ with $u(x)>Y$ choose the first index $i$ as in Section 4. Where $\delta(x)>\epsilon r_i$, use $u(x)\le 2u_i\ll_\epsilon K\delta(x)$, whose integral is $O_\epsilon(1)$ by (5). Else apply (6). For each root the integrated error on this part of $7I_i$ is at most
$$
 \int_{7I_i}\frac{(\epsilon r_i)^2}{(\epsilon r_i+d_\rho(x))^2}\,dx
 \ll \epsilon r_i\frac{r_i^2}{(r_i+d_\rho(x_i))^2}.
$$
For $d_\rho(x_i)>28\pi r_i$ use $d_\rho(x)\ge d_\rho(x_i)/2$. Otherwise the whole-circle integral is $O(\epsilon r_i)$ by the chord bound. For $r_i/2\le s\le r_i$ the root Poisson density at $x_i$ is at least a constant times $r_i/(r_i+d_\rho(x_i))^2$, as follows from its explicit formula in previous Section 5.1. Therefore (8) gives
$$
 \sum_\rho\frac{r_i^2}{(r_i+d_\rho(x_i))^2}
 \ll \int_0^{r_i}P_s\nu(x_i)\,ds
 \le kr_i+2P_{r_i}u(x_i) .
$$
By (9) the total root error in (6) is $O(\epsilon\int u)$. Choose $\epsilon$ small enough that this costs at most $\tfrac14\int u$. Combining (3), (4), (7) and the two cases above yields
$$
 \int u\le O(1)+\tfrac12\int u .
$$
This proves the logarithmic bound. [Section 6 of the previous proof](near-linear-distance.md#6-consequences-of-the-logarithmic-estimate) now gives both the sharp distance and the $\exp(O(\sqrt K))$ coefficient recovery factor under (1).
