# A common start at the limiting omitted value

Use [the joint test](paired-intact-joint.md) with a single
fixed legal strict gap $G$ at each scale. Vary the auxiliary
prime $p$ in $[M,2M]$, $M=m^3$. Write $h_0=2\Pi$ and $h=ph_0$.
Take any subset $\mathcal P$ of its admissible primes of size
$M^{1-o(1)}$, including the entire admissible set. Use any
interval $I$ of consecutive starts in the scan of length
$\omega(NMh_0)$, including the full scan. Sample $t$ and $p$
independently and uniformly from $I$ and $\mathcal P$.

**Theorem.** For every fixed $\epsilon>0$, at least a positive
proportion of the prime/start pairs satisfy
$$
                  \max(C_0(t),C_1(t))\le\rho+\epsilon,
           \qquad \rho=\exp(-1/(8\ln 2)).                     \tag{1}
$$
Thus there exist common starts and legal steps with both actual
means at most their respective true omitted means plus $o(1)$.
All rows use the original cutoffs $L,m$ at frequency one.

More precisely, consider any sequence on which
$$
             \Pr\{\max(C_0,C_1)<\rho-\delta\}\to0
                           \quad\text{for every }\delta>0.   \tag{H}
$$
Then $C_0\to\rho$ and the modulus of the remote complex mean
tends to $\rho$, both in probability. In particular if **no**
simultaneous exact comparison occurs, the first reference must
satisfy $C_0=C_0^o+o(1)$ in probability and the other must
satisfy $C_1\le C_1^o+o(1)$ in probability. The argument does
not rule out arbitrarily small excesses. Combining (H) with
the block test forces the low values of the first reference
to be sparse, but does not show that any entire block avoids them.
Section 8 gives the localized statement used to study rare deviations.

## 1. The vertices on the common progression

Write $e(x)=\exp(2\pi i x)$, $B=\ln m$ and $s_j=t+jh_0$, $0\le j<L_0=\lfloor X^{.2}\rfloor$.
Vertex variables will also be used at translated indices.
Set
$$
 Z_k(s)=\sum_{a=1}^k 2^{-a}\big(V(s+G+a)-V(s+a)\big),
 \qquad z_j=e(Z_\infty(s_j)),\qquad a_j=e(Z_L(s_j)),\qquad
 w_j=a_j\overline{z_j}.
$$
Here $L$ is the genuine short cutoff, distinct from $L_0$.
All vertices have modulus one. At step $p$ the remote mean is
$$
 M_p(j)=\frac1N\sum_{r=N}^{2N-1}
                    a_{j+(2r+1)p}\overline{a_{j+2rp}}.
$$
Uniformly over all our parameters, the two reference means are
the real parts of
$$
 M_p(j)\overline{z_{j+(i+1)p}}z_{j+ip}+O(1/B),
                  \qquad i=0,1,                               \tag{2}
$$
by the reference tail bound. Also
$|M_p(j+2p)-M_p(j)|\le2/N$.

For $j$ uniform over either parity of the indicated block,
$w_j$ has limiting law
$$
 \nu=\beta\delta_1+(1-\beta)\mathrm{Haar},\qquad
              \beta=\sqrt\rho=\exp(-1/(16\ln2)).
$$
Any fixed number of translates $w_{j+d}$, $|d|\le C M$ with
fixed $C$, have the product limit uniformly provided the offsets
$d$ are distinct and
$$
             |G+(d-d')h_0|>3m\quad\text{for all }d,d'.        \tag{3}
$$
Indeed apply [the omitted-prime computation](paired-poisson.md#2-reduction-to-individual-large-primes)
with the two labels per vertex at offsets $dh_0,dh_0+G$ and the
fixed integer Fourier coefficient for each vertex. The progression
step $2h_0$ is invertible at every prime above $P$. There are
$\asymp L_0$ choices, more than sufficient for the CRT truncation.
The frozen coefficients use $(t+vG)/X$ for $v=0,1$, with drift
$O((L_0+M)h_0/X)$ before multiplication by the weights. The
$\chi$ terms are negligible individually. Condition (3) gives
nonzero differences and there are still only $O(K)$ distinct
differences at $K$ slots. Every active vertex has two labels so
contributes half the four-label Poisson exponent. The proof is
uniform in the underlying parameters for each fixed continuous
test by approximation. There is
at most one integer $d_*$ with $|G-d_*h_0|\le3m$. Thus in (3)
we need only avoid a single extra difference up to sign.

We use a prime set $\mathcal P$ of size $n=M^{1-o(1)}$
inside $[M,2M]$. Its width may be restricted later.
In §§1–3 averages over $j$ use one fixed parity unless
specified otherwise. In §§4–7 they use the whole block.

## 2. The moving means lose their dependence on the class modulo p

For each prime and parity $e\in\{0,1\}$ let
$b_{p,e}=\mathbb E_{j\equiv e\ (2)} M_p(j)$ on the block.
Then **uniformly on every block**, for arbitrary unit vertices
$a_j$,
$$
          \mathbb E_{p,j\equiv e}|M_p(j)-b_{p,e}|=o(1).        \tag{4}
$$

Here is the relevant CRT orthogonality. Given any interval
$I$ of $\gg L_0$ integer indices and functions $c_p(j)$ bounded
by two, periodic modulo $2p$ and of mean zero on the parity $e$,
$$
      \mathbb E_{p,j\in I,\ j\equiv e}
              c_p(j)a_{j+p}\overline{a_j}=o(1).               \tag{5}
$$
By Cauchy in $j$ it suffices to bound the square mean of
$\mathbb E_p c_p(j)a_{j+p}$. For an ordered prime pair $p,q$
put $k=q-p$, $x=j+p$. The cost of moving the interval back to
$I$ is $O(M/L_0)$. At fixed $k\ne0$ the common unit factor in
the expansion is $a_x\overline{a_{x+k}}$. The remaining factor
is
$$
                    c_p(x-p)\overline{c_{p+k}(x-p)} .
$$
As $p$ runs over $n_k$ pairs of difference $k$, these factors
have square mean of their **sum** at most
$O(n_k+n_k^2 M^4/L_0)$. Indeed any two distinct such unordered
pairs have an unshared prime at which the corresponding factor
has mean zero. The uniform residue average at up to four primes
on the fixed parity has error $O(M^4/L_0)$. There are no
distinct equal unordered pairs since $k$ is fixed and nonzero.
Cauchy in $x$ and $\sum n_k=n^2$ therefore give total bound
$O(1/n+\sqrt M/n+M^2/\sqrt{L_0})=o(1)$ for the expanded square
mean, including the diagonal. This proves (5).

For (4), on $0\le j<L_0$ approximate $M_p(j)$ by a $2p$-periodic
sequence with uniform error $O(L_0/N)$, by sliding. Thus dual
phases for $|M_p(j)-b_{p,e}|$ may be chosen periodic with
the same error in the dual average. Subtract their complete
mean on parity $e$, costing $O(M/L_0)$ in replacing the block
mean of those phases. It remains to bound $\mathbb E_{p,j}
c_p(j)M_p(j)$ for these centered phases.

For this last step the prime set may be partitioned into
intervals of width $M/\ln M$. Discard bins with fewer than
$n/(\ln M)^2$ primes, at relative cost $o(1)$. In a bin with
left endpoint $P_0$ the variable $x=j+2rp$ can be counted on
the **common** interval $[2NP_0,4NP_0)$ of parity $e$.
The total cost for bounded summands is
$$
                O(1/\ln M+M/L_0+L_0/(NM))=o(1)
$$
per normalized prime average. Indeed the endpoints move by
$O(NM/\ln M+L_0)$ and on the full part of the interval the
multiplicity for each $x$ is $L_0/(2p)+O(1)$, counting
$j\equiv x\bmod 2p$ in the starting block. The coefficient
$c_p(j)=c_p(x)$ is preserved. Apply (5) on the common interval
for each retained bin, still with $\sqrt M$ negligible relative
to its number of primes. This gives (4).

In particular, when $\mathcal P$ is already in such a narrow
bin, for any coefficients $|\gamma_p|\le1$ we also have
$$
 \mathbb E_p\gamma_p b_{p,e}
       =\mathbb E_{p,x\in[2NP_0,4NP_0),\ x\equiv e}
               \gamma_p a_{x+p}\overline{a_x}+o(1).           \tag{6}
$$
The multiplicity argument alone gives (6).

## 3. A central omission and the joint data of its neighbors

On either parity of a block take any bounded sequences at
$j+vp$ for a fixed finite list of nonzero integer slopes $v$,
together with any bounded coefficients depending only on $p$.
All sequences may be chosen arbitrarily at each scale and
each block, with the same absolute bounds. Let $T_j$ denote
the empirical probability measure of their joint tuple for
$p$ uniform in $\mathcal P$. In every limiting joint law
$(w_j,T_j)$ the first component has law $\nu$ and is independent
of the second. One can also include the parity in $T_j$ and use
uniform $j$ on the whole block. The statement holds uniformly
for continuous tests. In particular the block and the arrays
may be randomized first and then $j$ sampled independently.
The statement does not assert independence from $z_j$.

To prove this take $W_j=F(w_j)-\int F\,d\nu$ for fixed continuous
$F$. For arbitrary bounded coefficients and sequences we have
$$
        \mathbb E_{p,j} W_j c_p\prod_{v\in\mathcal V}
                                 f_v(j+vp)=o(1).             \tag{7}
$$
This holds for any fixed set $\mathcal V$ of nonzero slopes.
We may replace $W_j$ by a product of any fixed positive number
of centered factors at $w_{j+d}$ for distinct shifts $d=O(M)$
satisfying (3), with all the continuous tests fixed.

Induct on $|\mathcal V|$. With no slopes the centered product
has mean $o(1)$ by §1. To remove a slope $v$, translate to
$x=j+vp$, whose parity is fixed, and apply Cauchy in $x$ to
eliminate $f_v(x)$. Expand over two primes $p,p+k$, translate
back to $j=x-vp$, and group by $k$. At slope $u\ne v$ the
two resulting factors are
$f_u(j+up)\overline{f_u(j+up+(u-v)k)}$, again a single bounded
sequence at that slope for fixed $k$. The new central product
uses the old shifts and those same shifts translated by $-vk$
with conjugated tests. The $O(1)$ differences $k$ causing
some coincidence or failure of (3) have probability $o(1)$.
Except for probability $o(1)$ the number $n_k$ of representations
of $k$ is $M^{1-o(1)}$. Indeed for fixed $\epsilon>0$ the mass
with $n_k\le M^{1-\epsilon}$ is $O(M^{2-\epsilon}/n^2)=o(1)$,
so decrease $\epsilon$ slowly. Conditional on each remaining $k$
apply the induction to the uniform set of first primes $p$
with $p+k$ also present. The bounded coefficients absorb the old
two coefficients and translations cost $O(M/L_0)$ per step.
This proves (7), with uniformity by applying the same argument
to any contrary sequence of parameters.

For a product of $l$ moments of $T_j$, use independent draws
$p_s=p_1+d_s$ with $d_1=0$. Holding the differences fixed,
the product has the form in (7), since terms at $j+vp_s$
can all be absorbed into one function of $j+vp_1$ for each
given $v$. Here use moments that are products of coordinate
functions, enough by continuous approximation. There are
$O_l(M^{l-1})$ difference tuples, so those admitting fewer
than $M^{1-\epsilon}$ choices of $p_1$ cost
$O_l(M^{l-\epsilon}/n^l)=o(1)$ for each fixed $\epsilon>0$.
Again decrease it slowly. Apply (7) to the rest. This proves
the statement by continuous approximation on the compact space
of probability measures using the algebra of moments.
The same conclusion holds for any fixed compact metrizable
spaces of neighbor data, by taking finitely many continuous
functions of each coordinate and then approximating.

## 4. A stationary law on the remote blocks

Assume (H) from the theorem. We may work in a narrow prime bin
of width $M/\ln M$ with size $M^{1-o(1)}$. Indeed partition
$\mathcal P$ and discard bins of size less than $n/(\ln M)^2$
at negligible cost. If the conclusion of the theorem under (H)
fails, select bins retaining that failure with fixed positive
probability and with (H) still holding, by averaging. For example
first choose a tolerance tending to zero slowly in (H) and
discard bins whose exceptional fraction exceeds the square
root of the total exceptional fraction. The same reduction
applies to any sequence to which we apply the theorem. From here through §7, let
$\mathcal P$ denote the selected bin, including in the empirical
laws below. Write
$P_0$ for the left endpoint of the resulting bin.

Use an initial start $t$ uniform on $I$. Choose $l$ independently
and uniformly in the integer interval $[2NP_0,4NP_0)$, and put
$s=t+lh_0$. We use the vertices of §1 on the **remote** block
with base $s$. In this section put the base of any block as a
superscript when needed. Let $\gamma_{p,e}(t)$ be a unit
number such that
$$
             \gamma_{p,e}(t)b^t_{p,e}=|b^t_{p,e}|.
$$
For $e=0,1$ set
$$
    b_e=b^s_{p,e},\qquad
    g_e=\gamma_{p,(e+l)\bmod2}(t),\qquad c_p=(b_0,b_1,g_0,g_1).
$$
All four are coefficients on the remote block. Its parity $e$
is relative to $s$. For $j$ uniform on this block and
$p$ independently uniform in the chosen bin, (6) gives
$$
 \Re\mathbb E g_{j\bmod2} \overline{a^s_j}a^s_{j+p}
                  =\mathbb E (|b_0|+|b_1|)/2+o(1).             \tag{8}
$$
Indeed in (6) replace the remote index by $l+j$. The distribution
changes by $O(L_0/(NM))$ in total variation, and the parity is
exactly the one used in $g_e$. The original $|b^t_{p,e}|$ and
the translated $|b^s_{p,e}|$ have means differing by $o(1)$
since $|I|\gg NMh_0$ with ratio tending to infinity.

### What we condition on

At each remote vertex define recursively
$$
 \begin{split}
    T_j^0(t,l)&=j\bmod 2,\\
    T_j^{r+1}(t,l)&=\left(T_j^r(t,l),\
        \mathcal L_{p\in\mathcal P}
        \left(\left[c_p,\,
        (z^s_{j+vp},w^s_{j+vp},T_{j+vp}^r(t,l))_{0<|v|\le8}
               \right]_{t\mapsto t+k,\ k\in\mathbb Z}\right)\right),\\
     T_j&=(T_j^r)_{r\ge0}.
 \end{split}
$$
Here $\mathcal L$ means empirical law using the **same** prime
throughout the tuple. In the time translations $l$ remains
fixed and $s$ is translated with $t$. Extend the bounded data
arbitrarily at undefined arguments. Only fixed finite levels
and fixed finite time shifts are needed in any approximation.
Each level takes values in a fixed compact metrizable space.
Moving $t$ to $t+1$ acts by an invertible shift on $T_j$.

Take any limiting joint law of these data, the coefficients and
the vertices $j+ip$ for $-4\le i\le4$, using uniform independent
$t,l,j,p$ as above. Include also the shifted copies for all fixed
time translates, so the limiting law is stationary under the
unit time shift by uniform sampling of $t$. It is also invariant
under translating a finite configuration along the prime path
whenever both sets of indices fit, since moving $j$ by $O(M)$
costs $O(M/L_0)$ in the block law. We use the following facts.

1. At each vertex $w$ is independent of $T$ with law $\nu$.
   This follows from §3 for every finite set of levels by
   treating the earlier levels at the neighbors as arbitrary
   bounded data, then using continuous approximation. The same
   conclusion holds on either parity.
2. Conditional on the nine $T$ and on the coefficient tuple,
   the nine $(z,w)$ pairs have the product of their individual
   conditional laws given their own $T$.
3. At a given vertex the next time has $z'=z^2$ and $T'$ is
   the invertible shift of $T$. Thus its conditional support
   for $z'$ is the image of the current support under squaring.

To justify 2, view any of the nine vertices as the initial
one by translating the sample block. At every fixed level the
empirical law of the other eight through that level and the
coefficients, given the initial index and the arrays, is a
marginal of the next level of the initial vertex. Test against
continuous functions of the initial $z,w,T$ and pass to the
limit. This identifies the conditional law of the other eight
vertices and coefficients given the initial $z,w,T$ as depending
only on that initial $T$. Finite levels determine this law.
Thus the initial $(z,w)$ has conditional law depending only
on its own $T$ even after conditioning on the other vertices
and coefficients. Use this for each of the nine vertices in
turn. No independence of their $T$ is needed.

For 3, $Z_\infty(s+1)=2Z_\infty(s)$ modulo one follows by
dropping an integer slot. The time shift on all the recorded
coefficients and neighbor data is invertible because both
directions were included. Stationarity and uniqueness of the
conditional law give the support assertion. This use of the
actual infinite phase is independent of any approximation to
the evolution of the omitted phases.

## 5. The arc restrictions and the edge energy

On the nine-vertex path number the positions by consecutive
integers $i$, with the central one numbered zero. Write $e$
for the parity of a position, which flips at every step of the
path. Let $S_i$ be the conditional support of $z_i$ given its
$T_i$ and $m_i=\mathbb E(w_iz_i\mid T_i)$. The random compact
supports are measurable, as intersection with an open set is
tested by positive conditional probability. By (2) of §1, (4)
and hypothesis (H), for each triple
beginning at parity $e$,
$$
     \max(\Re(\overline b_e z\overline x),
                  \Re(\overline b_e y\overline z))\ge\rho      \tag{9}
$$
for **every** $x,z,y$ in the respective three supports.
Indeed all the block and path translates of the start in the
sample change its uniform law at cost $o(1)$. The nonnegative
continuous deficit has limiting expectation zero. The product
assertion in §4 and closedness then give (9).

Put
$$
    \theta_e=\arccos(\rho/|b_e|),\qquad
    \eta=\max(\theta_0,\theta_1)\le\arccos\rho<.59.
$$
Both moduli are at least $\rho$ by (9). Measure angles in
radians. Put $d_i=\operatorname{diam} S_i$ using shorter
circular distance. A support is called large if $d_i>1.18$.
Fixing the endpoints of (9) shows each middle support is
covered by two arcs of radius at most $\eta$. If the first
support of a triple is large, then for any middle point we
can choose the first point to fail the first inequality.
Consequently **every** choice of the middle and last points
obeys the second inequality. The corresponding edge is within
$\theta_e$ of the direction of $b_e$, and the middle and last
supports are both small. The same holds in reverse. Thus no
three consecutive vertices can have two large supports.

Put
$$
 H_i=\int_{\mathbb S^1}\max_{z\in S_i}\Re(wz)\,dw,\qquad
      \lambda_i=\beta+(1-\beta)H_i ,
$$
where $dw$ is normalized Haar measure. We use two bounds, with
$d=d_i$. First, if $d<\pi-\eta$, then $S_i$ is in one arc
of length $d$. Otherwise the origin belongs to its convex
hull, giving an antipodal pair or three points whose successive
angular gaps are at most $d$. In the latter case two of the
three lie in one of the radius-$\eta$ arcs, which implies
$2\pi\le2d+2\eta$, impossible. It follows that
$$
 H_i\le(d/2+\sin(d/2))/\pi\qquad(d<\pi-\eta).
$$
In general
$$
 H_i\le2(\eta+\cos\eta)/\pi .
$$
Indeed the probability that the distance from a uniform angle
to the two arcs is at most $u$ is at most
$\min(1,2(\eta+u)/\pi)$, attained by opposite centers.
Integrating the best projection gives the displayed bound.
The same integration gives the single-arc formula.

### Retaining the energy when both vertices use the atom

Condition on the nine $T$ and the coefficients. Independently
at each vertex draw $\zeta_i$ from the conditional law of $z_i$
at the atom $w_i=1$. The conditional mass of that atom is
$\beta$. At the edge starting at parity $e$ put
$$
     \alpha_i=|\arg(g_e\overline{\zeta_i}\zeta_{i+1})|
                            \in[0,\pi].
$$
Then
$$
 \Re(g_e\overline{m_i}m_{i+1})
 \le\tfrac12(\lambda_i^2+\lambda_{i+1}^2)
                  -\beta^2\mathbb E_\zeta(1-\cos\alpha_i).
                                                               \tag{10}
$$
In fact the conditional Haar part of each mean has modulus
at most $H_i$ before multiplying by $1-\beta$, by taking
the projection on its own direction. The terms other than
the double atom cost at most
$\lambda_i\lambda_{i+1}-\beta^2$. This proves (10).
Equation (8) and the conditional product law now give, at
the central edge,
$$
 \mathbb E (|b_0|+|b_1|)/2
        \le\mathbb E\lambda_0^2-\beta^2\mathbb E(1-\cos\alpha_0).
                                                               \tag{11}
$$

### Four edges around one large support

Write $d=d_i$, and let $d'$ be the diameter at the next
ordinary time, not the next vertex. Define
$$
                D(x)=2\min(x,\pi-x)\qquad(0\le x\le\pi).
$$
We always have $d'\ge D(d)$ by squaring the two farthest
points. If $S_i$ is large, of parity $e$, put
$x=\theta_e,\ y=\theta_{1-e}$. The two outer edges at
$i-2,i+1$ have distance at most $2x$ from each other by the
large-endpoint argument following (9). For the two inner
edges, put $u=b_{1-e}/|b_{1-e}|$. By (9), $S_i$ lies in
the two arcs of radius $y$ about
$$
                 u\zeta_{i-1},\quad\overline u\zeta_{i+1}.
$$
The endpoints realizing diameter $d$ must lie in different
arcs since $d>2y$. Choose an arc containing $\zeta_i$ and let
$r$ be the shorter distance from $\zeta_i$ to the diameter
endpoint in the other arc. Then
$$
       d-2y\le r\le d,\qquad d'\ge D(r).                       \tag{12}
$$
The inner edges have separation at least $r-2y$. In fact
their separation is the distance from $\zeta_i^2$ to the
product of the two arc centers. Replace one center by
$\zeta_i$ and the other by the chosen endpoint, at cost
at most $2y$.

The two target directions $\overline{g_e}$ depend only on
parity. Comparing the inner edges via the two outer ones
therefore gives
$$
      \sum_{j=i-2}^{i+1}\alpha_j\ge (r-2x-2y)_+ .
$$
Use $R_i$ equal to the **minimum** of $(r-2x-2y)_+$ over
the compact interval in (12) restricted by $d'\ge D(r)$.
Put $R_i=0$ at small vertices. This choice avoids selecting
any random endpoints in later averages.

Give the two outer losses $1-\cos\alpha_j$ weight $1/2$ each,
and the inner two weight one. Their weighted sum is at least
$$
             K R_i^2,\qquad K=(3-\sqrt5)/\pi^2 .
$$
For $R_i>0$ reduce the four angles to have sum $R_i$, then
scale them up proportionally to sum $\pi$. The quotient
$(1-\cos s)/s^2$ decreases up to $\pi$. At total $\pi$
equalizing each of the two pairs cannot increase the weighted
cost, by the cosine sum formula. The equalized cost is
$3-\cos u-2\sin u\ge3-\sqrt5$.

Large vertices are separated by at least three steps along
this path. Thus no edge is charged with total weight above
one. Translation of these local charges along the path gives
$$
              \beta^2\mathbb E(1-\cos\alpha_0)
                        \ge k\,\mathbb E R_0^2,\qquad k=.0646,
                                                               \tag{13}
$$
since $\beta^2 K>.0646$. For clarity, each edge is charged
from the four possible centers at offsets $-1,0,1,2$.
Translate each term in the expected charge so that its center
is zero. This gives the expected weighted sum above, restricted
to a large center. All the needed marginal identities fit on
the finite path.

## 6. Paying the remaining cost by doubling

The following elementary inequality is the numerical step.
Set
$$
      V(d)=A(d^2-2\pi d)/3,\quad A=.056,\qquad v=.626 .
$$
At each central vertex,
$$
 \lambda_0^2-\rho+V(d')-V(d)-kR_0^2
       \le v(\theta_0^2+\theta_1^2)\mathbf1_{\{d>1.18\}}.    \tag{14}
$$
The inequality is strict whenever $d>0$.

We give details. Put $x=\theta_e,\ y=\theta_{1-e}$ as before.
The function $V$ decreases on $[0,\pi]$. Two convenient
polynomial upper bounds for $\lambda_0^2-\rho$ from §5 are
$$
 \begin{array}{ll}
 L(d)=.0502d+.00076d^2-.0009d^3,& d<\pi-\eta,\\
 H(\eta)=.1035+.1065\eta-.047\eta^2,&\text{always}.
 \end{array}                                                   \tag{15}
$$
For the first, use $\sin s\le s-.145s^3$ for
$0\le s\le\pi/2$ by its degree-five Taylor bound. With
$b=2(1-\beta)/\pi$, the linear and cubic contributions are
at most $\beta b d(1-.145d^2/8)$ and the quadratic contribution
at most $b^2d^2/4$. For the second use
$\cos\eta\le1-.48\eta^2$ for $\eta\le.59$ and
$(\eta-.48\eta^2)^2\le\eta^2$.

Since $d'\ge D(d)$, the potential increment is at most
$A(d^2-2\pi d/3)$. Thus for $0<d\le1.18$ the left side
is negative by
$$
          L(d)/d+A(d-2\pi/3)<0 .
$$
It suffices to evaluate the increasing left side at $1.18$.

Suppose $d>1.18$ and take any $r$ in (12), in particular a
minimizer in $R_0$. The available cost for (14) is at least
$$
 k(r-2x-2y)_+^2+v(x^2+y^2)
 \ge a(r-2y)_+^2+vy^2,\qquad a=.0457,
                                                               \tag{16}
$$
by minimizing in $x$, since $kv/(v+4k)>.0457$.
The same lower bound works with $y$ replaced by $\eta$,
by symmetry before minimization.

**Case $d<\pi-\eta$.** If $r<d/2$ then $y>d/4$ by (12),
and the cost exceeds $v d^2/16$. This dominates
$L(d)+A(d^2-2\pi d/3)$ throughout $0<d\le\pi$.
Indeed after division by $d^2$ the latter is increasing
on that interval and at $\pi$ is below $.033$.

For $r\ge d/2$, minimize the right side of (16) over
$y\ge(d-r)/2$. With
$\kappa=(v+4a)/(v+8a)$ and $b_1=av/(v+4a)$ this gives
$$
 Q(d,r)=
 \begin{cases}
      a(2r-d)^2+v(d-r)^2/4,&r\le\kappa d,\\
      b_1 r^2,&r\ge\kappa d .
 \end{cases}
$$
In particular $Q(d,r)\ge avd^2/(v+16a)>.021d^2$ by
minimizing the first quadratic and using continuity.
For $d\le\pi/2$ the increasing quotient just considered
is below $.014$, enough.

For $d\in[\pi/2,\pi]$ use also $d'\ge D(r)$. It remains to
check strict negativity of
$$
         L(d)+\tfrac A3\big((2r-\pi)^2-(d-\pi)^2\big)-Q(d,r).
                                                               \tag{17}
$$
On the first branch a quadratic upper bound in $r$ is its
unconstrained maximum at
$$
        r=\frac{(4a+v/2)d-4A\pi/3}{2(4a+v/4-4A/3)} .
$$
On the second branch the quadratic is convex, so use $r=\kappa d$
and $r=d$. For the resulting three cubic polynomials in $d$, the
quadratic coefficients are in $(.0121,.0122)$,
$(.0082,.0083)$ and $(.0213,.0214)$ respectively, with
cubic coefficient $-.0009$. For the second polynomial divide by $d$. The result
is at most $-.0238+.0083d-.0009d^2<0$. For the other two, convexity on $[\pi/2,\pi]$ holds and
the maximum at the two endpoints is below $-.003$ for the
first and $-.027$ for the last. This proves (17).

**Case $d\ge\pi-\eta$.** Here $r\ge d-2\eta\ge\pi-3\eta>2\eta$.
Use the version of (16) with $\eta$, so the required difference
is bounded above by
$$
 H(\eta)+\tfrac A3\big((2r-\pi)^2-(d-\pi)^2\big)
                       -a(r-2\eta)^2-v\eta^2 .
$$
It is convex in $r$, so replace $r$ by $d$ or $d-2\eta$.
Both resulting polynomials are convex in $d$, so use
$d=\pi-\eta$ or $d=\pi$. The four remaining quadratics in
$\eta$ are negative. To record bounds for this last arithmetic,
they have the common constant below $-.1633$, with upper bounds
for the linear and quadratic coefficients, in the order
$(d,r)=(\pi-\eta,d),(\pi-\eta,d-2\eta),(\pi,d),(\pi,d-2\eta)$,
given by
$$
          (.7334,-1.0282),\quad(.8385,-1.1621),\quad
          (.6808,-.8557),\quad(.7860,-1.1055).
$$
Even the largest of the four unconstrained maxima is below
$-.011$. This completes (14).

## 7. Equality and the first reference

By stationarity under the ordinary time shift,
$\mathbb E(V(d')-V(d))=0$. At most one large vertex occurs
in every three consecutive positions, even with the coefficients
fixed. Thus the expectation on the right of (14) is at most
$(v/3)\mathbb E(\theta_0^2+\theta_1^2)$ by translation along
the prime path. Combine (11), (13), (14) to get
$$
 \rho+\tfrac\rho4\mathbb E(\theta_0^2+\theta_1^2)
 \le\mathbb E (|b_0|+|b_1|)/2
 \le \rho+\tfrac v3\mathbb E(\theta_0^2+\theta_1^2) .
$$
The first inequality is $\sec\theta\ge1+\theta^2/2$.
Since $v/3<\rho/4$, both angles vanish almost surely.
The strict part of (14) then forces $d=0$ almost surely.
In particular $|b_e|=\rho$ and the conditional support of
$z$ is a singleton, so $m=\beta z$. Equality in (8) now
gives
$$
                  g_e\,\overline z_i z_{i+1}=1
                            \quad\text{almost surely}
$$
for the central edge of parity $e$. All these conclusions
hold along every subsequential limit.

Here is a verification that this last equality identifies the
**same-start** phase of reference zero. Put
$f_p(t)=e(Z_\infty(t+ph_0)-Z_\infty(t))$ and
$u_{p,e}(t)=\overline{\gamma_{p,e}(t)}$. Replacing $l+j$ by
a uniform index $l$ as in (8) gives
$$
 \mathbb E_{p,t,l}
       |f_p(t+lh_0)-u_{p,l\bmod2}(t)|^2=o(1).                 \tag{18}
$$
Use two independent even choices of $l$ in this estimate,
subtract, then translate $t$ by one of these shifts at negligible
boundary cost. Thus for
$F(v)=\mathbb E_{p,t}|f_p(t+vh_0)-f_p(t)|^2$ the average $F$
at the difference of the two even indices is $o(1)$. This
difference law has mass $\gg1/(NM)$ at each even $|v|\le NP_0$,
so the uniform average on that even interval is $o(1)$.
In fact $F(v)=o(1)$ uniformly for even $|v|\le NP_0$. To see this,
write $v$ as the difference of two even indices in this
interval in $\gg NM$ ways and average the triangle inequality,
translating the base of the expectation as needed. By at most
five such shifts this holds throughout $|v|\le4NP_0$.
All translations cost $o(1)$ by the length of $I$.

In particular $u_{p,0}(t)-f_p(t)=o(1)$ in mean square by
(18). Since $|b^t_{p,0}|\to\rho$ in probability, the same
holds for $b^t_{p,0}-\rho f_p(t)\to0$. By (4),
$M_p(j)-\rho f_p(t+jh_0)\to0$ in probability for even $j$
on the initial block, using the preceding translation bound
for $F(j)$. Removing the uniform block translation in $t$
again costs $o(1)$ by the length of $I$. This proves the
asserted convergence of the actual remote mean to
$\rho f_p(t)$ in probability. Formula (2) of §1 gives
$C_0(t)\to\rho$.

Finally, if (1) failed with probability of success tending
to zero, the hypothesis (H) would hold. The modulus of the
remote mean tending to $\rho$ contradicts this failure. This
proves the theorem.

## 8. Localization to one initial residue modulo the full primorial

Assume the pointwise bound
$\max(C_0(t),C_1(t))\ge\rho-o(1)$ everywhere in $I$ at the
permitted primes. This is automatic if there is no simultaneous
exact comparison. Here $\mathcal P$ again denotes the original set of primes.
Then for **each** $t_0$ at distance
$\omega(NMh_0)$ from both ends of $I$, and any fixed $c>0$,
$$
 \begin{array}{ll}
  C_0(t_0+jh_0)\to\rho,\quad |M_p(j)|\to\rho
       &\text{for }0\le j<cNM,\\
  |M_p(j)|\to\rho &\text{even for }0\le j<cM ,
 \end{array}                                                   \tag{19}
$$
in probability over $p,j$ in the indicated sets. The modulus
notation uses base $t_0$. Thus either some simultaneous exact
comparison occurs or **every** interior starting point has
simultaneous comparisons up to $o(1)$ on almost every prime
and translate in a list of just $cM$ terms spaced by $h_0$.

To prove this, use the same narrow-bin reduction and take
$\tau=.00001$ so that
$$
                     \sigma=e^{-8\tau}>\lambda=4v/(3\rho).
$$
For each bin as in §4, use that bin for all empirical laws.
Replace the uniform initial start in §4 by
$t=t_0+J h_0$ with $\Pr(J=j)$ proportional to
$\exp(-\tau |j|/(NM))$ on the integers. The distance condition
and the tail of this law make all boundary errors $o(1)$.
A shift in $J$ of size at most $8NM$ changes its law by a
density ratio between $\sigma$ and $\sigma^{-1}$. Work in
a subsequential limit jointly for all the ordinary time
translates $t+k$, $k\in\mathbb Z$. The pointwise assumption
applies to them all for fixed $k$.

We no longer assume stationarity in ordinary time. Equations
(9)–(14) still apply at each $k$. In fact $T_j(t+k+1,l)$
is an invertible reindexing of $T_j(t+k,l)$, so the conditional
support at the next time still equals the square of the
current one by the joint law of the two snapshots. In (8) the
right side now uses the mean at the **initial** block instead
of the remote block, since only the last translation argument
there required a uniform law. Denote the limiting mean excess
of $(|b_0|+|b_1|)/2$ over $\rho$ by $U_k$ on the initial block,
$W_k$ on the remote block. Both are nonnegative by (2), (4)
and the pointwise hypothesis, which make the negative parts
of the excess negligible in mean at both blocks. Since the
remote block translates by $l\le8NM$,
$$
                             U_k\ge \sigma W_k .
$$

Write $P_k=\mathbb E[-V(d)]$ at the remote block, and let
$R_k$ denote the expected slack in (14) there. The proof
of §7, keeping the potential increment instead of canceling
it, gives
$$
              P_{k+1}\ge P_k+(\sigma-\lambda)W_k+R_k .
$$
This follows because the right side of (14) has expectation
$\le\lambda W_k$. All quantities are nonnegative. The sequence
$P_k$ is bounded, so $R_k\to0$ as $k\to+\infty$. But the
proof of (14) gives a positive uniform slack whenever $d$ is
bounded away from zero, by the explicit strict bounds there.
Thus $d\to0$ in probability and $P_k\to0$ as $k\to+\infty$.
Monotonicity forces $P_k=W_k=U_k=0$ for every $k$.

As in §7, equality in (8), (10) and (11) now gives (18)
with the new sampling law. The remainder of §7 still applies. In using (18) and the
difference law, the translations of $t$ by $O(NMh_0)$ in
multiples of $h_0$ now cost a bounded multiplicative factor
on nonnegative errors instead of an additive boundary error.
This suffices for convergence to zero. By the bin selection of §4 these estimates also hold over the
original prime set. The resulting weighted
convergence implies the first line of (19) since on the
stated interval each weight is $\gg_{c,\tau}1/(NM)$.

For the second line take $j$ uniform on $[0,cM)$ and average
also over $0\le u\le\delta N$ at any fixed $\delta>0$.
Sliding gives
$$
             |M_p(j)-M_p(j+2up)|\le 2\delta .
$$
For each prime the distribution of $j+2up$ has largest atom
$O_{c,\delta}(1/(NM))$, since one index determines the other
up to $O_c(1)$ choices, and the support fits in
$[0,(c+4\delta)NM]$. Apply the first line, and then decrease
$\delta$ to zero. This proves (19).
