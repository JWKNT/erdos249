# Cofactor mass and the range of prescribed jumps

Keep the [corrected cutoffs, signs and odd pairing](paired-mobius-jump.md#1-results).
The cofactor records have a sharp threshold for the adaptive jump law,
away from the threshold itself. Below it the hidden cofactor still gives
equidistribution. Above it the other cofactors determine the start with
probability tending to one. Using only the slots that affect the angle
extends the unconditional law to a fixed positive range of $\rho R/L$.

## 1. Statement

Use $L=\ln X$, $b=\ln 2$, $m=\lfloor\log_2 X\rfloor+1$ and
$$
 (\ln m)^2\le R\le L\ln\ln m/(10\ln m),\qquad
 r=0\ \text{or}\ (\ln m)^2\le r\le R-1,\qquad u=R-r .
$$
Write $\alpha=uR/L^2$, $\rho=R\alpha$, $x=r/R$. Assume
$\rho\to\infty$. Take $t$ uniformly on the consecutive scan $I$.
The angle is $V=B_r-B_R$, with $B_0=2^t(2^G-1)S$ modulo one.
At $\nu=0,G$ and $1\le h\le K=\lceil4R\rceil$ take the occupied
slots of the jump law,
$$
 t+\nu+h=DPQ,\qquad Y_R<P<Q,\qquad
 P\le Y_r\ \text{if }r>0,\qquad Y_a=\sqrt X e^{-a/2},
$$
with $P,Q$ prime. Call a slot active if occupied and $bh\le\ln D$.
Use either of the two lists $\mathcal J$, with the indicated constant,
$$
 \begin{aligned}
 \mathcal J=\text{active slots}:\quad &
 c_{\rm act}(x)=\frac{1+x+x^2+x^3}{3b},\\
 \mathcal J=\text{all occupied slots}:\quad &
 c_{\rm all}(x)=\frac83(1+x+x^2).
 \end{aligned}
$$

**Mass law.** For both lists, with no upper bound on $\rho R/L$,
$$
     \sum_{j\in\mathcal J}\ln D_j
        =\big(c_{\mathcal J}(x)+o_{\Pr}(1)\big)\rho R .          \tag{1}
$$
The same holds for the logarithm of the lcm, even after removing
one label. With probability tending to one there is an active slot.

**Angular law.** Fix $\epsilon>0$. If
$$
             c_{\rm act}(x)\rho R\le(1-\epsilon)L,             \tag{2}
$$
then for every union $U$ of at most $\exp(R^{.29})$ circle intervals
$$
                  \Pr(V\bmod1\in U)=|U|+o(1)                   \tag{3}
$$
uniformly. In particular at $r=0$ this includes
$L^{2/3}=o(R)$ and $R\le((1-\epsilon)3\ln 2)^{1/4}L^{3/4}$.
Without adaptive observations the number of intervals may grow to
$\exp(o(R^{2/3}/\ln R))$ by Section 5.

**Adaptive version and converse.** Reveal the slot indices of
$\mathcal J$, marking the active ones. Designate the first active
slot in order of $h$, breaking ties by $\nu=0$ first. Reveal all
the $D_j$ in the list except the designated one. Its label may be
reported through any fixed function with at most $\exp(R^{.36})$
values. One may also give a fixed subband of $P$ for each listed
slot from a partition into at most $R^2$ subbands. The partition and the function of the hidden label
are common to all offsets and stay fixed when the start is shifted.
One may also give
$t\bmod q_0,\lfloor N_0t/X\rfloor$ for fixed positive integers with
$B=\ln(X/(q_0N_0))\ge R$. Use arbitrary conventions if no slot
is active.

* If $c_{\mathcal J}(x)\rho R\le (1-\epsilon)B$, then (3) holds with
  $U=U(t)$ any function of the observations and main term
  $\mathbb E|U(t)|$.
* If $c_{\mathcal J}(x)\rho R\ge (1+\epsilon)B$, then with probability
  tending to one the observations determine $t$, even without the
  subbands or information on the designated label. A single observed
  arc of length $o(1)$ can contain $V$ with probability tending to one.

The converse concerns this information set. It leaves the unconditional
angular law beyond (2) open.

## 2. Local counts without auxiliary weights

Here is the concentration input for (1). Use coordinates
$$
  a=\frac{\ln(P/Y_R)}u,\qquad y=\frac{\ln(Q/Y_R)}R,\qquad
  z=\frac hR,\qquad \theta=u/R,\qquad g=1-\theta a-y .
$$
Along any subsequence on which $\theta$ converges, consider a fixed
rectangle $\mathcal B$ in the $(a,y)$ plane with closure in the
interior of the limiting region
$$
       0<a<1/2,\qquad \theta a<y<1-\theta a .
$$
Thus $g\ge\delta>0$ on this rectangle eventually. For now restrict
$Q$ to complete dyadic intervals in its range. Then the two prime
ranges are disjoint, of logarithmic lengths $O(u)$ and $O(R)$,
respectively, and
$$
   A=\sum_{P,Q}\frac1{PQ}=(4|\mathcal B|+o(1))\alpha
$$
by the prime number theorem. Here $u\ge 1$ and $R\to\infty$.
For either side $\nu$ and any fixed interval $J\subset(0,4)$ we claim
$$
 \frac1\rho\#\{h/R\in J:\ t+\nu+h=DPQ,\ (a,y)\in\mathcal B\}
                       =4|\mathcal B||J|+o_{\Pr}(1).           \tag{4}
$$

We give the changes to the
[density estimate](paired-mobius-density.md#2-prime-bands)
needed for a count instead of a covering. The auxiliary weights in
that estimate have bounded second moment. We first make their distance
from one as small as desired. Fix a large constant $T_1$, independent
of $X$, and take
$$
 a_1=e^{-T_1}(\ln\rho)/1000,\qquad
 b_j=e^{T_1+2j^2+1}a_j,\qquad a_{j+1}=100(j+1)^4b_j .
$$
Stop as before at the first $j$ with $a_j\ge200\ln L$. With the same
complete dyadic prime bands $\mathcal P_j$, put
$\lambda_j=\sum_{p\in\mathcal P_j}1/p$,
$f(D)=\prod_j \omega_j(D)/\lambda_j$, where $\omega_j$ counts
distinct prime divisors in the band. Then
$$
 \lambda_j=T_1+2j^2+1+O(1/a_j),\qquad
 \sum_{D\le e^{2R}}\frac{|f(D)-1|}{D}\ll R T_1^{-1/4}.         \tag{5}
$$
Indeed the Euler product on primes through $e^{2R}$ with local weights
$p^{-v}$ has mass $O(R)$ and independent prime indicators of mean
$1/p$ after normalization. Thus $f$ has mean one and variance at most
$\prod_j(1+1/\lambda_j)-1\ll\sum_j1/\lambda_j\ll T_1^{-1/2}$.
Apply Cauchy–Schwarz. The constant in (5) is independent of $T_1$
for $X$ sufficiently large depending on $T_1$.

For fixed $T_1$ the [high-frequency estimate (5)](paired-mobius-density.md#4-splitting-at-any-band)
still holds for the polynomial there with the new $f$ and this rectangle,
with a saving $\rho^{-c(T_1)}$. We check the parameter changes.

* We have $b_1<.021\ln\rho$ as before, $a_1\to\infty$, the number of
  bands is $O((\ln\ln L)^{1/3})$, and $\sum b_j\le(\ln L)^{1+o(1)}$.
  In the [weighted mean square](paired-mobius-density.md#3-a-weighted-mean-value-estimate)
  one can take $k\le C(T_1)e^{10i^2}$, since the moment bound
  $\exp(O(k\ln(2+k)))$ there follows for all $k\ge1$ and
  $(1+O(L))^{k+O((\ln\ln L)^{1/3})}=X^{o(1)}$ in this enlarged
  range. The same diagonal and shifted estimates apply since
  $P$ uses $O(u)$ dyadic boxes, both primes are $X^{1/2+o(1)}$
  and all cofactor bounds there remain $D\le e^{2R}$.
* The integer $k=\lceil\ln Z/\ln Y\rceil$ of the consecutive-band
  estimate there satisfies the enlarged bound by
  $1+b_i/a_{i-1}\le C(T_1)e^{10i^2}$. Also
  $k\ln(2+k)\ll_{T_1}i^2(\ln Z)/a_{i-1}=o((\ln Z)/i^2)$
  uniformly. The comparison $b_{i-1}\le(\ln Z)/(100i^4)$ and
  all summations there survive. The first-band saving remains a
  fixed power of $\rho$ for fixed $T_1$.
* The final sparse exceptional set uses the same last-band bounds,
  the [sparse mean square (6)](paired-mobius-cover.md#3-high-frequencies)
  for the $P$ factor and the pointwise estimate there for complete
  dyadic $Q$ intervals. The support restriction at the rectangle
  is a separate interval constraint on each prime.
* At low frequencies $X/(PQ)=e^{Rg}\ge e^{\delta R}$. Removing
  the auxiliary primes leaves scale $\ge e^{\delta R/2}$ for
  the free multiplier. The integral replacement therefore has
  error $O(e^{-\delta R/3})$ through $\exp(3L^{1/3})$, as
  $R\ge L^{2/3}$ and $\sum b_j=o(R)$.

Consequently in the logarithmic variable $v$, with $w=R/X$, the
[convolution estimate](paired-mobius-cover.md#4-local-counts)
gives, for every fixed smooth compactly supported kernel $J_0$,
$$
 \int_{\ln(2X)}^{\ln(3X)}
  \left|\sum_{n=DPQ}\frac{f(D)}{nw}
     J_0\left(\frac{v-\ln n}{w}\right)-A\int J_0\right|^2dv
                          =o_{T_1}(\alpha^2).                   \tag{6}
$$
Here the little-oh is for $X\to\infty$ with $T_1$ fixed.
The smooth cutoff in the density proof equals one throughout this
convolution. The change of width by a fixed constant and the choice
of kernel only change constants in the rapid-decay estimates.

We spell out the passage to ordinary integer counts. For
$v\in[\ln(t+\nu),\ln(t+\nu+1))$ and $s_0=(t+\nu)/X$,
the summands that can matter have $n=t+\nu+O(R)$. We have
$$
    1/(nw)=1/(Rs_0)+O(1/X),\qquad
    (v-\ln n)/w=-(n-t-\nu)/(Rs_0)+O(1/R+R/X).
$$
The expected sum of the $f(D)$ over these $n$ is $O(\rho)$ by
the [single-slot upper bound (8)](paired-mobius-jump.md#2-counts-and-truncation)
and (5). This also works for bounded negative offsets by the same
prime count. Thus for any fixed smooth compactly supported $j$,
using $J_0(v')=s_0 j(-s_0v')$ in (6) gives
$$
 \frac1R\sum_{n=DPQ} f(D) j((n-t-\nu)/R)
                       =A\int j+o_{\Pr}(\alpha).
$$
Indeed first use a fixed finite mesh for $s_0\in[2,3]$, applying
(6) to each kernel, since the sampled logarithmic intervals have
length $\asymp1/X$ and are disjoint. The resulting approximation
in expected absolute error divided by $\alpha$ is $O_j(\text{mesh})$
by the preceding expectation bound. Send the mesh size to zero.
Nonnegative smooth majorants and minorants give the same conclusion
for $j=\mathbf1_J$. Removing $f$ costs $O(\alpha T_1^{-1/4})$
in expected absolute error by (5) and the same single-slot bound.
Letting $T_1$ tend to infinity after $X$ proves (4). The two partial
dyadic intervals of $Q$ discarded at the endpoints have expected
count $O(\rho/R)$ by counting multiples of $PQ$, so may be restored.

## 3. From local counts to the mass law

For either side the empirical measure giving mass $1/\rho$ to the
triple $(a,y,z)$ of every occupied slot converges in probability,
along the above subsequence, to density $4$ on
$$
       0<a<1/2,\quad \theta a<y<1-\theta a,\quad 0<z<4,
$$
with the limiting value of $\theta$. Indeed (4) gives interior
boxes. For boundary strips use that each $PQ$ occurs at a fixed
slot with probability at most $O(1/(PQ))$ if $PQ\le4X$. The
reciprocal weights in any fixed coordinate box are given by the
same prime number theorem, also for overlapping ranges as an upper
bound. Cover strips by finitely many such boxes and then let their
total volume decrease to zero. The true upper boundary for $y$ differs
by $O(1/R)$ since $\ln(t+\nu+h)=L+O(1)$. At $r=0$ the extension of
the upper endpoint for $a$ is $O(1/R)$ by $P<Q$. These costs vanish
as well.

For the two sides together integrate with density $8$. In particular
$\ln D/R=g+O(1/R)$ and the active condition is $bz\le g+O(1/R)$.
Both test functions have discontinuities only on sets of volume zero.
Thus $\sum\ln D/(\rho R)$ has the claimed limits by
$$
 8\int_0^{1/2}\int_{\theta a}^{1-\theta a}
      4g\,dy\,da=\frac83(1+x+x^2),
 \qquad
 \frac8b\int_0^{1/2}\int_{\theta a}^{1-\theta a}
      g^2\,dy\,da=\frac{1+x+x^2+x^3}{3b},
$$
using $x=1-\theta$. This also covers $\theta=0$ by continuity.
Taking subsequences proves the statement with the varying $x$.
As each label contributes at most $R+O(1)$, (1) implies existence
of an active slot with probability tending to one.

For the lcm include also $q_0$ from Section 1. Let $s(D)$ be
the part of $D$ supported on primes dividing $q_0$ or any nonzero
difference of slot offsets. Their product has logarithm $O(RL)$.
The [shared-prime estimate](paired-mobius-jump.md#3-cost-of-specifying-other-slots)
gives
$$
       \mathbb E\sum_{\rm occupied}\ln s(D)\ll\rho\ln L .
$$
Here $R\ge L^{2/3}$, so the reciprocal-prime logarithmic cost
through $L^3$ is $O(\ln L)$ and the cost above $L^3$ is bounded
by the total logarithmic weight divided by $L^3-1$.
Every repeated prime must be in this set. Hence for either list,
even after removing one slot,
$$
       \ln\big([q_0,(D_j)_{j\in\mathcal J}]/q_0\big)
                   =(c_{\mathcal J}(x)+o_{\Pr}(1))\rho R .      \tag{7}
$$
One removed label costs $O(R)=o(\rho R)$.

This proves the adaptive converse. With probability tending to one
the combined modulus of the revealed divisibilities and residue
exceeds $q_0e^B=X/N_0$. There is then only one possible $t$ in the
reported cell. Center the predicted arc at its computed angle.

## 4. Using only the active slots

Suppose $c_{\mathcal J}(x)\rho R\le(1-\epsilon)B$.
We give the changes to the
[hidden-cofactor proof](paired-mobius-jump.md#8-conditional-uniformity-with-one-hidden-cofactor).
There is no extension of the prime range here. We have
$\rho R\ll L$ and hence $\rho\ll R^{1/3}$ from
$\rho\le R^3/L^2$. By (1), after discarding $o(1)$ of starts,
$$
   \sum_{j\in\mathcal J}\ln D_j\le (1-\epsilon/2)B .
$$
By the preceding shared-prime bound and the
[first moment](paired-mobius-jump.md#2-counts-and-truncation),
we may also impose $|\mathcal J|\le R^{.35}$ and
$\sum_j\ln s(D_j)\le R^{.36}$ at cost $o(1)$.
The same totient multiplicity restriction as in
[the counting argument](paired-mobius-jump.md#3-cost-of-specifying-other-slots)
costs $o(1)$. Thus
$$
 e^{-R^{.36}}q_0\prod_jD_j\le [q_0,(D_j)_{j\in\mathcal J}]
                 \le q_0e^{(1-\epsilon/2)B}\le X/N_0.
$$
The CRT count (17) of that proof therefore applies to the listed
slots alone. In detail, after fixing the slots and all labels the
proportion in a prescribed residue and location cell is
$O(e^{R^{.36}}/(q_0N_0\prod D_j))$. Sum over cells and residues,
subbands, the designation, active flags and the report of the hidden
label. Each other label costs $O(R)$ in harmonic mass. All factors
besides the harmonic mass allowed for the hidden label cost at most
$\exp(O(R^{.36}))$ together. No occupancy or nonoccupancy conditions
outside the list need be imposed for this upper bound.

Let $H=\lfloor R^{.66}\rfloor$, $q=\lceil3R^{.29}\rceil$. Except
on a fraction $O(\rho H/R)=o(1)$, there is no occupied slot through
$K+H$ with $h\le H+q$, within $H$ slots of the far boundary $K$,
or with $|bh-\ln D|\le 3H$. Indeed for each $D$ these conditions
allow only $O(H)$ offsets and the pointwise single-slot bound applies.
Thus over $0\le j<H$ the reported list and active designation
translate exactly, with the same inputs and labels. The residue
updates deterministically and the location cell is unchanged except
on a fraction $O(N_0(H+1)/X)=o(1)$. Endpoints of $I$ cost $o(1)$.

Put $Z_{\rm act}=\sum_{\rm active}\epsilon_\nu 2^{-h}2\varphi(D)$,
where $\epsilon_G=1$, $\epsilon_0=-1$. On these starts the sum of
the absolute contributions of the inactive slots is $O(R e^{-3H})$.
Consequently [the shift formula (12)](paired-mobius-jump.md#2-counts-and-truncation)
gives, outside a further $o(1)$ of starts,
$$
             \|V(t+j)-2^j Z_{\rm act}(t)\|<2^{-q}
                        \qquad (0\le j<H).
$$
Given the observations, $Z_{\rm act}$ is fixed except for the
designated term $\pm 2^{-h}2\varphi(D)$ with $h\ge H+q$ and
$\ln D\ge bh$. The proposed intervals at all $H$ times are fixed.
For any fixed error tolerance $\eta>0$ the
[binary exceptional-set estimate](paired-mobius-jump.md#4-uniformity-from-one-large-label)
bounds the harmonic mass of hidden labels causing a violation of
the averaged interval test by
$$
       O_\eta\left(R\exp(-c_\eta H/q+
                                  O((\ln R)^2\ln\ln R))\right).
$$
This uses disjoint blocks of $q$ bits for the varying predicted sets
in each residue class, as in the adaptive proof. Since
$H/q\gg R^{.37}$, multiplication by the above count factor still
gives $o(1)$. Average over $t$ and then let $\eta$ decrease to zero.
This proves the adaptive assertion and, taking the active list
with $q_0=N_0=1$, proves (3).

## 5. More intervals for fixed tests

Under (2), let $U$ be a fixed union of $A$ intervals with
$$
 \ln(2+A)=o(R/F),\qquad
 F=\rho\ln R+(\ln R)^2\ln\ln R .
$$
Then (3) still holds. This includes the number of intervals stated
in Section 1 since $\rho\ll R^{1/3}$.

Fix a sufficiently small $\delta>0$ depending on $\epsilon$. Use
$H=\lfloor\delta R\rfloor$ and keep the expanded list of occupied
slots with $bh\le\ln D+3H$. By the same limiting density calculation
in Section 3 its total log mass divided by $\rho R$ is at most
$c_{\rm act}(x)+O(\delta)+o_{\Pr}(1)$, because the extra range
of $z$ has length at most $3\delta/b+o(1)$. Thus with probability
tending to one the log mass is below $(1-\epsilon/2)L$, and the
number of listed slots is $O(\rho)$ by the same local counts.
There is also an active slot with $R/4\le h\le R/2$ and
$\ln D\ge R/2$, by an interior box in (4) with $g>1/2$.
Designate such a slot.

Choose an integer $q\to\infty$ with $A2^{-q}\to0$ and $q=o(R/F)$.
Then $h\ge H+q$ for the designated slot. If $Z'$ denotes the
signed sum on the expanded list, the geometric estimate of Section 4
gives $\|V(t+j)-2^jZ'(t)\|<2^{-q}$ for every $0\le j<H$ outside
a set of probability $o(1)$. The test $U$ is fixed throughout, so
no stability of the list or designation under translation is needed.

For any fixed $\eta>0$ restrict the repeated-prime loss to
$O_\eta(\rho\ln R)$, losing probability at most $\eta$ by its
expectation. The CRT cost in Section 4, now with $q_0=N_0=1$
and no auxiliary reports, is $\exp(O_\eta(\rho\ln R))$. This includes
all choices of the $O(\rho)$ slots and other labels. The exceptional
binary words for error tolerance $\eta$ have harmonic cost at most
$\exp(-c_\eta H/q+O_\eta((\ln R)^2\ln\ln R))$ including the dyadic
summation. Here $H/q\gg_\delta F$ with ratio tending to infinity,
so the total cost tends to zero. The same averaging over $t$ proves
(3) after sending $\eta$ to zero.

## 6. Why small revealed groups can already be decisive

When $\rho R/L\to\infty$, there is a rule revealing only
$\lceil(1+\epsilon)L/R\rceil$ active slot labels and their indices
which determines the whole start with probability tending to one.
It can exclude any one designated slot. Indeed for fixed small
$\delta>0$ the limiting region of Section 3 has a positive-volume
subregion with $g>1-\delta$ and $bz<g$, uniformly in $\theta$.
Thus $\gg_\delta\rho$ active labels have $\ln D>(1-\delta)R$
with probability tending to one. Choose the required number from
these, in slot order. The total repeated-prime loss across all labels
is $o_{\Pr}(L)$, since $\rho\ln L=o(L)$ by the initial cutoff
range. Choose $\delta$ so that $(1+\epsilon)(1-\delta)>1$.
The selected lcm then exceeds $X$ with probability tending to one.

The leading number of labels is optimal for reconstructing $t$ with
$q_0=N_0=1$. With at most $(1-\epsilon)L/R$ labels and indices the
number of possible records is bounded by
$(1+O(R e^R))^{(1-\epsilon)L/R}\le X^{1-\epsilon+o(1)}$.
Even giving all occupied positions and their active flags costs only
$\exp(O(R))=X^{o(1)}$. One can include all subbands as well, since
there are $O(\rho)$ occupied slots with probability tending to one
and $\rho\ln R=o(L)$. Thus the probability of reconstructing $t$
from this much information tends to zero, regardless of the rule
for selecting the labels.

In particular an argument requiring approximate independence of
one small group conditional on all the other exact cofactors cannot
establish (3) throughout the supercritical range. This obstruction
does not show bias in the unconditioned angle.
