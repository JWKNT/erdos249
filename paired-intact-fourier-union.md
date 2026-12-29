# Signed gains from the sparse union of Fourier neighborhoods

At each physical start take signed products of complete trials
at successive starts, of net harmonic one. Measure the largest
Fourier mass outside a fixed sparse union of neighborhoods of
rational frequencies. **One bounded weight gives each intact
gain at least $.82649$ times the mean of this mass** up to
$o(1)$. A different common weight gives coefficient $.82924$
for the average of the two gains. For either reference chosen
separately the coefficient can approach the omission mean
$\rho=.83498887\ldots$.

We also compare the complex coefficients across different
products in each individual Fourier bin. This can increase the
loss being charged. All products and all tests of their Fourier
coefficients can be selected after seeing the data. The gains
always keep the original odd pairing, every row and frequency
one. There is no proof here that the actual lists have a
positive loss.

## 1. Statements and finite tests

Use [Critical Products §§1–2](paired-intact-critical-products.md)
at any legal strict gap $G$ and step $h$ at scale $X$.
Write $e(x)=\exp(2\pi\mathrm i x)$ and use the uniform row
mean on $N\le r<2N$. Thus
$$
 \begin{gathered}
  m=\lfloor\log_2 X\rfloor+1,\qquad B=\ln m,\quad R=\sqrt B,
  \quad b_0=\ln 2,\quad N=\lfloor X^{.8}\rfloor,\\
  p=\rho=\exp(-1/(8b_0)),\quad \beta=\sqrt p,\quad
  L=\lfloor\log_2(X/(m\exp(R/4)))\rfloor ,\\
  A_i=D_L(t+2rh)-D_m(t+ih),\qquad
  Y_i=D_\infty(t+2rh)-D_\infty(t+ih),\\
  C_i(t)=\Re\mathbb E_r e(A_i),\quad
  g_i(t)=\Re\mathbb E_r e(A_i-Y_i)-C_i(t),\qquad i=0,1 .
 \end{gathered}
$$
Here $D_j=\Delta_h Z_j$ and $Z_j$ is the difference across
the gap of the proper-divisor sum through slot $j$, as in
[Weighted §1](paired-intact-weighted.md).
Use the normalized taper $\langle\cdot\rangle$ of
[Adaptive §1](paired-intact-adaptive-weight.md) on the original
scan with central plateau $[2.557X,2.633X]\cap\mathbb Z$.
Write $\langle u\rangle_\omega=\langle\omega u\rangle/
\langle\omega\rangle$. Translating by $O(Nh)$ costs $o(1)$
in averages of bounded functions, by bounded variation and
$Nh=o(X)$. All limiting errors below are uniform in the gap
and step.

Fix $A>0$, $C>1/(4b_0)+2$. At each start take any nonempty
family of the finite lists $a_c$ of Critical Products §1
with $k=1$ and these bounds, using the canonical phases there.
One may in particular take just the signed products
$$
     e\left(\sum_v a_vD_L(t+v+2rh)\right),\qquad
                  \sum_v a_v 2^v=1
$$
for integer $a_v$ with $0\le v\le C'R$ and
$\sum_v|a_v|\le\exp(A'R)$, taking $A,C$ sufficiently large
for fixed $A',C'$. These are products of the complete original
$e(A_i(t+v,r))$ after removing their known reference rotations.
Use the same definitions just beyond the scan for boundary
starts, as in Critical Products §1. Alternatively use the
entire family of coefficient tables
from that section, allowing the four columns to vary separately.

Use the unit row functions
$$
  z(s)=e(D_\infty(s)),\qquad f(s)=e(D_L(s)),\qquad
  W(s)=f(s)\overline{z(s)}.
$$
For $s=t+2rh$ put $w_c(r)=a_c(r)\overline{z(s)}$.
Let $F_c=\prod_{P<q\le U}f_q$ be the explicit merged residue
product of Critical Products §2, with $P=m/10$ and
$U=m\exp((A+b_0 C+3)R)$. Thus each prime $q$ uses one
factor of modulus one, with phases added on coincident residue
classes. This finite product is computed from the input forms.
It satisfies $\|w_c-F_c\|_{2,r}=O(\exp(-c_0R))$ for a fixed
$c_0>0$ uniformly in all choices.

For rows use normalized counting measure and
$\widehat u(j)=\mathbb E_r u(r)e(-jr/N)$, so the grid uses
the Euclidean norm. Put $J'=\lceil B\rceil$ and
$W_{\rm grid}=\lceil\exp(R^{2/3})\rceil$. Let $E$ be the
union of **all** the neighborhoods of Critical Products §5,
$$
 E=\bigcup_{\theta}
       \{0\le j<N:\|j/N-\theta\|\le W_{\rm grid}/N\}.
$$
Here $\|\cdot\|$ on turns denotes distance to the nearest
integer. The reduced denominator of $\theta$ is a product
of fewer than $J'$ distinct primes in $(P,U]$, including
denominator one. Thus $|E|=X^{o(1)}$. Let $P_E$ denote the
orthogonal projection in row space onto those frequencies.

At each start compute either of the following.
$$
 \begin{aligned}
  \Gamma_0&=\min_c\|P_E a_c\|_{2,r},\\
  \Gamma_1&=\max_{\|v\|_{2,r}=1,\ P_Ev=v}\min_{\pi}
    \sum_{j\in E}\left|\sum_c\pi_c\,\widehat a_c(j)
                      \overline{\widehat{vF_c}(j)}\right|.
 \end{aligned}
$$
The minimum in the second line uses all probability vectors
on the chosen family. Both extrema exist by compactness.
Point weights and Cauchy give $0\le\Gamma_1\le\Gamma_0\le1$.
Thus $1-\Gamma_0^2$ is the largest mass outside $E$.
The second test also compares phases across the products
up to a common rotation at each frequency, allowing a shared
multiplier in the sparse subspace.

Put $\Gamma=\Gamma_0$ or $\Gamma_1$ and set
$$
        S=\langle\Gamma^2\rangle,\qquad
        D=1-S=\langle2(1-\Gamma)-(1-\Gamma)^2\rangle.
$$
For each fixed $0<\epsilon<p$, with the weights allowed
to differ between lines,
$$
 \begin{aligned}
 \langle g_i\rangle_\omega
       &\ge .8256 D-o(1)\qquad (i=0,1\text{ simultaneously}),\\
 \left\langle\frac{g_0+g_1}2\right\rangle_{\omega_*}
       &\ge\max\big\{.82924 D,\,
              (p-\epsilon)\min(D,1-.156/p)\big\}-o(1),\\
 \langle g_i\rangle_{\omega_i}
       &\ge(p-\epsilon) D-o(1)\qquad (i\text{ prescribed}).
 \end{aligned}                                                   \tag{1}
$$
Section 8 raises the first coefficient from $.8256$ to $.82649$.
All weights may be chosen in $[1,K_\epsilon]$ from the two
finite cosine means on the scan and the taper alone. In the
first line the upper bound is absolute. The
[rational verifier](experiments/paired_fourier_union.py)
checks the numerical inequalities of the proof.

## 2. Projection onto functions of neighboring omitted columns

Write
$$
 b(t)=\mathbb E_r f(t+2rh),\qquad
 V_j(s)=e((Z_L-Z_m)(s+jh)).
$$
Uniformly $W(s)=V_1(s)\overline{V_0(s)}+o(1)$ and
$C_i(t)=\Re(\overline{b(t)}z(t+ih))+o(1)$ by
[Disjoint (5)](paired-disjoint.md).
On any contiguous interval of fixed positive fractional
row length, for distinct fixed offsets $j$ the units $V_j(t+2rh)$ have joint limit
independent copies of
$$
             \beta\delta_1+(1-\beta)\,\mathrm{Haar}.
$$
Also ordinary advance by one squares these units with $o(1)$
mean error on each such piece. These are the column law
and entering-slot bound of [Weighted §2](paired-intact-weighted.md).
They apply on the full row interval too. Consequently $f$
squares with the same mean error since $z$ squares exactly.
Any fixed number of advances is allowed. The proxy
$\widehat g_i=p-C_i$ equals $g_i+o(1)$ uniformly by
[Poisson](paired-poisson.md).

For a row test $H$, allow fixed finite sums of products of
the following uniformly bounded factors.

* A fixed continuous function of finitely many $V_j(t+2rh)$
  at fixed offsets.
* Any row vector approximable to arbitrary fixed accuracy in
  normalized $L^2$ by bounded step functions on a fixed number
  of contiguous intervals. The number can depend on the
  accuracy. For example $b(t+2rh+jh)$ qualifies since a
  shift by $2kh$ changes $b$ by at most $2|k|/N$.
  Arbitrary bounded constants are allowed.

For these tests we have, with inner products linear in their
first argument and $f$ evaluated at $s=t+2rh$,
$$
                |\langle f,H\rangle_r|
                   \le\Gamma_1\|H\|_{2,r}+o(1).                 \tag{2}
$$

Indeed uniformly over the starts and products,
$$
     \|(1-P_E)H\|_{2,r}+\|(1-P_E)(H F_c)\|_{2,r}=o(1).
$$
Approximate the continuous functions uniformly by fixed
Laurent polynomials. Each $V_j$ has the two-column
prime-factor approximation of Critical Products §2 at the
shifted addresses, up to $o(1)$ in row norm. Replacing
$Z_m$ first by $Z_\infty$ costs $O(1/\ln m)$ uniformly.
Each monomial with or without $F_c$ then uses a single
merged product of units over the same primes. Its factors
differ from one on $O(R)$ residue classes per prime.
The hit and truncation proof of Critical Products §2 applies
with changed fixed constants, giving the orthogonal
truncation to degree $<J'$ with $o(1)$ row error. Multiplying
by bounded step functions on a fixed number of intervals
preserves the $o(1)$ tails outside $E$ by the separated-mode
grid tails and absolute cross term estimates there. Let the
approximation errors decrease.

Put $V=H\bar W$, another such test up to uniform $o(1)$
in the factor $\bar W$. Use $P_E V$ as multiplier in
$\Gamma_1$, accounting for its norm by homogeneity.
Replacing it by $V$ costs $o(1)$ since $|F_c|=1$. Also
$(1-P_E)VF_c$ has norm $o(1)$. Thus dropping the outer
moduli and adding back the remaining grid terms gives a
lower bound up to $o(1)$ of
$$
  \left|\sum_c\pi_c\langle a_c,V F_c\rangle_r\right|
       =|\langle z,V\rangle_r|+o(1)
       =|\langle f,H\rangle_r|+o(1)
$$
uniformly in $\pi$, by $a_c\bar w_c=z$ and the prime-factor
approximation. This proves (2), also if $P_E V=0$.

In particular for every fixed $J$, on $J$ consecutive equal
blocks of length $M=\lfloor N/J\rfloor$ in the full row
interval, the projection of $z$ onto block constants has
norm at most $\Gamma+o(1)$. Use $H=W$ times a unit vector
constant on each block and zero on the leftover rows.
Averaging squared norms and translating the blocks back gives
$$
   \left\langle\left|\mathbb E_{0\le k<M}z(t+2kh)\right|^2
   \right\rangle\le S+o(1).
$$
It follows that, for either $i$,
$$
      D\le 2\pi\langle H_i\rangle+o(1),
       \qquad H_i(t)=\mathbb E_r\|Y_i(t,r)\|.                   \tag{3}
$$
Indeed replace both endpoint units in $\langle\mathbb E_r
e(Y_i)\rangle$ by these local averages. For the remote
endpoint slide the row by $k$. For the reference translate
the root by $2kh$ and adjust the row oppositely. This costs
$O(1/J)+o(1)$. Cauchy bounds the resulting modulus by
$S+o(1)$ by translation. Send $J$ to infinity and use
$1-\Re e(y)\le2\pi\|y\|$.

In particular if the intact trial has $e(Y_i)=1$ on
every row at a start for either reference, $z(t+2rh)$
is constant in $r$ there. Taking $H=W$ in (2) forces
$\Gamma_1=1-o(1)$ at that start. This applies to all
signed products at once. In the exact omission test
$a_c=w_c$ the same conclusion follows by taking $v=1$
in $\Gamma_1$ and using the prime-factor approximation
and the tails outside $E$.

### Relation to the Hankel test

If the ordinary single product $a_c=f$ is included then
$$
             \Gamma_1\le\Gamma_0\le\|P_E f\|_{2,r}
                                         \le s(F_0)+o(1)
$$
uniformly, using [Hankel §1](paired-intact-hankel.md)
only for this comparison. Indeed in that note's notation
the Hankel matrix of $P_E f/\|P_E f\|_{2,r}$ has rank
$\le|E|=X^{o(1)}$ and Frobenius norm at most $\sqrt{N/D}$
where $D$ here denotes its number of columns. Its correlation
with the matrix of $f$ differs from the uniform row correlation
by $o(1)$ by Cauchy, since the row density is $N/D=1+o(1)$
except at $o(N)$ endpoints and is bounded everywhere.
The zero projection case is immediate. Thus (1) implies
the corresponding bounds using the Hankel loss.

## 3. The limiting block law

Write $C=\lambda C_i+q C_{1-i}$ for a mixture, with
$\lambda\in[1/2,1]$ and $q=1-\lambda$. In this section
suppose along a sequence that $S\to S_\infty$ and
$$
                 C(t)\ge a>0
     \quad\text{outside normalized taper mass }o(1).             \tag{4}
$$
All arguments also work for convergent mixtures, using a
fixed strict slack in $a$.

Use the block length $M$ of §2 with $J$ fixed sufficiently
large. Take the empirical probability over $0\le k<M$ of
the units $z$ and the raw omission units $V_0$ at all
$t+2kh+lh$, $l\in\mathbb Z$. Keep also $b(t),b(t+h)$
and all their ordinary advances, and include the $J$
blocks of the remote window with the same translates.
Here and below one first uses fixed finite sets of translates
and then a diagonal limit, so all evaluations are in range.
Under the tapered distribution of $t$ pass to a joint weak
limit of these random laws and variables by compactness.

Write $E_\nu$ for the mean inside the local block,
$\mathbb E$ for the outer expectation, and $z_l,V_l$
for the local directions and raw units in it. The following
properties hold almost surely.

* The raw marginal is the product law of §2. Each remote
  block has the same outer distribution as the local one,
  by translation through $O(Nh)$. Shifting $l$ by two
  preserves the empirical law in the limit by reindexing.
* Ordinary advance acts by simultaneous squaring inside
  each empirical law by §2. The joint process is stationary
  in ordinary time by translation of the taper. At parity
  $l\bmod 2$ write $b_l$ for the corresponding limiting
  remote mean. Its advances are the moments at powers of
  two of one probability, by using $f$ in the remote blocks.
* Every supported adjacent pair satisfies
$$
      \Re\big(\overline{b_l}
              (\lambda z_{l+i}+qz_{l+1-i})\big)\ge a-2/J .
                                                                  \tag{5}
$$
  This follows by translating (4) to the local sites and
  sliding $b$ at cost at most $2/J+o(1)$. The exceptional
  proportion tends to zero in mean. The inequality is
  closed and holds at all ordinary advances on taking the
  countable intersection. Thus each successive test uses
  the corresponding powers of the local directions.

Put $W_l=V_{l+1}\overline V_l$,
$Q_l=\mathbf1_{W_l=1}$, and
$$
       q_l=E_\nu(z_l\mid Q_l=1),\quad
       u_l=E_\nu(z_l\mid Q_l=0),\qquad
       \eta_l=E_\nu(z_l\mid Q_l).
$$
The atom probability is $p$ and the complementary marginal
of $W_l$ is uniform. By (2),
$$
       S_\infty\ge\mathbb E E_\nu|\eta_l|^2
                =p\,\mathbb E|q_l|^2+(1-p)\,\mathbb E|u_l|^2 .
                                                                  \tag{6}
$$
Indeed in the full window use the two tests $W_l Q_l$
and $W_l(1-Q_l)$ per block, translating the base to the
specified parity first. Implement the atom by continuous
cutoffs near one in $W_l$, narrowing after the limit.
For fixed $J$ the limiting Gram matrix tends to diagonal
with entries $p/J,(1-p)/J$ per block, uniformly since
the marginal is fixed. The correlations with $f$ tend
to $p q_l/J,(1-p)u_l/J$ on the corresponding blocks.
Thus the squared projection is the average of their
$E_\nu|\eta_l|^2$, bounded in outer mean by $S_\infty$.
Translation yields (6).

If the support of $z_l$ is countable in almost every
block, then
$$
              E_\nu(z_l W_l)=p q_l .                           \tag{7}
$$
Indeed off the atom, at each fixed direction the restricted
$W_l$ measure is dominated by Haar. The integral of
$(z_l W_l)^{2^j}$ there tends to zero by Riemann–Lebesgue
and summability over the directions. The full off-atom
integral has the same distribution for every $j$ by
stationarity, since squaring preserves the atom up to
null sets. This proves (7). It holds on every translated
block, so $B_l=b_l/p$ is the average of the $J$ remote
values of $q_l$. In particular
$$
              \mathbb E|B_l|^2\le \mathbb E|q_l|^2 .            \tag{8}
$$
Also $B_l$ and its advances are moments at powers of two
of one probability, obtained by averaging the conditional
remote laws of $z_l$ on $Q_l=1$.

### An individual reference

For $\lambda=1$ the countable support property holds for
every fixed $a>0$ and sufficiently large $J$. At each
advance the distinguished directions lie in an arc of
length $1/2-\sigma$ for fixed $\sigma>0$ by (5).
Two points ending at advance $j$ in the same arc of length
below $\sigma$ must have had initial distance at most
$2^{-j}\sigma$. Indeed at every backward step the other
inverse branch is excluded by the upper bound $1/2-\sigma$
on distances. Cover the terminal circle by a fixed finite
number of short arcs and let $j$ grow. This gives finite
support, with either parity covered by the choice of $l$.

Condition (5) separately on $Q_{l+i}=1,0$. Using Cauchy,
(8) and translation by $h$ to identify the outer laws at
the two parities gives, with $U=\mathbb E|u_0|^2$ and
$Q=\mathbb E|q_0|^2$,
$$
       a-2/J\le p\sqrt{Q\min(Q,U)}
             \le p\big(pQ+(1-p)U\big)\le p S_\infty .
$$
The middle inequality uses $p\ge1/2$. Letting $J$ grow
proves $a\le p S_\infty$ for each prescribed reference.

## 4. Countable supports for a mixture

For sufficiently large fixed $J$ the conclusion (7)
holds in each of two ranges of (4),
$$
     a>.2243\quad\text{for all mixtures},\qquad
     a>.156\quad\text{for }\lambda=1/2.                         \tag{9}
$$
In each case take $J$ large enough to absorb $2/J$
in the strict slack. Rotate the dominant direction to
one and, reflecting if necessary, let the other be
$e^{\mathrm iD_0}$ for $0\le D_0\le\pi$. With $x$ the
radian angle of a remote sample after this rotation,
the tests of (5) through two advances have the form
$$
  C_j'=\mathbb E_x\big(\lambda\cos(2^j x)
                  +q\cos(2^j(x-D_0))\big),\qquad j=0,1,2.
$$

### Dominant weight at least $.555$

Use the first range and put $a_0=.2243$. If
$\mathbb E_x e^{\mathrm i x}=-u+\mathrm i v$ with $u\ge0$,
then writing $c=\cos D_0$, $g=\sin D_0$ we must have
$qg>0$ and $v\ge(a_0+(\lambda+qc)u)/(qg)$.
Put $H=|\lambda+q e^{-2\mathrm iD_0}|$ and
$K=\lambda+q\cos(2D_0)$. The centered second moment
has modulus at most $1-u^2-v^2$, so
$$
 C_1'\le H-(\sqrt{H+K}\,v-\sqrt{H-K}\,u)^2
        \le H-(H+K)a_0^2/(q^2g^2).
$$
For the last step use $H\ge |c|$, $K\ge H^2$ and
$(\lambda+qc)/(qg)\ge\sqrt{(1-|c|)/(1+|c|)}
\ge\sqrt{(H-K)/(H+K)}$. Since $1-H^2=4\lambda qg^2$
and $K-H^2=2q(2\lambda-1)g^2$, this gives
$$
 C_1'\le H-\frac{4\lambda a_0^2}q\frac H{1-H}
             -\frac{2(2\lambda-1)a_0^2}q
       \le(1-2a_0\sqrt{\lambda/q})_+^2
             -\frac{2(2\lambda-1)a_0^2}q<a_0 .
$$
The last bound uses monotonicity and the check at $.555$.
This contradiction forces strictly positive projection
of the dominant direction, with uniform margin by
compactness. The individual arc argument of §3 applies.

### A three-time test

For $1/2\le\lambda\le.555$ in the first range we have
$d=D_0/(2\pi)<7/17$. Indeed for $d\ge.44$ even
$|\lambda+qe^{-\mathrm iD_0}|<.2243$. For
$7/17\le d\le.44$ the verifier checks
$$
 \lambda F(y)+qF(y-d)<.2243,\qquad
 F(y)=.862\cos(2\pi y)+.062\cos(4\pi y)+.076\cos(8\pi y)
$$
on the whole circle. It suffices to use the endpoint
weights and mesh $1/1088$ in the two arguments $y,d$.
Each separate second derivative has modulus below $100$,
so the interpolation cost is at most $200/(8\cdot1088^2)$.
The checker uses degree-20 upper Taylor bounds on
$[0,\pi]$ at folded angles with a lower bound for $\pi$.
Set $y=x/(2\pi)$ and integrate to contradict the three
tests.

For the equal mixture we will use the following bounds
at two different stages. With any remote probability
as above, all three $C_j'\ge t_*$ imply
$$
        d<7/17\quad (t_*=.156),\qquad
        d<.4\quad (t_*=.1868).                                 \tag{10}
$$
Write $w=\cos(\pi d)$ and let $X_0$ be the real part
of the remote unit rotated against the shorter bisector.
Then $C_j'=T_{2^j}(w)\mathbb E_x T_{2^j}(X_0)$ with
$T_k(\cos x)=\cos(kx)$. In the forbidden ranges
$t_*\le w\le.274$ or $t_*\le w\le.31$ respectively.
Hence
$$
 Q=\mathbb E_x X_0^2\le q(w)=\frac{1-t_* /(1-2w^2)}2,\qquad
 \mathbb E_x X_0^2(1-X_0^2)\le v(w)=\frac{1-t_* /(1-8w^2+8w^4)}8 .
$$
Under reweighting by $(1-X_0^2)/(1-Q)$ the mean of
$|X_0|$ is at most $u=\sqrt{v(w)/(1-Q)}$. The identity
$r=r^2+(1-r^2)r/(1+r)$ and concavity of $r/(1+r)$
give $\mathbb E_x|X_0|\le(Q+u)/(1+u)$. On each interval
$[l,y]$ with cuts $.156,.25,.27,.273,.274$ in the first
case or $0,.31$ in the second, the verifier checks
$$
       t_*>yq(l),\qquad (t_*-yq(l))^2(1-q(l))>v(l)(y-t_*)^2.
$$
Since $q(w),v(w)$ decrease, these contradict the first
projection $w\mathbb E_x X_0\ge t_*$. Here $q(w)$ denotes
only the displayed function in this test.

### Countability

Thus in the remaining cases the distance between adjacent
endpoints under all advances stays below $7/17$.
Only countably many initial distances do this. Indeed
if $d\in[.4,7/17)$ then after three iterations of folded
doubling the distance is $8d-3\in[.2,5/17)$. It must be
below $1/4$ or the next distance exceeds $7/17$.
Thus after four iterations the displacement from $.4$
has multiplied by $16$, forcing $d=.4$ by iteration.
If all distances stay below $.4$, once a positive distance
reaches $1/4$ it remains above $1/4$, since a drop into
$(.2,.25]$ gives a forbidden next value. Expansion by
$d\mapsto1-2d$ forces $d=1/3$ from that point on.

At fixed signed difference, the combined direction in (5)
is the dominant unit times a fixed factor of modulus at
most one at each advance. The same short-arc argument as
in §3 gives only finitely many directions in this class.
This proves (9).

## 5. The equal mixture above $.156$

For $\lambda=1/2$ and $a>.156$ in (4) we prove
$$
                           a\le p S_\infty .                    \tag{11}
$$
Put $T=(a-2/J)/p>.1868$ for $J$ sufficiently large. By
(7) divide (5) by $p$ and use the moments $B_l$ of §3.
Now the second part of (10) puts the distance between
adjacent endpoints below $.4$ at every advance. As just
proved, each distance eventually belongs to $\{0,1/3\}$.
By stationarity it is already in that set almost surely.
Thus every edge consists of equal endpoints $z$ or a pair
$m e(\pm1/6)$ at a unit bisector $m$. The tests are
$$
       \Re(\overline{B_l}z)\ge T,\qquad
       \Re(\overline{B_l}m)\ge2T                                \tag{12}
$$
respectively. Under ordinary advance $z\mapsto z^2$ and
$m\mapsto-m^2$.

Write $E_l$ for the average over the two parities. Define
$$
   \alpha_l=2-Q_l/p,\qquad
   L_l=\tfrac12\big(E_\nu[\alpha_l|\eta_l|^2]+|B_l|^2\big).
$$
By (6) and (8), $\mathbb E E_l L_l\le S_\infty$,
since $E_\nu[Q_l|\eta_l|^2]/p=|q_l|^2$. We prove
$E_l L_l\ge T$ in almost every block.

### Possible cosets of cube roots

At a fixed parity consider all edges of positive probability.
They have full total mass by §4. The set of equal directions
lies in a single coset of the cube roots of unity. Indeed
average any two equal tests in (12) at each advance and
apply (10) at $.1868$. Their distance eventually belongs
to $\{0,1/3\}$. This holds from the start by stationarity.
More precisely, draw two independent edges from the block.
Equality of endpoints within an edge is invariant under
advances. The exceptional probability is stationary and
tends to zero, covering all positive-mass pairs.

All mixed bisectors also lie in one coset, even after
adjoining the bisector of each pair of distinct equal
directions. Such an added bisector satisfies the second
test of (12) by averaging, and also evolves by
$m\mapsto-m^2$. Two bisectors are at distance at most
$\arccos(2T)/\pi<.4$ at every advance, so apply the
same stationarity argument, using two independent edge
draws to produce an added bisector.

The endpoint coset is determined by $z_l^3$ and is constant
along a chain. Every parity sees the same collection of
endpoint cosets. As each mixed edge has endpoint cube
$-m^3$, there are at most two cosets in all.

### One coset

Consider either parity. If all its edges are equal, then
$\Re(\overline{B_l}\eta_l)\ge T$ on both pieces of the
conditioning. Since $\alpha_l>0$ has mean one, this gives
$L_l\ge T$ by the arithmetic-geometric mean.
If there are two distinct mixed bisectors, their sum is a
unit, so $|B_l|\ge4T$ and $L_l\ge8T^2>T$. Otherwise
there is one mixed bisector $m$. Every endpoint lies in
its pair, since the third direction $-m$ cannot occur in
an equal edge by (12). Thus $|\eta_l|\ge1/2$, giving
$L_l\ge1/8+2T^2\ge T$.

### Two cosets

At each parity one coset supplies equal edges and the
other mixed edges. There can be only one mixed bisector,
even including the added bisectors. Indeed suppose $m,n$
were distinct with $m$ from a mixed edge. Then $c=m+n$
is a unit, with $\Re(\overline{B_l}c)\ge4T$ and advance
$-m^2-n^2=c^2$. Also $c=m e(\pm1/6)$ lies in the mixed
endpoint coset. For any equal direction $z$ average the
tests of $c,z$, giving threshold $5T/2$. By (10) their
distance stays below $.4$ and is already zero or $1/3$
by stationarity, a contradiction. The stationarity step
again takes independent edge draws. A second equal
direction would supply an added bisector with different
cube, so there is also just one equal direction per parity.

The sum $z_l+z_{l+1}$ on each chain is therefore determined
by the coset and the parity of $l$. Hence $z_{l+2}-z_l$
is constant at fixed parity, forcing $z_{l+2}=z_l$ by
boundedness. In particular $\eta_l=Z_l^*=E_\nu z_l$.
To see this, average $z_l Q_l$ under shifts by two sites.
The direction is unchanged and the translates of $Q_l$
are independent Bernoulli variables of mean $p$, whose
average converges in $L^2$ to $p$. Reindexing invariance
gives $E_\nu(z_l Q_l)=p E_\nu z_l$.

Finally average the two edge tests, recalling that
the mean of their endpoint average is the same at either
parity. Then
$$
 T\le \Re\big(\overline{E_l B_l}\ E_l Z_l^*\big)
   \le \tfrac12 E_l(|B_l|^2+|Z_l^*|^2)=E_l L_l.
$$
This proves $T\le S_\infty$ in all cases after outer
averaging. Let $J$ tend to infinity to obtain (11).

## 6. A projection bound for arbitrary mixtures

Return to $C=\lambda C_i+q C_{1-i}$ with $q=1-\lambda$.
We give a weight for each mixture satisfying
$$
              \langle C\rangle_w\le .86165 S+o(1).              \tag{13}
$$
For the equal mixture the constant improves to $.86094$.
Under hypothesis (4) with $a>.2243$ we also prove
$$
                           a\le .83784 S_\infty .               \tag{14}
$$

### Translating the second reference

Write $j=(1-2i)h$, $x=t+ih$. For the weight at start
$t$ order the raw units by
$$
      V_l=e((Z_L-Z_m)(t+2ih+lj)).
$$
Thus $W(x)$ equals $V_1\overline V_0$ or its conjugate
up to $o(1)$ according to the orientation.
Use a positive bounded weight $w(t)$ of limiting mean one
on finitely many of these units, and $w_-=w(t-j)$.
Let $\chi(x)$ be either the constant one or the indicator
of $W(x)=1$ in the limiting law, using the latter only
under (4) in the range (9). Write $\mathbb E_0$ for the
independent raw-unit law of §2. Put
$$
 \begin{aligned}
 P_0 &=\mathbb E_0\chi,\qquad n=\mathbb E_0(\lambda w+q w_-)^2,\\
 m_0 &=\mathbb E_0\chi W(x)(\lambda w+q w_-),\\
 B_*(t)&=\lambda w(t)b(t)+q w(t-j)b(t-j),\qquad
 B_*'=\langle |b|^2\rangle .
 \end{aligned}
$$
Here $W(x)$ in the limiting formulas denotes the corresponding
ratio. Assume the two unmixed expectations in $m_0$ are
nonnegative real. We claim
$$
          \limsup\langle w C\rangle
             \le \tfrac12(m_0+\sqrt{nP_0}) S_\infty             \tag{15}
$$
along convergent sequences. For indicators use fixed continuous
approximations and narrow after the limit. The raw law gives
their means and moments on each fixed fractional row interval
and also in tapered means, by averaging along such intervals
and translating.

Translate the second reference by $j$ to get
$$
       \langle w C\rangle
            =\Re\langle z(x)\overline{B_*(x-ih)}\rangle+o(1).
$$
In (2) at $s=t+2rh$ use
$$
          H=W(s) B_*(s-ih)+\sqrt{n/P_0}\,\chi(s)b(t).
$$
After averaging, the real correlation is
$\langle wC\rangle+\sqrt{n/P_0}\,B_*'+o(1)$, by translation
in the first term and the definition of $b$ in the second.
For the atom test in the second term, (7) shows that omitting
the off-atom part of $f$ makes no change in the limit.
Indeed partition the remote interval into the $J$ blocks
of §3, using (7) inside each. The fixed marginal controls
the cutoff error uniformly before narrowing.

The mean squared test norm is at most
$(2n+2m_0\sqrt{n/P_0}) B_*'+o(1)$. To see this, freeze the
sliding $b$ factors on sufficiently short fixed fractions
of the rows and replace products of the raw functions by
their limiting means. Each product of two $b$ factors
has averaged modulus at most $B_*'+o(1)$ by Cauchy and
translation. All cross coefficients are nonnegative by
positivity of $w$ and the hypothesis on $m_0$. Now shrink
the fractions. Averaging (2) and applying Cauchy gives
$$
 \langle w C\rangle+\sqrt{n/P_0}\,B_*'
         \le\sqrt{(2n+2m_0\sqrt{n/P_0})B_*' S}+o(1).
$$
Completing the square proves (15).

### Explicit choices

Divide $[1/2,1]$ into 20 equal closed intervals and use
the midpoint $r$ of an interval containing $\lambda$.
Write $e_0=r^2+(1-r)^2$ and $a_0=r(1-r)$. Define
$$
    u=\frac{e_0 r-a_0}{e_0^2-a_0^2},\qquad
    v=\frac{e_0-a_0r}{e_0^2-a_0^2},\qquad
    L_*=(qu)^2+(\lambda u+qv)^2+(\lambda v)^2.
$$
For (13) take $\chi=1$, $k=1.14$,
$U_l=\Re V_l-\beta$ and
$D_l'=\Re((V_{l+1}-\beta)\overline{(V_l-\beta)})$. Use
$$
               w=1-k\beta(u U_0+v U_1)-D_0'.
$$
Since $-2\beta U_l=|V_l-\beta|^2-(1-p)$, completing a
square in $|V_1-\beta|$ gives
$$
 w\ge 1-k(u+v)(1-p)/2
       +\min(0,ku-1/(kv))(1+\beta)^2/2>.07 .
$$
The centered terms $U_l,D_l'$ are pairwise orthogonal
by independence and centering. Also
$\Re W(x)-p=\beta(U_0+U_1)+D_0'$ in the limit. The
variance of $\beta U_l$ is $h_0=p((1+\beta)/2-p)$
and that of $D_l'$ is $h_1=(1+p)/2-p^2-2h_0$.
Conjugation symmetry removes imaginary cross moments.
Thus
$$
   n=1+k^2 h_0 L_*+h_1(\lambda^2+q^2),\qquad
   m_0=p-kh_0(\lambda u+v)-h_1\lambda .
$$
Both unmixed means are positive since $p-kh_0(u+v)-h_1>0$.
The verifier checks the coefficient in (15) is below $.86165$.
For the equal mixture use instead
$$
       w=1-2k\beta U_1-(D_0'+D_1')/2.
$$
This is at least $1-k(1-p)-(1+\beta)^2/(4k)>.008$ by
completing a square in $|V_1-\beta|$. Here
$$
        n=1+2k^2h_0+3h_1/8,\qquad m_0=p-2kh_0-h_1/2
$$
and the two unmixed means coincide. This gives $.86094$.

For (14) use $\chi=\mathbf1_{W(x)=1}$, $X_l=\mathbf1_{V_l=1}$
in the limiting law and
$$
     w=1-(u(X_0-\beta)+v(X_1-\beta))/\beta>.79 .
$$
The continuous approximations to the indicators can be
taken in $[0,1]$, preserving the lower bound. Since
$\chi=X_0 X_1$ almost surely,
$$
   P_0=p,\quad n=1+(1-\beta)L_*/\beta,\qquad
   m_0=p-\beta(1-\beta)(\lambda u+v).
$$
Both unmixed means are positive. Here (15) gives
coefficient below $.83784$, proving (14) since (4) implies
the limiting weighted mean is at least $a$. In both
interval checks it suffices to verify the two endpoints
in $\lambda$ since $m_0$ is affine and $\sqrt n$ is a norm
of an affine vector.

## 7. Finite weights for the signed gains

For any mixture the signed gain equals $p-C+o(1)$
uniformly. Within a fixed box $1\le\omega\le K$ we may
therefore maximize the normalized mean of the observable
proxy $p-C$. All weights used to lower bound that maximum
may be rescaled into a common box by positivity and uniform
bounds.

We first handle $D\le.4$ simultaneously for every mixture.
Use [Adaptive §4](paired-intact-adaptive-weight.md) at
threshold $.6255$. If $\lambda\ge2/3$ use the event
$\mathcal E=\{p-C_i>.6255\}$, otherwise use
$\mathcal E=\{p-(C_0+C_1)/2>.6255\}$. On either chosen
event $p-C>.36$ by the calculation there. With
$u_*=\langle\mathbf1_{\mathcal E}\rangle$,
Adaptive (7), (9) and our (3) give
$$
       D\ll u_*+o(1),\qquad \langle p-C\rangle\ge-O(u_*)-o(1).
$$
Thus the weight $1+L_1\mathbf1_{\mathcal E}$ gives gain
at least $pD-o(1)$ with a sufficiently large absolute
$L_1$, since $.36>.4p$.

For $D>.4$ we use the following direct consequence of
compactness. If along all convergent sequences satisfying
(4) with $a>a_*$ one has $a\le A_* S_\infty$, then
for every fixed $\delta>0$ a bounded weight gives gain
at least
$$
                 p-\max(a_*,A_* S)-\delta-o(1).                 \tag{16}
$$
Indeed the event $C<\max(a_*,A_* S)+\delta/2$ has mass
bounded below uniformly. Otherwise pass to a sequence
with vanishing mass and convergent $S$ and mixture.
A fixed $a$ strictly between the limiting maximum and
that maximum plus $\delta/2$ contradicts the hypothesis.
Boost this event by a sufficiently large fixed factor.
Uniformity applies over the indicated mixtures in each
application.

For the prescribed reference take $(a_*,A_*)=(0,p)$ by
§3. For the equal mixture use $(.156,p)$ by (11).
Choose $\delta$ sufficiently small in terms of $\epsilon$,
using $D>.4$. This gives both bounds with coefficient
$p-\epsilon$ in (1). For the equal mixture also take
the maximum of (16) and $p-.86094 S-o(1)$ from (13).
This gives $.82924 D-o(1)$ since
$$
         (p-.156)/(1-.156/.86094)>.829245 .
$$
Indeed use (13) up to $S=.156/.86094$ and (16) afterwards
with a sufficiently small fixed $\delta$.

For all mixtures use $p-.86165 S-o(1)$ from (13)
when $D\ge.7396$, since $p-.86165(1-D)>.8256D$
there. On $.4<D<.7396$ use (16) with
$(a_*,A_*)=(.2243,.83784)$ by (14), since throughout
the closed interval
$$
            p-\max(.2243,.83784(1-D))>.82562 D .
$$
This proves the desired lower bound for each mixture
in a common bounded box.

Finally choose the weight maximizing the lesser of the two
normalized proxy means in this box. The normalized measures
obtained by weighting the taper form a compact convex set,
since normalizing sends each segment onto the segment of
its two normalized endpoints. By minimax the value equals
the minimum over mixtures of their separately maximized
means. Thus one weight gives the first line of (1).
Maximizing the appropriate single proxy proves the remaining
lines with finite rules, since every normalized proxy error
is $o(1)$. This completes the proof.

## 8. Stronger simultaneous coefficient using the inverse sign

Using [Inverse Sign](paired-intact-inverse-sign.md), the
first coefficient in (1) can be increased to **$.82649$**.
The proof of that input uses the setup of §3 through (5).
The only further conclusion we need is (7) for every mixture
in (4) when $a>.20816$, taking $J$ large enough that
$a-2/J>.20816$. Indeed at a fixed parity the $W_l$ are
independent ratios on disjoint pairs of raw units with
the required atom and Haar law. We may include one ordinary
predecessor by the same diagonal compactness as in §3.
Reverse the indexing of the chains for dominant reference
one, with the parity of $b_l$ indexed at the physical start.
Thus the hypotheses of Inverse Sign hold. Its vanishing
of the off-atom mean suffices for the atom test in (15),
without requiring countability of the support at this
lower threshold.

Consequently (14) applies whenever $a>.20816$. For $D>.4$
take the larger of (13) converted to a signed gain and
(16) with this threshold. Before the arbitrarily small
slack in (16) the resulting lower bound is
$$
      \max\{p-.86165 S,\ p-\max(.20816,.83784 S)\}.
$$
Up to $S=.20816/.86165$ use the first bound. The ratio
to $D=1-S$ decreases to
$$
                (p-.20816)/(1-.20816/.86165)>.826496 .
$$
From there until $S=.60$ the same ratio for the second
bound is minimized at one of the two endpoints, and
$(p-.83784\cdot.60)/.40>.826496$. The fixed slack thus
permits $.82649$. Use the same small-$D$ and minimax
arguments as in §7. This retains the common weight for
both references and all the sparse Fourier tests.
