# Excess over the omitted error in the fourteen-function fit

The least squares test [Fourteen](paired-intact-fourteen.md)
on the actual lists has squared error at least a constant
times $1/(m^2\ln m)$ unconditionally. The omitted lists
themselves have an error of this order. We evaluate it
up to relative $o(1)$ and bound the **excess** on the
actual lists from both sides, down to the taper boundary cost.
For the lower comparison we change the prime factors at
a single address leaving each terminal sum under a time shift.

## 1. Results

Use [Charge §1](paired-intact-charge.md) with the central
plateau or the full interval. Use Fourteen's notation
$s=t+2rh$, $f=e(D_L(s))$, $z=e(D_\infty(s))$, $W=f\bar z$,
$V_j=e((Z_L-Z_m)(s+jh))$ for $-1\le j\le2$, $W_*=V_1\bar V_0$,
and its fourteen empirical predictors on $K$ consecutive pieces
of as equal sizes as possible.
Here use a fixed partition at all starts with
$1\le K\le m$. For each piece write $\mathbb E$ for the
uniform mean on it. In an outer average $\langle\cdot\rangle$
choose the piece proportional to length and $t$ by the taper.
Let $P_t$ project onto the fourteen predictors divided by
$W_*$. Its range contains one. Set $D=D_K$ of
[Single Fit](paired-intact-single-fit.md) and write
$$
 \begin{aligned}
 R_{14}(F)&=\left\langle\|(1-P_t)(F\overline{W_*})\|_2^2\right\rangle,
 &D&=\langle\operatorname{Var} z\rangle,\\
 D'&=\left\langle\|(1-P_t)z\|_2^2\right\rangle,
 &\eta&=D_\infty(s)-D_m(s),\quad B=\ln m.
 \end{aligned}
$$
Thus $R_{14}(f)$ and $R_{14}(W)$ are the Fourteen errors of the
unchanged $e(A_i)$ and $e(U_i)$, respectively, for either
reference. We have
$$
 \boxed{\begin{aligned}
 D'&\le D\ll\sqrt B\,D'+\mathcal B/T,\\
 R_{14}(f)&=R_{14}(W)+D'+O(D/B+\mathcal B/T),\\
 R_{14}(W)&=(4\pi^2+o(1))\langle\operatorname{Var}\eta\rangle
                    \asymp 1/(m^2 B).
 \end{aligned}}                                                  \tag{1}
$$
In particular $R_{14}(f)\gg1/(m^2B)$ unconditionally, and
$$
    R_{14}(f)-R_{14}(W)\ge (1-O(B^{-1/2}))D'-O(\mathcal B/T).                \tag{2}
$$
Since the excess is at most $(1+O(1/B))D+O(\mathcal B/T)$,
Single Fit §4 with its coefficients $.65464,.7264$ for $D$
gives both original signed gains under a common bounded weight
$$
 [g_i]_\omega\ \ge\ c\,(R_{14}(f)-R_{14}(W))-O(\mathcal B)                 \tag{3}
$$
with $c=.6546$, or $.7263$ when $K\to\infty$ at any
prescribed lower rate. As in Single Fit the omitted error
can use $D_{4m}$ instead of $D_\infty$ for $O(X^{-3})$
extra error. The gains always use true omissions. These
results leave open whether there is positive excess above
the error terms. If the complete phases coincide then
$D=0$ and both fits have exactly the same error.

## 2. Short arithmetic reports and empirical thresholds

We first justify the row model used below for the terminal
units at $t,t+1$. All limits are uniform in the legal trial,
start and piece. Write $p_*$ for the step prime. Let
$$
 a_{j,\sigma,v}=s+jh+\sigma+v,\quad
 j=-1,0,1,2,\quad \sigma=0,G,\quad L+1\le v\le m+1 .
$$
These $O(B)$ addresses are distinct by legality. By
[Disjoint (2)](paired-disjoint.md),
at each address $a$ the proper-divisor input equals
$$
 V(a)=aF_P(a)\left(1-\prod_{p>P,\,p\mid a}(1-1/p)\right)-\chi(a).
$$
Freeze the **magnitude** $a$ at $a^0=t+jh+\sigma+v$,
and truncate the product to $p\le m^{20}$. In all terminal
units this costs $O(m^{-16})$ pointwise, by
$X2^{-L}\le m^2$, $Nh/X=X^{-.055+o(1)}$ and $O(m)$ factors
per address. The $F_P,\chi$ and $p_*$ tests are row-constant.
At every other prime $P<p\le m^{20}$ record the addresses hit.
These records can be coupled with independent uniform row
residues at the primes with error smaller than any power
of $1/m$.

Indeed there are $O(B)$ active classes per prime and total
mean $O(B)$ by Mertens. Invert the joint hit probabilities
by inclusion-exclusion through $k=\lceil B^2\rceil$ hits.
For either model the total error is
$O(3^k\mathbb E\binom{H}{k})$ with $H$ the number of
active primes, by bounding the sum of partial terms of
the inversion on $H\ge k$ by $3^k\binom Hk$. In the product model the moment is at most
$(O(B))^k/k!$, and all rounding costs, there and in the
inversion, are bounded by
$(O(B)m^{20})^{O(k)}/(N/m)=X^{-.8+o(1)}$ by CRT.

Use Fourteen's original empirical thresholds for $X_j,Q$
also in the product model. To keep indicator errors below
$o(B^{-1/2})$ including ties, fix a unit $V_j$ or $W_*$
at one start. Choose the $m-L$ addresses in its $j$-column
on side $0$ (use $j=0$ for $W_*$). At $m^3<p<m^4$ delete
$p_*$ and all primes dividing any address difference,
of reciprocal cost $O(B^2m/m^3)$. The active classes left
are distinct. Greedily divide the primes into $\asymp B$
batches of reciprocal mass $\asymp1/B$ by Mertens.

In any batch the event of exactly one active prime with
hit at one of the chosen addresses has probability bounded
below by an absolute constant, by multiplying the no-hit
probabilities and summing hit odds. Thus except on probability
$\exp(-\Omega(B))$ some batch succeeds. Take the first such
batch, fix its hit address and reveal all other batches and
outside records. The conditional prime probabilities are
proportional to $1/(p-d)$ for $d$ the number of addresses,
so each is $O(B/m^3)$. The relevant unit in turns has form
$c\pm b/p$ modulo one. Here $b$ is $2^{-\text{depth}}a^0 F_P(a)$
times a product of remaining prime factors $1-1/q$, so
$b\gg 1/B$ by Mertens through $m^{20}$ and $b\ll m^2$.
The possibilities are therefore separated on the circle
by $\gg m^{-8}/B$. Any arc of length $O(m^{-15})$ has
mass $o(B^{-1/2})$, including the arcs around the two
threshold boundaries. This proves the assertion, allowing
either convention at ties in the product model.

Finally on each piece the joint law of $(V_j,X_j,Q)$
at one time tends to
$$
 V_j\ \text{independent with law}\quad
       \beta\delta_1+(1-\beta)\mathrm{Haar},\qquad
 X_j=\mathbf1_{V_j=1},\qquad Q=X_0X_1,                           \tag{4}
$$
where $\beta=e^{-1/(16\ln 2)}$. Indeed the full-interval
limit is [Fourier Union §2](paired-intact-fourier-union.md)
and Fourteen §2, and the product-model comparison just proved
uses the same frozen model and empirical thresholds on every
piece. All threshold radii tend uniformly to zero.
The fourteen divided predictors have uniformly invertible
Gram matrix. In the limit on the stratum of four continuous
variables the trigonometric terms are independent by Fourier
uniqueness, including $\bar W_*$ and $\Re W_*$. Then the
four single-atom strata give independence of their indicator
terms, followed by the two-atom stratum at $0,1$ for
$Q\bar W_*$. Thus for any fitted function, its coefficient
norm is $O(1)$ times its $L^2$ norm. Its nonconstant
coefficients are $O(1)$ times its standard deviation.

## 3. Moving an outgoing address

For each $j$ separately take the target $a=a_{j,0,L+1}$,
and primes
$$
    m e^{\sqrt B/16}<p\le m e^{\sqrt B/8}.
$$
Delete all primes dividing a difference between the target
and another address. At most $O(Bm)$ primes are deleted,
and the remaining reciprocal mass is $\asymp B^{-1/2}$
by partial summation of the prime number theorem.
These primes are below $p_*$. In the independent model
condition on no hit at the target from this band, an event
of probability $1-O(B^{-1/2})$. Select a band prime $p$
independently with probabilities proportional to $1/(p-1)$
and replace its residue by the target hit. The resulting
law is exactly that conditional on **one** target hit, an
event of probability $\asymp B^{-1/2}$. Before replacement
this residue had no hit at any other address except on
probability $O(B/m)$. Thus with probability $1-o(1)$,
all units and indicators of $t+1$ are unchanged, as are
those at $t$ unrelated to $V_j$. The value of $V_j$ at $t$
is multiplied by $e(u R_a/p)$, where
$$
       u=2^{-L-1}a^0F_P(a),\qquad
       R_a=\prod_{q>P,\,q\mid a,\ q\le m^{20}}(1-1/q)
$$
in the pre-switch model. The sign is positive because
$Z_L-Z_m$ at side $0$ has positive coefficients.
Here $\mathbb E(1-R_a)\ll 1/(mB)$ by
$\sum_{q>P}1/q^2\ll1/(mB)$ and the fixed $p_*$ term.
Consequently the change in turns equals $u/p+o_{\Pr}(1)$.

The subsequential limiting laws of $e(u/p)$ have bounded
density with respect to Haar, uniformly. Indeed
$m e^{\sqrt B/4}/B\ll u\ll m e^{\sqrt B/4}$. On a dyadic
piece $D<p\le 2D$ of the band the preimage of a **fixed**
arc of length $\epsilon>0$ in turns is covered by
$O(u/D)$ intervals of length $O(\epsilon D^2/u)$.
The Brun–Titchmarsh upper bound on each such interval
uses a log comparable to $B$, giving $O(\epsilon/B)$
reciprocal mass per dyadic piece. Sum and divide by the
band mass, then use the open-set inequality for limits.
The angle is asymptotically independent of the baseline
variables at $t$ by the independent choice of $p$.

Thus along any subsequence with a limiting angle law,
the paired observation at $t$ has the following limit.
Take (4), rotate coordinate $j$ by an independent angle
of that law, and reevaluate (4)'s indicators. This last
rule holds because the rotated coordinate and, when
affected, the rotated ratio have no atom at one and the
empirical thresholds shrink. Other indicators keep their
previous values. All assertions here concern the arithmetic
model of §2 alone. The complete phase $z$ has not been
replaced by any model.

## 4. A relative inequality for the complete phase

On a piece set
$$
    H_t=P_t z,\qquad
    d_t=\operatorname{Var}z,\qquad
    r_t=\mathbb E|z-H_t|^2 .
$$
Refer to the coefficient formula for $H_t$ also on model
data, with coefficients unchanged. The coefficients are
bounded, and the nonconstant ones are $O(\sqrt{d_t})$.
The exact squaring of $z$ in time gives on the actual rows
$$
           \mathbb E|H_{t+1}-H_t^2|^2\ll r_t+r_{t+1}.
$$
For adjacent starts within the scan transfer this estimate
to the independent model by §2. The additive cost is
$o(B^{-1/2})(d_t+d_{t+1})$, allowing an absolute factor
on the right, because each nonconstant basis function
changes by $O(m^{-16})$ off an event of probability
$o(B^{-1/2})$. Apply the transferred bound on both ends
of the coupling of §3, losing $O(\sqrt B)$ from conditioning.
The model $H_{t+1}$ is unchanged on the switch except on
probability $O(B/m)$, and on that event its change costs
$O(\sqrt{d_{t+1}})$. Consequently for the paired values
$H_t,H_t^{(j)}$ at time $t$ in that coupling,
$$
 \sum_j\mathbb E_{\rm pair}
       |H_t^2-(H_t^{(j)})^2|^2
       \ll\sqrt B\,(r_t+r_{t+1})+o(1)(d_t+d_{t+1}).              \tag{5}
$$

Under (4) take the span of pairwise products of the
divided predictors. The sum of squared changes from the
four rotations of §3 is a quadratic form with kernel
only the constants, modulo equality almost everywhere.
Indeed, fixing the other coordinates, on Haar samples
the function is a Laurent polynomial away from finitely
many exceptions. Invariance under almost every rotation
from a nonatomic law forces all nonconstant Fourier
coefficients to vanish. Rotating from the atom at one
forces its value to be the same constant. This applies
in every coordinate under the product law. The form
respects equality almost everywhere since each rotated
law is absolutely continuous with respect to (4). It
varies continuously over the weakly compact set of angle
laws with the common density bound, since exceptional
angles have zero mass. Thus in this finite-dimensional
space the form controls variance with a uniform constant.

It follows that on the actual piece
$$
 \operatorname{Var}(H_t^2)
      \ll\sum_j\mathbb E_{\rm pair}
        |H_t^2-(H_t^{(j)})^2|^2+o(1)d_t.                         \tag{6}
$$
For clarity, subtract the squared constant coefficient
of $H_t$ and divide by $\sqrt{d_t}$ when $d_t>0$.
The resulting product coefficients are bounded. Along
a convergent subsequence the variance and all paired
changes converge for these normalized formulas by §§2–3.
This proves (6), including the possibility that a product
combination vanishes only in the limit. When $d_t=0$ both
sides vanish.

Now $d_{t+1}\ll\operatorname{Var}(H_t^2)+r_t$ by exact
squaring. Combine (5)–(6), average, and use the taper ratio
$1+O(1/T)$ under a unit translation and endpoint masses
$O(\mathcal B/T)$. The $o(1)D$ can be absorbed. This proves
the first line of (1). Restricting (5) to adjacent starts
**inside** the scan avoids any $\sqrt B$ loss on its boundary.

## 5. Comparing the two errors

Write $J_t=1-P_t$ and $u=e(-\eta)$, so that
$R_{14}(f)=\langle\|J_t(zu)\|_2^2\rangle$ and
$R_{14}(W)=\langle\|J_tu\|_2^2\rangle$. By
[Disjoint (5)](paired-disjoint.md), $\|u-1\|_\infty\ll1/B$.
The projection and its complement are bounded uniformly
on $L^1$ and $L^\infty$ by the Gram bound in §2.

On each piece choose a unit $c$ minimizing $\mathbb E|z-c|$.
Comparing with $c=z(t+2r'h)$ for an independent row $r'$
gives $\langle\mathbb E|z-c|\rangle\ll D+\mathcal B/T$
by Single Fit §2. Indeed the pairwise distance in turns
is at most half its value at $t+1$ plus half the indicator
of being at least $1/4$, which the squared chord bounds.

Expand
$$
       J_t(zu)=cJ_t u+J_t z+J_t((z-c)(u-1)).
$$
The last term has $L^1$ norm $O(\mathbb E|z-c|/B)$
and all terms are uniformly bounded. The cross term
between the first two has the same bound, using
$\|J_tu\|_\infty\ll1/B$ and $J_t z=J_t(z-c)$.
This proves the second line of (1). In particular the
same calculation applies to the sole predictor $W_*$
without any restriction on $K$, giving the analogous
identity with $D$ in place of $D'$.

## 6. The floor as a finite sum

For $c=0,h,G,G+h$ use signs $\sigma_c=+,-,-,+$ respectively.
Let $n_{ck}=t+c+m+k$, $1\le k\le J=\lceil10B\rceil$,
$b_{ck}=\sigma_c2^{-m-k}n_{ck}F_P(n_{ck})$. For every
$P<p\le m^{20}$ except $p_*$ put
$$
                a_p(v)=\sum_{n_{ck}\equiv v\bmod p} b_{ck}.
$$
Uniformly in $t$ and each piece we have
$$
 \mathbb E|\eta|\ll 1/(mB),\qquad
 \operatorname{Var}\eta
    =\sum_{p}\frac{1}{p^3}\sum_{v\bmod p}a_p(v)^2
           +O(1/(m^3 B))\ll 1/(m^2 B).                          \tag{7}
$$
In particular this uses merged classes at every prime,
including primes dividing differences at the same depth.

To prove (7), discard $k>J$ by the geometric bound
$O(2^{-J})$ and apply §2 to the $O(B)$ new addresses
$n_{ck}+2rh$, freezing magnitudes at $n_{ck}$.
The fixed $p_*$ contributions cost $O(m^{-3})$ pointwise.
Discard the row-constant $\chi$ terms of size $O(2^{-m})$.
For each address linearize $1-\prod_p(1-I_p/p)$ as
$\sum_p I_p/p$, where $I_p$ is its hit indicator.
The error is bounded by $\sum_{p<q}I_p I_q/(pq)$.
In the independent model its squared mean norm is
$$
 O\left(\left(\sum_p p^{-2}\right)^4+
         \left(\sum_p p^{-2}\right)^2\sum_p p^{-3}+
         \left(\sum_p p^{-3}\right)^2\right)=O(1/(m^4 B^2))
$$
by separating the overlaps of two pairs. The sum of
absolute coefficients $|b_{ck}|$ is bounded. The linearized
sum has first absolute moment $O(1/(mB))$. Its variance is
exactly the main term of (7) minus
$\sum_p p^{-4}(\sum_{c,k} b_{ck})^2=O(1/(m^3 B))$,
by independence and uniformity modulo $p$ since $2h$ is
invertible. These estimates and Cauchy give (7), including
the negligible report coupling errors since the sums are
uniformly bounded by Mertens.

On a positive fraction of starts $F_P(t+m+1)\ge c_0>0$
for an absolute $c_0$. Indeed in every full block of $m$
consecutive starts the mean of $-\ln F_P$ is bounded by
$\sum_{p\le P}O((1/p+1/m)/p)=O(1)$. The taper varies
negligibly on such blocks. At such a start take a fixed
$J_0$ so large that the sum of the absolute coefficients
after $J_0$ is less than half $|b_{0,1}|$. Among primes in
$[Cm,2Cm]$, discard those dividing differences of $n_{0,1}$
from any other $n_{ck}$ with $k\le J_0$. This costs
$O(J_0 m/B)$ primes by the log product bound, so for
sufficiently large fixed $C$ there remain $\gg m/B$
primes by the prime number theorem. Each has
$|a_p(n_{0,1}\bmod p)|\gg1$, giving
$\langle\operatorname{Var}\eta\rangle\gg1/(m^2B)$.

Finally $\operatorname{Var} u=(4\pi^2+O(1/B^2))
\operatorname{Var}\eta$ by the pairwise chord formula.
By the first moment bound of (7) and the uniform Gram
bound, the squared projection of $u$ onto the nonconstant
part of the fit orthogonal to one is $O(1/(mB)^2)$.
This proves the last line of (1), completing the argument.
