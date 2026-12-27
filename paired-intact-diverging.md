# The shift by twice the step for any growing prime family

Use [the many-prime proof](paired-intact-many.md), called Many
below, with one legal gap and any family $\mathcal P$ of legal
primes with $|\mathcal P|\to\infty$. Take $p,t$ independently
uniform on the family and the interval $I$ of starts, with
$|I|/(NMh_0)\to\infty$. Use the original lists or remove any
common selection of [divisor bands](paired-intact-bands.md)
at both lengths, optionally also removing the initial band
$1<d\le 2^{J-1}$. The family, gap and selection may vary with scale.

Write $h_p=ph_0$, $e(x)=\exp(2\pi\mathrm i x)$, and let
$Z_K(t)$ be the $K$-slot turn at the gap as in Many §1,
using the retained table for $Z_K$ and the means $C_i$. Put
$$
    f_p(t)=e(Z_\infty(t+h_p)-Z_\infty(t)).
$$
Under the hypothesis of Many
$$
 \Pr\{\max(C_0,C_1)<\rho-\delta\}\to0
                 \qquad\text{for every fixed }\delta>0,       \tag{H}
$$
we have
$$
       \mathbb E_{p,t}|f_p(t+2h_p)-f_p(t)|^2=o(1).            \tag{1}
$$
The shift here uses the very prime being tested.

## 1. A periodic coefficient on each path

Keep $a_j,z_j,w_j,M_p(j)$ of Many §1 at base $t$. Draw $j$
independently and uniformly on $[0,L_0)$, $L_0=\lfloor X^{.2}\rfloor$.
The selected bands change the omission turns by
$O(2^{4J-L})=o(1)$ since their divisors are at most $2^{2J}$
with $J=O(\sqrt m)$. The reference error remains $O(1/\ln m)$,
and the complete turns still double exactly.

Draw $r$ independently and uniformly on $[N,2N)$. For $e=0,1$
let $b$ be the representative of $j\bmod p$ of parity $e$
in $[0,2p)$. Define
$$
 b_e=M_p(b),\qquad g_e=\gamma(M_p(b-2rp)),\qquad
 \gamma(x)x=|x|,\quad |\gamma(x)|=1,
$$
taking $\gamma(0)=1$. These two indexed pairs are unchanged
along the path $j+ip$. For any $|i|\le4$, $M_p(j+ip)$ differs
from $b_{(j+ip)\bmod2}$ by $O((L_0+M)/N)$ by sliding.

We have the identity corresponding to Many (8),
$$
 \mathbb E\,g_{j\bmod2}\bar a_j a_{j+p}
           =\mathbb E (|b_0|+|b_1|)/2+o(1).                  \tag{2}
$$
Indeed replace $t$ on the left by $t+2rh_p$, at cost
$O(NMh_0/|I|)$. The multiplier becomes $\gamma(M_p(b))$
at the original base. Averaging the edge over $r$ gives
$M_p(j)$, within $o(1)$ of $M_p(b)$ for $e=j\bmod2$.
Each of $|M_p(j)|,|b_0|,|b_1|$ has the same expectation
as $|M_p(0)|$ up to $O((L_0+M)h_0/|I|)$ by translation.

## 2. Independence at the central vertex

Fix $t,r$. Use the types $T_j$ in Many §4 at base $t$, with
the coefficients above at each root and $r$ unchanged at all
time translates. To prove independence of $w_j$ and $T_j$
it suffices to show
$$
 \mathbb E_{j,\mathbf p} H(w_j)c(j;\mathbf p)
       \prod_{i=1}^d\prod_{u\in S} F_{i,u}(j+up_i)=o(1),       \tag{3}
$$
where $S=\{u\in\mathbb Z:0<|u|\le8\}$, $p_i$ are independent
uniform draws from $\mathcal P$, $d$ is fixed, and $H$ is
continuous and centered under the omitted law $\nu$ of Many §1. All functions are
bounded in modulus by one. The $F_{i,u}$ are arbitrary fixed arrays,
and $c$ has period $2\prod_{p\in\{p_1,\ldots,p_d\}}p$
in $j$. Indeed expand moments of the empirical laws at the
root with a fresh draw for each integral. Earlier levels at
neighbors are fixed functions of their indices. The root
coefficients and parity have the stated period. Products
of coordinate tests suffice by compact approximation as in
Many §3. The case $d=0$ follows from Many §1.

Fix a large integer $k$ and sample $dk$ independent uniform
primes $q_{i,v}$ from $\mathcal P$ in $d$ blocks of size $k$. Write
$\pi(a)=\sum_{i,v}a_{i,v}q_{i,v}$. Take as labels all vectors
$a$ with one zero in each block and all remaining entries in
$S$. The zero at $(i,v)$ selects $p_i=q_{i,v}$.
A uniform label gives the required draws after averaging over
the sample.

Except with probability $o(1)$, all sampled primes are distinct
and the label shifts $\pi(a)$ are distinct and satisfy Many (3).
Indeed for two labels fix all primes except one at a coordinate
where they differ. At most three values give equality or a
forbidden difference $\pm d_*$ from Many §1. There are only
finitely many pairs for fixed $k,d$. On such a sample, even
conditional on $j$ modulo twice the product of the sampled primes,
the $w_{j+\pi(a)}$ have asymptotic product law $\nu$, uniformly
in the sample and residue. In the proof of Many §1 the progression
still has $X^{.2-o(1)}$ terms. Its extra stride primes exceed
the active range of the [omitted calculation](paired-poisson.md)
and cost $O_{k,d}(X2^{-L}/M)=o(1)$ by the prime product formula
for $V$. The stride is invertible at all other primes above $P$.

For each label translate $j$ by $\pi(a)$ at boundary cost
$O_{k,d}(M/L_0)$. Write $s=|S|$ and $E=(ks^{k-1})^d$ for
the number of labels. At each pair $i,u$ the shifted argument
is $j+\pi(x)$ with $x$ obtained by filling the zero in block
$i$ by $u$. Thus there are at most $R=sE/k$ different vectors
$x$ per pair. For each $j$ bound the absolute sum over labels
by $2^{ds}$ times the maximum absolute sum with all the
$F_{i,u}(j+\pi(x))$ replaced by signs indexed by $i,u,x$.
This follows by splitting into real and imaginary parts and
maximizing separately in each real coordinate.

For fixed signs, expand the $2R$th absolute moment of that sum
over $j$. The periodic multipliers are fixed on each residue
class above. Every tuple containing a singleton label contributes
$o(1)$ by the product law and centering. The rest use at most
$R$ labels, giving at most $\binom ER R^{2R}\le(\exp(1)ER)^R$
terms for $k\ge s$. Summing over at most $2^{dsR}$ sign choices
and taking the $2R$th root bounds the normalized average by
$$
                2^{3ds/2}\sqrt{\exp(1)s/k}+o(1).
$$
First take the scale limit with $k$ fixed, then let $k$ grow.
This proves (3).

## 3. Two edges of the same parity

Take any limiting path law of Many §4 with $t,r,j,p$ as above.
Time stationarity follows by translating $t$. Rebasing at any
path vertex costs $O(M/L_0)$ and preserves the coefficient tuple.
At every rebasing the next level of the root type records the
joint law of the other eight vertices through the current level
and the coefficients. Thus the conditional product argument
of that section applies, using (3) for the omitted marginal.
Specifically the records use the same recursive construction
with the base now $t$, the independent row $r$ in place of
the extra shift, and the periodic coefficient tuple at the
root for each choice of prime. Replacing the root by another
vertex of the chosen path preserves its coefficient tuple
for that prime. Sliding and (H)
give Many (9) on every triple since shifting $t$ by
$(j+ip)h_0$ costs $o(1)$ in total variation.

Now (2) and Many §§5–7 through the equality in Many (8) give
$g_e\bar z_0z_1=1$ almost surely in path coordinates, where
$e=j\bmod2$. Path translation gives $g_e\bar z_2z_3=1$ with
the same multiplier. Hence the two edges agree in every
subsequential limit. Their squared distance tends to zero
in mean. Translating $t$ back by $jh_0$ proves (1).

## 4. All row translations at the chosen prime

The same equality gives more. Write
$$
 F_p(u)=\mathbb E_t|f_p(t+2uh_p)-f_p(t)|^2,
 \qquad m_p(t)=M_p(0)
$$
with the mean at base $t$. Then under (H)
$$
 \mathbb E_p\sup_{|u|\le 4N} F_p(u)=o(1),\qquad
 \mathbb E_{p,t}|m_p(t)-\rho f_p(t)|^2=o(1).                  \tag{4}
$$
Here $u$ is integral. In fact the equality at the central edge
and translation of the base by $2rh_p$ as in (2) give
$$
 \mathbb E_{p,t,j,r}
  |f_p(t+jh_0+2rh_p)-\overline{\gamma(M_p(b))}|^2=o(1)
$$
with $b$ the representative of parity $j\bmod2$. After this
translation the predictor is independent of $r$. For every
$|u|\le N/2$, limit the row average to $r,r+u\in[N,2N)$,
a loss of at most a factor two. Subtract the two predictions.
After translating $t$ by $jh_0+2rh_p$ this bounds $F_p(u)$
by eight times the preceding error averaged at that prime,
plus $o(1)$ uniformly. A bounded number of such shifts gives
the first conclusion in (4), by the squared triangle inequality
and negligible boundary costs.

In the remote mean replace $f_p(t+2rh_p)$ by $f_p(t)$,
keeping the remote omission factors. Jensen and the first
conclusion show that the resulting mean square error tends
to zero. The omission factors have uniform mean $\rho+o(1)$,
giving the second conclusion. Thus $C_0\to\rho$ in probability
under (H).

Consequently for every $\epsilon>0$ there are $a>0$ and
$K<\infty$ such that apart from **at most $K$ primes**, at
least $a|I|$ starts have $\max_i C_i\le\rho+\epsilon$ per
prime. Otherwise along a sequence of diverging families the
fraction of such starts tends uniformly to zero. This gives
(H), which implies $C_0\to\rho$ and $\max_i C_i\le |m_p(t)|\to
\rho$ in probability, a contradiction. The bound applies with
or without the deletions. A strict gain below $\rho$ does not
follow from this argument.
