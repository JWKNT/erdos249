# The limiting law of single-column increments

Use the notation of [the gap bound](gap.md). Fix $0<c<C$.
The following estimate for the support increments is unconditional:
$$
 \lim_{\eta\downarrow0}\limsup_{K\to\infty}
 \frac1K\#\{cK\le j\le CK:D_{j+1}-D_j\le\eta K\}=0.
 \tag{1}
$$
Consequently $D_{j+1}>D_j$ except at $o(K)$ steps. **Under
rationality of $S$**, for every $\epsilon>0$ and every sufficiently
large $K$, all but at most $\epsilon K$ of these steps satisfy
$$
 M_j-M_{j+1}\asymp_{c,C,q,\epsilon} 2^K/K^3,
 \qquad (M_j-M_{j+1})/M_j\asymp_{c,C,q,\epsilon} 1/K.
$$
Here $q$ is the odd part of the reduced denominator. In fact the
rescaled increments have atomless limiting distributions along
any subsequence with stabilized residues of $K$ at every prime.

## 1. An atomlessness lemma

Let $\kappa_p$ be arbitrary fixed residues, one for each prime $p$.
For independent uniform residues $r_p\bmod p$ define
$$
 f_j=\prod_{p:r_p+j=0\bmod p}(1-1/p),\qquad
 f'_j=\prod_{p:r_p+\kappa_p+j=0\bmod p}(1-1/p),
 \qquad A=\sum_{j\ge1}2^{-j}f_j,\qquad A'=\sum_{j\ge1}2^{-j}f'_j .
$$
Both products are positive almost surely at every $j$ by
$\sum_p p^{-2}<\infty$. For any $R>0$, the variable $A'-RA$
is atomless unless all $\kappa_p=0$ and $R=1$.

We use the following elementary argument. On a set of primes with
divergent reciprocal sum, prescribe a pair of distinct possible
residues at each prime. In any finite initial segment reveal which
of these primes take one of the two prescribed values, and reveal
all other data except the choices within the pairs at these primes.
If there are $m$ unrevealed choices, they are independent fair bits.
A collection of configurations no two distinct members of which
are comparable coordinatewise has conditional probability at most
$2^{-m}\binom{m}{\lfloor m/2\rfloor}$. Indeed a uniform ordering
of the bits gives a chain of successive subsets meeting the collection
at most once, and visits any particular subset of size $k$ with
probability $1/\binom{m}{k}$. The bound tends to zero with $m$.
As the segment grows, $m\to\infty$ in probability since its mean
is a divergent sum of $2/p$ and the variance is at most its mean.
Thus any event giving such a collection for every segment has
probability zero.

First suppose the primes with $\kappa_p\ne0$ have divergent
reciprocal sum. On a subfamily with divergent sum either all
representatives in $(-p/2,p/2]$ are positive or all are negative.
For positive representatives choose as one residue $r_p=-1$.
It hits $f_1$ and no other factor through $J$ in either list for
$p>4J$. For negative representatives use $r_p=-\kappa_p-1$,
hitting only $f'_1$ through $J$. The second residue is neutral,
avoiding the first $J$ in both lists. Order the two choices with
the hit above the neutral residue.

Restrict a level set of $A'-RA$ to where the targeted factor
is at least $\delta>0$. Choose $J$ large enough that
$(1+R)2^{-J}<\min(1,R)\delta/2$. Between any two comparable
configurations in this set, turning on successive hits keeps that
factor at least $\delta$, since it decreases. Each change at $p$
therefore changes the first $J$ terms with fixed sign and magnitude
at least $\min(1,R)\delta/(2p)$. The tail changes by at most
$(1+R)2^{-J}/p$. This proves incomparability and hence zero
probability. Take the union over $\delta=1/n$.

In the remaining case the aligned primes $\kappa_p=0$ have
divergent reciprocal sum. Fix $j$ and restrict a level set to
$|f'_j-Rf_j|\ge\delta$. Pair a hit on both $j$-th terms with a
neutral residue for each sufficiently large aligned prime.
Choose $J\ge j$ with $(1+R)2^{-J}<2^{-j}\delta$. Each hit
multiplies $f'_j-Rf_j$ by $1-1/p$ without changing its sign.
The same argument shows that each restricted set has measure
zero. Thus only the event $f'_j=R f_j$ for every $j$ remains.

If any $p_0$ has $\kappa_{p_0}\ne0$, average the two products
over $j$ in each fixed class $a\bmod p_0$. In $L^1$ the two averages
converge to
$$
 \left(1-\frac{\mathbf1_{r_{p_0}+a=0\bmod p_0}}{p_0}\right)
 \prod_{p\ne p_0}(1-p^{-2})
$$
and its translate by $\kappa_{p_0}$ in $a$. Indeed a fixed prime
cutoff gives this by periodicity and the Chinese remainder theorem,
and omitted factors cost at most $\sum_{p>N}p^{-2}$ in mean.
These two finite vectors cannot be proportional, since they have
the same sum and different locations of their minimum. Thus the
remaining event has probability zero, by restricting the $L^1$
convergence to that event. For all $\kappa_p=0$, the products
coincide and the exceptional event occurs only for $R=1$.
This proves the lemma.

## 2. The moving weighted median

Pass to a subsequence where each $K\bmod p$ stabilizes to
$\kappa_p$. Define
$$
 U_x=(1+x)A/2,\qquad V_x=(2+x)A'/2,\qquad
 G_x(\lambda)=\int_0^x \mathbb E|V_t-\lambda U_t|\,dt,
 \qquad d(x)=\min_\lambda G_x(\lambda).
$$
Here $x$ denotes a scaled column number.
For every bounded continuous function $g$,
$$
 \frac1K\sum_{0\le i\le CK}g(i/K,u_i/K,v_i/K)
 \longrightarrow\int_0^C\mathbb E g(x,U_x,V_x)\,dx.
 \tag{2}
$$
This follows by [the finite profile comparison](one-unit.md#12-the-one-sign-case).
For a fixed cutoff the residue vectors are periodic, giving the
limit by Riemann sums, and the mean error from larger primes
goes to zero. All arguments stay in a compact set. As in
[the support limit](one-unit.md#5-the-sharp-universal-constant-on-the-exponential-scale),
the functions $K^{-2}\sum_{i<j}|v_i-\lambda u_i|$ therefore converge
to $G_{j/K}(\lambda)$ uniformly over $j/K\in[c,C]$ and bounded
$\lambda$, using the uniform Lipschitz bounds in the slope and
bounded cost per column after scaling. All minimizing slopes are
uniformly bounded and $d(x)$ is continuous and positive on $[c,C]$.

The minimizer $\lambda(x)$ of $G_x$ is unique. In fact the support
of $A'/A$ in $(0,\infty)$ is the interval $\mathcal R$ described
in [Section 1.1 of the rounding proof](one-unit.md#11-limiting-residue-profiles),
possibly the singleton $\{1\}$. The interval bounds pass to the
infinite products. For the converse, that construction gives a
finite profile near any interior target with arbitrarily small
tail uncertainty past some $J$. Extend the cutoff arbitrarily
far with residues avoiding the first $J$ terms of both lists.
For the remaining independent primes the mean absolute change
from those first $J$ terms in either weighted sum is at most
$\sum_{p>N}p^{-2}$, hence the target neighborhood has positive
probability for sufficiently large cutoff $N$. The finite
denominator contribution used in this construction is positive
and stays fixed as the cutoff is extended.

The support of the ratios $V_t/U_t$ mixed over $0<t<x$ and
weighted by $U_t$ is thus the relative closure in $(0,\infty)$
of the interval
$$
 \{(2+t)r/(1+t):0<t<x,\ r\in\mathcal R\}.
$$
Indeed every open neighborhood of a displayed point has positive
measure by continuity in $t$ and positivity of $U_t$.
An interval support leaves no gap between two distinct medians.
Since the minimizing slopes are precisely weighted medians,
uniqueness follows. Compactness and continuity imply that
$\lambda(x)$ is continuous and that all finite minimizing slopes
at $j$ and $j+1$ differ from $\lambda(j/K)$ by $o(1)$ uniformly.
For the second assertion one can use the same convergence with
$C$ increased by one.

## 3. The single-step limit

If $\lambda_j$ minimizes the finite objective then
$$
 |v_j-\lambda_{j+1}u_j|
 \le D_{j+1}-D_j\le |v_j-\lambda_j u_j|.
$$
By Section 2 the difference between the two bounds is $o(K)$
uniformly. Thus the empirical law with mass $1/K$ per index
$cK\le j\le CK$ of
$$
 (j/K,(D_{j+1}-D_j)/K)
$$
converges weakly to $dx$ on $[c,C]$ with second coordinate given by
$Z_x=|V_x-\lambda(x)U_x|$. These measures have limiting total mass $C-c$. For each $x$ the
second coordinate is atomless by Section 1 with
$R=(1+x)\lambda(x)/(2+x)>0$. In the all-aligned case the only potential
exception would require $\lambda(x)=(2+x)/(1+x)$, impossible
since this is the strict minimum ratio at the right endpoint
and the preceding ratios are strictly decreasing in $t$.
This proves (1) by subsequence compactness and absence of mass
at zero.

Under rationality of $S$, (1) of [the gap bound](gap.md) gives
on the same subsequence the respective limits
$$
 qK^3 2^{-K}(M_j-M_{j+1})\ \leadsto\ Z_x/d(x)^2,
 \qquad K(M_j-M_{j+1})/M_j\ \leadsto\ Z_x/d(x)
$$
in this joint empirical sense. Both have atomless second
marginals. The bounds outside $\epsilon K$ steps follow from (1)
and the uniform estimates $D_j\asymp K^2$, $D_{j+1}-D_j\ll K$.
