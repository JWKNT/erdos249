# Corrections inside the digit interval

The [exact minima](experiments/minwidth.md) for a single weighted
equation suggest looking at widths near $K-2\log_2 K$. The scale
comes from a phase tolerance of order $K^2 2^{-K}$. Here are two
results at and near that width. The first allows a small set of
coefficients of magnitude two. The second keeps height one, at
the cost of an exceptional set of binary moments.

Use $B=K+3$, $a_n=\varphi(n)/2$, $F_j(y)=\sum_n y_n a_{n+j}$.
Fix $d\ge1$, write $K=dH$, and require
$$
 F_0(y)\text{ odd},\qquad
 W_i(y)=\sum_{j=1}^H2^{H-j}F_{iH+j}(y)=0
 \quad (0\le i<d).
 \tag{1}
$$
Width $m$ means that $y$ is supported on $B,\ldots,B+m-1$.
Write $U(y)=\sum_{j=0}^{m-1}2^j y_{B+j}$. All logarithms without
a subscript are natural.

**Theorem 1.** Let $w=w(K)$ be nondecreasing with
$(\log K)^{10}\le w\le K$ and $w(2K)\le 3w(K)$ for large $K$. The sum
$S=\sum_{n\ge1}\varphi(n)2^{-n}$ is irrational if and only if
at unbounded depths $K=dH$ there are integral solutions to (1) of
width
$$
 m\le K-\log_2(Kw)+O_d(1),
 \qquad |y_n|\le2,\qquad
 \#\{n:|y_n|=2\}=O_d(w).
 \tag{2}
$$
For instance $w=K$ gives height two at width
$K-2\log_2 K+O_d(1)$. Taking $w=(\log K)^{10}$ gives height one
except at $O_d((\log K)^{10})$ positions while saving more than
$\log_2 K$ columns.

**Theorem 2.** On a fixed arithmetic progression of depths depending
only on $d$, for all large $K$ and any integer $0.9K\le N\le K$,
there is a set of exceptions $\mathcal B_{K,N}\subset[0,2^N)\cap\mathbb Z$
with
$$
 \#\mathcal B_{K,N}\le 2^N\exp(-c_d K/(\log K)^8).
$$
For every integer $0\le U<2^N$ outside this set with
$$
 \operatorname{dist}(2^{K+1}US,\mathbb Z+1/2)
 \le c_d K^2 2^{-K},
 \tag{3}
$$
there is a **ternary** solution of (1) of width $N+1$ with
$U(y)=U$. The positive constant $c_d$ may be decreased as needed.

In comparison, any ternary solution of width at most $K+1$ obeys
(3) with an absolute upper-bound constant in place of $c_d$.
This follows from the [width inequality](experiments/README.md#one-weighted-equation)
before multiplying by an odd integer. The exceptional set in Theorem 2
is small among *all* moments. The moments satisfying (3) could all
be exceptional. Neither theorem establishes irrationality.

## 1. A subset sum estimate that survives sampling

We use the [fixed-block dilation proof](aligned-blocks.md), moving
the adjustment pairs to the interior of the digit interval. In that
proof take $\epsilon=1/4$ and replace the baseline $2$ in both
bands and in $\mathcal I$ by $5/4$. This puts all the disjoint pairs
$\{m-1,m\}$, $m\in\mathcal M$, strictly between $1.25K$ and $1.5K$
for large $K$. The same ratio estimate works since it only needs
the baseline to be positive and fixed. Use the progression of depths
from Section 4 there. With $v_m=(a_{m+iH})_{0\le i\le d}$ and
$\theta\in[-1/2,1/2]^{d+1}$ put
$$
 G=\sum_{\mathcal M}v_m v_m^{\mathsf T},\qquad
 E(\theta)=\sum_{\mathcal M}\|\theta\cdot v_m\|^2 ,
$$
where $\|\cdot\|$ denotes distance to the nearest integer. Then
$G\asymp_d K^3 I$ as quadratic forms. We need the following
strengthening of the small energy test:
$$
 E(\theta)\le K/(\log K)^8
 \quad\Longrightarrow\quad |\theta|\ll_d K^{-1}(\log K)^{-2}.
 \tag{4}
$$
Indeed by (3) in [the dilation proof](aligned-blocks.md#3-eliminating-the-other-coordinates),
for $\alpha=C_*\theta_i$ the sum of $\|\alpha a_t\|^2$ in
an interval of length and endpoints comparable to $K$ is
$O_d(K/(\log K)^8)$, with $C_*$ a fixed positive integer.
Restrict to primes $t$. Except at $O_d(K/(\log K)^2)$ of them,
$\|\alpha (t-1)/2\|\le\eta=(\log K)^{-3}$. The
[close-pair argument](ternary-scalar.md#12-the-only-small-fourier-frequencies-are-near-zero)
gives $\alpha=b/h+\delta$ in lowest terms, $h\ll_d\log K$,
$|h\delta|\le2\eta$. For nonzero $\delta$, counting the possible
integers $(t-1)/2$ gives
$$
 K/\log K\ll_d Kh\eta+1+\eta/|\delta|,
$$
hence $|\delta|\ll_d1/(K\log^2 K)$, also true if $\delta=0$.
If $h>1$, the primes $t\equiv-1\bmod 2h$ in this interval
contribute $\gg_d K/(\log K)^4$ to the energy of $\alpha a_t$
by Siegel–Walfisz, a contradiction. This gives each $\theta_i$
to within $O_d(1/(K\log^2 K))$ of a multiple of $1/C_*$.
The same isolated prime classes as in
[the fixed-denominator argument](aligned-blocks.md#4-ruling-out-a-fixed-residual-denominator)
would contribute $\gg_d K/\log K$ to $E$ for a nonintegral
coordinate of that rational vector, proving (4).

Select each $m\in\mathcal M$ independently with probability
$w/K$, obtaining $\mathcal A$. Here we can allow any $w$ in the
stated range. With probability $1-O_d(\exp(-c_d w/(\log K)^8))$
all of the following hold, even after deleting $O_d(\log K)$
chosen indices:
$$
 \begin{aligned}
 |\mathcal A|&=O_d(w),\\
 G_{\mathcal A}&:=\sum_{\mathcal A} v_m v_m^{\mathsf T}
             \asymp_d wK^2 I,\\
 E_{\mathcal A}(\theta)&:=\sum_{\mathcal A}\|\theta\cdot v_m\|^2
       \le\log^2 K\quad\Longrightarrow\quad
       |\theta|\ll_d(\log K)/(K\sqrt w).
 \end{aligned}
 \tag{5}
$$
For details, the size bound and the quadratic form lower bound
on a fixed sufficiently fine net of the unit sphere have failure
probability $O_d(e^{-c_d w})$. For the latter use the scalar
summands $(x\cdot v_m)^2/(C_d K^2)\in[0,1]$ for unit $x$ and
large $C_d$. Their selected sum has mean $\gg_d w$. A sum $Z$ of
independent variables in $[0,1]$ of mean total $\mu$ has
$\Pr(Z\le\mu/2)\le\exp(-(1/2-e^{-1})\mu)$ by bounding
$\mathbb E e^{-Z}$ using the chord on $[0,1]$. The upper bound
for the size follows likewise from $\mathbb E e^{|\mathcal A|}$.
The size bound gives the upper estimate for $G_{\mathcal A}$ and
hence extension from the fixed net. Deletions cost $O_d(K^2\log K)$.

For the last line take a net of mesh $K^{-4}$ in the frequency cube.
Both full and sampled energies are $O_d(K^2)$-Lipschitz. At each
net point with $E\ge 10K/\log^8 K$ the expected sampled energy is
at least $10w/\log^8 K$, hence at least $10\log^2 K$. The proof of (4) works verbatim with
any fixed constant multiplying its threshold. A union bound over
the polynomial-size net, the same scalar lower-tail estimate,
and the loss of $O_d(\log K)$ under deletions show that
$E_{\mathcal A}\le\log^2 K$ implies $E\le 11K/\log^8 K$.
By (4) no term wraps modulo one. Now the quadratic form bound
gives the last line of (5).

Consequently for **any** signs $\sigma_m=\pm1$ the subset sums of
$b_m=-\sigma_m v_m$ for $m\in\mathcal A$ cover every integer point
within $c'_d Kw$ of their half sum. Indeed tilt the Bernoulli
probabilities as in [the Fourier proof](ternary-scalar.md#13-exact-integer-adjustment)
using $G_{\mathcal A}^{-1}$, keeping them in $[1/4,3/4]$ by (5).
Outside $E_{\mathcal A}\le\log^2 K$ the modulus of the integrand
is at most $\exp(-c\log^2 K)$. Inside, the Taylor error in the
exponent is $O_d((\log K)^3/\sqrt w)=o(1)$ by (5) and
$|\mathcal A|=O_d(w)$. The real part is positive there and
bounded below on a ball of radius $c''_d/(K\sqrt w)$, which has
polynomially large volume relative to the outside error. This
proves the subset sum claim.

## 2. Turning an approximation into an integer adjustment

Write $t_n=(s_{n+iH})_{0\le i\le d}$, where
$s_n=\sum_{j\ge1}2^{-j}a_{n+j}$. Let $0.9K\le N\le K$.
Use digits $y$ in $[B,B+N]$ with moment $U$ and write
$$
 2^{K+2} U S\equiv 1+\tau\pmod2 .
$$
Since $a_n+s_n\equiv 2^{n-1}S\bmod 2$ for $n\ge4$, there is an odd
integer $P$ such that $\sum_n y_n(a_n+s_n)=P+\tau$.
Exactly as in [the block construction](aligned-blocks.md#1-endpoint-adjustments),
the vector
$$
 x=-\sum_n y_n t_n+(2^{iH}\tau)_{0\le i\le d}
$$
has integer entries $x_0=F_0(y)-P$, $x_{i+1}=2^H x_i+W_i(y)$.
The subset sum result applies if
$$
 \left|\sum_n y_n t_n-\tfrac12\sum_{\mathcal A}\sigma_m v_m\right|
 +2^{K+1}|\tau|\le c'_d Kw.
 \tag{6}
$$
Here the Euclidean norm of $(2^{iH})_i$ is at most $2^{K+1}$.
For the subset giving $x$ as a sum of $-\sigma_m v_m$ perform
$$
 (y_{m-1},y_m)\longmapsto
 (y_{m-1}-2\sigma_m,y_m+\sigma_m).
 \tag{7}
$$
This preserves $U$, changes $F_0$ by $-x_0$ modulo two, and adds
$2^H x_i-x_{i+1}$ to $W_i$, proving (1). When the pair starts as
$(\sigma_m,0)$ the new pair is ternary. More generally, if the
initial pair is ternary and $y_{m-1}\in\{0,\sigma_m\}$, both
resulting digits have magnitude at most two.

## 3. Height two with few exceptional positions

Take any set $\mathcal A$ satisfying (5) including its deletion
guarantee. Fix any $0\le U<2^N$. We show how to meet the first
term of (6) with a bound $O_d(K\log K)$.

Scan the bits $b_j$ of $U$, $0\le j<N$, using
$$
 y_{B+j}=b_j+c_{j-1}-2c_j,\qquad c_{-1}=0,\quad c_j\in\{0,1\}.
$$
When $b_j+c_{j-1}$ is even choose digit zero. Otherwise choose
digit $1$ or $-1$ with equal probabilities. This defines the
outgoing carry $c_j$ each time. At a position $B+j=m-1$ with
$m\in\mathcal A$ put $\sigma_m=y_{B+j}$ if nonzero, and take
an independent fair sign otherwise. Both digit and sign have
mean zero. Put
$$
 r_j=y_{B+j}t_{B+j}
   -\tfrac12\mathbf1_{B+j+1\in\mathcal A}\,
       \sigma_{B+j+1}v_{B+j+1},
$$
where the last term is omitted at unmarked positions.
Each vector has size $O_d(K)$. The origin is in the convex hull
of the possible totals $\sum_{j<N} r_j$ on complete paths.

We can round by joining a small number of pieces of distinct
paths. Start with the interval $[0,N)$ and target zero. Split it
in half. The old convex hull is contained in the sum of the two
convex hulls of restrictions of complete paths to the two subintervals.
More generally after each round, split just the intervals whose
totals have not yet been fixed, using integer halves and leaving
singletons intact. Keep the sum of the fixed totals and the
convex combinations on the remaining intervals equal to zero.
Choose an extreme point of the feasible mixing probabilities on
these intervals. If there are $r$ intervals, there are $r$
normalizations and $d+1$ scalar equations. Hence at most $r+d+1$
probabilities can be positive, since otherwise a dependence would
allow perturbation in both directions. At most $d+1$ intervals
still need mixtures. Fix a path restriction on each of the others.

After $O(\log K)$ rounds we have $O_d(\log K)$ pieces, and at
most $d+1$ mixed singletons. Round each such singleton to any
of its options, changing the total by $O_d(K)$. Keep the chosen
outgoing carries throughout. At the first digit of every piece,
replace the incoming carry by the actual preceding outgoing
carry, starting with zero. This changes each affected digit by
at most one, so all digits have magnitude at most two. Append
$y_{B+N}=c_{N-1}$. The carry formula now telescopes exactly,
giving moment $U$. Delete from $\mathcal A$ all pairs touching
a piece start. These changes together cost $O_d(K\log K)$ in
the first term of (6). Every remaining marked pair is ternary
and obeys the sign condition for (7). Thus for every moment with
$$
 |\tau|\le (c'_d/4)Kw\,2^{-K}
 \tag{8}
$$
we obtain (1) with at most $O_d(w)$ digits of magnitude two.
The deletion guarantee and $w\ge(\log K)^{10}$ were used here.

To finish Theorem 1 let $L_K=2^K/(Kw)$ and take
$N=\lceil\log_2 L_K\rceil+C$ for a large fixed $C$.
Use the arithmetic progression of Section 1, of step $h$.
For each $K$ on it choose a reduced fraction $p_K/q_K$ by
pigeonhole, with $1\le q_K\le2^N$ and
$|q_K 2^{K+1} S-p_K|<2^{-N}$. If $q_K\ge A L_K$, for a fixed
sufficiently large $A$ depending on $c'_d$, the grid with
$0\le U<q_K$ approximates $1/2$ within $1/(2q_K)+2^{-N}$,
giving (8) for $A\ge 8/c'_d$ and $2^C\ge 16/c'_d$. If instead $q_K<A L_K$
eventually on this progression, then for $K'=K+h$ the integer
$$
 |2^h p_K q_{K'}-p_{K'}q_K|
 < A\,2^{-C}\left(2^h L_{K'}/L_K+L_K/L_{K'}\right)
$$
is zero for large $C$ provided the two successive ratios are
bounded. The first is bounded by monotonicity of $w$.
The second is at most $3(1+h/K)2^{-h}$ by $w(2K)\le3w(K)$.
Hence $p_K/(2^{K+1}q_K)$ would be eventually constant and tend
to $S$. Under irrationality this is impossible, so (8) holds at
unbounded depths and $N+1$ gives (2). Conversely (1) implies
the single weighted cancellation. The
[rational obstruction](ternary-scalar.md#3-approximating-the-half-integer-and-the-converse)
applies unchanged to bounded digits, proving the converse.

## 4. Ternary solutions for all but a sparse set of moments

Now let $U$ be uniform on $[0,2^N)\cap\mathbb Z$, and scan its bits
using the same random digit rule as in Section 3. Before the last
carry the digits $y_{B+j}$ are independent with probabilities
$1/4,1/2,1/4$ for $-1,0,1$. Indeed given all previous choices
and bits, the next bit is fair, so its sum with the incoming carry
is odd with probability $1/2$. Append the last carry as before.

Mark the pairs $(y_{m-1},y_m)=(\pm1,0)$ in $\mathcal M$ and put
$\sigma_m=y_{m-1}$ there. The marks are independent of one another
because the pairs are disjoint, each with probability $1/4$.
This gives (5) with $w=K/4$ except with probability
$O_d(\exp(-c K/\log^8 K))$ for some $c>0$ depending only on $d$.

The vector in the first term of (6), before appending the carry,
is a sum of independent, centered contributions of size $O_d(K)$,
grouping each possible pair together and leaving the other positions
single. Centering follows from the sign symmetry. The sum has norm
at most $c'_d K^2/10$ except with probability $O_d(\exp(-c K))$,
by the bounded-variable exponential estimate in each coordinate.
Indeed each centered summand $V$ in a coordinate has
$\mathbb E\exp(\lambda V/K)\le\exp(C_d\lambda^2)$ for $|\lambda|\le1$
by Taylor expansion. Take a sufficiently small fixed positive
$\lambda$ and use both signs. Appending the last carry costs $O_d(K)$.

Put in $\mathcal B_{K,N}$ just those $U$ for which no choice of
the random digits satisfies both estimates. Their proportion is
at most the failure probability in the joint experiment, giving
the asserted bound after decreasing the constant. For every other
$U$, (3) for sufficiently small $c_d$ gives (6). Every marked pair
has the required ternary form for (7), which proves Theorem 2.
