# An asymptotic width formula beyond the linear range

Use the notation of [the pointwise estimate](pointwise-width.md). In particular
$B=K+3$, $\alpha=2^{K+1}S$, the coefficient height is at most $H$,
and $m$ is the minimum width for $W=0$ with $F_0$ odd or $F_0=1$.
In the odd case constrain $\mu=0$ throughout, and in the unit case
allow arbitrary real $\mu$. Define the real distance
$$
 C_K(N)=\inf_{\lambda,\mu}\sum_{n=B}^{B+N-1}
     |s_{n+K}-\lambda s_n-\mu a_n| .
$$

**Theorem.** Along any sequence with $K\to\infty$ and $m/K\to\infty$,
there is eventually a unique reduced fraction $a/q$ with odd
$1\le q\le2^K$ and $|q\alpha-a|<2^{-2K}$. Put
$$
 L=-\log_2|q\alpha-a|,\qquad
 A=\frac{2^K}{qH},\qquad
 R=\min\{N\in\mathbb Z:N\ge10K,\ C_K(N)\ge A\}.
$$
Then
$$
 \boxed{\displaystyle m\sim\min(L,R).}
 \tag{1}
$$
Here $L=+\infty$ in case of equality $q\alpha=a$. The hypothesis is
equivalent to $D/K\to\infty$ for the explicit $D$ of [the pointwise
estimate](pointwise-width.md). All integer heights $H\ge1$ are allowed.

In particular, if $S$ is rational with odd denominator part $q$, then
at ternary height
$$
 \boxed{\displaystyle m\sim 2\sqrt{\frac{2^K}{q b_K}} .}
 \tag{2}
$$
Here $b_K$ is a mean distance given in Section 4, depending only on
residues of $K$ at primes and on the choice of pairing. It is comparable
to $\sum_{p\nmid e}p^{-2}$ for the corresponding $e$ of the linked note.

## 1. Growth of the real distance

We use two consequences of [Section 2 of the pointwise estimate](pointwise-width.md#2-width-of-the-endpoint-vectors).
First, uniformly for $N\ge10K$,
$$
 C_K(N)\asymp P_e(N)=N^2 f(e)+KN.
 \tag{3}
$$
Moreover all minimizing coefficients are bounded by an absolute
constant. Indeed write $h_n=s_{n+K}-\lambda s_n-\mu a_n$. Then
$$
 2h_n-h_{n+1}=a_{n+1+K}-(\lambda-\mu)a_{n+1}-2\mu a_n .
$$
The sum of $|h_n|$ thus dominates one third of the sum of the absolute
projections on the linked parity bands. Estimate (4) there gives the
lower bound. Applied to the two opposite parities $a_{n+1},a_n$, the
same parity-mean argument alone gives
$\sum |\lambda s_n+\mu a_n|\gg N^2(|\lambda|+|\mu|)$.
In fact the differenced row has coefficients $\lambda-\mu,2\mu$,
and the two parity means recover both with bounded inverse.
Thus minima exist and their coefficients are bounded by comparing to
the value at zero. For the upper bound compare $s_{n+K}$ with $s_n$
when $e=K$ and with $s_{n-1}=(s_n+a_n)/2$ otherwise. The product
difference bound in [Section 1](pointwise-width.md#1-the-lower-bound) gives
$O(P_e(N))$.

Second, for each fixed $0<\epsilon<1/4$ and $K=o(N)$,
$$
 C_K(\lfloor(1+\epsilon)N\rfloor)-C_K(N)\gg_\epsilon P_e(N).
 \tag{4}
$$
Indeed apply the lower bound to the added interval alone, before
taking the infimum. The same argument works on the two parity bands
of [the cube lemma](cube.md#1-a-subset-sum-result-for-arbitrary-shifts)
with endpoints $1+\epsilon/4,1+\epsilon/2$ at scale $N$.
These bands and their successors lie inside the added interval.
All the estimates in the linked Section 2 apply there with constants
depending on $\epsilon$. The two distinct mean locations per parity
are still separated by a constant times $\epsilon$ in the normalized
variable $n/N$, and the progression estimates use intervals of length
$\asymp_\epsilon N$. In particular the exact subset sum conclusion
there also holds on these bands with radius $c_\epsilon P_e(N)$.

## 2. The lower bound for the width

Along the sequence under consideration $D/K\to\infty$. A maximizing
odd denominator in $D$ supplies the stated fraction upon reduction.
Any two such approximants have cross determinant bounded by
$2^{1-K}<1$, proving uniqueness. Reducing the fraction can only
increase all entries in the defining minimum for $D$, so the reduced
$q$ also attains $D$. Consequently $L/K\to\infty$,
$A/K^2\to\infty$, $H\le2^K$, and $R/K\to\infty$ by (3).

Suppose on a subsequence that $m\le(1-\epsilon)\min(L,R)$.
For a minimizing witness write $U=\sum y_n2^{n-B}$,
$T_j=\sum y_n s_{n+j}$. As before $T_0=2U\alpha-h$ for an odd $h$,
and $T_K=2^K T_0$. Since $|U|<H2^m$, parity gives
$$
 |qT_0|\ge 1-2H2^{m-L}=1-o(1).
$$
Taking minimizing $\lambda,\mu$ at width $m$ now yields
$$
 H C_K(m)\ge |(2^K-\lambda)T_0-\mu F_0(y)|
 \ge (1-o(1))2^K/q.
$$
Here $\mu F_0(y)$ is either zero or bounded, and $2^K/q\ge A\to\infty$.
Thus $C_K(m)\ge(1-o(1)) A$. By (3)–(4) the increase in going from $m$
to $\lfloor(1+\epsilon/2)m\rfloor<R$ is at least a fixed positive
multiple of $A$, contradicting the minimality of $R$.

## 3. Rounding in a slightly longer interval

Fix $0<\epsilon<1/4$. We use the upper bands from Section 1 at a scale
$N$ specified below. Our initial vector has a prefix at $B$ of length
at most $N+1$, then the reserved disjoint pairs in those bands. Use
the $H$ alternating signed copies of the pairs from
[Section 3 of the pointwise estimate](pointwise-width.md#3-choosing-the-binary-moment-and-switching-pairs).
The initial high digits have magnitude at most one and contribute
$O_\epsilon(N^{3/2})$ in total to each of $T_0,T_K,F_0$ and to
each copy's subset half sum. All positions fit in width
$\lceil(1+\epsilon)N\rceil$ since $K=o(N)$.

It suffices to achieve $2U\alpha=h+\tau$ with $h$ odd and
$$
 |T_0-\tau|+|T_K-2^K\tau|+|F_0(y)|=o(H P_e(N)).
 \tag{5}
$$
Indeed the integral targets $z_0,z_K$ and, if needed, $z_*$ of the
linked Section 3 then have this same bound. Split the targets among
the $H$ copies as there. Each piece is within $o(P_e(N))$ of its
corresponding half sum since $N^{3/2}=o(P_e(N))$. The exact subset
result from Section 1 and the pair switches finish the construction.
In the odd case we may omit the $|F_0(y)|$ term in (5).

**If $L\le(1+2\epsilon)R$**, take $N=\lfloor L\rfloor+2$.
Dirichlet approximation supplies a reduced $a'/q'$ with
$q'\le 2^N$ and $|q'\alpha-a'|\le2^{-N}$. Necessarily $q'>2^K$.
Otherwise its cross determinant with $a/q$ vanishes by the same bound
as in Section 2, including for even $q'$, and equality of the reduced
fractions contradicts $N>L$. Use the signed representation of a low
moment below $q'$ from the large-grid case of the pointwise proof.
It gives $2^K|\tau|=O(1)$ and prefix contributions $O(N^{3/2})$,
so (5) holds.

**If $L>(1+2\epsilon)R$**, take $N=R$. By finite-dimensional norm
duality, $C_K(N)$ is the maximum of $T_K$ on the real box
$|y_n|\le1$ in the first $N$ positions, subject to $T_0=0$ and,
in the unit case, $F_0=0$. Indeed a norming functional for the
quotient of $\ell^1$ by the specified span lifts to a functional of
norm one annihilating that span. Since $C_K(N)\ge A$, by scaling
there is a real vector in the box of height $H$ with
$$
 T_0=0,\qquad T_K=2^K/q,
 \qquad F_0=0\quad\text{in the unit case}.
$$
Set aside the first $K$ digits for the moment. Their removal costs
$O(HK^2)$ in each row. Round each other prefix digit independently
to its floor or ceiling with mean the original value. By the second
moment we can make all three rounding errors $O(N^{3/2})$, with
height still at most $H$.

The reserved $K$ digits can represent any ordinary binary integer
below $q$. Choose it after all the other digits so
$2Ua\equiv q+1\pmod{2q}$, possible since $q$ is odd and $(a,q)=1$.
Thus for some odd $h$,
$$
 2U\alpha=h+\tau,\qquad
 |\tau-1/q|\le 2H2^{\lceil(1+\epsilon)N\rceil-L}/q=o(1/q).
$$
This uses $N/K\to\infty$ and $H\le2^K$. The restored digits cost
$O(K^2)$ in each row. Since $HK^2=o(H P_e(N))$ and
$2^K/q=HA\le H C_K(N)\ll H P_e(N)$, (5) follows.

The resulting width in either case is at most
$((1+\epsilon)(1+2\epsilon)+o(1))\min(L,R)$.
Letting $\epsilon$ decrease to zero proves (1).

## 4. A mean distance for rationality

Take independent uniform residues $r_p$ modulo each prime and define
$$
 G_j=\prod_{p:r_p+j\equiv0\bmod p}(1-1/p),\qquad
 T'_h=\sum_{j\ge1}2^{-j}G_{h+j},\qquad
 b_K=\inf_{\lambda,\mu}\mathbb E|T'_K-\lambda T'_0-\mu G_0|.
$$
The products can be defined by decreasing limits. The expected cost
of dropping factors at $p>z$ is at most $\sum_{p>z}p^{-2}$.
Again minimizing coefficients are bounded uniformly. Conditional on
$r_2$ even or odd, the two mean vectors $(T'_0,G_0)$ are
$(5/6,1/2)$ and $(2/3,1)$ respectively, times the common product
over odd primes of $1-1/p^2$. They are linearly independent.

For $K=O(\ln N)$ we have
$$
 C_K(N)=\frac{N^2}{4}\big(b_K+o(f(e))\big).
 \tag{6}
$$
To see this, replace each $a_{n+j}$ in the three rows by
$(n/2)g(n+j)$, where $g(t)=\varphi(t)/t$. This costs $O(K+1)$
per position after summing the geometric tails. Drop tail indices
$j>\lceil\log_2 N\rceil$ in each tail and retain only primes through
$z=\sqrt{\ln N}$ in the products. For a fixed remaining shift the
mean absolute error in $g$ from this cutoff is
$O(1/z+\ln(2N)/N)$ by counting multiples. These errors are uniform
over bounded coefficients and the geometric weights sum to one.
The truncated absolute expression after removing $n/2$ is bounded
and periodic of period $Q=\prod_{p\le z}p=N^{o(1)}$, with period
mean given by the Chinese remainder theorem in the truncated model.
Thus restoring the factor $n/2$ and summing costs $O(NQ+KN)$ beyond
$N^2/4$ times that period mean, by partial summation. The corresponding
model truncation error is $O(1/z)$. Since $1/z=o(f(e))$ in this
range, taking infima proves (6). Applying (6) and (3) with $N=2^K$
also gives $b_K\asymp f(e)$.

For rational $S$ and $H=1$, the fixed odd denominator part $q$
gives the exact grid and $L=+\infty$ eventually. By (3), $R$ is of
order $2^{K/2}/\sqrt{q f(e)}$. Applying (6) at $R-1$ and $R$ and
using the defining crossing gives (2) from (1).
