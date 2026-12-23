# Small values in the gap and a divisor for the full integer kernel

Use the [gap notation](gap-residue.md), with $I=[K+3,K^4]$,
$a_n=\varphi(n)/2$, $F_j(y)=\sum_{n\in I}y_n a_{n+j}$, and
$R_g=\sum_{j=0}^g2^{g-j}F_j$. We make the values left free in the
gap small compared with the allowed coefficients. We also identify a
single divisor that governs the attainable current pairing when there
is **no gap**. All logarithms without subscripts are natural.

## 1. Statements

For all sufficiently large $K$ there is an integer $m$ with
$1\le m\ll K\log K$ for which
$$
 F_0(y)=m,\qquad F_j(y)=0\quad(1\le j\le K),\qquad
 \|y\|_\infty\le \exp(O(\sqrt K\log K))
 \tag{1}
$$
has an integral solution. It is the parity of such an $m$ that
matters. We do not know how to guarantee an odd value.

For the gap problem, let
$$
 (\log K)^2\le g\le \sqrt K.
$$
For every sufficiently large $K$ we can achieve
$$
 \begin{aligned}
 F_0(y)&=1,\qquad F_j(y)=0\quad(g<j\le K),\\
 |F_j(y)|&\ll K^2(\log K)^2\quad(1\le j\le g),\\
 R_g(y)&\equiv0\pmod{2^{g+1}},\qquad
 \|y\|_\infty\le\exp(O(K\log K/g)).
 \end{aligned}
 \tag{2}
$$
If $S=\sum_{n\ge1}\varphi(n)2^{-n}$ is irrational, we may also
achieve the residue $2^g$ with all the same bounds at unbounded
depths, for any choice of $g$ in this range. For an irrational
$S$ with finite irrationality exponent, this works at all large
depths. For rational $S$ the second residue is impossible with
these bounds at large depths. This last assertion follows from
[the rational obstruction](gap-residue.md#6-deducing-the-main-consequences).

In (2), bounding the coefficients alone would give exponentially
larger bounds on the gap values. To obtain polynomial bounds we first
construct a lattice of exact targets. We then change one target at
a time, working back from the last free position, without changing
the residue.

## 2. Common polynomial and exact targets

Take
$$
 C\sqrt K\log K\le L\le 2K
$$
with $C$ a sufficiently large absolute constant. Consider all polynomials
$P$ of degree at most $K$ with coefficients in $[-1/2,1/2]$ such that
$$
 \max_{n\in I}\|(P(E)a)_n\|\le e^{-L}.
 \tag{3}
$$
Here $E$ means forward shift and $\|\cdot\|$ distance to the nearest
integer. There is a single primitive integer polynomial
$Q=\sum_{j=0}^d q_j x^j$ with $q_0\ne0$ such that
$$
 d\ll K\log K/L,\qquad M(Q)\ll K\log K,\qquad
 \|QP-U_P\|_\infty\le\exp(-L+O(K\log K/L))
 \tag{4}
$$
for an integral polynomial $U_P$ for every such $P$.
The norm in (4) is on coefficients and $M$ is Mahler measure.

Indeed [the individual estimate](gap-residue.md#3-the-relation-at-variable-precision)
applies even with threshold $K^3 e^{-L}$, using $L-3\log K$
in place of $L$. An individual reduced denominator cannot have
zero constant term, since (4) for that pair would give a common
factor $x$ with the numerator. Take the primitive least common
multiple of the reduced denominators. To verify the uniform bounds,
use [the common denominator construction](dual_structure.md#6-one-denominator-for-all-phases).
Starting at denominator one, add an original phase whose denominator
does not yet divide the current one, multiplied by a positive integer
at most one plus the degree of the new least common multiple.
One can avoid cancellation of every irreducible in the new denominator
since each can forbid at most one scalar. The exact relations for
the two integer rows, multiplied by the polynomial quotients, give
that denominator for the new phase after coefficient reduction.
Uniqueness follows by cross multiplication and rank of the
$K+O(K\log K/L)$ shifted rows as in the cited argument.
The degree increases each time. Through $O(K\log K/L)$ steps all
multipliers are $O(K\log K/L)$ and the total error is less than
$K^3 e^{-L}$. Choosing the implicit step bound larger than the
individual degree bound forces termination. Thus $Q$ itself occurs
as a reduced denominator at the enlarged threshold. Multiplying
individual relations by the integral quotients, of coefficient sum
at most $2^d M(Q)$, proves (4).

In particular, **if $Q(2)=0$**, (5) of
[the gap estimate](gap-residue.md#2-quantitative-statement-and-the-binary-factor)
holds, with the polynomial loss from $K^3$ absorbed in the exponent.
This follows from the occurrence of $Q$ as a reduced denominator
and the doubling argument of that note. In consequence $Q(2)\ne0$
at unbounded depths for irrational $S$, and eventually for irrational
$S$ with finite irrationality exponent. These statements apply to
any choice of $L$ in the given range.

Here is the useful lattice of targets. Take integers $c_i$,
$0\le i\le K$, with $\max |c_i|\le e^{L/3}$, and put
$$
 t_j=\sum_{i=j}^K c_i q_{i-j}\qquad(0\le j\le K)
 \tag{5}
$$
using zero for out-of-range coefficients of $Q$. There is an
integral $y$ with **all** $F_j(y)=t_j$ and
$\|y\|_\infty\le 4K^3 e^L$. Indeed for every phase (3),
$$
 \left\|\sum_j P_j t_j\right\|
 =\left\|\sum_i c_i [x^i](QP)\right\|
 \le (K+1)e^{L/3}\exp(-L+O(K\log K/L))=o(1).
$$
Apply [the finite Fourier argument](gap-residue.md#5-a-finite-distribution-giving-the-exact-vector)
with all $K+1$ coordinates exact and no residue character. The
integrand is nonnegative on (3), and bounded below on the same small
box since that box lies in (3) and the displayed distance is $o(1)$.
The outside estimate is unchanged. This proves the assertion.
Taking just $c_0=\operatorname{sgn}(q_0)$ gives (1) since
$|q_0|\le M(Q)$.

## 3. A single divisor for the current pairing

There is a sharper version of (1) at each precision $L$. For every
phase (3) take the constant coefficient of $U_P/Q$ expanded at
zero, namely $[x^0]U_P/q_0$. Let $D$ be the least common multiple
of the positive denominators of all these rational numbers in lowest
terms. Then $D\mid q_0$, so $D\ll K\log K$. For **every** integer
$m$ of magnitude $\le e^{L/3}$, with the future pairings all zero,
we have the two implications
$$
 \begin{array}{ll}
 D\mid m &\Longrightarrow\quad
 \text{there is a solution with }F_0=m,\ \|y\|_\infty\le4K^3 e^L,\\
 D\nmid m &\Longrightarrow\quad
 \text{every solution with }F_0=m\text{ has }\|y\|_\infty\gg
                 e^L/(K^5\log K).
 \end{array}
 \tag{6}
$$
For the first use (4) to get $\|mP_0\|=o(1)$ on (3) and repeat
the same Fourier argument. In the second case there is a phase
for which $m[x^0]U_P/q_0$ is nonintegral, hence of distance at least
$1/|q_0|$ to an integer. Thus $\|mP_0\|\ge 1/(2|q_0|)$ for large
$K$. Pairing (3) with $y$ gives the claimed lower bound.

In particular the full integer kernel can have a substantial barrier
at a given scale despite having a small nonzero current pairing.
Formula (6) puts all the possible current values up to $e^{L/3}$
under the same divisibility test, with a polynomial loss in height
between the implications. The definition of $D$ uses the dual
frequencies and does not give a fast way to find it.

## 4. Reducing gap values while preserving the residue

For (2) take $L=A K\log K/g$ with $A$ a sufficiently large
absolute constant, so $d\le g/10$. In (5) use $c_i=0$ for $i>g$.
For the moment allow arbitrary sizes at the remaining positions.
Choose $c_0,\ldots,c_d$ to give $t_0=\sum_i q_i c_i=1$, possible
by primitivity, and start the other coefficients at zero. Write
$$
 \tau_i=\sum_{j=0}^i 2^{-j-1}q_{i-j},\qquad
 \sum_{j=0}^g 2^{-j-1}t_j=\sum_{i=0}^g c_i\tau_i .
$$
For $i\ge d$ we have $\tau_i=Q(2)/2^{i+1}$. If $Q(2)=0$ then
every $\tau_i$ is integral, since they are the series coefficients
of the integer polynomial $Q/(2-x)$. Otherwise
$v=v_2(Q(2))\le\log_2(3^d M(Q))<g-d$.
The initial sum on the right has denominator dividing $2^{d+1}$.
By changing $c_g$ we can therefore make it either zero or $1/2$
modulo one, since $\tau_g$ has denominator $2^{g+1-v}$. This
does not affect $t_0$ since $g>d$.

Work down through $i=g,g-1,\ldots,1$. With $e_j$ denoting the
coordinate vectors, add a suitable integer multiple of
$$
 2q_0(2e_i-e_{i-1})-2(2q_i-q_{i-1})e_0
 \tag{7}
$$
to $c$. This preserves $t_0$ and changes $\sum c_i\tau_i$ by an
integer because $2\tau_i-\tau_{i-1}=q_i$ and $2\tau_0=q_0$.
The change to $t_i$ per unit is $4q_0^2$ and all higher $t_j$
are fixed. Thus we can achieve $|t_i|\le2q_0^2$ throughout.
For $i>d+1$ one can even use $2e_i-e_{i-1}$ alone, since it
preserves both $t_0$ and the binary sum exactly. This gives
$|t_i|\le |q_0|$ at these later positions.

Finally the resulting $c$ lies within the height range of (5).
Indeed the polynomial with coefficients $t_g,t_{g-1},\ldots,t_0$
equals $Q$ times the polynomial with coefficients $c_g,\ldots,c_0$
modulo $x^{g+1}$. Every root $\alpha$ of $Q$ satisfies
$|\alpha|\ge1/M(Q)$ since $1\le |q_0|\le M(Q)\min(1,|\alpha|)$.
On $|x|=1/(2M(Q))$ we have $|Q(x)|\ge2^{-d}|q_0|$ by factoring
from the constant term. The series for $1/Q$ thus has coefficients
through degree $g$ of magnitude at most $2^d(2M(Q))^g$ by the
Cauchy estimate. Consequently
$$
 \max_i |c_i|\le (g+1)(1+2q_0^2)\,2^d(2M(Q))^g
              \le \exp(O(g\log K))\le e^{L/3}
$$
by $g^2\le K$ and the choice of $A$. Applying (5) gives (2)
and the additional residue when $Q(2)\ne0$.
