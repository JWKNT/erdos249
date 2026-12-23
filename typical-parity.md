# The cost of the specific odd pairing at typical depths

Fix any $A>1$. At depth $t$ put $N_t=\lfloor t^A\rfloor$,
$I_t=[t+3,N_t]\cap\mathbb Z$ and $a_n=\varphi(n)/2$. Define
$$
 h_t=\min\left\{\max_n|y_n|:\ y\in\mathbb Z^{I_t}, \sum_n y_n a_n\text{ odd}, \sum_n y_n a_{n+j}=0\ (1\le j\le t)\right\},
 \qquad g_t=\frac{\log h_t}{t}.
$$
The minimum exists for large $t$ by [linear interpolation](interpolation.md#5-linear-support-and-uniform-cost).
All logs are natural. Set $c_t=(\log\log t)^{-1/4}$.
Look at all pairs
$$
 \deg P\le t,\quad \|P\|_\infty\le 1/2,\quad b\in\mathbb Z^{I_t},
 \qquad \|P(E)a-b\|_\infty\le e^{-c_t t}.
 \tag{1}
$$
The polynomial norm is the maximum absolute coefficient and $E$ is
forward shift. **There is no restriction on the constant coefficient
beyond the norm bound.** Let $s_t$ be the largest
$$
 \sigma(R)=\frac{\log M(R)}{\deg R}
$$
among the irreducible factors $R$ with even constant term of the
[reduced denominators](dual_structure.md) in (1), or zero if none occur.
Here $M$ denotes Mahler measure.

**Theorem.** For each fixed $A>1$, outside a set of logarithmic
density zero,
$$
 \boxed{\displaystyle g_t=s_t+o(1).}
 \tag{2}
$$
More precisely the following bounds hold there for all sufficiently
large $t$, writing $l_t=\log\log t$.
$$
 s_t-O_A(e^{-l_t^{1/8}})\le g_t\le
 \max\{c_t,s_t\}+O_A(1/\sqrt{t\log t}).
 \tag{3}
$$
The upper bound holds at **every** sufficiently large depth. The
statement also holds if the peak is replaced by the weighted cost in
[the binary criterion](interpolation.md), since the two differ by at
most a polynomial factor.

In particular the occurrence of an even factor of rate bounded away
from zero in any sufficiently accurate row forces a corresponding lower
bound on the odd-witness height at the **same** typical depth. This
strengthens the [comparison between interval exponents](finite-parity.md#5-reading-the-growth-of-the-minimum-from-the-factors).
The theorem is unconditional. It does not exclude $2-x$, which
rationality would supply with $\sigma=\log 2$.

## 1. Uniformity as the tolerance changes

Here are the estimates needed from [the dual proof](dual_structure.md#9-shorter-intervals-and-quantitative-bounds)
when the exponential rate slowly tends to zero. Work on a block
$X\le t\le X^\beta$, $\beta=(1+A)/2$, and put
$$
 \Lambda=\log X,\quad l=\log\Lambda,\quad c=l^{-1/4}.
$$
In this block $c_t=(1+o(1))c$. At any depth $k$ between $X$ and
$X^\beta(\log X)^5$ and any tolerance $\epsilon\le e^{-ck/10}$,
with interval $[k+3,N]$ ending between $C k\log^2(2k)$ and $k^{O_A(1)}$,
the common denominator $Q$ satisfies
$$
 \log M(Q)\ll_A\Lambda,\qquad \deg Q\ll_A\Lambda/c.
 \tag{4}
$$
For any nonconstant irreducible $R$ in the reduced denominator of a
particular pair of nonzero error $\epsilon'$ in this family, one has
$$
 \log(1/\epsilon')\le
 (k+\deg Q)\sigma(R)+O_A(\sqrt{k/\log k}).
 \tag{5}
$$
A pair of zero error has no nonconstant factor.

For clarity, first enlarge the tolerance to $e^{-ck/10}$, and restrict
to the prefix ending at $\min(N,k^4)$. In Sections 4–5 of the dual
proof take $h=\lceil\log^2 k\rceil$ as there. The initial rounding and
division cost $\exp(O_A(k/\log k))=\exp(o(ck))$, even allowing the
auxiliary tolerance multiplied by $k^3$. Thus the initial reduced
relation has coefficient error at most $e^{-ck/11}$ for large $X$.
The counting argument with $J=\lceil k\log k\rceil$ gives
$\log M(Q_0)\ll\log k$ for each reduced denominator. Indeed
$\log H\ge ck/10-O(\log k)$ there, whereas the initial multiplier
and the division step give $\log\|Q_0\|_1=O_A(k/\log k)$. The resultant then gives
$\deg Q_0\ll (\log k)/c$. Combining denominators as in Section 6
requires at most $O_A(\Lambda/c)$ successful additions with multipliers
$O_A(\Lambda/c)$ before the degree bound would be violated. This fits
inside the auxiliary tolerance and the initial degree limit $h$,
proving (4). The argument also bounds the coefficient sums of the
reduced polynomials $Q_0,U_0$ by $\exp(O_A(\Lambda/c))$, using
$\|Q_0\|_1\le2^{\deg Q_0} M(Q_0)$ and $U_0\approx Q_0P$.

The reduced exact relation extends to the full interval by integrality
as in [Section 1 of the jump proof](typical-jumps.md#1-local-consequences-of-a-factor).
Apply [coefficient recovery](recovery.md) on the prefix to
$Q_0P-U_0$ using the particular row's true error. The result is
$$
 \|Q_0P-U_0\|_\infty\le
 \epsilon'\exp(O_A(\sqrt{k/\log k})),
$$
absorbing $\exp(O_A(\Lambda/c))$ and polynomial factors. The nonzero
resultant of $R,U_0$ gives (5). If $\epsilon'=0$ the polynomial
identity $Q_0 P=U_0$ precludes any nonconstant denominator by
coprimality. Uniqueness of reduced relations continues to hold for
degrees $O_A(\Lambda/c)$ by cross multiplication and linear interpolation.

**Upper bound for $g_t$.** The [Gaussian transference estimate](dual_structure.md#2-why-a-parity-phase-matters)
gives a phase with constant coefficient $1/2$ and error at most
$t^{O_A(1)}e^{-tg_t}$. If this exceeds the tolerance of (1), then
$g_t\le c_t+O_A((\log t)/t)$. Otherwise the reduced denominator has
nonzero even constant term, as in Section 4 of the dual proof, so an
even factor occurs. Applying (5) to it proves the upper bound of (3),
since $\deg Q\ll_A\Lambda/c$ and $\sigma(R)\ll_A\Lambda$.

## 2. Counting distinct factors across the block

Take the union $\mathcal R$ of all irreducible factors occurring
in (1) anywhere in the block, normalized to be primitive with positive
leading coefficient. Put $r=\deg R$ and
$$
 B_R=1+r+\log M(R).
$$
We claim
$$
 \sum_{R\in\mathcal R} B_R\ll_A \Lambda/c,\qquad
 |\mathcal R|\ll_A \Lambda/(c\sqrt l).
 \tag{6}
$$

For an occurrence at $s$ use the Bézout construction of
[the jump proof](typical-jumps.md#1-local-consequences-of-a-factor)
with $F=R$, which gives $R(E)z^{(s)}=a$ on
$J_s=[s+3,N_s-\deg Q_s]$ wherever defined. Here $Q_s$ is the individual
reduced denominator. We have the more precise height bound
$$
 D_s'+\|D_s'z^{(s)}\|_\infty\le \exp(C_A s B_R)
 \tag{7}
$$
with $D_s'>0$ integral and $D_s'z^{(s)}$ integral. Indeed the Sylvester
matrix has $s+O_A(\Lambda/c)$ or fewer columns from $R$, each of norm
at most $2^r M(R)$, and only $r$ columns from the numerator of norm
at most $\exp(O_A(\Lambda/c))$. Hadamard for the determinant and
cofactors gives (7), also absorbing the original rows and the factor
$Q_s/R$.

Transfer each such $R$ from one occurrence to the common depth
$T=\lceil X^\beta\Lambda^4\rceil$ with interval ending at
$H=\lceil T(\log T)^3\rceil$ as in [Section 3 of the jump proof](typical-jumps.md#3-transferring-independent-directions).
All necessary indices lie in $J_s$. For a single irreducible the
polynomial approximation used there follows directly by projecting
integer polynomials of degree at most $T$ modulo $R$. The projection
lattice has covolume at most $M(R)^{-(T+1-r)}$, giving a nonzero
residual of Euclidean norm at most $2\sqrt r M(R)^{-(T+1-r)/r}$
by the [volume argument](cross-scale.md#5-from-a-global-solution-to-all-large-scales).
Thus an integral row from $D_s'z^{(s)}$ has denominator exactly $R$
and error at most
$$
 \exp\big(-\sigma(R)T+O_A(sB_R+\Lambda/c)\big).
$$
In detail, write the integral polynomial as $v=V+RW$ with $V$ this
residual. Use $v(E)D_s'z^{(s)}$ and the predictor $D_s'W$. Its
numerator is $D_s'v$ before normalization and $R\nmid v$. By (5),
$\sigma(R)\ge c/2$ for large $X$, and $B_R\ll_A\Lambda/c$, so this
error is below $e^{-cT/10}$. By (4) the product of the distinct $R$
has degree $O_A(\Lambda/c)$ and log Mahler measure $O_A(\Lambda)$,
proving the first bound in (6). Those with $B_R>c_0\sqrt l$ already
satisfy the second count. The rest have coefficients at most
$\exp(O(c_0\sqrt l))$ and degree at most $c_0\sqrt l$. For a small
absolute $c_0$ there are at most $\exp(O(c_0^2 l))\le\sqrt\Lambda$
such integer polynomials. This proves (6).

## 3. Earlier and later occurrences for every factor

Set $\eta=\exp(-l^{1/8})$ and
$$
 L_R=(B_R/\eta)^{4+4/(A-1)} .
$$
For each $R$ mark two intervals, starting at its first occurrence $s_R$
and ending at its last occurrence $u_R$ in the block.
$$
 [s_R,L_R s_R],\qquad [u_R/L_R,u_R].
$$
The total harmonic mass of the marked integers in the block is
$$
 \ll_A\sum_{R\in\mathcal R}(1+\log B_R+l^{1/8})
 \ll_A \Lambda/l^{1/8}.
 \tag{8}
$$
For the logarithms use concavity and (6). If $n=|\mathcal R|>0$,
their sum is at most $n\log(C_A\Lambda/(cn))$, which is
$O_A(\Lambda\log l/(c\sqrt l))$ by maximizing over the permitted $n$.
This is why one can account for every distinct factor at once.

At an unmarked depth $t$, each $R$ occurring there has occurrences
$s=s_R\le t/L_R$, $u=u_R\ge L_R t$. Join the solutions $z^{(s)}$
and $z^{(u)}$ as in [Section 2 of the jump proof](typical-jumps.md#2-two-occurrences-control-the-interval-between-them).
Their overlap has length $\gg X^A$, so the homogeneous growth lower
bound in log size is $\gg c X^A$, larger than $O_A(X^\beta\Lambda/c)$.
Integrality of $w=D_s'z$ persists from $s+3$ through $N_t+t+2r$
because the loss at the far right is at most
$r\log_2 D_u'=O_A(u(\Lambda/c)^2)=o(N_u)$.
The weighted estimate there, now using
$\theta=C_A' u B_R/(\max J_u)$ and (7), gives
$$
 \log(1+\|w\|_{\ell^\infty[t+3,N_t+t+2r]})
 \ll_A s B_R+t(t/u)^{A-1}B_R+r\Lambda
 \ll_A \eta t .
 \tag{9}
$$
Only the height bound at the two endpoints changed in that argument.

## 4. Forcing the odd pairing at this depth

Suppose $R(0)$ is even. We have $R(E)w=D_s'a$ and
$v=v_2(D_s')\ll_A s B_R$, hence
$$
 rv\ll_A s B_R^2=o(t).
$$
This allows [the finite parity construction, Sections 3–4](finite-parity.md#3-removing-the-power-of-two-on-a-finite-interval)
directly at $t$. We recall the interval and size details. Write
$R=x^j S_0+2F_0$ with $j\ge1$, $S_0(0)=1$, using its reduction
modulo two. Then $E^{jv} S_0(E)^v w$ is divisible by $2^v$ wherever
the required $rv$ extra indices are available, by expanding
$(R(E)-2F_0(E))^v$. Therefore
$$
 U_*=(D_s'/2^v)(R(0)/2) S_0^v
$$
has degree at most $t$, $U_*(0)/R(0)$ is a nonintegral half-integer,
and $U_*(E)z$ is integral on $I_t$. The shift needed at the left
is at most $rv<t-s$, and the right needs at most $rv$ extra indices.

Project polynomials of degree at most $t+r$ perpendicular to the real
multiples of $R$. By the rounding in Section 4 of the same proof, add
an integral combination of $D_s' x^i V_0$, $1\le i\le r$, where $V_0$
is an integral polynomial of degree at most $t$ with nonzero projection
of norm at most $2\sqrt r M(R)^{-(t-r+1)/r}$ at degree $t$.
The shifted projections form a basis by coprimality and $R(0)\ne0$.
The result $U_t$ still has $U_t(E)z$ integral and the same constant
coefficient, and its residual norm after projection is at most
$D_s' r^{3/2} M(R)^{-(t-r+1)/r}$. Adjust the real quotient's constant
term to $U_t(0)/R(0)$ and reduce its coefficients modulo integers,
adjusting $U_t$ by the corresponding multiples of $R$. This gives
a parity phase since $R(E)z=a$. Its error is at most
$$
 \sqrt{t+r+1}(1+\|R\|_2/|R(0)|) r^{3/2}
 M(R)^{-(t-r+1)/r}\|w\|_{\ell^\infty[t+3,N_t+t+2r]}
 \le \exp(-\sigma(R)t+O_A(\eta t))
$$
by (9). Pairing with any integer odd witness proves
$g_t\ge\sigma(R)-O_A(\eta)$ after absorbing $\log(2|I_t|)/t$.
Maximize over the even factors, using $g_t\ge0$ if there are none.

This proves (3) off the marked integers, since
$l_t=l+O_A(1)$. Finally take successive blocks with endpoints
$X_{j+1}=X_j^\beta$. The sum of (8) up to any $Y$ is $o(\log Y)$,
by geometric growth of $\log X_j$ and $l\to\infty$, bounding a final
partial block by the full block. This proves logarithmic density zero
of the exceptions and finishes (2).

## 5. How much height is saved by asking for just one odd pairing?

On the **same** $I_t$ let $\Lambda_t$ be the integer kernel of shifts
$1,\ldots,t$ only, of rank $d_t=|I_t|-t$. Write $L_t$ for the least
height at which its vectors span the real kernel, and $H_t$ for the
least height giving dimension $d_t$ modulo two. Let $s_t^{\rm all}$
be defined as $s_t$ using every irreducible factor in (1), regardless
of the parity of its constant term. Outside the same exceptional set,
$$
 \frac{\log L_t}{t}=s_t^{\rm all}+o(1),\qquad
 \frac{\log H_t}{t}=s_t^{\rm all}+o(1),\qquad
 \frac1t\log\frac{H_t}{h_t}=s_t^{\rm all}-s_t+o(1).
 \tag{10}
$$

Indeed let $\rho^*$ denote the least nonzero Euclidean length of an
integer row projected orthogonally to the real kernel. By
[Euclidean transference](slope-jump.md#6-rationality-puts-minima-on-both-sides)
and [the height comparison](minima.md), both log heights in (10)
equal $-\log\rho^*+O_A(\log t)$. An integer row realizing $\rho^*$
has an approximant $P(E)a$ of degree at most $t$ with $P(0)=0$,
and maximum error at most $\rho^*$. Normalize by subtracting integral
combinations of the same future rows. If $\rho^*\le e^{-c_t t}$,
the denominator in (1) is nonconstant. In fact a constant denominator
would give an integral numerator $U$ with $\|P-U\|_\infty<1/2$
by recovery, forcing $U=0$ by normalization, hence the normalized
row would be zero. This contradicts the nonzero projection. Applying
(5) therefore bounds $-t^{-1}\log\rho^*$ above by
$\max(c_t,s_t^{\rm all})+o(1)$, also when $\rho^*>e^{-c_t t}$.

Conversely take any factor $R$ present at the unmarked depth $t$.
Use $w=D_s'z$ from (9) with $R(E)w=D_s'a$. Take an integral polynomial
$v=V+RW$ of degree at most $t$ with $R\nmid v$ and
$\|V\|_2\le2\sqrt r M(R)^{-(t-r+1)/r}$, as in Section 2.
The integer row $E v(E)w$ differs from $D_s'E W(E)a$ by $E V(E)w$.
The extra shift makes the predictor use **only** shifts $1,\ldots,t$,
because $1+\deg W\le t-r+1\le t$. The projection is nonzero. A
relation with the future rows would, after applying $R(E)$ and using
row independence, imply $R\mid xv$, which is impossible since
$R(0)\ne0$. Thus (9) gives
$$
 \rho^*\le \exp(-\sigma(R)t+O_A(\eta t)).
$$
Taking the largest rate and using $L_t,H_t\ge1$ in the empty case
proves the first two assertions of (10). Subtraction of (2) proves
the last. In particular, at typical depths a positive exponential
saving over spanning the entire kernel can occur only when the largest
rate from an odd constant term exceeds every rate from an even one.
