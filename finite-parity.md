# One occurrence can force the odd pairing at later depths

An exponentially accurate approximation by shifted totients can involve a denominator factor $R$ even when the approximation has **no prescribed constant coefficient**. If $R(0)$ is even, one such occurrence suffices to produce a parity phase at later depths, on the remaining part of the interval. The bound is uniform in $R$. No persistence hypothesis is needed.

This bridges [transfer to several independent directions](slope-jump.md) and [parity for a fixed persistent factor](cross-scale.md). We use the [dual structure theorem](dual_structure.md). All logs are natural.

## 1. Quantitative statement

Let $a_n=\varphi(n)/2$, $n\ge3$, and write $E$ for the forward shift. Fix constants $c>0$ and $A\ge4$. Suppose that on $[K+3,N]$ with $K^4\le N\le K^A$ we have
$$
 \deg P\le K,\quad \|P\|_\infty\le1/2,\qquad
 \|P(E)a-b\|_\infty\le e^{-cK},\quad b\text{ integral}.
$$
The polynomial norm here is the maximum absolute coefficient. Let $R$ be any primitive irreducible factor of the reduced denominator of this pair on the prefix ending at $K^4$. Assume $R(0)$ is even. Use the notation
$$
 r=\deg R,\qquad \sigma=\frac{\log M(R)}r,\qquad
 L=rK\max(0,\sigma-c)+C(\log K)^3
 \tag{1}
$$
where $M$ is Mahler measure and $C$ is a sufficiently large constant depending only on $A,c$.

**Theorem.** For all sufficiently large $K$ and every integer $t$ with
$$
 t\ge K+2r(1+L/\log 2),\qquad
 t+3\le H\le N-t-3\deg Q,
 \tag{2}
$$
where $Q$ denotes the reduced denominator of the original pair, there is a polynomial $P_t$ of degree at most $t$, with $P_t(0)=1/2$ and $\|P_t\|_\infty\le1/2$, and an integer row $b_t$ on $[t+3,H]$ such that
$$
 \|P_t(E)a-b_t\|_\infty\le e^{-\sigma t+L}.
 \tag{3}
$$
In particular any integral vector $y$ on this interval with odd current pairing and zero pairings with all shifts $1,\ldots,t$ satisfies
$$
 \sum_n |y_n|\ \ge\ \tfrac12 e^{\sigma t-L}.
 \tag{4}
$$
Indeed the scalar product with the error in (3) is a half-integer outside $\mathbb Z$.

Since $r+\log M(R)=O_c(\log K)$, we always have $L=O_{A,c}(K\log K)$. Thus for $t\ge K(\log K)^3$ in the allowed range the loss in the exponent per shift is $O_{A,c}(1/(\log K)^2)$. For $N=K^5$, for example, this includes all such $t$ through $\lfloor(K^5/2)^{1/4}\rfloor$ with $H=t^4$. For $N=K^4$ one must shorten the right endpoint relative to $t^4$. When $\sigma-c=O((\log K)^2/K)$, only $O_{A,c}((\log K)^4)$ extra shifts suffice and $L=O_{A,c}((\log K)^3)$, with constants also depending on the implied constant in the hypothesis.

## 2. An integral inhomogeneous recurrence with a controlled right side

Let $d=\deg Q$, $J=Q/R$ and $m=K+d$. By [the dual theorem](dual_structure.md), $d=O_c(\log K)$, both $\|Q\|_1$ and $\|J\|_1$ are polynomially bounded, and there is an integral numerator $U$ coprime to $Q$ with $\deg U\le m$. On the prefix we have $Q(E)b=U(E)a$ through $K^4-d$. Applying the coefficient estimate (7) of that theorem to $QP-U$ on the prefix yields
$$
 \|QP-U\|_\infty\le K^{O_c(1)} e^{-cK}.
$$
In fact $(QP-U)(E)a=Q(E)(P(E)a-b)$ there. The integer discrepancy $Q(E)b-U(E)a$ therefore has magnitude below one all the way through $N-d$, since $N\le K^A$. It vanishes there as well.

Put $b_0=J(E)b$, $P_0=JP$ and $V=U-RP_0$. Then
$$
 R(E)b_0=U(E)a,\qquad
 \|V\|_\infty+\|b_0-P_0(E)a\|_\infty\le K^{O_c(1)}e^{-cK},
 \qquad\deg P_0\le m-r.
 \tag{5}
$$
The row $b_0$ is available through $N-d+r$ and its equation through $N-d$.

We claim that on $[K+3,N-d]$ there is an integral row $u$ and a positive integer $D$ with
$$
 R(E)u=Da\ \text{where defined},\qquad
 D+\|u\|_\infty\le
 \exp\!\left((\log M(R)-rc)K+O_{A,c}((\log K)^3)\right).
 \tag{6}
$$
For the proof consider the square matrix of
$$
 (F,G)\longmapsto RF+UG,\qquad \deg F<m,\quad \deg G<r
$$
in the monomial bases of domain and target of degree below $m+r$. It is nonsingular by coprimality. Write $D$ for the absolute determinant. The adjugate, with the appropriate sign, gives integral $F,G$ with $RF+UG=D$.

In the matrix we may replace $U$ by $V$ without changing its determinant, since the columns $x^i RP_0$, $0\le i<r$, are combinations of the first $m$ columns. The solution for this modified matrix is $(F+GP_0,G)$ with the same constant right side $D$. We record an upper bound for the volumes used in Cramer's rule.

For $h=m$ or $m-1$, the volume of any $h$ of the first $m$ columns is at most
$$
 M(R)^h (m+r)^{r(r+1)} .
 \tag{7}
$$
To see this, multiply the selected monomials successively by the linear factors $x-\alpha$ of $R$ over $\mathbb C$. The matrix at each step is bidiagonal. Every $h$-minor has at most one nonzero term in its determinant expansion, since distinct matched rows for increasing columns must be strictly increasing. Thus each minor has magnitude at most $\max(1,|\alpha|)^h$. The number of choices on either side is at most $(m+r)^{r+1}$, because the codimension is at most $r+1$. By Cauchy–Binet the list of $h$-minors is multiplied by a matrix with these entries and operator norm at most $(m+r)^{r+1}\max(1,|\alpha|)^h$. Its Euclidean norm gives the volume. Include the leading coefficient of $R$ to obtain (7).

In the modified determinant all $r$ other columns have norm at most $K^{O_c(1)} e^{-cK}$. Replacing a column by the constant polynomial $1$ for Cramer's rule loses at most one such small factor. More precisely (7) gives
$$
 D+\|F+GP_0\|_\infty+e^{-cK}\|G\|_\infty
 \le M(R)^m e^{-rcK}\exp(O_c((\log K)^3)).
$$
Indeed replacing an $R$ column preserves all $r$ small columns, while replacing a $V$ column preserves $r-1$. Define
$$
 u=F(E)a+G(E)b_0=(F+GP_0)(E)a+G(E)(b_0-P_0(E)a).
$$
The first expression gives integrality and the recurrence, and the second proves (6) by (5), absorbing $d\log M(R)=O_c((\log K)^2)$. In particular $D+\|u\|_\infty\le e^L$ with room for any further polynomial factors by increasing $C$ in (1).

## 3. Removing the power of two on a finite interval

Write $D=2^vD'$ with $D'$ odd. Factor the reduction of $R$ modulo two as $x^j$ times a polynomial with constant coefficient one. By primitivity and even $R(0)$ we have $1\le j\le r$. Lift to
$$
 R=x^j S_0+2F_0,\qquad
 S_0,F_0\in\mathbb Z[x],\quad S_0(0)=1,\quad \deg S_0\le r-j.
$$
We may take the coefficients of $S_0$ in $\{0,1\}$. Since $R(E)u=Da$,
$$
 E^{jv} S_0(E)^v u=(R(E)-2F_0(E))^v u\equiv0\pmod{2^v}
$$
whenever all the required indices through $n+rv$ are available. Every expanded term contains either $R(E)$ or a factor $2^v$. For $v=0$ the divisibility is automatic.

Put $z=u/D$. On the interval starting at $K+3+jv$, the polynomial
$$
 U_* = D'\frac{R(0)}2 S_0^v
$$
has $U_*(E)z$ integral through index $N-d-rv$ if that interval is nonempty. Its constant coefficient divided by $R(0)$ is a half-integer outside $\mathbb Z$. By (6), $v\le L/\log 2$. Thus (2) guarantees this integrality on $[t+3,H]$ and $\deg U_*\le t$. This step requires only a shift of at most $rv$ places, even if a period modulo $2^v$ is much larger.

## 4. Approximating the required residue class

Work in coefficient space through degree $t+r$. Let $\pi$ be orthogonal projection onto the complement of the real multiples of $R$. We will modify $U_*$ by an element of $Dx\mathbb Z[x]$. By the projection construction in [Section 5 of the fixed-factor proof](cross-scale.md), applied at degree $t-r$, there is an integral polynomial $W$ of degree at most $t$ with $R\nmid W$, at Euclidean distance at most
$$
 2\sqrt r\,M(R)^{-(t-r+1)/r}
$$
from the multiples of $R$ through degree $t$. This explicit bound is uniform in $R$.

The vectors $\pi(Dx^iW)$, $1\le i\le r$, form a real basis of the $r$-dimensional complement. Indeed $W$ is invertible modulo $R$ over $\mathbb Q$, hence over $\mathbb R$ by the same Bézout identity. A linear combination of $x,\ldots,x^r$ divisible by $R$ must be zero since $R(0)\ne0$. Each projected vector has length at most $2D\sqrt r\,M(R)^{-(t-r+1)/r}$ by shifting the same approximant.

Round the coordinates of $-\pi(U_*)$ in this basis to the nearest integers. Adding the corresponding integral combination of $Dx^iW$ to $U_*$ gives a polynomial $U_t$ with
$$
 U_t(0)=D'R(0)/2,\qquad
 \|\pi(U_t)\|_2\le Dr^{3/2} M(R)^{-(t-r+1)/r}.
$$
The row $U_t(E)z$ is still integral on $[t+3,H]$, because $Dz=u$ is integral. All indices up to $H+t+r$ are available by (2).

Write $U_t-RP'_t=\pi(U_t)$ with $\deg P'_t\le t$. Change $P'_t(0)$ to $D'/2$, increasing the residual norm by at most a factor $1+\|R\|_2/|R(0)|$. Subtract a polynomial $F_t\in\mathbb Z[x]$ from the modified $P'_t$ to normalize its coefficients, choosing the constant coefficient of the result $P_t$ to be $1/2$. Subtract $RF_t$ from $U_t$ at the same time. This preserves integrality of $b_t=U_t(E)z$, since $R(E)z=a$.

Finally the error is $(RP_t-U_t)(E)z$. By Cauchy–Schwarz it is bounded in maximum norm by
$$
 \sqrt{t+r+1}\,(1+\|R\|_2/|R(0)|)\,r^{3/2}
 M(R)^{-(t-r+1)/r}\|u\|_\infty.
$$
The $D$ from rounding cancels with the denominator of $z$. All factors outside $e^{-\sigma t}\|u\|_\infty$ are polynomially bounded in $K$ by $t\le K^A$ and $\|R\|_1\le 2^r M(R)$. Equation (6) now proves (3) with the choice of $C$ in (1).

This mechanism explains why an even constant term matters on a single finite interval. It still permits the factor $2-x$ with $\sigma=\log 2$, exactly the rate relevant to Erdős #249.

## 5. Reading the growth of the minimum from the factors

For $A\ge4$ use the canonical interval $[K+3,\lfloor K^A\rfloor]$. Let $h_K(A)$ be the minimum peak coefficient of an integral odd witness cancelling shifts $1,\ldots,K$ there, and set
$$
 g_K(A)=K^{-1}\log h_K(A).
$$
One can use the minimum weighted cost instead, since the two differ by at most a polynomial factor. Fix a single $c>0$. Take all phases at error at most $e^{-cK}$ on this interval, with **unrestricted constant coefficient** subject to the usual bound of $1/2$. Let $s_K(A,c)$ be the largest $\sigma(R)$ among their irreducible denominator factors with even constant coefficient, or zero if none occur. These denominators are again read on the prefix through $K^4$. Let $g^+,s^+$ denote the respective limit superiors as $K\to\infty$ and $g^-,s^-$ the limit inferiors.

For either choice of sign and every $4\le A<A'$ we have
$$
 s^\pm(A',c)\ \le\ g^\pm(A)\ \le\ \max\{c,s^\pm(A,c)\}.
 \tag{8}
$$

For the first inequality, given a large $t$ take $K=\lfloor t/(\log t)^3\rfloor$, $N=\lfloor K^{A'}\rfloor$ and $H=\lfloor t^A\rfloor$. If an even factor occurs, (2) holds since $rL=O_{A',c}(K(\log K)^2)$ and $t^A=o(K^{A'})$. By (4), dividing by the number of columns to bound the peak,
$$
 g_t(A)\ge s_K(A',c)-o(1).
$$
This holds also if there is no factor since $g_t(A)\ge0$. As $t$ runs through the integers, this $K$ takes every sufficiently large integer value, by monotonicity and the derivative bound for $t/(\log t)^3$. This proves both lower bounds.

For the second inequality the [parity transference proof](dual_structure.md) works with the right endpoint $\lfloor K^A\rfloor$, since its losses are polynomial in that endpoint. Thus there is a parity phase with error at most $K^{O_A(1)}e^{-Kg_K(A)}$. If this estimate exceeds $e^{-cK}$ then $g_K(A)\le c+O_A((\log K)/K)$. Otherwise the reduced denominator has an even constant term, so it has at least one irreducible factor $R$ with even constant term. Coefficient recovery as in Section 2 gives
$$
 \|QP-U\|_\infty\le K^{O_{A,c}(1)}e^{-Kg_K(A)}.
$$
Evaluating at the roots of $R$ in the nonzero integer resultant gives
$$
 1\le M(R)^{K+d}\left((K+d+1)\|QP-U\|_\infty\right)^r .
$$
Since $d+\sigma=O_c(\log K)$, this implies $g_K(A)\le s_K(A,c)+O_{A,c}((\log K)^2/K)$. These pointwise bounds prove the upper half of (8).

Both $g^\pm$ are nonincreasing in $A$, so outside at most countably many $A>4$ they are continuous from the left, allowing the value $+\infty$ by composing with $\arctan$. At every such $A$, approaching it from below in (8) gives
$$
 \max\{c,g^\pm(A)\}=\max\{c,s^\pm(A,c)\}
 \qquad\text{for every }c>0.
 \tag{9}
$$
Thus, except possibly at those interval exponents, one fixed weak accuracy threshold recovers both limiting growth rates above that threshold. This does not assert pointwise equality at individual depths. In particular it does not give an upper bound below $\log 2$ for $g^-(A)$, which would suffice for irrationality.
