# A common recurrence for exponentially accurate dual approximations

This note uses [short-interval integer interpolation](interpolation.md) and [the minor bound](determinants.md). The main statement uses right endpoint $K^4$ as a convenient scale. [Section 9](#9-shorter-intervals-and-quantitative-bounds) extends the result down to $C K\log^2(2K)$ and sharpens the degree and Mahler bounds. The resulting theorem constrains the obstruction to a short odd vector. It still allows the particular obstruction $2-x$ that rationality of the binary series would produce.

All logarithms are natural. For $n\ge3$ write $a_n=\varphi(n)/2$. Put
$$
 B=K+3,\quad N=K^4,\quad I=[B,N]\cap\mathbb Z,\quad
 (P(E)a)_n=\sum_j P_j a_{n+j}
$$
for $P(x)=\sum_j P_j x^j$. Write $\|P\|_\infty=\max_j|P_j|$ and $\|P\|_1=\sum_j|P_j|$. For $Q=q_d\prod_{i=1}^d(x-\alpha_i)\ne0$, its Mahler measure is
$$
 M(Q)=|q_d|\prod_{i=1}^d\max(1,|\alpha_i|).
$$

## 1. Statement

Fix $c>0$ and any positive sequence $\epsilon_K=\exp(-cK+o(K))$. Consider **all** pairs
$$
 \deg P\le K,\quad P\in\mathbb R[x],\quad \|P\|_\infty\le1/2,\quad
 b\in\mathbb Z^I,\qquad
 \max_{n\in I}|(P(E)a)_n-b_n|\le\epsilon_K.
 \tag{1}
$$
We call $P$ a parity phase if $P(0)=1/2$. Other coefficients can always be reduced modulo integers by changing $b$ accordingly.

**Theorem.** For each sufficiently large $K$ there is a single primitive $Q\in\mathbb Z[x]$, common to every pair in (1), of degree $d$, with
$$
 M(Q)\le K^{1+o(1)},\qquad
 d\le (1/c+o(1))\log K,\qquad
 \|Q\|_1\le K^{O_c(1)}.
 \tag{2}
$$
For each pair there is $U\in\mathbb Z[x]$, $\deg U\le K+d$, with
$$
 \|QP-U\|_\infty\le\exp(-cK+o(K)),\qquad
 (Q(E)b)_n=(U(E)a)_n\quad(B\le n\le N-d).
 \tag{3}
$$
The error estimates are uniform over these pairs. If (1) contains a parity phase, $Q(0)$ is nonzero and even, and $d\ge1$.

For each individual pair, reducing $U/Q$ over $\mathbb Q[x]$ gives a primitive denominator $Q_0$ dividing $Q$, unique up to sign. Writing $d_0=\deg Q_0$, the reduced pair satisfies (3) with $Q_0,d_0$ and its own integral numerator. Also
$$
 \log M(Q_0)\ge(c-o(1))d_0 .
 \tag{4}
$$
For a parity phase its reduced denominator itself has nonzero even constant term.

**Dimension bound.** Modulo the real span of the $K+1$ full rows $(a_{n+j})_{n\in I}$, the integer vectors $b$ in (1) span a space of dimension at most $d$. Also, every nonconstant primitive integer divisor $R$ of the common denominator satisfies $\log M(R)\ge(c-o(1))\deg R$. In particular $Q$ has no cyclotomic factor.

## 2. Why a parity phase matters

Let $C_K^*$ be the minimum of $\sum_{n\in I}|y_n|(n+K+2)$ for integer $y$ with
$$
 \sum_{n\in I} y_n a_n\ \text{odd},\qquad
 \sum_{n\in I} y_n a_{n+j}=0\quad(1\le j\le K).
 \tag{5}
$$
The [interpolation theorem](interpolation.md) gives existence on this support for large $K$. Let $\delta_K$ be the minimum error in (1) over parity phases, without the bound $\epsilon_K$. Then
$$
 \frac12\le C_K^*\delta_K\le K^{O(1)}.
 \tag{6}
$$
In particular, along any sequence with $C_K^*\ge\exp(cK-o(K))$, a parity phase exists with error $\exp(-cK+o(K))$ or smaller, and the theorem applies with an appropriate $\epsilon_K$. Conversely the presence of such a phase forces $C_K^*\ge\exp(cK-o(K))$.

The lower inequality follows by pairing a phase with (5). Here is the upper inequality in detail. The Gaussian proof adapts the [phase transference argument for scalar kernels](https://erdosproblems.ai/wiki/research/leads/totient_binary_series/integer_interpolation/phase_transference).

Let $A$ have the $K$ future rows in (5), $V=\ker_{\mathbb R} A$, $L=V\cap\mathbb Z^I$, $r=\dim V$, $z=(a_n/2)_{n\in I}$. The dual lattice $L^*$ in $V$ is the orthogonal projection of $\mathbb Z^I$. Indeed any integer functional on $L$ extends integrally to $\mathbb Z^I$, by splitting the map onto the free group $A\mathbb Z^I$. Thus
$\delta_K\le\operatorname{dist}(\operatorname{proj}_V z,L^*)$ by optimizing over the real row space of $A$ and reducing coefficients modulo integers.

Let $m$ be the minimum Euclidean length of a vector of $L$ with $\langle z,y\rangle\notin\mathbb Z$. Set $t=m/(2\sqrt r)$. Write
$$
 \theta(t,w)=\sum_{y\in L}e^{-\pi\|y\|^2/t^2}e^{2\pi i\langle w,y\rangle}
  =\frac{t^r}{\det L}\sum_{\lambda\in L^*}
    e^{-\pi t^2\|\lambda-\operatorname{proj}_V w\|^2}.
$$
The identity follows by periodizing the modulated Gaussian on $V/L$ and evaluating its Fourier series at zero. The Gaussian Fourier transform gives the displayed coefficients, and both sums converge absolutely.

The mass at vectors of length at least $m$ is at most
$e^{-\pi m^2/(2t^2)}\theta(\sqrt2t,0)\le e^{-2\pi r}2^{r/2}\theta(t,0)$.
All signs for $w=z$ are $+1$ or $-1$, so $\theta(t,z)\ge\theta(t,0)/2$. If $\Delta=\operatorname{dist}(\operatorname{proj}_V z,L^*)$, the dual expression gives
$$
 \theta(t,z)\le e^{-\pi t^2\Delta^2/2}2^{r/2}\theta(t/\sqrt2,z)
 \le e^{-\pi t^2\Delta^2/2}2^{r/2}\theta(t,0).
$$
Consequently $\delta_K\le\Delta\ll r/m$. Since $C_K^*\le(N+K+2)\sqrt{|I|}\,m$, this proves (6).

## 3. Recovering real coefficients on a long interval

We use progression means as in [the quantitative interpolation analysis, Proposition 2](https://erdosproblems.ai/wiki/research/leads/totient_binary_series/integer_interpolation/geometry). For any real polynomial $W$ of degree $l\le 2K$ we have
$$
 \|W\|_\infty\ll \frac K N
 \max_{N/2\le n\le3N/4}|(W(E)a)_n|.
 \tag{7}
$$
To prove it, take a prime $3K<p<6K$ for large $K$, which exists by the [prime number theorem](https://dlmf.nist.gov/27.12). Let $J_0$ be the interval of integers in the maximum and $L_0$ its length. Uniformly for $0\le j\le l$ and residues $s\bmod p$,
$$
 \frac p{L_0}\sum_{\substack{n\in J_0\\n\equiv s\bmod p}}
 \frac{2a_{n+j}}{n}
 =
 \beta_p\left(1-\frac{\mathbf{1}_{p\mid s+j}}p\right)
 +O\left(\frac{p\log N+K}{N}\right),\qquad
 \beta_p=\sum_{\substack{h\ge1\\p\nmid h}}\frac{\mu(h)}{h^2}.
$$
Indeed replacing $n$ by $n+j$ in the denominator costs $O(K/N)$ after averaging. Expand $\varphi(n+j)/(n+j)=\sum_{h\mid n+j}\mu(h)/h$. For $p\nmid h$ the count is $L_0/(ph)+O(1)$. For $p\mid h$ it is zero unless $p\mid s+j$, then $L_0/h+O(1)$. The weighted rounding errors up to $h\le N$ cost $O(p\log N/N)$, and extending the main sums to infinity costs $O(p/N)$. The multiples of $p$ give the correction $-\beta_p/p$ by writing $h=pu$. Also $\beta_p\ge1-\sum_{h\ge2}h^{-2}>0$ uniformly.

Take $j$ with $|W_j|=\|W\|_\infty$. Compare the weighted sums with weights $W_i$ for residues $-j$ and $1$, the latter avoiding all $-i$ for $0\le i\le l$. The main difference has magnitude $\beta_p\|W\|_\infty/p$. The combined error is $O(K^2\log N/N)\|W\|_\infty=o(\|W\|_\infty/p)$. The two means of $2(W(E)a)_n/n$ are each bounded by $O(1/N)$ times the maximum in (7), as required.

## 4. A first exact relation and its reduction

Fix a pair in (1). Let $h=\lceil(\log K)^2\rceil$. There are nonzero $q\in\mathbb Z[x]$ of degree at most $h$ and $V_0\in\mathbb Z[x]$ of degree at most $K+h$ with
$$
 \|q\|_\infty\le\exp(O(K/\log K)),\qquad
 \|qP-V_0\|_\infty\le K^{-9}.
$$
Indeed take polynomials of degree at most $h$ with coefficients in $\{0,\ldots,\lceil K^{9(K+h+1)/(h+1)}\rceil\}$. The coefficientwise fractional parts after multiplying by $P$ occupy at most $K^{9(K+h+1)}$ boxes of side $K^{-9}$. Subtract two polynomials from the same box.

For $B\le n\le N-h$ the integer $(q(E)b-V_0(E)a)_n$ has magnitude at most
$$
 \|q\|_1\epsilon_K+(K+h+1)K^{-9}(N+K+h)<1 .
$$
It vanishes. Consequently $\|(qP-V_0)(E)a\|_\infty\le\|q\|_1\epsilon_K$ on this interval. By (7),
$\|qP-V_0\|_\infty\le\exp(-cK+o(K))$.

Write $q=vQ_0,\ V_0=vU_0$ over the integers, with $Q_0,U_0$ coprime over $\mathbb Q[x]$ and having no common integer content. Such a choice follows from Gauss's lemma, also when $V_0=0$, in which case use $Q_0=1$. Both $Q_0$ and $v$ have degree at most $h$.

For a polynomial $F$ of degree at most $s$, coefficient comparison from either end gives
$$
 \|(x-\alpha)F\|_\infty
 \ge \frac{\max(1,|\alpha|)}{s+1}\|F\|_\infty .
$$
For $|\alpha|\le1$ solve for each coefficient of $F$ from the high end, and for $|\alpha|>1$ solve from the low end. Dividing out $v$ costs at most $(K+h+1)^h$, since $M(v)\ge1$. Thus
$$
 \|Q_0P-U_0\|_\infty\le\exp(-cK+o(K)).
 \tag{8}
$$
The same inequality applied to $q=vQ_0$ gives $\|Q_0\|_1\le\exp(o(K))$. By integrality $\deg U_0\le K+d_0$, where $d_0=\deg Q_0$. Once more, the integer $(Q_0(E)b-U_0(E)a)_n$ has magnitude below one for $B\le n\le N-d_0$, using (8) and (1). It is zero.

If a prime divided every coefficient of $Q_0$, the relation modulo this prime and [full rank for the $K+d_0+1$ shifts](interpolation.md) would make every coefficient of $U_0$ divisible by it too. The interval through $N-d_0$ contains the required $K^{1+o(1)}$ prefix. Thus $Q_0$ is primitive. For a parity phase (8) gives $U_0(0)=Q_0(0)/2$ exactly. Its denominator's constant coefficient must be even and cannot vanish, since otherwise $x$ would divide both polynomials.

For the same pair $(P,b)$, any two relations of this type, of denominator degrees at most $2h$ and numerator degrees at most $K+2h$, give the same rational function. Cross-multiplying gives an exact zero combination of at most $K+4h+1$ shifted $a$-rows through $N-4h$. Their full rank makes the polynomial cross-product zero. This also proves the claimed uniqueness after reduction.

## 5. Counting multiples of the reduced denominator

We now improve $\|Q_0\|_1\le\exp(o(K))$ to the bounds (2). For this step a shorter interval gives a sharper determinant. Put
$$
 K\le J\le\lceil K\log K\rceil,\qquad n=K+J+1,\qquad
 X=32(n+h)+h,
$$
where $X-h$ suffices for $n+h$ shifts by [linear interpolation](interpolation.md#5-linear-support-and-uniform-cost). Then $X=O(n)$ and $X+J<N$ for large $K$. Form the $n$-row matrix $A'=(a_{i+t})_{0\le t<n,\ B\le i\le X}$. The extended block of $n+h$ rows has full rank through $X-h$, so $A'$ has full rank too. The body
$$
 \mathcal F=\{w\in\mathbb R^n:\|(A')^{\mathsf T} w\|_\infty<1/4\}
$$
maps injectively into $\mathbb R^n/\mathbb Z^n$. Indeed an integral difference maps to an integral vector with norm below $1/2$, so is zero by full rank.

Its volume obeys
$$
 \operatorname{vol}(\mathcal F)\ge (C n)^{-n}.
 \tag{9}
$$
By [the row volume estimate](determinants.md), the embedding $(A')^{\mathsf T}$ has volume factor at most $(C_1 n)^n$. Write $m=X-B+1=O(n)$. The central section of the open cube of radius $1/4$ by the image subspace has volume at least $\exp(-O(n))$. Indeed the orthogonal projection onto the complementary subspace is a sum of $m$ segments of lengths at most $1/2$. Its volume is at most $2^m$ by the determinant formula in [the parity argument](parity.md) and Hadamard. By integration some parallel section has volume at least $2^{-2m-1}$. Subtract one point of that section and divide by two. This fits the result into the central section, losing only $2^n$ in volume. This proves (9).

Choose $H=\lfloor(4(J+1)\epsilon_K)^{-1}\rfloor$, so $\log H=cK+o(K)$. Average over all translates of $\mathcal F$ on the torus. Some translate contains at least
$$
 (H+1)^{J+1}\operatorname{vol}(\mathcal F)
$$
of the points $qP\bmod\mathbb Z^n$ counted with multiplicity, where $\deg q\le J$ and $q_i\in\{0,\ldots,H\}$. Subtract one fixed polynomial from this set. We get that many distinct polynomials $q$ of coefficient norm at most $H$, including zero, with an integral polynomial $V$ of degree at most $K+J$ such that $qP-V\in\mathcal F-\mathcal F$. Hence
$$
 q(E)b=V(E)a\quad(B\le i\le X)
$$
because the integral discrepancy has magnitude less than $1/2+(J+1)H\epsilon_K<1$. Cross-multiply with $Q_0(E)b=U_0(E)a$. The cross-product uses at most $n+h$ shifted rows through $X-h$, and all required $b$-indices are available. Full rank gives $qU_0=VQ_0$. Since $Q_0$ is primitive and coprime to $U_0$ over $\mathbb Q[x]$, every $q$ is an integral multiple of $Q_0$ by Gauss's lemma.

Let $L=J+1-d_0$. The matrix of multiplication by $Q_0$ on polynomials of degree $<L$ has a minor of size $L$ and absolute value at least
$$
 M(Q_0)^L\binom{J+1}{L}^{-1/2}.
 \tag{10}
$$
Indeed its columns are $Q_0,xQ_0,\ldots,x^{L-1}Q_0$. Each residual in Gram–Schmidt is $Q_0$ times a monic polynomial, so its coefficient Euclidean norm is at least $M(Q_0)$. For the norm inequality $\|F\|_2\ge M(F)$, replace each factor $x-\alpha$ with $|\alpha|>1$ by $1-\bar\alpha x$. These replacements preserve $|F|$ on the unit circle, hence preserve the coefficient norm by Parseval. The new leading coefficient has magnitude $M(F)$. Now apply Cauchy–Binet to the Gram determinant.

Project multiplication onto the coordinates of the minor (10). Each integral multiplier of a counted $q$ is the corner of a disjoint half-open unit cube in $\mathbb R^L$. Their images under this invertible map are disjoint and lie in the cube of radius $H+\|Q_0\|_1$. Therefore
$$
 (H+1)^{J+1}\operatorname{vol}(\mathcal F)
 \le \binom{J+1}{L}^{1/2}
 \left(\frac{2(H+\|Q_0\|_1)}{M(Q_0)}\right)^L.
$$
Using (9), $\|Q_0\|_1=\exp(o(K))$, and $L\le n$ gives
$$
 d_0\log H+L\log M(Q_0)\le n\log n+O(n).
$$
For $J=\lceil K\log K\rceil$ we have $n/L=1+O(1/\log K)$, since $d_0\le h$. Thus $M(Q_0)\ll K\log K$.

If $d_0>0$, the nonzero integer resultant gives
$$
 1\le|\operatorname{Res}(Q_0,U_0)|
 \le M(Q_0)^{K+d_0}
 \left((K+d_0+1)\|Q_0P-U_0\|_\infty\right)^{d_0}.
$$
Indeed evaluate $U_0$ via $U_0-Q_0P$ at every root of $Q_0$, allowing a factor $\max(1,|\alpha|)^{K+d_0}$ at each. Inequality (8) and $d_0\le h=o(K)$ imply (4), hence $d_0\le(1/c+o(1))\log K$. The case $d_0=0$ is immediate. Finally $\|Q_0\|_1\le2^{d_0}M(Q_0)$ by factoring over $\mathbb C$.

## 6. One denominator for all phases

We detail the uniformity argument because an arbitrary product of the individual denominators could be much too large. Begin with the zero phase, whose reduced denominator is 1. Maintain an auxiliary phase obtained by combining a few of the original ones. Suppose the current and a new phase have reduced fractions $U_1/Q_1,U_2/Q_2$. Take the primitive least common multiple $D$ of $Q_1,Q_2$, with leading sign fixed. There is an integer $1\le t\le1+\deg D$ for which
$$
 W=(D/Q_1)U_1+t(D/Q_2)U_2
$$
is coprime to $D$ over $\mathbb Q[x]$. At each irreducible factor of $D$, at least one of the two summands before scaling is nonzero modulo that factor, by maximal multiplicity in a denominator and coprimality. At most one scalar is forbidden per factor.

Form $P'=P_1+tP_2-F$ with $F\in\mathbb Z[x]$ chosen to reduce coefficients into $[-1/2,1/2]$, and $b'=b_1+t b_2-F(E)a$. The pair has error at most the previous error plus $t\epsilon_K$ if the second phase was original. Its exact relation with denominator $D$ and numerator $W-DF$ follows by applying the two polynomial quotients to (3) on the interval through $N-\deg D$. The numerator is coprime to $D$. By uniqueness, the combined pair's reduced denominator is $D$ up to sign.

For precision, allow auxiliary errors up to $K^3\epsilon_K$. All individual bounds just proved apply uniformly with that enlarged tolerance since its exponential rate is unchanged. Thus each step uses $\deg D=O_c(\log K)$ and $t=O_c(\log K)$. Add an original pair only if its denominator fails to divide the current one. Each such step increases the degree by at least one. Even $\lceil(2/c+2)\log K\rceil$ attempted steps would keep the error within $K^3\epsilon_K$, but their degree would violate (2) for the auxiliary phase. The process must therefore stop with $Q$ divisible by every original denominator, and $Q$ satisfies (2) as the reduced denominator of the final auxiliary phase.

For each original pair, the quotient $Q/Q_0$ is integral and has coefficient sum at most $2^d M(Q)$, by multiplicativity of Mahler measure and $M(Q_0)\ge1$. Multiplying its relation and error estimate by the quotient proves (3) uniformly. No reduced denominator has zero constant coefficient, since (8) would force the numerator to have zero constant coefficient too. The constant coefficient of the least common multiple is therefore nonzero, and it is even if any parity phase occurs.

## 7. Dimension of the integer approximating rows

The common $Q$ is itself the reduced denominator of an auxiliary phase of error $\le K^3\epsilon_K$. For any nonconstant primitive divisor $R$ of $Q$, apply the resultant bound of Section 5 to $R$ and that phase's reduced numerator. The numerator is coprime to $R$, and at each root of $R$ it is bounded as before using the approximation with denominator $Q$. Thus
$$
 \log M(R)\ge (c-o(1))\deg R
 \tag{11}
$$
uniformly over the divisors. This rules out cyclotomic factors.

**Growth lemma.** A nonzero integer vector $w$ of length $\ell=|I|$ satisfying $Q(E)w=0$ at every available index has
$$
 \log\|w\|_\infty\ge(c-o(1))\ell .
 \tag{12}
$$
If $d=0$ there is no such vector. Otherwise, since both end coefficients of $Q$ are nonzero, extend $w$ by the recurrence in both directions over $\mathbb Q$. Let $R$ be a primitive integer polynomial of least degree annihilating the extension. Polynomial division shows $R\mid Q$ over $\mathbb Q$, and hence over $\mathbb Z$ by Gauss's lemma. Write $r=\deg R$, so $1\le r\le d$.

Put $m=\ell-r+1$. Form the $m\times r$ matrix $W$ of the first $r$ consecutive translates of $w$, each truncated to $m$ entries. Its columns are independent. A rational dependence would give a combination of these translates zero on $m\ge r$ consecutive positions. That combination satisfies the recurrence $R$, so is zero everywhere by propagation in both directions, contrary to minimality.

Let $T$ be the $m\times(m-r)$ matrix whose columns are the coefficient vectors of $R,xR,\ldots,x^{m-r-1}R$. Then $W^{\mathsf T} T=0$. These columns of $T$ generate a saturated sublattice of $\mathbb Z^m$, since every integral polynomial in their rational span is an integer multiple of the primitive $R$. Hence $T$ extends to a unimodular basis $[T\ Y]$ by lifting a basis of the torsion-free quotient. Write $\operatorname{vol}(A)=\sqrt{\det(A^{\mathsf T} A)}$ for column volume. The projection of $Y$ onto the span of $W$ has volume $1/\operatorname{vol}(T)$. Since $W^{\mathsf T} Y$ has nonzero integer determinant, we obtain
$$
 (\sqrt m\|w\|_\infty)^r\ge\operatorname{vol}(W)
 \ge\operatorname{vol}(T)\ge M(R)^{m-r}.
$$
The last step is the Gram–Schmidt argument of (10). Inequality (11) and $r=O_c(\log K)$ prove (12).

To deduce the dimension bound, take any $d+1$ pairs in (1) and write $U_i$ for the numerators in (3). Their degrees are at most $K+d$, and their coefficient norms are at most $K^{O_c(1)}$ by (2) and (3). Reduce the $U_i$ modulo $Q$ over $\mathbb Q$. The remainders lie in dimension $d$. There exist integers $s_i$, not all zero, with
$$
 \sum_i s_i U_i=QV,\qquad
 V\in\mathbb Z[x],\quad\deg V\le K,\qquad
 \max_i|s_i|+\|V\|_\infty\le \exp(O_c(K\log K)).
$$
Use the matrix of coefficient columns of $U_1,\ldots,U_{d+1}$ and $Q,xQ,\ldots,x^K Q$. It has $K+d+2$ columns in $K+d+1$ dimensions. The last $K+1$ columns are independent. Extend them to a maximal independent subset and express one further column in this span, clearing denominators by a nonzero maximal minor. All coefficients are bounded by determinants of order $O(K)$ with entries $K^{O_c(1)}$, giving the estimate by Hadamard. Some $s_i$ is nonzero since the $Q$ columns are independent.

Now $w=\sum_i s_i b_i-V(E)a$ is integral on $I$ and satisfies $Q(E)w=0$ through $N-d$ by (3). Its norm is at most $\exp(O_c(K\log K))$, since both $a$ on the required indices and all the $b_i$ are polynomially bounded. This contradicts (12) unless $w=0$, yielding the required dependence modulo the full rows.

## 8. The surviving binary case

For $S=\sum_{n\ge1}\varphi(n)2^{-n}$ suppose that $S$ is rational and $q$ is the odd part of its reduced denominator. The [carry argument](interpolation.md) gives, for all sufficiently large $n$,
$$
 qT_n\equiv -q\varphi(n)\pmod4,\qquad
 T_n=\sum_{j\ge1}\varphi(n+j)2^{-j}.
$$
Thus $b_n=q(T_n+\varphi(n))/4$ is integral. The polynomial
$P=(q/2)\sum_{j=0}^K(x/2)^j$ gives a phase with error $O(qN2^{-K})$ on $I$. Subtract an integral polynomial $F$ from $P$ and $F(E)a$ from $b$ to normalize the coefficients and leave the constant coefficient $1/2$. The exact recurrence after normalization has denominator $2-x$ and numerator $q-(2-x)F$, since $(2-E)b=q a$ before normalization. These polynomials are coprime. The denominator realizes equality in the limiting lower bound (4) at $c=\log 2$.

The theorem therefore does not prove the desired $C_K^*=o(2^K)$ along a subsequence. It shows that exponentially large odd-vector costs force a common, low-degree polynomial relation among all phases at that precision, and identifies an obstruction the bound still permits.

## 9. Shorter intervals and quantitative bounds

All assertions of Section 1 and the transference estimate (6) hold uniformly on $I=[K+3,N]$ whenever
$$
 C K\log^2(2K)\le N\le K^5
$$
with a sufficiently large absolute constant $C$. Put $\lambda_K=K^{-1}\log(1/\epsilon_K)=c+o(1)$. The common denominator can be chosen with
$$
 M(Q)\ll K\log K,\qquad \lambda_K\deg Q\le \log K+O_c(1).
$$
For every nonconstant primitive divisor $R$ of this $Q$,
$$
 \frac{\log M(R)}{\deg R}\ge
 \lambda_K-O_c\left(\frac1{\sqrt{K\log(2K)}}\right).
$$

**Proof.** The interpolations in Sections 2 and 4 now use [linear support](interpolation.md#5-linear-support-and-uniform-cost). The Gaussian estimates are unchanged. In Section 4 use [coefficient recovery](recovery.md) on $[B,N-h-1]$ with degree parameter $2K$, increasing $C$ as needed. The factor $\exp(O(\sqrt{K/\log K}))$ is absorbed by the initial $\exp(O(K/\log K))$ loss. The bound $(K+h+1)K^{-9}(N+K+h)=o(1)$ still holds. Consequently the initial error in (8) is at most $\epsilon_K\exp(O(K/\log K))$, uniformly even for the auxiliary tolerance $K^3\epsilon_K$. The power $(K+h+1)^h$ used in the division step fits inside this loss.

Section 5 needs $X+J=O(K\log K)<N$ and works unchanged. It gives $M(Q_0)\ll K\log K$ and $d_0=O_c(\log K)$ by the resultant bound. Hence $\|Q_0\|_1\le K^{O_c(1)}$. Now apply [coefficient recovery](recovery.md) directly to $Q_0P-U_0$, using the **reduced** exact relation from Section 4. On $[B,N-d_0-1]$ its action on $a$ is just $Q_0(E)(P(E)a-b)$, so
$$
 \|Q_0P-U_0\|_\infty\le
 \epsilon_K\exp(O_c(\sqrt{K/\log K})).
$$
For each $R\mid Q_0$ of positive degree the resultant estimate of Section 7 therefore gives the asserted rate bound, also with auxiliary tolerance. In particular $\log M(Q_0)\ge \lambda_K d_0-o(1)$.

Use the counting estimate in Section 5 a second time with $J=K$. We have $\log H=\lambda_K K-O(\log K)$ even for the enlarged tolerance. Thus
$$
 K\lambda_K d_0+(K+1-d_0)\log M(Q_0)\le 2K\log K+O_c(K).
$$
Inserting the last lower bound on $\log M(Q_0)$ proves $\lambda_K d_0\le\log K+O_c(1)$. Section 6 gives a single denominator with these same estimates since it is the reduced denominator of an auxiliary pair. Finally $|I|\gg K\log^2(2K)$ dominates the logarithmic height $O_c(K\log K)$ in the last part of Section 7. Thus its growth lemma still gives the dimension bound.
