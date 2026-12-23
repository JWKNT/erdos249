# A determinant bound and a consequence across bases

Here is the cofactor estimate used in [integer interpolation](interpolation.md). The second part applies it to the untruncated series at many integer bases. It leaves any one fixed base, including 2, undecided. All logarithms here are natural.

## 1. Smaller minors by removing small divisors

Take $k$ rows $(\varphi(n+j))_n$ with distinct shifts $j$ and distinct column indices $n$, with $1\le n+j\le H=k^{1+o(1)}$. Allow $r=o(k)$ additional rows and take $k+r$ columns in all. Then
$$
 |\det|\le k^{(1+o(1))k}\prod_{i=1}^r\|w_i\|_2,
 \tag{1}
$$
where $w_i$ are the additional rows. This bound also holds for normalized totients when all indices are at least three.

Use $Y=\lfloor\sqrt k/\log k\rfloor$ for large $k$. Split
$$
 \varphi(m)=m\sum_{d\mid m,\ d\le Y}\mu(d)/d
            +m\sum_{d\mid m,\ d>Y}\mu(d)/d.
$$
The first parts of all shifted rows together have rank at most $2\sum_{d\le Y}d=o(k)$. For each $d$ they are spanned by the residue class indicators in $n\bmod d$ and their multiples by $n$. Their individual norms are at most $\sqrt{k+r}H(1+\log Y)$.

For the second parts the square of each norm is bounded by
$$
 H^2\sum_{m\le H}\left(\sum_{d\mid m,\ d>Y}1/d\right)^2
 \le H^3\sum_{d,e>Y}\frac{\gcd(d,e)}{d^2e^2}
 \ll H^3\frac{1+\log Y}{Y^2}.
$$
Indeed, group by $h=\gcd(d,e)$ and drop the coprimality restriction. The resulting sum is bounded by
$\sum_{h\ge1} h^{-3}(\sum_{a>Y/h} a^{-2})^2$. Splitting at $h=Y$ gives the estimate. The second parts thus have norm $k^{1+o(1)}$. Expand the determinant by multilinearity. Each nonzero term has only $o(k)$ first parts. Hadamard's inequality and at most $2^k$ terms give (1).

## 2. Denominators for the full series in several bases

Let $S_b=\sum_{n\ge1}\varphi(n)b^{-n}$. Let $\mathcal B$ be a set of $r=o(k)$ distinct integer bases $b\ge2$, possibly varying with $k$. Suppose each $S_b$ is rational with positive denominator $D_b$. Then
$$
 \sum_{b\in\mathcal B}\log D_b\ \ge k\sum_{b\in\mathcal B}\log b-(1+o(1))k\log k.
 \tag{2}
$$

Take integer columns indexed by $3\le n\le R+r$, with $R$ as in the interpolation theorem for $B=4$ and length $k+r$. Use the $k$ rows $\varphi(n+j)$ for $1\le j\le k$ and the $r$ integer rows
$$
 D_b T_b(n)=D_b\left(b^n S_b-\sum_{m\le n}\varphi(m)b^{n-m}\right).
$$
They are independent over the rationals. In fact, for the forward shift $E$, we have $(E-b)T_b(n)=-\varphi(n+1)$. Apply $Q(E)=\prod_{b\in\mathcal B}(E-b)$ to a dependence with coefficients $c_j$ on the first rows and $z_b$ on the last. On $3\le n\le R$ the resulting relation on $\varphi(n+1)$ has polynomial
$$
 Q(x)\sum_{j=1}^k c_j x^{j-1}
 -\sum_b z_bD_b Q(x)/(x-b).
$$
Its degree is at most $k+r-1$. The [interpolation theorem](interpolation.md) makes this polynomial identically zero, since the starting indices $n+1$ include $[4,R]$. Evaluation at each $b$ gives $z_b=0$, then all $c_j=0$.

Choose a square minor with nonzero integer determinant. Subtracting linear combinations of the first rows turns each last row into $D_b b^{-k}T_b(n+k)$. Its norm is at most $D_b b^{-k}\sqrt{k+r}(R+r+k+2)$, by comparison with base two. The determinant has absolute value at least one. Applying (1) and absorbing $k^{O(r)}$ gives (2).

For example, for each fixed $0<\eta<1$, among $2\le b\le X$ at most $(\eta+o(1))X$ can have rational $S_b$ with
$$
 D_b\le\exp(\exp(\eta X\log X)).
$$
Indeed for any $\eta<\alpha<\beta<1$, if there were at least $\beta X$ such bases, their log sum would be at least $(\beta+o(1))X\log X$ by comparison with the smallest bases. In (2) take $k=\lceil\exp(\alpha X\log X)\rceil$. Its right side exceeds the assumed upper bound $X\exp(\eta X\log X)$ for all sufficiently large $X$. Let $\beta$ decrease to $\eta$. This result permits arbitrary denominators beyond the stated threshold.
