# A determinant bound and a consequence across bases

Here is the cofactor estimate used in [integer interpolation](interpolation.md). The second part applies it to the untruncated series at many integer bases. It leaves any one fixed base, including 2, undecided. All logarithms here are natural.

## 1. Singular values and row volume

Take the matrix $A=(\varphi(n+j))_{j,n}$ with $k$ distinct shifts $j$, and any number of distinct columns $n$, all satisfying $1\le n+j\le H$. For its descending singular values (padding with zeros if necessary) we have the uniform bound
$$
 s_i(A)\ll \frac{\sqrt k H^{3/2}}{i}\qquad (1\le i\le k).
$$
Consequently its row volume satisfies
$$
 \boxed{\displaystyle \sqrt{\det(AA^{\mathsf T})}
 \le (C H^{3/2}/\sqrt{k})^k}
 \tag{1}
$$
for an absolute constant $C$. The same bounds hold for normalized totients. Adjoining arbitrary extra rows $w_i$ costs at most an additional factor $\prod_i\|w_i\|_2$ by orthogonal projection. This gives a determinant bound when the resulting matrix is square, in particular $k^{(1+o(1))k}$ times the extra factors for $H=k^{1+o(1)}$.

For the proof use [the finite mean-square estimate](short-distance.md#1-finite-mean-square-approximation) for $f(m)=\varphi(m)/m$. The approximation $f_D$ there is a sum of at most $\sum_{q\le D}\varphi(q)$ exponentials, and
$$
 \sum_{m\le H}|f(m)-f_D(m)|^2\ll H/D^2
 \qquad (1\le D\le\sqrt H).
$$
The matrix $A_D=((n+j) f_D(n+j))_{j,n}$ has rank at most $2\sum_{q\le D}\varphi(q)\le D(D+1)$, since each exponential gives two rank-one terms. Every row of the difference samples distinct arguments, so
$$
 \|A-A_D\|_{\mathrm F}^2\ll k H^3/D^2 .
$$
For $i\ge16$ choose $D=\lfloor\sqrt{i}/2\rfloor$, giving rank at most $i/2$. In the space spanned by the top $i$ left singular vectors of $A$, at least $i/2$ orthonormal directions annihilate $A_D$. Each contributes at least $s_i(A)^2$ to the squared Frobenius norm of the difference. This proves the claimed estimate. For smaller $i$ use $\|A\|_{\mathrm F}^2\le kH^3$. Multiplying and using $k!\ge(k/e)^k$ gives (1).

In particular on the [exact $3K$ columns](binary-rank.md), every $K$-row minor from shifts $0,\ldots,K$ has absolute value at most $(C' K)^K$. The same bound holds for the weighted cost of an odd cofactor witness there after increasing $C'$ to absorb $O(K^2)$.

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

## 3. A product bound with an absolute constant

In fact if $P=\prod_{b\in\mathcal B} b$ is sufficiently large, then
$$
 \boxed{\displaystyle \sum_{b\in\mathcal B}\log D_b\ge c P}
$$
for an absolute constant $c>0$. This applies to every finite set of distinct integer bases at least two for which all the values are rational.

Repeat Section 2 with $k\ge r$ and $R=32(k+r)$, using [linear support](interpolation.md#5-linear-support-and-uniform-cost). All arguments in the $k$ totient rows are $O(k)$, so by (1) their row volume is at most $(C k)^k$. The last $r$ rows, after the indicated subtractions, have norms at most $C k^{3/2}D_b b^{-k}$ for an absolute $C$ increased if necessary. Hence
$$
 \sum_b \log D_b\ge k\log\frac{P}{Ck}-r\log(C k^{3/2}).
$$
Use $k=\lfloor P/(2C)\rfloor$. Since $r\le\log_2 P$, the second term costs only $O(\log^2 P)$ and the first term is at least $k\log 2$. This proves the claim. In particular, for every sufficiently large single integer base $b$ a rational value must have denominator at least $\exp(cb)$. This asymptotic argument leaves base two open.
