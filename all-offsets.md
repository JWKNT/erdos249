# Simultaneous offsets in dilated carries

Let $T_h=\sum_{j\ge1}2^{-j}\varphi(h+j)$. Under rationality of the binary totient sum, all sufficiently late $T_h$ have a common denominator. We ask whether an integer combination of **all** the dilated carries $T_{mn+c}$ can then give an additional row very close to the span of the ordinary shifts and $T_n$. The following unconditional result extends [the one-offset estimate](dilations.md). It allows arbitrary integer coefficients, with no height restriction, and accounts for exact dependencies between different offsets.

## 1. The result

Fix $A\ge1$, take $K$ sufficiently large in terms of $A$, and let $\mathcal M$ be a nonempty set of integers in $[2,M]$ with $M\le K^A$. Put
$$
 R_m=\prod_{p^2\mid m}p .
$$
Let $g$ be the maximum over $m\in\mathcal M$ of the least positive length such that every interval of that many consecutive integers contains a number coprime to $R_m$. In particular $g=1$ for a set of squarefree dilations. For each $m$, inclusion-exclusion counts at least $L\,2^{-\omega(R_m)}-2^{\omega(R_m)}$ such numbers in an interval of length $L$. Thus
$$
 g\le 2\max_{m\in\mathcal M}4^{\omega(R_m)}=K^{o(1)} ,
$$
since $\omega(r)!\le r$ for the number $\omega(r)$ of distinct prime factors.

For a sufficiently large constant $C_A$ take any integer $N\ge K^{C_A}$. On all integers $N\le n<2N$ use the real row space
$$
 \mathcal W=\operatorname{span}_{\mathbb R}\{T_n,\varphi(n),\ldots,\varphi(n+K)\}.
$$
For arbitrary integers $z_{m,c}$ form
$$
 Y(n)=\sum_{m\in\mathcal M}\sum_{c=0}^K z_{m,c} T_{mn+c}.
$$
Then either $Y(n)=0$ for every positive integer $n$, or
$$
 \boxed{\displaystyle
 \operatorname{dist}_\infty(Y,\mathcal W)\ge N K^{-C_A}2^{-g}.}
 \tag{1}
$$
In the first case $\sum_{c=0}^K 2^c z_{m,c}=0$ for every $m$ separately. Section 2 gives all the conditions for that case.

Thus the interval may always be polynomial in $K$. The relative loss is polynomial for squarefree dilations and more generally whenever $g=O(\log K)$. The elementary bound on $g$ does not give a polynomial relative loss for arbitrary $\mathcal M$. In that generality, taking $N=\lceil\exp(\sqrt K)\rceil$ in (1) gives a growing lower bound of the form $N\exp(-K^{o(1)})$.

## 2. Exact coordinates for the combinations

For now take real coefficients. Define
$$
 Z_m=\sum_{c=0}^K 2^{c-K}z_{m,c},\qquad
 H_{m,v}=\sum_{0\le c<v,\ c\le K}2^{c-v} z_{m,c}
 \quad(v\ge0).
$$
Thus $H_{m,0}=0$ and $H_{m,v}=2^{K-v}Z_m$ for $v>K$. Expanding each tail through offset $2K$ gives
$$
 Y(n)=2^{-K}\sum_{m\in\mathcal M} Z_m T_{mn+2K}
       +\sum_{m\in\mathcal M}\sum_{v=1}^{2K} H_{m,v}\varphi(mn+v).
 \tag{2}
$$

For each term of the double sum reduce $v/m=u/b$ to lowest terms and put $m=bd$, $v=ud$. Write
$$
 \rho_b(d)=\prod_{\substack{p\mid d\\p\nmid b}}p,\qquad
 I_p=\mathbf1_{p\mid bn+u},\qquad
 D_r(I)=\prod_{p\mid r}\left(1+\frac{I_p}{p-1}\right).
$$
The totient formula gives the exact identity
$$
 \varphi(d(bn+u))=\varphi(bn+u)\,\varphi(d)D_{\rho_b(d)}(I)
 \tag{3}
$$
since a prime dividing $b$ cannot divide $bn+u$. In particular $D_1=1$. For every reduced $u/b$ and squarefree $r\le M$ coprime to $b$, define the grouped coefficient
$$
 X_{b,u,r}=
 \sum_{\substack{bd\in\mathcal M,\ 1\le ud\le 2K\\ \rho_b(d)=r}}
 \varphi(d)H_{bd,ud}.
 \tag{4}
$$
Empty sums are zero. Write $\mathcal H=\max_{b,u,r}|X_{b,u,r}|$. We will prove that $\mathcal H=0$ implies all $Z_m=0$ and hence $Y(n)=0$ identically, together with the real estimate
$$
 \operatorname{dist}_\infty(Y,\mathcal W)\ge N K^{-O_A(1)}\mathcal H .
 \tag{5}
$$
This proves the converse as well. The grouping is needed even for integral coefficients. For example $2T_h-T_{h+1}=\varphi(h+1)$, and (3) can make two of the resulting totient rows proportional.

## 3. Recovering the grouped coefficients by progression means

Here is a quantitative fact used below. Consider a finite sum
$$
 F(n)=\sum_{x=u/b}\varphi(bn+u)h_x(I),\qquad
 h_x(I)=\sum_r G_{x,r} D_r(I)
 \tag{6}
$$
over distinct reduced fractions $x$ with $1\le b\le M$, $0\le u\le 2K$, including $0/1$ if needed. Each $r$ runs over the squarefree integers $\le M$ coprime to $b$. The indicators in each summand concern its own $bn+u$. Assume $|G_{x,r}|\le H$. We claim
$$
 \max_{x,r}|G_{x,r}|\le
 K^{O_A(1)}\left(\frac{\|F\|_\infty}{N}+
 H\frac{\log(2N)}N\right).
 \tag{7}
$$
The powers of $K$ in this section only bound fixed products of $K,M$ and a prime of order $KM$.

Choose a prime $P$ between $10KM$ and $20KM$ by Bertrand's postulate. The roots $-u/b\bmod P$ are distinct by cross multiplication and there is a residue avoiding all of them. Fix a target $x=u/b$ and a squarefree $s\le M$ coprime to $b$. Require $bn+u\equiv0\bmod s$, fixing a residue of $n$ modulo $s$. Compare the two normalized averages
$$
 \frac{Ps}{N}
 \sum_{\substack{N\le n<2N\\ n\equiv a\bmod Ps}}\frac{F(n)}n ,
$$
where the residue modulo $P$ is first the root of $x$ and then the avoiding residue. Each average has size $O(\|F\|_\infty/N)$ since $Ps\le N$.

For clarity, the main term for any summand with $x'=u'/b'$ is
$$
 b'\,\mathbb E\left[
 h_{x'}(I)\prod_{\ell\nmid b'}(1-I_\ell/\ell)\right],
 \tag{8}
$$
where $\ell$ runs over primes. At $\ell\mid Ps$, $\ell\nmid b'$, take the indicator fixed by $a$. At all other primes not dividing $b'$ take independent Bernoulli indicators of mean $1/\ell$. The total error over (6) is $O(K^{O_A(1)}H\log(2N)/N)$.

Indeed replacing $\varphi(b'n+u')/n$ by $b'\varphi(b'n+u')/(b'n+u')$ costs at most $2K/N$ before the factor $h_{x'}$. Expand $D_r=\sum_{l\mid r}\mathbf1_{l\mid b'n+u'}/\varphi(l)$ and use $\varphi(t)/t=\sum_{d\mid t}\mu(d)/d$ through $d\le3MN$, keeping only squarefree $d$. The conditional probability of $[d,l]\mid b'n+u'$ in (8) is zero if the congruences are inconsistent, and otherwise $(Ps,[d,l])/[d,l]$, where $[d,l]$ is the least common multiple. This follows by the Chinese remainder theorem, including the requirement $([d,l],b')=1$. The normalized count differs by at most $Ps/N$. Summing with weights $1/d$ costs $O(Ps\log(3MN)/N)$ per divisor $l$ before the other factors. Extending the expected divisor sum past $3MN$ costs $O(Ps/(MN))$ using the probability bound $Ps/d$. This also proves absolute convergence of that expansion in expectation. The numbers of fractions, $r$ and divisors $l$ are polynomial in $K$, as are $P,s,b'$, giving the stated error.

All summands but $x$ have identical main terms in the two averages. At $x$ the factor at $P$ changes by $-1/P$. The factor $h_x$ uses only primes $\le M<P$. For the remaining primes the weight $1-I_\ell/\ell$ changes a free Bernoulli mean from $1/\ell$ to $\theta_\ell=1/(\ell+1)$ after division by its mean $1-1/\ell^2$. At primes dividing $s$ the indicators are fixed to one. Thus the difference in main terms is
$$
 -\frac bP\frac{\varphi(s)}s
 \prod_{\ell\nmid bPs}(1-\ell^{-2})\,
 \mathbb E_\theta[h_x\mid I_\ell=1\ \text{for }\ell\mid s].
$$
The absolute prefactor is at least $1/(Ps\zeta(2))$. Consequently every displayed conditional expectation is bounded by the right side of (7), with polynomial factors to spare.

To see that these moments recover the coefficients with polynomial loss, let $E_0$ be a common upper bound for their absolute values, including $s=1$. The products $J_r=\prod_{\ell\mid r}(I_\ell-\theta_\ell)$ are orthogonal under the independent law with means $\theta_\ell$. The indices $r$ form a set closed under divisors, so the $J_r$ span all the monomials in the expansion of $h_x$. We have
$$
 |\mathbb E_\theta[h_x J_r]|\le \tau(r)E_0,\qquad
 \mathbb E_\theta[J_r^2]=\prod_{\ell\mid r}\ell/(\ell+1)^2\ge r^{-3},
$$
by expanding the product in the first inequality. Here $\tau$ counts divisors. Hence the coefficients in this orthogonal basis and then in the monomial basis are at most $M^{O(1)}E_0$. The coefficient of $\prod_{\ell\mid s} I_\ell$ is $\varphi(s)^{-1}\sum_{s\mid r}G_{x,r}$. Finite Möbius inversion gives the same type of bound for $G_{x,r}$ and proves (7).

## 4. Endpoint recovery and real separation

For each $m\in\mathcal M$ choose $K<v\le K+g$ coprime to $R_m$. We have $K+g\le2K$ for large $K$. Write $d=(m,v)$, $b=m/d$ and $u=v/d$. Here $d$ is squarefree and coprime to $b$. In the group at $x=u/b,r=d$, any contributing multiplier $d'$ has $\rho_b(d')=d$, hence $d\mid d'$. The corresponding offset $ud'$ is either $v$ or at least $2v>2K$. Thus the only term is
$$
 X_{b,u,d}=\varphi(d)2^{K-v}Z_m,\qquad
 |Z_m|\le 2^g\mathcal H .
 \tag{9}
$$
In particular $\mathcal H=0$ implies $Y=0$ identically by (2)–(4).

Replace $T_n$ in $\mathcal W$ by $T_{n+K}$ using the tail identity. Subtract an arbitrary approximant
$$
 tT_{n+K}+\sum_{j=0}^K v_j\varphi(n+j)
$$
from $Y$. Denote the sup norm of the difference divided by $N$ by $\delta$, and set $D=\max(\mathcal H,|t|,\max_j|v_j|)$. Drop the tails $T_{mn+2K}$ in (2) and truncate $T_{n+K}$ in the approximant after $K$ terms. By (9) and $T_h\le h+2$ this changes the normalized difference by at most $K^{O_A(1)}2^{g-K}D$.

The resulting difference has form (6). The coordinates from $Y$ are exactly $X_{b,u,r}$. The approximant contributes $-v_j$ at $x=j,r=1$ for $0\le j\le K$ and $-2^{K-j}t$ at $x=j,r=1$ for $K<j\le2K$. These coordinates are disjoint from the contributions of $Y$, since at an integer $x$ we have $b=1$ and $\rho_1(m)>1$ for $m\in\mathcal M$. Hence the maximum coordinate size is between $D/2$ and $D$. By (7),
$$
 D\le K^{O_A(1)}
 \left(\delta+\left(\frac{\log(2N)}N+2^{g-K}\right)D\right).
$$
Since $g=K^{o(1)}$ and $N\ge K^{C_A}$, the error times $D$ is absorbed by taking $C_A$ sufficiently large. This proves (5). Using the grouped coefficients through offset $2K$ places the factor $2^g$ only on the exponentially small tail.

## 5. Integer coefficients cannot have arbitrarily small coordinates

Suppose all $z_{m,c}$ are integral. We prove that
$$
 \mathcal H<2^{-g}\quad\Longrightarrow\quad\mathcal H=0.
 \tag{10}
$$
Descend through $m\in\mathcal M$. Suppose that for every larger dilation $m'$ we already have $Z_{m'}=0$ and all $H_{m',v'}$ integral. For any $1\le v\le 2K$ coprime to $R_m$ use $d=(m,v)$, $b=m/d$, $u=v/d$ as in Section 4. The group at $x=u/b,r=d$ has the term $\varphi(d)H_{m,v}$ and all other terms are at larger dilations with multipliers $d'$ divisible by $d$. Since $\varphi(d)\mid\varphi(d')$ for $d\mid d'$, division by $\varphi(d)$ gives
$$
 \operatorname{dist}(H_{m,v},\mathbb Z)<2^{-g}.
$$
Starting from $H_{m,0}=0$, the tested offsets have successive gaps at most $g$. The recurrence
$$
 2H_{m,v+1}=H_{m,v}+z_{m,v}
$$
with $z_{m,v}=0$ for $v>K$ implies that after any such gap from an integral value the next tested value lies in $2^{-g}\mathbb Z$. It must therefore be integral. At the tested offset from (9) we have $|H_{m,v}|\le\mathcal H<1$, so $H_{m,v}=0$ and $Z_m=0$. The recurrence run backwards now gives integrality at every intermediate offset, finishing the descent.

All $X_{b,u,r}$ are now integers of magnitude less than one, proving (10). Combining (5) and (10) and enlarging $C_A$ proves (1).

This result concerns distance to a real row space on the full interval. It gives no lower bound after subtracting arbitrary integer rows or restricting to a sparse set of columns, and does not decide rationality of the binary totient sum.
