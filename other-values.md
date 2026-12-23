# What bisection and finitely many prime identities can force

Let $F_f(x)=\sum_{n\ge1}f(n)x^n$. For the totient, the identity
$\varphi(2n)=(1+\mathbf 1_{2\mid n})\varphi(n)$ gives

$$
 F_\varphi(x)+F_\varphi(-x)=3F_\varphi(x^2)+F_\varphi(-x^2).
$$

Indeed write $G_f(x)=\sum_{n\ge1}f(2n)x^n$. Under the same doubling rule,
$G_f(x)=F_f(x)+G_f(x^2)$ and $2G_f(x^2)=F_f(x)+F_f(-x)$, which give the identity. Rationality of $F_\varphi(1/2)$ would therefore give a rational linear combination of values at $-1/2$, $1/4$ and $-1/4$. Can the doubling rule force any one additional algebraic value?

The following comparison rules out such a deduction from any fixed finite collection of the prime identities. It leaves the question for the actual totient open. See also the [other comparison construction](comparison.md) concerning the difficulty of odd witnesses.

## 1. Statement

Let $\mathcal P$ be any finite set of primes containing $2$, and let $\epsilon>0$ and $B\ge3$. There exists a positive integer sequence $f$ satisfying all of the following.

* $f(n)=\varphi(n)$ for $n<B$ and at every prime power.
* $\varphi(n)\le f(n)\le\min(n,(1+\epsilon)\varphi(n))$ and $f(n)\equiv\varphi(n)\pmod4$ for every $n$.
* For every $p\in\mathcal P$ and every $n\ge1$,
  $$
  f(pn)=(p-1+\mathbf 1_{p\mid n})f(n).
  \tag{1}
  $$
* $F_f(1/2)$ is a dyadic rational.
* For every complex algebraic $\alpha$ with $0<|\alpha|<1$ other than $1/2$, $F_f(\alpha)$ is transcendental over $\mathbb Q$.
* For every prime $p$ and every $\alpha\in\overline{\mathbb Q}_p$ algebraic over $\mathbb Q$ with $0<|\alpha|_p<1$, $F_f(\alpha)$ is transcendental over $\mathbb Q$.

The last statement uses the extension of $|p|_p=p^{-1}$ to an algebraic closure of $\mathbb Q_p$. Evaluation is by convergence in the complete finite extension $\mathbb Q_p(\alpha)$. The coefficients are integers, so the terms tend to zero in this norm. We use the standard theorem on [extending a complete nonarchimedean absolute value to finite extensions](https://kconrad.math.uconn.edu/math5020f11/jackthornenotes.pdf#page=10). Algebraicity here and in the assertion about the **value** is over $\mathbb Q$, even though evaluation takes place over $\mathbb Q_p$.

## 2. Independent changes preserving the prime laws

Call $u$ smooth here if every prime factor belongs to $\mathcal P$, including $u=1$. Factor $n=mu$ uniquely with $u$ smooth and $m$ coprime to every prime in $\mathcal P$. We make changes of the form

$$
 f(mu)=\varphi(mu)+4d_m\varphi(u),\qquad d_m\in\mathbb Z_{\ge0} .
 \tag{2}
$$

Only $m$ with at least two distinct prime divisors will be changed. Their sets of multiples $mu$ with $u$ smooth are disjoint for distinct $m$. Since $\varphi(mu)=\varphi(m)\varphi(u)$, these changes satisfy (1) and preserve every prime-power value. We use only $m\ge B$ and ensure $4d_m\le\min(\sqrt m,\epsilon\varphi(m))$. Indeed the least prime divisor of such an $m$ is at most $\sqrt m$, so $m-\varphi(m)\ge\sqrt m$. Consequently $f(mu)\le m\varphi(u)\le mu$. The relative and congruence bounds also follow from (2).

Write
$$
 H(x)=\sum_{u\ \mathrm{smooth}}\varphi(u)x^u.
$$
It converges for complex $|x|<1$ and for $p$-adic $|x|_p<1$. In particular $H(x)=x+x^2+O(|x|^3)$ near zero over $\mathbb C$, because $2\in\mathcal P$. A change of $c_m$ units in $d_m$ contributes $4c_m H(x^m)$ to $F_f(x)$. The grouping is justified by absolute convergence over $\mathbb C$ and by convergence of the terms to zero over the nonarchimedean field. For $n\ge1$ set $w_n=H(2^{-n})$. Then

$$
 2^{-n}\le w_n\le\sum_{j\ge1}j2^{-nj}\le 4\cdot2^{-n}.
 \tag{3}
$$

We will allocate disjoint arithmetic progressions to separate changes. In any such progression of step $h$, starting at an allowed index $m$, a real target $L$ of size $|L|\le C 2^{-m}$ can be attained exactly as
$$
 \sum_{j\ge0}c_{m+jh} w_{m+jh}=L,\qquad
 |c_{m+jh}|\le \max(C+1,2^{h+1}+1).
 \tag{4}
$$
For a signed target, at each index round the residual divided by the weight to the nearest integer. The new residual has magnitude at most half that weight, and successive weights have ratio at most $4\cdot 2^h$ by (3). The residual tends to zero, proving (4). For a nonnegative target we may instead round down, keeping all coefficients nonnegative. The same proof then gives the bound $\max(C+1,2^{h+2}+1)$.

## 3. Choosing countably many progressions

The evaluation points in Section 1 at which transcendence is desired, distinguishing the complex field and each prime, form a countable list. Indeed there are countably many integer polynomials, each nonzero polynomial has finitely many roots in each of the indicated fields, and there are countably many primes. Assign the positive indices $k=1,2,\ldots$ to these evaluation points so that each occurs infinitely often. Reserve index $k=0$ to set the rational value at $1/2$.

Here is an explicit choice of pairwise disjoint progressions of admissible $m$. Fix a prime $\ell\notin\mathcal P$ and impose
$$
 m\equiv 1+\ell^{k+1}\pmod{\ell^{k+2}} .
$$
These conditions are disjoint for distinct $k$, since $v_\ell(m-1)=k+1$. For the $k$-th point let $q$ be the order of $2\alpha$ if the point is complex and $2\alpha$ is a root of unity. In all other cases, including $k=0$, put $q=1$. When $q>1$ we will need $q\mid h$ and $\gcd(m,q)=1$.

Set $m\equiv1$ modulo all primes of $\mathcal P$ and all prime powers dividing $q$ away from $\ell$. Require $m$ to be divisible by two distinct primes outside $\mathcal P$ and coprime to $q\ell$. After combining compatible prime powers these conditions define an arithmetic progression by the Chinese remainder theorem. If needed, refine it to a single class modulo a multiple of $q$ by choosing one lift of its residue at $\ell$. The earlier condition already makes $m$ a unit at $\ell$. We now have all the desired conditions, including the step and coprimality for $q>1$. In each progression we may start arbitrarily far out.

We will use that $\varphi(n)\ge\sqrt{n/2}$, obtained by multiplying the prime-power bounds $\varphi(p^j)^2/p^j\ge1$ except for $p^j=2$, where the ratio is $1/2$. Thus on any one progression, any fixed bound on the nonnegative changes $d_n$ can be accommodated by starting sufficiently far out.

## 4. A change invisible at $1/2$ and visible at one designated point

Fix $k\ge1$, its point $\alpha$ and its progression step $h$. Take a large starting index $m$ in the progression, always with $m>h$. First set
$$
 c_m=1,\qquad c_{m+h}=-2^h.
$$
Their total contribution divided by four at $1/2$ is $w_m-2^h w_{m+h}=O_h(4^{-m})$ by cancellation of the linear terms of $H$. Let $n_0$ be the first progression member at least $2m$. Then $2m\le n_0<2m+h$, with $n_0>m+h$. Use (4) starting at $n_0$ to correct the contribution exactly to zero. This is possible with $C$ depending only on $h$, since $4^{-m}\le 2^h 2^{-n_0}$. Set other coefficients in this progression to zero. The correction coefficients are bounded independently of $m$ for fixed $h$. Take $m\ge B$ large enough that $8|c_n|\le\min(\sqrt n,\epsilon\varphi(n))$ throughout the progression. Write the full change as $4J_k$, where
$$
 J_k(x)=\sum_n c_n H(x^n)
$$
where the sum is over this progression alone. By construction $J_k(1/2)=0$.

We verify $J_k(\alpha)\ne0$ in all cases.

* For a $p$-adic point the first nonzero coefficient in the ordinary power series for $J_k$ occurs at exponent $m$ and is 1. Every subsequent coefficient is integral. The ultrametric inequality gives $|J_k(\alpha)|_p=|\alpha|_p^m>0$.
* For a complex point with $2\alpha$ not a root of unity,
  $$
  J_k(\alpha)=\alpha^m\big(1-(2\alpha)^h\big)+O_{h,\alpha}(|\alpha|^{2m}).
  $$
  Indeed the nonlinear terms at the first two indices and the entire bounded correction from $n_0$ onward have this error bound. The displayed main term dominates for large $m$.
* For a complex point with $\zeta=2\alpha$ a root of unity, its order $q$ exceeds one, since $1/2$ was excluded. All progression indices have the same residue $m\bmod q$, and $\zeta^m\ne1$. In $J_k(\alpha)-\zeta^m J_k(1/2)$ all terms from the linear term of $H$ cancel exactly. The quadratic terms at the first two indices give
  $$
  (\zeta^{2m}-\zeta^m)(1-2^{-h})4^{-m}.
  $$
  Higher powers at those indices contribute $O_h(8^{-m})$, and the remaining quadratic and higher terms starting at $n_0$ contribute $O_h(4^{-2m})$. The main coefficient is nonzero and fixed on this progression. This proves nonvanishing for large $m$ also in this case, which includes $\alpha=-1/2$.

We can independently take each $m$ sufficiently large for its own progression, and at least $k$.

## 5. Avoiding all algebraic target values

First put $d_n=|c_n|$ on all progressions from Section 4, with $d_n=0$ elsewhere. Let $F_b$ be the series from (2) at these baseline coefficients. Its value at $1/2$ exists by the size bounds.

On the reserved progression choose a large $m\ge B$ and set
$$
 s=2^{-m}\lceil 2^m F_b(1/2)\rceil .
$$
Apply the nonnegative version of (4) with $L=(s-F_b(1/2))/4$ and $C=1$. Use the resulting coefficients as $d_n$ on this progression. For its fixed step $h$, the bound in (4) is independent of $m$, so choose $m$ large enough for the size conditions of Section 2. This fixes the binary value at $s$.

Let $\Omega=\{0,1\}^{\mathbb N}$ with its product topology. For each choice $\omega$, keep the reserved progression unchanged and set $d_n=|c_n|+\omega_k c_n$ on each progression $k\ge1$ of Section 4. These choices always satisfy $0\le d_n\le2|c_n|$. The progressions and the corresponding smooth multiples are disjoint. Thus all coefficients obey (2) and the size conditions, and $F_f(1/2)=s$ for every choice since $J_k(1/2)=0$. Write $F_\omega$ for the resulting series.

For each point $\alpha$ the map $\omega\mapsto F_\omega(\alpha)$ is continuous. Fixing the first $L$ choices fixes every ordinary coefficient through index $L$, since the starting index in progression $k$ is at least $k$. The remaining terms are uniformly bounded by a convergent geometric series with a linear factor over $\mathbb C$, and by $|\alpha|_p^{L+1}$ in absolute value for the entire tail over the nonarchimedean field.

For each $\alpha$ and each $\beta$ algebraic over $\mathbb Q$ in its field, the set
$$
 \{\omega:F_\omega(\alpha)=\beta\}
$$
is closed with empty interior. In any cylinder fixing finitely many choices, flip an unused bit assigned to $\alpha$. This changes the value by $\pm4 J_k(\alpha)\ne0$, so the entire cylinder cannot lie in the set. There are countably many such closed sets by the polynomial count of Section 3. To avoid them, enumerate them and successively choose nested nonempty cylinders avoiding the next closed set and fixing at least the first $j$ bits at step $j$. Closedness and empty interior guarantee such a subcylinder at each stage. The limiting choice avoids them all. This proves the theorem.

## 6. Consequences and scope

For this $f$, a fixed primitive irreducible $R\in\mathbb Z[x]$ of positive degree and Mahler measure $M(R)>1$ cannot satisfy a global recurrence
$$
 R(E)z=f
$$
with $z$ rational of fixed denominator and polynomial growth on a half-line, unless $R=\pm(2-x)$. Indeed [the reversed polynomial identity](cross-scale.md) holds with $f$ in place of the forcing sequence. If $R^*(t)=t^{\deg R}R(1/t)$ has a nonzero root $\alpha$ of absolute value below one at the complex place or any finite place, evaluation gives an algebraic value for $F_f(\alpha)$, since the finitely many omitted terms are rational. The fixed denominator ensures convergence of the series of $z$ at every such finite place.

Such a root exists. If $R$ has a complex root of modulus greater than one, take its reciprocal. Otherwise its leading coefficient has absolute value greater than one by the formula for Mahler measure. At a prime dividing this coefficient, $R^*$ has constant term of $p$-adic absolute value below one and at least one coefficient of absolute value one by primitivity. If all its roots had absolute value at least one, factoring out its constant term and expanding the product of $(1-t/\alpha)$ over the roots would force every coefficient to have absolute value below one, a contradiction. Thus some root is in the open disk. The only allowed exception is the complex point $1/2$, which forces $R=\pm(2-x)$ by irreducibility and primitivity.

The normalization $f/2$ on indices at least three has the same conclusion by rational scaling. This application uses just the generating-series identity for a putative recurrence. It does not assume that the full dual structure theorem for the totient holds for the comparison sequence.

The comparison uses a **fixed finite** set of prime identities. It need not be multiplicative on coprime inputs. Imposing every prime identity would determine the sequence from $f(1)$ by induction. The argument does not exclude any method that uses the remaining arithmetic information in the actual totient.
