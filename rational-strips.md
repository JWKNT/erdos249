# How many factors can the rational square use?

The [finite square](mersenne-square.md) uses two lists of length $Y$. Its first omitted product exceeds $Y^2$. Could three lists move that threshold past $Y^3$ while retaining rational generating functions for the sums we keep?

**Two is the maximum** in the model below, even with cancellations between any fixed finite number of formulas. For one formula at two factors there is also a classification. The only freedom is to apply fixed finite Dirichlet convolution filters and compensate in the other factors.

These statements also apply to $c(n)=\varphi(n)-\mathbf1_{3\mid n}\mu(n/3)$ from the [rounded digit test](mobius-digit.md). They leave open other methods of evaluating a strip, including identities only at a particular real argument.

## 1. Model

Use Dirichlet convolution throughout, written by juxtaposition or $*$. Its unit is $e=\delta_1$. Write $X_0(n)=1$, $X_1(n)=n$. The target is
$$
             F=N/X_0,\qquad N=X_1\ \text{or}\ X_1-\delta_3 .
$$
Indeed $e/X_0=\mu$. Let $\mathcal D$ be the ring of finitely supported complex arithmetic functions. Write $\mathcal R$ for the eventually quasipolynomial sequences, meaning polynomial on each residue class of a fixed modulus after finitely many exceptions.

Consider a finite representation with $k$ axes
$$
                 F=\sum_{b=1}^r K_b\prod_{i=1}^k u_{bi}.            \tag{1}
$$
The arithmetic functions may be arbitrary. For every nonempty subset $J$ of the axes and fixed positive indices $a_i$ on those axes, require that the strip
$$
            G_{J,\mathbf a}=\sum_{b=1}^r
             \left(\prod_{i\in J}u_{bi}(a_i)\right)
                      K_b\prod_{i\notin J}u_{bi}                   \tag{2}
$$
belong to $\mathcal R$. The parenthesis is a scalar. The ordinary series of this strip at $z^{\prod_{i\in J}a_i}$ contributes the terms with those indices fixed. Inclusion-exclusion on the events $a_i\le Y$ leaves the corner with every $a_i>Y$. One can equivalently require the condition for cumulative strips with independently variable cutoffs, by taking finite differences and undoing the dilation. The hypothesis need not follow from information on just a single diagonal cutoff.

The ordinary generating functions of $\mathcal R$ are exactly the rational functions regular at zero with zero constant term and poles only at roots of unity, by partial fractions. For integer coefficients of polynomial growth, rationality of the generating function already suffices. Indeed the rational span of the shifts is finite dimensional by the recurrence (ranks of rational matrices are unchanged over $\mathbb C$). Its integer sequences form a full lattice, by projection injectively onto finitely many coordinates. The shift preserves this lattice and its powers grow at most polynomially by using a basis of shifts. All eigenvalues have modulus at most one. The characteristic polynomials of the powers are monic integral of fixed degree with bounded coefficients. Thus any nonzero eigenvalue has only finitely many distinct powers. Jordan form now gives the assertion. A fixed common denominator also works.

## 2. Independent coordinates

For each primitive Dirichlet character $\chi$ and integer $j\ge0$ let $X_{\chi,j}(n)=\chi(n)n^j$. The trivial character of conductor one gives the earlier $X_0,X_1$ in degrees zero and one. We need two facts.

* $\mathcal R$ consists precisely of affine polynomials in these coordinates over $\mathcal D$.
* These coordinates are algebraically independent over $\mathcal D$.

For the first, on a class $n\equiv a\bmod M$ put $d=(a,M)$ and $n=dm$. The remaining class of $m$ is a unit class modulo $M/d$. Expand its indicator in characters, multiply by the polynomial in $dm$, and apply the dilation $\delta_d$. A character induced by $\chi$ removes the extra primes $p$ of the modulus by convolution with factors $e-\chi(p)p^j\delta_p$. The primitive character is unique since on each prime power the character descends to a least exponent, by the Chinese remainder theorem. Finite changes lie in $\mathcal D$. Conversely all the generators and their finite dilations are eventually quasipolynomial.

For the second, write $x_p=\delta_p$ and identify sequences with formal series in the $x_p$ by prime factorization. In particular $\mathcal D$ is the polynomial ring. Retain a finite set of primes containing the primes in the coefficient supports of a putative relation and some fresh primes. Each coordinate becomes $\prod_p(1-\chi(p)p^j x_p)^{-1}$ over these primes. For any finite list of distinct coordinates we can choose fresh primes so the column vectors
$$
                      (\chi(p)p^j)_{(\chi,j)}                     \tag{3}
$$
span the coordinate space. Take more primes than the maximum degree in each reduced residue class modulo a common multiple of the conductors. These exist by [Dirichlet's theorem](https://math.mit.edu/classes/18.785/2015fa/LectureNotes17.pdf). A functional vanishing on these vectors gives a polynomial on each class with more roots than its degree. Orthogonality of the distinct induced characters in each degree kills the functional.

At the fresh variables zero the Jacobian in them has full row rank, since the rows of the matrix in (3) are just rescaled by nonzero factors from the old primes. Work over the field of rational functions of the old variables. Translate a nonzero relation to the coordinate values there. Its lowest nonzero homogeneous part stays nonzero on substitution of the surjective linear part. This contradicts the relation.

**Useful specialization.** Instead retain only fresh primes, setting all old variables to zero. For any chosen tangent vector $(\alpha_p)$ giving the $X_0$ unit vector under (3), we can set $x_p=\alpha_p t+O(t^2)$ so that, exactly,
$$
                X_0=1+t,\qquad X_{\chi,j}=1
                         \quad\text{on every other listed coordinate}.       \tag{4}
$$
Choose the coefficients at each degree in turn by solving with the same surjective matrix (3). This is a ring homomorphism on all arithmetic functions, since the retained prime set is finite and the substitutions have zero constant term. Every listed finite coefficient becomes its value at index one.

## 3. The bound and its sharpness

More generally suppose every strip (2) is a polynomial of total degree at most $h$ in the coordinates over $\mathcal D$. Then
$$
                                k\le h+1.                          \tag{5}
$$
For each $J$ the strips have span of dimension at most $r$. Choose a basis from them, and use (4) for the finite list needed for all these bases and $F$. Exclude the prime three as well. In this specialization $F(t)=1/(1+t)$ and every strip has degree at most $h$ in $t$.

Write $D=d/dt$, $s=h+1$, and denote all specialized functions by the same letters. For every nonempty $J$ we have
$$
       \sum_b\left(\prod_{i\in J}u_{bi}(t)\right)
                D^s\left(K_b(t)\prod_{i\notin J}u_{bi}(t)\right)=0.           \tag{6}
$$
Indeed $D^s$ kills each specialized strip with the fixed scalars in (2). Multiply by the monomials for the fixed indices and sum to restore the factors outside the derivative. This summation is coefficientwise finite after restriction to the fresh primes.

Suppose $k>s$. Sum (6) over nonempty $J$ with signs $(-1)^{|J|+1}$. In the Leibniz expansion of $D^s F$ each term leaves at least one axis untouched. The term appears for every nonempty subset of the untouched axes, with total weight one. Thus the sum is $D^s F$, which is nonzero. This proves (5).

For equality take kernel $X_0^h$, one axis $F$ and $h$ axes $\mu$. Their product is $F$. In a strip at least one of the $h+1$ inverse factors $e/X_0$ is gone. The remaining polynomial has degree at most $h$, counting the possible numerator $N$. In particular the usual rational square realizes $h=1$. The next case allows divisor sums.

## 4. Classification with one summand

Let $k=2,r=1,h=1$, with axes $u,v$ and kernel $K$. Normalize $u(1)=v(1)=K(1)=1$ by scalar rescaling, possible since $F(1)=1$. Then $P=Kv$, $Q=Ku$ and $K$ all belong to $\mathcal R$, and
$$
                         X_0 P Q=N K.                              \tag{7}
$$
The independent variables of Section 2 make this an ordinary polynomial identity. The prime polynomial $N$ is coprime to $X_0$ and divides one of $P,Q$, say $P$. By degree $P=A N$ with $A\in\mathcal D$. Hence $K=A X_0 Q$, so $Q=B\in\mathcal D$. This gives exactly
$$
             K=A B X_0,\qquad u=\mu/A,\qquad v=F/B,                \tag{8}
$$
up to swapping the two axes, with $A(1)=B(1)=1$. The converse follows by substitution. For rational data the filters are rational since $B=Q$ and $A=P/N$ are obtained by rational convolution and inversion.

## 5. From small rational values to rational strips

There is a numerical version of the hypothesis. Assume all input sequences in (1) are integer valued with polynomial growth, or rational with a fixed common denominator and polynomial growth. For each nonempty $J$ suppose that for all sufficiently large $d=\prod_{i\in J}a_i$ the value
$$
             \sum_{n\ge1}G_{J,\mathbf a}(n)2^{-dn}
$$
is rational of denominator at most $2^{Cd}$, for some fixed $C\ge0$. The bound applies to the **combined** value. Then all strips with sufficiently large $d$ belong to $\mathcal R$.

Indeed let $f(z)=\sum_{n\ge1}G_{J,\mathbf a}(n)z^n$, varying with the tuple. Its coefficients are $O((dn)^b)$ for fixed $b$ and have a bounded common denominator by finite convolution. All such $f$ lie in a fixed finite dimensional rational space of power series. Put $m=\lfloor C\rfloor$. Find integer polynomials $P,Q$ of degree at most $m$, not both zero, satisfying
$$
                H=Qf-P=O(z^{2m+1}).
$$
These are $2m+1$ homogeneous conditions on $2m+2$ unknowns. By taking minors of a maximal rank subsystem after clearing denominators, the coefficients can be chosen of size $d^{O(1)}$ for large $d$. Necessarily $Q\ne0$. Hence
$$
       |H(2^{-d})|\le d^{O(1)}2^{-(2m+1)d},
       \qquad \operatorname{den} H(2^{-d})\le2^{(m+C)d}.
$$
Since $2m+1>m+C$ this forces $H(2^{-d})=0$. Moreover all possible $H$ belong to a fixed finite dimensional space (use the shifts $z^i f$ and monomials through degree $m$). The first nonzero coefficient of any nonzero member occurs at a uniformly bounded index, by injectivity of a sufficiently long truncation. For our $H$ its modulus would be bounded below by a fixed positive constant, while after factoring out the corresponding power of $2^{-d}$ the rest is $O(d^{O(1)}2^{-d})$. Thus $H$ vanishes identically. This proves rationality and Section 1 gives the strip condition.

In particular, suppose that on each axis the span of the $u_{bi}$ contains no nonzero finitely supported sequence. Then the large-index value vectors $(u_{bi}(a))_b$ span the same space as all the value vectors. Otherwise a functional separating these spans gives a forbidden finite sequence. By multilinearity of (2) every strip is a linear combination of strips with all its fixed indices large. This proves the full hypothesis and hence $k\le2$ just from the numerical bounds. For a single summand with two infinite axes it also gives (8).

The qualification matters. An axis supported at one can put the original series entirely into an exceptional evaluation. Section 5 alone gives no control over such an evaluation.
