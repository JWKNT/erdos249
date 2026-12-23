# Modular identities for the full totient series

Let
$$
 F(q)=\sum_{n\ge1}\varphi(n)q^n,\qquad S=F(1/2),\qquad
 \sigma_j(m)=\sum_{d\mid m}d^j .
$$
For even $j\ge0$ put
$$
 A_j(q)=\sum_{m\ge2}\sigma_j(m)F(q^m).
$$
In particular, $A_j(1/2)$ uses the full totient sums in bases $4,8,16,\ldots$, omitting base two. All sums below with $|q|<1$ converge absolutely.

Two features of these transforms are relevant to Erdős #249.

* **Infinite sums.** At $q=1/2$ the three differences $A_2-A_0,A_4-A_0,A_6-A_0$ are algebraically independent. Together with $A_8-A_0$ they generate exactly the field of the three Eisenstein values $E_2,E_4,E_6$ at this point. The five sums $A_0,A_2,A_4,A_6,A_8$ determine $S$ by rational operations. If $S$ is algebraic, then $A_0,A_2,A_4$ are algebraically independent, and the entire family $1,A_0,A_2,A_4,\ldots$ is linearly independent over the algebraic numbers.
* **Finite sums.** No nonzero series obtained by a finite linear combination of dilations, root-of-unity twists and derivatives of $F$ can equal a sum of holomorphic quasimodular forms of congruence level and a rational function of $q$. This is an obstruction to identities of functions. It gives no exclusion of accidental identities at one argument.

The proofs use all prime powers of the totient. The question whether $S$ is irrational remains open.

## 1. From the divisor identity to Eisenstein series

Write $C_j(q)=F(q)+A_j(q)$ and $D=q\,d/dq$. For arithmetic functions use $*$ for Dirichlet convolution and $I_j(n)=n^j$. The identity $\varphi*I_0=I_1$ follows by grouping the integers $1,\ldots,n$ by their gcd with $n$. In particular
$$
 \sum_{m\ge1}F(q^m)=\frac{q}{(1-q)^2}.
$$
Since $\sigma_j=I_0*I_j$, the coefficient of $q^n$ in $C_j$ is $(I_1*I_j)(n)$. Thus
$$
 C_0=\sum_{n\ge1}\sigma_1(n)q^n,\qquad
 C_j=D\sum_{n\ge1}\sigma_{j-1}(n)q^n\quad(j=2,4,6,\ldots).
 \tag{1}
$$

Use the constant-term-one normalizations
$$
 P=E_2=1-24\sum_{n\ge1}\sigma_1(n)q^n,\quad
 Q=E_4=1+240\sum_{n\ge1}\sigma_3(n)q^n,\quad
 R=E_6=1-504\sum_{n\ge1}\sigma_5(n)q^n .
$$
We use [Ramanujan's differential equations and Nesterenko's Theorem 1 and Corollary 2](https://www.mathnet.ru/links/82f49d74fd381e770ad3f3697c2c6460/sm158_eng.pdf) in the following form.
$$
 DP=(P^2-Q)/12,\qquad DQ=(PQ-R)/3,\qquad DR=(PR-Q^2)/2.
 \tag{2}
$$
For every algebraic $q$ with $0<|q|<1$, the numbers $P(q),Q(q),R(q)$ are algebraically independent over $\mathbb Q$, hence also over $\overline{\mathbb Q}$.

We also use $E_8=Q^2=1+480\sum_{n\ge1}\sigma_7(n)q^n$. Indeed the two normalized weight-eight forms coincide by the dimension-one formula. For the general Fourier expansion and dimension formula see [Bruin and Dahmen, *Modular Forms*, equation (2.6) and Theorem 2.11](https://vdeangel.xula.edu/ModularForms/PreTeXt/output/web/external/Bruin-Dahmen_ModularForms.pdf#page=18). Their series has coefficient of $q$ equal to one, so it must be rescaled to get constant coefficient one.

For the next calculations set
$$
 X=C_0,\quad Y=C_2,\quad Z=C_4,\quad W=C_6,\quad U=C_8.
$$
Equations (1) and (2) give
$$
 \begin{aligned}
 P&=1-24X, &Q&=P^2+288Y, &R&=PQ-720Z,\\
 7W&=2QY+5PZ, && &U&=QZ .
 \end{aligned} \tag{3}
$$
For the last two identities, $1008W=Q^2-PR=288QY+720PZ$, and $480U=D(Q^2)=480QZ$.

## 2. Recovering the fields from the sums omitting the first dilation

Fix any algebraic $q$ with $0<|q|<1$ and suppress its argument. By (3),
$$
 \mathcal K=\mathbb Q(P,Q,R)=\mathbb Q(X,Y,Z).
$$
The three generators on the right are algebraically independent. Put
$$
 u=A_2-A_0=Y-X,\qquad v=A_4-A_0=Z-X,\qquad
 w=A_6-A_0=W-X,\qquad z=A_8-A_0=U-X.
$$
Then $X,u,v$ are algebraically independent too. Work over $K=\mathbb Q(u,v)$. For an indeterminate $T$ define
$$
 \begin{aligned}
 P_T&=1-24T,\qquad Q_T=P_T^2+288(T+u),\\
 f(T)&=\big(2Q_T(T+u)+5P_T(T+v)\big)/7-T,\\
 g(T)&=Q_T(T+v)-T .
 \end{aligned}
$$
By (3) we have $w=f(X)$ and $z=g(X)$. The polynomial $f$ has degree three and leading coefficient $1152/7$. Hence $w$ is transcendental over $K$ and $u,v,w$ are algebraically independent. Also
$$
 7f(T)-2g(T)=2Q_T(u-v)+5P_T(T+v)-5T
$$
has degree two, with nonzero leading coefficient $1152(u-v)-120$.

For a nonconstant polynomial $h\in K[T]$, the degree of $K(X)$ over $K(h(X))$ is $\deg h$. The equation $h(T)=h(X)$ gives the upper bound. For the lower bound, a dependence of the powers $1,X,\ldots,X^{\deg h-1}$ over $K(h(X))$ could be cleared to a polynomial identity in $X$ over $K$. The nonzero terms $X^i H_i(h(X))$ have distinct degrees modulo $\deg h$, making this impossible. It follows that $[K(X):K(w,z)]$ divides both three and two. Consequently
$$
 \boxed{\mathbb Q(u,v,w,z)=\mathcal K},\qquad
 \boxed{\mathbb Q(A_0,A_2,A_4,A_6,A_8)=\mathcal K(F(q))}.
 \tag{4}
$$
The second equality uses $F(q)=X-A_0$.

Equivalently, $X$ is the unique common complex solution of $f(T)=w$, $g(T)=z$. In fact (4) expresses $X$ as a quotient of two polynomials in $w,z$ over $K$, with denominator nonzero there. Substituting $f(X),g(X)$ and clearing denominators gives a polynomial identity since $X$ is transcendental over $K$. Thus the same quotient recovers every common solution. At $q=1/2$ the solution minus $A_0$ is precisely $S$.

If $F(q)$ is algebraic then subtracting it from $X,Y,Z$ preserves algebraic independence, proving the assertion for $A_0,A_2,A_4$. Conversely, any algebraic dependence among these three would imply that $F(q)$ is transcendental. The independence of the three **differences** alone allows $F(q)$ to be rational.

## 3. All even divisor weights

For even $j\ge4$, the series
$$
 -B_j/(2j)+\sum_{n\ge1}\sigma_{j-1}(n)q^n
$$
is a full-level modular form of weight $j$ with rational coefficients, by [Bruin and Dahmen, (2.6)](https://vdeangel.xula.edu/ModularForms/PreTeXt/output/web/external/Bruin-Dahmen_ModularForms.pdf#page=18), where $B_j$ is the Bernoulli number. It is a rational linear combination of the monomials $Q^aR^b$ with $4a+6b=j$ and nonnegative exponents. Indeed the number of such monomials equals the dimension in their Theorem 2.11, as one sees by counting $0\le b\le j/6$ with $b\equiv j/2\bmod 2$. They are linearly independent over $\mathbb Q$ as series by Nesterenko at $q=1/2$, so their rational coefficient columns have full rank on a finite set of indices. This also gives independence over $\mathbb C$ and rationality of the coordinates of a form with rational coefficients.

Give $P,Q,R$ weights $2,4,6$. By (2) the derivative $D$ raises weight by two. Thus for each even $j\ge2$, $C_j$ is a nonzero homogeneous polynomial of weight $j+2$ in $P,Q,R$ over $\mathbb Q$. Here $j=2$ follows directly from (3), and nonvanishing follows already from the coefficient of $q$ in (1). Also $C_0=(1-P)/24$. Distinct weights and Nesterenko's theorem give linear independence of
$$
 1,C_0,C_2,C_4,C_6,\ldots
$$
over $\overline{\mathbb Q}$ at every algebraic $q$ with $0<|q|<1$. It follows that $1$ and all $A_j-A_0$ for positive even $j$ are linearly independent over $\overline{\mathbb Q}$. All these differences belong to $\mathcal K$, so the field in (4) already contains every such difference.

If $F(q)$ is algebraic then $1,A_0,A_2,A_4,\ldots$ are linearly independent over $\overline{\mathbb Q}$. More generally, any nontrivial linear relation among them over that field must have nonzero sum of the coefficients on the $A_j$. Solving the relation with $A_j=C_j-F(q)$ would express $F(q)$ as a transcendental element of $\overline{\mathbb Q}(P,Q,R)$.

## 4. An obstruction to finite identities of functions

Consider a finite sum with complex coefficients
$$
 H(q)=\sum_{d,\zeta,j}c_{d,\zeta,j}D^j\big(F(\zeta q^d)\big),
 \qquad d\ge1,\quad j\ge0,\quad \zeta\text{ a root of unity}.
 \tag{5}
$$
The indices $d,j$ are integers and the derivative acts on the whole composite.

**Proposition.** If $H$ agrees near $q=0$ with a rational function of $q$ plus a finite sum of holomorphic quasimodular forms of integral weights on congruence subgroups, then $H$ is identically zero. In the untwisted case $\zeta=1$ this forces every coefficient in (5) to vanish after like terms have been combined.

Here modular Fourier series use $q=e^{2\pi i\tau}$ with $\operatorname{Im}\tau>0$, and holomorphy includes the cusps. For twists the conclusion allows identities such as [bisection](other-values.md), where the whole sum vanishes. The coefficients in (5) are constants. The proposition does not address products of the $F$ values or multiplication by arbitrary functions of $q$.

### 4.1. Reversible recurrences for modular coefficients

Call a sequence $x_r$ for $r\ge0$ reversible if some polynomial $L$ with nonzero constant term annihilates it under the forward shift $E$, so $L(E)x=0$ for all $r\ge0$. In particular agreement between two reversible sequences for all sufficiently large $r$ forces agreement down to $r=0$, by using the product of their annihilators. Finite sums are reversible, as is a reversible sequence multiplied by $a^r$ for $a\ne0$, by rescaling the shift.

For the modular part we use two standard inputs.

* By [Zagier, *Elliptic Modular Forms and Their Applications*, Proposition 20(iii)](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf#page=59), on a congruence subgroup a holomorphic quasimodular form is a sum of derivatives of holomorphic modular forms and derivatives of $E_2$. The operator here is $D=(2\pi i)^{-1}d/d\tau$ and derivatives of order zero are allowed.
* The space $M_k(\Gamma_1(N))$ of weight $k$ holomorphic modular forms is finite dimensional, by [Bruin and Dahmen, Theorem 3.11](https://vdeangel.xula.edu/ModularForms/PreTeXt/output/web/external/Bruin-Dahmen_ModularForms.pdf) bounding the vanishing order of every nonzero form at infinity. For $p\nmid N$ the [Hecke formula, Theorem 4.4 there](https://vdeangel.xula.edu/ModularForms/PreTeXt/output/web/external/Bruin-Dahmen_ModularForms.pdf#page=56), is
$$
 a_m(T_p f)=a_{pm}(f)+p^{k-1}a_{m/p}(\langle p\rangle f)
$$
with the last term omitted if $p\nmid m$. Here $a_m$ denotes the coefficient of $q^m$, and the diamond operator $\langle p\rangle$ is invertible since it comes from the action of $(\mathbb Z/N\mathbb Z)^\times$.

To apply the second input, choose $N$ so that all groups contain the principal congruence subgroup $\Gamma(N)$. The sum of the modular terms is periodic under $\tau\mapsto\tau+1$ because the other functions in the identity are. Average over $\tau\mapsto\tau+h$ for $h=0,\ldots,N-1$ before taking the derivatives. This commutes with $D$, leaves the total unchanged, and projects each modular form on $\Gamma(N)$ to a form on $\Gamma_1(N)$. Indeed $\Gamma(N)$ is normal, and adjoining the shift by one gives $\Gamma_1(N)$ by reduction modulo $N$. The average preserves holomorphy at cusps. The $E_2$ terms already have period one.

Fix $p\nmid N$ and $p\nmid n$. On each modular form space put $b_r(f)=a_{np^r}(f)$. In the dual vector space,
$$
 b_{r+2}=T_p^*b_{r+1}-p^{k-1}\langle p\rangle^* b_r,\qquad r\ge0 .
$$
The update on pairs is invertible, so its characteristic polynomial has nonzero constant term. By Cayley–Hamilton it gives a reversible recurrence independent of $n$. Differentiation of order $j$ multiplies $b_r$ by $n^jp^{rj}$, preserving reversibility with a recurrence still independent of $n$. The $E_2$ case follows directly from $\sigma_1(np^r)=\sigma_1(n)(p^{r+1}-1)/(p-1)$. Thus the coefficients of the whole quasimodular part along $np^r$ are reversible from $r=0$, uniformly over $n$ coprime to $p$.

### 4.2. The first prime factor in a totient

Write $h(n)=[q^n]H(q)$. Take $p$ also coprime to all $d$ and all orders of the $\zeta$ in (5). For $p\nmid n$ define
$$
 B_n(r)=
 \sum_{\substack{d,\zeta,j\\d\mid n}} c_{d,\zeta,j}\,
 (np^r)^j\zeta^{(n/d)p^r}\varphi(n/d)p^r .
$$
This is reversible in $r$ from zero, with annihilator independent of $n$. Each twist is periodic in $r$ with period dividing the order of $p$ modulo the order of the root of unity, taking period one for $\zeta=1$. The remaining dependence on $r$ is geometric. But the prime-power formula for $\varphi$ gives
$$
 h(n)=B_n(0),\qquad
 h(np^r)=\frac{p-1}{p}B_n(r)\quad(r\ge1).
 \tag{6}
$$
Thus continuation back to $r=0$ from the positive powers gives the wrong factor at the initial term whenever $h(n)\ne0$.

### 4.3. Allowing an arbitrary rational function

Let $g(m)$ be the coefficients of the rational part of the alleged identity. This function of $q$ is regular at zero by the identity. From the preceding two sections, for each permitted prime $p$ there is a polynomial $L_p=\sum_{j=0}^J l_j x^j$, $l_0\ne0$, independent of $n$, such that
$$
 \sum_{j=0}^J l_j g(np^{j+1})=0\qquad(p\nmid n).
 \tag{7}
$$
Indeed take the product of the two annihilators and start at $r=1$.

By partial fractions, for all sufficiently large $m$,
$$
 g(m)=\sum_{\lambda\in\mathcal L}P_\lambda(m)\lambda^m,
$$
where $\mathcal L$ is a finite set of distinct nonzero complex numbers and each $P_\lambda$ is a nonzero polynomial. We claim every $\lambda$ is a root of unity.

For any two members $\lambda,\mu$ that are not roots of unity, there is at most one positive integer $b$ for which $\lambda/\mu^b$ is a root of unity. Two such integers would make a nonzero power of $\mu$ a root of unity. Choose $p$ larger than all the finitely many such integers, and larger than the orders of all roots of unity among ratios of distinct members of $\mathcal L$. This is compatible with all previous restrictions.

In (7) put $n=pa+1$ and take $a$ sufficiently large. The exponential bases in the variable $a$ are
$$
 \lambda^{p^{j+2}}\qquad(\lambda\in\mathcal L,\ 0\le j\le J).
$$
Every base arising from a non-root of unity occurs at exactly one pair $(\lambda,j)$. Indeed equal indices would force a ratio of order dividing a power of $p$. For unequal indices $j<k$, equality would make $\lambda/\mu^{p^{k-j}}$ a root of unity, contrary to the choice of $p$. A root of unity cannot give the same base as a non-root of unity.

Exponential sequences with distinct nonzero bases are independent even with polynomial coefficients on a half-line. To isolate a base $\alpha$, apply powers of $E-\beta$ exceeding the respective degrees for all other bases $\beta$. Those terms vanish, while on $\alpha^a$ times a nonzero polynomial each such operation preserves the polynomial degree and a nonzero leading coefficient. Thus the nonzero term at $j=0$ for a non-root of unity, with polynomial coefficient $l_0\lambda^p P_\lambda((pa+1)p)$, would contradict (7). This proves the claim, also allowing $\mathcal L$ empty.

Finally fix **any** $n\ge1$ and take an admissible $p\nmid n$ also coprime to all root orders in $\mathcal L$. For large $n$ the partial fraction formula holds from $r=0$ along $np^r$. It is reversible there since the roots of unity are periodic in $r$ and each polynomial in $np^r$ is a sum of geometric terms. Thus for all sufficiently large $n$ the identity with the modular part makes $h(np^r)$ reversible from zero, and (6) forces $h(n)=(p-1)h(n)/p$, so $h(n)=0$. The threshold for $n$ is just the partial fraction threshold, independent of $p$. For smaller $n$, (6) now makes $B_n(r)$ zero for every large $r$, whence $h(n)=B_n(0)=0$ by reversibility. This proves $H=0$.

In the untwisted case choose the smallest $d$ for which $\sum_j c_{d,1,j}x^j$ is nonzero. For any prime $p$ exceeding every dilation in (5), the coefficient at $dp$ is $(p-1)\sum_j c_{d,1,j}(dp)^j$, nonzero for all sufficiently large $p$. This contradicts $H=0$ and proves the final assertion.

The infinite Lambert transforms in Sections 1–3 leave infinitely many dilations present. Section 4 explains why replacing them by finitely many terms through a linear modular identity would require another idea.
