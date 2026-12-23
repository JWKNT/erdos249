# Roughness of the forward shift in the residue $-1$ modulo four

Fix $\lambda$ with $1/4<\lambda<2/7$.
We need $\gg_\lambda X/(\ln X)^2$ primes in the interval with
$$
 p\equiv-1\pmod4,\qquad
        r\mid p+1,\ r\text{ an odd prime}\ \Longrightarrow\ r\ge X^\lambda.
                                                                  \tag{1}
$$
Here is the sieve justification including the factor four in
the moduli. Let $x=3X$, $z=x^\lambda$. Sift the primes
$2.46X<p\le2.51X$ congruent to $-1\bmod4$ by the conditions
$r\nmid p+1$ at odd primes $r<z$. For odd squarefree $d$
the count with $d\mid p+1$ is exactly
$$
 A_d=\pi(2.51X;4d,-1)-\pi(2.46X;4d,-1)
     =\frac{H}{\varphi(d)}+R_d,\qquad
 H=\frac{\pi(2.51X)-\pi(2.46X)}2.
$$
The local sieve density at $r$ is $1/(r-1)$. Mertens' theorem
gives the dimension-one product condition and
$$
               V(z)=\prod_{2<r<z}(1-1/(r-1))\asymp1/\ln z
$$
over primes, since the ratio to the ordinary odd-prime product
has local factors $1+O(1/r^2)$.

Use the [Rosser–Iwaniec lower linear sieve, Harper, Proposition 11](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/S0008414X00031631#page=11),
with the multiplicative density $\omega(d)/d=1/\varphi(d)$
on odd squarefree integers as in
[Iwaniec, Theorem 4](https://matwbn.icm.edu.pl/ksiazki/aa/aa37/aa37127.pdf#page=5).
Take $D=x^{2\lambda+\epsilon}$ with $2\lambda+\epsilon<4/7$,
so $2<s=(\ln D)/(\ln z)<4$. The lower main term can be
taken to be $H V(z) f(s)/2$ with
$f(s)=2e^\gamma\ln(s-1)/s>0$, by choosing the fixed sieve
approximation loss smaller than $f(s)/2$. The error is bounded
by an absolute remainder through $x^{1/4}$ and a bounded
number of sums of the form
$$
              \left|\sum_{d\le D}\lambda_d R_d\right|,
$$
with well-factorable coefficients of level $D$. The restriction
to odd squarefree products of the sieving primes is part of
the sieve weights. The absolute remainder is
$O_A(X/(\ln X)^A)$ for each fixed $A$ by Bombieri–Vinogradov
at the two endpoints, since $4x^{1/4}$ is within that range.

For the signed sums use
[Bombieri–Friedlander–Iwaniec in the form of Maynard, Definition 1 and Theorem A](https://arxiv.org/pdf/2006.07088#page=2).
Define $\Lambda_{4d}=\lambda_d$ and set $\Lambda_n=0$ for
$4\nmid n$. This sequence is well-factorable of level $4D$
for $D\ge4$. Indeed for any $L_1L_2=4D$ with $1\le L_1\le L_2$,
we have $L_2\ge4$. Factor $\lambda$ as a convolution of
one-bounded sequences supported through $L_1$ and $L_2/4$.
Moving the coefficient at $b$ of the second sequence to $4b$
and inserting zeros elsewhere gives the required factorization
of $\Lambda$. The residue is fixed at $-1$, coprime to every
modulus including $4d$. At either endpoint $y$ we have
$4D\le y^{4/7-\epsilon'}$ for some fixed $\epsilon'>0$
and all sufficiently large $X$. Thus each signed error also
costs $O_A(X/(\ln X)^A)$. Since $H\asymp X/\ln X$ this proves
(1) with the claimed count.
