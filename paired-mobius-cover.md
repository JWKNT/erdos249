# A covering theorem for the error of the corrected sums

In the [prescribed-jump law](paired-mobius-jump.md) the covering
probability tends to one once the expected count grows like a positive
power of $\ln X$. We use auxiliary primes in the small multiplier
and [Teräväinen’s short-interval method](https://arxiv.org/pdf/1510.06005#page=7).

## 1. Result

Put $L=\ln X$, $b=\ln 2$, $Y_a=\sqrt X e^{-a/2}$. Suppose
$$
   1\le u\le R=o(L),\qquad r=R-u,\qquad
   \alpha=\frac{uR}{L^2},\qquad \rho=R\alpha\ge L^\epsilon           \tag{1}
$$
for fixed $0<\epsilon<1/10$. Except for $O_\epsilon(XL^{-c_\epsilon})$
integers $t\in[X,3X]$, there are an integer $1\le h\le R/4$ and a
factorization
$$
 t+h=DPQ,\qquad Y_R<P\le Y_r,\quad P<Q,\quad
 P,Q\ \text{prime},\qquad \ln D\ge R/2 .                         \tag{2}
$$
Here $c_\epsilon>0$ may decrease. In particular $bh<\ln D$.

## 2. Factorization and mean squares

Choose $P,Q$ independently from the prime intervals
$$
   Y_R<P\le Y_R e^{u/16},\qquad
   Y_R e^{R/8}<Q\le Y_R e^{R/4}.
$$
For $Q$ use the union of complete dyadic intervals therein.
The sums of their reciprocals are $\asymp u/L,\asymp R/L$ respectively
by the prime number theorem. For $n=X L^{O(1)}$ divisible by such $PQ$
we have $\ln(n/(PQ))\ge 11R/16-O(\ln L)>R/2$ since $R^3\ge L^{2+\epsilon}$.
The two primes are unique.

Let $a=\epsilon/4$, $A=200$, $Z_1=L^a$, $Z_2=L^A$,
$N=X/(Z_1Z_2)$. With $s=1+it$ use
$$
 U_i(t)=\sum_{Z_i<p\le2Z_i}p^{-s},\qquad
 F(t)=\sum_{P,Q,d\ge1}\psi(dPQ/N)(dPQ)^{-s},
 \qquad S(t)=U_1(t)U_2(t)F(t).                                   \tag{3}
$$
Here $p$ denotes a prime, $P,Q$ run over their chosen primes,
$d$ runs over positive integers and $\psi$ is smooth, supported
in $(1/10,6)$ with values in $[0,1]$ and equal to one on $[1/5,5]$.
Thus $S(t)=\sum c_n n^{-s}$ with $c_n\ge0$ and support in
$[X/10,24X]$. A hit $c_n>0$ in the required interval suffices for (2).

For $H=U_1^j U_2^k F$ with fixed nonnegative integers $j,k$,
put $M=Z_1^j Z_2^k N$. Uniformly for $T\ge1$ we have
$$
 \int_{-T}^T |H(t)|^2\,dt
      \ll L^{o(1)}\left(\alpha^2+\frac{T\alpha}{M}\right).          \tag{4}
$$
Indeed on any dyadic piece of the support $n\asymp M$ there are
$O(M\alpha)$ possible $n$, by counting multiples of $PQ$.
The count with both $n,n+h$ in the support for a nonzero shift is
$O(M\alpha^2)$ by the [two-input estimate](paired-mobius-comparison.md#3-two-translated-inputs).
In that proof replace the counting scale by a fixed multiple of $M$,
keeping the prime intervals as above. The cofactors are at most
$e^{2R}$, the two outer $P$ bands each cost $O(u)$ dyadic intervals,
and all four primes and every hyperbola modulus still have size
$M^{1/2+o(1)}$. Thus the small-factor cost remains $O(R^2)$
and the power errors are absorbed.

The coefficients before $n^{-s}$ are bounded by $(1+\omega(n))^{j+k}$
where $\omega$ counts distinct prime factors. For $\omega(n)>(\ln L)^2$
the sum of their squares is $O_C(ML^{-C})$ for any fixed $C$, by
$\sum_{n\ll M}2^{\omega(n)}\ll ML$ from counting divisors.
All remaining coefficients are $L^{o(1)}$. Apply the
[improved mean value estimate, Lemma 4](https://arxiv.org/pdf/1510.06005#page=8)
to the remaining terms. The diagonal costs $L^{o(1)}T\alpha/M$ and
the shifts $1\le h\ll M/T$ cost $L^{o(1)}\alpha^2$ in total.
For the discarded coefficients use the ordinary mean value bound
$O_C((1+T/M)L^{-C})$. This proves (4).

## 3. High frequencies

Set $T_0=\exp(3L^{1/3})$. For $T_0\le T\le X^{1.01}$ we claim
$$
 \int_{T_0\le|t|\le T}|S(t)|^2\,dt
    \ll_\epsilon L^{-c_\epsilon}\alpha^2(1+TR/X).                \tag{5}
$$
Use $\gamma=1/1000$ and $\beta=\gamma/10$.
Where $|U_1|\le Z_1^{-\beta}$ apply (4) to $U_2F$. This costs
$$
  \ll L^{o(1)} Z_1^{-2\beta}\alpha^2
             \left(1+\frac{TR}{X}\frac{Z_1}{\rho}\right)
$$
as required by (1).

If $|U_1|>Z_1^{-\beta}$ and $|U_2|\le Z_2^{-\gamma}$ put
$j=\lceil A/a\rceil$. Insert $1\le Z_1^{2\beta j}|U_1|^{2j}$
and apply (4) to $U_1^{j+1}F$. Now $M=X Z_1^j/Z_2\ge X$.
The cost is
$$
 \ll L^{o(1)} Z_2^{-2\gamma} Z_1^{2\beta j}
                    \alpha^2(1+TR/X),
$$
which suffices since $aj<A+a$.

Let $E$ be the set in the integral with $|U_2|>Z_2^{-\gamma}$.
Then $|E|\le X^{.02}$. Raise $U_2$ to $k=\lfloor L/\ln Z_2\rfloor$.
By unique factorization the squared coefficient sum including $1/n$
is at most $k!(\sum_{Z_2<p\le2Z_2}p^{-2})^k\le X^{-1+1/A+o(1)}$.
The length is at most $X^{1+o(1)}$. The mean value theorem gives
$$
                  |E|\ll X^{.01+1/A+2\gamma+o(1)}.
$$

For any measurable $E'$ of measure at most $X^{.02}$ and diameter
at most $3X^{1.01}$,
$$
             \int_{E'}\left|\sum_P P^{-1-it}\right|^2dt
                    \ll L^3 .                                  \tag{6}
$$
Indeed consider a dyadic interval $n\asymp Y=X^{1/2+o(1)}$.
The map $(a_n)\mapsto\sum a_n n^{-it}/\sqrt Y$ into $L^2(E')$
has squared norm $O(L)$. Its product with its adjoint has kernel
$Y^{-1}\sum n^{i(t'-t)}$. With $v=|t-t'|$ this is
$O((1+v)^{-1}+X^{-.04})$. For $v\le X^{.15}$ compare with the
integral at cost $O((1+v)/Y)$. For $X^{.15}<v\le X^{.8}$
the second derivative bound gives $O(\sqrt v/Y+1/\sqrt v)$.
For larger $v$ the third derivative bound gives
$O(v^{1/6}Y^{-1/2}+v^{-1/6})$.
The integral of the absolute kernel in either variable is $O(L)$,
giving the operator norm bound by the Schur test.
Take $a_n=\sqrt Y/n$ on the desired primes and zero elsewhere.
Summing over $O(L)$ dyadic intervals by Cauchy–Schwarz proves (6).

Write $\psi(e^x)$ by Fourier inversion with frequencies $w$.
Before expanding $\psi$ one can restrict $d\le e^{2R}$.
For $|w|\le T_0/2$ the factor
$\sum_Q Q^{-1-i(t-w)}$ is $O_C(L^{-C})$ on $E$, for every fixed $C$,
by [Teräväinen, Lemma 8](https://arxiv.org/pdf/1510.06005#page=9)
applied to each full dyadic interval. Indeed its scale $Y$ has
$\ln Y\sim L/2$ and $\exp((\ln Y)^{1/3})\le |t-w|\le Y^4$.
For $|w|>T_0/2$ use the trivial bound and the rapid decay of the
Fourier transform. In both ranges the sum on $d$ costs $O(L)$
and (6) applies on $E-w$ to the factor from $P$. The triangle
inequality in $L^2(E)$ therefore gives
$\int_E|F(t)|^2dt\ll_C L^{-C}$. This finishes (5).

## 4. Local counts

In logarithmic coordinates set $\mu=\sum_n(c_n/n)\,\delta_{\ln n}$.
Its Fourier transform with kernel $\exp(-itx)$ is $S(t)$.
Define a continuous comparison measure with density
$$
 g(x)=\sum_{p_1,p_2,P,Q}
   \frac{\psi(e^x/(p_1p_2 N))}{p_1p_2PQ},
$$
where $p_i$ is summed in $U_i$. For $|t|\le T_0$ we have
$|S(t)-\widehat g(t)|\ll e^{-R/3}$. Indeed replacing the sum on
$d$ in (3) by its integral costs $O((1+|t|)PQ/N)$ inside each
term after factoring out $(PQ)^{-s}$. Here $N/(PQ)>e^{R/2}$.
The change of variable $x=\ln(p_1p_2PQd)$ gives the stated transform.
For $\ln X\le x\le\ln(4X)$ we have
$$
                  g(x)\gg_\epsilon \alpha/(\ln L)^2
$$
since $\psi$ equals one there in each term. Also
$|\widehat g(t)|\ll_C(1+|t|)^{-C}$ for every $C$.

Let $w=R/(100X)$ and let $J$ be smooth nonnegative of integral
one supported in $(-1,0)$. Set $J_w(x)=J(x/w)/w$. Plancherel gives
$$
 \int_{\mathbb R}|J_w*\mu-J_w*g|^2\,dx
 \ll \int_{\mathbb R}|\widehat J(wt)|^2|S(t)-\widehat g(t)|^2\,dt
 \ll_\epsilon L^{-c_\epsilon}\alpha^2.
$$
Indeed the part through $T_0$ is negligible. Use (5) through
$1/w$ and then geometrically doubling intervals up to $X^{1.01}$,
with $|\widehat J(wt)|\ll (1+|wt|)^{-2}$. Beyond $X^{1.01}$ use
rapid decay, say power $200$, and $|S(t)|\le S(0)\ll1$.

If $t$ fails (2), then $J_w*\mu$ vanishes throughout
$[\ln t,\ln(t+1))$. Every sampled integer would be strictly above
$t$ and below $(t+1)e^w<t+R/4$. On that interval $J_w*g$ is at
least a constant times $\alpha/(\ln L)^2$.
These disjoint intervals have lengths $\gg1/X$, proving Section 1
after absorbing a power of $\ln L$.

## 5. Paired angles

Keep the [original odd pair and corrected sums](paired-mobius-jump.md#1-results)
with $r=0$ or $r\ge(\ln m)^2$ as there. Assume (1) along with
$$
                        uR^3=o(L^3).
$$
Since $\rho R=o(L)$, we have $R=o(L^{1-\epsilon})$, within the
upper range of that law. Then $p_0=1-O_\epsilon(L^{-c_\epsilon})$ by (2), since the scan
is a consecutive interval of length $\asymp X$ inside $[X,3X]$.
Theorem 2 of the jump law gives
$$
 \Pr\big((B_r-B_R)\bmod1\in U\big)=|U|+o(1)
$$
uniformly over unions of at most $\exp(R^{1/4})$ intervals.
In particular this holds for the error from the original phase
when $r=0$ and $L^{(2+\epsilon)/3}\le R=o(L^{3/4})$.

The same holds with the adaptive intervals of
[Section 8](paired-mobius-jump.md#8-conditional-uniformity-with-one-hidden-cofactor)
if $B/(\rho R)\to\infty$, by (24) there. One can give all but one
of the relevant cofactors.

For **the corrected sums themselves**, suppose
$L^{(2+2\epsilon)/3}\le A=o(L^{3/4})$. Given any prediction $\xi(t)$
and fixed $\delta>0$, the number of integers $a\in[A,2A]$ for which
$B_a(t)-\xi(t)$ has circle discrepancy above $\delta$ is
$$
                    O_\delta(1+L^{2+\epsilon}/A^2).               \tag{7}
$$
This also bounds outer measure for real $a$. By Erdős–Turán some
$1\le v\le C_\delta$ gives correlation $\gg_\delta1$ between
$\exp(2\pi i v B_a)$ and $\exp(2\pi i v\xi)$. At fixed $v$, take
$n$ such parameters spaced by at least $L^{2+\epsilon}/A^2$.
The unit vectors have pairwise inner products $o(1)$ by Section 5.
Rotate them to make their correlations positive. Their sum has
squared norm $\gg_\delta n^2$ and at most $n+o(n^2)$ with uniform
error. Thus $n=O_\delta(1)$, proving (7) by covering with intervals.

With $\xi=0$ this gives equidistribution for almost all such parameters.
Rationality predicts equidistribution in this range too, since it
would force $B_0=0$ at every sufficiently large scale.
