# A continued fraction test from a square of Möbius coefficients

A finite double sum of weight-two Eisenstein values gives
a continued fraction criterion for Erdős #249.
Its coefficients are products of two Möbius signs. If the
totient series were rational, **each sufficiently large square**
would have an exceptional continued fraction convergent.
The following partial quotient would have order at least
$2^{(.143+o(1))Y^2}$ for a square of side $Y$.

The main result is [Section 4](#4-one-convergent-in-a-specified-range).
Irrationality is equivalent to the existence, at unbounded $Y$,
of just one convergent denominator between $2^{Y^2/2-2Y}$
and $2^{Y^2/2+2Y}$. There is no sign, congruence or divisibility
restriction on that denominator.

The individual numbers are transcendental. This says nothing
by itself about their partial quotients. We give a test equivalent
to irrationality, a simpler sufficient condition involving only
partial quotients, and an obstruction to using only the changes
from one square to the next.

## 1. Completing the square

Write
$$
 S=\sum_{n\ge1}\frac{\varphi(n)}{2^n},\qquad
 R_j=\sum_{n\ge1}n\,2^{-jn}=\frac{2^j}{(2^j-1)^2},\qquad
 C_j=\sum_{n\ge1}\sigma_1(n)2^{-jn}
                    =\frac{1-E_2(2^{-j})}{24}.
$$
Here $E_2$ takes the Fourier variable, and $\sigma_1(n)$
is the sum of the positive divisors. Let $\mu$ be the Möbius
function. For integers $Y\ge1$ put
$$
 U_Y=\sum_{d\le Y}\mu(d) R_d,\qquad
 V_Y=\sum_{d,e\le Y}\mu(d)\mu(e)C_{de}.
$$
The key identity is
$$
        S=2U_Y-V_Y+E_Y,\qquad
        E_Y=\sum_{d,e>Y}\mu(d)\mu(e)C_{de}.                    \tag{1}
$$
Indeed $C_j=\sum_{k\ge1}R_{jk}$, so
$\sum_{e\ge1}\mu(e)C_{de}=R_d$. Also
$\sum_d\mu(d)R_d=S$ by $\varphi(n)=n\sum_{d\mid n}\mu(d)/d$.
The two strips with at least one coordinate at most $Y$
contribute $2U_Y-V_Y$ by inclusion-exclusion. Absolute convergence
follows from $C_j\ll2^{-j}$.

Let $s$ be the least squarefree integer greater than $Y$.
The corner $(s,s)$ contributes $C_{s^2}$ with positive sign.
The sum of absolute values of all other terms is
$O(2^{-s^2-s})$, since $de\ge s^2+s(d-s+e-s)$ on this tail.
Thus
$$
                   E_Y=2^{-s^2}(1+O(2^{-s})).                 \tag{2}
$$
In particular the omitted part is positive for large $Y$,
and $E_Y\le 2^{1-(Y+1)^2}$. The factor $2$ on $U_Y$ in (1)
is essential for the quadratic exponent in the error.

## 2. A common denominator below the square-root threshold

Write $\Phi_j$ for the cyclotomic polynomial and set
$$
 D_Y=\prod_{\substack{j\le Y\\j\ {\rm squarefree}}}
                            \Phi_j(2)^2,\qquad
 C=\prod_p(1-2/p^2+1/p^3).
$$
Then $D_Y U_Y$ is integral since all divisors of a squarefree
$d$ are squarefree. Also $D_Y\mid D_{Y+1}$ and
$$
 \log_2 D_Y=(C+o(1))Y^2,\qquad C<.4285 .                       \tag{3}
$$
The upper bound follows already by multiplying the factors
through $p=2000$ (the verifier checks this with integers).
Even the factors through seven suffice for $C<1/2$.

Here are details of the asymptotic. Taking logs of the
cyclotomic product formula gives
$\log_2\Phi_j(2)=\varphi(j)+O(1)$ uniformly, since
$\sum_{n\ge1}|\log_2(1-2^{-n})|<\infty$.
The multiplicative function $f(j)=\mu(j)^2\varphi(j)/j$
has mean $C$. Indeed $g=\mu*f$ for Dirichlet convolution
has values $-1/p,-1+1/p,0,\ldots$ on successive positive
powers of $p$. Thus $\sum|g(d)|/d<\infty$ and the mean follows
by summing $f(j)=\sum_{d\mid j}g(d)$, with Euler factors
$1-2/p^2+1/p^3$. Partial summation proves (3).
We also have $\log_2(D_{Y+1}/D_Y)\le2Y+O(1)$.

Using the product of the separate denominators $(2^d-1)^2$
instead would cost $(6/\pi^2+o(1))Y^2$ bits and would lose
the strict inequality with $1/2$.

## 3. Two tests

Put $M_Y=Y!\,D_Y$. The factorial absorbs every fixed denominator,
including its power of two. Write $\|x\|$ for distance to the
nearest integer.

**Equivalence.** The series $S$ is irrational if and only if
$$
                 \|M_Y V_Y\|>2^{-3Y}                           \tag{4}
$$
at unbounded integers $Y$. In fact if $S$ is rational, eventually
the centered residue of $M_YV_Y$ is positive and equals $M_Y E_Y$.

To prove this, (1) gives $M_Y V_Y\equiv M_Y(E_Y-S)\pmod1$,
and $M_Y E_Y\le2^{-(1-C-o(1))Y^2}$ by (2) and (3). This proves
the rational case. If (4) fails eventually, let $b_Y$ be the
nearest integer to $M_Y S$. Then
$$
       |M_Y S-b_Y|\le2^{1-3Y},\qquad
       M_{Y+1}/M_Y\in\mathbb N,\qquad
       M_{Y+1}/M_Y\le 2^{2Y+O(\log Y)} .
$$
Hence $b_{Y+1}=(M_{Y+1}/M_Y)b_Y$ eventually by integrality,
giving $S=b_Y/M_Y$ for every sufficiently large $Y$.

**Continued fraction consequence.** If $S$ is rational,
for every large $Y$ there is a convergent $a/b$ to $V_Y$
in lowest terms with
$$
 \begin{gathered}
       b\mid M_Y,\qquad
       0<V_Y-a/b\le 2^{1-(Y+1)^2},\\
       \text{next partial quotient}\ \ge
                          2^{(1-2C-o(1))Y^2}.                 \tag{5}
 \end{gathered}
$$
Indeed $a/b=2U_Y-S$ has the given denominator and error.
Since $b\le2^{(C+o(1))Y^2}$, the error is below $1/(2b^2)$
eventually, making $a/b$ a convergent by Legendre's criterion.
If $A$ is its next partial quotient the error exceeds
$1/((A+2)b^2)$ by the continued fraction formula, proving (5).

Consequently it suffices for irrationality to show, at
unbounded $Y$, that **all** convergents of $V_Y$ of denominator
at most $M_Y$ have next partial quotient below $2^{.143Y^2}$.
This sufficient condition has no divisibility or sign test.
Keeping both of the first two conditions of (5) instead gives
an equivalence since eventual existence implies eventual
failure of (4). We do not know either unbounded violation.

## 4. One convergent in a specified range

**Theorem.** The following are equivalent.

1. $S$ is irrational.
2. For unbounded integers $Y$ the regular continued fraction of
   $V_Y$ has a convergent whose denominator $b$ satisfies
   $$
                   2^{Y^2/2-2Y}\le b\le 2^{Y^2/2+2Y}.         \tag{6}
   $$

More generally replace $Y^2/2\pm 2Y$ by $\lambda Y^2\pm cY$
for any fixed $C<\lambda\le1/2$ and $c>1+\lambda$.

If $S$ is rational, the convergent in (5) has denominator
at most $2^{(C+o(1))Y^2}$. Its successor has denominator
at least $2^{(1-C-o(1))Y^2}$ by (2) and the lower bound
$1/(b(b+b_{\rm next}))$ on the error of a convergent.
This gap precludes (6) and its variants.

For the converse suppose $C<\lambda\le 1/2$.
Write $l_Y=2^{\lambda Y^2-cY}$ and $u_Y=2^{\lambda Y^2+cY}$.
If the range is empty of denominators at every sufficiently
large $Y$, take the last convergent $a_Y/b_Y$ before the range.
Then
$$
       b_Y<l_Y,\qquad
       |V_Y-a_Y/b_Y|<1/(b_Y u_Y).
$$
Compare it with the corresponding convergent at $Y+1$.
The number
$$
       Z=\frac{a_{Y+1}}{b_{Y+1}}-\frac{a_Y}{b_Y}
                                   -2\mu(Y+1)R_{Y+1}
$$
is rational with denominator dividing
$b_Y b_{Y+1}(2^{Y+1}-1)^2$. By (1) and (2) its absolute
value times this denominator bound is at most
$$
 2^{2Y+2}
 \left(\frac{l_{Y+1}}{u_Y}+\frac{l_Y}{u_{Y+1}}
                    +O(l_Y l_{Y+1}2^{-(Y+1)^2})\right)=o(1).
$$
For the first term the exponent is $(2+2\lambda-2c)Y+O(1)$,
negative with a fixed margin. The second is smaller. The
third has negative quadratic coefficient if $\lambda<1/2$
and exponent $(1-2c)Y+O(1)$ at $\lambda=1/2$.
Thus $Z=0$ eventually. It follows that $2U_Y-a_Y/b_Y$
is eventually a single rational number. Its limit is $S$.

The restriction $\lambda\le1/2$ in this direction is due to
the last error term. The proof uses no lower bound for $b_Y$.
The small denominator of the **difference** of the two rational
parts is what allows this.

## 5. Each finite square is transcendental

Here is one way to check that the continued fractions are
infinite. The classical weight-two combination
$E_2(q)-k E_2(q^k)$ is a holomorphic modular form of level
$\Gamma_0(k)$, and full-level holomorphic modular forms are
polynomials in $E_4,E_6$ (see [Appendix B on modular forms](https://d-nb.info/1189503689/34#page=38)).
Each such combination is algebraic over $\mathbb Q(E_4,E_6)$
as a function. Indeed form the monic polynomial whose roots
are its weight-two translates for representatives of the
finite left coset space $\Gamma_0(k)\backslash{\rm SL}_2(\mathbb Z)$.
The coefficients are full-level holomorphic forms, so this
first gives a relation over $\mathbb C[E_4,E_6]$.
All series in the resulting polynomial relation have rational
Fourier coefficients. The corresponding homogeneous linear
system in the finitely many polynomial coefficients has the
same rank over $\mathbb Q$ and $\mathbb C$, by taking a row
basis. We may thus take a nonzero rational relation.

At $q=1/2$, [Nesterenko's theorem](https://m.mathnet.ru/links/0504be909f78f3883c9e636ef898656e/sm158_eng.pdf#page=2)
gives algebraic independence of $E_2,E_4,E_6$. Thus the
relation remains nontrivial on specialization, and
$$
 V_Y=-\frac{1}{24}\left(\sum_{d\le Y}\frac{\mu(d)}d\right)^2
          E_2(1/2)+\xi_Y
$$
where $\xi_Y$ is algebraic over
$\mathbb Q(E_4(1/2),E_6(1/2))$. The rational sum in parentheses
is nonzero. For $Y\ge2$ take a prime $Y/2<p\le Y$ by Bertrand's
postulate. Only its own summand has denominator divisible by
$p$. The case $Y=1$ is immediate. This proves transcendence
of $V_Y$ even over that two-generator field.

## 6. A limitation of successive differences

For $Y+1$ squarefree, (1) unconditionally implies
$$
 V_{Y+1}-V_Y=2\mu(Y+1)R_{Y+1}+E_{Y+1}-E_Y .
$$
The rational on the right has denominator at most $2^{2Y+2}$,
while the nonzero error has absolute size
$(1+o(1))2^{-(Y+1)^2}$. In particular the differences
already admit enormous following partial quotients independently
of rationality. For $Y+1$ nonsquarefree there is no change.
The relevant quantity in (5) is the full square at each scale.

## 7. The predicted denominator has a definite size

In fact, under rationality the denominator and next partial
quotient in (5) have logarithms to base two
$$
                (C+o(1))Y^2,\qquad (1-2C+o(1))Y^2
$$
respectively. This follows from a denominator bound for $U_Y$
that does not use $S$. Write $\operatorname{den}$ for the
positive reduced denominator. Then
$$
      0\le\log_2\frac{D_Y}{\operatorname{den}(U_Y)}
                                        \ll Y\ln(2Y).           \tag{7}
$$

Here are details controlling cancellation. For an odd prime $p$
with $d$ the order of two modulo $p$, put $v=v_p(2^d-1)$. Its contribution
to $\Phi_d(2)$ has valuation $v$. The only other cyclotomic
factors containing $p$ are at indices $dp^i$, $i\ge1$, each
with valuation one. Indeed $v_p(2^{dm}-1)=v+v_p(m)$ by the
binomial theorem, and summing these claimed valuations over
divisors of $dm$ gives exactly that value. Inside the squarefree
indices the cost of all such extra contributions to $\log D_Y$
is $O(Y\ln(2Y))$, since the extra prime must divide the index.
All indices through $\sqrt Y$ together cost $O(Y)$.

For a squarefree $d>\sqrt Y$ let $K=\lfloor Y/d\rfloor$.
For each prime $p$ of order $d$, we have $p>d>K$.
Only multiples of $d$ in $U_Y$ have denominators divisible
by $p$. Their total divided by $\mu(d)R_d$ is congruent
modulo $p^v$ to
$$
             B_d=\sum_{\substack{k\le K\\(k,d)=1}}\mu(k)/k^2.
$$
Indeed the ratio $R_{dk}/R_d$ equals
$2^{(k-1)d}/(1+2^d+\cdots+2^{(k-1)d})^2$, congruent to
$1/k^2$ with unit denominator. Also $B_d>0$ since
$\sum_{k\ge2}k^{-2}<1$. Its numerator in lowest terms
has logarithm $O(K)$, by clearing the square of the least
common multiple through $K$ and using the Chebyshev bound.

If $v_p(B_d)<v$, the actual denominator retains exactly
$2v-v_p(B_d)$ factors of $p$. Otherwise the loss is at
most $2v\le2v_p(B_d)$. Thus the total bit loss for all primes
of this order is $O(K)$. Summing $O(Y/d)$ proves (7).

Multiplication by two and subtraction of a fixed rational
change the log denominator by $O(1)$. Hence (7) gives the
first asserted asymptotic for $2U_Y-S$ when $S$ is rational.
Squarefree integers have positive asymptotic density, so
$s=(1+o(1))Y$ in (2). For example count them using
$\mu(n)^2=\sum_{d^2\mid n}\mu(d)$ and sum up to $Y$, obtaining
$Y/\zeta(2)+O(\sqrt Y)$. The two inequalities for the error
in terms of the next partial quotient $A$ bound
$1/(b^2 E_Y)$ between $A$ and $A+2$. This gives the second
asymptotic.

## 8. Finite checks on the full squares

The [verifier](experiments/mobius_square.py) uses integer
intervals. At each side length it truncates the Fourier
series of $V_Y$ at $N=2Y^2+512$, with error at most
$Y^2(N^2+4N+6)2^{-N}$ by $\sigma_1(m)\le m^2$.
Both rational endpoints give the same continued fraction
until the denominator has crossed both the interval (6)
and $M_Y$. The program counts convergents in (6), checks
(4), and bounds the next partial quotients for denominators
through $M_Y$.

| $Y$ | Convergents in (6) | Largest next quotient through $M_Y$ | Lower bound for $\|M_Y V_Y\|$ |
| ---: | ---: | ---: | ---: |
| 32 | 63 | 1181 | .417607 |
| 48 | 107 | 4831 | .013002 |
| 64 | 145 | 504 | .380221 |
| 80 | 171 | 19413 | .456049 |
| 96 | 212 | 2994 | .137421 |
| 128 | 317 | 25747 | .127974 |
| 160 | 380 | 11740 | .226668 |
| 192 | 437 | 63489 | .487986 |
| 256 | 597 | 138705 | .202084 |

The counts address nine individual squares. We still need
to prove nonemptiness of (6) for unbounded $Y$.
