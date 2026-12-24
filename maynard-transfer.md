# Transferring a local event through the Maynard weights

This conditional transfer for the real target in
[growing extra bits](growing-extra-bits.md) uses no
Bombieri–Vinogradov estimate with exponential saving.

## 1. Transfer statement

Write $L=\ln X$. Take $k$ a sufficiently large fixed integer and
consider an admissible tuple of pairwise nonproportional integer forms
$$
       p_i(v)=a_i v+b_i,\qquad 1\le a_i\le X^{.003},
       \quad 0<b_i\le a_i X^{.01},\qquad X\le v<2X.
$$
Assume the prime divisors of each $a_i$ are the same set $\mathcal W$,
and all $p_i$ are units at these primes. This holds when the common
modulus contains each multiplier prime to one power higher than its
maximum exponent and the required extra lifts have been made.

Assume [Maynard's Hypothesis 1](https://arxiv.org/pdf/1405.2593#page=2)
with all integers, all primes, his $B=1$, $\theta=.002$,
coefficient exponent $2$, and
$$
      \frac{\varphi(a_i)}{a_i}\#\{v:p_i(v)\text{ prime}\}
                                    \ge X/(2L)\qquad(1\le i\le k).
$$
For each fixed positive integer $E$ also assume
$$
 \sum_{1<f\mid a_i E}\ \sum_{\chi\bmod f}^{*}|\mathcal P_i(\chi)|=o(1),
 \qquad \mathcal P_i(\chi)=\frac{L}{a_iX}
    \sum_{\substack{p\in[a_iX+b_i,2a_iX+b_i)\\p\text{ prime}}}\chi(p),
                                                               \tag{1}
$$
where the star means primitive characters. For polylogarithmic
coefficients these inputs follow from Bombieri–Vinogradov and
Siegel–Walfisz as in [the rough prime sample](scales-and-depths.md#3-sampling-prime-hits).

Fix positive constants $C_1,C_2,C_3$, and put
$$
      T=c\sqrt L,\qquad Y=e^{C_2T},\qquad J=\lceil C_1T\rceil.
$$
At each prime $\ell\le Y$ outside $\mathcal W$ use a uniform residue
$v\bmod\ell$, independently. Condition on avoiding all $k$ form roots
at every such prime. Denote this conditional product expectation by
$\mathbb E_*$, and the indicator of avoidance by $I$. A local function
$0\le F\le1$ on these allowed residues may read

* the full residue at each $\ell\le4(J+k+1)$,
* the hit, if any, out of at most $J$ specified classes at each
  remaining prime.

For each $i$ use multiplicative characters $\chi$ on the product of
unit groups at the model primes, applied to $p_i(v)$. Suppose
$$
 \mu=\mathbb E_* F\gg e^{-C_3 T},\qquad
 |\mathbb E_* F\chi(p_i(v))|\le\mu\big(\varepsilon(P^+(f))+o(1)\big),
                                                               \tag{2}
$$
uniformly for $1<f=\operatorname{cond}(\chi)\le X^{.002}$.
Here $P^+(f)$ is the largest prime factor and $\varepsilon(u)\to0$.

**Conclusion.** For $c>0$ sufficiently small in terms of the fixed
constants and $k$, there are $\gg\mu X/L^k$ values of $v$ with
$F(v)>0$, at least two prime hits, and every $p_i(v)$ free of prime
divisors below $X^\rho$ for some fixed $\rho>0$. In particular this
supports fixed-dimensional boxes of side $e^{-c\sqrt L}$ when (2)
holds with the corresponding volume.

## 2. The positive sum and its expansion

Use [Maynard, Proposition 6.1 and (6.2)–(6.11)](https://arxiv.org/pdf/1405.2593#page=7),
with $R=X^{\theta/3}$, $m=1$, fixed sufficiently large $k$, and
$\rho$ sufficiently small as there. For the nonnegative weights $w_v$
of that proof write
$$
  W_0=\sum_v w_v,\qquad
  Z(v)=\sum_{i=1}^k1_{\mathbb P}(p_i(v))-1
                - k\sum_{i=1}^k\sum_{p<X^\rho,\ p\mid p_i(v)}1.
$$
Then
$$
       W_0\gg XL^k,\qquad \sum_v w_v Z(v)\gg W_0.
$$
Indeed the factor $J_k/I_k\gg(\ln k)/k$ there gives a fixed
positive margin by the density assumption. A positive summand
requires two hits and the stated roughness, and on these points
$w_v\ll_k L^{2k}$ by (6.3).

Put $H=I(F-\mu)$, with zero off the allowed set. The observable
$\mu+H$ lies in $[0,1]$ and equals $F$ at every positive summand.
It suffices to show
$$
                    \sum_v w_v Z(v) H(v)=o(\mu W_0).           \tag{3}
$$
We will also use the same estimates with the local test $I$ alone.

The weights are the squared divisor sum in
[Maynard, (7.6)–(7.11) and the coefficient estimate on page 19](https://arxiv.org/pdf/1405.2593#page=13).
Each divisor tuple has squarefree product at most $R$ and coefficient
$\ll_k L^{O_k(1)}$. The cutoff there excluding form divisors through $2k^2$ is automatic on $I$ for large $X$. After imposing $I$, only products of primes
$>Y$ outside $\mathcal W$ can remain. Each consistent divisor
condition gives a single class $v=u\bmod D$, where $D$ is the least
common multiple of the two products. On the support of $I$,
$$
  w_v=\sum_{D,u} c(D,u)1_{v=u\bmod D},\qquad
  D\le R^2,\qquad
  \sum_u|c(D,u)|\ll_k L^{O_k(1)} C_k^{\omega(D)}.              \tag{4}
$$
The last bound follows by assigning each prime to at most one index
in each of the two tuples. In particular for fixed squarefree $d$
$$
 \sum_{D:\,d\mid D}\sum_u\frac{|c(D,u)|}{\varphi(D)}
      \ll L^{O_k(1)}d^{-1/2}.                                 \tag{5}
$$
Use the Euler product and $C_k^{\omega(d)}/\varphi(d)\ll_k d^{-1/2}$.

## 3. Approximation of local records

For $H$ or $I$, use the polynomial approximation in
[prime transfer, Section 2](prime-transfer.md#2-a-comparison-by-maximum-fourier-coefficient).
There are polynomials $P,E$ in residue indicators with
$$
          |H-P|\le E,\qquad E\ge0,\qquad \mathbb E E\ll e^{-A T},
$$
and likewise for $I$, taking $A>C_3+1$ fixed. The same construction
works in either of the following two models before conditioning on $I$.

* All residues of $v$ at the model primes are uniform.
* All unit residues of $p_i(v)$ are uniform at the model primes
  for some chosen $i$. These determine $v$ since the slopes
  are invertible there.

Indeed use the full small-prime residues, together with at most
$J+k$ specified hits at each larger prime, each of probability
at most $1/(\ell-1)$. The same bandwise truncation and Bonferroni
error proof applies. Each expanded term is supported on a modulus
at most $\exp(O_{A,C_1,C_2,k}(T^2))\le X^{.002}$ on decreasing $c$.
In particular the additive or multiplicative Fourier expansion
as appropriate involves at most $O(X^{.004})$ characters, since
each conductor $q$ gives at most $q$ characters. Each coefficient
differs from the exact one by $O(e^{-A T})$ for $P$, and has that
same bound in absolute value for $E$.

In the first model $H$ has mean zero. On any progression class
modulo $d$ coprime to the model primes its sum over $v$ is
$$
                      O\big(e^{-AT}X/d+X^{.006}\big).            \tag{6}
$$
Each nonconstant additive character of conductor $q$ contributes
$O(q)$ by complete periods, and coefficients are bounded. This
applies also to $E$. Applying (6) to (4) bounds the integer term
in (3) by $o(\mu W_0)$. For the small-prime penalty, terms with
$p\le Y$ vanish on $I$. Each remaining prime adds at most one
class modulo $[D,p]$ for each summand. Summing the main error
uses (5) at $d=1$ and $\sum_{p<X^\rho}1/p+\omega(D)\ll L$.
The rounding errors cost at most
$X^{.006+\rho}R^2 L^{O_k(1)}=o(\mu W_0)$, as $\rho<\theta/10$.

## 4. Summable twists

Uniformly in our intervals,
$$
              \sum_{f\le X^{.01}}\sum_{\chi\bmod f}^{*}
                       |\mathcal P_i(\chi)|\ll1.                \tag{7}
$$
Use the first estimate of
[the sharp interval calculation, (4)](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid)
with $x=X$ there. That bound applies without any exclusions
on conductors. Restoring the ordinary integral at conductor one
costs $O(1)$ after normalization.

## 5. Factoring out the Maynard divisors

Fix a form $p_i(v)=av+b$. In the second model of Section 3 let
$\pi_i$ be the probability of $I=1$, so
$$
   \pi_i=\prod_{\ell\text{ in the model}}
      \frac{\ell-\nu(\ell)}{\ell-1},\qquad
      \nu(\ell)=\#\{\text{distinct form roots modulo }\ell\}.
$$
Conditioning on $I=1$ gives exactly $\mathbb E_*$. Write
$\widehat G(\chi)=\mathbb E[G\overline{\chi(p_i(v))}]$ in this
second model for $G=I,H$, with $\lambda=1,\mu$ respectively.
The constant coefficients are $\pi_i,0$, respectively. All
coefficients are $O(\lambda\pi_i)$, and the nonconstant ones satisfy
$$
   |\widehat G(\chi)|\ll\lambda\pi_i
         \big(\varepsilon(P^+(f))+O_k(1/P^+(f))+o(1)\big),
                    \qquad f=\operatorname{cond}(\chi)\le X^{.002}.
                                                               \tag{8}
$$
For $I$ alone sum by complement on a nontrivial prime component
of largest modulus $\ell$, excluding at most $k-1$ of the units.
For $H$ use this and (2).

Let $S_i(G)=\sum_v w_v1_{\mathbb P}(p_i(v))G(v)$. In (4)
retain only classes with $(au+b,D)=1$, since primes in the image
exceed $D$. At such a class the prime is restricted to $b\bmod a$
and $au+b\bmod D$. Expand each condition by characters, calling
the two characters $\xi\bmod a$ and $\zeta\bmod D$ respectively.
Let $\chi$ run over model characters of conductor $\le X^{.002}$.
Then
$$
 \frac{L\varphi(a)}{aX}S_i(G)=
 \sum_{D,u}'\frac{c(D,u)}{\varphi(D)}
 \sum_{\xi,\zeta,\chi}
    \overline{\xi(b)\zeta(au+b)}
        \widehat G(\chi)\mathcal P_i(\xi\zeta\chi)
           +O(e^{-AT}L^{O_k(1)}).                              \tag{9}
$$
Here and below use primitive representatives. For fixed $D$
the three character moduli have disjoint prime factors.
The products therefore have distinct primitive representatives of
conductor at most $aR^2X^{.002}<X^{.01}$. All sampled primes exceed
the primes of the moduli. Thus replacing $G$ by its polynomial,
then replacing its coefficients by the true coefficients including
zeros of the polynomial, costs the displayed error by (7), (5)
and Section 3. For the pointwise error use the polynomial $E$ on
each class with absolute outer coefficients.

The terms with $\zeta$ nonprincipal are
$O(\lambda\pi_i L^{O_k(1)}Y^{-1/2})$. Indeed for a given primitive
product character its component conductor $d$ outside the model
and $a$ is determined. It must divide $D$ and is greater than $Y$.
Now sum (5) over multiples of $d$, and use (7) and the trivial
coefficient bound. There is **no** such divisor saving for principal
$\zeta$. Instead its contribution is exactly
$$
    \Gamma_i\sum_{\xi,\chi}
       \overline{\xi(b)}\widehat G(\chi)\mathcal P_i(\xi\chi),
 \qquad
    \Gamma_i=\sum_{D,u}' c(D,u)/\varphi(D).                      \tag{10}
$$
This retains the signs of the Maynard coefficients.

In the inner sum of (10), the contribution from nonprincipal
$\chi$ is $o(\lambda\pi_i)$. For $P^+(f)>U$ use (7) and (8).
For $P^+(f)\le U$ use (1) with $E$ the product of primes through
$U$, since the model modulus is squarefree. First take $X$ large,
then $U$ large. For principal $\chi$ the sum over $\xi$ is the
constant coefficient times
$$
        \frac{L\varphi(a)}{aX}\#\{v:p_i(v)\text{ prime}\}\ge1/2.
$$
In particular this term is zero for $H$.

To control $\Gamma_i$, use (9) first for $I$. Since
$0\le S_i(I)\le W_0$, the last lower bound and (10) imply
$$
                \frac{aX}{L\varphi(a)}|\Gamma_i|\pi_i\ll W_0.
$$
Indeed the two absolute errors of (9) and the nonprincipal
$\zeta$ terms cost $o(W_0)$ after restoring the scale, by
$a/\varphi(a)\ll L$, $W_0\gg XL^k$. Applying the same argument
for $H$, those errors cost $o(\mu W_0)$ since $A>C_3+1$.
Equation (10) now gives $S_i(H)=o(\mu W_0)$, proving (3).
Thus $\sum_v w_v Z(v)(\mu+H)\gg\mu W_0$. Keeping positive
summands and using their pointwise bound proves the conclusion.
