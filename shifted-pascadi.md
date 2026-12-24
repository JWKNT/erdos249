# A fixed-shift improvement via three factors

Take **fixed** positive integers $a,b$ and a **fixed** nonzero
integer $h$. Use the diagonal of [shifted ratios](shifted-ratios.md)
and put $L=\ln X$, $B=\ln L$, $H=L\ln B/B$. The number of
nondiagonal solutions of
$$
         a\varphi(n)=b\varphi(n+h),\qquad X\le n\le2X,
$$
is at most
$$
                       X\exp(-(13/8-o(1))H).                    \tag{1}
$$
This applies to all solutions at the unit shift for $a=b$,
and to the exceptional hits outside the four-prime family in
the two separate cancellations at gap two. The latter follows
by applying (1) twice as in the
[gap-two application](shifted-ratios.md#6-application-to-gap-two).

This supplements the [uniform large sieve argument](shifted-large-sieve.md).
We can require a divisor of $n+h$ close to $X^{5/8}$ by
[Pascadi, Proposition 6.3 and (6.8)–(6.9)](https://arxiv.org/pdf/2505.00653#page=37).
We use this proposition as a black box. Its implied constant
may depend on the numerator of the target residue, here $-h$.

## 1. Eligibility and boxes

Take $T>0$ arbitrarily small, $T<10^{-4}$. Set
$$
 \epsilon=T^2,\quad y=L^{1+\epsilon},\quad
 N=\lceil4H/B\rceil,\quad
 \sigma=\frac{(1-\epsilon)\ln B}{(1+\epsilon)B}.
$$
Use eligibility as in
[Sections 1–2 of the uniform argument](shifted-large-sieve.md#1-the-part-supported-on-primes-above-a-logarithmic-cutoff)
with this slightly increased $N$. Thus $m\le3X$ is eligible
when $\omega(m)\le N$ and $\varphi(m)_{>y}\le X^\epsilon$.
The change to $N$ makes the first exceptional count
$X\exp(-(2-o(1))H)$ by the same $z=\sqrt L$ calculation.
It leaves $N\ln(CL)=o(L)$ for any fixed $C>0$ and
$N=O(H/B)$ with $\ln N=B+o(B)$. Thus the assignment estimate
for the large part of the common totient and the factorial
moment estimate are unchanged. Outside the first exceptional
set and sets of size $O(X^{1-c_T})$ with $c_T>0$, we may
therefore suppose both integers are eligible, all their prime
factors are at most $X^T$, and the part of $n+h$ on primes
dividing $h$ is at most $X^{2T}$.

In particular every divisor of either integer is eligible. Write
$\lambda(A)=\ln A/L$. For the eligible set $\mathcal E(A)$ in
$(A,1.1A]$ we retain the bound
$$
             |\mathcal E(A)|
             \le A\exp(-(\lambda(A)-4\epsilon-o(1))H)          \tag{2}
$$
from the uniform argument, also valid with this endpoint
convention by the same moment estimate.

Put
$$
  \xi=100T,\quad
  \mu=3/8+\xi,\quad \nu=1/4-\xi,\quad
  \ell_0=3/8,\quad \rho=5/8-3\xi/2 .
$$
Take $d\mid n+h$, $(d,h)=1$, and factor $n=u v w j l$ so that
$$
 \begin{gathered}
 X^\rho\le d\le X^{\rho+T},\qquad X^T\le u,v\le X^{2T},\qquad
 X^\mu\le uvw\le X^{\mu+T},\\
 X^\nu\le j\le X^{\nu+T},\qquad
 X^{\ell_0-2T}\le l\le2X^{\ell_0}.
 \end{gathered}                                                   \tag{3}
$$
Multiply prime factors, allowing repetitions, up to each threshold
on the left. For $n$ take $u,v$ first, then complete $uvw$,
take $j$, and use the rest for $l$.

Use intervals $(A,1.1A]$ with lower ends $U,V,W,J,K,R$ for
$u,v,w,j,l,d$ respectively. There are $O(L^6)$ boxes meeting
(3). For each such box count all choices of the six eligible
variables with $(d,h)=1$ and $uvwj l\equiv-h\bmod d$.
All other restrictions can be dropped.

## 2. The distribution estimate

Put $M=UVW$, $x=MJK\asymp X$. Every possible $m=uvw$ lies
in $(M,2M]$ since $1.1^3<2$. Use coefficients
$$
  \alpha_m=\#\{(u,v,w)\in\mathcal E(U)\times\mathcal E(V)
                       \times\mathcal E(W):uvw=m\},
  \qquad \beta_j=\mathbf1_{\mathcal E(J)}(j),\qquad
  \gamma_l=\mathbf1_{\mathcal E(K)}(l).
$$
In particular the entire product of the first three sets
contributes, with no extra truncation of $uvw$. The coefficients
$\alpha_m$ are at most $X^{o(1)}$ by the divisor bound.

Take $\kappa=T/100$, with $T$ small enough for Pascadi's
proposition, and $\theta=7/32$. We need
$$
 \begin{gathered}
 x^\kappa\le J,\quad JK\le x^{2/3-5\kappa},\quad
 K\le x^{-\kappa}M,\quad M\le R\le x^{-\kappa}JK,\\
 J^2K^3\le x^{1-\kappa}R,\qquad
 J^{7-4\theta} K^{4-\theta}
                   \le x^{2-2\theta-\kappa} R^{2+\theta}.       \tag{4}
 \end{gathered}
$$
Indeed the base-$x$ logarithms of $M,J,K,R$ are within
$3T$ of $\mu,\nu,\ell_0,\rho$ for all sufficiently large
$X$. At the target exponents with $\kappa=0$ the margins in
order are
$$
 \nu,\quad 1/24+\xi,\quad \xi,\quad
 1/4-5\xi/2,\quad \xi/2,\quad \xi/2,\quad
 (4-11\theta/2)\xi.
$$
Every margin is at least $50T$, and perturbing the exponents
and inserting $\kappa$ costs less than $40T$ in each inequality.

Apply Proposition 6.3 with parameters
$(M,J,K,R)$ and $(a_1,a_2)=(-h,1)$. The latter are coprime
and satisfy $|a_1a_2|\le x^\delta$ eventually for its fixed
$\delta>0$. Divide the first coefficients by a common
$X^{o(1)}$ bound and rescale afterwards. The proposition sums
absolute errors over the moduli $R<d\le2R$ coprime to $h$,
so we can restrict freely to our eligible moduli in $(R,1.1R]$.
It follows that our count in this box equals
$$
 \sum_{\substack{d\in\mathcal E(R)\\(d,h)=1}}
 \frac1{\varphi(d)}
 \sum_{\substack{q\mid d\\q\le x^\kappa}}
 \sum_{\chi\bmod q}^{*}
   \overline{\chi(-h)}
     \prod_{A\in(U,V,W,J,K)}
       \left(\sum_{\substack{r\in\mathcal E(A)\\(r,d)=1}}
                                         \chi(r)\right)          \tag{5}
$$
up to $O_{T,h}(X^{1-\delta+o(1)})$. Here the product uses
all five slots, including any repeated lengths, and the
star selects primitive characters, including conductor one.
The unit conditions inherited from modulus $d$ are retained.

## 3. The small conductors

Group (5) into dyadic ranges $Q\le q<2Q$ with $Q\le x^\kappa$.
We use [the character estimate (6)](shifted-large-sieve.md#3-character-estimate)
with the two variables $u,v$, coefficients bounded by one
and $D=R$. The same upper bound applies to the last incomplete
dyadic range by taking absolute values. The remaining three
factors of (5) cost at most
$$
 R_0=WJK\exp(-(1-4T-12\epsilon-o(1))H)
$$
by (2) since $UVWJK\asymp X$ and $U,V\le X^{2T}$.

For the Möbius inversion in that estimate the relevant products
are $qt$, where $t$ is the least common multiple of two indices
at most $4U,4V$ respectively. Thus $qt\le X^{5T}$.
For every eligible $d$ divisible by $qt$, the integer $d/(qt)$
is eligible. Since $R/(qt)\ge X^{\rho-6T}$ eventually, (2)
gives the needed estimate
$$
 \#\{d\in\mathcal E(R):qt\mid d\}
 \le\frac R{qt}F_0,\qquad
 F_0=\exp(-(\rho-6T-4\epsilon-o(1))H).
$$
The parenthetical factor in the character estimate is bounded
as $U,V\gg X^T$ and $Q\le x^\kappa$. Each conductor range
therefore contributes at most
$$
 \ll L^5 UV R_0 F_0
    \ll X\exp(-(1+\rho-10T-16\epsilon-o(1))H).
$$
Summing over ranges and boxes loses $\exp(o(H))$. We have
$1+\rho=13/8-150T$, so taking $T$ arbitrarily small proves
(1). All power savings are used with $T$ fixed.
