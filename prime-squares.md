# Lifting quadratic projections and sharing a denominator

Use $a_n=\varphi(n)/2$, $F_j(y)=\sum_n y_n a_{n+j}$ and
$W_{h,t}=\sum_{h<j\le t}2^{t-j}F_j(y)$ as in
[the quadratic-residue argument](quadratic-residues.md).
Write $L=\ln Y$, $l=\ln L$, $v=\ln l$. Fix $0\le\beta<1$ and set

$$
 u=(1-\beta)l,\qquad
 R=R(u)=\max\left\{r:\sum_{s=1}^r\ln p_s\le u\right\},\qquad
 \theta=\frac{\ln(4/3)}{\ln 2},
$$

where $p_1,p_2,\ldots$ are the odd primes in order. For any fixed
$0<c<(\ln 2)/(2\theta)$ take

$$
 d(Y)=\left\lfloor 2^{R/2}\exp\left(\frac{c\,u^\theta}{(\ln u)^2}\right)\right\rfloor .
 \tag{1}
$$

**Interpolation.** Allow arbitrary sets of distinct integer shifts in
$[0,Y]$ covered by an arithmetic progression of length $d(Y)+1$ and
any fixed number of additional points. Suppose $a,b$ stay in a fixed
compact subinterval of $(0,\infty)$ and $b-a\ge\exp(-C_0L^\beta)$
for fixed $C_0>0$. Every integer target for these $F_j$ of Euclidean
norm at most $Y^{7/4}/2$ is attained by ternary $y$ supported in
$[aY,bY]$ for all sufficiently large $Y$.

In particular one can impose $F_0=1$ and $F_j=0$ for $1\le j\le d(Y)$.
Since $R=u/\ln u+u/(\ln u)^2+O(u/(\ln u)^3)$, we have

$$
 \ln d(Y)=\frac{(1-\beta)\ln 2}{2}\frac{l}{v}
  +\left(\frac{(1-\beta)\ln 2}{2}(1-\ln(1-\beta))+o(1)\right)\frac{l}{v^2}.
$$

This passes the endpoint of the earlier range. The additional factor
above $2^{R/2}$ in (1) comes from using prime squares.

**Weighted cuts.** For $0<\beta<1$ the original totient series is
irrational if and only if at unbounded depths $K$ there are ternary
vectors on $[K+3,(2+\exp(-(\ln K)^\beta))K]$ with

$$
 F_0=1,\qquad F_j=0\ (1\le j\le d(K)),\qquad W_{d(K),K}=0.
 \tag{2}
$$

In the forward implication one can take any unbounded sequence of
depths with bounded gaps. At unbounded depths on that sequence,
each partition $0=j_0<\cdots<j_b=K$ with cuts allowed by the
interpolation statement and each odd $|t|\le K^{7/4}$ admit a
witness on the same support with $F_0=t$ and every
$W_{j_{i-1},j_i}=0$. The proof does not give the final equation
in (2) unconditionally.

We also give an improved tradeoff for a growing number of extra
points in Section 5. The arguments below refine specific steps of the
linked proof, retaining its prime and Fourier inputs.

## 1. A sufficient projection bound

Let $m$ be a product of odd primes to powers one or two. Define
$\Gamma(m)$ multiplicatively over these coprime factors by

$$
 \Gamma(p)=\frac{p+1}{2p},\qquad
 \Gamma(p^2)=\frac{1}{p}
 \left(\gamma_p+\frac{p-1}{2}(2\gamma_p-\gamma_p^2)\right),
 \qquad \gamma_p=\frac{p+1}{2p}.
 \tag{3}
$$

In particular $\Gamma(p^2)=3/8+O(1/p)$.
For any $d\ge0$ there exists a function $f$ from $[0,m)\cap\mathbb Z$
to itself with

$$
 \sum_{i=0}^d|\{f(w)-iw:0\le w<m\}|
 \le (d+1)^2 m\Gamma(m).
 \tag{4}
$$

For each prime to exponent one use $f(w)=w^2\bmod p$. At $p^2$
write $w=w_0+p w_1\bmod p^2$ in its two base-$p$ digits and choose

$$
 f(w)=w_0^2+p(w_1^2+c_{w_0})\pmod{p^2}
$$

with $c_0,\ldots,c_{p-1}$ independent uniform residues modulo $p$.
All choices for different primes are independent. Fix a slope $i$.
Modulo $p$ the projection has one output with one preimage digit
$w_0$, and $(p-1)/2$ outputs with two preimage digits. For each
preimage digit, the upper digit of the projected value varies over
a translate of the image of $w_1^2-iw_1\bmod p$. The carry from
$w_0^2-iw_0$ is fixed and $c_{w_0}$ gives a uniform translation.
Two different preimage digits give independent translations.
The expected covered fraction in a fiber with one preimage digit
is therefore $\gamma_p$, and with two it is $2\gamma_p-\gamma_p^2$.
This proves (3) for the expected projected density. By the Chinese
remainder theorem the expected image size modulo $m$ is $m\Gamma(m)$.
Choose representatives $0\le f(w)<m$. In the integer range
$[-dm,m)$ each residue appears at most $d+1$ times. Taking
expectations of the sum proves (4) by a single choice of $f$.

Here is a general criterion. Allow a progression of length $d+1$
and at most $t$ extra points with $d+t+1=L^{o(1)}$. Choose $m$ as
above, an integer $H\ge2$ and a real $l^2\le z\le L$, and set

$$
 N=mH^t,\qquad W=L^\beta+z+l^3,\qquad \rho=\frac{\ln z}{l}.
$$

Suppose that

$$
 (N+d+t+1)W=o(L),\qquad
 (d+1)^2\Gamma(m)+t/H=o(\rho).
 \tag{5}
$$

Then the interpolation conclusion holds, as does the signed
subset-sum assertion used for the weighted cuts. The parameter
bounds are understood uniformly for the shift sets being treated.

Use the graph of [Section 1 of the quadratic-residue proof](quadratic-residues.md#1-a-graph-with-few-projected-values)
with $f$ from (4). Explicitly, for progression $j=u_0+h i$ with
$0\le u_0\le Y$, $1\le h\le Y$ and extra shifts $j'_s$, use
$0\le w<m$, $0\le b_s<H$ and

$$
 x=w+m\sum_{s=1}^t H^{s-1}b_s,\qquad
 z_x=u_0w+h f(w)+m\sum_{s=1}^t H^{s-1}b_s j'_s.
$$

Start at the first used progression point, using $h=1$ if fewer
than two are used. Unused extra positions may be filled with zeros.
Then $0\le z_x\le3NY$. For the actual shift set $J$ the total
number of lines $z_x-jx=\text{constant}$, summed over $j\in J$, is at most

$$
 H^t(d+1)^2m\Gamma(m)+tN/H=o(\rho N).
 \tag{6}
$$

Indeed, fix the extra digits for the progression, and omit the
digit corresponding to each extra shift for its projection.

## 2. Sifting a translated progression of multipliers

Put $P=\prod_{p\le z}p$, $U=\lceil\exp((C_0+2)L^\beta+l^3)\rceil$.
Take $A=1+Pa$ with $a$ uniform among the integers in $[U,2U)$.
The letter $a$ here denotes only this random parameter. Set
$e_x=A+Px$. There is a choice of $A$ for which $\gg\rho N$
of the $e_x$ avoid every prime through $L^5$ and every prime
dividing a nonzero shift difference.

Indeed, at each $x$ primes through $z$ are avoided automatically.
For $z<p\le L^5$ one class of $a$ is excluded. The lower
Bonferroni sum up to the largest odd order $\le l$ differs from the
corresponding independent sum by at most
$U^{-1}\sum_{j\le l}L^{5j}=o(1/l)$ from rounding. The model error
is bounded by $(\sum_{p\le L^5}1/p)^{s+1}/(s+1)!=o(1/l)$ at that
order $s$, since the reciprocal sum is $O(v)$. The product
$\prod_{z<p\le L^5}(1-1/p)$ is $\gg\rho$ by
[the prime product estimate](carry-density.md#2-an-exponential-sum-over-primes).
For $k=|J|$ there are $O(k^2 L)$ prime divisors of nonzero shift
differences, so the larger ones cost
$O(k^2 L(L^{-5}+U^{-1}))=o(1/l)$. Averaging proves the claim.
All surviving multipliers are pairwise coprime, as every prime
factor of a nonzero difference $P(x-x')$ is at most $L^5$.

Let $E$ be the surviving labels. For each assignment of coefficients
in $\{0,\ldots,N\}$ to $E$, record their sums on all lines in (6).
There are $(N+1)^{|E|}$ assignments and each line has at most
$N^2+1$ possible sums. By (6) two assignments agree in every
record. Their difference gives integers $|\lambda_x|\le N$,
not all zero, supported on $E$ and satisfying

$$
 \sum_{x:z_x-jx=w'}\lambda_x=0 \qquad(j\in J,\ w'\in\mathbb Z).
 \tag{7}
$$

The larger alphabet is used only for an auxiliary identity.
The final interpolation coefficients are ternary.

## 3. A common denominator without a factor of the dimension

Use only the labels with nonzero $\lambda_x$. Fix one such
label $*$ and choose any prime $p\mid e_*$. Define
$D=\prod_x e_x$, $m_x=D/e_x$. We have $\log D=O(NW)$ by
$\ln P=O(z)$. In this section let $T=\exp((N+k+1)W)$, so
$T^{O(1)}=Y^{o(1)}$ by (5). By the Chinese remainder theorem
choose $0\le B<D$ satisfying $B\equiv Pz_x\bmod e_x$ and set

$$
 M_x(n)=m_xn+(B-Pz_x)/e_x .
$$

As in [Section 3 of the quadratic-residue proof](quadratic-residues.md#3-isolating-one-shifted-totient),
(7) gives the cancellation of the sums at
$e_x(M_x(n)+j)=Dn+B+Aj-P(z_x-jx)$ for each $j$. We record
the required bounds and divisibilities of the isolation step.

For $i\in J$ set
$$
 g_i=\gcd(m_*,(B-Pz_*)/e_*+i),\qquad
 q_i=m_*/g_i,\qquad M_*(n)+i=g_i(q_i n+c_i).
$$
Thus $(q_i,c_i)=1$. Require $q_i n+c_i\equiv p\bmod p^2$ and
$q_i n+c_i\equiv1\bmod2$. For the other primes $p'\mid D$
choose one class of $n\bmod p'$ avoiding $p'\mid q_i n+c_i$
and $p'\mid M_x(n)+j$ for each $j\in J$ at the unique label
with $p'\mid e_x$. This costs at most $k+1<p'$ classes.
The selected $p$ cannot divide a nonzero shift difference.
Then $\ell=(q_i n+c_i)/p$ runs through a reduced class modulo

$$
 R_i=2p q_i\prod_{\substack{p'\mid D\\p'\ne p}}p'
     =2q_i\operatorname{rad}(D)\mid 2D^2 .
$$

Here $\operatorname{rad}(D)$ is the product of the distinct primes
dividing $D$. We have $M_*(n)+i=g_i p\ell$ with $g_i,p,\ell$
pairwise coprime. On the middle third of the appropriate parity
band of the linked proof for $m_*n$, all $M_x(n)$ lie in the
required band. Indeed $m_x/m_*=1+O(N/U)$ and
$|(B-Pz_x)/e_x|\ll D+NY/U$ give the required errors
$o(b-a)$ and $o((b-a)Y)$ respectively. Parity is common because
$P$ is even and the $e_x$ are odd. The interval for $\ell$ has
length $(b-a)Y/(15g_i p)$ at scale $Y/(g_i p)$, up to endpoint
rounding. It contains $Y/T^{O(1)}$ primes in the reduced class by
[the prime estimate (11)](cube.md#61-size-of-the-cube-and-the-prime-progressions).
This also gives at least $Y/T^{O(1)}$ primes after any refinement
to one reduced class of modulus $T^{O(1)}$.

For these primes the sole exceptional multiplication gives

$$
 \sum_x \lambda_x\varphi(e_x)\,\xi\cdot v_{M_x(n)}
   =-B_i\xi_i a_\ell,\qquad
 B_i=\lambda_*\varphi(e_*)\varphi(g_i),
 \qquad v_m=(a_{m+j})_{j\in J}.
 \tag{8}
$$

Both $g_i\mid m_*$ and $(g_i,e_*)=1$ hold. In particular
$B_i\mid \lambda_*\varphi(D)$ for **every** $i$. By the triangle
inequality and Cauchy–Schwarz, in both absolute value and
distance to the nearest integer, the sum over $\ell$ of the
squared right side is bounded by $T^{O(1)}$ times the sum over
the bands of the squared linear forms, since each $M_x(n)$ is
injective in $n$ and $|\lambda_x|\le N$.

Suppose now that $\xi\in[-1/2,1/2]^k$ and the sum of the squared
distances of $\xi\cdot v_m$ to integers on the two bands is at most
$kL^2$. By the close-pair argument of
[Section 3 of the cube proof](cube.md#3-removing-rational-frequencies)
applied to (8), write
$$
 \xi_i=b_i/d_i+O(Y^{-3/2}T^{O(1)}),
 \qquad (b_i,d_i)=1,\quad 1\le d_i\le T^{O(1)}.
$$
That argument uses only the $Y/T^{O(1)}$ distinct integers
$a_\ell\ll Y$ and the $T^{O(1)}$ bound on their squared distances
after multiplication by $B_i\xi_i$.

We claim $d_i\mid B_i R_i$. For any unit class $a$ modulo
$2d_i R_i$ refining the class of $\ell$ we must have
$2d_i\mid B_i b_i(a-1)$. Otherwise each of the $Y/T^{O(1)}$
primes in this refinement contributes squared distance at least
$1/(4d_i^2)$ for large $Y$, since the approximation error in
the phase is $Y^{-1/2}T^{O(1)}$ and the rational phase has
denominator dividing $d_i$ at odd primes. This contradicts (8).
For an odd prime $q\mid d_i$ not dividing $R_i$, choose $a$
nonzero and different from 1 modulo $q$. For every $q\mid d_i$
dividing $R_i$, choose a lift with $v_q(a-1)\le v_q(R_i)$.
Such a lift exists even at 2 since $2\mid R_i$, by varying the
next digit if needed. All choices are compatible by CRT. They
imply $d_i\mid B_iR_i$ as claimed.

Hence the least common denominator $Q$ of the reduced approximants
satisfies

$$
 Q\mid 2|\lambda_*|D^2\varphi(D).
 \tag{9}
$$

Thus $Q\le T^{O(1)}$ and each of its prime factors is at most
$\exp(O(W))$, since primes dividing $\varphi(D)$ divide some
$e_x$ or a prime divisor of $e_x$ minus 1.

If $Q>1$, take a prime $q\mid Q$ and choose $i$ with the common
numerator $Q b_i/d_i$ nonzero modulo $q$. Such a coordinate
exists by minimality of $Q$. For each other shift $j$ choose a
distinct prime $s_j\equiv1\bmod 2q$ not dividing $i-j$, of size
$\exp(O(W))$. As in the cube proof, impose in addition each
nonzero residue modulo an auxiliary prime in $[L^2,2L^2]$ different
from $q$ and use Linnik's theorem to get enough choices. Only
$O(k^2L)=o(L^2)$ primes divide nonzero differences.

Now prescribe a prime $P'=m+i$ in the appropriate band by
$P'\equiv-1\bmod 2q$ and $P'\equiv i-j\bmod s_j$ for $j\ne i$.
This is a reduced class modulo $\exp(O(kW))\le T^{O(1)}$,
so the prime estimate again gives $Y/T^{O(1)}$ such rows.
We have $q\mid a_{m+j}$ for $j\ne i$ and $a_{P'}\equiv-1\bmod q$.
The rational linear form is therefore nonintegral with distance
at least $1/Q$ from an integer. The total error in each row is
$Y^{-1/2}T^{O(1)}$, again contradicting the energy bound.
Consequently $Q=1$.

The small-energy frequencies therefore have norm $Y^{-3/2+o(1)}$
or less in the fundamental domain. Equation (8) over the reals
gives Gram eigenvalues between $Y^{3-o(1)}$ and $Y^{3+o(1)}$ by
testing a largest coordinate. Thus
[the Fourier argument](cube.md#4-exact-subset-sums), with
[the growing-dimensional bounds](cube.md#62-rational-approximation-and-the-final-adjustment),
gives the signed subset-sum result at radius $Y^{7/4}$. Indeed
the tilt errors in the probabilities are at most $Y^{-1/4+o(1)}$,
the cubic remainder is $Y^{-1/2+o(1)}$ and the outside contribution
$\exp(-c'kL^2)$ is negligible against $(2Y^{-2})^k$. Choosing
signs of small half sum as in
[the quadratic-residue proof](quadratic-residues.md#4-subset-sums-and-consequences)
proves interpolation. The bounds here require only
$T^{O(1)}=Y^{o(1)}$, including in (9) and the final prime modulus.

## 4. Optimizing the prime squares

Fix the allowed number $t$ of extra points. Put $H=\lceil l^2\rceil$,
$z=l^2$, $P_0=u^\theta$ and let $s$ count the odd primes up to $P_0$.
Write $\vartheta_o(x)$ for the sum of their logarithms up to $x$.
From the product of the first $R$ odd primes delete the fewest
possible largest primes, say $b_0$ of them, whose logarithms
sum to at least

$$
 \vartheta_o(P_0)+(2t+10)v .
$$

Then square each remaining prime up to $P_0$, giving $m$.
In particular $\ln m\le u-(2t+10)v$ and the first inequality in
(5) holds since $W\ll L^\beta+l^3$ and $H^t\ll_t l^{2t}$.

Here are the asymptotics used to quantify the gain. By the
[prime number theorem with logarithmic savings](https://kskedlaya.org/ant/chapter-11.html)
we have $\vartheta_o(x)=x+O(x/(\ln x)^4)$ and
$\pi(x)=x/\ln x+x/(\ln x)^2+O(x/(\ln x)^3)$ by partial summation.
In particular $p_R=u+O(u/(\ln u)^4)$, since the unused budget
is less than $\ln p_{R+1}=O(\ln u)$. This also gives the stated
expansion of $R$. All deleted primes have the same estimate as
$p_R$, since their total log mass is $O(P_0+v)=o(u/(\ln u)^4)$
and the same prime number theorem applies at the new endpoint.
Thus they all exceed $P_0$, and with $w=\ln u$ we have

$$
 b_0=P_0/w+O(P_0/w^3),\qquad
 s=P_0/(\theta w)+P_0/(\theta^2w^2)+O(P_0/w^3).
$$

For the first estimate the overshoot in the deleted logarithms
is at most $\ln p_R$, and each deleted prime has logarithm
$w+O(w^{-4})$. By (3),

$$
 \begin{aligned}
 -\ln\Gamma(m)
 &=(R-b_0)\ln 2+s\ln(4/3)+O\left(\sum_{p\le p_R}1/p\right)\\
 &=R\ln2+\left(\frac{\ln2}{\theta}+o(1)\right)
           \frac{u^\theta}{(\ln u)^2}.
 \end{aligned}
$$

The terms of order $P_0/w$ cancel by our choice of $\theta$.
At (1) we therefore have $(d+1)^2\Gamma(m)=o(l^{-2})$.
Also $t/H\ll_t l^{-2}$, whereas $\rho=2v/l$. This proves (5)
and hence interpolation.

For the weighted formulation use
[the finite construction for unit pairing](width-unit.md#1-a-single-finite-construction)
with $Y=K+1$ as in [the previous weighted proof](quadratic-residues.md#4-subset-sums-and-consequences).
The translated shifts $0,1+j_0,\ldots,1+j_b$ add at most one
extra point. The upper bound (1) is eventually nondecreasing.
The extra digit length $\lfloor K\exp(-(\ln K)^\beta)/10\rfloor$
tends to infinity faster than $\ln K$, is $o(K)$, and supplies
intervals meeting the width assumption with $C_0=2$.
This gives the forward implication for any prescribed odd
$|F_0|\le K^{7/4}$ and all allowed cuts at each of the common
unbounded depths along any bounded-gap sequence. Conversely (2)
forces $W_{0,K}=0$ with odd pairing, so
[the rational obstruction](cube.md#5-one-adjustment-for-each-cut)
gives irrationality.

## 5. Growing extra sets

There are two useful mixed ranges. Both include the weighted
conclusion for $0<\beta<1$, since one more extra point is harmless
under the strict inequalities below.

**Keeping the leading progression exponent.** Take
$d=\lfloor\exp(c_1l/v)\rfloor$, $t=\lfloor\eta l/v\rfloor$ with
$c_1>0$, $\eta\ge0$ and

$$
 \beta+\frac{2c_1}{\ln 2}+\eta<1 .
$$

Choose $\alpha>2c_1/\ln2$ and a small $\epsilon>0$ such that
$\max(\beta,\epsilon)+\alpha+\eta<1$. Take $z=L^\epsilon$,
$H=\lceil l\rceil$ and $m$ the product of the first
$\lceil\alpha l/v\rceil$ odd primes. Then $N=L^{\alpha+\eta+o(1)}$,
$\rho=\epsilon$, and $\Gamma(m)=\exp(-(\alpha\ln2+o(1))l/v)$.
Since $t/H=o(1)$, (5) applies. This replaces $2\eta$ in the old
constraint by $\eta$.

**Keeping a positive multiple of $l$ extra points.** With the same
$d$ take $t=\lfloor\eta l/\ln2\rfloor$. Put
$\tau=2c_1/\ln2+\eta$ and assume

$$
 \tau+\max(\tau,\beta)<1.
$$

Choose $\alpha>2c_1/\ln2$ close enough that the strict inequality
still holds with $\alpha+\eta$ in place of $\tau$. Take $m$ as in
the previous paragraph. For the progression alone, the number
of lines is $o(m)$ by (4). By the alphabet argument of Section 2
on all $m$ labels, obtain nonzero integer coefficients bounded
by $m$ cancelling the progression lines. Form the graph of
Section 1 with $H=2$. On each label multiply its base coefficient
by $(-1)^{\sum b_s}$. This preserves the progression cancellations
at fixed digits, and flipping bit $s$ cancels the lines at $j'_s$.
Retain the nonzero coefficients and choose a distinguished label $*$.

Here $N=m2^t=L^{\alpha+\eta+o(1)}$. Use $P$ the product of primes
through $2N+2k+3$, $W=N+k+L^\beta+l^3$ and
$U=\lceil\exp((C_0+2)L^\beta+l^3)\rceil$. Choose a prime
$p\in[PU,2PU]$ avoiding all shift differences. There are only
$O(k^2L)$ forbidden primes, so the prime number theorem suffices.
Put $A=p-Px_*$ and $e_x=A+Px$. These multipliers are all
positive, odd and pairwise coprime, with no prime divisor through
$2N+2k+3$. The distinguished multiplier $e_*=p$ is the only one
that needs to avoid shift differences in Section 3. All other
primes dividing $D$ only need to exceed $k+1$ in the choice of
the local residues. Since $(N+k+1)W=o(L)$ and $A\asymp PU$,
Section 3 now applies directly. Thus one obtains order $l$ arbitrary
extra points together with the longer progression in this range.
