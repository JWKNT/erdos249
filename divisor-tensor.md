# A mixed divisor tensor and its rational targets

The two orders of divisor series below suffice to express the totient sum
with a rectangular truncation error. Every nontrivial finite combination
of their dilates is irrational. Yet even with a prescribed initial segment
and first omitted weight, integer weights of the same logarithmic height
can give exactly the rational target in the infinite sum and approximate it
at the predicted scale in the finite sum. The construction in §3 requires
a freely chosen, possibly very long second side.

## 1. The identity

Use Dirichlet convolution $*$ with unit $\delta$, constant function
$\mathbf1$, $d_j=\mathbf1^{*j}$, and
$$
 [f]=\sum_{n\ge1}f(n)2^{-n},\qquad D_j(z)=\sum_{n\ge1}d_j(n)z^n.
$$
A subscript $\le Y$ truncates an arithmetic function. Set
$$
 S=[\varphi],\quad A=\mathbf1*\mu_{\le Y},\quad
 U_Y=[A*\varphi]=\sum_{d\le Y}\mu(d)\frac{2^d}{(2^d-1)^2}.
$$
Here $\mathbf1*\varphi=\mathrm{id}$. The rational denominator of
$U_Y$ is at most $2^{(.4285+o(1))Y^2}$ by
[the cyclotomic bound](mobius-square.md#2-a-common-denominator-below-the-square-root-threshold),
independently of the second cutoff $Z$.

For polynomially bounded $g$ define
$$
 W_{Y,Z}(g)=\sum_{m\le Z}g(m)
 \left(D_2(2^{-m})-\sum_{d\le Y}\mu(d)D_3(2^{-dm})\right),
 \qquad
 E_{Y,Z}(g)=\sum_{m>Z,\ d>Y}g(m)\mu(d)D_3(2^{-dm}).
$$
Since $\delta-A=\mathbf1*\mu_{>Y}$, splitting $g$ at $Z$ gives
$$
 [(\delta-A)*d_2*g]=W_{Y,Z}(g)+E_{Y,Z}(g).
$$
All rearrangements converge absolutely by exponential decay. Taking
$h=\varphi*\mu*\mu=\mathrm{id}*\mu^{*3}$ yields
$$
 S=U_Y+W_{Y,Z}(h)+E_{Y,Z}(h).                                  \tag{1}
$$
The multiplicative $h$ has values $p-3,p^2-3p+3,p^{a-3}(p-1)^3$
on $p,p^2,p^a$ for $a\ge3$ respectively, so $|h(n)|\le n$.
For $s$ the least squarefree integer above $Y$ and $M=Z+1$,
$$
 E_{Y,Z}(h)=2^{-sM}\left(\mu(s)h(M)+O(M(2^{-s}+2^{-M}))\right).   \tag{2}
$$
Indeed $D_3(2^{-k})=2^{-k}+O(2^{-2k})$ and
$dm\ge sM+s(m-M)+M(d-s)$ on the contributing tail.
For $M$ a product of two distinct primes at least five, $h(M)\ge4M/25$.

## 2. A lower bound for finite forms

Write $\|x\|$ for distance to the nearest integer. For integers
$\alpha_m,\beta_m$ of absolute value at most $H\ge1$, not all zero, put
$$
 F=\sum_{m\le L}\left(\alpha_mD_2(2^{-m})+\beta_mD_3(2^{-m})\right),
 \qquad T=\ln(2LH).
$$
There is an absolute $C$ such that
$$
             \|F\|\ge 2^{-\exp(C T^2\ln(2T))}.                  \tag{3}
$$
In particular $1$ and all the indicated dilates are linearly independent
over the rationals. For $W_{Y,Z}(h)$ the coefficient at $D_2(1/2)$ is one.
A rational trial $x=a/q$ with $q>0$ therefore gives the lower bound
in (3) divided by $qD$ for $|U_Y+W_{Y,Z}(h)-x|$, taking
$D=\operatorname{den}(U_Y)$, $L=YZ$, $H=qD YZ$ and applying (3)
to $qD W_{Y,Z}(h)$. This estimate falls far short of excluding (2).

We give the proof. We use the following two-list consequence of
[Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/2108.10878v2#page=1).
Given one reduced class for each of two coprime moduli $R_1,R_2$ with
$R_1R_2\le X^\nu$ for sufficiently small absolute $\nu>0$, at least
one class contains $\gg X/(R_i\ln X)$ primes in $(X,2X]$ for large $X$.
Apply the theorem modulo $R_1R_2$ with endpoint $2X$ and length $X$.
If there is an exceptional real character, leave free a component on
which it is nontrivial, imposing the other class. Half the unit extensions
have character value $-1$. Otherwise impose either class and use all
unit extensions. In both cases the main term factor is at least one,
$X/\varphi(R_1R_2)\ge X^{1-\nu}>(2X)^{32/37+.01}$ and the relative
error is below $1/2$ by choosing $\nu$ sufficiently small. Sum over
the selected extensions.

Write $F=[f]$, so
$$
 f(n)=\sum_{m\mid n,\ m\le L}(\alpha_m d_2(n/m)+\beta_m d_3(n/m)),
 \qquad |f(n)|\le 2LH d_3(n).
$$
Let $m_0$ be the first active index and $\ell_0$ a prime in $(L,2L]$.
Choose $b=m_0$ or $m_0\ell_0$ so that for every prime $p>2L$,
$f(bp)=c$ with $0<|c|\le13H$. Only $m_0$ contributes, giving
$2\alpha_{m_0}+3\beta_{m_0}$ or $4\alpha_{m_0}+9\beta_{m_0}$,
which cannot both vanish.

Take $k=\lceil C_0 T\rceil$, $X=\exp(C_1 k^2\ln(2k))$ and
$J=\lceil(\ln X)^2\rceil$. Choose $C_1$ large enough for the modulus
bound below, then $C_0$ sufficiently large. In each of two disjoint
lists assign $3k$ distinct primes $\ell\in(k^6,2k^6]$ to each nonzero
$j$ with $|j|\le k$, avoiding divisors of $b$. There are enough by the
prime number theorem since $\ln b=O(k)$, and $\ell>2J$.
Prescribe $bp+j\equiv\ell^3\bmod\ell^4$. These are reduced classes
for $p$ and the two list moduli have product $\exp(O(k^2\ln(2k)))$.
Keep a list of modulus $R$ giving the prime count above.
At $n=bp+j$ any divisor $m\le L$ removes at most $\log_2 L\le k$
assigned primes. At least $2k$ exact exponents three remain in $n/m$.
Since $d_2(\ell^3)=4$ and $d_3(\ell^3)=10$, we have $2^{2k}\mid f(n)$.

For $k<j\le J$, $bp+j$ is coprime to $R$ because the shifts differ
by less than every assigned prime. Over all integers $p$ in the chosen
class in $(X,2X]$, the sum of $d_3(bp+j)$ is
$$
 \ll \sum_{uv\le(3bX)^{2/3}}\left(\frac{bX}{Ruv}+1\right)
 \ll \frac{bX}{R}(\ln X)^2.
$$
Indeed choose a largest factor of the ordered triple in at most three
ways. The other two have product $uv$ in the indicated range.
If $(uv,R)=1$ the divisibility condition on the progression has step
$uv/(uv,b)$ when soluble, and otherwise there is no contribution.
The sum of the ones is $O((bX)^{2/3}\ln(bX))$, absorbed since
$R\le X^\nu$. Dividing by the prime count, the mean of
$\sum_{k<j\le J}2^{-j}|f(bp+j)|$ is $O(LHb(\ln X)^3 2^{-k})<1/4$.
The part $j>J$ is uniformly below $1/4$ using $d_3(n)\le n^2$.
For some prime the full tail after $k$ thus has absolute value below
$1/2$. In $2^{bp}F$ all terms up to $bp+k$ except the central one
are multiples of $2^k$. Since $0<|c|<2^{k-1}$, the distance to
$2^k\mathbb Z$ is at least $1/2$. Thus $\|F\|\ge2^{-bp-1}$,
which proves (3) since $b\le 2L^2$.

## 3. Matching any rational target

Fix any sufficiently large integer $Y$, any rational $x$, and any
prefix length $N\ge1$. For arbitrarily large $Z$ there exists an
integer sequence $g$ depending on $Z$ such that
$$
 g|_{[1,N]}=h|_{[1,N]},\quad g(M)=h(M)\ge4M/25,\quad
 \max_{m\le Z}|g(m)|=Z^{1+o(1)},
$$
$$
 U_Y+W_{Y,Z}(g)+E_{Y,Z}(g)=x,\qquad
 E_{Y,Z}(g)=\mu(s)h(M)2^{-sM}(1+o(1)).                         \tag{4}
$$
The limit here is along the constructed cutoffs with $Y,x,N$ fixed.
Only the completed expression equals $x$ exactly. The finite expression
is irrational by §2, and its signed error realizes the leading term of
(2). One may let $Y$ grow by choosing a sufficiently large cutoff for
each $Y$, with $x,N$ prescribed separately at each step.

For finitely supported $G$ put
$$
 J_Y(G)=[(\delta-A)*G]=\sum_jG(j)\epsilon_j,\qquad
 \epsilon_j=2^{-j}-\sum_{d\le Y}\frac{\mu(d)}{2^{dj}-1}.
$$
Every suffix of the $\epsilon_j$ generates $\mathbb Q$ additively.
Indeed $v_2(\epsilon_j)=-j$. For any odd prime $\ell$ put
$j=(\ell-1)\ell^a$. Then $Q=2^j\to1$ in the $\ell$-adic field by
Fermat's theorem and repeated powering, and
$$
 (Q-1)\epsilon_j\longrightarrow-\sum_{d\le Y}\mu(d)/d\ne0.
$$
A prime between $Y/2$ and $Y$ by Bertrand's postulate occurs in just
one denominator of the latter sum. Thus the valuations at every prime
are unbounded below. Given a nonzero rational target, start with one
generator and for each of the finitely many primes at which its valuation
exceeds the target's, add a generator of valuation at most the target's.
After clearing common denominators, the gcd divides the target, so
Bézout gives the claim.

Choose a prime $a>\max(N,5)$ and write $\delta_a$ for the unit mass at
$a$. With $G_0=\varphi_{\le N}$ choose fixed integer arrays $B,C$ of
finite support strictly above $a$ satisfying
$$
 J_Y(B)=x-U_Y-J_Y(G_0),\qquad J_Y(C)=\epsilon_a.
$$
For a large prime $p$ put $M=ap$, $Z=M-1$ and
$$
 b_p=2-(a-3)(p-3)/2,\qquad
 G=G_0+B+b_p(\delta_a-C),\qquad g=\mu*\mu*G.
$$
Then $d_2*g=G$ and $J_Y(G)=x-U_Y$, proving the exact identity.
The prefix agrees by convolution. For $p$ above the fixed support bound
of $G$, $g(a)=b_p-2$ and $g(ap)=-2(b_p-2)=h(ap)$.
Since $|g(n)|\ll_{\rm fixed} M d_2(n)$, the height claim follows from
$g(a)$ and $d_2(n)\le\exp(O(\ln n/\ln\ln n))$ for large $n$.
For this bound the primes up to $\sqrt{\ln n}$ contribute at most
$(1+\log_2 n)^{\sqrt{\ln n}}$, and the remaining prime factors have
total multiplicity at most $2\ln n/\ln\ln n$.

To control the tail, let $r$ tend to infinity. Assign distinct primes
$\ell_i\in(r^2,2r^2]$ above the support bound of $G$ to $1\le i\le r$,
and impose $ap+i\equiv0\bmod\ell_i^3$. Use two disjoint lists of these
prescriptions and the two-list estimate of §2 with
$X=\exp(C_2 r\ln r)$ for a sufficiently large absolute $C_2$.
The classes are reduced and the two moduli have product
$\exp(O(r\ln r))$. Choose one resulting prime $p$.
Every $g(M+i)$ for $1\le i\le r$ vanishes because $\mu*\mu$ vanishes
on powers of exponent at least three. For $n\le2M$ the divisor bound
gives $d_2(n)\le\exp(C_3 r)$ eventually with absolute $C_3$.
Relative to $M2^{-sM}$, the terms $M+r<n\le2M$ therefore cost
$O_{\rm fixed}(\exp(C_3r)2^{-sr})=o(1)$ for sufficiently large $Y$.
Beyond $2M$ even $d_2(n)\le n$ suffices. At $M$ the terms with $d>s$
and the higher terms of $D_3$ contribute relative error $O(2^{-M})$.
This proves (4).

The obstruction concerns uniform estimates based only on the displayed
prefix, maximum height on the logarithmic scale and first omitted weight.
It leaves open estimates using multiplicativity of $h$, its pointwise
bound $|h(m)|\le m$, a single sequence at every cutoff, or a restriction
such as $Z\le Y^C$. No irrationality conclusion for $S$ follows here.
