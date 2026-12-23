# How well can finite Möbius sums approximate the binary totient series?

Write $S=\sum_{n\ge1}\varphi(n)2^{-n}$, and let $\mu$ be the Möbius function.
This note proves a restriction on one approach to Erdős #249. It leaves the irrationality of $S$ open.

## Result

Consider two classes of rational approximants. All coefficient sequences have finite support.

* **Class A** consists of
  $$
  R_0(c)=\frac12+\sum_{d\ge1}\frac{c_d}{(2^d-1)^2},
  \qquad c_d\in\{-1,0,1\}.
  $$
  The signs and the indices can be chosen freely.
* **Class B** consists of
  $$
  R_1(c)=\sum_{d\ge1}\frac{c_d\,2^d}{(2^d-1)^2},
  \qquad c_d\in\{0,\mu(d)\}.
  $$
  This permits any finite subset of the nonzero terms.

Use base-two logarithms throughout. Let $D(R)$ be the positive reduced denominator of $R$. For $j=0,1$ define
$$
 E_j(H)=\inf_{D(R_j(c))\le H}|S-R_j(c)|
$$
with the corresponding coefficient restrictions. Put
$$
 C=\prod_{p\ {\rm prime}}\left(1-\frac{2}{p^2}+\frac{1}{p^3}\right)>0.
$$

**Theorem.** As $H\to\infty$,
$$
 \boxed{\displaystyle
 \log_2\frac1{E_j(H)}
 =(2-j)\sqrt{\frac{\log_2 H}{C}}
       +O\big((\log_2 H)^{1/4}\big).}
 \tag{1}
$$
Consequently $D(R)|S-R|\to\infty$ as $D(R)\to\infty$ within either class. Even with arbitrary remote indices, these approximants cannot prove irrationality by making the linear forms $D(R)(S-R)$, with integer coefficients in $1,S$, tend to zero.

The first omitted or changed coefficient controls the error. The main issue is proving that the reduced denominator must pay for almost all the earlier cyclotomic factors despite cancellation by later terms.

**Context.** The [Erdős Problems research summary for #249](https://erdosproblems.ai/wiki/problems/irrationality/E0249) records the two series identities below. The [earlier argument for finite prime sieves](https://erdosproblems.ai/wiki/research/leads/totient_binary_series/sparse_transforms/prime_sieve) considers Class B supported on the divisors of a squarefree integer $Q$. It uses the factors of order $Q$, where only one summand has a pole modulo each relevant prime. The proof below treats simultaneous contributions from many multiples of each order, then sums the resulting losses. No priority claim is intended.

## 1. Identities and the error at the first mismatch

The formula $\varphi(n)=\sum_{d\mid n}\mu(d)n/d$ follows by expanding the product over primes dividing $n$. Thus
$$
 S=\sum_{d\ge1}\mu(d)\sum_{k\ge1}k\,2^{-dk}
  =\sum_{d\ge1}\frac{\mu(d)2^d}{(2^d-1)^2}.
$$
Also $\sum_{d\ge1}\mu(d)/(2^d-1)=1/2$, by expanding geometrically and applying $\sum_{d\mid n}\mu(d)=\mathbf1_{n=1}$. Both rearrangements converge absolutely, since $\sum_{d\ge1}2^{-d}/(1-2^{-d})^2<\infty$. Subtracting the latter series gives
$$
 S=\frac12+\sum_{d\ge1}\frac{\mu(d)}{(2^d-1)^2}.
$$

For a finite $c$, let $m=\min\{d\ge1:c_d\ne\mu(d)\}$. This exists since there are infinitely many primes. Put $w_j(d)=2^{jd}/(2^d-1)^2$. Then
$$
 \frac{w_j(m+r)}{w_j(m)}\le 2^{-(2-j)r}\quad(r\ge1),
 \qquad
 2^{-(2-j)m}\le w_j(m)\le4\cdot 2^{-(2-j)m}.
$$
In Class A, the leading mismatch has magnitude at least one and each later mismatch has magnitude at most two. The later terms cost at most $2\sum_{r\ge1}4^{-r}=2/3$ of $w_0(m)$.
In Class B the leading mismatch has magnitude one and each later mismatch has magnitude at most one. At least one of $m+1,\ldots,m+4$ is divisible by four and contributes zero. Hence the later terms cost at most $\sum_{r\ge1}2^{-r}-2^{-4}=15/16$ of $w_1(m)$. In particular, uniformly in all choices,
$$
 |S-R_j(c)|\asymp 2^{-(2-j)m}.
 \tag{2}
$$

## 2. The part of each cyclotomic value with exact order

For $d\ge1$ let $\Phi_d(X)$ be the cyclotomic polynomial and set
$$
 P_d=\prod_{\substack{p\ \mathrm{odd\ prime}\\\operatorname{ord}_p(2)=d}}
 p^{v_p(2^d-1)}.
$$
The $P_d$ are pairwise coprime. We will use
$$
 \log_2 \Phi_d(2)=\varphi(d)+O(1),\qquad
 \Phi_d(2)/d\le P_d\le \Phi_d(2).
 \tag{3}
$$

Indeed $X^n-1=\prod_{d\mid n}\Phi_d(X)$ by partitioning the roots by order. The factors are monic integer polynomials by induction and monic polynomial division. Möbius inversion gives
$$
 \log_2\Phi_d(2)=\sum_{a\mid d}\mu(d/a)\big(a+\log_2(1-2^{-a})\big).
$$
The second terms have bounded total absolute value even when summed over every positive $a$, proving the first estimate.

Here is the valuation calculation, allowing nonsquarefree $d$ as needed in Class A. For $Q=2^h$, any odd prime $p\mid Q-1$, $e=v_p(Q-1)$, and $k\ge1$, one has
$$
 U_k=\frac{Q^k-1}{k(Q-1)}
   =1+\sum_{i=2}^k\binom{k-1}{i-1}\frac{(Q-1)^{i-1}}{i}
   \equiv1\pmod{p^e}.
 \tag{4}
$$
Congruences of rationals here mean that the difference has valuation at least the indicated exponent. Each summand after 1 has valuation at least $(i-1)e-v_p(i)\ge e$, since $p\ge3$ gives $v_p(i)\le i-2$ for $i\ge2$. In particular (4) holds even for $p\mid k$.

Take $h=\operatorname{ord}_p(2)$. Then $v_p(2^{hk}-1)=e+v_p(k)$ by (4). The valuation of $\Phi_d(2)$ is zero unless $d=hb$, in which case it equals
$$
 \sum_{k\mid b}\mu(b/k)\big(e+v_p(k)\big)
 =e\,\mathbf1_{b=1}+\mathbf1_{b=p^a\text{ for some }a\ge1}.
$$
The last equality follows by writing $v_p(k)=\sum_{a\ge1}\mathbf1_{p^a\mid k}$. Thus every factor outside $P_d$ is a prime divisor of $d$ with exponent one. All cyclotomic values here are odd, proving (3).

## 3. Bounding cancellation among multiples

For either $j$, the denominator estimate in this section holds for any finite sequence $c_d\in\{-1,0,1\}$. Let $T=\{d:c_d\ne0\}$ and $D=D(R_j(c))$. For each $d\in T$ define
$$
 K_d=\{k\ge1:dk\in T\},\qquad
 L_d=\operatorname{lcm}(K_d),\qquad
 B_d=L_d^2\sum_{k\in K_d}\frac{c_{dk}}{k^2}.
$$
Then $B_d$ is a nonzero integer with $|B_d|<2L_d^2$. Indeed $1\in K_d$, $|c_d|=1$, and $\sum_{k\ge2}1/k^2<\sum_{k\ge2}1/(k(k-1))=1$.

Fix any prime $p\mid P_d$, and now take $Q=2^d$ and $e=v_p(Q-1)$. The constant term and summands at indices outside the multiples of $d$ have denominators prime to $p$. Multiplying the whole approximant by $L_d^2(Q-1)^2$ therefore gives
$$
 L_d^2(Q-1)^2 R_j(c)
 \equiv\sum_{k\in K_d}c_{dk}(L_d/k)^2 Q^{jk}U_k^{-2}
 \equiv B_d\pmod{p^e}.
 \tag{5}
$$
Here $U_k$ is the unit from (4). The factor $L_d/k$ is integral, so (5) also covers all large extra multiples.

If $v_p(B_d)<e$, the left side has precisely that valuation and
$v_p(D)=2e+2v_p(L_d)-v_p(B_d)$. If $v_p(B_d)\ge e$, use $v_p(D)\ge0$. In both cases
$$
 v_p(D)\ge 2e-2v_p(B_d).
$$
For a fixed $d$, the combined logarithmic loss over its primes is at most $2\log_2|B_d|$. Since the different orders give disjoint prime sets, (3) yields, for an absolute constant $A$,
$$
 \log_2 D\ \ge
 2\sum_{d\in T}\varphi(d)
 - A\sum_{d\in T}\log_2(2d)
 -4\sum_{d\in T}\log_2 L_d .
 \tag{6}
$$

## 4. Charging the cost of extra indices

We claim that for every integer $x\ge1$, uniformly in the support,
$$
 \log_2 D\ge
 2\sum_{\substack{d\in T\\d\le x}}\varphi(d)
 +\sum_{\substack{t\in T\\t>x}}\varphi(t)-O(x\log_2(2x)).
 \tag{7}
$$

First, $\log_2\operatorname{lcm}(1,\ldots,n)=O(n)$. For $n=2r$ the ratio of the lcm at $2r$ to that at $r$ divides $\binom{2r}{r}$. For each prime there is at most one power in $(r,2r]$, and each such power contributes one to the binomial valuation by counting multiples of the prime powers in the factorials. Since $\binom{2r}{r}\le 2^{2r}$, iteration on powers of two and monotonicity give the bound.

Split each $K_d$ at $dk=x$. The part with $dk\le x$ costs $O(x/d)$ in logarithms when $d\le x$, and zero otherwise. For the rest bound the lcm by the product. Writing $\tau(t)$ for the divisor count gives
$$
 \sum_{d\in T}\log_2 L_d
 \le O(x\log_2(2x))
  +\sum_{\substack{t\in T\\t>x}}\sum_{d\mid t}\log_2(t/d)
 \le O(x\log_2(2x))
  +\sum_{\substack{t\in T\\t>x}}\tau(t)\log_2 t .
$$
For all sufficiently large $t$,
$A\log_2(2t)+4\tau(t)\log_2 t\le\varphi(t)$.
To see this, $\varphi(t)\ge\sqrt{t/2}$ by multiplying the bounds for prime powers, since $\varphi(p^a)^2/p^a\ge1$ except at $p^a=2$, where the ratio is $1/2$. Also $\tau(t)=O(t^{1/4})$ since $a+1\le2^a\le p^{a/4}$ for $p\ge16$, and each smaller prime has bounded $\sup_{a\ge0}(a+1)p^{-a/4}$. The finitely many exceptions cost an absolute constant. Inserting these bounds into (6) proves (7).

Write
$$
 F(x)=\sum_{d\le x}\mu(d)^2\varphi(d).
$$
Applying (7) at $x=m$ and retaining the indices $d<m$ gives
$$
 \log_2D\ge2F(m-1)-O(m\log_2(2m)).
 \tag{8}
$$

Conversely, for $c_d=\mu(d)\mathbf1_{d\le N}$ the support is closed under taking divisors. Thus every active $2^d-1$ divides $\prod_{a\in T}\Phi_a(2)$. An upper bound on $D$ is twice the square of that product. Combining (3) and (7) at $x=N$ gives the prefix estimate
$$
 \log_2 D=2F(N)+O(N\log_2(2N)).
 \tag{9}
$$

## 5. The constant and the optimum

For $f(n)=\mu(n)^2\varphi(n)/n$, write $f(n)=\sum_{d\mid n}g(d)$. Then $g$ is multiplicative with
$$
 g(p)=-1/p,\qquad g(p^2)=-(1-1/p),\qquad g(p^a)=0\quad(a\ge3).
$$
In particular $g$ is supported on products $ab^2$ of coprime squarefree $a,b$, where $|g(ab^2)|\le 1/a$. Hence
$$
 \sum_{d\le x}|g(d)|\le\sum_{a\le x}\frac1a\sqrt{x/a}=O(\sqrt x),
 \qquad
 \sum_{d>x}\frac{|g(d)|}{d}=O(x^{-1/2})
$$
by grouping the second sum in intervals $(2^i x,2^{i+1}x]$. Absolute convergence gives $\sum g(d)/d=C$ by the Euler product, which is positive since its factors are positive with summable deviations from one. Therefore
$$
 F(x)=\sum_{d\le x}g(d)d\sum_{k\le x/d}k
     =\frac C2 x^2+O(x^{3/2}).
 \tag{10}
$$

Let $X=\log_2 H$. By (8) and (10), $D\le H$ implies $X\ge Cm^2-O(m^{3/2})$, so $m\le\sqrt{X/C}+O(X^{1/4})$. Together with (2) this bounds the accuracy from above. For the other direction take a prefix of length $N=\lfloor\sqrt{X/C}-KX^{1/4}\rfloor$ for a sufficiently large fixed $K$. Equations (9) and (10) ensure $D\le H$ for all sufficiently large $X$. Its first mismatch satisfies $m>N$, so (2) gives the other bound in (1).

The proof uses two different dominance estimates. Larger coefficients can make $B_d$ vanish in (5). With unrestricted ternary signs in Class B, the geometric comparison in Section 1 no longer proves (2). The theorem makes no assertion about unrestricted rational approximations to $S$.

## Addendum. Allowing coefficients of magnitude two

**Extension.** Equation (1) still holds if Class A permits every integer $|c_d|\le2$ and Class B permits $c_d\in\{0,\mu(d),2\mu(d)\}$.

For the error in Class A, each later mismatch has magnitude at most three. At least one of $m+1,\ldots,m+4$ is divisible by four and has mismatch of magnitude at most two. Thus the later terms cost at most $3\sum_{r\ge1}4^{-r}-4^{-4}=255/256$ of $w_0(m)$. The leading mismatch still has magnitude at least one. In Class B the deviations have magnitude at most one and vanish at multiples of four, so the original estimate is unchanged. This proves (2) for both extensions.

For the denominator define
$$
 G=\{d\in T:B_d\ne0\},\qquad Z=T\setminus G.
$$
Exact cancellation can occur. For example, fix any $d\ge1$, set $c_d=1$, $c_{dk}=-2$ for $k\in\{2,3,4,5,7,12,15,20,28,35\}$ and the other coefficients to zero. The sum of $1/k^2$ over those ten indices is $1/2$, so $B_d=0$.

The proof of (6) works with $G$ in place of $T$ in the positive term only. Indeed, (5) still holds, and for $d\in G$ the bound $1\le|B_d|<4L_d^2$ only changes the absolute constant $A$.

First bound the total weight lost when $B_d=0$. Every $d\in Z$ satisfies $3d\ge m$. Otherwise $|c_{2d}|,|c_{3d}|\le1$, and cancellation would give the contradiction
$$
 1\le |c_d|\le \frac14+\frac19+2\sum_{k\ge4}k^{-2}
 \le \frac14+\frac19+2\left(\frac1{16}+\frac14\right)<1.
$$
Here and below the indicated series bounds follow by comparison with the integral of $t^{-2}$.

For $d\in Z$, the $k=2$ term can cancel at most $1/2$ of the unit magnitude needed to cancel $c_d$. Thus
$$
 \frac12\le\sum_{\substack{k\ge3\\dk\in T}}\frac{2}{k^2}.
$$
All indices $t=dk$ occurring on the right satisfy $t\ge m$. Moreover $\varphi(dk)\ge\varphi(d)\varphi(k)$ by the product formula, and $\varphi(k)\ge2$ for $k\ge3$. Multiplying by $2\varphi(d)$, summing, and reindexing yields
$$
 \sum_{d\in Z}\varphi(d)
 \le 4\sum_{\substack{t\in T\\t\ge m}}\varphi(t)
       \sum_{\substack{k\mid t\\k\ge3}}\frac1{k^2\varphi(k)}
 \le \frac89\sum_{\substack{t\in T\\t\ge m}}\varphi(t),
 \tag{11}
$$
since $2\sum_{k\ge3}k^{-2}\le2(1/9+1/3)=8/9$.
In particular, even after dropping every order in $Z$, at least one ninth of the total weight at indices $t\ge m$ is available beyond the full prefix weight.

Using (11), the positive term in the modified (6) satisfies
$$
 2\sum_{d\in G}\varphi(d)\ge
 2F(m-1)+\frac{2}{9}\sum_{\substack{t\in T\\t\ge m}}\varphi(t).
$$
Use the logarithmic cost estimates from Section 4 with $x=m$. For all sufficiently large $t$ we have $A\log_2(2t)+4\tau(t)\log_2 t\le (2/9)\varphi(t)$ by the same divisor and totient bounds. Thus the second term covers all the costs for $t>m$ up to an absolute constant, proving (8). The original prefixes are still available, so (9) and Section 5 complete the proof of (1) in both extended classes.
