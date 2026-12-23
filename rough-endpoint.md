# Bounded valuation error at the end of a block

The simultaneous estimates in [Counting blocks](crt-density.md) allow errors of order $\log K$. At one distinguished shift a sieve reduces the error to a **constant**. This separates truncations that grow at the same rate, including some differing by fixed additive offsets. The irrationality of the full series remains open.

## 1. Statement

Fix $\gamma>246/143$, $A\ge2$ and a nonnegative integer $H$. Set $X=2^{\gamma K^2}$ for positive integers $K$ tending to infinity. Choose any integer $0\le t\le K$ and prescribe

$$
 b_h=\begin{cases}
 h&1\le h\le K,\\
 t&K+1\le h\le K+1+H,\\
 0&\text{otherwise}.
 \end{cases}
$$

There is a positive integer $C=C(\gamma)$ such that at least

$$
 X\,2^{-K^2/2-O_{\gamma,A,H}(K\log K)}
 \tag{1}
$$

integers $n\in[X,2X]$ satisfy

$$
 \begin{aligned}
 b_h&\le v_2(\varphi(n+h))\le b_h+O_{\gamma,A,H}(\log K)
 &&(|h|\le K^A),\\
 t&\le v_2(\varphi(P))\le t+C
 &&(P=n+K+1).
 \end{aligned} \tag{2}
$$

The independence of $C$ from $H$ will be useful. We first prove the sieve estimate, then explain its application to the block and to linear independence.

## 2. A sieve in one residue class

Let $Q$ run through odd squarefree moduli with largest prime factor $Q^{o(1)}$ and $\sum_{p\mid Q}1/p=o(1)$. Suppose

$$
 Y=Q^\beta,\qquad 82/55+\eta\le\beta\le B,\qquad Z=Y/Q,
$$

with $\eta>0$ and $B$ fixed. Uniformly for $(a,Q)=1$, there are

$$
 \gg_{\eta,B} \frac{Z}{\log Y}
 \tag{3}
$$

integers $u\in[5Y/4,7Y/4]$ in the class $a\bmod Q$ with $v_2(\varphi(u))\le C_0(\eta,B)$. We will ensure that every prime divisor is at least $z=Y^\kappa$ for a sufficiently small fixed $\kappa>0$, and none is congruent to 1 modulo a sufficiently large fixed power of two $D$.

**Sieve input.** We use the [fundamental lemma of sieve theory, Corollary 19 of Tao’s Notes 4](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/). In our applications a finite collection of objects has excluded events indexed by primes $p<w$. For squarefree $m$ supported on those primes, the count satisfying every event for $p\mid m$ is $Tg(m)+r_m$, with $g$ multiplicative. For either $j=1,2$ our local densities are

$$
 g(p)=1-(1-1/p)^j
$$

except that they vanish on primes dividing $2Q$ or on a subset of those primes. Thus $0\le g(p)\le 3/4$ and $g(p)\le j/p$. Mertens' product theorem gives the hypothesis (22) of those notes, and the product over $p<w$ of $1-g(p)$ is comparable to $(\log w)^{-j}$ because $\sum_{p\mid Q}1/p=o(1)$. Choose an absolute constant $s$ large enough for both dimensions. The count avoiding every event lies between two positive constant multiples of $T/(\log w)^j$, up to additive error $O(\sum_{m\le w^s}|r_m|)$ with the sum over these squarefree $m$. Equivalently one can index events by all primes and make the omitted events empty.

**Lower bound.** In the progression for $u$, exclude $p\mid u$ for $p<z$. For $(m,Q)=1$ there are $Z/(2m)+O(1)$ multiples of $m$ by the Chinese remainder theorem. For $(m,Q)>1$ there are none. This is dimension one with $T=Z/2$. Choose $\kappa$ small enough that $z^s\le Z^{1/2}$. The sieve gives at least $c Z/\log Y$ surviving integers for some $c>0$.

**Rectangle estimate.** We record a version with a main term for the second sieve. For integer intervals $I,J$ of lengths $U,V$ with $UV\ll Y$, and $(b,Q)=1$, the number of solutions of $xv\equiv b\bmod Q$ in $I\times J$ equals

$$
 \frac{\varphi(Q)}{Q^2}UV+
 O\left(ZQ^{-\delta}+\frac{\max(U,V)}Q Q^{o(1)}\right),
 \qquad \delta=\min(1/4,\eta/4).
 \tag{4}
$$

Exchange the variables to make $U\le V$. The nonzero Fourier modes in the longer variable contribute $O(ZQ^{-\delta})$ by [Section 2 of Counting blocks](crt-density.md#2-a-modular-hyperbola-estimate-for-the-products-in-6). This remains valid for $V\ge Q$ because full periods contribute zero to the nonzero modes. The calculation only uses $U\ll\sqrt Y$ for the other interval, allowing complete periods in its inverse sums. The zero mode is $V/Q$ times the number of units in $I$, which is $U\varphi(Q)/Q+O(\tau(Q))$ by inclusion-exclusion, where $\tau(Q)=Q^{o(1)}$ counts divisors. This proves (4).

**Excluding large valuations.** Fix a power of two $D\ge2$ independent of $Y$. We bound the number of survivors with a prime divisor $p\equiv1\bmod D$. Write $u=pv$. If $v=1$, the prime $u$ lies in one unit class modulo $DQ$. The [Brun–Titchmarsh inequality](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem) bounds the count by

$$
 \ll \frac{Y}{\varphi(DQ)\log(2Y/(DQ))}
 \ll \frac{Z}{D\log Y}.
$$

Indeed $\varphi(Q)\sim Q$, $\varphi(D)=D/2$, and $\log Z\gg\log Y$. The constants are independent of $D$ once $Y$ is sufficiently large depending on $D$.

Otherwise both $p$ and $v$ are at least $z$. Place $p$ in a dyadic interval $[R,2R)$ and enlarge the set of pairs to integers

$$
 R\le d<2R,\quad 1\le v\le 2Y/R,\quad
 d\equiv1\bmod D,\quad dv\equiv a\bmod Q.
 \tag{5}
$$

Here $z/2\le R\le2Y/z$. Both $d$ and $v$ in the original pairs avoid prime factors below $z$. In (5) we sieve only to $w=Y^{\kappa/(4s)}$, excluding the events $\ell\mid dv$ for odd primes $\ell<w$ coprime to $Q$.

To compute local densities fix odd $e,f\le w^s$ coprime to $Q$ and impose $e\mid d$, $f\mid v$. Write $d=e(d_0+Dk)$ where $ed_0\equiv1\bmod D$, and $v=fv'$. The congruence becomes

$$
 (k+d_0D^{-1})v'\equiv a(efD)^{-1}\pmod Q.
$$

The translated intervals have lengths $R/(eD)+O(1)$ and $2Y/(Rf)+O(1)$, with product $O(Y)$ and each length $O(Y/z)$. By reducing $\kappa$ at the outset, assume $\kappa<\delta/B$. Then (4) gives the count

$$
 \frac{T}{ef}+O(ZY^{-\kappa+o(1)}),
 \qquad T=\frac{2Y\varphi(Q)}{DQ^2}.
 \tag{6}
$$

The rounding in the area costs $O(Y/(zQ))$, included in the error. For squarefree $m\le w^s$ supported on the sieving primes, expand the condition $m\mid dv$ using

$$
 \prod_{\ell\mid m}
 \left(\mathbf 1_{\ell\mid d}+\mathbf 1_{\ell\mid v}
       -\mathbf 1_{\ell\mid d}\mathbf 1_{\ell\mid v}\right).
$$

Applying (6) term by term gives density $\prod_{\ell\mid m}(2/\ell-1/\ell^2)$. There are $3^{\omega(m)}\le m$ terms because $m$ is odd, where $\omega$ counts distinct prime factors. The sum of absolute remainders up to $w^s=Y^{\kappa/4}$ is $O(ZY^{-\kappa/2+o(1)})$.

The dimension-two upper bound thus gives

$$
 \ll_{\eta,B} \frac{Z}{D(\log Y)^2}
$$

pairs in each dyadic interval after sieving. Again the constant is independent of the fixed $D$ for all sufficiently large $Y$. There are $O(\log Y)$ intervals. Together with the prime case this excludes at most $C_1 Z/(D\log Y)$ integers. Choose $D$ so large that $C_1/D<c/2$. Every remaining $u$ is odd and has at most $\log(2Y)/\log z\le 2/\kappa$ distinct prime factors. Each contributes less than $\log_2 D$ to $v_2(\varphi(u))$. This proves (3), for instance with $C_0=\lceil(2/\kappa)\log_2 D\rceil$.

## 3. Inserting the distinguished shift

Use the prime choices in [Section 1 of Counting blocks](crt-density.md#1-many-choices-of-the-crt-primes) with $J=\{1,\ldots,K+1+H\}$, $s_0=\lceil(A+4)\log_2 K\rceil$ and $q_j=2^{s_0+b_j+1}$. Choose $\alpha>30/13$ depending only on $\gamma$ with $2\gamma/\alpha>82/55$. For $j\ne K+1$ the residue class for $p_j$ is $1+q_j/2\bmod q_j$ as before. For the distinguished shift use instead

$$
 p_*=p_{K+1}\equiv1+2^{t+1}\pmod{q_{K+1}}.
$$

This is an odd class and $v_2(p_*-1)=t+1$ for large $K$. The same prime count applies throughout, even on discarding the at most $K+H$ primes already used at each choice. Put $M=\prod_{j\in J}p_j$ and impose $n\equiv-j\bmod p_j$ for all $j$. The additional $H$ shifts cost $O_H(K+\log K)$ in $\log M$. As before $\log_2 M=(\alpha/2)K^2+O_{\gamma,A,H}(K\log K)$ and each $\log p_j=O_{\gamma,A}(K)$.

Set $Q=M/p_*$, $Y=X/p_*$ and $u=(n+K+1)/p_*$. The remaining congruences give one unit class for $u$ modulo $Q$. We have $\log Y/\log Q\to2\gamma/\alpha$ and $\sum_{p\mid Q}1/p=o(1)$ since each prime exceeds $2K^A+2$. Thus the margins $\eta,B$ in Section 2 depend only on $\gamma$. Each $u$ counted in (3) gives $n\in[X,2X]$ and

$$
 t+1\le v_2(\varphi(p_*u))\le t+1+C_0.
$$

This gives $C=1+C_0$. Moreover $Z=X/M$ and $\log Y\asymp K^2$. Among these $\gg Z/K^2$ integers, imposing the other valuation bounds in (2) loses $o(Z/K^2)$ at most. Indeed use [the exceptional-set estimate (9)](crt-density.md#3-uniform-control-of-the-other-prime-factors) with exponent $A+3$ at each of $O(K^A)$ shifts. Outside $J$ use modulus $M$ and inside $J$ divide out the assigned prime and use modulus $M/p_j$. All unit conditions hold since the chosen primes exceed the shift differences. Finally sum over prime choices as in the proof of (1) of that note. The loss $O(K^2)$ in the count per class is absorbed in (1).

## 4. Separating truncations with bounded gaps

Write $F(k)=\sum_{m\ge1}[\varphi(m)]_{2^{k(m)}}2^{-m}$ with nonnegative integer $k(m)$ and least nonnegative residues. Take $k_1,\dots,k_d$ and suppose that for infinitely many $K$ there are integers $0\le t\le K$ satisfying, throughout $X\le m\le 3X$,

$$
 k_i(m)\le t\quad(i<d),\qquad
 t+C<k_d(m)\le(1-\epsilon)K
 \tag{7}
$$

for some fixed $\epsilon>0$. Then $G=\sum_i a_i F(k_i)$ is irrational for any integers $a_i$ with $a_d>0$.

In fact choose $H$ so large that $2^{-H}\sum_{i<d}|a_i|<a_d/2$. Use any $n$ in (1) at each such $K$. As in [Section 5 of Counting blocks](crt-density.md#5-separating-the-truncated-series), with $P=n+K+1$,

$$
 2^nG\equiv 2^{-K-1}\sum_{h\ge0}2^{-h}
 \sum_i a_i[\varphi(P+h)]_{2^{k_i(P+h)}}\pmod1.
$$

Before the factor $2^{-K-1}$, the top term at $h=0$ contributes at least $a_d2^t$ by (2) and (7), and later top terms are nonnegative. Every lower truncation vanishes for $0\le h\le H$ by construction. For $H<h\le\lceil2\log_2 X\rceil$ their total absolute contribution is less than $a_d2^t/2$ by the choice of $H$. Beyond this range all terms together cost $O(X^{-1})$ by $\varphi(P+h)\le P+h$. Thus the scaled expression is positive and $O(2^{-\epsilon K})$. A rational $G$ would force it onto a fixed denominator grid, an impossibility.

For example fix $0<c<\sqrt{143/246}$, choose $246/143<\gamma<1/c^2$ and let $L=C(\gamma)+2$. The numbers

$$
 1,\qquad F\left(\lfloor c\sqrt{\log_2 m}\rfloor+jL\right)
 \quad(j=0,1,2,\ldots)
$$

are linearly independent over $\mathbb Q$, where the argument of $F$ denotes a function of $m$. Indeed the base floor varies by at most one on $[X,3X]$ for large $K$. In any finite relation take $t$ to be the largest value of the lower truncations there, or zero if there are none, and apply (7) after clearing denominators and selecting the sign.

Likewise any common positive scale $f(X)\to\infty$ with $f(X)=o(\sqrt{\log_2 X})$ and $f(m)/f(X)\to1$ uniformly on $[X,3X]$ gives independence with $1$ for a family with distinct positive finite limits $k_i(m)/f(m)\to c_i$. In a finite relation order the limits increasingly, put $c_0=0$ and take $t=\lfloor(c_{d-1}+c_d)f(X)/2\rfloor$. Condition (7) follows, regardless of how slowly $f$ diverges.
