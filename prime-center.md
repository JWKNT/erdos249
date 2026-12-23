# A prime with prescribed neighboring totient divisibilities

At a prime $P$ the identity $\varphi(P)=P-1$ lets us prescribe any even residue of the totient modulo a power of two. We combine this with the prime choices in [Counting blocks](crt-density.md) to arrange divisibility at other shifts. The extra step is to discard primes from those choices to prevent exceptional zeros for the final modulus.

## Proposition

Fix $A\ge 1$, $C\ge 1$ and $0<\delta<13/30$. Let $K$ tend to infinity through positive integers, take $X$ with $\log_2 X\asymp K^2$, and let $(x,x+L]\subseteq[X,2X]$ have length $L=X^{1-o(1)}$. Choose a set $\mathcal H$ of at most $CK$ distinct nonzero integers $h$ with $|h|\le K^A$, and integers $1\le e_h\le CK$ satisfying

$$
 E=\sum_{h\in\mathcal H}e_h
 \le \left(\frac{13}{30}-\delta\right)^2\log_2 X.
 \tag{1}
$$

For any integer $0\le r\le CK$ and any even integer $a$, there are at least

$$
 L\,2^{-E-r-O_{A,C,\delta}(K\log K)}
 =2^{\log_2 X-E-o(\log X)}
 \tag{2}
$$

primes $P\in(x,x+L]$ such that

$$
 P\equiv1+a\pmod{2^r},\qquad
 2^{e_h}\mid\varphi(P+h)\quad(h\in\mathcal H).
 \tag{3}
$$

In particular $\varphi(P)\equiv a\bmod 2^r$. The choices of shifts, exponents, interval and residue may depend on $K$. Implied constants may also depend on the comparison constants for $\log_2 X\asymp K^2$. The estimates are uniform once these, the fixed parameters and the rate in the length hypothesis are fixed. Logarithms without subscripts are natural.

## 1. The prime choices

Write $b=13/30$, $\alpha=1/(b-\delta/2)$ and $s=\lceil(A+4)\log_2 K\rceil$. For each $h\in\mathcal H$ set $q_h=2^{s+e_h+1}$. Use the set of primes

$$
 q_h^\alpha<p\le 2q_h^\alpha,\qquad
 p\equiv1+q_h/2\pmod{q_h}.
$$

Since $\alpha>30/13$, [Section 1 of Counting blocks](crt-density.md#1-many-choices-of-the-crt-primes) gives at least $c_\alpha q_h^{\alpha-1}/\log q_h$ such primes, using [Chen, Gupta and Li, Corollary 1.5, arXiv v2](https://arxiv.org/pdf/2507.08296v2#page=4). Each set has cardinality $\gg K^2$, every prime exceeds $2K^A+2$, and $v_2(p-1)=s+e_h$.

After the deletions specified below, choose distinct $p_h$ from the respective sets, and put

$$
 M=\prod_{h\in\mathcal H}p_h,\qquad
 w=\max(r,s),\qquad R=2^w M.
$$

The empty product is 1. Use the Chinese remainder theorem to specify the class

$$
 P\equiv-h\pmod{p_h}\quad(h\in\mathcal H),\qquad
 P\equiv1+a\pmod{2^w}.
 \tag{4}
$$

This is a unit class since $0<|h|<p_h$ and $a$ is even. The prime-power formula for $\varphi$ gives (3) for every prime in this class. For every selection,

$$
 \log_2 R=\alpha E+O(K\log K),\qquad
 \log P^+(R)=O(K),
 \tag{5}
$$

where $P^+(R)$ is the largest prime divisor. As $\alpha(b-\delta)^2<b-\delta$, (1) implies $R\le X^{b-\delta}$ for large $K$.

## 2. Removing possible exceptional conductors

Put $\Delta=\sqrt{\log K}/\log X$. Consider all primitive Dirichlet characters of conductor at most $3X$ having a zero with real part at least $1-\Delta$ and imaginary part of magnitude at most $3X$. The [log-free zero density estimate of Klurman, Mangerel and Teräväinen, Lemma 8.1](https://archive.mpim-bonn.mpg.de/id/eprint/4591/1/mpim-preprint_2021-33.pdf#page=25) bounds the number of these characters by

$$
 \ll ((3X)^3)^{(12/5+1/10)\Delta}
 =\exp(O(\sqrt{\log K}))=K^{o(1)}.
$$

Here their parameters are $Q=T=3X$ and $\sigma=1-\Delta$. The estimate counts zeros with multiplicity, including any exceptional real zeros. For each listed conductor having an odd prime factor, delete one such factor from **all** the sets in Section 1. Even after also discarding the at most $CK$ primes used in previous choices, the cardinality bound there still holds with a smaller constant. No listed conductor with an odd prime factor can divide any resulting $R$.

To cover conductors that are powers of two, take $q_*=2^{\lceil(C+1)K\rceil}$, a multiple of every $2^w$ in use for large $K$. By [Thorner and Zaman, equation (2.4) and the criterion immediately before (3.2)](https://arxiv.org/html/2108.10878v2), the product of the Dirichlet $L$-functions modulo $q_*$ has no exceptional zero for sufficiently large $K$, since the radical of $q_*$ is 2. Up to height $3X$ its zero-free width is at least

$$
 \frac{c}{\log q_*+(\log(3X))^{2/3}(\log\log(3X))^{1/3}}
$$

for some absolute $c>0$. The ratio of this width to $\Delta$ tends to infinity. This covers all power-of-two conductors dividing $R$, including conductor 1 via the principal character. Indeed passing from a primitive character to an induced one introduces Euler factors whose zeros have real part zero.

Consequently for every retained $R$ the product $\prod_{\chi\bmod R}L(z,\chi)$ has no zeros in

$$
 \Re z\ge1-\Delta,\qquad |\Im z|\le3X.
 \tag{6}
$$

## 3. Primes in the retained classes

Apply the smooth-modulus part of [Chen, Gupta and Li, Corollary 1.4, arXiv v2](https://arxiv.org/pdf/2507.08296v2#page=4) with modulus $R$, interval length $L$, left endpoint $x$ and any fixed $0<\epsilon<\delta/4$. We use the corollary for the family of retained moduli, for which the zero-free bound holds uniformly. Their initial divisor condition allows $q_1=R$. In detail,

$$
 R< L/x^{17/30-\epsilon},\qquad
 P^+(R)\le x^{13/30-\epsilon/2}/R,\qquad
 L/\varphi(R)\ge x^{17/30+\epsilon}
$$

by (5) and $L=X^{1-o(1)}$. The required height $x^{\epsilon/3}(x/L)^{1+o(1)}$ is less than $3X$. By (6) the zero-free width at that height times $\log x$ is at least $\Delta\log x\to\infty$, uniformly over the retained moduli. Thus the sum of the von Mangoldt function in (4) over this interval is asymptotic to $L/\varphi(R)$. Prime powers of exponent at least two contribute at most $O(\sqrt X\log^2 X)$ for each selection, by dropping the progression condition. Hence (4) supplies

$$
 \gg \frac{L}{R\log X}
$$

primes for each selection.

Finally sum the lower bound over the choices of $p_h$. The sum is at least

$$
 \frac{cL}{2^w\log X}
 \prod_{h\in\mathcal H}\frac{c_\alpha'}{q_h\log q_h}
 \ge L\,2^{-E-r-O(K\log K)}
$$

for positive constants $c,c_\alpha'$, since $w\le r+s$. Each $P$ has multiplicity at most $(\log_2(3X))^{|\mathcal H|}$ because each $p_h$ divides $P+h$. Dividing by this bound proves (2).
