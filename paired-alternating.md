# Alternating sums on the disjoint lists

Take the [disjoint progression](paired-disjoint.md#1-the-statistic) and use length $m$ throughout. The omitted tails satisfy strong bounds on alternating sums and on differences of sums in smooth residue classes. In particular the root mean square over the initial position is $O(1/\sqrt{m\ln m})$, independently of the number of pairs summed. The tail estimates are unconditional. Rationality would give the same bounds for the centered proper-divisor labels.

## 1. Statement

Keep $P=m/10$, $\Pi$, $p_*$, $H$, $N$, $G$, $V$, $Z_k$ and $D_k$ from the disjoint construction, including its strict pair and odd pairing. Write
$$
 t=3n-3+j,\qquad 4\mid n,\quad .852X\le n\le .878X,\quad 0\le j\le11 .
$$
Thus $t$ runs over an interval $I$ of consecutive integers of length $.078X+O(1)$. Write $\|f\|_2^2=|I|^{-1}\sum_{t\in I}|f(t)|^2$ and $\operatorname{ctr}(z)\in[-1/2,1/2)$ for the representative of $z$ modulo one. For even $2\le M\le 2N$ and $i=0,1$ put
$$
 \begin{aligned}
 A_M(t)&=\sum_{r=N}^{N+M-1}(-1)^r
      \operatorname{ctr}(D_m(2r)-D_m(i)),\\
 E_M(t)&=\sum_{r=N}^{N+M-1}(-1)^r
                    (D_m(2r)-D_\infty(2r)).
 \end{aligned}                                                   \tag{1}
$$
The arithmetic observable is $A_M$. Its product by $2^m$ is integral. We also allow replacing the alternating operator in both definitions by either of
$$
    \sum_{k=0}^{M-1}(-1)^k f(a+qk),\qquad
    \sum_{k=0}^{M-1}\big(f(a+qk)-f(b+qk)\big)                     \tag{2}
$$
on the same functions of $r$, with all indices in $[0,3N]$. The first sum allows **any positive integer step** $q$ and requires even $M$. For the second sum require $|a-b|<q$ and every prime factor of $q$ at most $P$. In this case $M$ can also be odd. Write $\mathcal W_r$ for the chosen operator. The bounds hold separately for every such choice, fixed as $t$ varies. All starts still fit in the scan since $NH=o(X)$.

**Bounds.** Uniformly over the stated parameters,
$$
     \sup_{t\in I}|E_M(t)|\ll 1+\frac{\ln M}{\ln m},\qquad
                     \|E_M\|_2\ll\frac1{\sqrt{m\ln m}} .          \tag{3}
$$
If $S$ is rational, then $A_M(t)=E_M(t)$ for all sufficiently large scales. This is exact even for long sums. Indeed $D_\infty(2r)-D_\infty(i)$ is then integral by [affine cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation) and $Q_X\mid g$. The uniform $O(1/\ln m)$ error at length $m$ precludes wrapping in each centered difference. Every operator has zero total weight, so the reference error drops out. See the [finite test](paired-alternating-finite.md) for certified comparisons.

There is a quantitative truncation of (3). Write $U=\Pi p_*$, $F_U(v)=\prod_{p\mid U,\ p\mid v}(1-1/p)$ over primes, $\Delta_s f(v)=f(v+s)-f(v)$ and
$$
 f_R(v)=v F_U(v)\sum_{\substack{1<d\le R,\ d\mid v\\(d,U)=1}}\frac{\mu(d)}d,
 \qquad
 E_{M,R}(t)=2^{-m}\sum_{h=1}^m 2^{-h}
        \mathcal W_r\big[(\Delta_G\Delta_{3H} f_R)(t+6Hr+m+h)\big].
$$
For $P\le R\le4X$,
$$
       \|E_M-E_{M,R}\|_2
          \ll \frac1{\sqrt{R\ln m}}+ m\sqrt{N/X}.                \tag{4}
$$
The cutoff applies to the original Möbius divisors, before reducing any fractions. For $R=m(\ln m)^4$ this keeps only primes and
$$
             \sup_{t\in I}|E_{M,R}(t)|\ll\frac{\ln\ln m}{\ln m}.
                                                                    \tag{5}
$$

## 2. Linear expansion

By the [formula for $V$](paired-disjoint.md#2-disjointness-and-exact-cancellation), $V(v)+\varphi(v)$ is affine on every progression of step $3H$. The same is true of $vF_U(v)$ since $U\mid3H$. Thus $\mathcal W_r\Delta_G\Delta_{3H}$ kills both functions at $v=t+6Hr+m+h$. Multiplicativity gives $\varphi(v)=vF_U(v)+f_{4X}(v)$ for $v\le4X$. The minus sign in $D_m-D_\infty$ cancels the sign on $\varphi$ in $V$. All arguments for $1\le h\le m$ lie below $4X$. For $h>m$, $V(v)\le v$ bounds the remaining tail by $O(1/X)$ per pair, so
$$
                     E_M=E_{M,4X}+O(N/X).                        \tag{6}
$$

Every contributing $d$ is odd and coprime to $6H$. Take $q=1$ in (1). For a fixed slot $v=t+c+6Hr$ the factor $F_U(v)$ is constant in $r$. On $r=a+qk$, the test $d\mid v$ selects either no indices or one class of $k$ modulo $d/(d,q)$. This modulus is odd, so in an alternating sum the selected terms alternate in sign. For a difference of two sums the smoothness of $q$ gives $(d,q)=1$, so both progressions select one class modulo $d$ and the counts differ by at most one on every prefix. Thus in all cases
$$
              |\mathcal W_r[v\mathbf1_{d\mid v}]|\ll X .
$$
For the difference apply partial summation with common weight $t+c+6H(a+qk)$. The remaining $6H(b-a)$ on the second class costs $O(HN)$ since $M|b-a|=O(N)$.

Through $m(\ln m)^4<P^2$ the sum of $1/d$ on these rough divisors $d>1$ is $O((\ln\ln m)/\ln m)$ by the prime counting upper bound on dyadic intervals. This proves (5).

For (3) put $Y=\max(P,M)$. Write each squarefree $d=d_0d_1$ with $d_0\mid q$ and $(d_1,q)=1$. In a difference of two sums $d_0=1$. In an alternating sum $d_0\mid v$ is constant as a condition on $k$, and $q\le 3N$ since $M\ge2$. The total loss from summing over $d_0$ is at most
$$
    \prod_{\substack{p\mid q\\p>P}}(1+1/p)
       \le \exp\big(O(m/(P\ln P))\big)\ll1.
$$
Thus it suffices to sum over $d_1$ coprime to $q$, allowing $d_1=1$. Those supported on primes through $Y$ cost at most a constant times
$$
                   \prod_{P<p\le Y}(1+1/p)\ll\ln Y/\ln P
$$
by Mertens' theorem. For $d_1$ having a prime factor above $Y$, sum absolute values at each slot $v$. There the sum of $1/d_1$ is at most
$$
         \prod_{\substack{p\mid v\\p>P}}(1+1/p)
                  \sum_{\substack{p\mid v,\ p\nmid Uq\\p>Y}}1/p.
$$
The product is bounded since $v$ has $O(m/\ln P)$ prime factors above $P$. Each prime in the sum hits at most once per progression since the step is coprime to it. Through $mY$ their reciprocal sum is $O(1)$ by Mertens' theorem. Above $mY$ the product of the $M$ arguments has logarithm $O(mM)$, so their reciprocal sum is also $O(1)$. This proves the uniform bound.

## 3. Two estimates used in the mean square

For $D\ge P$ there are $O(D/\ln P)$ integers in $[D,2D)$ avoiding all primes through $P$. Here is an elementary sieve proof. Set $z=\min(P,D^{1/6})$, $J=\sum_{k\le z}\mu^2(k)/\varphi(k)\gg\ln z$ by the positive density of squarefree integers. Define $y_k=\mu(k)/(J\varphi(k))$ for $k\le z$ and zero otherwise. Put $\lambda_d=d\sum_{j\le z/d}\mu(j)y_{dj}$. Then $\lambda_1=1$, $|\lambda_d|\le d$, and $\sum_{d:\,k\mid d}\lambda_d/d=y_k$ by inversion. Majorize the indicator by $(\sum_{d\mid v}\lambda_d)^2$ and count multiples. The bound is
$$
 D\sum_{d,e}\frac{\lambda_d\lambda_e}{[d,e]}+O(z^4)
       =D\sum_k\varphi(k)y_k^2+O(z^4)=D/J+O(z^4),
$$
using $\sum_{k\mid(d,e)}\varphi(k)=(d,e)$. This suffices since $\ln z\gg\ln P$.

We use the following form of the large sieve with $e(x)=\exp(2\pi i x)$. For distinct reduced fractions $\alpha\in[0,1)$ of denominators below $2D$,
$$
       \left\|\sum_\alpha c_\alpha e(\alpha t)\right\|_2^2
                   \ll (1+D^2/X)\sum_\alpha |c_\alpha|^2.         \tag{7}
$$
Indeed these points have disjoint open arcs of length $1/(4D^2)$ centered at them. For $T(x)=\sum_{t\in I}u_t e(tx)$ bound $|T(\alpha)|^2$ by its arc average plus the integral of $2|TT'|$ on that arc. Summing, Cauchy–Schwarz and Parseval give $\sum_\alpha|T(\alpha)|^2\ll (D^2+X)\sum_t |u_t|^2$. Duality gives (7).

## 4. High divisors in mean square

Expand $\mathbf1_{d\mid v}=d^{-1}\sum_{j=0}^{d-1} e(jv/d)$ for $R<d\le4X$. The zero frequency drops out after applying the two differences and $\mathcal W_r$ to $vF_U(v)$. For every other frequency in reduced form $u/l$, its coefficient in the divisor sum has absolute value at most
$$
             \sum_{d>R,\ l\mid d}d^{-2}
                     \ll \frac1{l\max(l,R)} .                    \tag{8}
$$
Here $(l,U)=1$ and $l>P$.

For each fixed $c=m+h+\delta$ with $\delta\in\{0,G,3H,G+3H\}$, factor out $F_U(t+c)$. In $2^{-m}v=2^{-m}(t+c)+2^{-m}6Hr$ treat the two terms separately, factoring out $2^{-m}(t+c)$ in the first term. The factors removed are bounded independently of $X$. In either sum the remaining weight $w(r)$, equal to $1$ or $2^{-m}6Hr$, has bounded magnitude and total variation. Consequently
$$
 \sum_{\substack{1\le u<l\\(u,l)=1}}
   |\mathcal W_r[w(r)e(6Hru/l)]|^2 \ll l\min(l,M).              \tag{9}
$$
For alternating sums, partial summation and the geometric series bound each modulus by a constant times $\min(M,1/\|6Hqu/l+1/2\|)$, where the inner norm denotes distance to an integer. Put $l'=l/(l,q)$. Over all $u\bmod l$ the arguments modulo one are $1/2+j/l'$ for $j\bmod l'$, each with multiplicity $l/l'$, since $(6H,l)=1$. As $l'$ is odd the distances are at least $1/(2l')$, with $O(1)$ per interval of length $1/l'$ before multiplicities. Thus the sum of squares is
$$
 \ll (l/l')\sum_{j=1}^{l'}\min(M,l'/j)^2
 \ll l\min(l',M)\le l\min(l,M).
$$
For the difference the smoothness condition gives $(6Hq,l)=1$. Use the two progressions separately with distances $\|6Hqu/l\|\ge1/l$, obtaining (9) in this case too.

In a band $D\le l<2D$ the sieve count, (8) and (9) bound the sum of squared coefficients by
$$
                       \ll\frac{\min(D,M)}
                                   {\max(D,R)^2\ln P}.
$$
Apply (7) and sum the resulting norms for $D=P,2P,4P,\ldots$ through $4X$. The term from $1$ in (7) costs $O(1/\sqrt{R\ln P})$ by two geometric sums on either side of $R$. The term from $D^2/X$ costs $O(\sqrt{N/X})$ per band. There are $O(m)$ bands. The four values of $\delta$ and the sum of weights $2^{-h}$ cost a bounded factor. This proves (4) by (6). At $R=P$ the truncated sum vanishes, which gives (3).
