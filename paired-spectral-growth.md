# Superpolynomial growth of a first-harmonic class discrepancy

The [neighboring-class estimate](paired-class-lower.md) finds large differences between sums of the actual short lists. Allowing the two classes to be farther apart gives a lower bound exceeding every power of the bit length. The argument uses the **first harmonic** throughout. It does not assume anything about the series or the five readings.

## 1. Result and parameters

Keep the [disjoint lists](paired-disjoint.md#1-the-statistic), including the original strict pair, signs and odd pairing. Write
$$
 t=3n-3+j,\quad e(x)=\exp(2\pi i x),\quad A_t(r)=e(D_L(2r;n,j)),
 \quad B=\ln m,\qquad \delta=10^{-8}.
$$
The allowed $t$ run through a consecutive interval $I$ of length $.078X+O(1)$. The parameters $P=m/10$, $N=\lfloor X^{.8}\rfloor$, $H$, $G$ and $L$ are unchanged.

**Theorem.** For each sufficiently large integer scale $X$ there is $N'$ with $0\le N-N'\le X^{.71}$ such that for every allowed gap and step some $t\in I$, some $P$-smooth modulus $q=X^{.7+o(1)}\le X^{.7}$ and two classes $c,c'$ of equal size on $[N,N+N')$ satisfy
$$
 \left|\sum_{\substack{N\le r<N+N'\\ r\equiv c\bmod q}} A_t(r)
       -\sum_{\substack{N\le r<N+N'\\ r\equiv c'\bmod q}} A_t(r)\right|
                     \ge m^{m^\delta/5}.                            \tag{1}
$$
At unbounded integer scales one can take $N'=N$. A [second bilinear estimate](paired-spectral-all.md) extends this to every sufficiently large integer scale.

The lower bound is still $X^{o(1)}$, within the [upper bound under rationality](paired-smooth-means.md#1-bounds). The advance concerns the size of a discrepancy proved for the actual lists. There is no contradiction to rationality.

Put
$$
 A=\lceil m^\delta\rceil,\quad K=12A,\quad J=10^5 A,\quad
 D=m^J,\quad l=m^A,\quad R=m^{J/2},\quad k=40K.
$$
All quantities $m^{O(A)}$ are $X^{o(1)}$. The proof has three steps.

* If all the indicated differences are small, the phases on an interval of length $R$ admit accurate approximations by sums of rational characters of small denominator.
* We can take the approximations with controlled sixth moments. This allows us to multiply three of them in the exact identity for one entering slot.
* That slot correlates with a function whose frequencies have denominators too large for the three factors together. The correlation survives the approximation errors.

## 2. Smooth steps and the ends of the progression

Take $\mathcal U$ to be all products of $J$ distinct primes in $[.001m,.002m]$ and $\mathcal V$ all products of $J$ distinct primes in $[.003m,.004m]$. Put $S_0$ equal to the product of all primes in these two bands. Then $S_0=\exp((.002+o(1))m)$ by the prime number theorem. The sizes of both sets are at least
$$
       \left(\frac{c m}{BJ}\right)^J
                     =D\,m^{-(\delta+o(1))J},                        \tag{2}
$$
by the binomial coefficient bound. Each element is between $(.001m)^J$ and $D$.

Set $X_0=2^{m-1}$ and take the largest power of two $q_0\le X_0^{.7}/(2D^2)$. Let $M$ be the largest odd multiple of $S_0$ not exceeding $N/q_0$. Use $N'=q_0M$, so $N-N'<2q_0S_0<X^{.71}$ and $M=X^{.1+o(1)}$. For each choice $u\in\mathcal U$, $v\in\mathcal V$ take
$$
              d=2uv,\qquad q=q_0d,\qquad M\equiv d/2\bmod d .
$$
The congruence follows because $M/(uv)$ is odd. These $q$ have the required size and smoothness. For the full interval assertion, all of $q_0,S_0$ stay fixed as $X$ runs from $X_0$ to $3X_0/2$. The value of $N$ increases by at most one at a time and covers an interval of length $\gg X_0^{.8}$. Thus for some $X$ it is an odd multiple of $q_0 S_0$, as needed.

Suppose now that for every allowed $t$, step $q$ just constructed and pair of equal-size classes the left side of (1) is below $m^{A/5}$. Fix any integer $t\in[2.56X,2.58X]$, to be chosen in Section 6. Put $T=\lfloor X^{.13}\rfloor$ and
$$
        x_i=A_t(N+q_0i),\qquad x'_i=A_{t+1}(N+q_0i)
                     \qquad (0\le i<T),
$$
extending the defining formulas beyond the initial range of $r$. These shifts fit since $H=X^{.1/\ln2+o(1)}$ and $Hq_0T=o(X)$. Translation of $i$ by one amounts to translation of $t$ by $6Hq_0$.

Write $\mathcal S$ for the shift on sequences, $(\mathcal S f)_i=f_{i+1}$. For $0\le a<d/2$ the class $N+q_0a\bmod q$ in the chosen interval has $(M+d/2)/d$ terms. Compare the first class with the average over these $d/2$ classes. At the translated time $t+6Hq_0i$, the difference is
$$
      \sum_{j=0}^{(M+d/2)/d-1}\mathcal S^{jd}
           \left(1-\frac2d\sum_{a<d/2}\mathcal S^a\right)x_i,
$$
where all sums over shifts start at zero. Subtract the same expression at $i+dl$. By cancellation of the common terms we obtain
$$
 \mathcal F_d(\mathcal S)=
       (1-\mathcal S^{M+d/2})
       \left(\sum_{j<l}\mathcal S^{jd}\right)
       \left(1-\frac2d\sum_{a<d/2}\mathcal S^a\right).                 \tag{3}
$$
We have $|\mathcal F_d(\mathcal S)x_i|\le2m^{A/5}$ for $0\le i\le T-2M$, and likewise for $x'$, since $dl=o(M)$.

Choose a fixed Lipschitz function $\eta:[0,1]\to[0,1]$ supported on $[1/4,3/4]$, identically one on $[1/3,2/3]$. Put $f_i=\eta(i/T)x_i$, extended by zero outside the interval. The sum of absolute coefficients in (3) is at most $4l$ and its degree is at most $2M$. Replacing $\eta$ by its value at the starting index therefore costs $O(l M/T)=o(1)$, and only indices in the above range can contribute. Hence
$$
                   \sum_{i\in\mathbb Z}|\mathcal F_d(\mathcal S)f_i|^2
                                  \ll T m^{2A/5}.                     \tag{4}
$$
The same holds for $f'$ defined from $x'$.

## 3. Concentration near rational frequencies

Let $\mathfrak M$ be the union on the unit circle of closed arcs of radius $1/D$ around the reduced fractions of denominator at most $m^K$. We claim that for $\alpha\notin\mathfrak M$,
$$
             \mathbb E_{u,v} |\mathcal F_{2uv}(e(\alpha))|^2\gg l,     \tag{5}
$$
where the two parameters are sampled independently and uniformly from their sets.

For $1\le h\le l^3$ take a reduced fraction $a/s$ with $1\le s\le D$ and $|h\alpha-a/s|\le 1/(sD)$ by pigeonholing. Then $s>m^{K-3A}$, since otherwise $a/(sh)$ would put $\alpha$ in $\mathfrak M$. Cauchy–Schwarz in $u$, extending the sum of squares to all integers $1\le u\le D$, gives
$$
 \left|\mathbb E_{u,v} e(huv\alpha)\right|^2
 \ll \frac{D+ \sum_{1\le j\le D}\min(D,1/\|h\alpha j\|)}
           {|\mathcal U|\,|\mathcal V|}.
$$
Indeed each difference of two $v$'s occurs at most $|\mathcal V|$ times and the remaining sum in $u$ is geometric. Distances here are to the nearest integer. In blocks of $\lfloor s/2\rfloor$ consecutive $j$, the points $h\alpha j\bmod1$ are separated by at least $1/(2s)$ by the rational approximation. Thus the numerator is $O((D/s+1)(D+s\ln(2s)))$. By (2) we obtain
$$
     |\mathbb E_{u,v} e(huv\alpha)|
       \ll m^{(\delta+o(1))J}\left(s^{-1}+\ln(2D)/D\right)^{1/2}
       =o(l^{-2}).                                                   \tag{6}
$$
Here $\delta J=.001A$, while $(K-3A)/2=4.5A$.

For either $\theta=0$ or $1/2$, a proportion $\gg1/l$ of the products satisfy $\|uv\alpha-\theta\|\le1/(100l)$. To see this, use the triangular function $(1-\|x-\theta\|/\lambda)_+$ with $\lambda=1/(100l)$. Its Fourier coefficients have absolute values $\lambda(\sin(\pi h\lambda)/(\pi h\lambda))^2$, including $\lambda$ at zero, by convolution of two intervals. Their sum is one and the tail beyond $l^3$ costs $O(1/(\lambda l^3))=O(l^{-2})$. Apply (6).

Choose the one of these two targets for which $|1-e(M\alpha+\theta)|\ge\sqrt2$. On the indicated products the first factor of (3) at $e(\alpha)$ has modulus at least one. The middle sum has modulus $\gg l$ because $d=2uv$. The last factor has modulus $1+o(1)$ since $\|\alpha\|>D^{-1}$ and $d\ge 2(.001m)^{2J}\gg D^{3/2}$. This proves (5). The half-step in the endpoint $M+d/2$ is what allows the choice of sign.

Put $\widehat f(\alpha)=\sum_i f_i e(-i\alpha)$. Averaging (4) and applying Parseval with (5) yields
$$
         \int_{\alpha\notin\mathfrak M}|\widehat f(\alpha)|^2\,d\alpha
                    \ll T m^{-3A/5}.                               \tag{7}
$$

On a block of length $R$ starting at $j$, approximate $f_{j+s}$ by
$$
  g_j^{(0)}(s)=\sum_{\beta} e(\beta s)
     \int_{\|\alpha-\beta\|\le1/D}\widehat f(\alpha)e(j\alpha)\,d\alpha,
                         \qquad 0\le s<R ,
$$
where $\beta$ runs over the arc centers. Their arcs are disjoint since $D>2m^{2K}$. For fixed $s$ Parseval in $j$ bounds the sum over all $j$ of squared errors by
$O(T(m^{-3A/5}+(R/D)^2))$, using (7) and $|e(\alpha s)-e(\beta s)|\le2\pi R/D$ on each arc. Use the same estimate for $f'$. Average over $s$ and over the $\gg T$ origins with block entirely inside $[T/3,2T/3]$. We obtain **one common block** on which $x,x'$ each have root mean square distance $O(m^{-3A/10})$ from the span of the characters of denominator at most $m^K$.

## 4. A projection with bounded moment cost

From now on means and norms use the uniform probability on this block of $R$ indices $i$. For a positive integer $d$ put
$$
 w(d)=\sum_{p^a\parallel d}\left\lceil\frac{a\ln p}{\ln B}\right\rceil,
                    \qquad r_0=\left\lceil\frac{4KB}{\ln B}\right\rceil .
$$
The sum uses exactly the positive prime exponents. The function is subadditive on products and nondecreasing under divisibility. All $d\le m^K$ have $w(d)\le r_0$ for large $m$.
Indeed if $d$ has $j$ distinct prime factors then $j!\le d$, so $j\le 2KB/\ln B$ for large $m$ by $\ln(j!)\ge j\ln j-j$. Conversely $w(d)\le r_0$ gives $d\le m^{5K}$.

Project $x,x'$ orthogonally in the block norm onto the space spanned by characters $e(\beta i)$ whose reduced denominators $d$ have $w(d)\le r_0$. Denote the projections by $g,g'$. We will prove
$$
 \|x-g\|_2+\|x'-g'\|_2\ll m^{-3A/10},
             \qquad \|g\|_6+\|g'\|_6\le m^{o(A)}.                     \tag{8}
$$
The first bound follows from Section 3. To obtain the second we use a resampling argument. The point of rounding the logarithms is to pay a cost exponential in $r_0=o(AB)$.

There are at most $m^{10K}$ different characters in this space. The mean of any nonconstant character of denominator $d$ has modulus at most $d/R$ by a geometric sum. Thus the Gram matrix differs from the identity in operator norm by at most $m^{20K}/R$, using the row sums. Since $\|g\|_2\le1$, the sum of the absolute coefficients of $g$ is at most $2m^{5K}$. Expand all products in the characters on the integers, collecting frequencies modulo one. Write $P_0$ for the operation of retaining frequencies of weight at most $r_0$ in such an expansion. This coefficient selection is distinct from orthogonal projection on the finite block.

Put $h=g^3\bar g^2$ and $\langle u,v\rangle=\mathbb E u\bar v$. Then
$$
 \|g\|_6^6
 =\langle g,h\rangle
 =\langle x,P_0h\rangle+O(m^{62K}/R)
 \le \mathbb E|P_0h|+O(m^{62K}/R),                                \tag{9}
$$
where the inequality takes real parts. Indeed $P_0h$ belongs to the projection space. Every mode of $g\,\overline{(h-P_0h)}$ is nonconstant, of denominator at most $m^{30K}$, and the absolute coefficient sum is at most $(2m^{5K})^6$. This gives the error by geometric sums.

For $0\le\theta\le1$, define a random residue $i_\theta$ from $i$ using the Chinese remainder theorem. Use the least common multiple of the finitely many denominators of $g$. At each prime $p$ in this modulus, with exponent $a_p$, choose a random integer $0\le j_p\le a_p$ with
$$
       \Pr(j_p\ge a)=\theta^{\lceil a\ln p/\ln B\rceil}
                          \quad (1\le a\le a_p).
$$
Fix $i_\theta\equiv i\bmod p^{j_p}$ and take the higher digits independently uniform. All choices are independent across the primes. Conditional expectation $T_\theta$ over this procedure multiplies the character of reduced denominator $d$ by $\theta^{w(d)}$, with factor one at $d=1$. In fact, in the local character of conductor $p^a$, resampling any of its required digits gives mean zero.

Consequently
$$
          \mathbb E_{i,i_\theta}|g(i_\theta)|^6
                 =\|g\|_6^6+O(m^{62K}/R).                           \tag{10}
$$
The constant mode is unchanged and every other coefficient in $|g|^6$ is multiplied by a real number in $[0,1]$, so the same geometric sum estimate applies. This comparison does not require the original integer $i$ to be uniform over the full common period.

The function $T_\theta h(i)$ is a polynomial in $\theta$ of degree at most $s=5r_0$. Its sum of coefficients in degrees at most $r_0$ is $P_0 h(i)$. Interpolate at $\theta=j/s$ for $0\le j\le s$. The sum of the absolute coefficients of the $j$th Lagrange basis polynomial is bounded by $2^s s^s/(j!(s-j)!)$ by the product formula. Summing in $j$ gives at most $(4e)^s$, with $e$ here Euler's number. Hence by (10) and Hölder,
$$
       \mathbb E|P_0h|\le (4e)^s\max_{0\le\theta\le1}\mathbb E|T_\theta h|
          \le (4e)^s\left(\|g\|_6^6+O(m^{62K}/R)\right)^{5/6}.
$$
Since $s=O(KB/\ln B)$, inserting this in (9) proves $\|g\|_6\le m^{o(A)}$, and the argument for $g'$ is identical.

## 5. A restriction on an entering phase

Write $V_P$ for the proper-divisor function $V$ in the disjoint test. By the [one-slot identity](paired-class-lower.md#2-a-change-at-one-entering-slot) we have
$$
 \begin{aligned}
  a_i&=t+6H(N+q_0 i)+L+1,\\
  W_i&=2^{-L}\sum_{\epsilon,\epsilon'=0,1}(-1)^{\epsilon+\epsilon'}
                      V_P(a_i+3\epsilon H+\epsilon'G),\\
  e(W_i)&=x'_i\bar x_i^2 .
 \end{aligned}                                                       \tag{11}
$$
Indeed advancing $t$ doubles each list and drops an integer before adding the last term. The identity uses the actual integer lists.

Consider any set $\mathcal P$ of primes $m<p<m^2$ with $\sum_{\mathcal P}1/p\le1$. All are coprime to $6Hq_0$. For arbitrary unit complex numbers $\gamma_p$ put
$$
      \Psi(i)=\sum_{\substack{\mathcal S\subseteq\mathcal P\\
                                |\mathcal S|=k}}
              \prod_{p\in\mathcal S}\gamma_p
                          (\mathbf1_{p\mid a_i}-1/p).                \tag{12}
$$
Each centered indicator has only nonzero frequencies modulo $p$ and absolute coefficient sum at most one. Thus each product has frequencies with reduced denominator exactly $\prod_{p\in\mathcal S}p>m^k$. The full coefficient sum in absolute value is at most $m^{2k}$. By contrast $g'\bar g^2$ has denominators at most $m^{15K}<m^k$. No product of the two has a constant mode. Geometric summation gives
$$
                 |\mathbb E\,\Psi g'\bar g^2|
                      \ll m^{4k+30K}/R,                             \tag{13}
$$
using the coefficient sum $(2m^{5K})^3$ for the three factors and denominators at most $m^{2k+15K}$ after multiplication.

We have $\|\Psi\|_6\le (C_1k)^k$ with $C_1$ absolute. Indeed put $Z_i=\sum_{\mathcal P}\mathbf1_{p\mid a_i}$. Then $|\Psi|\le (1+Z_i)^k$. The factorial moment of $Z_i$ of order $j\le6k$ is at most $1+m^{2j}/R$ by expanding over ordered distinct primes and counting complete classes with rounding. Ordinary moments of order $j$ are therefore bounded by $2j^j$ for positive $j\le6k$, by grouping the $j$ positions according to equal primes and using at most $j^j$ partitions. This proves the norm estimate.

Use (8) in (11) and (13). Replacing the factors in $x'\bar x^2$ one at a time costs at most the product of the $L^2$ error with the $L^6$ norms of $\Psi$ and the other two factors by Hölder. Thus for the common block we have
$$
      |\mathbb E\,\Psi e(W_i)|
        \ll m^{4k+30K}/R+(C_1 k)^k m^{-3A/10+o(A)}
        \le m^{-A/4},                                                \tag{14}
$$
since $k=480A$ and $\ln k/B=\delta+o(1)$.

## 6. A forced correlation at the entering slot

We choose $t$ once, before the block in Section 3. The estimates in this section will hold on **every** block of $R$ indices in $[0,T)$. Put $Y=X2^{-L}=m^{1+o(1)}$, so $Y/m\to\infty$. Require
$$
          t+L+1\equiv1\bmod\Pi,\qquad z=t2^{-L}.
$$
This fixes $F_P(a_i)=1$ throughout, since $\Pi\mid6H$.

The prime number theorem gives $\gg Y/B$ primes in $[5.13Y,5.15Y]$. Discard primes dividing any nonzero difference of the four arguments in (11). The differences are all nonzero for distinct arguments, since $p_*\mid H$ but $p_*\nmid G$, and at most $O(m/B)$ primes are lost using the product of these differences. Split the interval into $k$ equal parts and keep one part containing $\gg Y/(kB)$ of the surviving primes. Pick $t$ in the prescribed class with $2z$ within $2\Pi 2^{-L}=o(Y/k)$ of its midpoint. This is possible in $[2.56X,2.58X]$ since $\Pi=X^{.1/\ln2+o(1)}$.

Use these retained primes as $\mathcal P$ in (12). They satisfy
$$
       m<p<m^2,\quad 1\ge\lambda:=\sum_{\mathcal P}1/p\gg 1/(kB),
       \qquad |e(z/p)-1|=2-O(k^{-2}).                              \tag{15}
$$
The last estimate uses $p=2z(1+O(1/k))$. The choice of $t$ thus avoids a prime counting estimate in a prescribed short interval.

For any subset $\mathcal J\subseteq\mathcal P$ of size at most $k$, condition on all its primes dividing $a_i$. Write $d_{\mathcal J}=\prod_{p\in\mathcal J}p\le m^{2k}$. The probability is $1/d_{\mathcal J}+O(1/R)$. We claim uniformly
$$
 \mathbb E\left[e(W_i)\mid d_{\mathcal J}\mid a_i\right]
                           =\prod_{p\in\mathcal J} e(z/p)+o(1).        \tag{16}
$$

In fact no forced prime divides any of the other three arguments. At any further prime $p>P$, except $p_*$, divisibility of each argument has conditional probability $1/p+O(m^{2k}/R)$ because $i$ runs on one progression of step $d_{\mathcal J}$ and $p\nmid6H q_0 d_{\mathcal J}$. The conditional probability of any additional prime through $20Y$ in any of the four arguments is
$$
     \ll \sum_{P<p\le20Y}1/p+Y m^{2k}/R=o(1).
$$
Here $\ln(Y/P)=O(\sqrt B)$, so the reciprocal sum is $O(B^{-1/2})$ by the prime counting bound and partial summation. For larger primes the conditional expectation of $Y$ times their total reciprocal contribution is
$$
      \ll Y\left(\sum_{p>20Y}p^{-2}+\frac{B m^{2k}}R+\frac1{p_*}\right)
              =o(1)
$$
by the prime counting bound and Mertens' theorem through $4X$. The last term treats $p_*$ separately.

Use the [sieve identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
$$
 V_P(a)=aF_P(a)\left(1-\prod_{p>P,\ p\mid a}(1-1/p)\right)
                   -\mathbf1_{(a,\Pi)=1}.
$$
The last term costs $O(2^{-L})$ after weighting. Removing the larger primes costs $o(1)$ in mean by the preceding estimate. On the event of no additional smaller prime, the only remaining contribution is from the forced primes at $a_i$. Replacing their product loss by $\sum_{\mathcal J}1/p$ costs $O(k^2/Y)$ after weighting, by summing the pair products.
Replacing $2^{-L}a_i$ by $z$ in the linear sum costs $O(k(HN+Hq_0 T+m)/X)=o(1)$. This proves (16), using the bound two for a difference of unit exponentials on the exceptional event.

For each $p\in\mathcal P$ choose $\gamma_p$ so that $\gamma_p(e(z/p)-1)$ is positive real. For each $\mathcal S$ of size $k$ in (12), expand the product of centered indicators, using (16) for each of its subsets $\mathcal J$. Since $d_{\mathcal J}/R=o(1)$ uniformly, this gives
$$
 \mathbb E\left[e(W_i)\prod_{p\in\mathcal S}\gamma_p
                          (\mathbf1_{p\mid a_i}-1/p)\right]
 =\frac{1}{d_{\mathcal S}}\left(
       \prod_{p\in\mathcal S}|e(z/p)-1|+o(2^k)\right).
$$
Indeed each subset contributes the common scale $1/d_{\mathcal S}$ times its phase, sign and an additive $o(1)$ inside the parentheses. By (15) the main product is $(1-o(1))2^k$. This is why the primes were selected near $2z$ before expanding the centered product.

Finally
$$
          \sum_{|\mathcal S|=k}\frac1{d_{\mathcal S}}
                       \ge (1-o(1))\frac{\lambda^k}{k!}.
$$
In $k$ independent draws with probabilities $1/(p\lambda)$, the chance of a repetition is $O(k^2/(Y\lambda))=o(1)$ by (15). Summing the real parts therefore gives
$$
       \Re\mathbb E\,\Psi e(W_i)\gg \left(\frac{c}{k^2 B}\right)^k
                    =m^{-(2\delta+o(1))k}>m^{-A/4}.
$$
This contradicts (14) on the common block and proves (1).
