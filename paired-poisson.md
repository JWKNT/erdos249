# The limiting bias from omitted primes

Keep the [disjoint lists](paired-disjoint.md#1-the-statistic), including their two original positions and signs. There are four arguments at a remote pair for each omitted slot. All four contribute to the Poisson exponent. The limit for the **omitted** sum is unconditional, with no extra hypothesis on the prime factors of shifts of the gap. Transferring it to the short **observed** sum requires control of the phase of the full series.

## 1. Statements

Write $B=\ln m$, $b=\ln 2$, $e(t)=\exp(2\pi i t)$, and make the offset $j$ explicit in the notation for $D$. Put
$$
 T_j(r)=D_{\infty,j}(2r)-D_{L,j}(2r),\qquad
 \rho=\exp(-1/(8b))=0.83498887288\ldots .
$$
Take $r$ uniform on $M$ consecutive members of any arithmetic progression contained in $[N,2N)$ with positive step having all prime factors at most $P$. In particular we may use the whole interval, or one class modulo any $P$-smooth $q\le X^{.7}$ throughout that interval.

**Unconditional Fourier estimate.** Fix $A\ge0$. For $M\ge\exp(2B^2)$, uniformly for integers $1\le |k|\le\exp(A\sqrt B)$,
$$
 \mathbb E_r e(kT_j(r))=
 \exp\left(-\frac2b\left(\frac14+\frac{\ln|k|}{\sqrt B}\right)^2\right)
        +O_A\left(\frac{\ln B}{\sqrt B}\right).                   \tag{1}
$$
This is uniform over all choices of $n,j,G,H$ in the disjoint test. For any $\epsilon>0$ the error in (1) is at most $\epsilon$ for all sufficiently large scales if $M\ge m^{C(A,\epsilon)}$. Thus an error $o(1)$ holds if $\ln M/\ln m\to\infty$.

In the latter case the joint limiting law modulo one of $(T_0,\ldots,T_{11})$ is
$$
             (U,2U,\ldots,2^{11}U),
$$
where $U$ has mass $\rho$ at zero and the remaining mass uniformly distributed on the circle. The offsets share the same random variable.

**Prediction under rationality.** If $S$ is rational, then at every sufficiently large scale, uniformly as above,
$$
 C_i(n,j)=\rho+O\left(\frac{\ln B}{\sqrt B}\right)
                     \qquad (i=0,1).                            \tag{2}
$$
The same holds for averages restricted to the progressions with $M\ge\exp(2B^2)$.

There is also a finite-avoidance implication at large scales. If the two reference starts avoid the forbidden readings for nine times each, and a fraction $f$ of remote pairs have at least one hit during their corresponding nine-time intervals, then
$$
                         C_i(n,j)>.832-2f .                      \tag{3}
$$
This improves the threshold in the disjoint test. It does not establish a violation at unbounded scales.

## 2. Reduction to individual large primes

We adapt the [boundary argument](paired-typical.md#4-uniform-phases-beyond-the-first-cost). Put
$$
 z=|k|X2^{-L},\qquad z_h=z2^{-h},\qquad
 U_0=m\exp((A+2)\sqrt B),\qquad K=\lceil(A+2)\sqrt B/b\rceil .
$$
Here $z\le2m\exp((A+1/4)\sqrt B)$ and $U_0<p_*$. For $u,v\in\{0,1\}$ the four arguments and their signs are
$$
 a_{uvh}=3n-3+j+6rH+3uH+vG+L+h,\qquad \sigma_{uv}=(-1)^{u+v}.
$$
For $h\le 3m$ these lie below $4X$. Since $\Pi\mid3H$, the product $F_P(a_{uvh})$ over the small primes is independent of $r,u$. Set
$$
 c_{vh}=\frac{3n+vG}{X}F_P(a_{uvh}).
$$
By Mertens' product theorem $1/B\ll c_{vh}\ll1$.

For the preliminary estimates assume $M\ge m^5$. At every prime above $P$ other than $p_*$, divisibility of any argument has probability at most $1/p+1/M$. For $P\le w\le U_0$ and any one argument $a$ as above,
$$
 \mathbb E\sum_{p\mid a,\ p>w}\frac1p
        \ll \frac1{w\ln w}+\frac B M+\frac1{p_*}.               \tag{4}
$$
This follows by summing the reciprocal squares of primes, using the prime counting upper bound, and Mertens' estimate up to $4X$. By [the bound on $V$](paired-disjoint.md#2-disjointness-and-exact-cancellation), discarding $K<h\le3m$ from $kT_j$ costs in mean absolute value at most a constant times $z2^{-K}$ times (4) with $w=P$. The infinite tail after $3m$ costs $O(z2^{-3m})$ by $V(a)\le a$. In the first $K$ slots use
$$
 V(a)=aF_P(a)\left(1-\prod_{p\mid a,\ p>P}(1-1/p)\right)-\chi(a).
$$
The $\chi$ terms cancel in $u$. Removing primes above $U_0$ costs at most a constant times $z$ times (4) with $w=U_0$. All these errors are $O_A(\exp(-\sqrt B))$.

Linearizing $1-\prod(1-1/p)$ at the retained primes costs at most the sum of $1/(pp')$ over pairs of distinct dividing primes. Each pair occurs with probability at most $1/(pp')+1/M$. Thus the mean absolute error in $kT_j$ from linearization is
$$
                    \ll z(P^{-2}+B^2/M).
$$
Replacing $a/X$ by $(3n+vG)/X$ in the linear terms costs $O(z B NH/X)$, since the prime reciprocal sum is $O(B)$ and $NH/X=X^{-.2+.1/b+o(1)}$. Consequently
$$
 kT_j(r)=\operatorname{sgn}(k)
   \sum_{u,v}\sum_{h\le K}\sigma_{uv}c_{vh} z_h
          \sum_{\substack{P<p\le U_0\\p\mid a_{uvh}}}\frac1p
        +E(r),\qquad \mathbb E|E|\ll_A \exp(-\sqrt B).           \tag{5}
$$

## 3. Which primes can have two labels?

Use a label $(u,v,h)$ for each of the $4K$ arguments. First discard $P<p\le mB^2$. By summing the prime counting upper bound on dyadic intervals, the probability of discarding any occurrence is
$$
       O\left(K\frac{\ln B}B+\frac{K U_0}M\right)
                        =O_A\left(\frac{\ln B}{\sqrt B}\right).
$$
Among the remaining primes discard every divisor of a difference of two distinct arguments. There are only $O(K)$ distinct differences, of the form
$$
         3(u-u')H+(v-v')G+h-h'.
$$
They are nonzero by [disjointness](paired-disjoint.md#2-disjointness-and-exact-cancellation), or directly by $p_*\nmid G+e$ for $|e|\le3m$, $G>K$ and $3H>K$. Their product in absolute value has logarithm $O(Km)$. Thus the sum of reciprocals of these discarded primes above $mB^2$ is $O(K/B^3)$, and the probability of discarding any such occurrence is $O(K^2/B^3+KU_0/M)$. We discard events here at their probability cost for a bounded exponential, independently of the sizes of their phases.

Let $\mathcal P$ be the remaining primes. At each, the $4K$ labels correspond to mutually exclusive residues in the progression index. Consider the model in which each label has probability $1/p$, with no occurrence otherwise, independently across primes. Write
$$
 w_{uvh}=\operatorname{sgn}(k)\sigma_{uv}c_{vh} z_h.
$$
In this model the expected exponential of the retained sum in (5) is
$$
      \prod_{p\in\mathcal P}
       \left(1+\frac1p\sum_{u,v,h}\left(e(w_{uvh}/p)-1\right)\right).    \tag{6}
$$

Here are details on replacing the actual average by (6). Write the exponential as a product of factors $1+y_p$, where $y_p$ vanishes without an occurrence, $|y_p|\le2$, and $|1+y_p|=1$. Expand in increasing prime order, stopping a term as soon as $R$ factors $y_p$ have been selected and leaving the later factors unexpanded in that term. If there are $D$ occurrences the stopped terms cost at most $2^R\binom DR$. In the independent model $\mathbb E\binom DR\le C_A^R/R!$, since
$$
                     4K\sum_{P<p\le U_0}1/p\le C_A
$$
by partial summation. Each prescription of labels at distinct primes has probability within $1/M$ of its model value by the Chinese remainder theorem. Summing the rounding costs for the terms of order below $R$ and for the bound on the stopped terms proves an error at most
$$
           2(2C_A)^R/R!+O\left((2+8KU_0)^R/M\right).             \tag{7}
$$
Take $R=\lceil B\rceil$ for $M\ge\exp(2B^2)$, since $\ln(2+8KU_0)=B+O_A(\sqrt B)$. Both errors are then $o(B^{-1})$. Alternatively take $R$ large depending only on $A,\epsilon$ and use $M\ge m^{R+5}$ to make (7) smaller than $\epsilon/2$.

## 4. The Poisson exponent and cancellation

The logarithm of (6), using the branch near one for each factor, is
$$
       \sum_{u,v,h}\sum_{P<p\le U_0}\frac{e(w_{uvh}/p)-1}{p}
                     +O_A\left(\frac{\ln B}{\sqrt B}\right).     \tag{8}
$$
The Taylor error is $O(K^2\sum_{p>P}p^{-2})$, and restoring discarded primes here costs at most twice their total model occurrence probability from Section 3. The part with $p>z_h$ costs $O_A(K/B)$ in total, by summing $O(z_h/p^2)$ over primes above $\max(P,z_h)$.

For $P<p\le z_h$ the $-1$ terms in (8) sum to $-\Lambda$, where
$$
 \begin{aligned}
 \Lambda&=4\sum_{h\le K}\sum_{P<p\le z_h}\frac1p\\
        &=\frac4B\sum_{h\ge1}\max(0,\ln(z/P)-bh)+O_A(B^{-1/2})\\
        &=\frac2b\left(\frac14+\frac{\ln|k|}{\sqrt B}\right)^2
                                                 +O_A(B^{-1/2}).
 \end{aligned}                                                   \tag{9}
$$
Indeed the reciprocal sum on a nonempty interval is $\ln(\ln z_h/\ln P)+O(1/B)$, and $\ln(z/P)=\sqrt B/4+\ln|k|+O(1)$. Expanding the logarithm costs $O_A(1/B)$ per slot. In the independent model the number of occurrences below the thresholds $z_h$ has a Poisson limit whenever the leading term in (9) converges. Its mean differs from $\Lambda$ by $o(1)$ and the maximal probability per prime is $O(K/P)=o(1)$, so its probability generating function tends to the Poisson one by the same logarithmic expansion.

For the oscillatory terms at a fixed label use the [Korobov–Vinogradov estimate, Theorem 14.4](https://teorth.github.io/expdb/blueprint/chap-prime_counting_function.html) in the weaker form $\pi(x)-\operatorname{li}(x)\ll x\exp(-(\ln x)^{.55})$. For $z_h>P$, partial summation replaces the sum of $e(w_{uvh}/p)/p$ by
$$
                    \int_P^{z_h} e(w_{uvh}/x)\frac{dx}{x\ln x}
$$
with error $O_A((1+\ln U_0)(1+z/P)\exp(-(\ln P)^{.55}))=o_A(1/B)$. This uses the derivative bound $O((1+z/P)/x^2)$ on the weight. Substitute $t=|w_{uvh}|/x$. The new lower endpoint is $c_{vh}\gg1/B$. The part with $t\le1$ is $O(\ln B/B)$ by absolute values. Above one the positive weight $1/(t\ln(|w_{uvh}|/t))$ is decreasing and $O(1/B)$, so integration against $e(\pm t)$ costs $O(1/B)$. Summing over all labels gives $O_A(\ln B/\sqrt B)$.

Thus the logarithm in (8) equals $-\Lambda+O_A(\ln B/\sqrt B)$. Exponentiating and using (5)–(7) proves (1) and both shorter-interval variants.

## 5. Offsets and the comparison with the observed lists

All fixed nonzero integer harmonics in (1) tend to $\rho$, proving the stated law for $T_0$ by Fourier approximation. Advancing the offset gives the exact recursion
$$
 T_{j+1}(r)=2T_j(r)-2^{-L}\sum_{u,v}\sigma_{uv}V(a_{uv1}),
$$
where $a_{uv1}$ uses offset $j$. For each fixed label the probability that a prime in $(P,U_0]$ occurs is $O_A(B^{-1/2}+U_0/M)$. On the complement the scaled contribution is $o(1)$ in probability by (4). This proves the joint assertion by iteration through the eleven changes of offset.

Finally, by [the exact cancellation and uniform reference error](paired-disjoint.md#2-disjointness-and-exact-cancellation), modulo one we have
$$
 D_{L,j}(2r)-D_{m,j}(i)\equiv
 -T_j(r)-2^j(t_{x_{2r+1}}-t_{x_{2r}}-t_{x_{i+1}}+t_{x_i})
                      +O(1/B).
$$
Under rationality every $t_x$ here is eventually integral, since the order of eight modulo the fixed odd denominator eventually divides $Q_X\mid g$. Taking real parts in (1) proves (2).

For (3), [nine-time avoidance](paired-disjoint.md#4-what-avoidance-requires) gives $\|t_x\|\le(14/1024)8^{-6}$ at each avoiding start. Bound the change of the cosine from $-T_j$ by $2$ on the exceptional pairs and use the Lipschitz bound on all others. This gives
$$
 C_i(n,j)\ge \rho-2\pi\cdot4\cdot2^{11}(14/1024)8^{-6}-2f-o(1)
                         >.832-2f.
$$
No independence of the full-series phase and the omitted sum has been assumed. Controlling their interaction in the actual short lists is still necessary to prove irrationality by this approach.
