# A matching lower bound on shorter intervals

Let $a_n=\varphi(n)/2$ for $n\ge3$, $T_m=\sum_{j\ge1}2^{-j}\varphi(m+j)$ and $3\le B\le\lceil N/2\rceil$. For some absolute $C$ and all positive integers $K,N$ satisfying
$$
 N\ge C K^2\log^2(2K)
$$
we have
$$
 \boxed{\displaystyle
 \min_{v\in\mathbb R^K}
 \left(\sum_{n=B}^{N}\left|T_{n+K}-\sum_{j=1}^K v_j a_{n+j}\right|^2\right)^{1/2}
 \asymp N^{3/2}/\sqrt K .}
 \tag{1}
$$
The upper bound follows from [the short-interval estimate](short-distance.md), which applies even for $N\ge K$. Here we lower the $N\ge K^4$ threshold in [the earlier lower bound](carry-distance.md). The case of the $3K$ columns $K+3\le n\le 4K+2$ remains open for the lower bound.

Write $e(x)=\exp(2\pi i x)$ and let $E$ denote the forward shift. We separate the Ramanujan frequencies at a small constant times $\sqrt N$. On the low frequencies we need a lower bound allowing a linear function of $n$ at each frequency. The other frequencies will be estimated in groups, each costing $O(N)$ times the coefficient norm of the polynomial acting on the sequence.

## 1. Two estimates for separated frequencies

Let $I=[\lceil N/2\rceil,\lfloor 3N/4\rfloor]\cap\mathbb Z$. Suppose $\mathcal A$ is a finite set of frequencies on the circle with pairwise circular distances at least $\Delta>0$. For arbitrary complex $u_\alpha$,
$$
 \sum_{n=0}^{L}\left|\sum_{\alpha\in\mathcal A}u_\alpha e(n\alpha)\right|^2
 \ll (L+1+\Delta^{-1})\sum_{\alpha\in\mathcal A}|u_\alpha|^2 .
 \tag{2}
$$
This follows by the Fejér kernel argument in [Section 3 of the short-interval proof](short-distance.md#3-applying-the-polynomial-on-a-short-interval), with the weight $2(1-|n|/H)_+$ and $H=\lceil 2(L+1+\Delta^{-1})\rceil$. Its Fourier sum is $O(H/(1+H^2\|x\|_{\mathbb R/\mathbb Z}^2))$ and the absolute row sums are $O(H)$. Taking adjoints and conjugating gives
$$
 \sum_{\alpha\in\mathcal A}|U(e(\alpha))|^2
 \ll(L+1+\Delta^{-1})\|U\|_2^2
 \qquad (\deg U\le L),
 \tag{3}
$$
where $\|U\|_2$ denotes the Euclidean coefficient norm.

For $N$ sufficiently large and $N\Delta$ larger than an absolute constant, we also have
$$
 \sum_{n\in I}\left|\sum_{\alpha\in\mathcal A}
 (u_\alpha+(n/N)v_\alpha)e(n\alpha)\right|^2
 \gg N\sum_{\alpha\in\mathcal A}(|u_\alpha|^2+|v_\alpha|^2).
 \tag{4}
$$
To see this, insert weights $\psi(n/N)$ on the left for a fixed nonzero smooth $0\le\psi\le1$ supported inside $(1/2,3/4)$. For $j=0,1,2$ the sums
$$
 S_j(x)=\sum_n \psi(n/N)(n/N)^j e(nx)
$$
satisfy $|S_j(x)|\ll N/(1+N^2\|x\|_{\mathbb R/\mathbb Z}^2)$. In fact the trivial bound is $O(N)$ and multiplication by $(1-e(x))^2$ replaces the weights by second differences of total absolute value $O(1/N)$. At $x=0$ the matrices $(S_{i+j}(0)/N)_{0\le i,j\le1}$ converge by Riemann sums to the positive definite Gram matrix of $1,t$ under $\psi(t)\,dt$. Thus the diagonal blocks give at least a constant times the right side of (4). In each row the absolute sum from other frequencies is
$$
 \ll N\sum_{l\ge1}(N l\Delta)^{-2}\ll N(N\Delta)^{-2},
$$
by ordering the neighbors on either side. This is absorbed by the diagonal blocks, proving (4).

## 2. A lower bound on the low frequencies

Let $W$ be any real polynomial of degree at most $K+1$. Set
$$
 f(n)=\varphi(n)/n,\qquad
 f_D(n)=\sum_{q\le D}\beta_q\sum_{h\bmod q}^{*}e(nh/q),\qquad
 \beta_q=\frac{\mu(q)}{q^2}\prod_{p\nmid q}(1-p^{-2}).
$$
The star denotes reduced residues, including $h=0$ at $q=1$. In particular $|\beta_q|\asymp q^{-2}$ for squarefree $q$ and $\beta_q=0$ otherwise. Choose $D=\lfloor c\sqrt N\rfloor$ with $c>0$ an absolute constant small enough for (4) at $\Delta=D^{-2}$. Increase $C$ so that $D\ge4K$. Put
$$
 \mathcal E=\sum_{q\le D}|\beta_q|^2
 \sum_{h\bmod q}^{*}|W(e(h/q))|^2 .
$$
For $b(n)=n f_D(n)$,
$$
 (W(E)b)_n=\sum_{q\le D}\beta_q\sum_{h\bmod q}^{*}
 e(nh/q)\big(nW(\xi)+\xi W'(\xi)\big),\qquad \xi=e(h/q).
$$
The reduced fractions are $D^{-2}$-separated. Applying (4) and keeping just the coefficient of $n/N$ yields
$$
 \|W(E)b\|_{\ell^2(I)}\gg N^{3/2}\sqrt{\mathcal E}.
 \tag{5}
$$

We will use the coefficient bound
$$
 \mathcal E\gg K^{-2}\|W\|_2^2 .
 \tag{6}
$$
Indeed, there are $\gg K$ squarefree integers $q$ in $(2K,4K]$. The number of nonsquarefree integers in the interval is at most $2K\sum_{j\ge2}j^{-2}+O(\sqrt K)$ by a union bound over square divisors $j^2\le4K$. For bounded $K$ one may also use a prime in this interval. Each such squarefree $q$ exceeds $\deg W$, so
$$
 \sum_{h=0}^{q-1}|W(e(h/q))|^2=q\|W\|_2^2 .
$$
Sum these identities with weights $q^{-4}$. A fraction in lowest terms with denominator $d$ can occur only at multiples of $d$, and $d$ is squarefree. Its total weight is at most $d^{-4}\zeta(4)\ll|\beta_d|^2$. The resulting left side is therefore $O(\mathcal E)$ and the right side is $\gg K^{-2}\|W\|_2^2$.

## 3. Frequencies above the cutoff

We claim that $r(n)=n(f(n)-f_D(n))$ satisfies
$$
 \|W(E)r\|_{\ell^2(I)}\ll N\log(2N)\|W\|_2 .
 \tag{7}
$$
First group the terms $D<q\le N^2$ into intervals $Q<q\le\min(2Q,N^2)$ with $Q=2^jD$, $j\ge0$. Within a group the frequencies are separated by at least $1/(4Q^2)$. Apply (2) with $L=N$ to the two terms in the formula preceding (5), using $n\le N$ outside the sum with $W(\xi)$. Then use (3) with $L=K+1$ on both $W(x)$ and $xW'(x)$. As $\|xW'\|_2\le(K+1)\|W\|_2$ and $|\beta_q|\le Q^{-2}$, the squared norm for this group is at most a constant times
$$
 (N+Q^2)Q^{-4}(K+1+Q^2)
 (N^2+(K+1)^2)\|W\|_2^2
 \ll N^2\|W\|_2^2 .
$$
Here $Q\ge D\gg\sqrt N$ with fixed $c$. The triangle inequality over $O(\log(2N))$ groups gives the required bound.

For the remainder use the divisor coefficient bound (3) of [the short-interval proof](short-distance.md#1-finite-mean-square-approximation) at cutoff $N^2$. This algebraic identity and coefficient bound hold for every cutoff, independently of the averaging range of the mean-square estimate there. For $m\le2N$,
$$
 |m(f(m)-f_{N^2}(m))|\ll m\,\tau(m)/N^2\ll N^{-1/2},
$$
where $\tau(m)\le 2\sqrt m$ counts the divisors. This covers every $m=n+j$ for $n\in I$, $0\le j\le K+1$. After applying $W(E)$ the remainder has norm on $I$ at most $O(\|W\|_1)=O(\sqrt{K+2}\,\|W\|_2)$. This proves (7).

By (6), the ratio of the right side of (7) to $N^{3/2}\sqrt{\mathcal E}$ for nonzero $W$ is at most a constant times $K\log(2N)/\sqrt N$. This is uniformly as small as desired by increasing $C$ in (1), since $\log(2N)/\sqrt N$ decreases for large $N$. Hence (5), (7) and $2a=b+r$ on the relevant indices give
$$
 N^{3/2}\sqrt{\mathcal E}\ll\|W(E)a\|_{\ell^2(I)} .
 \tag{8}
$$

## 4. Returning to the tail

For arbitrary real $v_1,\ldots,v_K$ put
$$
 G_n=T_{n+K}-\sum_{j=1}^K v_j a_{n+j},\quad
 W(x)=2x^{K+1}-(2-x)\sum_{j=1}^K v_j x^j,\quad
 P(z)=z^{K+1}W(1/z).
$$
Then $(2-E)G=W(E)a$ on $I$ by the tail identity $2T_m-T_{m+1}=2a_{m+1}$. Both $I$ and $I+1$ lie in $[B,N]$. Write $\|G\|_2$ for the norm on that full interval. Since $P(1/2)=2$ and $|P|=|W|$ on the unit circle, (6) and (8) imply
$$
 \|P\|_2\ll K N^{-3/2}\|G\|_2,\qquad
 \sum_{q\le K^{3/5}}\frac{\mu^2(q)}{q^4}
 \sum_{h\bmod q}^{*}|P(e(h/q))|^2\ll N^{-3}\|G\|_2^2 .
$$
These are the two inputs to [Sections 3–4 of the earlier lower bound](carry-distance.md#3-sampling-on-most-short-arcs), with an improved coefficient bound. The rest of that proof uses no further restriction on $N$. In detail, for $D_*=\sqrt K N^{-3/2}\|G\|_2$ the coefficient bound gives $\max_{|z|=1}|P(z)|/D_*\ll K$, and the sampling inequality there gives
$$
 \int_0^1\log^+\big(|P(e(x))|/D_*\big)\,dx\ll1.
$$
The Poisson inequality at $1/2$ now gives $\log(2/D_*)\ll1$, proving (1) for large $K$. For the finitely many small $K$, use $2=|P(1/2)|\le(4/3)^{1/2}\|P\|_2$ directly and adjust the absolute constant.
