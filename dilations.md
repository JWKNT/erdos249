# Dilated carries and the original shifted rows

Write

$$
T_h=\sum_{j\ge1}2^{-j}\varphi(h+j).
$$

If the series in Erdős #249 is rational with odd denominator part $q$, then $qT_h$ is an integer at every sufficiently large index. One might try to produce several independent obstructions in [the lattice of shifted rows](minima.md) by using $qT_{mn+c_m}$ at different dilations $m$. For this to work by direct approximation, a linear combination would have to be very close to the span of the shifted rows. We prove a separation bound even after adjoining the original carry $T_n$ to that span.

The result is unconditional and uses the totient formula at **all** primes. It concerns one offset per dilation on a long interval. It gives no lower bound on the distance after adding arbitrary integer vectors, or after restriction to a sparse selection of columns.

## 1. The projection bound

Fix $A\ge1$. Let $K$ tend to infinity, take $2\le M\le K^A$ and allow arbitrary integer offsets $0\le c_m\le K$ for $2\le m\le M$. Use all integer indices $N\le n<2N$. Let $W$ be the real span of the vectors

$$
 (T_n)_n,\qquad (\varphi(n+j))_n\quad (0\le j\le K).
$$

Write $r=\max_{1\le m\le M}\omega(m)$, where $\omega$ counts distinct prime factors. For $N=\lceil\exp(\sqrt K)\rceil$, all sufficiently large $K$ and arbitrary real $z_m$, we have

$$
\operatorname{dist}_\infty\left(
 \left(\sum_{m=2}^M z_m T_{mn+c_m}\right)_n,W\right)
 \ \ge\
 N\exp\!\left(-C_A(1+\log M)(4^r+\log K)\right)
 \max_{2\le m\le M}|z_m|. \tag{1}
$$

Here and below logarithms are natural except when a base is shown. The factor multiplying $N$ before the maximum in (1) is $\exp(-K^{o(1)})$ because $r!\le K^A$ gives $r=O_A(\log K/\log\log K)$. In particular the lower bound grows for coefficients normalized to have maximum absolute value one.

When $c_m=0$ for all $m\ge2$, one can take $N=\lceil K^{6A+12}\rceil$ and replace the right side of (1) by

$$
 N K^{-(6A+9)}\max_{2\le m\le M}|z_m|. \tag{2}
$$

The intervals in both assertions are chosen to make progression means accurate. This does not prove the corresponding separation on $3K$ consecutive columns.

## 2. Progression means

Let $p$ be a prime in $(10KM,20KM)$, available by Bertrand's postulate. For the estimates in this section assume $N\ge K^{2A+6}$. Define

$$
 \mathcal M_s(g)=\frac pN
 \sum_{\substack{N\le n<2N\\ n\equiv s\pmod p}}\frac{g(n)}{n}.
$$

Then $|\mathcal M_s(g)|\le 2\|g\|_\infty/N$. For $1\le m\le M$ and $0\le u\le3K$, the function $g(n)=\varphi(mn+u)$ satisfies

$$
\mathcal M_s(g)=m\beta_{m,u}
 \left(1-\frac{\mathbf1_{p\mid ms+u}}p\right)
 +O\!\left(\frac{mp\log(3mN)+u}{N}\right),\qquad
\beta_{m,u}=\sum_{\substack{p\nmid d\\(m,d)\mid u}}
 \frac{\mu(d)(m,d)}{d^2}. \tag{3}
$$

Here $(m,d)$ denotes a greatest common divisor. Replacing $g(n)/n$ by $m\varphi(mn+u)/(mn+u)$ costs $O(u/N)$ in the mean. Expand the totient ratio as $\sum_{d\mid mn+u}\mu(d)/d$. For $b=(m,d)$ the divisibility condition is impossible unless $b\mid u$, in which case it prescribes one residue modulo $d/b$. When $p\nmid d$, this leaves $Nb/(pd)+O(1)$ indices. When $p\mid d$, it leaves none unless $p\mid ms+u$, and in that case leaves $Nb/d+O(1)$. The rounding errors summed through $3mN$ give $O(mp\log(3mN)/N)$. Extending both main sums to infinity costs $O(mp/N)$ by $b\le m$. Writing $d=pd'$ in the second sum gives the correction $-\beta_{m,u}/p$ before the outer factor $m$.

The Euler factors of $\beta_{m,u}$ away from $p$ are $1-\ell^{-2}$ for $\ell\nmid m$, $1-\ell^{-1}$ for $\ell\mid(m,u)$ and $1$ otherwise. Consequently

$$
 0<\beta_{m,u}\le\beta_{m,1}\le 1,\qquad
 \beta_{m,u}=\beta_{m,1}\ge1/\zeta(2)\quad\text{if }(m,u)=1. \tag{4}
$$

We will compare residue classes at which individual main terms in (3) change. A root $s=-u/m\bmod p$ corresponds to the rational number $u/m$. Two such roots agree exactly when the rational numbers agree, since the cross products are at most $3KM<p$ and $p>M$.

## 3. Reduction to a triangular system

The identity

$$
 2^K T_n=\sum_{j=1}^K 2^{K-j}\varphi(n+j)+T_{n+K}
$$

allows us to replace $T_n$ in $W$ by $T_{n+K}$. Thus put $c_1=K$, and consider

$$
 D(n)=\sum_{m=1}^M z_m T_{mn+c_m}
           -\sum_{j=0}^K v_j\varphi(n+j),\qquad
 \delta=\|D\|_\infty/N.
$$

The coefficient $z_1$ is unrestricted. By homogeneity it suffices to obtain the lower bounds for $\delta$ when $\max_{1\le m\le M}|z_m|=1$. This normalization includes $m=1$, so undoing it only strengthens the bound with the maximum over $m\ge2$. We can assume $\delta\le1$.

First $\|v\|_\infty\ll p M^2$. Indeed, $T_h\le h+2$, so the sum of shifted totient rows with coefficients $v_j$ has maximum norm $O(M^2 N)$. Choose $j$ attaining $\|v\|_\infty$, and compare (3) at $s=-j$ and at a residue avoiding every $-i$ for $0\le i\le K$. The isolated term has size at least $\|v\|_\infty/(p\zeta(2))$. The total error is

$$
 O\!\left(\frac{K(p\log(3N)+K)}{N}\right)\|v\|_\infty
 =o(\|v\|_\infty/p)
$$

by the lower bound on $N$. The two means are $O(M^2)$, as required.

Truncate every $T_{mn+c_m}$ after $2K$ terms. The total change in $D$ has maximum norm $O(M^2N2^{-2K})$. There exists a residue avoiding all roots of these $2KM$ terms and the $K+1$ ordinary shifts. Compare it to any root corresponding to a rational number $x$ outside $\{0,\ldots,K\}$. By (3), after multiplying the difference by $p$ we get

$$
 \left|\sum_{\substack{1\le l\le M,\ 1\le t\le 2K\\(c_l+t)/l=x}}
     z_l\,l\,2^{-t}\beta_{l,c_l+t}\right|
 \le E_0,\qquad
 E_0=K^{6A+8}\left(\delta+\frac{\log(3N)}N+2^{-2K}\right). \tag{5}
$$

In detail, the bound before absorbing constants is

$$
 O\!\left(p\left[\delta+M^2 2^{-2K}
 +\big(M+(K+1)\|v\|_\infty\big)
       \frac{Mp\log(3MN)+3K}{N}\right]\right),
$$

which is at most $E_0$ for large $K$ by $p<20KM$ and the bound on $v$.

For each $m\ge2$ choose $1\le j_m\le L=2\cdot4^r$ with $(m,c_m+j_m)=1$. For existence, inclusion–exclusion gives at least $L\varphi(m)/m-2^{\omega(m)}$ coprime numbers in this interval, positive since $\varphi(m)/m\ge2^{-\omega(m)}$. Also $L=K^{o(1)}<2K$. Set $j_1=1$. Each root

$$
 x_m=(c_m+j_m)/m
$$

has reduced denominator $m$ and lies outside the ordinary shifts, since $x_1=K+1$. In (5) only multiples $l$ of $m$ occur for $x_m$, with at most one $t$ per $l$. By (4),

$$
 |z_m|\le \zeta(2)\,2^L
 \left(E_0+M^2\max_{\substack{l>m\\m\mid l}}|z_l|\right), \tag{6}
$$

where an empty maximum is zero. A chain of proper multiples in $[1,M]$ has length at most $1+\log_2 M$. Iterating (6) therefore gives

$$
 1\le \exp\!\big(O((1+\log M)(4^r+\log K))\big) E_0.
$$

At $N=\lceil\exp(\sqrt K)\rceil$, both error terms inside (5) are negligible after these factors, proving (1).

## 4. Zero offsets

Keep $c_1=K$ and now take $c_m=0$ for $m\ge2$. Use $j_m=1$ for every $m$. Put $b_m=m\beta_{m,1}|z_m|$. For the root $x_m=1/m$ with $m\ge2$, the possible further terms in (5) are precisely $l=dm,\ t=d$ for $d\ge2$ within the truncation. Since $\beta_{dm,d}\le\beta_{dm,1}$,

$$
 b_m/2 \le E_0+\sum_{\substack{d\ge2\\dm\le M,\ d\le2K}}2^{-d} b_{dm}.
$$

The sum of the weights is at most $1/2$. At $x_1=K+1$, no other slope contributes because $t=l(K+1)>2K$ for $l\ge2$. Thus $b_1\le2E_0$ and every $b_m$ is at most $2E_0$ plus the largest $b_l$ at a proper multiple. It follows that

$$
 1/\zeta(2)\le\max_m b_m\le 2(1+\log_2 M) E_0.
$$

With $N=\lceil K^{6A+12}\rceil$, (5) now gives $\delta\ge K^{-(6A+9)}$ for sufficiently large $K$. This proves (2).

## 5. Enlarging the row space term by term

One alternative is to add the shifted rows of every dilation as constraints. Even after removing common factors from the forms, this uses many independent directions. Among

$$
 (\varphi(mn+c_m+j))_n,\qquad 2\le m\le M,\quad 1\le j\le K,
$$

keep just the rows with $(m,c_m+j)=1$. Their roots have distinct reduced fractions and none is an ordinary shift. These rows together with the ordinary shifts $0,\ldots,K$ are linearly independent for $N\ge K^{4A+6}$. Indeed compare the mean at the root of a coefficient largest in absolute value with an avoiding residue. By (3) and (4), after dividing the relation by that coefficient, the isolated main term has magnitude at least $1/(p\zeta(2))$, while the total error is

$$
 O\!\left(KM\frac{Mp\log(3MN)+3K}{N}\right)=o(1/p).
$$

The number retained for each $m$ is at least

$$
 K\frac{\varphi(m)}m-2^{\omega(m)}
 \ \ge\ \frac K{r+1}-2^r
 \ \gg_A\ \frac{K\log\log K}{\log K},
$$

since the $i$-th distinct prime divisor is at least $i+1$. This rank bound describes a cost of direct termwise expansion. It does not rule out taking other combinations of these constraints.
