# Totients around maximal normalized tails

Put $d(n)=\varphi(n)/n$, $a_n=\varphi(n)/2$ and
$s_N=\sum_{j\ge1}2^{-j}a_{N+j}$. The largest limiting value of
$2s_N/N$ is [the constant $B$](sharp.md#1-the-constant).
The [positive-density construction](odd.md#1-large-tails-at-every-depth)
approaches it on arbitrarily large scales.

**Theorem.** On every sequence $N\to\infty$ with $2s_N/N\to B$,
$$
 d(N-k)\to0\quad(k=0,1,2,\ldots\text{ fixed}),\qquad
 d(N+1)\to1,\quad d(N+2)\to1/2.                              \tag{1}
$$
Consequently $2s_{N-k}/N\to2^{-k}B$ for every fixed $k\ge0$.
In particular two near-maximal normalized tails cannot stay a
bounded positive distance apart.

The reason for the vanishing totients is that in every maximizing
assignment of residues, each nonpositive shift is hit by a positive
proportion of the primes. We give a quantitative version in Section 3.

## 1. Infinite maximizers

Choose a residue $t_p$ modulo every prime $p$ and put
$$
 D_j=\prod_{p:\ t_p\equiv j\bmod p}(1-1/p),\qquad
 H(t)=\sum_{j\ge1}2^{-j}D_j .
$$
The product is defined also for nonpositive $j$ and may vanish.
The supremum of $H$ is $B$. Indeed $H\le B_r+2^{-r}$, where $B_r$
maximizes the first $r$ terms using primes through $r$. A maximizing
assignment there extends with $t_p=0$ for $p>r$ to give $H\ge B_r$.

Along any sequence with $H\to B$, extract a subsequence stabilizing
modulo each prime. For every fixed $j$ the limsup of the products
is at most the product of the limiting assignment, by truncation
at any finite set of primes. Thus the limiting assignment is
maximizing. At every positive $j$ the products must converge to its
$D_j$, since a fixed deficit there cannot be offset at the other
coordinates. Both statements follow by truncating the weighted sum
and then letting its length tend to infinity.

Write $\rho=B-H(t)$. For integers $y\ge j\ge1$,
$$
             D_j^{(\le y)}-D_j\le 2^j(\rho+2^{-y}),             \tag{2}
$$
where the superscript denotes a product truncated at $y$. Move all
primes $p>y$ to class zero. The first $y$ terms can only increase,
and the total possible loss elsewhere is at most $2^{-y}$.

The loss from assigning a prime $p$ to a class $a$ is $L_p(a)/p$,
where
$$
       L_p(a)=\sum_{j\ge1,\ j\equiv a\bmod p}
                          2^{-j}D_j^{(\ne p)}
$$
and the superscript omits the factor from $p$. Changing the class
therefore gives
$$
                  L_p(t_p)\le\min_a L_p(a)+p\rho .             \tag{3}
$$

## 2. Every nonpositive shift attracts many primes

Fix $k\ge0$. We first prove for every infinite maximizer that
$$
             \sum_{p:\ t_p\equiv-k\bmod p}\frac1p=\infty.      \tag{4}
$$
Suppose the sum converges. Then among the complementary primes
choose a finite set $\mathcal L$ with
$\prod_{l\in\mathcal L}(1-1/l)<\eta$, for a small constant $\eta$
depending only on $k$. For a varying prime $p\in[X,2X]$ prescribe
$$
                         p\equiv t_l+k\pmod l\quad(l\in\mathcal L).
$$
This gives a reduced class modulo $Q=\prod_{l\in\mathcal L}l$.
For large $X$ the chosen factors give $D_{p-k}^{(\ne p)}<\eta$.

We claim that for at least half the primes in this progression,
simultaneously for $0\le i<p$, $i\ne k$,
$$
                   D_{p-i}\ge c\frac{2^{-i/2}}{1+|i-k|}        \tag{5}
$$
for an absolute $c>0$ independent of $\mathcal L$. The primes of
$\mathcal L$ hitting $p-i$ divide $i-k$, so their factors have
product at least $1/|i-k|$. For $0\le i\le2X$ put
$$
 R_i(p)=\sum_{\substack{l\le4X,\ l\notin\mathcal L\\
                           p\equiv t_l+i\bmod l}} -\ln(1-1/l),
$$
summing over primes $l$.

Under uniform sampling from primes $p$ in the given progression,
$\mathbb E R_i^2\le C$ with absolute $C$, once $X$ is large in terms
of $Q$. For $l,l'\le X^{1/4}$ distinct and outside $\mathcal L$,
the joint hit probability is $O(1/(ll'))$ by
[Brun–Titchmarsh](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)
at modulus $Qll'$ and the
[prime number theorem at fixed modulus](https://kskedlaya.org/ant/chapter-11.html).
Indeed $\ln(X/(Qll'))\gg\ln X$ and the factor $1/\varphi(Q)$
cancels. Nonreduced hit classes are impossible at these primes.
A single hit has probability $O(1/l)$, so the second moment from
this range is bounded by convergent sums. For the remaining primes
the first moment is
$$
      \ll_Q\frac{\ln X}{X}
           \sum_{X^{1/4}<l\le4X}\frac1l(X/l+1)=o_Q(1/\ln X).
$$
The trivial bound $O(\ln X)$ for the sum of their weights then
suffices for the second moment.

Choose an absolute $A$ so large that
$\sum_{i\ge0} C/(A+i(\ln2)/2)^2<1/2$. On at least half the primes
under consideration, all $R_i\le A+i(\ln2)/2$. This proves (5)
for the truncated products with constant $e^{-A}$. By (2) with
$\rho=0$ and $y=\lfloor4X\rfloor$ the loss is at most $2^{1-2X}$,
negligible even compared with $2^{-X}/(1+2X+k)$.
We may take $c=e^{-A}/2$.

The class $-k$ has first positive hit $p-k$ for $p>k$, so
$L_p(-k)\le 2^{-p}(2^k\eta+o(1))$. Every other class has first
hit $p-i$ with $0\le i<p$, $i\ne k$. By (5) its loss sum is at least
$$
                 2^{-p}c\frac{2^{i/2}}{1+|i-k|}.
$$
The factor after $2^{-p}$ has a positive infimum over $i$.
Fix $\eta$ sufficiently small that $2^k\eta$ is less than half
this infimum. By (3) the unique minimizing class forces
$t_p\equiv-k\bmod p$ on at least half the primes of the chosen
progression in each large dyadic interval. Their reciprocal sum
diverges, proving (4).

## 3. Uniformity and near-maximal assignments

By (4) at $k+1$ the primes complementary to the sum in (4) at $k$
also have divergent reciprocal sum. Thus $\mathcal L$ in Section 2
can always be chosen for a maximizer. In fact there are $Y_k$ and
$\rho_k>0$ such that it can be chosen among primes through $Y_k$
whenever $\rho<\rho_k$. Otherwise take assignments with $\rho\to0$
requiring unbounded cutoffs. Extract a limiting maximizer by
Section 1. Any finite choice for the limit works eventually on the
subsequence, a contradiction.

There are now only finitely many possible progressions. For
$X\ge X_k$ and $\rho\le 2^{-4X}$ the proof of (5) still applies,
since the extra term from (2) is at most $2^{-2X}$. In (3) the
additional $p\rho$ is $o(2^{-p})$ uniformly on the dyadic interval.
Consequently at least $c_k X/\ln X$ primes in $[X,2X]$ have
$t_p\equiv-k\bmod p$ for some $c_k>0$. This proves the uniform
positive proportion for exact maximizers. For $0<\rho\to0$, summing
reciprocals on dyadic intervals up to $X=\tfrac14\log_2(1/\rho)$
gives, for some $\alpha_k>0$,
$$
                   D_{-k}\ll_k(\ln\ln(1/\rho))^{-\alpha_k}.
$$
Indeed each such interval contributes $\gg_k1/\ln X$ to the
reciprocal sum, and $\ln(1-1/p)\le-1/p$.

## 4. The first two shifts and the transfer

For the numerical comparisons, first hits $2,3,5,6,10,12$ at
the primes through 13 give
$B\ge B_{15}\ge384352151/492011520>.781$, as checked by
[the finite audit](rare_audit.py).
For an infinite maximizer $D_1\ge2B-1>1/2$, so $t_2=0$.
For $p\ge3$, the first shift costs at least $D_1/2$ in the loss sum,
whereas class zero costs at most $1/(2^p-1)$. Thus $D_1=1$.
The choice $t_3=2$ would give, already using only 2 and 3,
$$
 H\le\frac56-\frac13\frac{1/8+1/32}{1-1/64}
        <.781<B .
$$
Thus $t_3=0$. The upper bound from 2 alone, with the second shift
kept exact, gives $B\le5/6-1/8+D_2/4$. Hence $D_2/4>1/31$, so
no $p\ge5$ can hit the second shift by comparison with class zero.
This proves $D_2=1/2$.

Take $t_p=-N\bmod p$. Then $D_j=d(N+j)$ for $N+j>0$ and
$H=2s_N/N+O(1/N)$. For every subsequential maximizing limit,
the nonpositive coordinates vanish by (4), and the first two
positive coordinates have the values just proved. Section 1 now
gives (1). The tail limits follow by $2s_{m-1}=s_m+a_m$.

## 5. Concentration under rationality

Suppose $S=\sum_{n\ge1}2^{-n}\varphi(n)$ is rational with odd
denominator part $q$. Let $M$ be powers of two with $M/K\to\infty$
and $M/K^2\to0$. Take midpoint witnesses $y$ as in
[the odd support law](odd.md), attaining that law up to $o(M/K)$
terms. Thus $D=|\operatorname{supp}y|\sim M/(3qBK)$. After a
possible common sign change, all but $o(D)$ positions have positive
sign, and for a uniformly sampled support point,
$$
       n/K\to2,\qquad 2s_{K+n}/(K+n)\to B
                             \quad\text{in probability}.
$$
Indeed $|\sum y_n s_{K+n}|\ge M/(2q)$ by the
[rational identity](law.md#1-rational-lower-bound) and each tail
is at most $B(K+n)/2+1$. Hence the total deficit from $3BK/2$
per term is $o(DK)$.

Writing $F_j(y)=\sum y_n a_{n+j}$, (1) and boundedness after
normalization give, for every fixed $k\ge0$,
$$
 \frac{F_{K-k}(y)}{DK}\to0,\qquad
 \frac{F_{K+1}(y)}{DK}\to\frac32,\qquad
 \frac{F_{K+2}(y)}{DK}\to\frac34 .
$$
At primorial depths $K+1=\prod_{p\le Z}p$ this also forces
$F_0(y)/(DK)\to1$ and $F_1(y)/(DK)\to1/2$ by the uniform comparison
in [the support calculation](rare.md#3-lower-bounds-at-primorial-depths).
Thus the odd-pairing optimum there cannot have bounded current
pairing under rationality.
