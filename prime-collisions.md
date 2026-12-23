# Repeated tails at prime centers

Let
$$
 S=\sum_{r\ge1}\frac{\varphi(r)}{2^r},\qquad
 T_n=\sum_{r\ge1}\frac{\varphi(n+r)}{2^r}.
$$
Any equality $T_n=T_m$ with $n\ne m$ implies that $S$ is rational, since $T_n-2^n S$ is an integer. The converse holds even when both indices must immediately precede primes. We give quantitative versions for the full series, with no truncation of $\varphi$.

Write $L=\log\log X$, with natural logarithms unless a base is shown. If $S$ is rational, the following hold as $X\to\infty$.

* For all but $o(X/\log X)$ primes $P\in[X,2X]$, the value $T_{P-1}$ occurs at least $(\log X)^{2\log 2-1-o(1)}$ times among the $T_{Q-1}$ for primes $Q$ in this interval. The exponent $2\log 2-1$ is positive.
* There is an explicit choice of bits $h_0,\ldots,h_J$, the same for the whole interval, with $J=O(L\log L)$, for which almost every prime $P$ in the interval has at least
$$
 \exp\big(L(\log L-\log\log L-O(1))\big)
 \tag{1}
$$
representations of the same value
$$
 W_P=\sum_{j=0}^J h_j T_{P+j}
$$
by primes in this interval. The multiplicity in (1) grows faster than every fixed power of $\log X$.

In both cases the proof also counts pairs and works with all integer centers, which improves the multiplicities by a factor of order $\log X$ at the same parameters. When $S$ is irrational both maps are injective, since $W_n-2^n(\sum_j 2^j h_j)S$ is an integer and the bits are not all zero. The remaining problem is to exclude the required repetitions.

## 1. A common divisor on a short block

For sufficiently large $X$ set
$$
 y=\frac{L}{2000\log L},\qquad
 \mu_2=2L,\qquad \mu_p=\frac{L}{p-1}\quad(p>2\text{ prime}),
$$
$$
 e_p=\left\lfloor\mu_p-20\sqrt{\mu_p\log L}\right\rfloor,\qquad
 M=\prod_{p\le y}p^{e_p},\qquad k=e_2.
$$
All exponents in the product are positive. We have
$$
 k=2L-O(\sqrt{L\log L}),\qquad
 \log M=L(\log L-\log\log L+O(1)).
 \tag{2}
$$
Indeed, the prime number theorem with a logarithmic saving and partial summation give
$\sum_{p\le y}(\log p)/(p-1)=\log y+O(1)$ and
$\sum_{p\le y}(\log p)/\sqrt{p-1}\ll\sqrt y$.
Thus the square-root terms cost $O(\sqrt{L\log L}\sqrt y)=O(L)$ in $\log M$. Rounding and the special choice at 2 also change the estimate by at most $O(L)$.

**Block estimate.** For all but $o(X)$ integers $n\in[X,2X]$,
$$
 M\mid\varphi(n+i) \qquad (1\le |i|\le L^2).
 \tag{3}
$$
Among primes $n$ the number of exceptions is $o(X/\log X)$. The omission of $i=0$ allows a prime center without any restriction on the residue of its totient.

Fix $p\le y$ and a nonzero shift in (3). Let $B$ be the least even integer at least $100L$, $Y=X^{1/(4B)}$ and $Z=\exp(L^2)$. For primes $q\le Y$ put $w_q=0$ when $q\le Z$. When $Z<q\le Y$ put
$$
 w_q=
 \begin{cases}
 \mathbf1_{q\equiv1\bmod p},&p>2,\\
 \min(v_2(q-1),\lfloor\log_2 L\rfloor),&p=2.
 \end{cases}
$$
Then $v_p(\varphi(n+i))\ge\sum_{q\mid n+i,\ q\le Y} w_q$, by taking the factors $q-1$ in the totient formula.

Uniformly for $1\le d\le L$, partial summation of the [Siegel–Walfisz theorem, Theorem 11.5 in Kedlaya's notes](https://kskedlaya.org/ant/chapter-11.html) gives
$$
 \sum_{\substack{Z<q\le Y\\q\equiv1\bmod d}}\frac1q
 =\frac{\log\log Y-\log\log Z}{\varphi(d)}+O(L^{-6}).
 \tag{4}
$$
Indeed throughout this range $d\le\sqrt{\log t}$ at the summation variable $t$, and an error $O(t/\log^4 t)$ in the counting function contributes $O((\log Z)^{-3})$. The numerator in (4) is $L-O(\log L)$. The same prime number theorem with $d=1$ supplies the estimates used in (2) and $\sum_{q\le Y}1/q=\log\log Y+O(1)$.

It follows that, with $\mu=\mu_p$,
$$
 A_1=\sum_{q\le Y}\frac{w_q}{q}\ge\mu(1-O(\log L/L)),
 \qquad A_2=\sum_{q\le Y}\frac{w_q^2}{q}\le4\mu.
 \tag{5}
$$
For $p=2$, sum (4) over $d=2^a$, $1\le a\le\lfloor\log_2 L\rfloor$. The first moment uses weights 1 and the second uses weights $2a-1$. The corresponding infinite sums of the main-term coefficients are $2$ and $6$, with first-moment truncation error $O(1/L)$.

## 2. A lower-tail bound with a prime center allowed

Let $s=0$ for all integers and $s=1$ for primes. Write $\lambda=4\sqrt{\log L/\mu}$ and $r_q=1-\exp(-\lambda w_q)$. Consider the weight
$$
 V(n)=\prod_{q\le Y}\left(1-s\mathbf1_{q\mid n}-r_q\mathbf1_{q\mid n+i}\right).
$$
The excluded residues are distinct whenever $r_q>0$ because $q>Z>|i|$. For the centers being counted, $V(n)=\exp(-\lambda\sum_{q\mid n+i,\ q\le Y}w_q)$, since in the prime case $n>Y$.

We claim
$$
 \sum_{X\le n\le2X} V(n)
 \le X\prod_{q\le Y}\left(1-\frac{s+r_q}{q}\right)
       +O(Xe^{-10L}).
 \tag{6}
$$
To see this, exclude $0\bmod q$ if $s=1$, and independently at each $q$ exclude $-i\bmod q$ with probability $r_q$. Then $V(n)$ is the survival probability. Use the upper Bonferroni bound through $B$ exclusions, each exclusion referring to one prime and its whole set of forbidden classes. For $j$ distinct primes the Chinese remainder theorem gives the product of the local excluded proportions times $X$, with error $O(2^j)$. The total rounding error is $O(\sum_{j\le B}(2Y)^j)=O(X^{1/2})$. After taking expectations, the truncated main term differs from the full product times $X$ by at most
$$
 X\frac{(\sum_{q\le Y}(s+r_q)/q)^{B+1}}{(B+1)!}
 \ll Xe^{-10L},
$$
using the next Bonferroni term for independent events of probabilities $(s+r_q)/q$ and the bound $2L+O(1)$ for their sum. This proves (6).

To count failures of $p^{e_p}\mid\varphi(n+i)$, multiply (6) by $e^{\lambda e_p}$. The product contribution is at most
$$
 \frac{O(X)}{(\log Y)^s}
 \exp\left(\lambda(e_p-A_1)+\tfrac12\lambda^2 A_2\right)
 \ll \frac{X L^{-40}}{(\log Y)^s}.
$$
Here $1-e^{-x}\ge x-x^2/2$ for $x\ge0$. By (5) the exponent is at most $(-80+32+o(1))\log L$, uniformly in $p$. The error in (6) remains $O(Xe^{-9L})$ since $\lambda e_p=O(\sqrt{L\log L})$. Summing over at most $2L^3$ choices of prime and shift and using $\log Y\asymp(\log X)/L$ proves (3) in both cases.

## 3. Counting repetitions

Suppose $S$ is rational and let $b$ be the odd part of its reduced denominator. Then $z_n=bT_n$ is an integer for all sufficiently large $n$, and
$$
 z_n=2z_{n-1}-b\varphi(n),\qquad 0<T_n\le n+2.
 \tag{7}
$$
Let $G$ consist of the centers in $[X,2X]$ satisfying (3), either among all integers or among primes. Then $|G|\sim X/(\log X)^s$.

**One tail.** At every $n\in G$, the $k$ consecutive steps of (7) ending at $n-1$ give $2^k\mid z_{n-1}$. Thus there are at most $O_b(X/2^k)$ distinct $T_{n-1}$ on $G$. At a prime $P\in G$ this also gives
$$
 z_P\equiv-b(P-1)\pmod{2^{k+1}}.
$$
In particular, among all primes in $[X,2X]$ the distribution of $z_P$ modulo $2^{k+1}$ approaches the uniform distribution on the even classes in total variation. Indeed the odd classes of $P$ are asymptotically uniform by Siegel–Walfisz, since $2^{k+1}\le(\log X)^2$, and the omitted proportion tends to zero.

**Several tails.** Use the binary digits of $M$, so that
$$
 M=\sum_{j=0}^J h_j2^j,\qquad J=\lfloor\log_2 M\rfloor<L^2.
$$
By iteration of (7),
$$
 bW_n=M z_n-b\sum_{i=1}^J \left\lfloor\frac{M}{2^i}\right\rfloor\varphi(n+i).
 \tag{8}
$$
Thus $M\mid bW_n$ on $G$. Since $0<W_n\le(J+1)(2X+J+2)$, there are at most $O_b(X(J+1)/M)$ distinct $W_n$ on $G$. This uses all the prime powers in $M$ without requiring a period of 2 modulo the odd part of $M$.

Write $F(n)=T_{n-1}$ and $D=2^k$ in the first case, or $F(n)=W_n$ and $D=M/(J+1)$ in the second. In both cases the number of values is $O_b(X/D)$. Cauchy–Schwarz gives
$$
 \#\{(n,m)\in G^2:n\ne m,\ F(n)=F(m)\}
 \gg_b \frac{X D}{(\log X)^{2s}} .
 \tag{9}
$$
The diagonal is negligible since $D/(\log X)^s\to\infty$. Also, the fibers of cardinality less than $D/(L(\log X)^s)$ contain at most $O_b(X/(L(\log X)^s))$ centers altogether. This proves the claimed typical multiplicities by (2). In the first case two primes in one fiber satisfy $T_P-T_Q=Q-P$ by (7).

The pair bound has a finite necessary version. In $W_n$ replace each $T_{n+j}$ by its first $H$ terms, obtaining $W_n^{(H)}$. Every pair counted for $W$ in (9) satisfies
$$
 |W_n^{(H)}-W_m^{(H)}|
 \le (J+1)(2X+J+H+2)2^{-H},
$$
because both remainders are positive and bounded by the right side. Consequently an upper bound $o(XM/((J+1)\log^2 X))$ on the number of such distinct ordered prime pairs at unbounded $X$, for any chosen $H=H(X)$, would prove irrationality. Taking $H=\lceil\log_2(X/M)+3\log_2(J+1)\rceil$ makes the tolerance $O(M/(J+1)^2)$. The largest totient argument used is still $n+J+H=n+\log_2 X+O(\log(J+1))$. The common divisor reduces the number of admissible values, but we do not have the required upper bound on close pairs.
