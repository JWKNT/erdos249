# A power saving in the absolute error on adjacent positions

Let $S=\sum_{n\ge1}2^{-n}\varphi(n)$, $a_n=\varphi(n)/2$,
$s_i=\sum_{j\ge1}2^{-j}a_{i+j}$ and
$A_m(i)=\sum_{j=0}^{m-1}2^j a_{i-j}\bmod2^m$.
We use the following adjacent test, with coprime positive weights
$v,w$ and prime parameter $p$:
$$
 \begin{aligned}
 v A_k(n)-w A_k(n-1)&\equiv 2^{k-1}\pmod{2^k},\\
 |v s_n-w s_{n-1}|&<\tfrac12p^{1-\alpha}.                     \tag{1}
 \end{aligned}
$$
Use $n=p$ or a neighbor of $p$. In all results there are
$\gg p/\ln p$ legal depths giving odd current pairing by the
[adjacent depth argument](adjacent-criterion.md#1-a-common-depth-and-a-single-real-phase).

**Logarithmic precision.** For a positive proportion of primes
$p$, one can take
$$
 n\in\{p-1,p\},\qquad
 k\le\lceil\log_2(2p)\rceil,\qquad
 \alpha=0.677,\qquad \max(v,w)<p^{0.677}.
$$
Thus the absolute error in (1) is below $\tfrac12 p^{0.323}$.
Using the more recent preprint cited below, any fixed
$\alpha<0.679$ close enough to $0.679$ works at infinitely
many primes.

**Prescribed bit.** Fix
$$
          \tfrac12<\alpha<1-\tfrac12 e^{-1/4}=0.6105996\ldots
$$
and any $\eta>0$. There is a $c=c(\alpha,\eta)>0$ such that at
every sufficiently large integer $X$, for **any** choice of
$1\le m\le c\sqrt{\ln X}$, at least $X^{1-\eta}$ primes
$p\in[2.46X,2.51X]$ satisfy the following. For every integer
$m\le M\le p/3$ one can achieve (1) with
$$
 n\in\{p,p+1\},\qquad m\le k\le M,\qquad
       \max(v,w)<p^\alpha\max(1,\lceil2p/2^M\rceil).           \tag{2}
$$
Both possible pairs pass through the same endpoint $p$.
For fixed $m$ we get $\gg_{m,\alpha} X/\ln X$ such primes.

For example at $\alpha=0.61$ we get error below
$\tfrac12p^{0.39}$ even at **exactly one bit**, at height
below $p^{1.61}$. At height below $p^{0.61}$ we can keep this
error and allow up to $\lceil\log_2(2p)\rceil$ bits with any
of the stated lower cutoffs. Both conclusions include dyadic $S$
if that case occurs. The power saving is relative to $p$.
The bound does not force a vanishing error divided by $2^k$.

## 1. Passing from a large factor to an adjacent pair

The [two adjacent tests](adjacent-factor.md) use the elementary
fact that two failed approximations must satisfy an exact
determinant equation. A prime $q>\sqrt p$ dividing $p-1$
cannot divide $\varphi(p-1)$. Thus the tests at $p-1,p$
with height below $p^\alpha$ and logarithmic precision cannot
both fail when $q>p^\alpha$. Use $Q=p^\alpha$ in that result.
The first claim now follows from
[Baker–Harman, in the form of Kurlberg–Pomerance, Lemma 19](https://www.impan.pl/shop/en/publication/transaction/download/product/82225#page=13).
The variant for infinitely many primes uses
[Li, Theorem 1](https://arxiv.org/pdf/2508.18285#page=2)
with shift $-1$ and a fixed sufficiently small loss in the
exponent.

For the prescribed bit we will instead arrange
$$
 \begin{gathered}
    2^m\Vert p-1,\qquad
    2^m\mid a_{p+1},\qquad 2^m\mid a_{p-j}\quad(1\le j\le m),\\
    q\mid p-1,\qquad q>p^\alpha\quad(q\text{ prime}).           \tag{3}
 \end{gathered}
$$
Then $q\nmid a_{p+1}$. Indeed $q\nmid p+1$, and a prime
$r\mid p+1$ with $r\equiv1\bmod q$ would give
$(p+1)/r<q$ and $(p+1)/r\equiv2\bmod q$, so $p+1=2r$.
This would make $a_{p+1}=(r-1)/2=(p-1)/4$ with valuation
$m-2$ when $m\ge2$. When $m=1$, $4\mid p+1$ precludes such
an odd prime $r$ for large $p$.

The labels at $p-1,p,p+1$ are $0,2^{m-1},0$ modulo $2^m$.
So condition (2) of [the general transfer](adjacent-factor.md#1-a-general-transfer)
holds for $p,p+1$ at every cap $M\ge m$, and the first
differing bit is at least $m$. The factor $q$ gives $Q_*\ge q$
there. Taking $Q=p^\alpha$ proves (2), once we supply (3).

## 2. A progression for the low bits

Write $L=\ln X$. Choose $\epsilon>0$ small, with
$\epsilon<\min(1/1000,\eta/2)$, and $\beta=1/2-4\epsilon$.
Choose a smooth function $0\le w\le1$ supported in
$(2.46,2.51)$, writing $W=\int w$ and $\ell=0.05$. Make
$\epsilon$ small and $W$ close enough to $\ell$ that
$$
       \beta+\frac{2\ell}{W}
           \ln\frac{1-\epsilon-\beta}{1-\epsilon-\alpha}<1 .    \tag{4}
$$
This is possible since the limiting expression is
$1/2+2\ln(1/(2(1-\alpha)))<1$.

Set $d=\lfloor c\sqrt L\rfloor$. Use the
[auxiliary prime selection](gap-two-labels.md#1-choosing-auxiliary-primes-with-small-total-character-sums)
at this $d$ with weight $w$. For each $1\le m\le d$ choose
distinct primes $r_j$, $j=-1,1,\ldots,m$, congruent to
$1\bmod 2^{d+1}$ in $[2^{40d},2^{40d+1}]$ such that
$$
 \sum_{\substack{\chi\ \mathrm{primitive}\\
         f_\chi\le X^{1/100},\ r_j\mid f_\chi}}
       |\mathcal P(\chi)|\le 2^{-20d},\qquad
 \mathcal P(G)=\frac1X\sum_{p\ \mathrm{prime}}(\ln p)w(p/X)G(p)
$$
where $f_\chi$ is the conductor. Indeed there are
$\gg 2^{39d}/d$ candidates by the prime-power progression
estimate cited there, and primitive summability deletes only
$O(2^{20d} L)$.

Impose
$$
 \begin{aligned}
   p&\equiv1+2^m\pmod{2^{m+1}},\\
   p&\equiv j\pmod {r_j}\quad(j=-1,2,\ldots,m),\qquad
   p\equiv1+r_1\pmod{r_1^2}.
 \end{aligned}
$$
This is one reduced class $b\bmod R$, where
$R=2^{m+1}r_1^2\prod_{j\ne1}r_j\le X^\epsilon$
for small enough $c$. The prime-power formula gives the first
line of (3). The only primes of $R$ dividing $p-1$ are two and
$r_1$, with exact exponents $m,1$. Put
$I=\varphi(R)\mathbf1_{p\equiv b\bmod R}$. We have
$$
                         \mathcal P(I)=W+o(1) .                \tag{5}
$$
Indeed each character in $I$ has coefficient of modulus one.
All whose conductor meets one of the $r_j$ together cost
$O((d+1)2^{-20d})$, even with the square in $R$. The rest
give exactly the normalized class for $2^{m+1}$. Use the
[prime number theorem in this class](gap-two-labels.md#2-the-conditional-law-is-unchanged-in-the-limit).
Its modulus has logarithm $O(\sqrt L)$ and primitive real
conductors dividing it divide eight.

For the assertion at fixed $m$, choose distinct **fixed**
$r_j>m+2$, $r_j\equiv1\bmod2^{m+1}$ by Dirichlet's theorem.
Then (5) follows directly for the resulting fixed modulus.

## 3. Counting prime factors through the distribution level

For primes $L^{20}<r\le X^\beta$ with $r\nmid R$, we claim
$$
 \sum_r\left|\mathcal P(I\mathbf1_{p\equiv1\bmod r})
             -\frac{\mathcal P(I)}{r-1}\right|=o(1).            \tag{6}
$$
Expand the extra condition in characters. A nonprincipal
character modulo $r$ combines with a character from $I$ to
give a primitive twist of conductor $f=ra$ with $a\mid R$,
up to induction which does not affect these prime values.
The factor $r$ is the unique prime of $f$ outside $R$, so
a primitive twist occurs just once, with weight $1/(r-1)$.
Through $f\le X^{1/100}$ the sum is $O(L^{-20})$ by
[primitive summability](prime-transfer.md#1-a-summable-estimate-for-primitive-twists).
On larger dyadic ranges $U<f\le2U$ the weight is
$O(X^\epsilon/U)$. The [Vaughan bound as used in the progression estimate](scaled-anchors.md#12-sieve-errors-in-the-progression)
bounds the contribution by
$$
     \ll L^4 X^\epsilon
         (U^{-1}+X^{-1/2}U+X^{-1/3}U^{1/2}+X^{-1/6}).
$$
Since $X^{1/100}/2\le U\le X^{1/2-3\epsilon}$, summation
gives (6). Thus the total weighted contribution of these first
powers to $\mathcal P(I\ln(p-1))$ is at most
$(W\beta+o(1))L$ by (5) and $\sum_{r\le y}(\ln r)/(r-1)=\ln y+O(1)$
over primes.

The primes of $R$ contribute $O(d+\ln r_1)=o(L)$ by the exact
exponents. For $r\nmid R$ and $r^k\le X^{1/5}$, the
[Montgomery–Vaughan Brun–Titchmarsh inequality](https://dms.umontreal.ca/~andrew/PDF/Book.To1.4.pdf#page=44)
in the interval of length $\ell X$ gives
$$
             \mathcal P(I\mathbf1_{r^k\mid p-1})
                      \ll 1/\varphi(r^k).
$$
Summing with weight $\ln r$ over the remaining first powers
$r\le L^{20}$ and all $k\ge2$ in this range costs $O(\ln L)$.
For $k\ge2$, $X^{1/5}<r^k\le3X$, drop the progression and
count multiples, at total cost
$$
 \ll R L^2 \sum_{\substack{k\ge2,\ X^{1/5}<r^k\le3X}}
           r^{-k}
 \ll R L^3 X^{-1/10}=o(1).
$$
Indeed for each $k$ one can sum over all integers
$r>X^{1/(5k)}$, separating the first term and bounding the
rest by integration, and there are $O(L)$ choices of $k$.

## 4. The larger factors

For $X^\beta<r\le(3X)^\alpha$ prime, we have $r\nmid R$.
Brun–Titchmarsh at modulus $Rr$ bounds the weighted first
powers from these primes by
$$
 \begin{aligned}
 \sum_r(\ln r)\mathcal P(I\mathbf1_{r\mid p-1})
 &\le 2\ell (L+O(1))
            \sum_r\frac{\ln r}{(r-1)\ln(\ell X/(Rr))}\\
 &\le \left(2\ell\ln\frac{1-\epsilon-\beta}{1-\epsilon-\alpha}
                       +o(1)\right)L .
 \end{aligned}
$$
For the last line use $R\le X^\epsilon$ and partial summation
of the same prime sum as in Section 3. But
$\mathcal P(I\ln(p-1))=(W+o(1))L$. Thus (4) leaves
$\gg L$ for primes $q>(3X)^\alpha$. Each $p$ supplies at most
$O(L)$ in $\ln(p-1)$ and has normalized weight at most
$O(R L/X)$. Consequently $\gg X/(R L)$ primes meet (3).
This proves the stated counts.
