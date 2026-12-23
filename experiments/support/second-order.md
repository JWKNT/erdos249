# The cost of pairing one beyond the leading term

The [leading law](law.md) for an exact current pairing of one and
the [odd-pairing law](odd.md) give the same lower limit under
rationality. At the next order, the cost of pairing one has an
extra term from the small values of $\varphi(n)/n$. Its coefficient
is the Mertens product constant $e^{-\gamma}$.

Put
$$
 S=\sum_{m\ge1}2^{-m}\varphi(m),\qquad
 a_n=\varphi(n)/2\quad(n\ge3),\qquad
 s_n=\sum_{j\ge1}2^{-j}a_{n+j},\qquad
 W(n)=2^Ks_n-s_{K+n}.
$$
On $I_K=[K+3,2K+2]\cap\mathbb Z$ let $D_z$ be the least number
of distinct signed columns with current pairing $\sum y_na_n=1$
and weighted residue $\sum y_n W(n)\equiv z\pmod M$. Put
$D_{1/2}=D_{M/2}$ and $D_*=\max_z D_z$. Use the
[constant $B$](sharp.md#1-the-constant), so $2s_m\le Bm+2$.
Let $M=M(K)$ be any power of two satisfying
$$
      t=\ln(K^2/M)\to\infty,\qquad L=\ln t,\qquad
                      M/(KL)\to\infty.                      \tag{1}
$$

**Theorem.** If $S$ is rational with odd part $q$ of its reduced
denominator, then
$$
   \boxed{\displaystyle
      \liminf_{K\to\infty} L\left(\frac{3qBK D}M-1\right)
              =e^{-\gamma}\qquad (D=D_{1/2},D_*).}           \tag{2}
$$
Here $\gamma$ is Euler's constant. If we require only odd
pairing in place of pairing one the right side of (2) is zero.
If $S$ is irrational, both lower limits in (2) equal $-\infty$
for every fixed positive $q$, by the
[irrational upper bound](law.md#3-irrationality-supplies-every-residue).

**Unconditional bound.** Under the stronger growth assumption
$M/(KL^2)\to\infty$, still with $t\to\infty$,
$$
        \liminf_{K\to\infty} L\left(\frac{3BK D_*}M-1\right)
                      \le e^{-\gamma}.                       \tag{3}
$$
Every fixed power range $M\asymp K^\alpha$ with $1<\alpha<2$
meets both conditions. The results concern the lower limit.
The [convex profile](profile.md) describes the other subsequential
limits at leading order, and [atypical depths](rare.md) show
why some depths would have strictly larger costs under rationality.

## 1. Lower bound from the current pairing

Suppose $S$ rational as in (2). For large $K$ the
[prefix formula](law.md#1-rational-lower-bound) gives
$q s_{K+n}\in\mathbb Z$ and $qW(n)\equiv-q s_{K+n}\pmod M$.
Here $M\mid2^K$ eventually. Since $q$ is odd, every midpoint
witness satisfies
$$
                     \left|\sum_n y_n s_{K+n}\right|\ge M/(2q).
$$
Reverse all signs if needed to make the sum positive. The exact
current pairing then becomes $\pm1$. Write $N_+,N_-$ for the
counts of the two signs and $N_0=M/(3qBK)$. By $2s_m\le Bm+2$,
$$
       N_+\ge N_0(1-O(1/K)),\qquad
       B\sum_{y_n=1}(2K+2-n)
             \le (3BK+O(1))N_+-3BK N_0.                     \tag{4}
$$
It suffices for the claimed lower bound to consider
$N_++N_-\le N_0(1+2/L)$, since $e^{-\gamma}<2$. Thus
$\sum_{y_n=1}n/2\ge(1-o(1))K N_0$.

Put $d(n)=\varphi(n)/n$. For $n\le3K$ all but $o(K e^{-t})$
integers satisfy
$$
                         d(n)\ge(e^{-\gamma}-o(1))/L.          \tag{5}
$$
Indeed let $Z(n)=\sum_{p>t,\ p\mid n}1/p$ over primes and
$\lambda=t\ln t/2$. Expanding into nonnegative terms and
counting multiples gives
$$
  \sum_{n\le3K} e^{\lambda Z(n)}
  \le3K\prod_{t<p\le3K}\left(1+\frac{e^{\lambda/p}-1}{p}\right)
  \le3K\exp(O(\sqrt t\ln t)).
$$
The last inequality uses $e^{\lambda/p}-1\le\sqrt t\,\lambda/p$
and $\sum_{j>t}j^{-2}\ll1/t$. The count with $Z(n)>4/L$ is
$\ll K\exp(-2t+o(t))$. Use Mertens' product theorem
$\prod_{p\le t}(1-1/p)\sim e^{-\gamma}/\ln t$ and
$\prod_{p>t,p\mid n}(1-1/p)\ge1-Z(n)$ to get (5).
Since $K e^{-t}=3qB N_0$, the exceptions cost $o(K N_0)$
in the sum of $n/2$. Hence
$$
        (K+1)N_-+1\ge\sum_{y_n=1}a_n
                     \ge(e^{-\gamma}-o(1))K N_0/L .
$$
Together with (4) this proves the lower bound in (2) for both
minima. For odd pairing alone the first inequality of (4) still
gives the lower bound zero.

## 2. Two sets of positions at the same depth

We will use the [all-depth correction](correction.md) in
$[1.1K,1.8K]$. For all large $K$ we can correct both coordinates
by any integers of magnitude $O(bK)$ on $O(b)$ signed positions
in this interval whenever $1\le b\le\ln K$. Split both targets
into $O(b)$ parts of size at most $K$ and avoid all previously
used correction positions. Their number is below $K/(\ln K)^2$.

Take an [infinite maximizing assignment](maxima.md#1-infinite-maximizers)
of first hits $h_p\in[1,p]$ for $B$. Thus
$$
            \sum_{j\ge1}2^{-j}
                \prod_{p:\ h_p\equiv j\bmod p}(1-1/p)=B .
$$
For all sufficiently large primes $p$,
$$
                            h_p>p/2.                         \tag{6}
$$
Indeed the total loss in the first $p-1$ shifts from primes
$\ge p$ is at most $2^{1-p}$ since those terms with the larger
factors omitted sum to at most $B_{p-1}\le B$ and later terms
have total weight $2^{1-p}$. A hit at $j\le p/2$ would alone
lose at least $2^{-p/2}/p^2$, since the product over smaller
primes is at least $1/p$.

Take $X\to\infty$, $Y=(\ln X)/10$ and choose $K\in[X,2X]$ with
$$
                     K\equiv-h_p\pmod p\qquad(p\le Y).
$$
The Chinese remainder theorem applies since
$\prod_{p\le Y}p=X^{1/10+o(1)}$ by the
[prime number theorem](https://dlmf.nist.gov/27.12).
This choice precedes evaluation of $t$ and $L$ at $K$,
so no regularity of $M(K)$ is required.

Set $y=t/20$, $\delta=L^{-2}$ and take any power of two
$b=2^r$ with $L=o(b)$, $b\le L^2$. Thus $r\asymp\ln L$,
$r=o(y)$ and $y\le Y$ eventually. In the interval
$$
                (2-\delta)K<n<(2-\delta/2)K
$$
we can find two sets $\mathcal H,\mathcal C$, each of size
at least $K e^{-t/4}$, with all $n,n+r$ distinct and in $I_K$,
having the following properties. Put $A=3B/2$, $c=e^{-\gamma}$.
$$
 \begin{array}{c|cc}
 & a_n/K & s_{K+n}/K\\ \hline
 \mathcal H & (c+o(1))/L  & A+o(1/L)\\
 \mathcal C & 1+o(1)      & o(1)
 \end{array}                                                   \tag{7}
$$
The estimates are uniform over their respective sets.

For $\mathcal H$ take $n\equiv0\pmod p$ for $p\le y$.
These primes give the Mertens product
$(c+o(1))/L$ since $\ln y=L-O(1)$. In the first $r$ weighted
ratios $2^{-j}d(K+n+j)$, the sum using only factors through $y$
is at least $B-2^{-r}$ by the maximizing assignment. The
remaining primes will cost at most $\delta$ on the positions
we keep. Then $1/b=o(1/L)$, $n/K=2+O(\delta)$ and the tail
bound $2s_m\le Bm+2$ give the desired estimate.

For $\mathcal C$ prescribe $n\not\equiv0\pmod p$ at
$p\le y$, with one specific residue at each prime. Among
$2r<p\le y$ the sum of prime reciprocals is
$(1+o(1))\ln\ln y$ by Mertens' estimate and $r\asymp\ln L$.
Take $J=\lfloor(\ln\ln y)^{1/3}\rfloor$. Eventually $J\le r$,
and $J(J+1)=o(\ln\ln y)$. Allocate disjoint sets of these
primes to $j=1,\ldots,J$ with reciprocal sum at least $J$
for each, by greedy selection. At each allocated prime impose
$n\equiv-K-j\pmod p$ for its assigned $j$. This is nonzero
by (6) and $j\le r<p/2$. Use residue 1 at unallocated primes.
This gives $d(K+n+j)\le e^{-J}$ through $J$, proving the last
entry of (7) since the remaining weights sum to $2^{-J}$
and the normalization error is $O(1/K)$.

In either progression the modulus is
$Q=\prod_{p\le y}p=\exp((1+o(1))t/20)$
and there are $\gg\delta K/Q$ candidates. The mean of
$$
      \sum_{m\in\{n,K+n+1,\ldots,K+n+r\}}
                       \sum_{p>y,\ p\mid m}1/p
$$
is $O((r+1)(1/y+Q\ln K/(\delta K)))=o(1/L^2)$ by counting
one class per shift and prime, since $t\le\ln K$ eventually.
Discarding $o(1)$ of each progression ensures the sum is at
most $\delta$, finishing (7).

Each progression has size exceeding $K e^{-t/4}$ by a factor
tending to infinity even after these deletions. Select
$\lceil K e^{-t/4}\rceil$ positions from the first. Remove
these and their translates by $\pm r$ from the second, then
select the same number there. Within each set $Q>r$ prevents
overlap with its own translates. The endpoint margin $\delta K/2$
exceeds $r$.

## 3. Unconditional use of both sets

Assume $M/(KL^2)\to\infty$. Choose $b=2^r$ in Section 2
to satisfy also
$$
                            b=o(M/(KL)).                     \tag{8}
$$
This is possible by rounding down to a power of two the
geometric mean of $L$ and $\min(L^2,M/(KL))$.

Within either set select $b$ unused parameters $n_1,\ldots,n_b$
whose labels $W(n_i)\bmod M$ lie in one interval of length
$\delta K$. This is possible whenever more than
$(b-1)(1+M/(\delta K))$ unused parameters remain.
Writing $[n]$ for a unit column, the signed vector
$$
                    [n_1+r]-\sum_{i=1}^b[n_i]
$$
has weighted residue represented by
$$
                b s_{K+n_1}-s_{K+n_1+r}+O(b\delta K).
$$
Indeed this follows from the [long difference](sharp.md#4-a-long-difference)
by iterating $W(n+1)-2W(n)\equiv a_{K+n+1}\pmod M$ and
replacing $b$ copies of $[n_1]$. By (7) and $1/b=o(1/L)$,
in units $bK$ the blocks of the displayed sign from $\mathcal H$
and **opposite** sign from $\mathcal C$ have the estimates
$$
 \begin{array}{c|cc}
 &\text{current pairing}&\text{weighted representative}\\ \hline
 \mathcal H & -(c+o(1))/L  & A+o(1/L)\\
 \mathcal C & 1+o(1)       & o(1)
 \end{array}                                                   \tag{9}
$$

For a nonnegative centered target take one $\mathcal H$ block
at each step. Then add one $\mathcal C$ block if the running
current pairing in units $bK$ is less than $-1/2$. The pairing
starts at zero and stays in $[-1,1]$ at the end of every step.
Indeed each $\mathcal H$ change is negative with magnitude
less than $1/4$ eventually, and any compensation lies between
$3/4$ and $5/4$. After $N$ steps the number of $\mathcal C$
blocks is at most
$$
                     (c+o(1))N/L+O(1)
$$
by summing (9). The weighted increase in units $bK$ is at least
$N(A-o(1/L))-O(1)$, and each full step is positive and bounded.
Stop at the first crossing. For a negative target reverse the
signs of the resulting vector. Since the target has magnitude
at most $M/2$ we use at most
$$
      \left(1+\frac{c+o(1)}L\right)\frac{M}{3BK}+O(b)
$$
positions, including $O(b)$ exact corrections to pairing one
and the weighted residue. Indeed the error at crossing and the
remaining pairing correction are each $O(bK)$, and the factor
$(b+1)/b$ is $1+o(1/L)$. Throughout, the pigeonhole threshold
plus the number of positions used is
$O(b(1+M/(\delta K)))=o(K e^{-t/4})$, by $M/K=K e^{-t}$
and $b\le L^2$. Thus the sets suffice. The error $O(b)$ is
$o(M/(KL))$ by (8). This gives (3).

## 4. Rational upper bound

Assume (1) and rationality. Take $b$ in Section 2 anywhere in
the stated range, for instance the largest power of two at most
$L^2$. Use single columns in place of blocks. Take a centered
representative of $qz\bmod M$, reversing signs at the end for
a negative target. A negative column from $\mathcal H$ gives
positive representative $q s_{K+n}$ for its weighted coordinate
multiplied by $q$, and a positive column from $\mathcal C$ gives
$-q s_{K+n}$. In units $K$ for the current pairing and $qK$ for
the weighted representative, (9) now holds by (7). The same
stopping procedure uses at most
$$
         \left(1+\frac{c+o(1)}L\right)\frac M{3qBK}+O(1)
$$
positions uniformly in $z$. Both residuals are bounded in
their respective units.

For $q>1$ reserve $q-1$ positions in $[1.84K,1.85K]$ in one class
modulo the order of 2 modulo $q$. Their $qs_{K+n}$ are all
congruent modulo $q$ to the same unit by the prefix formula.
Add the needed number of these to make the weighted residual
divisible by $q$. Division then gives an ordinary correction
modulo $M$ of size $O_q(K)$, since $q$ is odd. For $q=1$ no extras
are needed. The remaining current correction is also $O_q(K)$.
Use the bounded corrections in $[1.1K,1.8K]$. These cost
$O_q(1)=o(M/(KL))$ by (1), giving the upper bound in (2).

For just odd pairing omit $\mathcal C$ and ignore current drift.
Use only negative $\mathcal H$ columns or their simultaneous
reversal. The weight per position is $A+o(1/L)$ in units $qK$.
After the same division step a pairing correction of zero or
one suffices. This gives the stated zero in place of $e^{-\gamma}$.
