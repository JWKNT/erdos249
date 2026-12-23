# Exact midpoints and closer tails by comparing words of valuations

Fix $0<\eta<1$. Write $L=\ln X$, $B=\ln L$, and let $1\le h\le B/100$
be any integer. There is a sufficiently small $c=c(\eta)>0$ such that
at every sufficiently large $X$ the following holds with
$$
 D=\lfloor c\sqrt{LB/h}\rfloor,\qquad
 P=\prod_{p\le(\eta/8)L}p.
$$
Use $a_n=\varphi(n)/2$, $s_e=\sum_{i\ge1}2^{-i}a_{e+i}$ and
$A_m(e)=\sum_{i=0}^{m-1}2^ia_{e-i}\bmod 2^m$.

There are $e,f\in[2.5X,2.55X]$, $0<f-e\le X^\eta$, $P\mid f-e$,
and a precision $m$ with $2D<m\le 2D+2D^{3/4}$, such that simultaneously
for $0\le i<h$
$$
 \begin{aligned}
 A_{m+i}(e+i)-A_{m+i}(f+i)&=2^{m+i-1}\pmod{2^{m+i}},\\
 |s_{e+i}-s_{f+i}|&\le X2^{-2D}.
 \end{aligned}
$$
For $\gg X/L$ choices of $K\in[X,1.04X]$ the two fixed positions
$e-K,f-K$ are a prime $3\bmod4$ and an integer with even
half-totient, respectively. Their weighted columns with signs $+,-$
give the displayed residues at depths $K+i$. This follows directly
from [the two-position sieve](pair-split.md#4-obtaining-the-odd-pairing)
and the endpoint interval.

For fixed $h$, both exponents gain a factor of order
$\sqrt{\ln\ln X}$ over the order $\sqrt{\ln X}$ in
[matched chains](matched-chain.md). We do not prescribe the
initial precision, force the earlier endpoint $e-m+1$ to be a prime,
or prescribe the two labels separately. The prime is a **current**
column. The two labels agree through the penultimate bit and
differ at the top bit. The tail upper bound remains much
larger than $2^m$.

**Multiplicity.** One can choose a single starting depth and a
single prime position with $\ge\exp(10D)$ distinct even partners.
For each such partner the same pair works in at least
$\lfloor R/4\rfloor$ disjoint runs of $h$ consecutive depths among
$K,K+1,\ldots,K+J$, where $R=\lceil100D/B\rceil$ and $J=2hR$.
The starting precision in the stated range may depend on the run.
All the gaps satisfy the same size and divisibility restrictions.

## 1. Parameters and prescriptions

Take $R=\lceil 100 D/B\rceil$, $J=2hR$ and $Y=2^{500D}$.
Thus $JD=O(c^2 L)$ and $J\le 3D$ eventually.
Partition $1,\ldots,J$ into $R$ blocks of length $2h$ and call
the $h$-th position of each block active. Set $U=\lceil B^4\rceil$.
At each active $j$ choose an exponent $t_j$ independently among
the multiples of $2U$ in $[2D,2D+D^{3/4}]$. At every other $j$ take $t_j=5D$.
A word is the list of these exponents. There are at least
$\exp(RB/3)$ words since $\ln(D^{3/4}/U)\ge (3/8-o(1))B$.

For each word choose distinct odd primes $q_j>Y$ with
$v_2(q_j-1)=t_j+1$ and $q_j\le2^{2000D}$.
Indeed apply the [prime bound for powers of two](harman.md#1-the-prime-input-including-powers-of-two)
at $2^{2000D}$ to $1+2^{t_j+1}\bmod 2^{t_j+2}$.
Alternatively [Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/pdf/2507.08296v2#page=4)
on the upper dyadic half of this range gives exponentially many
choices. The modulus is at most $2^{5D+2}$, leaving more than
the required power $17/30$ after division by its totient.
Prime powers of exponent at least two contribute only
$O(D^2 2^{1000D})$ in the weighted count.
Choose $n$ uniformly from $[2.51X,2.54X]$ with
$n\equiv-j\bmod q_j$ for every $j$.
The modulus $Q=\prod q_j$ is odd and satisfies
$Q\le X^{\eta/16}$ on taking $c$ small enough.

We claim that uniformly for each word, with probability $1-o(1)$,
$$
                  t_j\le v_2(a_{n+j})<t_j+U\qquad(1\le j\le J).
                                                        \tag{1}
$$
Indeed $N=(n+j)/q_j$ is sampled in a reduced class modulo
$Q'=Q/q_j$, on an interval of length $0.03X/q_j$.
Even when $q_j\mid N$ we have
$v_2(a_{n+j})=t_j+v_2(\varphi(N))$.
Put $w=\lceil 10\log_2 L\rceil$. Except with probability $o(1/J)$
each of the following holds.

* $2^w\nmid N$, by counting one progression.
* No odd prime divisor $p$ of $N$ satisfies $2^w\mid p-1$.
  For $p\le\sqrt X$, the probability is at most the sum of
  $O(1/p+Q/X)$ over the indicated primes, hence
  $O(L2^{-w}+Q/\sqrt X)$ by counting all integers $1+k2^w$.
  For $p>\sqrt X$ write $N=sp$ with $s\le 3\sqrt X$.
  Then $(s,Q')=1$ so $p$ is in one class modulo $2^w Q'$ for each
  $s$. Again summing $O(1/(s2^w)+Q/X)$ gives the same bound.
* $N$ has fewer than $2b$ distinct prime factors for
  $b=\lceil B^2\rceil$. Otherwise its $b$ smallest distinct
  factors have squarefree product $u\le\sqrt{3X}$.
  This $u$ is coprime to $Q'$ and the divisibility probability
  is $O(1/u+Q/X)=O(1/u)$. The sum is
  $O((\sum_{p\le3X}1/p)^b/b!)=o(1/J)$ by Mertens' estimate.

Since $(2b+1)w<U$ eventually, a union bound proves (1).

## 2. Keeping a common record

Partition the real interval for $n$ into equal subintervals of length
between $X^\eta/2$ and $X^\eta$. Record its subinterval,
$n\bmod P$, and at every prime $(\eta/8)L<p\le Y$ the shift
$j\in[1,J]$ hit by that prime, or a blank. The shift is unique
since $J=o(L)$. The distribution of this record at each word is
within $o(1)$ in total variation of the **same** distribution.
In the latter choose the subinterval uniformly, $n\bmod P$
uniformly and the remaining residues independently uniformly.

In fact $P=X^{\eta/8+o(1)}$ by the prime number theorem and
$(P,Q)=1$. The subinterval and residue counts are uniform with
relative error $O(QP/X^\eta)=o(1)$. Within each such choice
there are $M\gg X^{\eta/2}$ consecutive members of a progression
modulo $PQ$. Apply the [short record bound (4)](bands.md#2-a-comparison-for-short-blocks-at-large-frequency)
with $l=\lceil500D/12\rceil$ and discard primes beyond $Y$. In applying it, omit the deterministic primes dividing $PQ$.
All primes up to $(\eta/8)L$ are deterministic and all $q_j$
exceed $Y$. The error is $O(e^{-c_1J}+\exp(C_1Jl)/M)=o(1)$
after decreasing $c$, since $Jl=O(c^2L)$. The argument for that
bound only uses the hit probabilities and the progression count
error $1/M$, independent of the location of the interval.

For each word the set of records realizable with (1) therefore
has common measure $1-o(1)$. By averaging there is one record
realizable for at least half the words. Pick one such $n$ per
word. They are distinct by the disjoint ranges in (1). For
any two representatives $n,n'$,
$$
 |a_{n+j}-a_{n'+j}|\ll X^\eta+XL/Y\quad(1\le j\le J),
$$
because the small Euler factors coincide and each argument has
$O(L)$ prime divisors.

## 3. Paying for the initial state only once

Classify the representatives by $A_{2D}(n)$ and the bin of $s_n$ in
intervals of length $X2^{-2D-J-4}$. There are $O(2^{4D+J})$ classes.
Since $J\le 3D$ eventually and at least $\frac12\exp(100D/3)$ words survived,
choose two different representatives $n<n'$ in the same class.
For $0\le j\le J$ the recurrence $s_{n+j}=2s_{n+j-1}-a_{n+j}$
gives
$$
 |s_{n+j}-s_{n'+j}|\le X2^{-2D-4}+O(2^J(X^\eta+XL/Y))
                         \le X2^{-2D}.
$$
Write $C_j$ for the difference of the two labels at $n+j,n'+j$
modulo $2^{5D}$ and $\lambda_j=\min(v_2(C_j),5D)$.
We have $\lambda_0\ge 2D$. Since
$$
 C_j=2C_{j-1}+a_{n+j}-a_{n'+j}\pmod{2^{5D}},
$$
we have $\lambda_j\ge 2D$ throughout, and at every inactive shift
$\lambda_j=\min(\lambda_{j-1}+1,5D)$.

Take an active shift $j$ where the two words differ. By (1) the
valuation of $a_{n+j}-a_{n'+j}$ is some $v<2D+D^{3/4}+U$. Either
$\lambda_j\le v$, giving consecutive valuations
$\lambda_j,\lambda_j+1,\ldots,\lambda_j+h-1$ starting at $j$,
or $\lambda_{j-1}=v-1$. In the latter case the $h-1$ inactive
positions before $j$ give consecutive valuations ending at
$\lambda_{j-1}$, starting at $j-h$. This backward alternative
includes a possible cancellation at $j$. In either case let
$u$ be the start, put $e=n+u$, $f=n'+u$, and $m=1+\lambda_u$.
Since $U+h+1<D^{3/4}$ eventually, these satisfy all the claims.

## 4. Many partners and many starting depths

Keep the largest class of Section 3 before choosing a pair.
Let $b$ be the number of choices for each active exponent, so
$\ln b\ge B/3$. The class contains at least
$\frac12 b^R/O(2^{4D+J})$ words. Greedily retain a word and
delete all words differing in at most $\lfloor R/4\rfloor$
coordinates from it, repeating until the class is exhausted.
Each deletion removes at most $2^R b^{R/4}$ words. Thus the
number retained is at least
$$
       \exp\left(\tfrac34 R\ln b-(4D+J)\ln2-R\ln2-O(1)\right)
                   \ge \exp(15D)
$$
for large $X$. Each pair differs at more than $R/4$ active
positions. The argument of Section 3 at each such position
selects one run of $h$ successive offsets, all inside that
block's $2h$ offsets, counting the blocks from offset zero.
More explicitly the block with active shift $j$ gives either
$[j,j+h-1]$ or $[j-h,j-1]$. These runs are disjoint across
blocks, with no requirement that their initial precisions agree.

Fix the smallest retained representative $n$ and consider each
other retained $n'$. For $\gg X/L$ starting depths $K$ in
$[X,1.04X]$, $n-K$ is a prime $3\bmod4$ and $a_{n'-K}$ is even,
by the two-position sieve at the nonzero shift $n'-n$.
Averaging the number of partners over $K$ gives some $K$ with
at least $\exp(10D)$ such partners. For each selected offset $u$,
the positions $n-K,n'-K$ at depth $K+u$ have endpoints $n+u,n'+u$.
All stay in the legal range and keep the original odd pairing.
