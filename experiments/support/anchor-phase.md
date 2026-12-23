# A comparison keeping the actual low bits of every column

Use the labels $W(n)$, modulus $M=2^m$, low modulus $D=2^k$,
exponents $s_u,\alpha_u$ and sets $E,O$ from the
[unconditional counts](pair-budget.md). Here $k=\lfloor cL\rfloor$
with fixed $s_1<c<2$ and $L=\ln\ln K$. Set $N=M/D$.
We vary a single binary input $x$ while keeping the $k$ low
bits of **each** column exactly as in the actual problem.
All statements of probability below concern Lebesgue measure
on $x\bmod1$.

**Theorem.** For almost every $x$ as $K\to\infty$,

1. The two upper bounds in (1) of the unconditional counts
   have matching exponents in this comparison:
   $$
          |E(x)|=M(\ln K)^{-s_0\ln2+o(1)},\qquad
          |O(x)|=M(\ln K)^{-s_1\ln2+o(1)} .
   $$
2. For primes $p\equiv3\bmod4$ in the column interval, the
   fraction that **fail** to hit the top midpoint with a fixed
   positive term at $p$ and up to two signed even columns
   is $(\ln K)^{-\alpha_0+o(1)}$. The fraction failing at
   **any** precision from one through $m$ has the same
   exponent, where $\alpha_0=0.3337815787\ldots$.
   The choices of even columns can vary with precision.

The second assertion holds also for $s_0<c\le s_1$. The model
agrees with the actual labels at the specific input
$S=\sum_{n\ge1}\varphi(n)2^{-n}$. The theorem gives no
nonexceptionality assertion at $S$. For example if $S$ is
rational, every prime anchor at that input eventually fails
at the top midpoint by the
[rational lower bound](../../halfway.md#1-why-the-midpoint-is-special).

## 1. Overlapping binary words

For $e=K+n$ write $r_n=W(n)\bmod D$ in $[0,D)$ and put
$$
 \begin{aligned}
 b_e&=\sum_{j=1}^{\lceil10\log_2 K\rceil}2^{-j}a_{e+j},
 & Z_e(x)&=\lfloor2N\{2^{e-m-1}x\}\rfloor,\\
 B_n(x)&=\lfloor Z_e(x)/2+3/4-(b_e+r_n)/D\rfloor\bmod N,
 & W_x(n)&=r_n+D B_n(x)\bmod M .
 \end{aligned}
$$
The lower precisions use the reductions of these same labels.
This extends the [zero-residue comparison](../../pair-cover.md)
to all columns. Indeed with $s_e=\sum_{j\ge1}2^{-j}a_{e+j}$,
the integer $M s_{e-m}-s_e$ is $W(n)$ modulo $M$ and
$s_{e-m}\equiv2^{e-m-1}S\bmod1$. After subtracting $r_n$
and dividing by $D$ the result is integral. At $S$ the
rounding error from $Z_e/2$ belongs to $(-1/2,0]$, and
$(s_e-b_e)/D=O(K^{-9})$ is nonnegative. The addition of
$3/4$ thus gives $W_S(n)=W(n)\bmod M$.

Each $Z_e$ reads $w=1+\log_2 N$ independent fair bits and
the words start one bit apart for consecutive $e$. For any nonempty
signed sum of distinct columns its high word, conditional on
low-bit compatibility, is uniform modulo $N$. To see this,
fix the last bit of the earliest word and all subsequent
bits, leaving $U=\lfloor Z_e/2\rfloor$ uniform modulo $N$.
A column $h$ steps later then has high label $2^hU+$ a
constant modulo $N$. The total coefficient of $U$ is odd.
Thus the exact expected number of hits at prime $p$ is the
statistic $\Lambda_p$ in [the candidate count](pair-budget.md).
The same argument works for a finite choice such as $D=64$
in [the experiment](anchor_scan.md).

## 2. Coverage inside one low residue

Use two sets of positions $I,J$ in separated proportional
subintervals, each of size $K/(\ln K)^{O(1)}$ or larger,
with the low residue fixed on each set. For a prescribed
compatible target let $\mu=|I||J|/N$. Then
$$
 \Pr(\text{no sum of one term in each set hits})
          \le \exp(-\Omega(\mu))+\exp(-K^{1-o(1)}).          \tag{1}
$$
Indeed apply the [chunk argument](thresholds.md#1-the-upper-bounds-on-support)
with $N$ in place of its modulus and the offsets above.
The one-word conditional bound is still $2^{1-h}$ at
displacement $h<w$. The chunk mean is at most $Kw/N=o(1)$.
The exponent in the bounded differences step is
$\gg |I|^2/(Kw^2)=K^{1-o(1)}$.

For any fixed $\epsilon>0$ suppose $\mu\ge\exp(\epsilon L^{3/4})$.
Except with probability $\exp(-K^{1-o(1)})$, the fraction of
missing compatible targets is at most $(\ln K)^{-10}$.
Indeed its expectation is below half this bound by (1).
Changing one bit can change the number of missed targets by
$O(Kw)$, and only $O(K)$ independent bits are involved.
The bounded differences inequality gives the stated exponent
since $N=K^{2-o(1)}$. This argument tolerates a union bound
over any fixed power of $\ln K$ choices, and the losses are
summable over $K$.

For $u=0,1$ set $v=\lfloor s_u L+L^{3/4}\rfloor$. For each
residue of exact valuation $v$ take the even columns of that
residue in the first interval. In the other interval take
columns of residue zero, even for $u=0$ and prime anchors for
$u=1$. The [residue lower bound and zero counts](anchor-tails.md)
give
$$
       \mu\gg 2^v R_v(\ln K)^{-u}L^{-O(1)}
                            \ge\exp(\Omega(L^{3/4})).
$$
Thus almost surely almost all the $M/2^{v+1}$ targets with
this valuation are reached eventually. This gives the two
lower bounds. The matching upper bounds in
[the actual count](pair-budget.md#1-two-unconditional-upper-bounds)
use only the bits through these valuations, which are preserved.

## 3. The upper bound on failures

Put $b=\lfloor s_0 L+L^{3/4}\rfloor$.
Discard prime anchors whose label has valuation below $b$.
This costs at most $(\ln K)^{-\alpha_0+o(1)}$ of the primes
by [the actual lower-tail bound](anchor-tails.md). For all
others we need to show very few failures at the top or any
smaller precision.

Split the possible anchors into a fixed number of intervals
so each has two other proportional intervals separated from
it and each other. For every low word $r$ divisible by $2^b$
count sums from the other two intervals with both terms even
and low words $-r,0$. For $r\ne0$ Section 2 gives the requisite
lower bound for $\mu$ with $v=v_2(r)\ge b$, by monotonicity of
$s\ln2-I(s)$. For $r=0$ it follows from $\mu\gg D$.
Condition on the bits of those two other intervals outside the
exception in Section 2. Fix precision $l$ with $k<l\le m$.
For an anchor $p$ of low residue $r$ the target
$2^{l-1}-W_x(p)\bmod M$ is uniform over the compatible
high words. Reaching it modulo $M$ also suffices modulo $2^l$.
Count failures among retained anchors using only the two
designated auxiliary intervals, an upper bound on unrestricted
failures. The conditional expected count is at most $K(\ln K)^{-10}$. Changing one of the
remaining independent bits affects at most $w$ anchors. Bounded
differences implies that, except with probability
$\exp(-K^{1-o(1)})$, at most $K(\ln K)^{-8}$ fail.
Summing over the intervals and $O(\ln K)$ precisions leaves
a negligible fraction. At $l\le k$ the
[low-residue construction](anchor-tails.md#4-filling-low-residues-on-even-columns)
gives a single even term of any required low residue, including
zero by the abundance of multiples of $D$. These failure
probabilities are summable.

## 4. Many failures even at the top precision

Take $v=\lfloor s_0L-L^{3/4}\rfloor$ and the prime family
$\mathcal P$ from (2) of [the low-valuation proof](anchor-tails.md).
Let $T$ count all representations of the top midpoint by
expressions in this family. Its expectation satisfies
$$
               \mathbb E T\le|\mathcal P|\exp(-\Omega(L^{3/4}))
$$
by the estimate (3) for
[the available expressions](pair-budget.md#2-the-number-of-candidates-for-a-fixed-prime-anchor)
at $u=0$. We prove the uniform fourth moment bound
$$
                      \mathbb E(T-\mathbb E T)^4
                                          \le K^{2+o(1)}.     \tag{2}
$$
This step allows all positions, including adjacent ones.

Use only low-compatible expressions. Each centered indicator
is the hit indicator minus $1/N$. In a term of the fourth
moment expansion list the occurrences of columns in the four
expressions, at most twelve in all. Group occurrences into
connected components by joining indices at distance below $w$,
including coincidences. The bits of different components are
independent. A singleton component makes the centered expectation
zero by conditioning on every bit outside its word, since it
occurs in only one expression. Thus there are at most six
components.

With $j$ components there are $O(K^j(1+w)^{12})$ choices,
by choosing one base position in each and offsets of magnitude
at most $12w$, including the bounded number of sign and incidence
patterns. For a fixed choice expand the four centered indicators.
In a term retaining $a$ hit indicators let $j'$ be the number
of components touched by them. Their joint hit probability
is at most $N^{-\lceil j'/3\rceil}$. Indeed select indicators
one at a time, each introducing at least one previously unused
component, until all $j'$ are covered. At least $\lceil j'/3\rceil$
selections are needed. Expose the entire new components of
each selection. Conditional on the previously exposed bits, the
sum on any one fresh component has uniform high word by the
earliest-word argument of Section 1 applied only to terms of
this expression within that component. Each selection therefore
costs a factor $1/N$. We can ignore the other hit conditions.

The $4-a$ constant factors give $N^{-(4-a)}$. Since
$j-j'\le3(4-a)$, every term costs at most $N^{-\lceil j/3\rceil}$.
Thus (2) follows from
$$
         \max_{1\le j\le6}(j-2\lceil j/3\rceil)=2,\qquad
                          N=K^{2-o(1)} .
$$
As $|\mathcal P|=K^{1-o(1)}$, the probability that
$T>|\mathcal P|/2$ is at most $K^{-2+o(1)}$, summable.
Almost surely at least half this family therefore fails at
the top precision for every large $K$. Its fraction of the
prime anchors is $(\ln K)^{-\alpha_0+o(1)}$. This proves both
assertions on failure.

The dependence on actual high words remains essential.
The low-bit data admit almost sure success for most anchors in
this comparison, while rationality would force failure for every
one of them at the true phase.
