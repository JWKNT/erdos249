# The missing bit as a binary linear system

Take the [two-position test](experiments/adjacent/first_bit.md)
at any sufficiently large integer $X$. Write
$$
 J=[2.4X,2.7X]\cap\mathbb Z,\quad L=\ln X,\quad B=\ln L,\quad
 r=\lceil\log_2(XB)\rceil,\qquad R=2^r.
$$
Set $a_n=\varphi(n)/2$ and define the **known** low record
$$
           l_i=\sum_{v=0}^{r-1}2^v a_{i-v}\bmod R,\qquad
           e_i=\mathbf1_{l_i\ge R/2},\qquad i\in J,
$$
using least nonnegative residues. No bit above these $r$ bits
is used to build the following matrix.

Let $b_j(x)=\lfloor2^j x\rfloor\bmod2$ for $j\ge1$, using
terminating binary expansions at dyadic points. Use the binary
linear forms
$$
             U_i(x)=b_{i-r-1}(x)+e_i b_{i-r}(x)
                         \quad\text{over }\mathbb F_2.
$$
The system contains one equation for each pair with the same low
record,
$$
                  U_i(x)=U_j(x)\qquad (l_i=l_j).             \tag{1}
$$
The input for the actual problem is $x=S=\sum_{n\ge1}\varphi(n)/2^n$.

**Theorem.** At the actual input, violating one equation is
equivalent to a two-position midpoint at the first permitted
precision $r+1$ with a prime $3\bmod4$ and even partner at some
depth $X\le K\le1.05X$. In fact any violating pair works at
$\gg X/L$ depths. If $d_X$ is the number of distinct $l_i$,
the rank over the $|J|+1$ consecutive binary digits is exactly
$$
                |J|-d_X,\qquad
                d_X\le X L^{-0.33378\ldots+o(1)}.            \tag{2}
$$
Consequently the set of inputs satisfying (1) at **every**
sufficiently large integer scale has Hausdorff and packing
dimension zero. Here the hypothesis covers all integer scales,
including those between consecutive powers of two.

This is a characterization of failure. Low dimension cannot
exclude this particular $S$. For instance every fixed eventually
constant binary string satisfies (1) eventually.

## 1. Two consecutive digits suffice

Let $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$. We have $0<s_i\le(i+2)/2<R/2$
for large $X$. With $A_i=\sum_{v=0}^r2^v a_{i-v}$, the identity
$$
           \lfloor2^{i-1}S\rfloor\equiv A_i+\lfloor s_i\rfloor
                                                  \pmod{2R}
$$
follows by splitting the series at $i$. The binary places
of this integer of weights $R,R/2$ are $b_{i-r-1}(S)$ and
$b_{i-r}(S)$. Adding $\lfloor s_i\rfloor$ to $l_i$ crosses
$R$ precisely when $e_i=1$ and the resulting bit of weight
$R/2$ is zero. Thus
$$
       \lfloor A_i/R\rfloor\bmod 2
                = U_i(S)+e_i\qquad\text{in }\mathbb F_2.
$$
Two equal low records have equal $e_i$, so their next bits
differ precisely when (1) fails. At the corresponding two
columns this is the desired difference $R\bmod 2R$.
[The prime shift argument](pair-split.md#4-obtaining-the-odd-pairing)
works on our depth interval since all translated positions lie
between $1.35X$ and $1.7X$. Conversely every such midpoint
needs a low match and a differing next bit.

## 2. Counting independent conditions

Write $N=|J|$. The map from the $N+1$ input bits to the $N$
values $U_i$ is onto. Given all $U_i$, choose the rightmost
input bit freely and solve for the rest in decreasing order of
$i$. In the output coordinates a solution is just a choice of
one value for each of the $d_X$ distinct records. Comparing each
member with a single representative gives $N-d_X$ independent
equations.

For the bound in (2) use the
[low-valuation estimate](experiments/support/anchor-tails.md)
at depth $K=X$ with
$k=\lfloor s_0 B\rfloor$ and the
[balancing exponent](experiments/support/pair-budget.md)
$\alpha=s_0\ln2=I(s_0)=0.3337815787\ldots$.
Here $I(s)=1-z/(2-z)+s\ln z$ for $0<z<1$ with
$s=2z/(2-z)^2$. At most $X L^{-\alpha+o(1)}$ endpoints
have $2^k\nmid l_i$, since $l_i\equiv W_X(i-X)\pmod{2^k}$.
The others use at most $R/2^k=X L^{-\alpha+o(1)}$ records.
This proves (2).

For $x\in[0,1)$ fix the onset $X_0$ beyond which all the
systems hold. Use $X_j=\lfloor1.05^j\rfloor$ starting with
a sufficiently large $j$ depending on $X_0$. The constrained
digit intervals $[\min J-r-1,\max J-r]$ overlap successively
because $2.4\cdot1.05<2.7$. Stop at the first interval
ending at or beyond digit $n$. There are at most
$$
   2^{O_{X_0}(1)+\sum_j (1+d_{X_j})}
       \le 2^{O_{X_0}(1)+n(\ln n)^{-\alpha+o(1)}}
$$
possible prefixes of length $n$. This upper bound allows all
choices on overlaps before checking consistency. The last
inequality follows by summing geometrically above $\sqrt n$
and using the trivial bound below it. These dyadic covers give
upper box dimension zero for each fixed onset. Taking the
countable union over onsets gives packing and Hausdorff
dimension zero. Integer translates handle $x$ outside $[0,1)$.

## 3. Counting disjoint violations

In each low class pair off opposite $U$ values until one
value runs out. The total count $P_X(x)$ is both the maximum
number of disjoint violations and the fewest output bits
that would need changing to satisfy the system. For a uniform
$x$ in $[0,1)$ the outputs are independent fair bits by the
surjectivity above. Hence for $0\le t\le N/2$,
$$
       \Pr(P_X(x)\le N/2-t)
                    \le 2^{d_X}\exp(-2t^2/N).
$$
Indeed, for any of the $2^{d_X}$ tables assigning one bit to
each class, the number of mismatches is binomial with parameters
$N,1/2$. The bound follows by the exponential moment estimate
$\cosh(u/2)^N\le\exp(Nu^2/8)$ and a union bound.
With $t=X L^{-\alpha/3}$ the right side is summable over $X$.
Thus almost every input has $(1-o(1))N/2$ disjoint violations
at every sufficiently large scale.

Even the inputs with $P_X(x)=o(X)$ as $X\to\infty$ have
packing dimension zero. For any fixed $0<\epsilon<1/2$, under
$P_X\le\epsilon N$ there are at most
$$
       2^{1+d_X}\sum_{0\le j\le\epsilon N}\binom Nj
                    \le 2^{1+d_X+N H_2(\epsilon)}
$$
input strings, with $H_2$ the binary entropy function.
Repeat the covering proof and then let $\epsilon$ decrease
to zero. The same conclusion holds if only $o(X)$ depths
admit any violation with the required prime and even partner.
Indeed, each disjoint violation supplies $\gg X/L$ such depths
and each depth can use only $O(X/L)$ disjoint prime anchors.

The distribution here varies the input bits while keeping the
actual low records fixed. No independence of the digits of $S$
from these records has been assumed or proved.

## 4. Finite check on the actual digits

Run `python3 -B experiments/adjacent/bit_rank.py` for the
[table](experiments/adjacent/bit_rank.tsv). The
[calculation](experiments/adjacent/bit_rank.py) bounds
$T_j=\sum_{h\ge1}2^{-h}\varphi(j+h)$ between zero and
$j+2$ at a cutoff 80 places after the last requested digit.
It propagates the floors of both bounds backward by
$$
       \lfloor T_{j-1}\rfloor
          =\left\lfloor(\varphi(j)+\lfloor T_j\rfloor)/2\right\rfloor .
$$
They agree at all requested indices. Since
$b_j(S)=\lfloor T_j\rfloor\bmod2$, this certifies the digits
without rounding $S$ to floating point. At each endpoint the
predicted next bit $U_i(S)+e_i$ is checked against the direct
forward recurrence. The `prime` rows keep only endpoints with
$i-r$ prime, including both classes in the
[prime-start test](experiments/adjacent/prime_forks.md).
Rows of an onto linear map remain independent when restricted
to any subset of its outputs.

At $X=2^{20}$ the 314,573 endpoints have 282,754 low records,
so the rank is 31,819. Of 35,031 unordered matching pairs,
17,482 violate an equation, giving 15,209 disjoint violations.
The corresponding fair-input expectation is about 15,226.56,
computed by adding $k/2-k\binom{k-1}{\lfloor(k-1)/2\rfloor}/2^k$
for each class of size $k$ by the binomial formula. The counts
of violations before testing current parity agree with the
[independent pair scan](experiments/adjacent/first_bit.tsv)
at every common scale. The rank is still only about 10% of
the endpoint count at this scale. The asymptotic rank estimate can
take effect very slowly.
