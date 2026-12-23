# Growing the number of allowed coefficients

Use the notation of [the seven-column bound](seven.md).
In particular $I_K=[K+3,2K+2]\cap\mathbb Z$,
$a_n=\varphi(n)/2$, $W(n)=\sum_{i=1}^K 2^{K-i}a_{n+i}$,
and $N_d(K)$ counts residues $W(y)=\sum_n y_n W(n)\bmod 2^K$
from ternary vectors of support size at most $d$ with $F_0(y)$ odd.

**Theorem.** Uniformly for all sufficiently large $K$ and $7\le d\le K$,
$$
 N_d(K)\gg dK .
 \tag{1}
$$
One may prescribe any $b\in I_K$ with $a_b$ odd, require $y_b=1$,
and use only even current entries elsewhere. Under rationality of
the totient series, this has matching order by the upper bound in
[Section 3 of the seven-column proof](seven.md#3-the-two-growth-laws).
For $d>K$ one can replace $d$ by $K$ throughout.

There are two refinements. Write $E$ for the number of even current
entries in $I_K$.

* For $7\le d\le E+1$ we can require **exactly** $d$ nonzero
  entries with the same restriction on $b$ and the other positions.
* For $8\log_2 K\le d\le E+1$ even **one fixed support** of
  size $d$ suffices. For $E+1<d<K$ this fixed-support conclusion
  holds with additional odd current entries as needed, keeping
  $y_b=1$ and $F_0(y)$ odd. At $d=K$ the exact-support conclusion
  holds if and only if $K-E$ is odd, by parity.

In particular, for $d$ of order $\log K$ with this lower threshold
one can obtain $\gg K\log K$ distinct binary subset sums modulo
$2^K$ on $d$ chosen columns. Indeed replacing each sign by its
binary digit $(1+y_n)/2$ on the fixed support cannot decrease
the number of residues, since the old sum is twice the new one
minus a constant.

## 1. Two families of disjoint pairs

For an integer $n$ use the labels
$$
 L_n=W(n-K-1),\qquad R_n=W(n-K),\qquad
 R_n-2L_n\equiv a_n\pmod{2^K}.
$$
Take the prime family $\mathcal P$ from
[Section 1 of the seven-column proof](seven.md#1-prime-endpoints-with-even-current-entries),
with $2.1K\le p\le2.9K$ and both current entries even. Thus
$|\mathcal P|\asymp K/\ln K$ and the pairs are disjoint.

In a separate interval $2.93K\le n\le2.99K$ choose a family
$\mathcal A$ of $\gg K$ disjoint pairs with both current entries
even and $a_n\ge K/2$. Indeed the mean of $\varphi(n)/n$ on this
interval is $1/\zeta(2)+O((\ln K)/K)>1/2$ by expanding
$\sum_{d\mid n}\mu(d)/d$ and counting multiples. Thus a positive
proportion have $\varphi(n)/n\ge 2/5$. Delete $O(K/\ln K)$
endpoints with an odd current entry by the classification in the
linked proof and take a larger parity class among the remaining
endpoints. Both families lie inside the allowed columns for large
$K$, and neither uses $b$.

We use the following consequence of the prime pair estimate (2)
of that proof. For any $\mathcal Q\subseteq\mathcal P$ of size
$u\gg K/\ln K$ the additive energy satisfies
$$
 \sum_t \#\{(p,q)\in\mathcal Q^2:p-q=t\}^2\ll u^4/K .
 \tag{2}
$$
In fact the zero difference costs $u^2$, and for the others use
the estimate and the mean-square bound on its factor $G(t)$.
Consequently $\gg K$ distinct positive differences $(p-q)/2$
occur. Also, for any four prescribed signs, at most $O(u^4/K)$
ordered choices in $\mathcal Q^4$ give any prescribed signed sum of
the $a_p=(p-1)/2$. Split the signs into two pairs and use
Cauchy–Schwarz. The sum of squared representation counts of a
pair sum or difference is (2), by rearranging the equality of
two pairs.

## 2. Greedy extraction

Work separately in each family. Whenever two different subsets
of equal size at most three have equal sums of the $L_n$ modulo
$2^K$, cancel their common part, leaving disjoint nonempty sets
$A,A'$ with $|A|=|A'|\le3$. For any $n\in A$ the expression
$$
 R_n-L_n+\sum_{i\in A\setminus\{n\}} L_i-\sum_{i\in A'}L_i
 \equiv a_n\pmod{2^K}
 \tag{3}
$$
uses at most seven signed columns. Keep this block and remove all
endpoints in $A\cup A'$ before repeating. All blocks are disjoint.
Write $g_n$ for the signed vector in (3).

Put $v=\lfloor K^{2/3}\rfloor$. If at least $v$ endpoints remain
on termination in either family, choose $v$ of them. All their
three-element sums are distinct, giving $\binom v3\gg K^2$
residues using three even columns. For $7\le d<8\log_2 K$,
adjoin $b$ and pad to exactly $d$ with fixed positive digits at
even positions outside the $v$ labels.

For $d\ge8\log_2 K$ we can realize $\gg K^2$ distinct residues
on just $j=\lceil4\log_2 K\rceil$ of those $v$ labels by sign
choices alone. Sample an ordered list of $j$ labels without
replacement and compare two independent uniform sign sums on
this list. Charge all cases with fewer than five differing positions to
$O(j^4 2^{-j})$. On the rest, expose the signs first, select
three differences of the same direction by pigeonhole, then
expose all labels except those three. Equality of the sign sums
specifies twice the sum of the three hidden labels modulo $2^K$.
There are at most two possible sums, each from at most one
unordered triple. Thus the collision probability is
$O(j^4 2^{-j}+v^{-3})=O(K^{-2})$. For some fixed list it is
that small, yielding $\gg K^2$ outputs by Cauchy–Schwarz.
We explain fixed-support padding in Section 4.

In the remaining case extraction has given $\gg K$ disjoint
blocks $g_n$ from $\mathcal A$ and $u\gg K/\ln K$ disjoint
blocks $g_p$ from a set $\mathcal Q$ of primes. We can and do
restrict the latter to blocks of one common size, retaining at
least a seventh of them.

## 3. Prime variations in an interval

For $15\le d<8\log_2 K$ use $g_p-g_q$ with $p>q$ in
$\mathcal Q$. This gives $\gg K$ different outputs, represented
by integers in $[0,0.4K]$, by (2). Each choice uses the same
number, at most fourteen, of nonzero coefficients. The union
of the possible supports has size $O(K/\ln K)$.

For $d\ge8\log_2 K$ we claim that some $j=\lceil\log_2 K+5\log_2\log_2 K\rceil$
of the prime blocks give $\gg K$ distinct outputs in one interval
of length $K$, with every chosen block used in full with either
sign. We use ordinary integer sums of the $a_p$, whose sizes
$O(jK)$ ensure distinctness passes to residues.

Sample $j$ different members $p_i$ of $\mathcal Q$ uniformly in
order and take two independent uniform sign lists. A collision
requires the sum of the $a_{p_i}$ with independent fair signs
on the differing coordinates to vanish, after division by two.
The number $l$ of differences is binomial with parameters $j,1/2$.
For $l<4$ use just the probability $O(j^3 2^{-j})$.

Otherwise, condition on the set of differences and leave four
of its primes unexposed. For any signs, given all other primes,
the four remaining choices can complete the equality with
probability $O(1/K)$ by (2), since $(u-j)^4\gg u^4$.
Also the signed sum on the other $l-4$ active indices must
have magnitude at most $6K$. Conditional on the exposed primes
this has probability $O(1/\sqrt l)$ over their signs. Indeed
each $a_p\ge K$ for large $K$, so on a chain of sign lists
flipping one minus to a plus at each step there are at most
seven visits to $[-6K,6K]$. A uniform random ordering defining
such a chain visits a given list with $i$ pluses with probability
$1/\binom{l-4}i$. This gives the stated estimate by the central
binomial bound, enlarging the constant for bounded $l$.

Averaging the two bounds gives collision probability
$O(1/(K\sqrt j))$, using Chebyshev for $l<j/4$ when averaging
$1/\sqrt l$ over $l\ge4$. Fix a prime list with at most this
collision probability. The variance of its sign sum is at most
$3jK^2$, so at least half the mass is in $[-3K\sqrt j,3K\sqrt j]$.
Cauchy–Schwarz gives $\gg K\sqrt j$ different outputs there.
Partition into $O(\sqrt j)$ intervals of length at most $K$
to prove the claim.

## 4. Prefixes and padding

For $7\le d\le14$ the original seven-column proof already gives
$\gg K$ outputs supported on the anchor and the $O(K/\ln K)$
prime-pair positions. Retain an absolute fraction with the same
support size, then pad outside this union at fixed even positions
to obtain exactly $d$ entries.

In the remaining extraction case, for $d\ge15$ take
$$
 t=\min\left(\#\text{ blocks from }\mathcal A,\,
            \lfloor(d-15)/128\rfloor\right).
$$
Then $t+1\gg d$. Choose $t$ such blocks in order and give the
first $l$ positive signs and the rest negative, $0\le l\le t$.
These outputs have integer representatives with successive
differences $2a_n\ge K$. Taking every second $l$ and adding the
prime variations from Section 3 gives $\gg dK$ distinct sums.
Indeed their translated intervals are disjoint, and before the
common padding all representatives have magnitude $O(K^2)$.

For $d<8\log_2 K$ the support sizes are identical and at most
$7t+14\le d-1$. Their union is $o(K)$, so we can add $b$ and
pad with fixed positive digits on unused even positions.
For $d\ge8\log_2 K$ the variable signs are all on one fixed
set of at most
$$
 7t+7\lceil\log_2 K+5\log_2\log_2 K\rceil\le d-1
$$
even positions for large $K$. In this case and in the analogous
fixed-list case of Section 2, complete the support by adding $b$
and fixed even positions through size $d$ if $d\le E+1$. When
$d>E+1$ take the least odd number at least $d-E$ of odd positions,
including $b$, and fill the remaining places with even positions.
There are enough slots since the variable set has size at most
$7d/128+7\log_2 K+O(\log_2\log_2 K)$ and $K-E=O(K/\ln K)$. The required odd
positions exist for $d<K$ and for $d=K$ when $K-E$ is odd.
At $d=K$ with $K-E$ even the exact-size claim is impossible.

Finally, for (1) with its original single-anchor restriction at
$d>E+1$, simply keep the size-$E+1$ construction. Since
$E=K-O(K/\ln K)$, this costs only a constant factor.
