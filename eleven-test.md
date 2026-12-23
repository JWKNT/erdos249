# Eleven signed columns at the quadratic modulus

Let $a_n=\varphi(n)/2$ for $n\ge3$ and put
$$
  S=\sum_{n=1}^\infty\frac{\varphi(n)}{2^n},\qquad
  M=2^{\lfloor2\log_2 K\rfloor},\qquad
  W_K(n)=\sum_{j=1}^K 2^{K-j}a_{n+j}.
$$

**Theorem.** The following are equivalent.

1. $S$ is irrational.
2. At unbounded depths $K$ there is a set of at most **eleven**
   distinct columns $n\in[K+3,2K+2]$ with signs $y_n=\pm1$ such that
   $$
        \sum_n y_n a_n\ \text{is odd},\qquad
        \sum_n y_n W_K(n)\equiv M/2\pmod M .
   $$

In the second assertion we can require exactly one odd entry
$a_n$. We can also require the same signed endpoints $n+K$ to
work at $\gg K/\ln K$ depths in an interval of length $O(K)$.

[Avoiding previously used columns](disjoint-nine.md) gives
$K^{1-o(1)}$ independent solutions at a common depth under
irrationality.

This improves the [thirteen-column test](thirteen.md). The
irrationality problem remains open. The missing step is to find
solutions at unbounded depths without assuming irrationality.
The [finite computations](experiments/halfway.md) suggest that
even fewer terms may suffice.

## 1. An unconditional correction by nine columns

For some absolute $\delta>0$ and all sufficiently large $K$, every
integer $|z|\le0.99K$ can be written
$$
      z\equiv\sum_{n\in J} y_n W_K(n)\pmod M,\qquad
      |J|\le9,\quad y_n=\pm1,\qquad
             (2+\delta)K<n+K<(3-\delta)K .                \tag{1}
$$
Here $J$ consists of distinct columns avoiding any two specified
positions. No condition on $\sum_{n\in J}y_na_n$ is needed.
The margin from the ends of the interval will let us choose
the current parity later.

Suppose otherwise. For $\delta_i\downarrow0$ choose arbitrarily
large failing depths $K_i$ increasing to infinity with this
margin. Negating signs and passing to a subsequence gives
$0\le z\le0.99K$ and $z/K\to\tau$. At each such depth restrict
the physical columns to the interval in (1), excluding the two
forbidden positions. This trims only $o(K)$ endpoints at each end.

For $e$ with both columns available put
$$
 L_e=W_K(e-K-1),\qquad R_e=W_K(e-K),\qquad
                       R_e-2L_e\equiv a_e\pmod M .
$$
Count copies of each residue modulo $M$ among **all** available
columns. A label is heavy if it has more than
$H=\exp(\sigma(\ln K)^{1/9})$ copies, for a sufficiently small
absolute $\sigma>0$. Color by $C$ when $L_e$ is heavy, by $D$
when both labels are light, and by $E$ otherwise.

The following steps give a contradiction.

1. For endpoints of the form $bp$, with $p$ prime and $b$ from
   any fixed finite set, consider signed triangles
   $\pm a_e\pm a_f\pm a_g=z$. Outside $O(K^2/H)$ exceptions,
   only $CCD,DEE,EEE$ are possible up to permutation.
   The [color argument](colors.md) uses [progressions of label
   sums](eleven.md) to represent doubled labels on distinct
   columns. In particular every triangle through $C$ needs
   another $C$, and no triangle can have two $D$ vertices.
2. [Five primes and ten pair sums](seed.md) force an interval
   of twice-prime endpoints containing only $o(K/\ln K)$
   vertices of color $C$. Two more prime forms exclude the
   possibility of two $D$ vertices in a common triangle.
   The [extension lemma](extensions.md) justifies completing
   these configurations at almost every starting prime.
3. [Propagation along overlapping triangles](propagate.md)
   gives $o(K/\ln K)$ vertices of color $C$ over all four
   multipliers $b=1,2,3,6$. The arguments use only fixed
   interior intervals, so they survive the trimming.
4. In $2.002K<e<2.998K$ the [prime pair and fourth moment
   estimates](bootstrap.md) improve the count for those four
   multipliers to $<K/H^{9/10}$. In brief, any larger set of
   $C$ vertices would have too many triangles with two of its
   vertices in that set.
5. Restrict to $b=1,2$ in that same window. Count multiplicities
   of left labels just on those endpoints. For allowed pairs this
   is a subcount of the full pool. Adding back pairs touching
   forbidden positions can raise only $O(1)$ labels across the
   threshold, each then having multiplicity $H+O(1)$. Thus there
   are at most $K/H^{9/10}+O(H)$ heavy endpoints here. This is below
   $K/\exp(C_0 V^2\ln V)$ for $V=\ln\ln K$ and any fixed
   $C_0$. The [one-sided correction theorem](shifts.md)
   now gives a representation by at most nine columns with
   endpoints in $[2.002K-1,2.998K+1]$. These are available under
   the shrinking margin, contradicting failure. In applying that
   theorem one can simply omit the bounded number of endpoints
   whose pair touches a forbidden position. Their absence costs
   $O(1)$ completions per fixed difference in its Section 2.

This proves (1). It does not require a global estimate for
repetitions in the actual weighted row. We proved the estimate
under the assumption that a correction is missing.

## 2. Putting back the two original columns

If $S$ is irrational, [the two-column approximation](folded-pair.md)
gives arbitrarily large $K$ with two fixed distinct endpoints
$u,v$, in an interval of $\gg K$ consecutive depths on which
the modulus and the two labels are constant. Throughout,
$u-K,v-K$ are allowed columns and
$$
         W_K(v-K)-W_K(u-K)+z\equiv M/2\pmod M
                          \qquad(|z|<0.99K).
$$
At one depth in this interval apply (1), forbidding these two
columns. Fix the resulting endpoints and signs as well.

Vary the depth to $K'$ within the same interval and within
$\delta K/10$ of $K$, retaining an interval of length $\gg K$.
Each new endpoint $e$ gives a column $e-K'\in[K'+3,2K'+2]$
by the margin in (1). All the labels stay fixed since only
the last $\log_2 M$ totients enter them modulo $M$. Choose
$u-K'$ prime congruent to three modulo four and all other
current entries even after dividing the totient by two.
The [fixed-support sieve](dilated-split.md#4-adjacent-depths-with-exactly-the-same-vector)
gives $\gg K/\ln K$ choices, since all gaps are nonzero and
$O(K)$. This proves the forward direction with eleven columns.

Conversely, under rationality with odd denominator part $q$,
[the midpoint lower bound](halfway.md#1-why-the-midpoint-is-special)
requires more than $K^2/(2q(3K+4))$ columns eventually.
This excludes eleven and proves the equivalence.
