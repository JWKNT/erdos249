# Many independent solutions of the eleven-column test

Use the notation of [the eleven-column test](eleven-test.md).
For some fixed absolute $C>0$ set
$$
  V=\ln\ln K,\qquad Q=\exp(CV^2\ln V),\qquad B=\lfloor K/Q^2\rfloor .
$$
In particular $B=K^{1-o(1)}$. The size of $C$ below is chosen
for the estimates in [the one-sided adjustment](shifts.md).

**Theorem.** If $S$ is irrational, then at unbounded $K$ there
are $K^{1-o(1)}$ linearly independent eleven-column solutions
of the midpoint test. They agree on two columns, with coefficients
$+1,-1$, and have disjoint supports off those columns. The
**same one** of those two columns supplies the only odd current
entry in every solution.

Moreover at each such $K$ there is a **single** support of size
$2+9t$ with at least $\binom{t}{(t+1)/2}$ sign choices giving
the midpoint with odd pairing, for some odd $t=K^{1-o(1)}$ with $t=o(K)$.
Either conclusion implies irrationality by [the rational
lower bound](halfway.md#1-why-the-midpoint-is-special) since
the supports in both assertions have size $o(K)$.

The proof starts with an unconditional result.

## 1. Avoiding previously used columns

For all sufficiently large $K$ every integer $|z|\le0.99K$
has a representation modulo $M$ using **exactly nine** distinct
signed columns, avoiding any specified $B$ columns. As before,
we can require a fixed margin $\delta K$ at each end of the
endpoint window. No current parity is imposed in this statement.

Here are the changes to the proof of
[the nine-column correction](eleven-test.md#1-an-unconditional-correction-by-nine-columns).
First observe that all successful constructions in
[the progression argument](eleven.md), [the color argument](colors.md)
and [the final adjustment](shifts.md) actually use nine distinct
terms. In the progression argument the count is six left and
three right terms, including after replacements of pairs or
triples by lists of the same length. For the colors with two
heavy left labels and one heavy right label the substitution uses
three terms and two groups of three. The final adjustment uses
four terms for a doubled pair, two right terms, and three terms
for the successor correction. Thus we may assume the absence of
an **exactly nine** term solution in those proofs, including for
$z=0$.

Assume failure along a sequence with shrinking margins as
before. In the following estimates $Q$ grows faster than every
power of $\ln K$ and $H=\exp(\sigma(\ln K)^{1/9})$ grows
faster than every fixed power of $Q$. We use a smaller fixed
$\sigma$ for the color argument than for the final adjustment.

* Remove the forbidden positions from the physical pool at the
  start. The color argument counts only endpoints with both
  positions available and takes multiplicities in this pool.
  Its replacement steps therefore still work. For the [seed](seed.md)
  and [propagation](propagate.md), the forbidden positions in
  any one of the fixed prime forms cost $O(BK^m)$ tuples in
  dimension $m+1$. This is negligible in the
  [extension lemma](extensions.md) with any fixed number of
  forms. The number of root primes lost is also $O(B)$.
  Hence the qualitative bound on color $C$ still holds.
* In the [quantitative estimate](bootstrap.md) it suffices to
  rule out $m\ge K/Q^2$, with $m$ now the number of endpoints
  of color $C$. Use its proof unchanged except that the loss of
  prime pairs per fixed vertex from forbidden positions is
  $O(B)$. This is $o(K/(\ln K)^2)$ in the larger range. In the
  smaller range the lower bound per nonexceptional vertex is
  $\gg K(m/K)^{1/10}\ge K/Q^{1/5}$, so the loss is negligible
  there too. Both ranges are within the proof there since
  $Q^2<H^{9/10}$ eventually.
* Restrict to prime and twice-prime endpoints in the window of
  [the one-sided adjustment](shifts.md), keeping just those with
  both columns available. Fewer than $K/Q^2$ of these are
  heavy on the left even at the smaller threshold. In restoring
  omitted pairs, a label of original multiplicity at most $H$
  crossing the final threshold $>2H$ must have gained more than
  half its final copies. Thus all such labels together account
  for $O(B)$ endpoints. The full count at the final threshold
  is $O(K/Q^2)<K/Q$.
* In that adjustment omit forbidden columns also from the pools
  used for repetitions. At the initial discards this costs
  $O(B)$ endpoints and $O(BK)$ triples. In the complementary
  prime pairs it costs $O(B)$ choices per successor, negligible
  compared with $K/Q^{1/4}$. These costs hold because each of
  the five specified physical positions fixes a prime or a
  successor. All colorings and choices of fresh equal labels
  are then made inside the allowed pool.

This proves the asserted avoidance. In particular any list of
$t\le B/9$ prescribed integers in the correction range admits
simultaneous representations on disjoint nine-element supports
by forbidding the columns already used.

## 2. Odd pairing on the same two columns

Apply the [two-column approximation](folded-pair.md) and fix the
two endpoints on its interval of depths. At one such depth $K$
let $z$ be the required correction. Forbid the two original
columns and successively make $\lfloor B/10\rfloor$ disjoint
representations of $z$. The number of excluded columns at any
stage is at most $B$. Keep all endpoints fixed and vary the depth
to $K'$ as in [Section 2 of the midpoint argument](eleven-test.md#2-putting-back-the-two-original-columns).
The same margin works for every representation.

Among $\gg K/\ln K$ possible depths with the first original
column prime $3\bmod4$, the second original entry is even
except for $o(K/\ln K)$ choices. For each nine-element support
the number of choices giving it any odd current entry is also
$o(K/\ln K)$, **uniformly** by the
[two-residue sieve](halfway.md#2-two-positions-within-42k-of-the-target).
The gaps are nonzero and $O(K)$. By summing the discarded
incidences there is a common depth at which a $1-o(1)$
fraction of the supports work. Here $K'\asymp K$, so their
number is $(K')^{1-o(1)}$ and $o(K')$.

Combine the original two columns with each surviving correction
in turn. The resulting vectors are independent even after
reduction modulo any prime, by projection onto one private
coordinate per support. For the single-support assertion take
any odd number $t$ of the surviving supports. Use all of them,
keeping the original two columns just once, and reverse the
signs on exactly $(t-1)/2$ of the corrections. They still total
$z$. This gives the stated binomial number of choices.

## 3. An unconditional progression on one fixed support

Let $P=\lfloor0.99K\rfloor$ and $l=\lceil\log_2 P\rceil$.
For any $l\le t\le B/10$, prescribe the $t$ values
$$
               1,2,4,\ldots,2^{l-1},\quad
                            \underbrace{P,\ldots,P}_{t-l}.
$$
By Section 1 we can do this on disjoint nine-element supports.
Let $D=2^l-1+(t-l)P$. On the resulting fixed $9t$ columns the
signed sums include every residue in
$$
                          -D,-D+2,\ldots,D
                      \qquad\bmod M .
$$
Indeed subset sums of the initial powers fill $[0,2^l-1]$ and
each added $P$ is at most one more than the previous maximum.
Reversing a subset of the representations now gives the claim.

To require odd pairing, reserve one odd and one even current
entry before constructing the supports. Such positions exist
for all large $K$ by primes $3\bmod4$ and multiples of eight.
Add just one of them with sign $+1$ as needed. This translates
the progression by a fixed label and makes the pairing odd
throughout. Its $D+1$ values are distinct since $2D<M$ for
large $K$. This is a progression modulo the quadratic modulus.
[The growing-support count](grow.md) instead counts distinct
residues modulo $2^K$.
