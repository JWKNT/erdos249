# Six signed positions at many depths in every short block

Take $6/25<\alpha<1$ and $1/15<\gamma<1$. Use
$$
   H=\lceil X^\alpha\rceil,\qquad r=\lceil\log_2(X\ln\ln X)\rceil,
   \qquad D=r+H,\qquad h=\lceil X^\gamma\rceil .
$$
The series $S=\sum_{n\ge1}\varphi(n)/2^n$ is irrational **if and
only if** at unbounded integer scales $X$ the following holds.
In **every** interval of $h$ consecutive depths in $[X,1.05X]$,
at least a fixed positive fraction of the depths $K$ admit
an $r<m\le D$ and a vector $y$ on $[K+3,2K+2]$ such that
$$
   y_n\in\{-1,0,1\},\quad |\operatorname{supp} y|\le 6,\quad
   \sum_n y_n=0,\qquad
   \sum_n y_n W_K(n)\equiv 2^{m-1}\pmod{2^m}.
$$
Exactly one selected position has odd $\varphi(n)/2$. It is a
prime $3\bmod4$ and can have coefficient $+1$. The precision and
support may vary with $K$. This strengthens the frequency in
[the six-position criterion](three-growth.md). It does not
prescribe the bit $m$.

## 1. Endpoints with many available prime marks

Suppose $S$ is irrational. Choose the unbounded separated scales
and endpoint intervals $I,J$ of [the three-position proof](three-growth.md#1-expansion-by-the-separated-positions).
Work with the labels $A_i$ at precision $D$.
Fix any block $\mathcal H$ of length $h$ as above. Declare up
to $\delta h$ arbitrary depths unavailable, where $\delta>0$
is sufficiently small depending only on $\gamma$.

By [the short-block argument](short-blocks.md#3-removing-depths-before-selecting-representations)
there is a set $P$ of endpoints in $J$ with the following properties.

* Each $i\in P$ has $\gg_\gamma h/\ln X$ available depths with
  $i-K$ prime $3\bmod4$.
* We have $|P|\gg_\epsilon X$ and, putting $A=\{A_i:i\in P\}$,
  $$
                  |A-A|\ge X^{(1-2\epsilon)19/25-o(1)}.
  $$

Here $\epsilon>0$ is a fixed small constant chosen so that
$\alpha+(1-2\epsilon)19/25>1$. Use all four endpoints of all
remaining centers before thinning. The difference estimate applies
at $D$ since it already holds at the least power of two above $X$.

It suffices to construct any balanced midpoint vector at the
endpoint level with at most six signed positions including at
least one from $P$. Designate this one to be prime. By the
[short two-form sieve](short-blocks.md#3-removing-depths-before-selecting-representations)
each other position is odd at only $o(h/\ln X)$ of its marked
depths. Hence we can choose a surviving available depth and
translate all endpoints by $-K$. Negating the vector if needed
preserves the midpoint and balance. Since the unavailable set
was arbitrary, this proves the positive proportion.

## 2. Keeping an endpoint in the long interval

Use one term from $I$ and a difference of two distinct endpoints
of $P$. The [expansion bound](three-growth.md#1-expansion-by-the-separated-positions)
with one separated term gives at least
$$
                  (|A-A|-1) H X^{-o(1)}
$$
distinct outputs at $D$, exceeding $8\cdot2^r$ for large $X$.
Take one representation per output. Assign a random sign
independently to each endpoint and retain the representations
agreeing with all three signs. Some assignment keeps at least
one eighth. Two retained triples agree modulo $2^r$ but differ
modulo $2^D$. Subtracting gives a balanced vector at the first
bit where they differ, with shared positions canceling.

If any term from $P$ survives, the construction is complete.
Otherwise the difference consists of just two positions in $I$.
There might be no prime mark at either of them in our block.

To handle this case, partition $P$ into two nearly equal parts
$P_1,P_2$. Record $A_i-A_j$ modulo $2^r$ for all
$(i,j)\in P_1\times P_2$. There are $\gg_\epsilon X^2>2^r$
records. Two different pairs give the same residue. Their
difference is a **nonzero vector** $z$ on at most four positions
in $P$, balanced and with coefficients in $\{-1,0,1\}$.
If its weighted sum is nonzero modulo $2^D$, then $z$ itself
gives the required midpoint at its first nonzero bit above $r$.
Otherwise add $z$ to the two-position vector in $I$. The supports
are disjoint and the midpoint is unchanged. In both cases a
markable position survives.

Conversely, if $S$ is rational with odd denominator part $q$,
[the rational bound](three-growth.md#3-parity-signs-and-overlaps)
forces $2^{m-1}\le12qK$, contrary to
$2^{m-1}\ge X\ln\ln X$ at large scales.

## 3. A growth consequence with arbitrary signs

The same blocks at those separated scales also give a positive
proportion of depths with the full [three-term growth exponent](three-growth.md)
for each sign pattern above its stated threshold, including $+,-,-$ when $6/25<\alpha\le8/33$.
Here the positive prime lies in $J$. To see this, apply Section 1
with $\epsilon$ arbitrarily small. Both pair bounds in
[the graph estimate](neighbor-energy.md#4-what-this-gives-for-the-columns)
hold on $P$ with $X$ in their numerators replaced by
$X^{1-2\epsilon-o(1)}$ and $R_0=|A|$.

As in [the two allocations](three-growth.md#2-how-to-allocate-the-three-positions),
use either one positive position in $P$ with two positions in $I$,
or the appropriate signed pair in $P$ with one in $I$. In the
second case use a difference as soon as a negative sign is
available. The larger list has at least
$$
               X^{1+\lambda-O(\epsilon)-o(1)}
$$
different outputs, with $\lambda$ given there. Designate a positive
position in $P$ for each output. It works together with even
entries at the other two positions for $\gg_\gamma h/\ln X$
available depths. Average over the block to obtain a depth
outside the unavailable set with the same exponent.
As in [the two-position proof](short-blocks.md), $\delta$ is
independent of $\epsilon$, so one can take $\epsilon$ to zero
slowly and retain the positive proportion with exponent
$1+\lambda-o(1)$. No assertion of simultaneous success for
different sign patterns is needed.
