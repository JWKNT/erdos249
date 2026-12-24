# Tiny absolute errors from individually strict two-position pairs

The [joint count](chen-joint.md#5-distinct-increments-in-the-same-narrow-tail-bin)
can pay for a tail window of width **less than one in absolute units**.
There is a tradeoff. If we cannot keep a large strict drop on the
combined row, we get a visible endpoint of tiny absolute error.
Such visible endpoints at unbounded scales would settle Erdős #249.

We can run this tradeoff on many disjoint rows at once. A short
list of previously used bit positions is enough to keep their
middle increments from cancelling, with either choice of signs.

## 1. Statement

Write $L=\ln X$, $a_i=\varphi(i)/2$ for $i\ge3$,
$P_2=0$, $P_i=2P_{i-1}+a_i$ for $i\ge3$. On the unit row $[i]$ set
$$
   P([i])=P_{i-1},\qquad T([i])=\sum_{j\ge0}2^{-j-1}a_{i+j},
   \qquad A([i])=a_i,\qquad W([i])=2a_i+a_{i+1}.
$$
Extend by linearity. For $P,A\ne0$ set
$m=1+v_2(P)$ and $r=1+v_2(A)$. When $W=0$ the three successive
prefixes and real tails are
$$
             (P,2P+A,4P),\qquad (T,2T-A,4T).
$$
In particular $r$ is the middle level whenever $r<m$.

There are absolute constants $c>0$ and $C<\infty$. Put
$$
 H=\lfloor c\sqrt L\rfloor,\quad
 R=\lfloor\log_2 X\rfloor-5H,\quad F=R+H,\quad D=\lfloor .9X\rfloor.
$$
At every sufficiently large integer $X$ there are $H$ rows
$y_1,\ldots,y_H$ with the following properties.

* Each is a nonempty signed sum of at most $C$ two-position pairs
  $[n]-[v]$ with $2.4X\le v<n\le2.7X$. All sites across the whole
  list are distinct. **Every pair** already has $W=0$, a visible
  strict drop and recovery, and nonzero endpoint errors, as in
  [the bounded-sum theorem](chen-bounded-sums.md#1-statement).
* The $r(y_i)$ are distinct. For **every** nonempty signed subset
  $y=\sum_{i\in I}\pm y_i$ we have $W(y)=0$ and
  $$
     \begin{aligned}
          4H<m(y),\qquad &r(y)=\min_{i\in I}r(y_i)\le R,\\
          0<|A(y)|\le X2^{-3H},\qquad
                     &\max(|T(y)|,|4T(y)|)\le 2^{-3H}.
     \end{aligned}                                               \tag{1}
  $$
  Thus the absolute errors at **both endpoints** tend to zero,
  and the middle tail differs from the nonzero integer $-A(y)$
  by at most $2^{-3H}$.
* One of the following holds for the whole list.
  1. Every such $y$ has $m(y)>F$. Its levels are $m,r,m+2$
     with a drop greater than $H$. The middle is visible.
     The endpoints could be hidden.
  2. The $m(y_i)$ are distinct and $\le F$, and every such $y$
     has $m(y)=\min_{i\in I}m(y_i)$. Both endpoints are visible.
     The middle need not give a strict drop.
* For any one designated site, at $\gg X/L$ integer depths
  $K\in[X,1.03X]$ it is the only site with $a_{i-1-K}$ odd
  in the **entire list**. At these same depths all signed subsets
  containing its row have odd current pairing. The same physical
  positions work across depths $K,K+1,K+2$.

The argument below gives a large constant $C$. A
[separate count](chen-22.md) gives $C=22$ and a
[second moment estimate](chen-12.md) lowers this to **$C=12$**.
The assertion for $H$ rows
uses $O(\sqrt{\ln X})$ sites overall, and a single row uses a
bounded number. We prove neither that the second alternative
occurs infinitely often nor that a combined tail in the first
alternative must be nonzero.

## 2. Gathering enough choices

Take $D_0=c_0\sqrt L$ from
[the joint moment estimate](chen-joint.md#4-minor-arcs-and-the-joint-moment)
and choose $c$ so small that $D_0\ge 20H\ln 2$.
Section 5 of that proof gives a pool of disjoint, individually
visible strict pairs with at least
$$
                   \gg Xe^{D_0}/L^{.13}                         \tag{2}
$$
different labels on sums $z$ of $2k$ distinct pairs, for an
absolute integer $k$. The labels are
$$
               \left(A(z),\,\lfloor e^{D_0}T(z)/X\rfloor\right).
$$
In forming each pool we can exclude any $O_k(H)$ previously
used sites. Indeed the site incidence probability is $O(X^{-.2})$
in each sample before the record deletion, and the deletion
loses a vanishing proportion. The probability that any of the
$2\lceil X^{.05}\rceil$ draws hits an excluded site is $o(1)$.
This is compatible with the positive probability in the Markov
argument for (2).

There are $O_k(e^{D_0})$ second coordinates in (2), since
$|T(z)|\ll_k X$. Hence within **one** such bin of width
$Xe^{-D_0}$ there are $\gg X/L^{.13}$ choices with distinct
integer increments. Retain one sum per increment.

It suffices throughout the rest of the construction to replace
$T$ by the truncation $T^{(b)}$ using $0\le j<b$ where
$b=\lceil 2\log_2 X\rceil$. The omitted tail per site is at most
$(i+b+1)2^{-b-1}$ by $a_i\le i/2$, hence the error per sum
is $O_k(1/X)$. The truncated values in our bin therefore lie
in an interval of length at most $2Xe^{-D_0}$.

## 3. Matching and avoiding used bits

Build $2H$ rows in succession, using a fresh pool at each step
outside the sites of the earlier rows. Compare the retained sums
in Section 2 on the following data.

1. Record the bin of $T^{(b)}(z)$ of width $2^{-4H}$ and the
   bin of $A(z)$ of width $X2^{-4H}$.
2. Record the low $4H$ bits of $P(z)$.
3. For each previous row $y'$ record bit $r(y')-1$ of $A(z)$,
   numbering from zero. If $m(y')\le F$ also record bit
   $m(y')-1$ of $P(z)$. For signed integers use the corresponding
   bits of residues modulo powers of two.

The numbers of possibilities for the two bins are
$O_k(X2^{-16H})$ and $O_k(2^{4H})$, respectively.
Step 2 costs at most $2^{4H}$, and Step 3 at most $2^{4H}$.
Thus the number of classes is $O_k(X2^{-4H})$.
One class contains $\gg 2^{4H}/L^{.13}$ distinct increments.
Within the increment bin, any single residue modulo $2^R$
accounts for at most
$$
                    1+X2^{-4H-R}=O(2^H)
$$
of them. Choose two sums in that class with different increments
modulo $2^R$, subtract, and cancel common pairs. The result $y$
has distinct sites and
$$
  m(y)>4H,\quad r(y)\le R,\quad
  0<|A(y)|\le X2^{-4H},\quad |T(y)|\le 2\cdot2^{-4H}.
$$
Here $P(y)\ne0$ because each $P_j$ for $j\ge3$ exceeds the
sum of all its predecessors. The bound on $T$ includes both
truncation errors. The support uses at most $4k$ pairs.

A first differing bit cannot be a bit on which two integers
agree. Thus the new $r$ avoids every earlier $r$, and if the
new $m$ is at most $F$ it avoids every earlier $m$ in this range.
These checks require only the indicated low bits.

Of the $2H$ rows keep $H$ on the same side of the cutoff $F$
for $m$. Distinct valuations give the asserted minimum rule
for $A$ and, on the low side, for $P$ as well. On the high
side divisibility by $2^F$ is preserved. The triangle inequality
gives (1) since $8H\le2^H$ eventually. Finally use
[the translated-prime bounds](parity-packing.md#1-a-bound-for-a-neighborhood-of-a-binary-subspace).
A designated site is odd with probability $\gg 1/L$, and the
probability it is odd together with any other is
$O_k(H(\ln L)^2/L^2)=o(1/L)$ by a union bound. This proves the
common-depth assertion.

## 4. What exact cancellation would require

Fix any choice of the lists in Section 1. If
$S=\sum_{n\ge1}2^{-n}\varphi(n)$ is rational with odd denominator
part $q$, eventually $qT([i])$ is an integer at every site by
$$
               P_{i-1}+T([i])=2^{i-2}(S-3/4).
$$
Thus (1) forces $T(y_i)=0$ for **every** row. The same identity
then gives $2^D\mid P(y_i)$ since $q$ is odd and all sites
exceed $2.4X-1$. At these scales only the first alternative
can occur. The $2^H$ ordinary subset sums have identical
entering and exit tails, both zero. Their middle tails are
distinct integers, since subtracting two subsets leaves a
nonempty signed subset with $A\ne0$.

Conversely, exact zero for even one nonempty signed subset at
any scale would imply rationality, by the identity and the
nonzero signed sum of the distinct powers of two. If $S$ is
irrational, at unbounded scales **all** the nonempty signed
subsets have $m\le D$, by
[the successive-scale determinant](comparing-returns.md#3-visibility-and-the-interior-dichotomy).
Indeed after removing the common power at $\lceil2.4X\rceil$
the remaining absolute multiplier lies in $[1,2^{.4X}]$,
and (1) gives more than the required real bound.

Consequently one can test for irrationality by reading the
prefixes through bit $D-1$ on just one selected row per scale.
The test is whether some bit is nonzero at unbounded scales.
There is also a test using only finite real-tail intervals.
A certified nonzero tail on such rows at unbounded scales
suffices. For the converse apply the same successive-scale
argument separately with the exponent $b_0-2$, where
$b_0=\lceil2.4X\rceil$, in place of $b_0-2-D$. At unbounded
scales it gives
$$
     \|j 2^{b_0-2}S\|\ge 2^{-\lceil .4X\rceil}/100
                \quad (1\le j\le 2^{\lceil .4X\rceil}).
$$
The norm denotes distance to the nearest integer. Hence on
these scales every signed subset in (1) has absolute entering
tail at least this large. Truncation to $\lceil .5X\rceil$
terms certifies nonvanishing. The scales in this argument can
differ from the simultaneous visible scales.

## 5. A finite family with both properties

At $X=2^{20}$ the [search](experiments/adjacent/returns/edge_search.cpp)
found eight rows $y_1,\ldots,y_8$ on 64 distinct sites. Each uses
four individually strict pairs, with signs $+,+,-,-$. Here we
get the two desired features together. **All 6,560 nonempty signed
subsets**, counting opposite signs separately, have a visible
strict drop and nonzero absolute error on both endpoints.
For $y=\sum_{j\in I}\pm y_j$ the levels are
$$
         m=19-\max I,\qquad r=1+\min I,\qquad m+2.
$$
In particular $m\ge11$ and $r\le9$. The
[integer certificates](experiments/adjacent/returns/tiny_rows.py)
give, simultaneously,
$$
      2^{-29}<|T(y)|<2^{-13},\qquad
      |4T(y)|<2^{-11},\qquad |T(y)|/2^m<2^{-24}.
$$
The same normalized bound holds on exit. At $K=1056207$ all
eight individual rows are odd, hence so is every sum involving
an odd number of rows. There is also a list of 64 depths, each
isolating a different single odd site. This supplies odd pairing
even for sums with an even number of rows, at other depths.

The search orders sums of two edges by estimated real tail.
It matches the low bits of the prefix and increment, flipping
one chosen bit in each to prescribe the two levels exactly.
It keeps just the most recent candidate per key, so makes no
optimality claim. The verifier checks the listed sites independently,
using 80 terms and an integer bound for each discarded tail.

    c++ -O3 -std=c++17 experiments/adjacent/returns/edge_search.cpp -o /tmp/edge_search
    /tmp/edge_search
    python3 -B experiments/adjacent/returns/tiny_rows.py

These finite bounds are independent of the asymptotic constants.
