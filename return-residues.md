# What the weighted sum and the low residues can force

For blocks of length two, even keeping **all the actual arithmetic
inside the blocks** leaves room for perfect doubling of the levels
at every step of every matched pair. This holds for a single
sequence obtained from the half-totients by small sparse edits
well before the sampled blocks. The signed real errors on these
blocks change by less than $\exp(-(\ln X)^2)$.

For longer blocks there is a test on the joint interior residues
alone which suffices to force a genuine drop for the actual
half-totients. It is sharp if the starting labels can be freely
assigned. I do not know if any longer weighted sum class passes
this test.

Use the notation of [power returns](power-returns.md).
A drop below the start means $M_j<M_{-1}$ at an interior slot
$0\le j<h-1$. This entails a strict one-step drop somewhere.
Converse implications are not assumed.

## 1. The exact obstruction from a single class

Take a finite class of centers with identical $W_h(n)$ and define
$$
                A(n)=(a_n,\ldots,a_{n+h-2}).
$$
The last entry is determined by these coordinates and $W_h$.
View the vectors modulo $2^b$, reading the bits from low to high.
Each node at depth $l$ is a nonempty residue class of vectors
modulo $2^l$. Give every leaf at depth $b$ demand one, and
each earlier node $u$ demand
$$
               D(u)=\left\lceil\frac12
                    \sum_{v\text{ child of }u}D(v)\right\rceil .
$$

**Test.** If $D(\mathrm{root})>1$, two centers have
$M_j<M_{-1}$ for some $j<h-1$, with $M_j\le b$.
This is true regardless of their earlier prefixes.
In particular it suffices that more than $2^b$ different vectors
occur modulo $2^b$. The demand test can be stronger because
rounding occurs separately at each node.

Indeed for a given assignment of starting labels $p(n)$ modulo
$2^b$ the absence of any such drop is equivalent to the
implications
$$
   p(n)\equiv p(v)\pmod {2^l}
       \ \Longrightarrow\ A(n)\equiv A(v)\pmod {2^l}
                        \qquad (1\le l\le b).                 \tag{1}
$$
For the true labels take $p(n)=P_{n-1}$. If (1) fails, use
the first disagreeing coefficient in the vector at this
precision. The entering prefix differences are divisible by
$2^l$ and the outgoing one is not. Conversely a drop to level
$l\le b$ below the starting level violates (1) by the recurrence.

By (1) each occupied binary prefix at depth $l$ must belong to
one vector node at that depth. The number of such prefixes
needed by a node is at least its demand, by induction since
each binary prefix offers only two children. Conversely, when
the root has demand one, distribute its two children among the
vector nodes in the amounts demanded, leaving any surplus unused.
Repeat inside each node. This assigns one binary label to each
leaf satisfying (1). This proves sharpness for free labels.
For $h=2$ the vector tree itself is binary, so this obstruction
is always absent, no matter how the coefficient values are
distributed within each weighted sum class.

For actual centers in $[2.4X,2.7X]$, fixed $h$ and $b<X$,
the pair furnished by the test gives an actual midpoint at a
legal interior depth with odd current pairing for
$\gg X/\ln X$ choices of $K\in[X,1.03X]$, using the
[prime translate argument](pair-split.md#4-obtaining-the-odd-pairing).
The return identities hold without an upper bound on the
starting level.

## 2. An arithmetic comparison at length two

Fix the parameters $h=2$, $A>2$, $\delta<1/2$ of
[the construction](power-returns.md#2-coprime-products-in-a-single-totient-class).
At scales $X=4^j$ for all sufficiently large $j$, take the
injective sample $\mathcal N$ in its Section 3 and retain one
largest residue class modulo $\lceil(\ln X)^3\rceil$.
This leaves at least $X^{1-2\delta/A-o(1)}$ centers, with the
same power margins for matching. At them
$$
  a_n=F\varphi(u_0)/2,\quad a_{n+1}=F\varphi(u_1)/2,\qquad
  G=F/2^{v_2(F)}=X^{\delta+o(1)}.
$$
Moreover $v_2(F)\gg_{\delta,A}\ln X/\ln\ln X$, since
every one of the $t-o(t)$ remaining primes of the product
contributes at least one factor of two.

There is a single positive integer sequence $\widetilde a_i$
with $\widetilde a_i\le a_i$ for $i\ge3$, agreeing with $a_i$
off a set $E$ with $\sum_{i\in E}1/i<\infty$, such that

* Every edit has size at most $i^{1-\delta+o(1)}$.
  For some $c>0$ and $d=\lfloor c\ln X/\ln\ln X\rfloor$,
  all edits at scale $X$ are multiples of $2^d$, and all
  coefficients at $n-d,\ldots,n+1$ are unchanged.
* At slots $i=-1,0,1$ of every center the original and modified
  prefixes agree modulo $2^d$ and
  $|\widetilde s_{n+i}-s_{n+i}|\le\exp(-(\ln X)^2)$.
  The weighted sums and all current pairings for
  $K\in[X,1.03X]$ agree exactly.
* For **every** pair of distinct centers with the same $W_2$,
  the modified levels satisfy
  $$
     \widetilde M_0=\widetilde M_{-1}+1,\qquad
     \widetilde M_1=\widetilde M_{-1}+2,\qquad
     \widetilde M_1\le (1-\delta+o(1))\log_2 X .
  $$
  All splits are visible. There is no strict drop or extra
  jump anywhere in these returns.

To prove this choose $c$ small enough that $2d+3\le v_2(F)$.
Put $D=\lceil\log_2(4X/G)\rceil$. For each center in increasing
order let $p$ be its current entering prefix at $n-1$, including
any edits already made, and write $r=p\bmod 2^{2d}$ in the least
nonnegative range. Arrange
$$
           \widetilde P_{n-1}\equiv r+a_n/4\pmod {2^D}.          \tag{2}
$$
Indeed $2^{2d}\mid a_n/4$. An edit subtracting $2^d z$ from
$a_{n-1-d}$ subtracts $2^{2d} z$ from $p$. We may therefore
use a unique $0\le z<2^{D-2d}$. This costs less than $2^{D-d}$
and leaves the coefficient positive by the elementary lower
bound $\varphi(i)=i^{1-o(1)}$ (use $\varphi(i)/i\ge
2^{-\omega(i)}$ and $\omega(i)!=O(i)$). The spacing makes
these edits disjoint and preserves every earlier prescription.
The scales are separated by a factor four, so edits are also
disjoint across scales. In the initial prefix at a new scale
the older edits have vanished modulo $2^{2d}$ by distance.
Consequently all center prefixes at the three indicated slots
even agree with the original ones modulo $2^{2d}$.

The next possible edit to the right of $n+1$ is at distance
at least $(\ln X)^3/2$ for large $X$. The geometric tail
bound gives the claimed accuracy. The reciprocal sum of
the edited indices is $\ll\sum_j j^{-3}$ by spacing.
The current positions $n-1-K$ lie between $1.36X$ and
$1.71X$, away from all edits.

Finally put $a=a_n-a_v$ for any returning pair.
Injectivity gives $a\ne0$, and
$$
              2d+2\le v_2(a)<D
$$
since $G\mid a$, $G$ is odd and $|a|<2X$.
If the two residues $r$ in (2) differ, the entering prefix
difference has valuation below $2d$. Otherwise it has
valuation $v_2(a)-2$. In either case its valuation plus one
is **strictly less** than $v_2(a)$. The recurrence now forces
the first doubling of the level, and the return forces the
second, as claimed.

This construction preserves the multiplicative data on
the sampled blocks. It changes the totient law at the edited
predecessors. It therefore limits a counting proof using those
blocks and short backward windows. It makes no assertion that
the same obstruction occurs for the actual sequence.

## 3. A stronger test for a strict drop at any step

If a strict drop at any interior step suffices, one can
strengthen the demand recursion. Inside a node of depth
$l<b$, label each child by its next bit vector
$z\in\{0,1\}^{h-1}$. Join two distinct children if their
bitwise difference modulo two consists of an initial run
of ones followed by zeros (the zeros may be absent).
Give leaves demand one. At a node $u$, take $D'(v)$
copies of each child $v$ and let $D'(u)$ be the minimum
number of singletons or pairs partitioning those copies.
A pair must come from identical or adjacent children.
This is the number of copies minus the maximum matching
size under those rules.

Then $D'(\mathrm{root})>1$ forces a strict drop to some
$M_i\le b$ at a step $0\le i\le h-2$. At $h=3$ two
different child vectors may pair exactly when their
first bits differ.

Indeed, suppose there is no such drop. For a fixed occupied
binary prefix at depth $l$ all vectors agree modulo $2^l$
by Section 1. For any two centers there the difference at
every entering prefix is divisible by $2^l$. Thus at each
slot $i$ the outgoing prefix difference divided by $2^l$
has parity exactly the difference of the two next bits
of $a_{n+i}$ and $a_{v+i}$. A zero followed by a one
therefore gives a strict drop to level $l+1$, impossible.
Hence different vector children served by the same depth-$l$
prefix must be adjacent. Each such prefix offers only two
binary children. Its occupied children thus form a permitted
pair or singleton. By induction each vector child $v$ requires
at least $D'(v)$ occupied binary children. Deleting surplus
copies cannot increase the minimum partition size, proving
the demand bound. This strengthens Section 1 since each
part has size at most two. I do not claim sharpness for
this second test.
