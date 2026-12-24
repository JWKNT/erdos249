# Two small errors on the same pair, and a tradeoff for repeating the gain

At an affine pair of prime products, the three neighboring
tail values are determined by two real coordinates. This gives
**two exact comparisons at once** on the same two positions.
If we cannot repeat the prescribed gain in a given real window,
we can force two much higher midpoint levels in that window.

## 1. Results

Write $a_n=\varphi(n)/2$, $P_2=0$, $P_n=2P_{n-1}+a_n$,
$s_n=\sum_{j\ge1}2^{-j}a_{n+j}$ and $E_n=P_n-P_{n-1}$.
Use the [prescribed local word](fixed-word-matches.md#1-result)
with
$$
 L=\ln X,\quad H=R=\lceil L^{1/4}\rceil,\quad
 m_0\le m\le H,\quad 1\le G\le H,\quad F=G+H,\quad
 z=2^G w,\quad w\text{ odd modulo }2^H .
$$
Choose the parity of the centers and the two signed targets
there. Every center below satisfies (2) of that result. In
particular its first two local levels are $m,m+G$ and
$E_{n+1}/E_n\equiv z\bmod 2^F$.

For a pair of centers write $\Delta P_i=P_{n'+i}-P_{n+i}$ and
similarly for $s,a$. A comparison at slot $i$ has level $b_i$
if $v_2(\Delta P_i)=b_i-1$. Its normalized error is
$|\Delta s_i|/2^{b_i}$. Put $D=\lceil\log_2(20kX)\rceil+2$
where $k$ is the absolute tuple size.

**Two depths near the square root.** For all sufficiently
large $X$ there are $\gg X/L$ depths $K$, each with at least
$X\exp(-O(\sqrt L))$ disjoint pairs of centers. Two slots
$-1\le i<j\le1$ work on each pair, with
$$
 \begin{gathered}
 0<|n'-n|\le\sqrt X\exp(O(\sqrt L)),\qquad
 \max_{t=-1,0,1}|\Delta s_t|\le\sqrt X\exp(O(\sqrt L)),\\
      \sqrt L\le b_i\le b_j\le D,\qquad b_j-b_i\in\{0,1\}.
 \end{gathered}                                                  \tag{1}
$$
Use the same two current positions $n+i-K,n'+i-K$ with
coefficients $+1,-1$ and odd pairing at **both** depths
$K,K+j-i$. Both comparisons have full order as defined below.
We can take the same slots and levels throughout after thinning.
The depths can be two steps apart.

**Tradeoff.** More generally there is an absolute $C$ such that
for real $W>0$ and integers $b,d$ with
$$
  1\le b\le d\le\lfloor\log_2 X\rfloor,\qquad
   X\,2^{d+4b}\exp(C\sqrt L)\le W^2,\qquad W\le X/100,           \tag{2}
$$
we have at least one of the following conclusions. In both,
$0<|n'-n|\le W$ and $\max_{t=-1,0,1}|\Delta s_t|\le W$.
All claims are for $\gg X/L$ starting depths. Each depth
has at least $X\exp(-O(\sqrt L))$ anchors.

* **High levels.** We have disjoint pairs with
  $d<b_i\le b_j\le D$ and $b_j-b_i\in\{0,1\}$, with the
  same positions and odd pairing at both depths as in (1).
  Both normalized errors are at most $W/2^{d+1}$.
* **Repeated gain.** At slots $0,1$ each anchor has at least
  $b$ different levels $b<B\le d$, with at least $2^b$ distinct
  partner centers per level, satisfying
  $$
        b_0=b_1=B,\qquad
        \frac{\Delta P_1-\Delta P_0}{\Delta P_0}
                      \equiv z\pmod {2^F}.                     \tag{3}
  $$
  Thus the difference has level $B+G$. The same two positions
  work with odd pairing at depths $K,K+1$, and at $K$ the
  four-position difference also has odd pairing. Partners
  can be shared.

In either conclusion the reduced denominator $Q$ of
$(P_{e+g}-2^gP_e)/(2^g-1)$ for the earlier endpoint $e$ and
gap $g=|n'-n|$ at **each** of the two slots satisfies
$$
          Q>2^{(1/2-1/L)g},\qquad \operatorname{ord}_Q(2)=g .
$$

For example, fix $0<\rho<1/2$ and $0<6\sigma<1-2\rho$.
At $W=X^{1-\rho}$ take $b=\lfloor\sigma\log_2 X\rfloor$ and
$d=\lfloor(1-2\rho-5\sigma)\log_2 X\rfloor$. Either the
prescribed gain repeats at many levels with a power saving
in both absolute errors, or both normalized errors on one
pair are at most $X^{\rho+5\sigma}$. At $W=Xe^{-L^{2/3}}$,
$b=\lceil\sqrt L\rceil$, $d=\lfloor\log_2 X-4L^{2/3}\rfloor$
we get a repeat with both errors $\le W$ or a pair with both
normalized errors $\le\exp(2L^{2/3})$. In neither case do
we get vanishing normalized error. Indeed (3) in these
families forces at least one normalized error to be $\ge1/6$
by $2\Delta s_0-\Delta s_1=\Delta a_1$ and the valuation
calculation below.

## 2. What the affine pair gives

Use the single successful pair of forms in
[the prime sample](fixed-word-matches.md#4-a-longer-word-and-the-prime-sample).
It gives $N\ge X\exp(-C_0\sqrt L)$ centers in $[X,8kX]$. They
lie in one progression with step $d_0$ divisible by 20 and
at least $\exp(c\sqrt L)$. Indeed $d_0$ is the final modulus
divided by the gap of the two forms, and the distinct clearing
primes have total logarithm $\gg R^2$ and divide no gap.
The lifts at two and five are retained.

Both $a_n,a_{n+1}$ are injective affine functions of $n$ on
the sample, with positive slopes at most $1/2$. As in the
[slope calculation for the word](repeated-word.md#2-setting-the-ratio),
write $x=\Delta a_0$ and $\Delta a_1=\xi x$ where $\xi$ is a
fixed rational unit at two with $\xi\equiv z-1\bmod 2^F$.
In particular $x\ne0$. Put $u=\Delta P_{-1}$. Then
$$
             \Delta P_0=2u+x,\qquad
             \Delta P_1=4u+(2+\xi)x .                         \tag{4}
$$

Let $l=\min(v_2(2u),v_2(x))$, the first bit where either
term is nonzero. The table lists two guaranteed slots.

| First nonzero at bit $l$ | Slots | Levels |
|---|---|---|
| Only $2u$ | $-1,0$ | $l,l+1$ |
| Only $x$ | $0,1$ | $l+1,l+1$ |
| Both | $-1,1$ | $l,l+1$ |

In the last row $2u+x$ cancels at bit $l$, but $4u+(2+\xi)x$
does not. The levels listed are all at most $D$ since
$l\le v_2(x)\le\log_2(4kX)$. Thus two different centers
cannot have identical labels at precision $D$ in two slots.
If $2^d\mid u,x$ the listed levels exceed $d$.
If instead $2^{d+F}\mid u$ and $v_2(x)<d$, the second row
applies with $B=1+v_2(x)$, and (4) gives (3) by division.
In this case $v_2(\Delta a_1)=B-1$ as well.

Partition the centers by the intervals of length $W/4$
containing $n$ and $s_n$ respectively, making $O_k(X^2/W^2)$
cells. In a cell all three real comparisons satisfy the
bound $W$ by the slope bounds and
$$
  2\Delta s_{-1}=\Delta s_0+x,\qquad
  \Delta s_1=2\Delta s_0-\xi x .
$$

## 3. The high-level matching

Call a comparison eligible if it has the denominator and
order required in Section 1. At each slot and each center,
the partners failing eligibility occupy at most $J=O_k(L^2)$
different labels modulo $2^D$. Indeed apply the
[fixed endpoint estimate](full-order-errors.md#2-a-fixed-endpoint-on-either-side)
with $\delta=1/L$ and multiplicative distance bins of ratio
$1+\delta$, separately on the two sides. There are $O(L^2)$
bins. The spacing $d_0$ exceeds $100L\log_2(10kX)$ and $D$,
so all the size comparisons of that proof hold for tails
of size $O_k(X)$ as in [the earlier application](cross-centers.md#4-forcing-the-comparisons).
There are at most five failing labels per bin and side.

Within cells take a maximal disjoint matching of pairs with
$2^d\mid u,x$ whose two comparisons in the table are eligible.
If this covers at least half the sample we have the high
levels case, subject to the depth count below.

Otherwise work with the unmatched centers. For each cell and
each pair of residues $P_{n-1},a_n\bmod 2^d$ we claim there are
only $O(J^2)$ such centers. Indeed if any one slot label
modulo $2^D$ occurs more than $2J+1$ times there, the other
two labels are separately injective among those occurrences.
At a fixed member at most $2J$ of the others fail eligibility
at one of these two slots. The table has to select those
two slots because the third agrees. This contradicts
maximality. Thus every slot label has multiplicity at most
$2J+1$. A given center can now have at most $3J(2J+1)$
partners failing eligibility at any slot. This proves
the claim.

## 4. Counting the repeated gains

In each cell group the unmatched centers by
$$
                  P_{n-1}\bmod 2^{d+F},\qquad a_n\bmod 2^b .
$$
Within this group centers in distinct classes of $a_n\bmod 2^d$
give precisely (3) at a level $b<B\le d$. In either slot
zero or one their labels are distinct even modulo $2^d$.
Consequently a given center loses at most $2J$ other classes
through some failure of eligibility in these two slots.

Call a center poor if fewer than $2b$ levels each give it
$4\cdot 2^b$ eligible partners from distinct classes. In each
class containing poor centers choose one poor representative.
Form a binary tree from their distinct residues $a_n\bmod2^d$
in order of increasing bit significance, skipping the common
first $b$ bits. At every leaf fewer than $2b$ levels have
at least $4\cdot 2^b+2J$ leaves in the opposite branch.
Otherwise its representative would have enough eligible
partners at all those levels.

The [binary tree bound](power-pairs.md#2-counting-labels-that-have-few-opportunities)
gives at most $O((2^b+J)(d+1)2^{2b})$ representatives.
Each represents $O(J^2)$ centers by Section 3. Multiplying
by the number of cells and groups gives in total
$$
   \#\{\text{poor centers}\}\ll_k
    (X/W)^2\,2^{d+F+b}\,(2^b+J)(d+1)2^{2b} J^2
           \ll_k (X/W)^2\,2^{d+F+4b} L^7 .
$$
By (2) this is $o(N)$, choosing $C>C_0+1$ sufficiently large
since $F=O(L^{1/4})$. Thus at least $N/3$ anchors have
the stated extra levels and partners before the parity test.

## 5. Both comparisons at the same current positions

Take $0.38n\le K\le0.40n$ with $q=n+i-K$ prime $11\bmod20$,
where $i$ is the first selected slot. There are $\gg_k X/L$
choices per anchor. At depth $K+j-i$ the endpoints of the
same positions are in the second slot. They are legal
throughout since $|n'-n|\le W/4\le X/400$, and the label
precisions are below $K$. For a fixed partner only
$O_k(X(\ln L)^2/L^2)$ of these choices give an odd entry
also at $n'+i-K$ by the
[two-position sieve](halfway.md#2-two-positions-within-42k-of-the-target).
So the high-level matching gives $\gg N X/L$ incidences.
One may first fix the two slots and levels by pigeonholing,
losing only a factor $O(L)$ since the levels are equal
or consecutive.

For repeated gains fix the lists of $4\cdot 2^b$ partners
at $2b$ levels before choosing the depth. At each level
averaging over partners costs at most twice the displayed
exceptional count to keep half the list. Averaging again
over levels still leaves $\gg_k X/L$ depths per anchor
with at least $b$ levels and the required partner counts.
Here $i=0$. At the same starting depth the two additional
positions $q+1,n'+1-K$ are both $12\bmod20$ by $20\mid d_0$.
Their half-totients are even. This proves odd pairing also
for the four-position difference.

In either case there are $O_k(X)$ possible depths and each
can use at most the number of initial anchors under
consideration. Thus $\gg_k X/L$ of them retain at least a
constant times that number divided by $L$. Finally set
$b=d=\lceil\sqrt L\rceil$ and take equality in the lower
bound on $W^2$ in (2). There is no possible repeated level
in $(b,d]$. This gives (1).
