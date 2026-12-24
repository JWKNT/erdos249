# Smaller tail errors with full order on the chosen pair

Use the notation of [large odd denominators](large-odd-pairs.md).
Let $a_i=\varphi(i)/2$, $s_i=\sum_{v\ge1}2^{-v}a_{i+v}$,
$P_i=\sum_{u=3}^i 2^{i-u}a_u$ and $A_m(i)=P_i\bmod 2^m$.
For a pair of gap $g=|i-j|>0$ write
$$
    U(i,j)=\frac{P_j-2^g P_i}{2^g-1}\quad(i<j),\qquad
    Q(i,j)=\operatorname{den} U(i,j)
$$
and use these values also in the reverse orientation.
Put $J=[2.4X,2.7X]\cap\mathbb Z$, $L=\ln X$, $B=\ln L$ and
$$
 k=\lfloor2B-20\sqrt{2B\ln B}\rfloor-1,\qquad
 \delta=1/B,\qquad R=\lceil16B\log_2 X\rceil.
$$
A successful pair at level $m$ will have
$$
 \begin{gathered}
  i,j\in J,\quad g\ge R,\qquad
  A_m(i)-A_m(j)\equiv2^{m-1}\pmod{2^m},\\
  Q(i,j)>2^{(1/2-\delta)g},\qquad
                  \operatorname{ord}_{Q(i,j)}(2)=g .           \tag{1}
 \end{gathered}
$$
Thus the order condition holds on the **same pair** as the split.
Use weights $+1,-1$, with current difference $a_{i-K}-a_{j-K}$
odd. The [two-position sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/L$ legal depths $K\in[X,1.05X]$ per pair.

## 1. Results

**Every large scale.** Set $w=\lfloor\sqrt B\rfloor$ and
$H=\lceil 2^w B\sqrt{XR B2^k}\rceil$. For all but $o(X/L)$
primes $p$ in $J$, one of $i=p-1,p$ has successful pairs
at $w$ or more distinct levels
$$
    k<m\le\lfloor\log_2 H\rfloor,\qquad
    R\le g\le H,\qquad |s_i-s_j|\le H.
$$
The partner is at the same offset from a prime at each level.
In particular
$$
       |s_i-s_j|/2^m \ll\sqrt X\, L^{1/2-\ln2+o(1)}
                         =o(\sqrt X).                         \tag{2}
$$
At $\gg X/L$ depths per such $p$ we can keep $(1-o(1))w$
of the levels simultaneously with odd pairing, by averaging
as in [the same-offset result](same-offset.md#5-odd-pairing-and-the-remaining-problem).

**A power saving at scales of bounded ratio.** There exist
constants $c>0$ and $C>1$ such that for every sufficiently
large $Z$ there is $X\in[Z,CZ]$ with the following property.
At $\gg X/L^C$ endpoints $i$ there are $\ge c\log_2 X$
distinct levels $c\log_2 X<m\le\lceil\log_2 X\rceil$, each
with $\ge X^c$ distinct partners satisfying (1) and
$$
         g\ge X^c,\qquad |s_i-s_j|\le X^{1/2-c},
           \qquad |s_i-s_j|/2^m\le X^{1/2-2c}.                 \tag{3}
$$
At $\gg X/L$ depths per endpoint these counts hold with odd
pairing, using the same depths across all selected levels.
In (3) we can replace $\delta$ in (1) by $X^{-c}$.
The proof uses the projection estimate for consecutive
proportional totients. Its positive constant can be very small.

## 2. A fixed endpoint on either side

Write $D$ for either upper precision in Section 1, so $D<R$.
Take a fixed endpoint and some partners all on one side of it.
Require their distances from the endpoint to lie in
$[r,(1+\delta)r]$ with $r\ge R$, and require distinct partners
to be separated by at least $R$. Among partners failing the
denominator or order condition of (1), the labels $A_D$ take
at most **five distinct values**.

**Small denominators.** If two denominators fail the strict
inequality in (1), their product is at most
$$
           2^{(1-2\delta)(1+\delta)r}\le 2^r/X^{16}.
$$
For a fixed earlier endpoint $i$ their two estimates $U$
differ by at most $8X2^{-r}$, since
$U(i,j)-s_i=(s_i-s_j)/(2^{j-i}-1)$. So they coincide.
The labels of their later endpoints are both $-U\bmod 2^D$.

For a fixed **later** endpoint $i$ the estimates at earlier
partners $j$ satisfy $U(j,i)\equiv-P_i\bmod 2^{\lceil r\rceil}$.
Their absolute values are at most $2X$ by the defining sum.
A nonzero difference would have numerator at least $2^r$
in magnitude and denominator at most $2^r/X^{16}$. Again
they coincide. If $j<j'<i$ are two such partners, then
$$
                P_{j'}+U=2^{j'-j}(P_j+U).
$$
Thus all except perhaps the earliest partner have label
$-U\bmod2^D$, giving at most two labels.

**Large denominator and smaller order.** Such gaps have
$g=2t$ and order $t$, because $1/2-\delta>1/3$ eventually.
For each pair write $Z_t=(2^t-1)U\in\mathbb Z$. There can
be at most three such partners. For a fixed earlier endpoint
the [four-point proof](large-odd-pairs.md#the-exact-order-for-3)
applies directly. In fact $t\ge R/2$, the ratio of extremes
is at most $1+\delta<6/5$ and all separations exceed
$4\log_2 X$. These are the only size conditions it uses.

For a fixed later endpoint $i$ we have
$$
       |Z_t|\le 2X2^t,\qquad
          Z_t+(2^t-1)P_i\equiv0\pmod{2^{2t}}.                \tag{4}
$$
For $t_1<t_2<t_3$ the determinant of rows $(1,2^t,Z_t)$
is divisible by $2^{2t_1+t_2}$. Indeed add $(2^t-1)P_i$
to the last column and expand along that column using (4).
The original determinant is $O(X2^{t_2+t_3})$, strictly
smaller in magnitude since $t_3\le(1+\delta)t_1$.
So all the points are collinear.

Suppose there are four indices $t_1<t_2<t_3<t_4$. Write
$Z_t=A2^t+B_0$ on the line. From the last two instances
of (4) we obtain $v_2(A+P_i)\ge t_3$ by subtraction,
then $v_2(B_0-P_i)\ge2t_3$. Thus $v_2(A+B_0)\ge t_3$.
The first two points bound $|A+B_0|\ll X2^{t_1}$ and the
odd part of its denominator by $2^{t_2-t_1}-1$. If nonzero,
its magnitude would be at least $2^{t_3-(t_2-t_1)}$,
impossible since $t_3-t_2\ge R/2$. Hence $A+B_0=0$.
Now all four estimates equal $A$, whose denominator divides
$2^{t_2-t_1}-1$ by using the first two points. This is
smaller than the required $2^{(1-2\delta)t_1}$. Combining
the two cases gives the five-label bound.

## 3. Prime centers at every large scale

Form the [prime groups](large-odd-pairs.md#2-few-bad-later-partners)
with $H=E$ from Section 1, low precision $k$ and
$D=\lfloor\log_2 H\rfloor$. We recall the facts needed here.
Remove $o(X/L)$ primes for which $A_k(p-1)\ne0$, and any
boundary endpoint. Group the rest by an interval of $H$
integers, a bin of width $H$ for $s_p$ and the label $A_k(p)$.
The number of groups is
$$
        O(X^2 2^k/H^2)=O\left(\frac{X}{2^{2w}B^3R}\right).
$$
Tails differ by at most $H$ in both slots. The ordered label
pairs $(A_D(p-1),A_D(p))$ are distinct in a group since they
determine $(p-1)/2\bmod2^D$ and the prime interval is short.

Take any $R$-separated subset of a group in which no two
centers give (1) in either slot. It has size $O(B)$. Indeed
partition its diameter $Z_0>0$ into $O(1/\delta)$ pieces of
length at most $\delta Z_0/4$. For each piece take the farther
extreme from its midpoint. Distances of its members to this
extreme have ratio at most $1+\delta$ and are at least $R$.
In each slot members either agree with the extreme at $D$
or fail a denominator or order test, since a disagreement at
$D$ gives an exact first split above $k$. Section 2 allows
at most six possible labels per slot including agreement.
Thus there are at most 36 members in the piece. The case of a
singleton requires no partition.

In each group let $N$ count centers having fewer than $w$
successful levels in both slots with partners in the group.
Take a maximal $R$-separated subset of these centers. As in
[the random-bit argument](large-odd-pairs.md#3-counting-levels-with-a-large-denominator),
prescribe one fair bit independently for each slot and level.
Keep a member of the subset if it meets the prescriptions
at all its successful levels. Each survives with probability
at least $2^{-2w}$. Two survivors cannot give (1) together
since both would have to meet the same prescription at the
first differing bit. The previous paragraph bounds their
number by $O(B)$. The maximal subset thus has $O(2^{2w}B)$
members.

Assign all $N$ centers to their nearest member of this subset.
Those assigned to one member differ by at most $2R$.
Cauchy–Schwarz within each group, followed by the
[prime-pair estimate](large-odd-pairs.md#4-keeping-the-logarithmic-saving-in-2)
at distance $2R$, gives
$$
                 \sum N^2\ll 2^{2w}B\, XR/L^2 .
$$
Here the diagonal costs $O(X/L)$ before the factor
$2^{2w}B$, which is absorbed since $R>L$. Cauchy–Schwarz
over the groups now gives $\sum N\ll X/(BL)$. This proves
the first result, using $2^k=L^{2\ln 2-o(1)}$ in (2).

## 4. A power saving using proportional totients

We need one input from the
[three-label projection estimate](consecutive-growth.md#3-applying-the-projection-bound).
There are absolute $C_0>1$ and $1/2<\theta\le 3/5$ such that
for every large $Z$ we can choose $X\in[Z,C_0 Z]$ with
$\gg X/L^{C_0}$ centers $n$ having $n-1,n,n+1\in J$.
For any subset of these centers, if the three slots together
give $N$ distinct labels $A_D$, where $D=\lceil\log_2 X\rceil$,
the subset has size $O(N^{1/\theta})$. This uses proportional
half-totients at consecutive positions, produced by the
[prime tuple construction](consecutive-growth.md#1-a-supply-of-consecutive-integers).
The scale is fixed before choosing the subset.

Put $\gamma=(\theta-1/2)/12$ and for this proof take
$$
  b=w_0=\lceil\gamma\log_2X\rceil,\qquad
  R_0=T=\lceil X^{2\gamma}\rceil,\qquad \delta_0=X^{-\gamma}.
$$
Group all endpoints in $J$ by their $A_b$ label and a bin
of width $X^{1/2-\gamma}$ for the tail. Inside a group
count a level $b<m\le D$ at an endpoint if it has partners
at that exact split with at least $T$ distinct $A_D$ labels,
all satisfying (1) using $R_0,\delta_0$ in place of $R,\delta$.
Call an endpoint bad if fewer than $w_0$ levels count.

### Counting bad labels in one group

Select one bad representative for each $A_D$ label present
among the bad endpoints. On this list, each representative
has only $O(R_0)$ later partners violating the gap,
denominator or order conditions. To check this, first charge
the $O(R_0)$ gaps shorter than $R_0$. For larger gaps
the [fixed-start estimate](large-odd-pairs.md#2-few-bad-later-partners)
gives at most one representative with small denominator in
each bin $[r,(1+\delta_0)r)$, since they would all share a
full label. Indeed $\delta_0 R_0\gg\ln X$, and there are
$O(X^\gamma L)$ bins. The
[four-point argument](large-odd-pairs.md#the-exact-order-for-3)
excludes at most $O(L^2)$ more partners with larger denominator
and smaller order.

Color the representatives from latest to earliest, avoiding
the colors of the forbidden later partners. This needs only
$O(R_0)$ colors and **every** pair of representatives in one
color meets all three extra conditions. Within one color the
[binary tree count](power-pairs.md#2-counting-labels-that-have-few-opportunities)
gives at most $2T(D+1)2^{w_0}$ representatives. The tree
reads the distinct labels from the low end. A level with $T$
leaves in the opposite branch counts at every endpoint in the
given branch, so the bound applies to these bad representatives.
Choosing a bad representative before coloring is important
since positions with the same label need not have the same
denominators.

### Applying the projection

Across all groups the number of distinct labels on bad
endpoints is therefore at most
$$
   O(X^{1/2+\gamma}2^b R_0 T(D+1)2^{w_0})
                    =X^{1/2+7\gamma+o(1)} .
$$
As $1/2+7\gamma<\theta$, the projection estimate leaves
only $o(X/L^{C_0})$ centers at which all three slots are bad.
Each good endpoint serves at most three centers.

For a good endpoint fix $w_0$ counted levels and $T$ partners
per level. Use the [simultaneous odd pairing estimate](power-pairs.md#4-keeping-odd-pairing-at-one-depth)
on these prescribed lists. Before conditioning on $i-K$
being prime $3\bmod4$, the fraction of depths losing at
least half a given list is $O(L^{-5}+X^{-1/2}L)$.
Conditioning costs $O(L)$ and taking the union over
$w_0=O(L)$ levels costs another $O(L)$. Hence
$\gg X/L$ depths keep at least $T/2$ even partners on
**every** selected level simultaneously. This gives (3)
with, for example, $c=\gamma/4$ and sufficiently large $C$.

The absolute and normalized upper bounds still grow with
$X$. At the [smaller tolerance](three-close.md#1-the-triangle-theorem)
needed for irrationality the number of real bins alone can
exceed the label count that the projection forces. This is
the remaining limitation of this argument.
