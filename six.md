# A restriction on failure to split with six columns

Use the notation and hypotheses of [the eight-column test](eight-split.md).
In particular
$$
 L=\ln\ln X,\quad M=2^r\asymp XL,\quad D=r+h,
 \quad h=\left\lceil\lceil\log_2 X\rceil
              \exp(-\gamma(\ln L)^2)\right\rceil,
$$
where $0<\gamma<0.8178146464$. Use the intervals $I,J$ there.
Write $G=\mathbb Z/2^D\mathbb Z$ and $a_e=\varphi(e)/2$.
Sums and differences of sets in this note are in $G$. Thus
$2A=A+A$ denotes all two-term sums, and $2\cdot A$ denotes
the set of individual doubles.

At unbounded scales under irrationality the moving-denominator
bound of [Section 1](eight-split.md#1-a-short-list-of-separated-labels)
holds, namely
$$
     \|u 2^{2X+2}S\|\ge 1/(20\cdot 2^h)
                          \qquad(1\le u<2^h).                \tag{1}
$$
Work at any sufficiently large such scale, assuming **no**
balanced signed sum on at most six distinct endpoints of $I\cup J$
vanishes modulo $2^r$ and fails modulo $2^D$. A violation would
give the midpoint at its first split, with current parity available
as in the eight-column test.

Let $A$ be the set of distinct labels $A_e(D)$ on usable positions
of $J$ in [Section 2](eight-split.md#2-representing-the-doubled-label-at-both-precisions).
Then
$$
 \boxed{
   |A|\ll M(L/h)^2,\qquad
   |A+A|,\ |A-A|\ll ML/h .
 }                                                            \tag{2}
$$
These same cardinalities hold at the lower precision $r$.
Moreover, with $C=0.8178146464008\ldots$ as in
[the localized totient bound](eight-split.md#3-the-number-of-available-corrections),
$$
 |A-2\cdot A|
       \ge\frac X{\ln X}\exp((C+o(1))(\ln L)^2).
                                                               \tag{3}
$$
Consequently
$$
 \frac{|A-A-A|}{\max(|A+A|,|A-A|)}
                 \ge \exp((C-\gamma+o(1))(\ln L)^2).
                                                               \tag{4}
$$
Thus a six-column failure requires sparse one- and two-term
label sets together with a much larger set of three-term
differences. This is a necessary condition. We do not show it
is impossible.

## 1. Projection to the lower precision

Let $U$ be the high labels $A_i(D)$ for $i\in I$. Partition $I$
into two consecutive halves of sizes differing by at most one,
with corresponding sets of labels $U_1,U_2$.
We use three choices of $(B,T)$:
$$
           (A,U_1+U_2),\qquad (A+A,U),\qquad (A-A,U).
$$
Then
$$
                       |B+A|,\ |B+T|\le M .                 \tag{5}
$$
Indeed the reduction to $\mathbb Z/M\mathbb Z$ is injective on
each of these sets. Compare two representations agreeing after
reduction. Moving all negative terms across the equality gives
at most three labels on each side. All $I$ positions on an
individual side are distinct by construction. On one side,
three $J$ terms, if present, may repeat a label. Represent two
copies of any repeated label using the simultaneous replacement
on two distinct positions from the cited Section 2, reserving
the other position first. This also works when all three labels
are the same, by keeping an original position and replacing
the other two copies. The same operation suffices for sides
using only two $J$ terms. All replacements work at both precisions.
There is no need for disjointness across the two sides, since
common physical positions cancel. The remaining balanced
relation on at most six positions lifts to $D$ by hypothesis,
as required. This also proves injectivity on $A$ and $A\pm A$,
either directly or by translation into the indicated sets.

Take one endpoint per distinct value $a_e$ with $e,e-1\in J$,
now requiring **both** positions usable. The additional exclusions
cost only $O(X/(\ln X)^2)$ values. Denote the remaining values by
$P$, viewed as elements of $G$. They are in $[0,2X]$ as integers
and
$$
                   P\subseteq A-2\cdot A\subseteq A-A-A
$$
by the backward label recurrence. This proves (3). For (2) alone
it suffices that $|P|\gg X/\ln X$, which already follows using
prime endpoints $e$ and the same exclusions.

## 2. An upper bound for translates by $kT$

Put $R=M/|B|$. We show that for every positive integer $k$,
$$
                     |P+kT|\le R^{k+5}|B|.                \tag{6}
$$
For completeness, the two elementary sumset inequalities used
here are as follows.

* For finite sets with $V$ nonempty,
  $|U'-W||V|\le |U'-V|\,|V-W|$. Choose one expression $u-w$
  per difference and use the injective encoding $(u-v,v-w)$
  of the difference and $v$.
* If $|B+Z|\le R|B|$, choose a nonempty $E\subseteq B$ minimizing
  $\lambda=|E+Z|/|E|$. Then $|E+Z+C'|\le\lambda |E+C'|$ for
  every finite set $C'$. To see this, add the translates by
  elements $c$ of $C'$ successively. If $F\subseteq E$ is
  the set of elements whose translates by $c$ were already
  covered in $E+C'$, then $F+Z+c$ is already covered in
  $E+Z+C'$. At most $|E+Z|-|F+Z|\le\lambda(|E|-|F|)$ new
  elements occur there. Summing proves the inequality. In
  particular $|E+kZ|\le R^k|E|$.

Apply the second fact with $Z=A$ and the first bound of (5).
The first fact with $V=-E$ now gives
$|sA-tA|\le R^{s+t}|B|$ for nonnegative integers $s,t$
(with $0A=\{0\}$). Apply the second fact separately with $Z=T$
and write $E'$ for its minimizing subset. Since
$P\subseteq A-A-A$ and $E'\subseteq B$, the set $P-E'$
is contained in $sA-tA$ for some $s+t\le5$. Hence
$$
    |P+kT|\le \frac{|P-E'|\,|E'+kT|}{|E'|}
                        \le R^{k+5}|B|,
$$
as asserted.

## 3. Separation of the translates

Take $k=\lfloor L/1000\rfloor$. For $T=U$ use all sums of $k$
distinct positions of $I$. For $T=U_1+U_2$ use all sums having
$k$ positions in each half, with no repeats. Each such sum belongs
to $kT$. Any two distinct selected subsets have different sums of
the powers $2^{i-\min I}$, by uniqueness of binary expansion.
Their absolute difference $u$ lies in $[1,2^h)$. By the label
identity from the eight-column test,
$$
        A_i(D)\equiv
             2^D 2^{i-\min I} 2^{2X+2}S-s_i\pmod{2^D},
           \qquad 0<s_i\le(i+2)/2<2X .
$$
Thus by (1) the corresponding sums of labels have circular
distance at least $M/20-8kX>2X$, since $M\ge XL$.
Their translates of $P$ are disjoint.

Write $j=1$ for $T=U$ and $j=2$ for $T=U_1+U_2$. Counting the
chosen subsets with the elementary binomial lower bound gives
$$
              |P+kT|\ge |P|\left(\frac h{3k}\right)^{jk}.
$$
Combine with (6), using $|B|=M/R$, to get
$$
           \ln R\ge
   \frac{jk\ln(h/(3k))-\ln(M/|P|)}{k+4}.
$$
Both $\ln h$ and $\ln(M/|P|)$ are $O(L)$ and $k\asymp L$.
It follows that $R\gg(h/L)^j$, proving (2).

## 4. What carries over to triple sums

There is a related packing bound for a triple sumset
$$
                Z=\epsilon_1 A+\epsilon_2 A+\epsilon_3 A
$$
with fixed signs. Let $Q$ be any interval in $G$ of diameter at
most $2X$. For $z\in Z\cap Q$ let $S_j(z)$ be the set of
ordered $j$-tuples from $A$ that can start a representation
of $z$ with these signs, for $j=1,2$. Then
$$
             \sum_{z\in Z\cap Q}|S_j(z)|
                        \le \frac{M|A|^j}{\binom hj}.         \tag{7}
$$
Indeed for each $j$-subset $F$ of $I$ and each $s\in S_j(z)$,
record
$$
          \left(s,\ z+\sum_{i\in F} A_i(D)\bmod M\right).
$$
A collision cancels the common initial $j$ terms. The remaining
equality has three terms on either side after moving negative
terms, and distinct $I$ positions on each side. As in Section 1,
any repeated $J$ terms can be replaced at both precisions, so
this equality lifts. The separation argument of Section 3 for
$j$-subsets forces identical $F$, since the two values of $z$
are within $2X$. Therefore $z$ too must agree and the record is
injective. This proves (7). Permuting the signs and coordinates
gives the same bound for any specified one or two slots.

In particular, fix $0<\xi<C-\gamma$. Apart from $o(|P|)$
values $p\in P$, **each** of the three slots in the representation
$p=a-b-c$ on $A$ can use at most
$$
                    |A|\exp(-\xi(\ln L)^2)
$$
different labels, even counting every representation in $G$.
Indeed use $Q=[0,2X]$ and divide the first bound in (7) by
this threshold. The resulting count is $o(|P|)$ by (3) and
its proof for $P$.

A direct attempt to use (5) with $B=3A$ and $T=U$ would
compare four terms on either side. In (7) one or two common
terms lower this to three. Counting the support choices as
well is essential to this argument. For comparison, there is
no general inequality $|A-2\cdot A|\ll |A\pm A|$ even for
subsets of cyclic groups of two-power order. In
$\mathbb Z/4^d\mathbb Z$ take all numbers with $d$ base-four
digits chosen from $\{0,1\}$. Both pair sumsets have size $3^d$,
whereas $A-2\cdot A$ has size $4^d$ because the digit differences
run independently through $-2,-1,0,1$, a complete residue system
modulo four. This example concerns cardinalities alone.
