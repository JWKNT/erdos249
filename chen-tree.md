# Disjoint pairs at a common level

The [multiplicative construction for prescribed slopes](chen-slopes.md)
gives groups with a common weighted totient value internally.
Select **one pair per group** and synchronize the levels across
groups. The two-position pairs can all have odd pairing at once.
We can also combine them to prescribe consecutive entering levels.

Write $L=\ln X$, $B=\ln L$ and
$$
 \mathcal D=\frac{\pi^2}{3}\frac{B^2}{\ln B}
       +\xi\frac{B^2}{(\ln B)^{3/2}},\qquad
 \xi<4\pi^3/9,\qquad J=\lfloor B^{4/5}/8\rfloor,\qquad N=2^J.
$$
Use $a_i=\varphi(i)/2$, $P_2=0$, $P_i=2P_{i-1}+a_i$ for $i\ge3$,
$W_i=2a_i+a_{i+1}$ and $T_i=\sum_{j\ge0}2^{-j-1}a_{i+j}$.
On a signed row $y$ write $W,A,P,T$ for its sums of $W_i,a_i,P_{i-1},T_i$.
Then $W(y)=0$ gives the three prefixes and errors
$$
     P,\ 2P+A,\ 4P,\qquad T,\ 2T-A,\ 4T.
$$
If $d=1+v_2(P)>1+v_2(A)$ the levels drop strictly and recover
to $d+2$, with the same signed normalized error at both ends.

## 1. Result

At every sufficiently large scale $X$ we can find $N$ disjoint
two-position rows $u_i=[n_i]-[v_i]$ in $[2.4X,2.7X]$, each with
$W(u_i)=0$. For any fixed real slope $\theta$ and fixed $a>0$
we can have
$$
 \left|A(u_i)/(n_i-v_i)-\theta\right|\le L^{-a},
 \qquad 0<|n_i-v_i|\le X\exp(-cL/B)
$$
for a fixed $c>0$. The rows have the **same** three levels $m,r,m+2$
with $m\ge(2-o(1))B$ and $m-r\ge B^{9/10}$.

* For **every** two rows, both their sum and their difference
  are visible strict returns. Exactly one enters at $m+1$,
  the other enters higher.
* Put the rows in order as leaves of a complete binary tree.
  At each node add or subtract the right child from the left,
  choosing the sign to enter exactly one level above the children.
  Every node at height $j$ enters at $m+j$, uses $2^{j+1}$ unit
  signs, and gives a visible strict return.
* For every row above, writing $d$ for its entering level,
  $$
      1+v_2(A)\le d-B^{9/10},\qquad
      0< |T|/2^d\le X\exp(-\mathcal D).
  $$
* At $X^{1-o(1)}$ common depths $K\in[X,1.03X]$ **all leaves**
  have odd pairing. Separately, for any one of the $2N$ centers,
  there are $\gg X/L$ depths with just that center odd.
  Every row containing it is then odd, including an entire path
  from a two-position leaf to the root at one depth.

The current positions are $i-1-K$ for centers $i$. They stay
fixed at depths $K,K+1,K+2$. When both leaves have odd pairing,
their sum and difference necessarily have even pairing. This
explains the two choices of depth.

## 2. A common pair of levels

Use the [group extraction](chen-slopes.md#2-extracting-many-centers-at-once)
and its visibility deletion, with the given $\theta,a,\xi$. Write
$H=\lfloor\exp(B^{4/5})\rfloor$, $s=\lfloor 2B+2\pi B/\sqrt{\ln B}\rfloor$,
$R_0=s+\lceil3B^{9/10}\rceil$, $k=\lfloor R_0-s-B^{9/10}\rfloor$,
$F=2^{s-1+k}$, $R=X^{\epsilon_0/s}$ there. We recall the
quantitative features needed from that proof.

1. There are at least $X\exp(-O_a(B^2))$ disjoint groups of
   size $H$. Its multiplier mass is at least $\exp(-O_a(B^2))$,
   and the weight cap and group size cost a factor $\exp(O(B^2))$.
   The visibility deletion loses $O(R(1+\mathcal D))$ groups.
2. In a group all $W_i$ agree, $2^{R_0}\mid P_{i-1}$, and
   the $a_i$ are distinct modulo $F$. For distinct members $i,j$,
   $$
      X e^{-2\mathcal D}<4|T_i-T_j|\le Xe^{-\mathcal D}.
   $$
   This bound comes from the tail two steps later, using
   $W_i=W_j$. All pair entering levels are $O(X/R)$.
   The slope and gap bounds hold on every pair.

In each group split the prefixes at the first bit at which they
are not constant. Choose one anchor on the smaller side. The
other side gives at least $H/2$ possible partners with a common
entering level $m>R_0$. Retain a most frequent middle level $r$,
leaving at least $H/(2R_0)$ partners. In fact $r\le s-1+k$.
Keep the most frequent $(m,r)$ across groups. The number of
groups left is at least
$$
          \frac{R}{O(R_0)}\exp(-O_a(B^2))\gg NL^2 .
$$
This uses $\ln R\asymp L/B$. The short gap from multiplicativity
is important here. A bound of order $X$ on the entering level
would lose this count.

## 3. Removing invisible combinations in advance

Set $E=Xe^{-2\mathcal D}/4$, $b=\lceil2.4X\rceil$,
$D=\lfloor0.8X\rfloor$. Consider any nonempty row of at
most $2N$ distinct unit signs in the full interval with
$$
        E/3\le |T(y)|\le 4NX,\qquad 2^D\mid P(y).
$$
All such rows have their largest centers in one interval of
length $O(N+\mathcal D)$. Indeed for $S=\sum_{i\ge1}\varphi(i)/2^i$ put
$$
       q_y=\sum_i y_i2^{i-b},\qquad
       P(y)+T(y)=q_y 2^{b-2}(S-3/4).
$$
For largest center $l$ we have
$2^{l-b-2N}\le |q_y|\le 2^{l-b+1}$ by summing the largest
possible opposing powers of two. For two such rows $y,z$,
$$
         q_zT(y)-q_yT(z)=q_yP(z)-q_zP(y)\in 2^D\mathbb Z.
$$
Its absolute value is $O(NX2^{0.3X+1})<2^D$. Thus all
$|q_y|$ are proportional to $|T(y)|$, giving the claimed span.
Delete every group meeting this interval, or none if there are
no such rows. This costs $O(N+\mathcal D+1)$ groups by disjointness.
Now every combination on the remaining groups with the indicated
size and tail bounds has entering level at most $D$.

## 4. Choosing partners without cancellation

Take any ordered list of $N$ remaining groups, one per leaf.
Always give the anchor the positive sign. Pick the partners
from left to right. Require $A\ne0\bmod F$ and $|T|\ge E/3$
for both signs of every two-leaf comparison and every tree node.

When two children enter at $d$, divide their prefixes by
$2^{d-1}$. Both quotients are odd, so exactly one choice of
sign gives $2\bmod4$ and the other gives $0\bmod4$.
Use the first choice at a node. This determines all signs once
its leaves are chosen. All nonempty rows have nonzero prefix
since $P_{i-1}$ exceeds the sum of all earlier positive prefixes,
by the recurrence.

When choosing the next leaf, impose the requirements on all
comparisons and nodes that end there. For any fixed signs
the two quantities to check have the form
$$
                A_0\pm a_v,\qquad T_0\pm T_v
$$
with $v$ the new partner. At most one candidate fails each test,
by distinct residues and the separation $|T_v-T_{v'}|>E$.
In a node of height $j$ only the $j$ signs on the path from
the new leaf can still vary. Even testing all $2^j$ possibilities
costs at most $2\cdot2^j$ candidates. The total excluded at a
step is $O(N)$, less than half the choices.
Section 3 now gives visibility. The middle level is at most
$\log_2 F\le R_0-B^{9/10}$. The upper tail bound follows by
summing the leaf bounds. In a tree node the number of leaves
and the normalizing power of two both double at each step.
For the other two-leaf comparisons the normalizing power at
least doubles.

## 5. Common depths

At each group the anchor can be made the only odd site for
$\gg X/L$ depths, by the
[translated-prime argument](chen-slopes.md#4-visibility-and-simultaneous-odd-pairing).
If there are $G$ groups left, counting incidences gives
$\gg X/L$ depths at each of which at least $c_1G/L$ groups
are available, with $c_1>0$. Here $G/L\gg N$ with ratio tending
to infinity. Each such depth supports at least
$(c_1G/(2L))^N$ ordered lists of distinct groups. There are at
most $G^N$ lists, so one list works at
$$
             \gg (X/L)(c_1/(2L))^N=X^{1-o(1)}
$$
depths. Use this list in Section 4. All the retained partners in
a group work at its depths. For the separate single-odd claim,
apply the same sieve to the chosen $2N=L^{o(1)}$ centers.
Since $D+2<K$, all levels are visible in the truncated prefixes.

The normalized bound still grows. The consecutive levels do
not by themselves improve the error estimate, since the number
of signs doubles as the level rises by one.
