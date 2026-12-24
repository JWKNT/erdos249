# Comparing two exact returns with four unit coefficients

Use $a_i=\varphi(i)/2$, $P_2=0$, $P_i=2P_{i-1}+a_i$ for $i\ge3$,
$s_i=\sum_{j\ge1}2^{-j}a_{i+j}$ and $S=\sum_{i\ge1}2^{-i}\varphi(i)$.
A returning edge $(n,v)$ has
$$
 W(n)=W(v),\qquad W(n)=2a_n+a_{n+1},\qquad a_n\ne a_v .
$$
Using **two** such edges lets us keep four unit coefficients
at all three depths. Each edge has two nonzero increments.
The differences of the increments across the edges may vanish.

## 1. The test

For integer $X$ put $B=\ln\ln X$ and take $M,k=v_2(M)$
from [the common divisor estimate](prime-collisions.md#1-a-common-divisor-on-a-short-block)
at scale $2X$. Thus
$$
   \ln M=B(\ln B-\ln\ln B+O(1)),\qquad k=(2-o(1))B .
$$
Set
$$
        r=\lfloor\log_2(XM/B)\rfloor+k,\qquad
        D=\lfloor .9X\rfloor .
$$
Use four distinct centers $n,v,n',v'$ in $[2.4X,2.7X]$ of
one parity, giving two returning edges $(n,v)$ and $(n',v')$.
For any sequence $f$ put
$$
        \Delta f_j=f_{n+j}-f_{v+j}-f_{n'+j}+f_{v'+j},\qquad
        Z=\Delta P_{-1},\quad E=\Delta s_{-1},\quad d=\Delta a_0 .
$$
The finite test at $X$ asks for
$$
                    2^r\mid Z,\qquad 2^D\nmid Z.               \tag{1}
$$
It succeeds at unbounded scales **if and only if $S$ is irrational**.
The first condition alone holds at all sufficiently large scales
on $\gg X$ disjoint quadruples with $M\mid 2a_i$ throughout
their two-step blocks. If $S$ is irrational, on unbounded scales
all these quadruples pass both conditions, however they were
selected.

For each success let $m=1+v_2(Z)$. At the starting and ending
slots the levels are $m,m+2$ and the normalized errors coincide,
with
$$
         \frac{|E|}{2^m}=\frac{|\Delta s_1|}{2^{m+2}}
                      \ll \frac B{M2^k}.
$$
The positions $n-1-K,v-1-K,n'-1-K,v'-1-K$ with signs
$+1,-1,-1,+1$ stay fixed at depths $K,K+1,K+2$.
Since $m\le D$, the finite weighted columns at $K,K+2$
give the exact midpoints. For each quadruple the
[translated-prime sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/\ln X$ choices $K\in[X,1.03X]$ with the first
current position prime $3\bmod4$ and the other three current
entries even. The three excluded shifts are nonzero, and
all positions are legal throughout. Counting incidences from
$\gg X$ quadruples gives $\gg X/\ln X$ common depths with
$\gg X/\ln X$ disjoint successes per depth on the indicated
scales in the irrational case.

## 2. Finding disjoint edges

From [exact returns, Sections 1–4](exact-returns.md)
we have $\gg X$ centers with distinct ordered pairs
$(a_n,a_{n+1})$. Keep one parity. Remove $o(X)$ exceptions
using the common divisor estimate at center $n+2$, so that
$M\mid 2a_i$ from $i=n-k$ through $n+1$. Consequently
$2^{k-1}\mid P_{n-1}$ and the values $W(n)$ occupy $O(X/M)$
classes. Every pair of different centers within a class
is a returning edge by injectivity.

In any subset of at least half this sample write
$L_n=P_{n-1}\bmod 2^r$. If two disjoint within-class edges
have zero label difference we are done. Otherwise delete the
endpoints of one such edge if present. Now the labels in
each class are distinct.

Split each remaining class as evenly as possible into left
and right vertices and take all directed edges from left
to right within it. By Cauchy–Schwarz there are $\gg XM$
edges, since a class of size $s$ supplies $\lfloor s^2/4\rfloor$.
The differences $L_n-L_v$ have at most
$2^{r-k+1}\le 2XM/B$ possible values. Two edges therefore
have the same difference. They are disjoint since an endpoint
can only be used on its assigned side and labels are injective
within each class. This proves the first condition of (1).
Only the four chosen vertices need be removed at each iteration.
Continuing until fewer than half remain proves the matching claim.

## 3. Visibility and the interior dichotomy

The exact identities are
$$
    (\Delta P_{-1},\Delta P_0,\Delta P_1)=(Z,2Z+d,4Z),\qquad
    (\Delta s_{-1},\Delta s_0,\Delta s_1)=(E,2E-d,4E).
$$
If $S$ is rational with odd denominator part $q$, then
$q(E+Z)\in2^D\mathbb Z$ eventually, by
$P_i+s_i=2^{i-1}(S-3/4)$. Since $|qE|\ll_q X=o(2^r)$,
the first condition of (1) gives $E=0$ and $2^D\mid Z$.
In particular rationality forces **exact equality of the two
signed real differences** on every selected collision.

If $S$ is irrational take $N=\lfloor2.4X\rfloor-1$ and
$J=\lceil .4X\rceil$. At unbounded integer scales
$$
       \|j2^{N-1-D}S\|\ge 2^{-J}/100
                    \qquad (1\le j\le 2^J).
$$
Otherwise at every large scale a rational approximant
$p/(j2^{N-1-D})$ has error below
$2^{-J}/(100j2^{N-1-D})$. The exponent $N-1-D$ changes
by at most three and $J$ by at most one at a step. Distinct
approximants at successive scales have distance at least
$1/(jj'2^{\max(N-1-D,N'-1-D')})$, exceeding the sum of
the two errors. Thus the approximants would eventually
coincide and $S$ would be rational.

Apply this to
$$
       j=|2^{n-1-N}-2^{v-1-N}-2^{n'-1-N}+2^{v'-1-N}|.
$$
The least power present makes $j$ nonzero and $j\le2^J$
for large $X$. If $2^D\mid Z$ the identity for $P_i+s_i$
would bound the norm by $O(X2^{-D})$, impossible.

Finally for any selected quadruple with $d\ne0$ we have
$$
        1+v_2(2Z+d)=1+v_2(d)
                      \le 1+\log_2(6X\,2^k/M).
$$
Indeed $M/2^k$ divides $d$ and $|d|\le6X$. Hence this is
a visible strict drop even before proving the second condition
of (1), of size at least $2\log_2 M-\log_2 B-O(1)$ from
the starting level. For $d=0$ there is exact doubling at
both steps, so every success of that type has midpoints
at $m,m+1,m+2$ with the same normalized error throughout.
The count does not force which case occurs.

## 4. Larger lists with one common label difference

For any integer $2\le R\le M$ replace $r$ by
$r_R=\lfloor\log_2(XM/(BR))\rfloor+k$. Even at $R=M$ we
have $2^{r_R}/X\to\infty$. At each large scale one can
partition a positive proportion of the sample into lists of
$R$ disjoint returning edges with a common label difference
modulo $2^{r_R}$ within each list.

Indeed, if a matching of $R$ zero-difference edges does not
exist, temporarily delete the fewer than $2R=o(X)$ vertices
of a maximal such matching. Use the bipartite construction
of Section 2. There are still $\gg XM$ edges and at most
$2XM/(BR)$ differences. An entire class of one difference
is a matching, so it supplies a list of size $R$. Only the
chosen list is permanently deleted at each step.

Under rationality all signed real differences on each list
are eventually identical, even at $R=M$. Under irrationality
on unbounded scales any two edges of a list give (1) with
$r_R$ in place of $r$, with normalized error
$O(BR/(M2^k))$. No assertion about a common depth for all
comparisons in a growing list is needed.

## 5. Trading precision for vanishing absolute error

Take the same $R$ as in Section 4, and choose any integer
$k\le l\le r_R$. Put
$$
      h=2^{l-k}BR/M,\qquad
      V_n=\sum_{i=1}^{\lceil3\log_2 X\rceil}2^{-i}a_{n-1+i}.
$$
We obtain the same lists of $R$ disjoint returning edges,
now with identical differences of the two-component labels
$$
           (P_{n-1}\bmod 2^l,\ \lfloor V_n/h\rfloor)
                 \in(\mathbb Z/2^l\mathbb Z)\times\mathbb Z .
$$
Indeed the number of differences is at most
$$
     O\left(2^{l-k}\left(1+\frac Xh\right)\right)
                     =O\left(\frac{XM}{BR}\right).
$$
Use exactly the matching argument of Section 4 in this
product group. On comparing any two edges,
$$
                  2^l\mid Z,\qquad |E|\le 2h+O(X^{-2})<3h ,
$$
since $s_{n-1}-V_n=O(X^{-2})$ and $h\ge X^{-o(1)}$.

The test is now whether $2^D\nmid Z$ for one such comparison.
Again this holds at unbounded scales if and only if $S$ is
irrational. The irrational direction is unchanged. Under
rationality $qE$ is a multiple of $2^l$ and $|qE|/2^l\ll_q
BR/(M2^k)=o(1)$, so $E=0$ and $2^D\mid Z$. In particular,
the low labels, the real truncations and the common weighted
sums suffice to select a list before testing further prefix
bits. At unbounded scales under irrationality **every**
comparison passes, simultaneously for every allowed $R,l$.

At $R=2$, $l=k$ both endpoint errors are $O(B/M)$ in
absolute value and $O(B/(M2^k))$ after normalization.
The four positions and their signs are unchanged. The
large strict-drop bound in Section 3 used the higher starting
precision and is not claimed for this low-precision choice.

## 6. Many comparisons at one depth with one fixed edge

Fix any edge in one of the lists. At $\gg X/\ln X$ common
depths we can compare that edge with $(1-o(1))(R-1)$ other
edges and have odd pairing throughout. In fact choose the
first current position of the fixed edge prime $3\bmod4$.
There are $\gg X/\ln X$ such depths, and the proportion at
which any **given** other position is odd is
$O(B^2/\ln X)$ by the
[uniform translated-prime sieve](halfway.md#2-two-positions-within-42k-of-the-target).
Exclude depths where the fixed edge's second entry is odd.
Over the remaining depths the expected fraction of other
edges having either entry odd is $O(B^2/\ln X)$. Markov's
inequality proves the claim. There is no union bound in $R$.

In particular take $R=\lfloor M^{1/2}\rfloor$ and $l=k$
in Section 5. At the separated scales under irrationality,
one fixed returning edge has $M^{1/2+o(1)}$ partners at a
common depth, with all endpoint absolute errors
$O(B/\sqrt M)$ and odd pairing. Under rationality every
partner must instead give the identical signed real difference
on its edge, at both endpoints.
