# The rank of short prefix relations

Put $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$, $P_i=2P_{i-1}+a_i$ and
$$
 T_i=\sum_{j\ge0}2^{-1-j}a_{i+j},\qquad W_i=2a_i+a_{i+1}.
$$
For $S=\sum_{n\ge1}2^{-n}\varphi(n)$ we have
$$
 2T_i-T_{i+1}=a_i,\qquad P_{i-1}+T_i=2^{i-2}(S-3/4).              \tag{1}
$$
Write $I=[2.4X,2.7X]\cap\mathbb Z$ at integer scales $X\to\infty$,
and take any powers of two $M=M(X)$ with $M/X\to\infty$, $M\le X^2$.
The only measured labels are
$$
                      x_i=(W_i,P_{i-1}\bmod M).
$$
These require $\log_2 M$ preceding half-totients and two current ones. In Section 5 we also restrict the rows to have first increment exactly one.

For $E\subset I$ let $R_c(E)$ be the matrix with columns $I\setminus E$
and rows all balanced ternary vectors $y$ of support at most $c$ there
with $\sum y_i x_i=0$. Balance means $\sum y_i=0$. Use
$$
 G_c(E)=\mathbb Z^{I\setminus E}/\langle \text{rows of }R_c(E)\rangle,
 \qquad \nu_c(E)=\dim_{\mathbb Q}\ker R_c(E).
$$
In particular $\nu_c(E)$ is the free rank of $G_c(E)$.

## 1. Result

There are absolute integers $C_0,C_1$ such that for every fixed $C\ge C_0$
we have the following equivalence. The series is rational if and only if
at every sufficiently large $X$ both tests hold.

* $\nu_{C+C_1}(\varnothing)\ge3$.
* $\nu_C(\{i+1\})\le\nu_C(\{i,i+1\})$ for all $i,i+1\in I$.

In the rational case all these nullities equal three. More precisely,
if the odd denominator part of $S$ is $q$, put $d=\operatorname{ord}_q2$
with $d=1$ for $q=1$. For every fixed $c\ge C_0$, eventually at every
$X$ and simultaneously for all $|E|\le2$,
$$
       G_c(E)\simeq \mathbb Z^3\oplus\mathbb Z/g\mathbb Z,
       \qquad g\mid (2^d-1)/q.                                   \tag{2}
$$
The free coordinates can be taken as mass, $W$ and $qT$.
In particular the binary nullity is exactly three too.
The cyclic part disappears for $c\ge C_0+C_1\operatorname{popcount}(q)$,
where popcount counts ones in binary.

The test avoids measuring any higher bits of the prefix, or any real
tails. Its converse uses the *same* rational slope for all short
relations at a scale. We do not show that the rank conditions fail
on unbounded scales.

## 2. Short corrections inside the quotient

Write $[i]$ for the standard basis vector and its image in a quotient.
The formal vector $f_i=2[i]-[i+1]$ has
$$
  (\text{mass},W,P,T)(f_i)=(1,b_i,-a_i,a_i),\quad
      b_i=4a_i-a_{i+2},\quad P([i])=P_{i-1}.
$$
Fix $|E|\le2$. We work with all sufficiently large $X$, uniformly in
$E$. The following facts are about actual integer relations, so they
also apply with torsion.

There is an absolute $U\ge1$ with this property. For any integer
$(m,w,t)$ with
$$
                |m|\le 20,\quad |w|,|t|\le 20X                  \tag{3}
$$
one can form an integer combination of $f_i$ with coefficient norm
$\sum|u_i|\le U$ and mass, $W,T$ equal to $m,w,t$ respectively.
We can exclude any $o(X/\ln X)$ sites from the support. Indeed first
supply the mass with one pulse repeated with the appropriate sign.
For the remaining targets $w',t'=O(X)$ use the
[balanced interpolation lemma](strict-midpoint.md#4-balanced-interpolation-at-the-two-sets-of-shifts)
with $d=2$, $D=0$, $\rho=1/2$ and any one of its allowed depths.
Request $\sum u_i a_i=t'$, $\sum u_i a_{i+2}=4t'-w'$ and zero on the
other shifts, excluding the forbidden sites and their predecessors
as starting points. This latter combination has mass zero.

Call an index good if $x_i$ admits a fresh replacement by at most
seven distinct signed labels, of coefficient sum one, avoiding itself
and any prescribed block of at most $\lceil\ln X\rceil$ other sites.
The [replacement lemma](strict-midpoint.md#3-one-sided-replacements)
applies with subset size four and all real values zero. The number
of four-label sums is $O(XM)=O(X^3)$, so only
$O(X^{3/4}\ln X)=o(X/\ln X)$ sites fail. All replacements are taken
in $I\setminus E$. Each replacement of a good site is an equality in
$G_c(E)$ for $c\ge8$, by subtracting the site and using one row.

In (3) insist that all pulse endpoints are good. Any signed combination
of at most $3U+1$ such pulses, with multiplicity, having mass zero
and zero measured key vanishes in $G_c(E)$ for $c\ge 21(3U+1)+8$.
Indeed replace each of the at most $3(3U+1)$ copies of sites by
fresh signs avoiding all original sites and previous replacements.
The total block size is bounded independently of $X$. The resulting
ternary relation has at most $21(3U+1)$ terms.

Consequently all good representations in (3) with norm at most $U$
give the same class, and the classes add whenever both arguments
and their sum are in (3). Adding coordinate units within the box gives
$$
                  m e_0+w e_W+t e_T                                \tag{4}
$$
for fixed elements of the quotient. Each class has a ternary
representative on at most $21U$ fresh sites, avoiding any fixed number
of additional sites. The representative has the stated mass and $W$,
and $P\equiv-t\pmod M$. It need not have exact $T=t$ without further
hypotheses.

Here is a way to apply (4) even to sites that are not good. Suppose
$i,i+1\in I\setminus E$ and there is a row of length at most $c'$ using
$i$ but avoiding $i+1$. If $c\ge c'+1+21U$ and the earlier threshold
holds, then in $G_c(E)$
$$
                  2[i]-[i+1]=e_0+b_i e_W+a_i e_T.                 \tag{5}
$$
Orient the row with coefficient one at $i$ and subtract it from
$f_i$. This leaves a ternary vector of length at most $c'+1$.
Subtract a fresh representative of (4) with the desired triple
$(1,b_i,a_i)$, which lies in (3). The result is a row of $R_c(E)$
or zero. This proves (5).

For example we can take $C_0=100(U+1)$ and $C_1=21U+2$ below.

## 3. Rational series

Suppose $S$ is rational. For $i\in I$ and large $X$, (1) shows
$qT_i\in\mathbb Z$ and $M\mid q(P_{i-1}+T_i)$.
For fixed $c$ every row of $R_c(E)$ thus has $T(y)=0$, since
$|qT(y)|\le2qcX<M$ eventually. The homomorphism
$$
        G_c(E)\longrightarrow\mathbb Z^2\oplus q^{-1}\mathbb Z,
                   \qquad [i]\longmapsto(1,W_i,T_i)               \tag{6}
$$
sends $e_0,e_W,e_T$ to the three standard coordinate units by their
original formal pulse representations.

If $i,j\in I\setminus E$ are distinct and $i\equiv j\pmod d$, then
$T_i-T_j$ is an integer by (1). The congruence
$P_{i-1}-P_{j-1}\equiv -(T_i-T_j)\pmod M$ follows since $q$ is odd.
Thus
$$
          [i]-[j]=(W_i-W_j)e_W+(T_i-T_j)e_T                       \tag{7}
$$
by subtracting a fresh ternary representative of (4). This gives a
row on at most $2+21U$ sites including $i$. It can avoid $i+1$ by
choosing $j$ and the corrections accordingly. Hence (5) holds wherever
both sites remain.

Take an undeleted interval $b,\ldots,b+d$ inside $I$. Write
$\theta=\{T_b\}=a/q$ with $\gcd(a,q)=1$, using $a=0$ if $q=1$.
This denominator follows from (1) since $S-3/4$ still has odd
denominator part $q$. Put
$$
                 u=[b]-e_0-W_b e_W-\lfloor T_b\rfloor e_T.
$$
Iterating (5) and (1) gives
$$
  [b+j]=e_0+W_{b+j}e_W+2^j u+(T_{b+j}-2^j\theta)e_T
                       \qquad(0\le j\le d).
$$
The displayed coefficient of $e_T$ is integral. By (7) the formula
extends to $[i]$ with $i\equiv b+j\pmod d$, replacing $W_{b+j},T_{b+j}$
by $W_i,T_i$. Comparing $j=0,d$ gives
$$
                 \frac{2^d-1}{q}(qu-ae_T)=0.
$$
Thus the four elements $e_0,e_W,e_T,u$ generate the quotient.
By (6) they map onto $\mathbb Z^2\oplus q^{-1}\mathbb Z$, and the
kernel is generated by $qu-ae_T$. This proves (2), including the
claim over the binary field.

For the support refinement write $q=\sum_{j\in J}2^j$ in binary, with
$J\subset\{0,\ldots,d-1\}$. The sum $\sum_{j\in J}T_{b+j}$ is integral.
Choose integers $t_j$ rounding each $T_{b+j}$ up or down while
preserving this sum. Subtract from $\sum_{j\in J}[b+j]$ one fresh
representative of $(1,W_{b+j},t_j)$ per summand, all disjoint and
avoiding the original sites. This is a single zero-key balanced
ternary relation of length at most $(1+21U)|J|$. Its class by the
last display for $[b+j]$ is $qu-ae_T$, proving the refinement.

## 4. Recovering one slope from rank

Now assume the two rank conditions at some sufficiently large $X$,
without any assumption on $S$. For each adjacent pair $i,i+1$
there must be a row of $R_C(\{i+1\})$ containing $i$. Otherwise
deleting the zero column would decrease the nullity by one.
Conversely a row containing $i$ increases the rank by at least one
over the rows omitting $i$, so the inequality is equivalent to this
row-existence test.
Applying (5) in $G_{C+C_1}(\varnothing)$ therefore works at **all**
adjacent pairs. Let $b=\min I$. Iteration now gives
$$
          [i]=e_0+W_i e_W-P_{i-1}e_T+2^{i-b}v,\qquad
          v=[b]-e_0-W_b e_W+P_{b-1}e_T.
$$
Every nonzero row $y$ of $R_{C+C_1}(\varnothing)$ gives
$$
   J(y)v=P(y)e_T,\qquad J(y)=\sum_i y_i2^{i-b}\ne0,              \tag{8}
$$
since the highest power exceeds the sum of all lower ones.

There are such rows supported entirely in each of $[2.4X,2.41X]$
and $[2.69X,2.7X]$. In each interval four-element subset sums have
$O(X^3)$ possible measured keys and $\gg X^4$ choices. Subtract two
distinct colliding subsets and cancel common sites.
In the rational vector space of the quotient, (8) now rules out
$e_T=0$, since otherwise $v=0$ as well and only two generators
remain. Thus $P(y)/J(y)$ is a single rational number $\lambda_X$
for **all** nonzero rows.

Set $R_X=3/4+2^{2-b}\lambda_X$. From the early row the denominator
of $R_X$ divides $2^{b-2}m_X$ with $m_X\le 2^{.01X+2}$. From the
late row (1) and (8) give
$$
 |S-R_X|=2^{2-b}|T(y)/J(y)|\ll X2^{-2.69X}
$$
because $J(y)$ is a nonzero multiple of
$2^{\lceil2.69X\rceil-b}$. If the rank conditions hold eventually,
$R_X$ and $R_{X+1}$ have common denominator at most
$2^{2.42X+O(1)}$, so they agree exactly for all large $X$.
Their common value is $S$.

## 5. Restriction to exact unit drops

The same type of criterion holds even if we retain only rows with
$$
                     A(y)=\sum_i y_i a_i=1.                     \tag{9}
$$
Write $R^*_c(E)$, $G^*_c(E)$, $\nu^*_c(E)$ for this restriction.
In particular, on every retained row $\sum_i y_i a_{i+1}=-2$ and the
three prefix labels are $P(y),2P(y)+1,4P(y)$. The middle level is
exactly one. At any visible entering level the endpoint errors
normalized by their respective powers of two are equal and
$O_c(X/M)=o(1)$. The
[translated-prime argument](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg_c X/\ln X$ legal depths $K\in[X,1.03X]$ with an odd
current pairing on the positions $i-1-K$. The rank test itself
uses no assumption of visibility.

For each fixed positive integer $h$ there is an absolute
$D_h\ll h+1$ such that, eventually and uniformly in $|E|\le2$,
$$
 \langle R_h(E)\rangle\ \subseteq \langle R^*_{D_h}(E)\rangle\ \subseteq \langle R_{D_h}(E)\rangle.                                     \tag{10}
$$
To see this, construct balanced ternary corrections $z(t)$ with
zero measured key and $A=t$ for all integers $|t|\le 2X+2$.
They have length at most an absolute $V$ and can avoid any bounded
number of prescribed sites. In fact in balanced interpolation require
the three sums of $a_i,a_{i+1},a_{i+2}$ to be $0,-t,0$. Applying the
formal pulses gives the desired data since $A(f_i)=2a_i-a_{i+1}$.
To unweight, include $a_i$ as an additional replacement label in
Section 2, using subset size five. There are $O(X^4)$ sums and
$O(X^{4/5}\ln X)$ bad sites. Exclude them from pulse endpoints in
advance. Fresh replacements preserve all the required data.

For $|t|\le 2hX+1$ split the target into at most $h+1$ such pieces
and use disjoint supports, obtaining length at most $N=(h+1)V$.
Increase $V$ if needed so $N\ge h$. Within $G^*_{4N}(E)$ all
zero-key balanced ternary vectors of length at most $3N$ with
$A=t$, $|t|\le 2hX$, have the same class $u(t)$. Indeed append
to each of any two vectors the **same** correction of value $1-t$
avoiding them both. Each resulting vector is a row satisfying (9).
Using disjoint representatives of length at most $N$ shows that
$u(t)+u(t')=u(t+t')$ whenever all three arguments lie in this
interval. As $u(1)=0$, every such class vanishes. All original rows
of length at most $h$ are included since $a_i\le2X$. This proves
(10) with $D_h=4(h+1)V$.

One explicit choice of thresholds for the strict criterion is
$c=D_{C_0}$ and $c'=D_{c+C_1}$, in the notation of Sections 1–2.
Then $S$ is rational if and only if eventually at every scale
$$
 \nu^*_{c'}(\varnothing)\ge3,\qquad
 \nu^*_c(\{i+1\})\le\nu^*_c(\{i,i+1\})\qquad(i,i+1\in I).
$$
Necessity follows by (10) and Section 3. For sufficiency the inequality
again supplies a row involving $i$ and avoiding $i+1$. This is an
ordinary row of length at most $c$. Also by (10),
$\nu_{c+C_1}(\varnothing)\ge\nu^*_{c'}(\varnothing)\ge3$.
These are precisely the inputs of the proof in Section 4.

In the rational case the integral assertion (2) also holds for
$G^*_c(E)$ at each fixed $c\ge D_{C_0}$. Indeed it is a quotient of
$G_{C_0}(E)$ by (10) and still maps onto (6), so only part of the
cyclic kernel can be lost. For $c\ge D_{C_0+C_1\operatorname{popcount}(q)}$
the kernel vanishes.

## 6. Visibility forced at the same scale

If either test in Section 1 or its strict version in Section 5 fails
at any sufficiently large scale, then a balanced ternary vector
of bounded support has
$$
  W(y)=0,\qquad A(y)=1,\qquad
  M\mid P(y),\qquad 2^{\lfloor .8X\rfloor}\nmid P(y).
$$
For a failed full-interval nullity bound we can use $I$ itself.
For a failed punctured comparison allow the enlarged interval
$I^+=[2.30X,2.75X]\cap\mathbb Z$. Both intervals give the same
legal-depth conclusion as Section 5, now with all three levels
visible. The support bound may depend on the fixed cutoffs.

To prove this, write $I'$ for the chosen interval, $b=\min I'$,
and take an integer $h$ at least all thresholds used in the tests
and at least $C_0$. Equation (10) holds on $I'$ with the same
constants, increasing them from the outset if necessary. Indeed
the interpolation sites remain in $I$ and all the size estimates
in the proof hold unchanged. If no such strict vector exists on
$I'$ with at most $D_h$ signs, every ordinary row of length at
most $h$ on $I'$ has $2^{\lfloor .8X\rfloor}\mid P(y)$.

For any two such rows the integer
$$
 J(z)P(y)-J(y)P(z)=J(y)T(z)-J(z)T(y),\qquad
                       J(y)=\sum y_i2^{i-b},
$$
is divisible by that power of two and has magnitude
$O_h(X2^{.45X})$. It is zero. There are nonzero rows by the
four-subset argument of Section 4. Hence there is one rational
$\lambda=P(y)/J(y)$, and every such row annihilates
$$
                      U_i=\lambda2^{i-b}-P_{i-1}.
$$
This vector satisfies $2U_i-U_{i+1}=a_i$. On $I$ it is linearly
independent of the mass and $W$ vectors, and all three are
independent. Indeed testing on the three formal pulse combinations
for the coordinate units in Section 2 gives the identity matrix.
This proves the claim for a failed full-interval nullity bound.

For a punctured comparison use $I^+$. By a row supported on
$[2.73X,2.75X]$ and the same estimate as in Section 4,
$$
              |U_i-T_i|\ll_h X2^{-.03X}\qquad(i\in I).
$$
Among the sites in $[2.30X,2.38X]$, some two $k<l$ have prefix
residues at circular distance at most $14X$ modulo $M$, since
$M\le X^2$. Correct $[k]-[l]$ to an ordinary row by subtracting
a fresh representative from (4) with mass zero, $W=W_k-W_l$,
and $t\equiv P_{l-1}-P_{k-1}\pmod M$, $|t|\le14X$.
This row has length at most $2+21U$.

Here the representative is a combination of **formal pulses**
followed by fresh replacements. Its $U_i$-sum equals $t$ exactly.
Indeed the pulses give $t$ by the recurrence, and each replacement
is a row of length at most eight and thus annihilates the vector
$U_i$. Consequently $U_k-U_l=t$, and
$$
                    \lambda(2^{l-b}-2^{k-b})\in M\mathbb Z.
$$
The same divisibility holds for any two exponents from indices
at least $k$ differing by a multiple of $l-k$, by the geometric
sum formula.

For each $i,i+1\in I$ choose $j\in I\setminus\{i,i+1\}$ congruent
to $i\pmod{l-k}$. This is possible since $l-k\le .08X$.
Then $U_i-U_j$ is an integer of magnitude at most $5X$ with
$U_i-U_j\equiv P_{j-1}-P_{i-1}\pmod M$. Correct $[i]-[j]$
inside $I$ as above, avoiding $i+1$, to get a row of length at
most $C_0$ containing $i$ and avoiding $i+1$. For the strict test
append a correction of $A$ as in Section 5, again avoiding $i+1$
and all occupied sites. Its length after appending is at most
$D_{C_0}$. This proves both required punctured comparisons, a
contradiction.
