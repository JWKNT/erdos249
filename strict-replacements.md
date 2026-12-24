# Strict returns on at most eight signed positions

[Section 5](#5-ten-positions-with-vanishing-absolute-error) gives
a ten-position version in which the absolute error at both ends
tends to zero. For either result the missing step is showing that
the first nonzero bit of the entering sum occurs within the depth.

Use $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$,
$P_i=2P_{i-1}+a_i$, $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$ and
$S=\sum_{n\ge1}\varphi(n)2^{-n}$. Write $W_i=2a_i+a_{i+1}$.
For a vector $y$ supported on indices $i$ write
$$
 (P(y),T(y),A(y),W(y))=
 \sum_i y_i(P_{i-1},s_{i-1},a_i,W_i).
$$
The three successive labels and real errors, starting just before
these indices, are
$$
 \begin{array}{c|ccc}
   &0&1&2\\ \hline
   \text{label}&P(y)&2P(y)+A(y)&4P(y)+W(y)\\
   \text{error}&T(y)&2T(y)-A(y)&4T(y)-W(y).
 \end{array}                                                     \tag{1}
$$

## 1. Assertion and arithmetic input

Take fixed $\alpha,\beta>0$ with $\alpha+\beta<\lambda=1/64$ and put
$$
 h=\lceil(1+\alpha)\log_2 X\rceil,\qquad H=\lfloor .8X\rfloor .
$$
For every large integer $X$ there are $X^{1-o(1)}$ vectors with
pairwise disjoint supports in $[2.4X-1,2.7X]$ such that
$$
 \begin{gathered}
 y_i\in\{0,1,-1\},\qquad \sum_i y_i=0,\qquad
 2\le|\operatorname{supp}(y)|\le8,\\
 W(y)=0,\qquad 2^h\mid P(y),\qquad
 0<|A(y)|<2^h,\qquad |T(y)|\le X^{1-\beta}.                     \tag{2}
 \end{gathered}
$$
Thus the interior level $1+v_2(A(y))$ is $\le\log_2 X+O(1)$,
a drop of at least $\alpha\log_2 X-O(1)$ whenever the entering
level $m=1+v_2(P(y))$ is visible. The exit level is $m+2$
with exactly the same signed normalized error, at most
$X^{-(\alpha+\beta)}/2$ in magnitude. The strict loss of precision
at the middle and the integer cancellation $W(y)=0$ are unconditional.
Visibility $m\le H$ is a separate question.

Existence of even one vector satisfying (2) and $m\le H$ on
unbounded scales is equivalent to irrationality of $S$. Under
irrationality *all* the vectors work simultaneously on unbounded
scales. At each such scale there are $\gg X/\ln X$ choices of a
common depth $K\in[X,1.03X]$, each giving $X^{1-o(1)}$ disjoint
vectors with odd current pairing at the same positions throughout
the three depths.

The only input for (2) is a set of $X^{1-o(1)}$ centers
$n\in[2.4X,2.7X]$ with the $a_n$ all distinct and at most
$X^{1-\lambda+o(1)}$ different $(a_{n-1},a_{n+1})$. This is
[the partial smoothness count](partial-smooth.md). Using instead
[the stronger count](double-fiber-count.md) with its additional
unverified smooth shifted primes input gives $\lambda=5/8$.

## 2. Removing the repeated coefficients

Keep one parity of $n$, and let $I$ consist of the indices $i=n-1$
so obtained. The pairs $\{i,i+1\}$ for $i\in I$ are disjoint.
Set $G(i)=(a_i,a_{i+2})$ and denote a coordinate vector by $e_i$.
For $i\ne j$ in a common $G$ class, the vector
$$
 z=2(e_i-e_j)-(e_{i+1}-e_{j+1})
$$
has
$$
 P(z)=T(z)=W(z)=0,\qquad A(z)=a_{j+1}-a_{i+1}\ne0.            \tag{3}
$$
Indeed $2P_{i-1}-P_i=-a_i$, $2s_{i-1}-s_i=a_i$ and
$2W_i-W_{i+1}=4a_i-a_{i+2}$. The indices $i,j$ in (3)
have repeated coefficients. To remove them, put
$$
 r=X^{1-\beta}/4,\qquad
 x_i=\big(W_i,\ P_{i-1}\bmod2^h,\ \lfloor s_{i-1}/r\rfloor\big)
 \in\mathbb Z\times(\mathbb Z/2^h\mathbb Z)\times\mathbb Z .
$$
A sum of three $x_i$ has $O(X^{2+\alpha+\beta})$ possibilities.
Here $a_i,s_{i-1}\le2X$ on the indicated intervals.

We work in any subset $J\subseteq I$ of size $N\ge X^{1-\tau}$,
where $\tau>0$ is fixed and $3\tau+\alpha+\beta<\lambda$.
If $x_i=x_j$ for different indices of $J$, take $y=e_i-e_j$.
Indeed $a_i=a_j$ would imply $a_{i+1}=a_{j+1}$ by equality
of $W$, which is impossible. Henceforth suppose all the $x_i$
in $J$ are distinct.

We claim that some pair $i\ne j$ in $J$ with $G(i)=G(j)$ admits
a relation
$$
 x_i+x_u+x_v=x_j+x_{u'}+x_{v'}                                 \tag{4}
$$
where $u,v,u',v'$ belong to $J\setminus\{i,j\}$, $u\ne v$ and
$u'\ne v'$. To see this let $D$ be the number of distinct sums of
two different entries, counting unordered pairs.

* If $D<N^2/1000$, fewer than $10D$ unordered pairs have a sum
  with fewer than ten representations. Thus for more than half
  the indices $i$, at least $.9N$ partners $b\ne i$ give sums
  with at least ten representations. Two such indices $i,j$ have
  the same $G$ by the bound on its range. Choose a common $b$.
  Write $x_i+x_b=x_{u'}+x_{v'}$ and $x_j+x_b=x_u+x_v$ avoiding
  $i,j,b$ in the alternatives. This is possible since the
  representations of each sum are pairwise disjoint by distinctness
  of the $x_i$. Subtraction gives (4).

* Otherwise choose $C$ in one $G$ class of size at least
  $X^{\lambda-\tau-o(1)}$ with $|C|\le N/10000$. Such a choice
  follows by pigeonholing, truncating the class if needed.
  Deleting $C$ destroys at most $|C|N$ different sums.
  Take one representative of each remaining sum from
  $J\setminus C$. The number of choices of $i\in C$ and such a
  representative $\{u,v\}$ is at least
  $X^{2+\lambda-3\tau-o(1)}$, greater than the number of possible
  sums of three. A collision must have different $i,j$, proving (4).

Let $w=e_i+e_u+e_v-e_j-e_{u'}-e_{v'}$. It is balanced and ternary
after cancellation. By (4) we have $W(w)=0$, $2^h\mid P(w)$ and
$|T(w)|\le3r$ by subtracting the integer parts of the bins.
If $A(w)\ne0$, take $y=w$. Otherwise take $y=z-w$ with (3).
The latter has coefficients $1,-1$ at $i,j$, coefficients
$-1,1$ at $i+1,j+1$, and at most four further entries of magnitude
one. The parity restriction on $I$ prevents any overlap with
$i+1,j+1$. In both cases $A(y)\ne0$ and
$|A(y)|\le16X<2^h$ eventually. This proves (2).

Delete from $I$ all indices whose pair $\{i,i+1\}$ meets a support
just used. Each step costs at most eight indices. Continuing until
fewer than $X^{1-\tau}$ remain gives the claimed disjoint count.

## 3. Visibility and the rational obstruction

Set $E=\lfloor2.4X\rfloor-3$, $U=\lceil2^{.31X}\rceil$ and
$$
 j(y)=\sum_i y_i2^{i-2-E}.
$$
For any nonzero ternary vector in our interval, $0<|j(y)|<U$
by domination of the highest power over all lower ones. We have
$$
 P(y)+T(y)=2^E j(y)(S-3/4).                                    \tag{5}
$$
In particular $P(y)\ne0$ for large $X$, since $S>3/4$ and
the error is bounded by a power of $X$.

If $S$ is rational, write $S-3/4=2^d c/q$ with $d\in\mathbb Z$,
$c,q$ odd and $q>0$. For all large $X$, (5) shows that $qT(y)$
is a multiple of $2^h$ for every vector in (2). It has magnitude
less than $2^h$, so **$T(y)=0$ exactly** and
$$
 v_2(P(y))=\min\operatorname{supp}(y)-2+d.                     \tag{6}
$$
In particular there is no visible vector. The obstruction holds
even for a single fixed-scale vector once $X$ is large enough
in terms of the rational number.

If $S$ is irrational, on unbounded integer scales
$$
 \|u2^{E-H}(S-3/4)\|_{\mathbb R/\mathbb Z}\ge 1/(128U)
                 \qquad(1\le u<U).
$$
Indeed otherwise there is an approximation with smaller error at
each large scale. In passing to the next scale, $2^{E-H}$ grows
by a factor $c\in\{2,4,8\}$ and $U$ grows by at most two.
Writing the successive nearest integers as $b,b'$ and multipliers
as $u,u'$, one has $|cb u'-b'u|<(8\cdot2+1)/128<1$.
Thus $b/(u2^{E-H})$ is eventually constant and tends to $S-3/4$,
a contradiction. This is the
[successive-scale determinant argument](pair-split.md#3-simultaneous-separation-at-unbounded-scales).
On these scales $2^H\mid P(y)$ would contradict (5) since
$|T(y)|2^{-H}<1/(128U)$. Hence $m\le H$ for every vector in (2).

At any such scale the positions $i-1-K$ are legal at depths
$K,K+1,K+2$ for $K\in[X,1.03X]$, and the levels in (1) are below
$K$, so truncation does not change the residues. For each vector
choose one position to be a prime $3\bmod4$ and require the others
to have even half-totient. The
[translated-prime sieve](pair-split.md#4-obtaining-the-odd-pairing)
excludes $o(X/\ln X)$ of the $\gg X/\ln X$ choices per other
position, uniformly over nonzero shifts, and there are at most
seven such positions. Counting incidences gives the stated common
depths.

## 4. One-scale compatibility of all hidden returns

At a single scale take **all** vectors in (2) with $2^H\mid P(y)$.
For any two such vectors $y,v$ the integer
$$
 j(v)P(y)-j(y)P(v)=j(y)T(v)-j(v)T(y)
$$
is divisible by $2^H$ and has magnitude at most $2UX^{1-\beta}$.
Hence it vanishes. If the family is nonempty it has a common
rational $R=P(y)/j(y)$ with denominator dividing
$\gcd_y|j(y)|$ and
$$
 T(y)=j(y)\big(2^E(S-3/4)-R\big)
$$
throughout the family. Thus a single nonzero determinant certifies
visibility for one of its two returns. If $M$ is the largest
index used in the family, every member with last index $m'$
has $|T(y)|\le 2^{8+m'-M}X^{1-\beta}$, since at most seven
smaller powers can cancel the leading one. In a disjoint list all
but $O(\log X)$ then have error below any specified inverse power
of $X$.

The determinant condition alone permits the exact zero errors
in (6). The count does not exclude those equalities for the
actual totients, so this criterion leaves the irrationality
question open.

## 5. Ten positions with vanishing absolute error

The replacement argument extends to any fixed integer $k\ge3$.
In Sections 1 and 3 we may use at most $2k+2$ signs and
$$
              \alpha,\beta>0,\qquad
              \alpha+\beta<k-3+\lambda .                         \tag{7}
$$
For **ten** positions, given any $\alpha,\epsilon>0$ with
$\alpha+\epsilon<1/64$, take $k=4$, $\beta=1+\epsilon$.
The absolute endpoint errors are at most $X^{-\epsilon}$ and
$4X^{-\epsilon}$, and both normalized errors have magnitude
at most $X^{-1-\alpha-\epsilon}/2$. The interior drop still
exceeds $\alpha\log_2 X-O(1)$ bits. Visibility remains open.

Here is the general replacement proof. Choose $0<\tau<\lambda$
with $k\tau+\alpha+\beta<k-3+\lambda$. As in Section 2 work in
any $J\subseteq I$ of size $N\ge X^{1-\tau}$, now using bin width
$r=X^{1-\beta}/(k+1)$. A repeated key gives (2) directly.
Otherwise write $D_l$ for the number of distinct sums of $l$
keys at different indices of $J$, so $D_1=N$. We will find
$i\ne j$ with $G(i)=G(j)$ and
$$
           x_i+\sum_{u\in U}x_u=x_j+\sum_{u\in V}x_u,            \tag{8}
$$
for equal-size subsets $U,V$ of $J\setminus\{i,j\}$ of size at
most $k-1$. Let $c_1=1$ and $c_l=c_{l-1}/(10l)$.

First suppose $D_l<c_l N^l$ for some $l<k$, and take the first
such $l$. For each sum $a$ of $l-1$ different keys, choose one
representing subset $S_a$. Consider $(i,a)$ with $i\notin S_a$.
Call the pair usable if some $l$-element subset avoiding $i$
represents $x_i+a$. There are at most $lD_l$ unusable pairs.
Indeed for each total, an unusable $i$ lies in the intersection
of all its representing subsets and there are at most $l$ such
indices. Once the total and $i$ are fixed, $a$ is determined.

Since $lD_l<ND_{l-1}/10$, for some $a$ at least $N/2$ indices
are usable. Choose an alternative $B_i$ avoiding $i$ for each.
The number of classes $G$ is $\le X^{1-\lambda+o(1)}=o(N)$.
So some class contains more than $2l+1$ usable indices.
Within it choose distinct $i,j$ with $j\notin B_i$ and
$i\notin B_j$, possible since each index forbids at most $l$
others. Subtracting the two representations with the same $a$
gives (8) with $U=B_j$, $V=B_i$.

Otherwise $D_{k-1}\ge c_{k-1}N^{k-1}$. Take a single $G$ class
and within it a set $C$ of size $\ge X^{\lambda-\tau-o(1)}$
and $\le c_{k-1}N/2$, possible by averaging and truncating.
Removing it destroys at most $|C|N^{k-2}$ distinct sums.
Thus the number of choices of an $i\in C$ and a remaining
$(k-1)$-sum is
$$
       \gg |C| N^{k-1}\ge X^{k-1+\lambda-k\tau-o(1)} .
$$
There are only $O_k(X^{2+\alpha+\beta})$ different combined
key sums, so by (7) and our choice of $\tau$ two choices agree.
They have different first indices and give (8).

The difference $w$ of the two sides in (8), as a vector of
coefficients, has $|T(w)|\le kr$. Take $y=w$ or $z-w$ exactly as
before. This gives balanced unit signs, nonzero $A(y)$, and at
most $2k+2$ positions. The disjoint selection and the visibility
argument of Section 3 apply with these fixed constants.

For a consequence concerning simultaneous congruences see
[the lifting argument](replacement-lifts.md).
