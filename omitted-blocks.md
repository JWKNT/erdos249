# Prime repetitions force identities on omitted blocks

Use
$$
 S=\sum_{n\ge1}2^{-n}\varphi(n),\qquad
 T_v=\sum_{j\ge1}2^{-j}\varphi(v+j).
$$
We select disjoint oriented quadruples of primes $(p,q,u,v)$ using
the prime list and two finite sums per prime. Neither sum at $p$
uses the block $p,\ldots,p+h$. Under rationality, almost every
selected quadruple must satisfy the **integer equality**
$$
 \begin{split}
 C_h(p)-C_h(q)&=C_h(u)-C_h(v),\\
 C_h(p)&=2^h(p-1)+\sum_{i=1}^h 2^{h-i}\varphi(p+i).
 \end{split}                                                   \tag{1}
$$
For short blocks this would in particular predict a congruence
on the primes alone,
$$
                    p-q\equiv u-v\pmod{M},                     \tag{2}
$$
where $M$ grows faster than every fixed power of $\ln X$. At
longer blocks failure of (1) at unbounded scales gives a test
equivalent to irrationality. The two conclusions have different
ranges. We have no proof of failure of either prediction at
unbounded scales for the actual totients.

The [repeated-gap test](rectangles.md) uses a parallelogram of prime
centers. Here the length
$h$ is prescribed before making any matches. The two prime gaps
in (2) can be different.

## 1. Selection without the middle block

Take integer $X\to\infty$, $0\le\alpha<2\ln 2-1$ fixed, and put
$$
 H=\lfloor X/(\ln X)^\alpha\rfloor,\qquad
 L=\ln\ln X,\qquad k=\lfloor 2L-40\sqrt{L\ln L}\rfloor .
$$
Start with the primes in $[X,X+H)$, or any subset of cardinality
$N\gg H/\ln X$ selected in advance. Such a set exists by the
prime number theorem with logarithmic saving. Choose any integer
$1\le h\le X$ with
$$
 d=\min(h,k),\quad D=2^d,\qquad
                   HD/(X\ln X)\to\infty .                    \tag{3}
$$
For example $h=k$ always works. When $\alpha=0$ one can already
take $h=\lceil\log_2((\ln X)L)\rceil$.

Set $r=\lceil\log_2(XL)\rceil$ and
$\ell=\lceil\log_2(128X/D)\rceil$. Compute
$$
 A(p)=\sum_{i=1}^r2^{i-1}\varphi(p-i)\pmod{2^r},
 \qquad B(p)=\sum_{j=1}^\ell 2^{-j}\varphi(p+h+j).
$$
Perform these two steps.

1. Within each class of equal $A$, make disjoint pairs covering
   all but at most one prime in the class. Orient them arbitrarily.
2. Group the pairs $(p,q)$ by
   $\lfloor 2(B(p)-B(q))/D\rfloor$. Within each group pair the
   pairs, leaving at most one unused per group.

These rules cover $N-o(N)$ primes by disjoint quadruples, with
no assumption on $S$. If $S$ is rational, all but $o(N)$ of
these quadruples satisfy (1), uniformly in the choices, and even
$$
 T_{p-1}=T_{q-1},\qquad T_{u-1}=T_{v-1},\qquad
 T_{p+h}-T_{q+h}=T_{u+h}-T_{v+h}.                          \tag{4}
$$
Here and below disjointness means that no prime center is reused.
Section 3 explains how to separate all the sampled blocks too
when $h$ is small.

In fact discard at most $o(N)$ pairs from step 1. Under rationality,
within each remaining group in step 2 **every** pair has the same
integer difference $C_h(p)-C_h(q)$. For all but $o(N)$ pairs the
remaining group size is at least
$$
                \frac{HD}{X\ln X}\frac1{w(X)}                \tag{5}
$$
for any $w(X)\to\infty$. For $h=k$, $\alpha=0$ and slowly growing
$w$ this is $(\ln X)^{2\ln2-1-o(1)}$ disjoint prime pairs
simultaneously giving the same difference on the omitted blocks.

## 2. Why the second matching gives an exact identity

For all but $o(H/\ln X)$ primes of our interval we have
$$
 \begin{aligned}
 2^k&\mid \varphi(p-i) &&(1\le i\le k),\\
 2^d&\mid \varphi(p+h-i) &&(0\le i<d).
 \end{aligned}                                               \tag{6}
$$
The first line is the [prime block estimate](prime-collisions.md#1-a-common-divisor-on-a-short-block)
at scale $H$. Its proof counts residues in an interval of length
$H$ with arbitrary start and only needs the prime center larger
than the sieving primes. Here $\ln\ln H=L+o(1)$, and our $k$ lies
below the cutoff there. For the second line the shifts $h-i$
are nonzero and at most $X$. As in the
[arbitrary-shift estimate](modular-height.md#1-the-finite-minimization),
omit from the weight on the shifted argument all primes dividing
$h-i$. Those above $Z=\exp((\ln\ln H)^2)$ have reciprocal sum
$O(\ln X/Z)$, negligible in both moment estimates after inserting
the powers of the maximum weight. The resulting bound
$O((H/\ln H)L^{-39})$ per shift permits the union bound in (6).
The uniformity here is for any prescribed $h$, with the exceptional
set allowed to depend on it.

The first line of (6) gives at most $2^{r-k}=O(XL/2^k)=o(N)$
labels outside the exceptions. Thus step 1 loses $o(N)$ primes.
Since $0<B(p)\le T_{p+h}\le3X+2$, step 2 has $O(X/D)=o(N)$
groups by (3). This proves the coverage and the small-group
estimate (5), even after deleting $o(N)$ exceptional pairs.

Suppose $S$ is rational, with odd denominator part $b$. Then
$bT_n$ is integral for all large $n$ and
$$
  bA(p)\equiv-bT_{p-1}\pmod{2^r}
$$
by the recurrence $T_j=2T_{j-1}-\varphi(j)$. Equal $A$ implies
equal $T_{p-1}$ because $2^r/X\to\infty$. For any resulting pair
we consequently have
$$
         T_{p+h}-T_{q+h}=-C_h(p)+C_h(q).                     \tag{7}
$$
Delete pairs touching any exception to (6). The right side of
(7) is an **integer multiple of $D$**, since the last $d$
totients in each block are divisible by $D$ and the earlier
weights are divisible by $D$. No denominator factor is needed.

The error at each right endpoint is
$$
          T_{p+h}-B(p)=2^{-\ell}T_{p+h+\ell}<D/32
$$
for large $X$. Thus two pairs in one group have the left sides
of (7) within $D/2+4D/32<D$ of each other, forcing equality.
This proves the stronger group assertion and (4). In any fixed
pairing from step 2 at most $o(N)$ quadruples were touched by
deletions, proving (1).

## 3. A prediction modulo many odd primes

Suppose $h\le L^2$. Put $L_0=\ln\ln H$ and take the odd part
of the common divisor in [the repetition proof](prime-collisions.md#1-a-common-divisor-on-a-short-block)
at scale $H$,
$$
 M=\prod_{3\le a\le L_0/(2000\ln L_0),\ a\ {\rm prime}}
    a^{\lfloor L_0/(a-1)-20\sqrt{(L_0/(a-1))\ln L_0}\rfloor}.
$$
Then $\ln M=L(\ln L-\ln\ln L+O(1))$. Outside $o(H/\ln X)$
exceptional primes,
$$
                  2^k M\mid\varphi(p+i)\quad(1\le i\le h).
$$
Indeed use the same scale-$H$ estimate as for (6) with the same
omission of prime factors of the nonzero shifts if necessary.
The union bound in its proof covers all $O(L^2)$ shifts, including
any just beyond $L_0^2$. After deleting pairs meeting these
exceptions, (1) implies
$$
                 p-q\equiv u-v\pmod{2^{(k-h)_+}M}.           \tag{8}
$$
This uses that $\varphi(p)=p-1$ and that every other coefficient
in (1) multiplies a multiple of $2^k M$.
Thus under rationality, almost all preselected pairs have to sit
in large groups predicting one common prime difference residue.
In particular, if at unbounded $X$ any admissible selection gives
$\gg N$ disjoint quadruples violating (8), then $S$ is irrational.
One can check that failure without reading any middle totients.

If desired, even the complete intervals $[p-r,p+h+\ell]$ can
be made disjoint across all selected primes when $h\le L^2$.
Choose centers from the prime list with separation $10\ln X$.
To see there are $\gg H/\ln X$ of them, make a graph of primes
joining distances at most $10\ln X$. At even distance $t$
the [two-form upper sieve](six-count.md#4-combining-two-triples)
gives $O(HG(t)/(\ln H)^2)$ pairs, with
$G(t)=\prod_{a\mid t,\ a>2\ {\rm prime}}(1-2/a)^{-1}$.
The sieve counts residues in the given interval of length $H$,
and both primes exceed its sieving limit. We have
$\sum_{t\le R}G(t)\ll R$ by expansion with convergent majorant
$\prod_{a>2}(1+2/(a(a-2)))$ over primes. Thus the graph has
$O(H/\ln X)$ edges. Keeping each vertex that precedes all its
neighbors in a random ordering has expected size
$\sum_v(1+\deg v)^{-1}\gg H/\ln X$ by Cauchy–Schwarz. This
gives the desired subset, since $r+h+\ell<10\ln X$ eventually.

For the smallest choice $h=\lceil\log_2((\ln X)L)\rceil$ and
$\alpha=0$, the number of totients used per prime for selection
is
$$
                r+\ell=2\log_2 X-\log_2\ln X+O(1).
$$
The indicated saving is in the number of terms read, with the
middle omitted. The test still asks for a list of primes first.

## 4. Exact separation at a longer prescribed length

Fix $\alpha>0$. Take $H+k+4\le h\le X$, for example $h=2H$. For any such prescribed
length and any allowed selections the following are equivalent.

* $S$ is irrational.
* At unbounded scales a positive fraction of the selected
  quadruples fail (1).
* At unbounded scales **all** of the selected quadruples fail (1).

Only the forward implication to the last assertion needs proof.
Let $0<\alpha<2\ln 2-1$. As in the
[moving denominator argument](pair-split.md#3-simultaneous-separation-at-unbounded-scales)
at unbounded $X$ we have
$$
       \|u\,2^{X-1} S\|\ge 1/(8\cdot2^H)
                    \qquad(1\le u<2^H).                    \tag{9}
$$
Otherwise at each large $X$ choose a violating $u$ and nearest
integer $m$. Since $H$ increases by zero or one eventually, the
next choices $u',m'$ give $|2mu'-m'u|<(4+1)/8<1$. This integer
vanishes, so $m/(u2^{X-1})$ is eventually constant and tends
to $S$, impossible.

For a selected quadruple use $\Delta$ for the combination with
signs $+,-,-,+$. Then $\Delta T_{p-1}$ differs from
$(2^{p-X}-2^{q-X}-2^{u-X}+2^{v-X})2^{X-1} S$ by an integer.
The multiplier in parentheses is nonzero by uniqueness of binary
expansions at distinct positions, and has magnitude below $2^H$.
Consequently (9) gives
$$
     |2^{h+1}\Delta T_{p-1}|\ge 2^{h+1-H}/8>D .
$$
But $|\Delta T_{p+h}|<D$ by the right-end matching and the
truncation bound alone, without rationality. Subtracting in
$\Delta C_h(p)=2^{h+1}\Delta T_{p-1}-\Delta T_{p+h}$ excludes
(1) simultaneously for all quadruples.

When $h=2H$ the joint selection ignores the interval
$[X+H,X+2H]$ between the two sets of sampled totients. The
integer identities in (1) then test sums extending through
this whole interval. This argument gives no comparable separation
for the short lengths of Section 3.

## 5. Shortening the omitted block with all possible first pairs

For (1), (2) and (4) on disjoint quadruples one can replace (3) by
$$
             \frac{H^2\,2^{k+d}}{X^2(\ln X)^2 L}\to\infty .
                                                               \tag{10}
$$
Here still $1\le h\le X$ and $d=\min(k,h)$. In particular at
$\alpha=0$ it suffices to take
$$
 h=\left\lceil(2-2\ln 2+\epsilon)\log_2\ln X\right\rceil ,
$$
for any fixed $\epsilon>0$. The stronger large-group statement
(5) is not asserted at this smaller length.

To see this, greedily repeat the following procedure on the unused
prime centers. The number of distinct first labels is at most
$R=O(XL/2^k)$ after initially discarding the $o(N)$ primes
not satisfying $2^k\mid A(p)$, a condition using only the left sum.
In each class split its elements as evenly as possible into two
parts and take **all** pairs directed from the first to the
second. For $n$ centers left, this gives at least
$(n^2/R-n)/4$ pairs by Cauchy–Schwarz. Place these pairs in bins
of width $D/4$ by their right differences $B(p)-B(q)$.
If $n\gg N$, (10) ensures more pairs than the $O(X/D)$ bins.
Choose two in one bin.

If the pairs are disjoint, output the quadruple and remove its
four centers. If they overlap the common center has the same sign
in both pairs by the bipartition. Cancel it, put aside the two
remaining centers as a pair and remove **only** those two from
further use. They have equal left labels and their right
difference has magnitude below $D/4$. When the process stops,
$n=o(N)$ by the same bound. Combine the pairs put aside two at
a time, losing at most two more primes. In this way every
quadruple produced has both first-label matches and
$|\Delta B|<D/2$. Equations (1) and (4) therefore hold outside
$o(N)$ quadruples under rationality, as does (8) when $h\le L^2$.
This use of all possible first pairs will also allow an omitted
single prime in the next variant.

## 6. Omitting just one prime with a weighted left sum

Take $\alpha=0$ and keep the odd modulus $M$ from Section 3.
Choose a divisor $R$ of $M$ in the range
$$
              (\ln X)^3\le R\le L(\ln X)^3 .
$$
Such a divisor is obtained by multiplying prime factors of $M$
one at a time up to the threshold, since the largest is below $L$.
Write $R=\sum_{j=0}^J c_j2^j$ in binary, so $J=O(L)$, and put
$$
 U_p=\sum_{j=0}^J c_j T_{p-1-J+j},\qquad
 A^*(p)=\sum_{j=0}^J c_j\sum_{i=1}^r2^{i-1}
        \varphi(p-J+j-i)\pmod{2^r}.
$$
Here increase $r$ to $\lceil\log_2(X L^2)\rceil$. Take
$B(p)=\sum_{j=1}^\ell 2^{-j}\varphi(p+j)$ with
$\ell=\lceil\log_2(128X)\rceil$. Neither sum uses $\varphi(p)$.

Under rationality, with the notation of Section 2,
$bA^*(p)\equiv-bU_p\bmod 2^r$. Thus equal labels give equal $U_p$,
as $0<U_p=O(XL)$. Also, apart from $o(N)$ primes,
$$
                 R\mid bU_p .
$$
Indeed each $T_{p-1-J+j}$ is $2^j T_{p-1-J}$ minus an
integer combination of $\varphi(p-i)$ for $1\le i\le J$,
all multiples of $M$ outside the exceptions. The coefficient
of the initial tail in $U_p$ is $R$. Consequently, outside these exceptions
at all sufficiently large scales, $A^*(p)$ must belong to the
following **explicit** set independent of the unknown denominator,
$$
 \mathcal C=\{-R t\,b'^{-1}\bmod 2^r:
       1\le b'\le L,\ b'\text{ odd},\quad
       t\in\mathbb Z,\ |t|\le XL^2/R\}.
$$
Indeed take $b'=b$ and $t=bU_p/R$. Here
$|\mathcal C|\ll XL^3/R\ll X/(\ln X)^{5/2}$.

For the actual selection, keep each label in $\mathcal C$ and
send all other labels to one extra symbol. Run Section 5 with
these labels and $D=1$. There are $O(X)$ bins and, for $n\gg N$
remaining centers, $\gg X(\ln X)^{1/2}$ oriented pairs. Thus
**unconditionally** the quadruples cover all but $o(N)$ primes.
Under rationality the extra symbol is used at only $o(N)$ primes.
For all but $o(N)$ of these quadruples the primes must satisfy
$$
                     p-q\equiv u-v\pmod{M/R}.                 \tag{11}
$$
In fact, on the same typical event as above,
$$
  2^J U_p
        =R T_{p-1}+\sum_{i=1}^J b_i\varphi(p-i),
        \qquad b_i\in\mathbb Z
$$
by forward iteration from each term of $U_p$ to $T_{p-1}$.
A matched pair therefore has $T_{p-1}-T_{q-1}$ an integer
multiple of $M/R$. So $T_p-T_q$ is an integer congruent to
$q-p\bmod M/R$. The right differences of the two pairs differ
by less than one after the truncation errors. They must be
equal, proving (11).

Thus the single-prime version also gives a test using only
the prime list and off-center totients. A positive fraction of
extra symbols or a positive fraction of failures of (11) at
unbounded scales would prove irrationality. We have no such
lower bound.

### Individual predictions without matching

The same computation actually gives an individual prediction.
For any $A^*(p)\in\mathcal C$ the rational number $y_p=t/b'$
in its representation is unique. Indeed $R$ is odd, so two
representations give $2^r\mid t_1 b'_2-t_2 b'_1$, whose right
side in absolute value is at most $2XL^3/R<2^r$.

Under rationality, at every sufficiently large scale and **every**
prime satisfying $M\mid\varphi(p-i)$ for $1\le i\le J$, we have
$A^*(p)\in\mathcal C$ and $y_p=U_p/R$. Therefore
$$
 p\equiv
   1+\left\lfloor 2^{J+1} y_p-B(p)+\tfrac12\right\rfloor
                                      \pmod{M/R}.            \tag{12}
$$
Indeed $2^J y_p-T_{p-1}$ is an integer multiple of $M/R$ and
$T_p=2T_{p-1}-(p-1)$, with $0\le T_p-B(p)<1/32$. Thus even
one failure of membership or (12) among such screened primes
at unbounded scales would suffice. The left divisibility screen
uses only the same off-center totients. This individual criterion
also predicts $\varphi(n)$ in place of $p-1$ for general screened
centers $n$. It is an arithmetic consequence of rationality,
without a proof of errors in these predictions.
