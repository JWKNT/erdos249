# Two fixed positions tested by differences modulo powers of three

Write
$$
 S=\sum_{j\ge1}2^{-j}\varphi(j),\qquad
 F_n=\sum_{j=1}^n2^{n-j}\varphi(j),\qquad T_n=2^nS-F_n.
$$
Here $0<T_n\le n+2$. The test uses differences of the ordinary
integer prefixes $F_n$ modulo powers of **three**. [Section 5](#5-two-fixed-positions-with-odd-pairing)
applies it to **two fixed positions with signs $+1,-1$**. It
works for any prescribed gap through $X/64$, including consecutive
positions. There is no trial denominator. A divisor identity in Section 4 computes all residues
at one anchor from summatory moments, without evaluating any
totient near the sampled indices.

## 1. A positive proportion of bad steps is equivalent to irrationality

Fix an integer $r\ge2$ and a real number $1<\lambda<r$. For
integer $a\to\infty$ put
$$
 X=\lfloor3^{\lambda a}\rfloor,\qquad M=3^{ra},\qquad
 g=2\cdot3^a\lfloor a^{1/3}\rfloor!,\qquad
 H=\lfloor X/(2rg)\rfloor .
$$
Thus $g=X^{1/\lambda+o(1)}$ and $H=X^{1-1/\lambda-o(1)}$.
Take $C=3\cdot3^\lambda$. For $X\le n\le CX$ and $1\le b\le H$
write
$$
 D(n,b)=\sum_{j=0}^r(-1)^{r-j}\binom rj F_{n+jbg},\qquad
 \|y\|=\min_{m\in\mathbb Z}|y-m|.
$$

**Theorem.** If $S$ is rational, uniformly in $n,b$ we eventually have
$$
               \|D(n,b)/M\|\ll_{r,\lambda}X/M=o(1).           \tag{1}
$$
If $S$ is irrational then, at unbounded $a$, a single anchor
$n\in[X,CX]$ satisfies
$$
 \#\{1\le b\le H:\ \|D(n,b)/M\|\ge 2^{-r-2}\}
                          \ \ge\ H/2^{r+1}.                  \tag{2}
$$
In particular (2) at unbounded scales is an equivalent test.
The progression can have length at least $X^{1-\epsilon}$
for any fixed $\epsilon>0$ by choosing $r>\lambda>1/\epsilon$.
For $r=2$, $\lambda=4/3$, the test asks for at least $H/8$
ordinary three-term progressions from one anchor with
$$
    \left\|\frac{F_{n+2bg}-2F_{n+bg}+F_n}{3^{2a}}\right\|
                                    \ge 1/16.
$$
Here $H=X^{1/4-o(1)}$. A single such residue per scale at
unbounded scales suffices for irrationality.

One can replace $H$ by any smaller length tending to infinity,
including $H=\lceil\ln X\rceil$. We cannot currently show that
(2) holds unconditionally. Its merit over testing a particular
exceptional step is the positive proportion, with a single
anchor shared by all of those steps.

## 2. Multiples of three and overlapping scales

Write $E$ for the shift of the index $n$ by $g$. The integer
$(2^g-1)/3^a$ is eventually divisible by every fixed odd integer.
Indeed, for each fixed odd prime $p\ne3$ and power $p^v$, the
multiplicative order of two modulo $p^v$ eventually divides the
factorial. At three, $v_3(2^g-1)=1+v_3(g)$ by lifting the exponent,
or successively cubing powers of four.

Suppose $S$ is rational. The odd part of its denominator therefore
divides $(2^g-1)/3^a$ eventually. The part supported on two
divides $2^n$. Hence
$$
 (E^b-1)^r 2^nS = 2^n S(2^{bg}-1)^r\in M\mathbb Z.
$$
The corresponding difference of $T_n$ is $O_{r,\lambda}(X)$,
proving (1).

For the converse consider the mixed difference
$$
     J(n)=\prod_{i=1}^r(E^i-1) F_n,\qquad
     t_a=M^{-1}\prod_{i=1}^r(2^{ig}-1).
$$
The latter is a positive integer with $\log_2 t_a=O_r(g)=o(X)$,
and
$$
          J(n)/M=t_a2^n S+O_{r,\lambda}(X/M).                 \tag{3}
$$
Put $N_a=\lfloor 2\cdot3^\lambda X\rfloor$. If $S$ is irrational
then for unbounded $a$ there must be some $X\le n\le N_a$ with
$\|J(n)/M\|\ge1/4$. Otherwise for all sufficiently large $a$,
$$
             \|t_a2^nS\|<0.30\qquad(X\le n\le N_a).
$$
The signed errors to the nearest integers double exactly since
their recurrence has an integral defect of magnitude below $0.90$.
Writing $X_a=X$ gives integers $z_a$ with
$$
      \left|S-\frac{z_a}{t_a2^{X_a}}\right|
                           \le 2^{-N_a}/t_a.
$$
Two different successive fractions would be separated by at least
$2^{-X_{a+1}}/(t_at_{a+1})$. This exceeds the sum of their errors
eventually, since $N_a-X_{a+1}\asymp X_a$ and
$\log_2(t_at_{a+1})=o(X_a)$. Thus the fractions stabilize and
$S$ is rational, a contradiction.

## 3. Amplification by a difference identity

Fix a detected $n$ from (3). Let $U$ shift the parameter $b$ to
$b+1$. As an identity on the two parameters $n,b$,
$$
 \prod_{i=1}^r(U-E^i) D(n,b) = J(n).                          \tag{4}
$$
In fact $D(n,b)=\sum_{j=0}^r(-1)^{r-j}\binom rj E^{jb} F_n$.
For $j\ge1$ the term is killed by the $j$th factor. The constant
term gives $(-1)^r\prod_i(1-E^i)F_n=J(n)$.

For **each** $1\le b\le H-r$ the expansion of (4) requires at least
one subset $B\subseteq\{1,\ldots,r\}$ for which
$$
 \left\|D\left(n+g\sum_{i\in B}i,\ b+r-|B|\right)/M\right\|
                              \ge 2^{-r-2}.
$$
Otherwise the triangle inequality on the circle would contradict
$\|J(n)/M\|\ge1/4$. A single subset works for at least
$(H-r)/2^r\ge H/2^{r+1}$ values of $b$. The translated anchor lies
in $[X,CX]$ since $g=o(X)$, and its steps are distinct. This
proves (2).

**A polynomial formulation.** Put
$y_j=(F_{n+jg}-F_n)/M$ for $0\le j\le rH$. Under rationality,
at each anchor these numbers are within $O_{r,\lambda}(X/M)$
modulo one of a polynomial in $j$ of degree below $r$ and
constant term zero. Indeed use
$$
     \sum_{i=1}^{r-1}\binom ji \frac{2^n S(2^g-1)^i}{M}.
$$
The higher terms of the binomial expansion are integers by the
same divisibility as in Section 2. In the irrational case at the
anchor from (2), **every** real polynomial $P$ of degree below $r$
with $P(0)=0$ has
$$
 \|y_j-P(j)\|\ge 2^{-2r-2}
           \quad\text{at at least }H/(r2^{r+1})\text{ indices }
                     1\le j\le rH.
$$
Each bad step forces such an index among $b,2b,\ldots,rb$
by taking the $r$th difference and using $y_0=P(0)=0$.
Each index serves at most $r$ steps. For $r=2$ this is uniform
failure of approximation by a linear phase pinned at the anchor.

## 4. An arithmetic implementation from smaller arguments

For $0\le k<ra$ use ordinary summatory moments
$$
  A_k(v)=\sum_{j\le v}j^k\varphi(j),\qquad
  W_k(v)=\sum_{j\le v}(-1)^j j^k\varphi(j).
$$
All the samples $F_v\bmod M$ can be computed by
$$
 F_v\equiv2^v\sum_{i=0}^{ra-1}3^i
          \sum_{j\le v}(-1)^j\binom{j+i-1}{i}\varphi(j)
                   \pmod M .                               \tag{5}
$$
This is the negative binomial expansion of
$2^{-j}=(-1)^j(1-3)^{-j}$ modulo $3^{ra}$. The inner sum is an
ordinary linear combination of $W_k(v)$ for $k\le i$, with common
denominator $i!$. Use exact integers and divide before reduction.

The following two identities give the desired moments.
$$
 \begin{aligned}
 A_k(v)&=\sum_{j\le v}j^{k+1}
      -\sum_{d=2}^v d^k A_k(\lfloor v/d\rfloor),\\
 W_k(v)&=-A_k(v)+2\sum_{e\ge1}2^{ek} A_k(\lfloor v/2^e\rfloor).
 \end{aligned}                                               \tag{6}
$$
The first follows from $\sum_{j\mid n}\varphi(j)=n$.
For the second, $\sum_{e\ge1,\ 2^e\mid j}\varphi(j/2^e)$ equals
$\varphi(j)$ for every even $j$ and zero for odd $j$, by
multiplicativity and the formula on powers of two. The $k=0$
case reduces modulo three to the identity behind
[the summatory totient test](thirds.md#1-why-the-summatory-function-appears).
In fact if $W=W_0$, then $A_0(v)\equiv W(\lfloor v/2\rfloor)-W(v)$
modulo three, using $\varphi(2j)\equiv(-1)^{j+1}\varphi(j)$.
Summing over the divisors in the first identity then gives
$$
  W(v)\equiv -v(v+1)/2-
       \sum_{\substack{d\ge3\\d\text{ odd}}}
           W(\lfloor v/d\rfloor)\pmod3 .
$$

In (6) the only nontrivial summatory arguments on the right after
substitution are at most $v/2$. Precompute $A_k$ through
$B=\lceil X^{2/3}\rceil$ by a totient sieve. Above that bound use
the first recurrence with memoization, grouping equal floor
quotients. Sums of powers over intervals cost $X^{o(1)}$ bit
operations, for example using the binomial basis. All indices
are $O_{r,\lambda}(X)$, all degrees are $O_{r,\lambda}(\ln X)$
and the exact integers needed have $O_{r,\lambda}((\ln X)^2)$ bits.

For one $v$ the needed arguments are all $\lfloor v/d\rfloor$,
including those generated recursively since floor division composes.
A call at argument $w$ takes $O(\sqrt w)$ groups. The work above
the cutoff per sampled value is bounded up to $X^{o(1)}$ by
$$
           \sum_{d\le v/B}\sqrt{v/d}\ll X/\sqrt B.
$$
Thus a specified anchor costs at most
$(B+HX/\sqrt B)X^{o(1)}$ bit operations. For $r=2,\lambda=4/3$
this is at most $X^{11/12+o(1)}$, using no directly evaluated
totient above $X^{2/3}$. This is an alternative arithmetic input
for the criterion. Direct enumeration of the linear-sized prefix
would read the central block as well. There is no assertion that
locating a witnessing anchor has sublinear cost, or that the
smaller summatory data are probabilistically independent.

## 5. Two fixed positions with odd pairing

Here is a version of the test using only the two positions from the
[unit coefficient problem](pair-split.md). Put
$$
 \begin{split}
 a_i&=\varphi(i)/2\quad(i\ge3),\qquad
 W_K(u)=\sum_{j=1}^K 2^{K-j}a_{u+j},\\
 Y_K(u,d)&=2\big(W_K(u+d)-W_K(u)\big),\\
 L&=\lfloor X/(4rg)\rfloor,\qquad B=\lfloor X/64\rfloor .
 \end{split}
$$
The factor two converts half-totients to full totients. With $u,d$
held fixed write $\Delta_h Y_K=Y_{K+h}-Y_K$. We require
$1\le d\le B$, $X\le n=u+K\le CX$, $0.34n\le K\le0.36n$ and
$a_u$ odd, $a_{u+d}$ even. The positions are legal through the
whole progression, since
$$
         K+rLg+3\le u<u+d\le2K+2
$$
for large $X$. Their odd pairing is independent of the depth.

**If $S$ is rational** then eventually, uniformly over these choices,
$$
       \left\|\Delta_{bg}^r Y_K(u,d)/M\right\|\ll_{r,\lambda} X/M
                     \quad(1\le b\le L).                         \tag{7}
$$
**If $S$ is irrational** then at unbounded $a$, for every
$1\le d\le B$ there are $u,K$ as above giving
$$
  \#\{1\le b\le L:
    \|\Delta_{bg}^r Y_K(u,d)/M\|\ge 2^{-r-2}\}\ge L/2^{r+1}.     \tag{8}
$$
Also, at the same unbounded scales, for every prescribed pair
$d,b$ in those ranges one can get a single norm at least $1/4$,
allowing $u,K$ to depend on both. Either conclusion on its own
implies irrationality. Even one norm bounded away from zero at
unbounded scales suffices. These are tests at odd moduli and
do not supply a dyadic split at those specific positions.

**Proof.** Write $G_d(n)=F_{n+d}-F_n$. Then
$$
   Y_K(u,d)=G_d(n)-2^K(F_{u+d}-F_u).
$$
The second term disappears modulo $M$ on taking the $r$th
difference, since $M\mid (2^{bg}-1)^r$. Thus we can test $G_d$
directly. Equation (1) gives (7), enlarging the constant in the
range for $n$ by one.

For (8) apply the mixed difference of Section 2 to $G_d$. The result
divided by $M$ is
$$
       (2^d-1)t_a2^n S+O_{r,\lambda}(X/M).
$$
For the single prescribed step use the ordinary $r$th difference
instead. The corresponding multiplier is
$(2^d-1)(2^{bg}-1)^r/M$. Both multipliers are positive integers
with base-two logarithm at most $(17/64)X+o(X)$, since
$rbg\le X/4$. Suppose that at every sufficiently large scale
there is **some** choice of multiplier from these two families
for which all the corresponding norms are below $1/4$ on
$[X,N_a]$. Choose one such multiplier $w_a$ at each scale.
The same approximation argument as in Section 2 applies, since
$$
 \log_2(w_aw_{a+1})\le(17/64)(1+3^\lambda)X+o(X)
                         < N_a-X_{a+1}-1 .
$$
This forces rationality. Consequently if $S$ is irrational there
are unbounded scales where **every** multiplier has a detecting
anchor. For each mixed difference, (4) with $G_d$ in place of $F$
and $L$ in place of $H$ gives the required number of steps from
one translated anchor $n$. The ordinary differences need no such
translation.

For each resulting $n,d$ we have $\gg X/\ln X$ choices of $K$
in the indicated interval for which $u=n-K$ is prime $3\bmod4$
and $a_{u+d}$ is even, by the [two-position sieve](pair-split.md#4-obtaining-the-odd-pairing).
For $d=1$ evenness follows immediately from $4\mid u+1$ and
$u+1>4$. The congruence for $Y_K$ holds for every one of these
choices. This proves the assertions.

## 6. A common position with many partners

At these same scales a single $u,K$ can work with $\gg X$ different
gaps in (8) if we replace $2^{-r-2}$ by $2^{-r-4}$. In fact one
may use $\gg X/\ln X$ different choices of the pair $u,K$ with the
same anchor $n$.

To see this, include the original mixed multiplier $t_a$ in the
family of Section 5. At an anchor with $\|J(n)/M\|\ge1/4$ write
$J_d(n)=J(n+d)-J(n)$. The prefix recurrence gives
$$
     J_{d+1}(n)-2J_d(n)=J(n)+O_{r,\lambda}(X)
$$
since $J(n+d+1)-2J(n+d)$ is a fixed mixed difference of
$\varphi(n+d+1)$. Thus in every two consecutive gaps at least
one has $\|J_d(n)/M\|\ge1/16$ for large $X$. Apply (4) to each
of those gaps. There are only $2^r$ translating subsets. Keep a
most frequent one to make the translated anchor common, retaining
$\gg_r X$ gaps with at least $L/2^{r+1}$ steps each.
For any $K$ making $u$ prime $3\bmod4$, only $O(X/\ln X)$
gaps have $a_{u+d}$ odd, by the classification into prime powers,
twice prime powers and the isolated small cases. Delete them.

## 7. Finite checks

The [integer calculation](experiments/adjacent/check_ternary.py)
uses $r=3$, $\lambda=2$, $n=X$, $d=1$ and the first permitted $K$
with $u$ prime $3\bmod4$. For $a=3,4,5,6,7$ the counts in (8)
were $1/1,3/3,8/10,30/30,83/91$ at threshold $1/32$.
It computes the two-position sums directly and compares all
their third differences with the prefix formula. It also checks
(5)–(6) against all 87 sampled prefix residues in the first
three rows of the [table](experiments/adjacent/ternary.tsv).

Run from the repository root.

~~~sh
python3 -B experiments/adjacent/check_ternary.py | diff -u experiments/adjacent/ternary.tsv -
~~~

These finite hits give no proof of recurrence at unbounded scales.
