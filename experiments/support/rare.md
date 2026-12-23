# Atypical depths change the sharp support constant

If the binary totient sum is rational, requiring an exact current
pairing of one doubles the leading midpoint cost at certain depths
compared with allowing any odd pairing. Requiring the next pairing
to vanish too can quadruple it. The
effect comes from a shift by a multiple of many small primes,
which nearly preserves $\varphi(n)/n$ uniformly in a long interval.

Put $S=\sum_{n\ge1}\varphi(n)2^{-n}$, $a_n=\varphi(n)/2$,
$s_n=\sum_{j\ge1}2^{-j}a_{n+j}$ and use the
[constant $B$](sharp.md#1-the-constant). Recall that $B_r$ is the
maximum of the sum of $2^{-j}d(N+j)$ for $1\le j\le r$ with
$d(n)=\varphi(n)/n$ restricted to prime factors through $r$.
We have $B_r\le B\le B_r+2^{-r}$ and $2s_N\le BN+2$.

On formal columns put $F_i([n])=a_{n+i}$ and
$$
            W_K([n])=\sum_{j=1}^K2^{K-j}a_{n+j}=2^Ks_n-s_{K+n}.
$$
Extend these maps linearly. For a fixed integer $h\ge1$ let
$D_h(K,M;z)$ be the minimum support of a signed sum of distinct
positions in $[K+3,2K+2]$ satisfying
$$
    F_0=1,\quad F_i=0\quad(1\le i<h),\qquad W_K\equiv z\pmod M ,
$$
using $+\infty$ when necessary.
Take any sequence of powers of two $M=M(K)$ with $M/K\to\infty$
and $M/K^2\to0$. Let $E_h(K)$ denote either $KD_h(K,M;M/2)/M$
or $K\max_zD_h(K,M;z)/M$.

**Theorem.** Unconditionally,
$$
           \limsup_K E_h(K)\le\frac{\min(2^h,9)}{3B}.       \tag{1}
$$
If $S$ is rational with odd denominator part $q$, then
$$
  \liminf_K E_h(K)=\frac1{3qB},\qquad
  \limsup_K E_h(K)=\frac{2^h}{3qB}\quad(h=1,2).              \tag{2}
$$
The lower limit in (2) holds for every fixed $h$. For $h\to\infty$
after $K\to\infty$,
$$
              \lim_{h\to\infty}\limsup_K E_h(K)=\frac9{3qB}. \tag{3}
$$
The upper limit in (2) occurs already on $K+1=\prod_{p\le Z}p$
as $Z\to\infty$. On that sequence and for $h=1,2$,
uniformly in residues $z$,
$$
       \frac{K D_h(K,M;z)}M
           =\frac{2^{h+1}}{3B}\frac{|qz|_M}{qM}+o(1).        \tag{4}
$$
Here $|x|_M$ denotes distance to $M\mathbb Z$.

In comparison, the [odd-pairing minimum](odd.md) in the rational
case has normalized limit $1/(3qB)$ at every depth. The
[behavior near maximal tails](maxima.md#5-concentration-under-rationality)
explains why that optimum forces large current pairing just before
a primorial.

If $S$ is irrational, the lower limit of $E_h(K)$ is zero for each
fixed $h$. Section 4 gives an equivalent test by differences of
consecutive minima. The two alternatives remain open.

The [independent finite audit](rare_audit.py) checks the endpoint
bounds of Sections 3 and 5 at truncation 11, for 23 blocks and all
2,310 residue assignments. It also checks the minors in the
[correction theorem](correction.md) through $h=7$. Run
`python3 experiments/support/rare_audit.py` from the
repository root. These finite checks are separate from the proofs.

## 1. Three constructions of efficient sums

We give three ways of finding a vector supported away from
$[1.3K,1.7K]$ whose
weighted coordinate has a large positive representative per term,
with small errors in all $h$ early rows. For any fixed tolerance
$\epsilon>0$, the respective efficiencies in units of $K$ are
$$
 \begin{array}{c|c}
 \text{depths}&\text{efficiency } H\\ \hline
 \text{a fixed progression depending on }h,\epsilon&3B/2\\
 \text{all}&3B/2^{h+1}\\
 \text{all}&B/6 .
 \end{array}                                                   \tag{5}
$$
Precisely, a step uses $m=O_{h,\epsilon}(1)$ terms, has
$|F_i|\le \epsilon mK$ for each $i<h$, and has a representative
in $[(H-\epsilon)mK,3mK]$. We can repeat the step with either
overall sign any $o(K)$ times on fresh positions. In the rational
case we also have a version using actual signed sums of $-s_{K+n}$
instead of weighted representatives.

Fix $r>h$ large, a small tolerance $0<\delta<.01$
and write $b=2^r$. For a parameter $n$ put
$$
     T(n)=\sum_{j=1}^r2^{-j}d(K+n+j).
$$
In each construction we take $n$ near $xK$, with $x=1$ or $2$,
within $\delta K$ of $xK$ and at least $\delta K/2$ from that
endpoint, inside the allowed interval. For the unconditional version
we use
$$
                       [n+r]-\sum_{l=1}^b[n_l],\qquad n=n_1.
                                                               \tag{6}
$$
Given a pool of $\gg_{h,r,\delta}K$ parameters with all pairs
$n,n+r$ disjoint, choose $b$ parameters whose $W_K$ labels modulo
$M$ lie in an interval of length $\delta K$. This follows from
$1+M/(\delta K)=o(K)$ even after $o(K)$ deletions.
By [long differencing](sharp.md#4-a-long-difference),
$$
 W_K([n+r]-b[n])\equiv b\sum_{j=1}^r 2^{-j}a_{K+n+j}\pmod M .
$$
Replacing $b[n]$ by the indicated sum changes the representative
by at most $b\delta K$. Thus a weighted representative of (6),
divided by $bK$, is
$$
            \frac{1+x}{2}T(n)+O(\delta+r/K).                  \tag{7}
$$
The signed early rows divided by $bK$ equal
$-\frac{x}{2b}\sum_l d(n_l+i)+O(\delta+1/b+r/K)$.
For the rational version simply take one negative position per
pool instead of (6). Its contribution to $-\sum y_n s_{K+n}/K$
satisfies (7) with an additional error $O(2^{-r})$, and its early
rows divided by $K$ are $-xd(n+i)/2+O(\delta+h/K)$.

Each pool is selected from one residue class modulo a squarefree
integer larger than $r$. The Chinese remainder theorem
allows us to prescribe the classes independently at distinct primes.
After prescribing all primes through a large fixed cutoff $Z>2r+2h$,
and possibly further primes, the unprescribed primes have mean
total reciprocal contribution on the $h+r$ arguments at most
$$
           (h+r)\sum_{p>Z}p^{-2}+O_{h,r,\delta,Z'}((\ln K)/K)
$$
by counting one residue per prime and argument. Here $Z'$ bounds
all prescribed primes. Choose $Z$ sufficiently large, and discard
at most half the class by Markov. The products of factors
$1-1/p$ at the prescribed primes now approximate all $d$ values to
within $\delta$. The fixed set of available primes may be extremely
large but never depends on $K$. The modulus makes the pairs disjoint.

**First row of (5).** Take $x=2$. Prescribe $K+n$ modulo primes
through $Z$ to maximize $T(n)$ at the first $r$ arguments, as in
the definition of $B_r$. At primes above $r$ through $Z$ avoid all
$r$ hits. For each $0\le i<h$ take a disjoint fixed set of larger
primes with product of $1-1/p$ below $\delta$. Require $n=-i$ there
and choose $K$ modulo each to avoid hits on $K+n+1,\ldots,K+n+r$.
This gives the required fixed progression. Now $T(n)\ge B_r-\delta$
and all early $d(n+i)$ are at most $\delta$.

**Second row.** Take $x=2$ with no restriction on $K$. At each
$p>Z$, the coincidences between the sets of residues
$$
            -i\quad(0\le i<h),\qquad -K-j\quad(1\le j\le r)
$$
are determined by a single possible offset $u=j-i\equiv-K\bmod p$,
or there are none. There are only $O(h+r)$ types. By divergence
of the reciprocal prime sum, we can choose $Z'$ once such that
for every $K$ one type among $Z<p\le Z'$ has enough reciprocal
sum to split into $h$ disjoint sets each with product of $1-1/p$
below $\delta$. For example, each set needs reciprocal sum at most
$\ln(1/\delta)+1$ by greedy selection. At primes of the $i$-th
set force $n=-i$. This gives $d(n+i)\le\delta$.

If there are no coincidences or $u\le1$, the forced hits on
$K+n+j$ can only have $j\le h$. At primes through $Z$ maximize
the truncated tail starting at $K+n+h$ and avoid all its first
$r-h$ shifts at primes above $r-h$ through $Z$. This gives
$T(n)\ge 2^{-h}(B_{r-h}-\delta)$. Otherwise $u\ge2$, so there
are no forced hits at $j=1$. Avoid this shift at all primes
through $Z$, giving $T(n)\ge(1-\delta)/2$.

**Third row.** Use pools near $x=1$ and $x=2$ with exactly the
same conditions at primes through $Z$, maximizing $T(n)$.
The $d(n+i)$ at corresponding early shifts in either pool are
within $\delta$ of common values, which need not be small.
Take two copies of (6) from the first pool minus one from the
second, using disjoint positions. In the rational construction take
two negative positions from the first pool and one positive position
from the second. By (7) the leading weighted gain per term is
$(2B-3B/2)/3=B/6$, and the early rows cancel to leading order
because $2\cdot1-2=0$.

In each row, $B_r\to B$ and the cost of the extra column in (6)
is a relative $1/b$. Taking $r$ large in terms of $h,\epsilon$
and then $\delta$ small proves (5).

## 2. Correcting the remainder

The correction theorem uses prime positions, so repeating it many
times could exhaust the available primes. We therefore reserve a
separate interval for it and first bring all errors down to
$O_{h,\epsilon}(K)$.
For this we give additional steps of bounded support on
positive-density pools in $[1.2K,1.3K]$. Use the same normalization
per term in units of $K$ as before.

For each $i<h$ we can take a step of either sign with $i$-th
early row at least $.4$ in absolute value, others at most
$.05/h$, and absolute weighted effect at most $3$.
Choose a fixed $r'$ sufficiently large in terms of $h$ and use
the same selection (6) with $b'=2^{r'}$ near $x=1.25$.
The estimates in (7) apply at this $x$ without change. Require
$d(n+i)>.99$ by avoiding that hit at all small primes, and all
other $d(n+j)<.01/h$ by assigning disjoint blocks of larger
primes to hit the respective shifts. Take these larger primes
above $h$ so they miss $n+i$. The same average and disjointness
arguments as in Section 1 work. The weighted bound comes directly
from (7), with no condition on the ending shifts. For the rational
version just use individual columns from the same pools. Avoid
previously used positions at every step, deleting only $o(K)$
parameters from each pool since each position belongs to at most
two pairs in a pool. These auxiliary steps have size $m'$ bounded
in terms of $h$ alone. For example, in (6) the average magnitude
from the $b'$ selected $a_{n_l+i}$ is at least $.6\cdot.99K$,
and the one extra term has magnitude at most $2K$. At other
early shifts the average magnitude is below $.02K/h$ before
the extra term. Taking $b'>200h$ suffices.

Start with an integer $e$ representing $z$ modulo $M$, of size
$|z|_M$. Subtract signed main steps from Section 1 until
$|e|\le3mK$, without crossing zero. Each such stage uses at most
$|e_{\rm start}|/((H-\epsilon)K)$ positions.
In the rational case work instead with an integer representing
$qz$ modulo $M$, initially centered. Use the individual integer
labels $-qs_{K+n}$, since $qW_K([n])\equiv-qs_{K+n}\bmod M$
by [the rational identity](law.md#1-rational-lower-bound).
Measure the weighted error after division by $q$, so the same
estimates apply with initial size $|qz|_M/q$.

Write $U$ for the sum of the absolute early errors divided by $K$.
After each main stage use auxiliary steps to drive $U$ down to
$2hm'$. While above this threshold target its largest coordinate.
That coordinate cannot cross zero, since each term contributes at
most $2$ in absolute value after division by $K$. The other
increases sum to at most $.05m'$, giving a decrease of at least
$.35m'$.
Hence at most $3U$ positions are needed for the auxiliary stage,
increasing the weighted error divided by $K$ by at most $9U$.

After the first main stage, with $N$ positions used, we have
$U\le 1+h\epsilon N$. After any auxiliary stage started at $U$
the next main stage uses at most $(3m+9U)/(H-\epsilon)$ positions,
leaving the new early error at most
$$
                2hm'+h\epsilon(3m+9U)/(H-\epsilon).
$$
For small enough $\epsilon$ this is below $U/2$ whenever $U$
exceeds a fixed threshold depending on $h,\epsilon$. Stop after
a main stage once $U$ is within that threshold. The geometric
sum shows that all stages after the first main one together cost
$O_h(\epsilon N)+O_{h,\epsilon}(1)$ positions. Here $H$ in (5)
is bounded below in terms of $h$, and we may increase the stopping
threshold to exceed $m$. In particular all uses were $o(K)$.

For rational $S$ and $q>1$, now add up to $q-1$ fresh positions
near $1.8K$ in a common class modulo the order of two modulo $q$.
Their $qs_{K+n}$ have the same invertible residue modulo $q$, so
we may make the remaining integer error divisible by $q$ and then
divide exactly, as in [the original argument](law.md#2-rational-upper-bound).
Since $q$ is odd the quotient represents the desired remaining
residue modulo $M$. The additional errors are $O_q(K)$.
Correct the resulting bounded errors in all rows using
[the bounded correction](correction.md) in
$[1.4K,1.6K]$. This interval was completely untouched.

Taking $K\to\infty$ and then $\epsilon\to0$ gives (1) and its
rational analogue with the right hand side divided by $q$.
More precisely the rational estimates at efficiency $H$ are
$$
   \frac{K D_h(K,M;z)}M\le
   \frac{1+O_h(\epsilon)}{H}\frac{|qz|_M}{qM}+o(1)
$$
uniformly in $z$, for each fixed small $\epsilon$ and its indicated
depths. For the first row of (5) take a subsequence on its fixed
progression before decreasing $\epsilon$. The elementary
[rational lower bound](law.md#1-rational-lower-bound)
gives the matching lower limit in (2). Explicitly,
$$
   |qz|_M/q\le \left|\sum_n y_n s_{K+n}\right|
            \le ((3K+2)B/2+1)|\operatorname{supp}y| ,
$$
and $|qM/2|_M=M/2$.

## 3. Lower bounds at primorial depths

Take $K+1=\prod_{p\le Z}p$. Uniformly for $K\le v\le 3K$,
$$
                       d(v)=d(v+K+1)+o(1).
$$
Indeed all primes through $Z$ agree, and larger prime factors
at either argument have total reciprocal sum
$O(\ln(5K)/(Z\ln Z))=o(1)$ by $\ln K=O(Z)$.

Write $x=n/K$, $d_j=d(K+n+j)$ and
$$
         U=\sum_{j=1}^h2^{-j}d_j,\qquad
         V=\sum_{j>h}2^{h-j}d_j .
$$
Then $0\le U\le B_h$, $0\le V\le B$. For any fixed $\lambda$
we have uniformly in the positions
$$
 \frac2K\left(s_{K+n}-\lambda\sum_{j=1}^h2^{-j}a_{n+j-1}\right)
       =(1+x-\lambda x)U+(1+x)2^{-h}V+o(1).                  \tag{8}
$$
The subtracted functional has prescribed sum $\lambda/2$.
If the right side is at most $2H'+o(1)$ in magnitude, rationality
therefore forces
$$
   |qz|_M/q \le |\lambda|/2+(H'+o(1))K D_h(K,M;z).             \tag{9}
$$

For $h=1$ take $\lambda=3/2$. With $1\le x\le2$ up to $O(1/K)$,
the expression in (8) lies between zero and $3B/2+o(1)$
since $B_1=1/2<B$. For $h=2$ take $\lambda=17/10$.
The positive maximum is bounded by the larger of
$.3 B_2+B/2$ and $3B/4$, up to $o(1)$, by convexity in $x$.
The negative magnitude is at most $.4 B_2+o(1)$.
Since $B_2=5/8$ and $B>3/4$, the bound is $3B/4+o(1)$.
Thus $H'=3B/2^{h+1}$ in both cases, proving (2) and (4).

For general $h$ use $\lambda=5/3$, so
$|1+x-\lambda x|\le1/3+o(1)$. This gives
$H'=B/6+3B/2^{h+1}$. Comparing (9) at the midpoint with the
third row of (5) proves (3). The same limit holds if one first
takes either lower or upper limits just along the primorial depths.

## 4. A profile at successive depths

Let $T$ run through the integers divisible by every prime through
$(\ln T)/4$. This includes all sufficiently large primorials.
Under rationality there is an exact profile on either side of $T$.
Put $c=1/(3qB)$. For any fixed $h\ge2$ we have
$$
 \big(E_h(T+h-3), E_h(T+h-2), E_h(T+h-1)\big)
                    \longrightarrow (4c,2c,c).              \tag{10}
$$
For $h=1$ the last two entries give $(2c,c)$ at $T-1,T$.
Indeed set $K=T+h-1-l$ for $0\le l\le\min(2,h)$. Then
$d(K+n+j)=d(n+h-1-l+j)+o(1)$ uniformly at every fixed $j$ by
the argument in Section 3. For $l=1,2$ apply (8) with $h$ replaced
by $l$ and $a_{n+j-1}$ replaced by $a_{n+h-l+j-1}$.
This uses the final $l$ early constraints. The constant term in (9)
remains bounded.
For $l=0$ use the elementary rational bound. For the matching upper
estimates use the second construction of (5), forcing all early
$d(n+i)$ small, but now the auxiliary primes see
$K\equiv h-1-l$ and their forced hits have $j\le l$.
Maximize the truncated tail after those $l$ shifts. This gives
the efficiency $3B/2^{l+1}$, including $l=0$.

The ratio in (10) is compatible with the factor two in
$W_{K+1}=2W_K+F_{K+1}$. On support of size $M/K$, estimating
the added row term by term gives an error of order $M$. Thus
the recurrence alone supplies no $o(1)$ estimate on the
normalized difference.

We do obtain the equivalent test
$$
 S\text{ irrational}\quad\Longleftrightarrow\quad
 \liminf_{T}\big|E_h(T+h-2)-E_h(T+h-1)\big|=0,               \tag{11}
$$
with $T$ restricted as above. For the forward implication the
[opposite-bit pair](../../halfway.md#2-two-positions-within-42k-of-the-target)
works throughout intervals $[X,1.01X]$ at unbounded $X$.
At every depth there, the
[translated pairs](law.md#3-irrationality-supplies-every-residue)
use $O(d)$ signed positions to give any residue to within $O(dK)$,
where $d=1+\lceil\log_2(M/K)\rceil$. Indeed the argument through
equation (5) there only uses the initial pair, and its translated
pairs provide a grid of mesh at most $K$ with $O(K)$ error per
pair. The choice of depth progression in that proof was for
the final correction. Each early error here is $O_h(dK)$.
Split all errors into $O_h(d)$ lists bounded by $K$ and use
[the all-depth correction](correction.md) repeatedly, excluding
the translated positions and earlier corrections. This is allowed
since $d=O(\ln K)$. Thus $E_h(K)=O_h(dK/M)=o(1)$ on those intervals.

In their interior take a multiple $T$ of
$\prod_{p\le (\ln(2X))/4}p=X^{1/4+o(1)}$, using the
[prime number theorem](https://dlmf.nist.gov/27.12). The two
indicated depths are in the same interval, so both normalized
minima tend to zero. This proves the forward implication in (11),
and (10) proves the reverse implication.

## 5. Earlier depths and the deleted shifts

More generally take $K=T-j$ for any fixed $j\ge2$ and
$\Delta=\{j,\ldots,j+h-1\}$. Define
$$
     B^{\setminus\Delta}
       =\sup_{(t_p)}\sum_{i\ge1,\ i\notin\Delta}
              2^{-i}\prod_{p:\ t_p\equiv i\bmod p}(1-1/p).
$$
The supremum assigns one residue $t_p$ to each prime $p$. It
is computed by the same finite truncations as $B$ with
the omitted weights set to zero, up to $2^{-r}$ at truncation $r$.
For rational $S$ we have uniformly
$$
   \frac{K D_h(K,M;z)}M
       =\frac{2}{3B^{\setminus\Delta}}\frac{|qz|_M}{qM}+o(1).
                                                               \tag{12}
$$
Indeed $B^{\setminus\Delta}\ge1/2$ by retaining shift one.
In (8) take $U=\sum_{i\in\Delta}2^{-i} d_i$ and replace $2^{-h}V$
by the complementary sum. The row subtracted inside parentheses is
now $\frac32\sum_{i\in\Delta}2^{-i}a_{n+i-j}$, using the alignment
$K+n+i=T+(n+i-j)$.
The right side becomes
$$
          (1-x/2)U+(1+x)\sum_{i\ge1,\ i\notin\Delta}2^{-i}d_i+o(1).
$$
Since $U\le1/2$, this is nonnegative up to $o(1)$ and at most
$3B^{\setminus\Delta}+o(1)$. The corresponding lower bound follows
as in (9). For the upper bound use (5) again. Forcing each early
$d(n+i)$ small at disjoint blocks of fixed larger primes can only
hit ending shifts in $\Delta$, since $K\equiv-j$ modulo all of them.
Here we take $r>j+h$ and the larger primes above $2r+2h$ as before.
Maximize the complementary sum at the smaller primes. This proves (12).

The losses are strictly positive and have an elementary scale
$$
        \frac{2^{-j}}{\ln(2+j)}\ll B-B^{\setminus\Delta}
                              \le 2^{1-j}.
$$
For the lower bound take any assignment arbitrarily close to the
deleted supremum and move all primes $p>2j+10$ to class zero.
On the retained shifts the total loss is at most $2^{-2j-10}$.
The reinstated shift $j$ contributes at least
$2^{-j}\prod_{p\le2j+10}(1-1/p)$. This exceeds the loss for every
$j\ge2$ even using the telescoping lower bound $1/(2j+10)$ for the
product, and Mertens' product estimate gives the stated order
from below. Thus rationality forces an infinite set of distinct
departures from the baseline near $T$, tending back to it as
$j\to\infty$ after $T\to\infty$.
