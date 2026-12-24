# Predicting disjoint blocks by following repeated labels

Write $L=\ln X$, $B=\ln L$, $a_i=\varphi(i)/2$ and
$$
 s_i=\sum_{j\ge1}2^{-j}a_{i+j},\quad
 A_t(i)=\sum_{j=0}^{t-1}2^j a_{i-j}\pmod{2^t},\quad
 C_h(i)=\sum_{j=0}^{h-1}2^j a_{i-j}=2^h s_{i-h}-s_i .
$$
This note gives an exact test of irrationality using a sparse
sample of half-totients to predict the rest in blocks. It also
gives a way to extract a two-position midpoint from **any**
wrong prediction at the same scale. The test is open.

## 1. Statement

Take the following parameters. As in the
[rare endpoint estimate](rare-pairs.md), $\Phi$ is the standard
normal distribution function.
$$
 \begin{aligned}
 \kappa&=-\sqrt6\int_0^\infty\ln\Phi(t)\,dt=1.16972\ldots,\\
 k&=\lfloor 2B\rfloor,\qquad r=\lceil\log_2(XB)\rceil,\qquad
 D=\lceil L^{1+2\ln2}\rceil,\\
 H&=\lceil X2^{-2B}\exp(\kappa\sqrt B) B^{30}\rceil .
 \end{aligned}
$$
For each sufficiently large integer $X$ choose any $k\le b\le r$.
A deterministic procedure reads at most $H$ half-totients in
$[2.4X,2.7X]$. It leaves disjoint blocks of exactly $D$ consecutive
unread indices covering all but $O(H)$ indices of $[2.45X,2.65X]$.
For **every** block it gives a rational prediction for its
integer sum $C_D$. Each of the predictions uses the same table
of transitions. No query reads even one entry in the predicted
blocks.

* If $S=\sum_{i\ge1}2^{-i}\varphi(i)$ is rational, eventually
  every prediction is exact.
* If $S$ is irrational, at unbounded scales some prediction
  is wrong, for **every** allowed $b$ there.
* At any large scale, a single failure gives two distinct
  endpoints $e,f$ visited by the procedure with
  $$
  \begin{gathered}
     b<m\le 4H,\qquad
     A_m(e)-A_m(f)\equiv 2^{m-1}\pmod{2^m},\\
     |s_e-s_f|\le 2^{b+1}/B,\qquad
              |s_e-s_f|/2^m\le1/B.
  \end{gathered}                                                  \tag{1}
  $$
  For $b=k$ the absolute error is below $L^{2\ln2}/B$.
  Taking $b=r$ uses only backward labels.

As in the [two-position sieve](pair-split.md#4-obtaining-the-odd-pairing),
(1) admits $\gg X/L$ depths $K\in[X,1.05X]$ with current pairing
$a_{e-K}-a_{f-K}$ odd, using coefficients $+1,-1$.
The sparse count concerns the prediction stage. Checking
all answers against the actual sums reads the omitted data.

## 2. How to jump over a block

Start at $n=\lfloor2.65X\rfloor$ and visit indices in decreasing
order. Each visit has a key. An index $i$ with $A_k(i)\ne0$
gets a private key that cannot repeat. Otherwise use

* the label $A_b(i)$, and
* if $b<r$, the bin of the first $F=r-b+5$ terms of $s_i$
  in half-open intervals of width $2^{b-1}/B$.

For $b=r$ put $F=0$ and omit the second part.
For $b<r$ the tail omitted is at most
$2^{-F}(i+F+2)/2<2^{b-2}/B$. Equal keys thus give a real
difference below $2^b/B$. For $b=r$ use the elementary bound
$2X$ instead. In either case the number of possible nonprivate
keys is $O(XB/2^k)$, by multiplying the numbers of labels and bins.

Let $G$ be as in Section 3, with $G=L^{o(1)}$. Set
$P=\max(b,G+k)$. At every visit read the $P$ entries ending
at $i$ and the $F$ entries immediately after it, reusing
previous reads. Use the following two rules.

1. At a **new** key take the smallest $1\le h\le G$ with
   $A_k(i-h)=0$, or $h=1$ if none exists. Move to $j=i-h$
   and put the following equation into the table, where
   $v(i)$ denotes the key.
   $$
             Y_{v(i)}=C_h(i)+2^hY_{v(j)} .                      \tag{2}
   $$
2. At an **old** key stop if $i\le 2.45X$. Otherwise jump to
   $j=i-P-D-F$. Between the $P$ entries ending at $i$ and the
   $F$ entries after $j$ lie exactly $D$ entries, from
   $j+F+1$ to $i-P$. Leave them unread.

After stopping, each key has one equation (2). Following
the arrows from a key leads to a directed cycle, possibly a
self-loop. If the shifts around it sum to $u$, substitution
gives $Y=C+2^uY$ at a cycle key, for a known integer $C$.
Thus all $Y$ are uniquely defined rationals with odd denominators.
They are estimates of $-s_i$. At each jump predict
$$
    \widehat C_D(i-P)=
       2^{-P}\left(Y_{v(i)}-2^{P+D+F}Y_{v(j)}
                -C_P(i)-2^{P+D} C_F(j+F)\right),                 \tag{3}
$$
with $C_0=0$. Formula (3) is just (2) for the whole jump
after removing its two known ends. Decisions and equations
use only the queried windows. Because they move monotonically
to the left, the omitted blocks stay unread.

## 3. How many entries are needed?

Take $G=k\lceil B^{18}\exp(\kappa\sqrt B)\rceil$.
The following strengthens a density bound to a bound on
the gaps. Except at $O(X/L^5)$ indices $i\in[2.4X,2.7X]$,
some $1\le h\le G$ has $A_k(i-h)=0$.

To prove this use the prime records of
[the rare endpoint calculation](rare-pairs.md#1-selecting-endpoints)
with its $L$ replaced by $B$. At a candidate endpoint $z$, use
$$
 T_j(z)=\sum_{\substack{\exp(B^2)<p\le X^{1/B^4}\\p\mid z-j}}
         \min(v_2(p-1),\lfloor\log_2 B\rfloor),\qquad 0\le j<k .
$$
Success means $T_j(z)\ge k+1-j$ for every $j$. The prime
factor formula for $\varphi$ gives $A_k(z)=0$ in that case.
In the independent Poisson model of that calculation success
has probability $\pi\ge B^{-15}\exp(-\kappa\sqrt B)$ by its
equation (4). Use $z=i-ku$, $1\le u\le N=\lceil12B/\pi\rceil$,
all within range. Their sets of $k$ shifts are disjoint.

For any subset of at most $t=2\lceil100B\rceil$ candidates,
the joint probability of their successes differs from the
independent model by $O(e^{-B^2/2})$, uniformly. To check
this, take $i$ uniform in the stated interval. There are
$s\le kt=O(B^2)$ shifts, distinct modulo every prime in the
records since $G+k<\exp(B^2)$. Use the
[whole-record comparison](rare-pairs.md#11-comparing-all-the-small-prime-records)
with these $s$ shifts and truncation order $U=\lceil10^5 B^3\rceil$.
The model mean number of hits is at most $2sB$. Its order-$U$
binomial moment times $2^U$ is at most $(4esB/U)^U$.
The total rounding cost, including this same factor, is
$$
        O\big(2^U(U+1)(sX^{1/B^4})^U/X\big)=X^{-1+o(1)}.
$$
Finally the change to independent Poisson counts costs
$O(s^2 e^{-B^2})$. This proves the claimed joint error.

Apply upper Bonferroni through even order $t$ to the number
of successful candidates. The probability of none is at most
$$
 (1-\pi)^N+\frac{(N\pi)^{t+1}}{(t+1)!}
           +O((N+1)^t e^{-B^2/2})\ll e^{-5B}.
$$
Indeed $12B\le N\pi\le12B+1$ and $t\ln(N+1)=O(B^{3/2})$.
This proves the gap estimate without requiring independence
over the entire list of candidates simultaneously.

There are $O(X/D)$ jumps. A private key can only occur at
the start, immediately after a jump, or immediately after
one of the exceptional indices in the gap estimate. Thus the
sum $T$ of the shifts at **new** keys satisfies
$$
            T\ll G(XB/2^k+X/D+X/L^5)=o(H).
$$
This bound also applies to any initial segment still in
$[2.4X,2.7X]$. Hence once we pass $2.45X$ we must stop
within an overshoot at most $P+D+F+T=o(X)$. This verifies
the range used in the proof, including the reading windows.
Each new-key move reads only $h$ fresh entries by overlap.
Thus the total number of entries read is
$$
         \le T+O((P+F)(1+X/D))=o(H),
$$
since $P+F=O(L)$. This proves the coverage assertion as well,
as each interval between visits consists entirely of read
positions except for the specified blocks.

## 4. A failed prediction gives a two-position certificate

Consider one jump from $i$ to $j$ with $g=i-j=P+D+F$ and
form the rational discrepancy
$$
             Z=Y_{v(i)}-C_g(i)-2^gY_{v(j)} .
$$
It is nonzero exactly when (3) is wrong. It has odd
denominator. For $Z\ne0$ put $t=1+v_2(Z)$. This is a
computable upper bound on the precision needed for (1).
In fact
$$
                   t\le 2T+g+\log_2 X+O(1)<4H.                 \tag{4}
$$
To see this, follow arrows from a key through a path of total
shift $a$ leading to a cycle of total shift $u$, with $a+u\le T$.
Any concatenation of total shift $l$ has integer term between
zero and $2X(2^l-1)$ since each half-totient is below $2X$.
So $Y$ has denominator at most $2^u-1$ and absolute numerator
$O(X2^{a+u})$. Clear the two odd denominators in $Z$ to get
(4).

Reduce all odd-denominator rationals modulo powers of two.
At least one of $i,j$ must have
$$
                  A_t(x)\ne Y_{v(x)}\pmod{2^t}.
$$
Indeed if both agreed, the exact recurrence for the labels
would give $2^t\mid Z$. At any such visit $x$ compare it with
the first occurrence $x'$ of its key. If their labels disagree
at $t$, take the first bit of disagreement. Otherwise $x'$
also disagrees with the table value. Its stored transition (2)
of shift $h$ forces $t>h$ and a discrepancy at precision $t-h$
at the next visit $x'-h$. Iterate. Precision drops at every
continuation, so a pair of different labels in one key must be
found. All keys have constant $A_b$. This proves (1) and
gives an extraction algorithm. In particular any nonintegral
prediction in (3) guarantees a failure before checking the
block itself.

If $S$ has odd denominator part $q$, then $q s_i$ is eventually
integral since $s_i\equiv2^{i-1}S\bmod1$. Two occurrences of
a key have $q(s_i-s_j)\equiv0\bmod2^b$ by the tail identity.
Its magnitude is below $2^b$ for large $X$ by the key bounds,
so the tails agree. Taking $Y_{v(i)}=-s_i$ now solves every
equation (2) and makes every prediction exact.

## 5. Why irrationality forces errors

Suppose $S$ is irrational. At unbounded integer scales all
labels at precision $3H$ on $[n-H,n]$ are different. Here is
the [moving-denominator argument](pair-split.md#3-simultaneous-separation-at-unbounded-scales)
for these parameters. Set $x=2^{n-4H-1}S$ and $N=2^H$.
At unbounded scales,
$$
             \|u x\|_{\mathbb R/\mathbb Z}\ge1/(100N)
                              \qquad(1\le u<N).                 \tag{5}
$$
Otherwise choose violating fractions $p/u$ at every late scale.
At the next scale $H$ changes by zero or one, since the
unrounded expression is eventually increasing with derivative
$o(1)$. Thus $N'/N\le2$ and $x'=a x/c$ for integers
$1\le a\le8$, $1\le c\le4$ since $n$ increases by two or three.
The integer $apu'-cp'u$ has absolute value below
$(8\cdot2+4)/100<1$. Therefore $p/(2^{n-4H-1}u)$ is eventually
constant and tends to $S$, a contradiction. At (5) subtract
the two identities
$$
        A_{3H}(i)\equiv
               2^{3H}2^{i-(n-H)}x-s_i\pmod{2^{3H}} .
$$
The difference of two distinct powers of two in this interval
has absolute value in $[1,N)$. The resulting distance is at
least $2^{3H}/(100N)-2X>0$, proving separation.

Before the first jump there is a repeated key among visits
in $[n-H,n]$ since $T=o(H)$. If all predictions were exact,
then equations (2) and the exact recurrences at the jumps
would hold along the entire sequence of visits. Substituting
down to the final visit would give
$$
                    Y_{v(i)}\equiv A_{3H}(i)\pmod{2^{3H}}
$$
at every visit in $[n-H,n]$, as the final visit is over
$3H$ further left. The repeated key contradicts separation.
In fact at least one error must occur among the jumps whose
upper endpoints are in $[n-4H,n]$, since one can stop
substitution just after crossing its lower endpoint.

The test turns a real or modular near match into a prediction
about a disjoint unseen interval. It does not exclude exact
agreement for all large scales.

## 6. Building the translated walk and testing a common denominator

There is an explicit [translated loop](translated-loops.md#1-a-loop-test-using-only-the-forward-shifts)
behind each jump discrepancy. It uses only original pairs with
equal keys, and every shift is at most $g+2T$.
For the jump from $i$ to $j$ let $u,v$ be the total cycle
shifts reached from the two keys, respectively. The loop has
integer defect
$$
                  \Delta=(2^u-1)(2^v-1)Z .                      \tag{6}
$$
This keeps the exact valuation $v_2(Z)$ even if the same
cycle is used twice. The factors in (6) record the two cycle lengths, regardless
of cancellation in either table value.

For an open walk charge an edge $x+t\to y+t$ the real quantity
$2^t(s_x-s_y)$. Translating a walk by $h$ multiplies this cost
by $2^h$. On a closed walk the cost is the integer defect by
telescoping. Put $R_x=s_x+Y_{v(x)}$, so $Z=R_i-2^g R_j$.

Starting at $x=i$ with shift $t=0$, move along the edge
$x+t\to x'+t$ where $x'$ is the first occurrence of its key.
Skip identity edges. If the stored transition has shift $h$,
continue with $x=x'-h$ and $t=t+h$. This starts precisely at
the previous vertex. By (2), $R_{x'}=2^hR_{x'-h}$, so the
cost through any stage telescopes to $R_i-2^t R_x$.
Follow the path to the first key on the cycle, at some
index $z$ and shift $a$, and then once around the cycle.
At shift $a+u$ use a final equal-key edge to $z+a+u$ if
necessary. Now retrace the part before the cycle in reverse,
translated by $u$. This gives a walk $i\to i+u$ with cost
$(1-2^u)R_i$ and maximum shift $a+u\le T$. Construct a
walk $j\to j+v$ similarly and translate it by $g$ so it
starts at $i$. Traverse the rectangle
$$
               i,\quad i+u,\quad i+u+v,\quad i+v,\quad i
$$
using these walks and their translates. Adding the costs gives
(6). The walks may share as many edges as needed.

**Test using only the observed data.** Let $d_0$ be the gcd
of the positive distances between repeated occurrences of
the same key, taken over all keys. If every prediction is
integral, all table values have one common reduced denominator
$q_*$ and
$$
                         q_*\mid 2^{d_0}-1.                    \tag{7}
$$
Indeed at every move from $x$ to $y$, new or old,
$Y_{v(x)}\equiv 2^{x-y}Y_{v(y)}\pmod1$ by (2) or (3).
Multiplication by two preserves odd denominators. Repeating a
key after distance $h$ forces $q_*\mid 2^h-1$, giving (7).
In particular when $d_0=1$ a single nonintegral table value
guarantees a wrong prediction. The criterion uses no entries
from any hidden block. It suffices for a split, with no
claim of necessity for the short windows.

### Removing a forced common factor

The rectangle in (6) can lose a factor of three even when
another walk using the same paths detects a nonzero sum modulo
three. In fact put
$$
    d=\gcd(u,v),\qquad
    J_*=\frac{(2^u-1)(2^v-1)}{2^d-1}
        =\operatorname{lcm}(2^u-1,2^v-1).
$$
There is a closed walk with defect
$$
                        \Delta_*=J_* Z .                        \tag{8}
$$
The shift cap is still $g+2T$. To construct it, begin at
$i+t$ with $t=0$. If $t<v$ traverse the first walk translated
by $t$, increasing $t$ by $u$. Otherwise traverse the second
walk backwards, translated from its base $j$ by $g+t-v$,
decreasing $t$ by $v$. Stop at the first return to zero.

Indeed this is addition of $u$ modulo $u+v$, visiting each
multiple of $d$ in $[0,u+v)$ once. The first walk starts at
each multiple of $d$ below $v$, relative to $i$. The reverse
walk ends at each such multiple below $u$. Thus the total cost is
$$
 (1-2^u)R_i\frac{2^v-1}{2^d-1}
       -(1-2^v)2^g R_j\frac{2^u-1}{2^d-1}=-J_*Z .
$$
Reverse the entire walk for (8). Each constituent walk has
internal shift at most $T$ and is moved forward by at most
$g+T$. Both $J_*Y_{v(i)}$ and $J_*Y_{v(j)}$ are integers.

If $3\mid J_*$, the residue
$$
            \Delta_*\equiv J_*Y_{v(i)}-2^g J_*Y_{v(j)}
                                      \pmod3                     \tag{9}
$$
is determined **before** testing the hidden block. The jump's
contribution drops out. This works just as well with any odd
prime dividing $J_*$. When both cycle lengths are even the
rectangle in (6) always has zero sum modulo three, since
$3\mid2^d-1$. Formula (9) is useful precisely because (8)
is an actual translated walk after the division.

For instance suppose the table has just one cycle, its shift
$u$ is even, and the cycle constant $C$ in Section 2 is
nonzero modulo three. Every $(2^u-1)Y$ is then nonzero
modulo three by (2). If every jump passed the zero test (9),
these nonzero residues would propagate by doubling along
the whole visited list. Every key repetition would have even
gap. Hence one odd gap suffices here to force a nonzero
walk modulo three. We do not know that this combination of
conditions occurs at unbounded scales.

## 7. Detecting an error from the prediction alone

There is a stronger conclusion when a prediction has **even
denominator** after reduction. In that case (3) gives
$$
       v_2(Z)=P+v_2(\widehat C_D(i-P))<P
$$
since the actual $C_D$ is an integer. Thus the extraction in
Section 4 works with $t\le P$ known before seeing the block.
It uses only labels ending at visited positions, each covered
by the $P$ past entries already read. Verification of the current
odd pairing can be performed separately.

One can ensure this stronger form of detection at unbounded
scales under irrationality by a variant of the **first jump**.
At its upper endpoint $i$ alone, increase the backward window
to $P'=3H$ and use jump length $P'+D+F$ and the corresponding
version of (3). Keep the keys unchanged. The same bounds apply
with $O(H)$ total readings. At the scales of (5), the first
repeated key links $i$ to some $i'>i$ and both lie in
$[n-H,n]$. The table equations on this first run give
$$
     Y_{v(i)}=Y_{v(i')}= C_{i'-i}(i')+2^{i'-i}Y_{v(i)} .
$$
Consequently
$$
 (1-2^{i'-i})(Y_{v(i)}-A_{3H}(i))
                  \equiv A_{3H}(i')-A_{3H}(i)\pmod{2^{3H}}.
$$
The right side is nonzero and the factor on the left is odd.
Therefore the first discrepancy has valuation below $P'$ and
its prediction has even denominator. The larger window simply
moves the separation test into the data already read. For the
original short windows we have no such necessity proof.

## 8. Finite check with short windows

The [experiment](experiments/adjacent/jump_predictions.py)
uses $X=2^j$ for $14\le j\le21$ with finite parameters
$B=2$, $k=3$, $r=j+1$, $G=9$ and $D=512$.
It tries $b=k,r$. These choices illustrate the procedure
and do not attempt to reach the asymptotic sieve regime.
The [table](experiments/adjacent/jump_predictions.tsv) records
the number of distinct entries read, hidden entries, jumps,
nonintegral predictions, even denominators, failures and
distinct extracted pairs within each run. It also records
the gcd in (7), whether any table denominator violates the
divisibility in (7), and three counts of nonzero residues modulo
three. The columns `mod3` and `reduced_mod3` use the rectangle
(6) and the shorter coefficient (8), respectively. The column
`blind_mod3` counts cases where (9) alone gives a nonzero
residue without reading the block.

All 16 runs had $d_0=1$ and a nonintegral table value.
The rectangle had nonzero defect modulo three in **928** cases.
Removing the forced common factor raised this to **1,250**,
of which **424** could be certified by (9) alone.
All **2,761** predictions were wrong. Of those, **2,760** were
already ruled out by nonintegrality. At $b=k$, **1,370 of
1,374** had even denominator. For $b=r=P$ the low backward
label forces the denominator to be odd. The only integral
prediction occurred at $j=20,b=21$ and failed on direct checking.

For example, at $j=21,b=3$ the procedure read 66,191 entries
and left 353,280 entries in 690 disjoint blocks. One failure
gave $e=5489461$, $f=5497805$, $m=11$ and $K=2097218$, with
$$
                 |s_e-s_f|/2^{11}<5.751\cdot 10^{-8}.
$$
The last five columns give the best normalized bound in the
run (`best_1e9`, rounded up in units of $10^{-9}$) and its certificate.

Run from `experiments/adjacent`.

```sh
python3 -B jump_predictions.py > /tmp/jump_predictions.tsv
cmp /tmp/jump_predictions.tsv jump_predictions.tsv
```

The program logs all prediction queries and checks that none
touches a predicted entry. It computes the three tests of
nonintegrality, even denominator and (9) before scoring.
It then checks both walk constructions by summing translated
half-totients modulo three, scores every prediction
by direct summation and verifies each failure's midpoint,
odd pairing and normalized bound, using 128 forward terms
with the explicit remainder bound from the
[cycle check](experiments/adjacent/check_unit_loops.py).
