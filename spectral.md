# An odd-frequency obstruction to four columns at the quadratic modulus

Put
$$
   S=\sum_{n\ge1}2^{-n}\varphi(n),\qquad a_n=\varphi(n)/2\quad(n\ge3),
   \qquad m=\lfloor2\log_2 K\rfloor,\quad M=2^m.
$$
Consider endpoints $i$ with $9K/4<i<11K/4$ and write
$$
       A_i=\sum_{v=0}^{m-1}2^v a_{i-v},\qquad
       s_i=\sum_{j\ge1}2^{-j}a_{i+j},\qquad e(t)=\exp(2\pi\mathrm i t).
$$
We give a sufficient condition for an exact midpoint on four
distinct columns, two of each sign. The condition uses the
fourth moment of odd frequencies. We also give a measure estimate
for the phases where that condition can fail. It concerns a free
real parameter, and does **not** exclude the particular number $S$.

Set $L=\ln\ln K$ and
$$
 k=\left\lfloor 2L-50\sqrt{L\ln L}\right\rfloor,\quad
 D=2^k=(\ln K)^{2\ln2-o(1)},\qquad N=M/D .
$$
Take $K$ sufficiently large throughout. Let $J$ be the set of
endpoints in that interval with
$$
              2^k\mid a_{i-v}\qquad(0\le v<k).
$$
Thus $D\mid A_i$, and $n=|J|=(1/2+o(1))K$ by
[the common two-power bound](pair-split.md#1-why-a-pair-always-exists),
using a proportional interval instead of the shorter interval
there. Equivalently apply
[the uniform shifted version](near-masks.md#3-the-two-power-saving-for-singletons)
with a proportional sample length. In particular $N=2^{m-k}$ is even.

Use only the finite sums
$$
   b_i=\sum_{j=1}^{\lceil 10\log_2 K\rceil} 2^{-j} a_{i+j}.
$$
Define
$$
 T_K(x)=\frac2N\sum_{\substack{1\le r<N\\r\ {\rm odd}}}
      \left|\sum_{i\in J}
          e\left(r 2^{i-m-1} x-r b_i/M\right)\right|^4 .    \tag{1}
$$

**Theorem.** There are absolute $c,c'>0$ such that the following hold.

* If $T_K(S)<cDK^2$, four distinct endpoints $i,j,u,v$ in $J$
  satisfy
  $$
                 A_i+A_j-A_u-A_v\equiv M/2\pmod M.            \tag{2}
  $$
  At $\gg K/\ln K$ nearby depths $K'$ the same signed endpoints
  give the midpoint at $2^{\lfloor2\log_2 K'\rfloor}=M$ with
  exactly one odd current entry. Thus $T_K(S)<cDK^2$ at unbounded
  $K$ would prove irrationality.
* For Lebesgue measure on $[0,1)$,
  $$
    \left|\{x:T_K(x)\ge c DK^2\}\right|
       \le \exp\left(-c'\frac{\sqrt K D^{1/4}}{\ln K}\right).
                                                               \tag{3}
  $$
  This estimate holds with arbitrary fixed phase shifts in (1),
  even depending on $i$ and $r$. The endpoint set can likewise be
  any fixed subset of the indicated interval.
* Consequently absence of (2) at all large $K$ would put $S\bmod1$
  in the intersection of exceptional sets (3) from some point on.
  Under rationality exactly this happens. The exceptional sets
  involve the actual arithmetic data in (1). Randomizing $x$
  does not randomize the totients.

## 1. The exact odd-frequency identity

For $i\in J$ take $B_i=A_i/D\bmod N$. Let $E_h$ count ordered
quadruples in $J$ with
$$
                   B_i+B_j-B_u-B_v=h\pmod N,
$$
allowing repeated indices. Write $E=E_0$. By Cauchy–Schwarz
on the $N$ sums, $E\ge n^4/N\gg DK^2$. Averaging the characters
over odd frequencies alone gives
$$
 \frac2N\sum_{r\ {\rm odd}\bmod N}
           \left|\sum_{i\in J} e(rB_i/N)\right|^4
                         =E-E_{N/2}.                       \tag{4}
$$

If (2) fails, $E_{N/2}\le6n\sqrt E$. To see this, put
$F(r)=\sum_{i\in J}e(rB_i/N)$ and average over **all** residues
$r\bmod N$. The count for a specified equality of opposite-sign
indices is at most $n\,\mathbb E_r|F(r)|^2\le n\sqrt E$ by
orthogonality and Cauchy–Schwarz. For equality of two same-sign
indices the bound is
$\mathbb E_r|F(2r)|\,|F(r)|^2\le n\sqrt E$.
There are six possible equalities. This handles repeated labels
as well as repeated indices, with no multiplicity hypothesis.
Since $n/\sqrt E\ll D^{-1/2}$, the right side of (4) is
$\ge E/2$ for large $K$ under failure.

By the tail recurrence
$$
         A_i=2^m s_{i-m}-s_i,
         \qquad s_{i-m}\equiv2^{i-m-1}S\pmod1.
$$
Thus (4) is (1) at $x=S$ with the full tails in place of $b_i$.
The truncation error is $O(K^{-9})$ in each tail by
$a_j\le j/2$ and a geometric sum. As $r/M\le1$, the effect on
each fourth power is $O(n^4 K^{-9})=o(1)$. This proves the
first implication with a sufficiently small absolute $c$.

For the current parity, vary $K'$ within $K/100$ of $K$ with
the same modulus. There is a consecutive interval of length
$\gg K$ since the endpoints of a real constant-modulus interval
have ratio $\sqrt2$. Each $i-K'$ lies in $[K'+3,2K'+2]$ for
large $K$, and the last $m$ terms of its weighted label give $A_i$
modulo $M$. Use the [fixed-support sieve](dilated-split.md#4-adjacent-depths-with-exactly-the-same-vector)
on the four distinct endpoints. It gives $\gg K/\ln K$ choices
with $i-K'$ prime congruent to three modulo four and all the
other current entries even. Under rationality even the midpoint
alone would contradict [the support lower bound](halfway.md#1-why-the-midpoint-is-special)
at large $K$.

## 2. Centering the fourth moment

Replace $-r b_i/M$ by arbitrary fixed phases $\theta_{i,r}$.
Write $d_i=i-m-1$, distinct nonnegative integers in an interval
of length at most $K$. Expanding the fourth power in (1), one
term has frequency
$$
               r\left(2^{d_i}+2^{d_j}-2^{d_u}-2^{d_v}\right).
$$
The constant terms require identical unordered pairs, by the
uniqueness of binary expansion, including when one pair consists
of a repeated term. Their phases cancel. Thus
$$
                     \int_0^1 T_K(x)\,dx=2n^2-n .
$$
Put $T=T_K-(2n^2-n)$. In $T$ every signed sum in parentheses
is nonzero. For an even integer $h$ with $2\le h\le K$, expand
$\int T^h$. With $\epsilon=(1,1,-1,-1)$, the only contributions
come from
$$
   \sum_{j=1}^h r_j\sum_{v=1}^4\epsilon_v 2^{d_{jv}}=0,
       \qquad \sum_{v=1}^4\epsilon_v 2^{d_{jv}}\ne0
                         \quad(1\le j\le h),                \tag{5}
$$
where every $r_j$ is odd in $[1,N)$ and every $d_{jv}$ belongs
to the exponent set. We bound their number, allowing unit
complex factors of either phase and including the normalization
$(2/N)^h$.

## 3. Counting by separated groups of exponents

Take $P=\lceil\log_2(8hN)\rceil$. Sort the $4h$ exponents with
their labeled occurrences. Break them into groups at every
consecutive gap larger than $P$. The signed sum in (5) vanishes
within each group. In fact at such a gap with smaller endpoint $d$
the terms at or below $d$ have total magnitude at most
$4hN2^d$, less than the power of two dividing every higher term.
The lower sum must vanish, and subtraction proves the assertion.
In particular each group contains at least two occurrences.

For the group $G$ and block $j$ put
$$
           C_{Gj}=\sum_{v:(j,v)\in G}\epsilon_v 2^{d_{jv}}.
$$
Call a row active if some entry is nonzero. Let $a$ and $b$
count the active and inactive rows respectively, and let
$\rho$ be the rational rank of $C$. Then
$$
       a+b\le2h,\qquad b\le h,\qquad a\le4\rho.              \tag{6}
$$
Indeed each inactive row uses at least two terms of some block
$j$, and no block can meet two inactive rows, since otherwise
its four terms would sum to zero. Moreover within an inactive
row a block that occurs uses either two or three terms. A
vanishing signed sum of two powers has equal exponents, and in
a vanishing signed sum of three powers the two of like sign have
equal exponents. Thus for **each inactive row** one may mark a
pair of equal exponents in one block, using a different block
for each row. For the last inequality in (6), any $\rho$ basis
columns of $C$ together cover all the active rows and each column
meets at most four rows.

For fixed $a,b$, the number of possible labeled exponents in
(5) is bounded by
$$
                 C_0^h K^{a+b}(C_0 hP)^{4h-a-2b}             \tag{7}
$$
with an absolute $C_0$. First mark the equal pairs just described,
choosing a subset of the $h$ blocks and a pair in each. Also
mark a single occurrence per active group, by choosing a subset
of the $4h$ positions. These choices cost $O(1)^h$. Give each
single mark and each marked pair its exponent, at cost at most
$K^{a+b}$. The positions of any one group are connected by edges
of exponent difference at most $P$ by construction. Root a tree
on them at a mark, taking the equal pair together as one vertex
when present. For each of the $4h-a-2b$ unmarked occurrences,
record its parent among at most $4h$ positions and the signed
difference of exponents, at most $2P+1$ possibilities. This
recovers all exponents and overcounts harmlessly.

For each fixed choice of exponents, (5) implies $Cr=0$, leaving
at most $N^{h-\rho}$ choices for the frequencies by solving for
$\rho$ pivot variables. Set $j_*=4h-a-2b\ge h$. After dividing
(7) and the frequency cost by the scale $(DK^2)^h$, the factor
involving $K,D,N$ is bounded by
$$
 \begin{aligned}
    K^{a+b-2h}D^{-h}N^{-\rho}
      &\le 2^h K^{-j_*/2}D^{-j_*/4}
            \left(\frac D{K^2}\right)^{\rho-a/4}D^{-b/2}\\
      &\le 2^h(\sqrt K D^{1/4})^{-j_*}.
 \end{aligned}
$$
Here $N>K^2/(2D)$ and (6) were used. The same estimate is
uniform over all choices of exponents in (7).

## 4. The exceptional measure

The threshold $cDK^2$ exceeds twice the mean eventually. Apply
Markov's inequality to the even moment of $T$, summing over
$a,b$. The $O(h^2)$ possibilities and all factors exponential
in $h$ can be absorbed into the absolute constant $C_1$ since
$j_*\ge h$. This gives
$$
    |\{x:T_K(x)\ge cDK^2\}|
      \le \max_{h\le j\le4h}
                  \left(\frac{C_1 hP}{\sqrt K D^{1/4}}\right)^j .
$$
Choosing the largest even integer
$h\le c_1\sqrt K D^{1/4}/\ln K$ with a sufficiently small
absolute $c_1>0$ proves (3) since $P=O(\ln K)$.

## 5. A finite word obstruction and a single frequency

Take $i_0,i_1$ the smallest and largest indices of the original
endpoint interval, before restricting to $J$, and set
$$
       d_0=i_0-m-1,\qquad B=i_1+\lceil4\log_2 K\rceil-d_0 .
$$
Failure of (2) forces the $B$ binary digits of $S$ beginning at
fractional digit $d_0+1$ into a list of at most
$$
                2^B\exp(-c_2\sqrt K D^{1/4}/\ln K)
$$
words, with $c_2>0$ absolute. In fact (1) depends only on
$\{2^{d_0}x\}$. On any dyadic interval of length $2^{-B}$
for this variable, the oscillation of (1) is
$O(K^4 N 2^{i_1-i_0}2^{-B})=O(1)$ by differentiating.
Thus any word meeting the test $T_K(x)\ge cDK^2$ satisfies
the threshold $cDK^2/2$ throughout its interval for large $K$.
Use (3) for this smaller absolute constant. The list can,
for instance, use the left endpoint of each dyadic interval
at threshold $cDK^2/2$, bounding this enlarged list by (3)
with threshold $cDK^2/4$. We take terminating expansions for
dyadic rationals.

There is also a direct single-frequency consequence. With $F$
as in Section 1 let $P$ count ordered equal-label pairs in $J$.
Parseval gives $P=\mathbb E_r |F(r)|^2$ over all residues. Thus
$E\ge P^2$ and in the absence of (2)
$$
    \max_{r\ {\rm odd}}|F(r)|^2
       \ge \frac{E}{4P}\ge\frac14
                     \max\left(P,\frac{n^4}{NP}\right).
$$
In particular some odd frequency has magnitude
$\gg \sqrt K D^{1/4}$, increasing to $\gg \sqrt{KD}$
if $P=O(K)$. The fourth-moment test avoids imposing such a
bound on repeated labels.

## 6. Many disjoint witnesses from one small fourth moment

In fact, when $T_K(S)<cDK^2$ with the constant in the theorem
chosen sufficiently small, (2) holds for $\gg DK^2$ distinct
signed endpoint sets. One can take a subfamily of
$\gg\sqrt K D^{1/4}$ with pairwise disjoint supports.

Indeed (4) and the truncation estimate give
$E-E_{N/2}\le E/4$ since $E\gg DK^2$. Removing repeated indices
costs at most $6n\sqrt E=o(E)$, so at least $E/2$ ordered
solutions remain. Each signed set accounts for at most four
orderings. In any one of the four slots a fixed endpoint belongs
to at most
$$
          \mathbb E_{r\bmod N}|F(r)|^3\le E^{3/4}
$$
ordered solutions, by orthogonality and Hölder's inequality.
Greedily choose a solution and discard all solutions meeting
its four endpoints. Each choice discards at most $16E^{3/4}$
solutions, giving $\gg E^{1/4}\gg\sqrt K D^{1/4}$ disjoint
supports.

The parity count of Section 1 uses the same interval of depths
for every support. Summing that count over the disjoint
subfamily shows there is a **single** nearby depth $K'$ with
$\gg \sqrt K D^{1/4}/\ln K$ disjoint witnesses, each having
exactly one odd current entry.
