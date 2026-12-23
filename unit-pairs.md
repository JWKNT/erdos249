# Unit coefficients below the logarithmic precision

Write $S=\sum_{n\ge1}\varphi(n)2^{-n}$, $a_n=\varphi(n)/2$ for
$n\ge3$, $s_e=\sum_{u\ge1}2^{-u}a_{e+u}$ and
$$
 A_m(e)=\sum_{v=0}^{m-1}2^v a_{e-v}\pmod {2^m},\qquad
 E_m(e,f)=\left\|\frac{A_m(e)-A_m(f)}{2^m}-\frac12\right\|.
$$
Here $\|x\|$ is distance to the nearest integer.

**Theorem.** Fix $0<\eta<1$, an integer $F\ge1$ and an integer
$d\ge2$. Put $\ell=\lceil\log_2 X\rceil$,
$k=\lfloor c\sqrt{\ln X}\rfloor$ for a sufficiently small
$c=c(\eta,d)>0$. If $S$ is irrational, at unbounded integer
scales $X$ there exist $m,e,f$ with
$$
 \begin{gathered}
  \ell-16k\le m\le\ell-k,\qquad
  e,f\in[2.4X,2.7X],\quad 0<|e-f|\le X^\eta,\quad F\mid e-f,\\
       |s_e-s_f|\le 2^{m-3k},\qquad E_m(e,f)\le 2^{-d}.        \tag{1}
 \end{gathered}
$$
There are $\gg X/\ln X$ depths $K\in[X,1.05X]$ with $e-K$ prime
$3\bmod4$ and $a_{f-K}$ even. These positions are legal in
$[K+3,2K+2]$, the coefficients are **exactly** $+1,-1$, the
current pairing is odd, and $W_K(e-K)\equiv A_m(e)\bmod 2^m$
with the same identity at $f$.

Conversely, if (1) holds at unbounded scales for arbitrarily
large fixed $d$, then $S$ is irrational. Indeed if $S$ has odd
denominator part $q$, the [tail identity](prescribed-pair.md#1-the-digit-at-a-position)
gives
$$
               q E_m(e,f)\ge 1/2-q|s_e-s_f|/2^m
$$
eventually. Choose $d$ with $q2^{-d}<1/4$. The first condition
on the tails in (1) can be replaced by the alternative test
that their first $25k$ terms differ by at most $2^{m-3k}$.
The omitted tails cost $O(X2^{-25k})$ and the proof below has
slack in this bound.

Thus a modulus smaller than $X$ by a factor $\exp(\Omega_d(\sqrt{\ln X}))$
suffices for any **fixed** requested accuracy. The saving constant
can shrink with $d$. For example one may instead use the band
$$
 \ell-\lceil\sqrt{\ln X}\rceil\le m\le
              \ell-\left\lfloor\sqrt{\ln X}/\ln\ln X\right\rfloor
$$
and require both $E_m$ and $|s_e-s_f|/2^m$ to tend to zero along
a sequence. This is equivalent to irrationality by diagonalization,
taking $c\le1/32$. One may take $F$ to be any fixed primorial.
The proof does not give an exact midpoint or an unconditional hit.

## 1. What a failed midpoint search would determine

Let $b_t=\lfloor2^t S\rfloor\bmod2$,
$N=\lfloor X^\eta/4\rfloor$ and $a_0=\lfloor2.5X\rfloor$.
By [overlap of successive scales](matched-gaps.md#1-the-residue-to-keep-in-the-word-search),
irrationality gives unbounded integer scales with no period
$\le N/4$ on $[a_0,a_0+N-1]$. Take such scales. Work with digit
indices in $I=[a_0,a_0+3N]$ and put
$$
 V_n=2s_n/n,\quad \rho=2^{-20k},\quad m_0=\ell-16k.
$$
Assume for contradiction along an unbounded subsequence that no
pair as in (1) exists. The parity statement imposes no extra
restriction by [the two-position sieve](pair-split.md#4-obtaining-the-odd-pairing)
applied on the stated depth interval.

For any integer $M\in[m_0,\ell-2k]$ suppose $i,j\in I$ satisfy
$$
 i\equiv j\bmod F,\quad |V_{i+M}-V_{j+M}|\le\rho,\quad
       (b_{i+1},\ldots,b_{i+d})=(b_{j+1},\ldots,b_{j+d}).
$$
Then the **preceding $k$ digits including the current digit** agree,
$$
          (b_{i-k+1},\ldots,b_i)=(b_{j-k+1},\ldots,b_j).       \tag{2}
$$
For otherwise let $0\le u<k$ be the first disagreement scanning
backwards. At $m=M+u$, the same endpoints $e=i+M$, $f=j+M$
have opposite digits at $e-m,f-m$ and the next $d$ digits equal.
Thus $2^{e-m-1}S$ and $2^{f-m-1}S$ differ from being antipodal
modulo one by at most $2^{-d-1}$. The tails differ by
$O(X\rho+X^\eta)=O(2^{m-4k})$ using $s_n=nV_n/2$ and $V_n\le 1+2/n$.
Hence by the tail identity
$$
             E_m(e,f)\le 2^{-d-1}+O(2^{-4k})\le 2^{-d},
$$
a contradiction. This implication uses only failure of (1).

## 2. A finite list with two kinds of words

Use $n=j+m_0$, where $j$ ranges over $[a_0+2N,a_0+5N/2]$.
Take $v$ with $g_{F,0}(v)>0$ in the
[notation for limiting densities](offset-tails.md).
Restrict to $n\equiv0\bmod F$ and $|V_n-v|<\rho/4$.
By (2) with $M=m_0$, the length $k$ words ending at all
such $j$ belong to a list of at most $2^d$ possibilities,
one per choice of the next $d$ digits. The list is nonempty
for large scales by [the local lower bound](offset-tails.md#1-the-two-estimates)
with no extra offsets.

Index the words by relative positions $-k+1,\ldots,0$.
Pass to a subsequence with list size fixed, ordering the words
lexicographically. For each slot consider the least period on
its central interval $[-3k/4,-k/4]$, rounding all intervals to
the integers inside. Pass to a further subsequence where each
least period is either fixed or tends to infinity. The words
themselves may depend on $X$.

For the slots of fixed period $p$ take
$q=\operatorname{lcm}(F,\text{all these }p)$, using $F$ alone
if necessary. This is fixed on the subsequence. There exists a
class $a\bmod q$ with $a\equiv0\bmod F$ and $g_{q,a}(v)>0$.
Indeed $g_{F,0}$ is the average of the continuous densities for
these classes by conditioning on the additional prime residues.
From now on choose $n\equiv a\bmod q$. Drop any fixed-period
slot that no longer occurs and pass to a subsequence with the
set of retained slots fixed.

## 3. Excluding every fixed period simultaneously

Let there be $r$ retained fixed-period slots. In slot $t$ of
period $p_t$, choose one occurrence ending at $j_t$ in the
refined class. Extend its central segment periodically in both
directions, writing the resulting sequence in absolute coordinates
as $w^{(t)}$. Because the initial interval $[a_0,a_0+N-1]$ has
no period $p_t$ for large $X$, there is a last disagreement
$i_t\ge a_0$ before this central segment. Thus
$$
 b_{i_t}\ne w^{(t)}_{i_t},\qquad
 b_{i_t+u}=w^{(t)}_{i_t+u}\quad(1\le u\le d).
$$
There are enough following digits since the central segment
alone has length tending to infinity.

Choose $h_t$ at random near $-9k/16$, inside $[-5k/8,-k/2]$,
in the class
$$
 h_t\equiv i_t+m_0-a\pmod {q_t},\qquad q_t=\operatorname{lcm}(F,p_t).
$$
Choose $m_t$ at random with $m_t-m_0$ in $[2k,10k]$.
Use independent uniform choices on subintervals of lengths
$\asymp_d k$ such that all $D_t=h_t+m_t-m_0$ are separated
from one another and zero by $\gg_d k$. For example space the
$r$ centers of $m_t-m_0$ evenly inside $[3k,9k]$ and use radii
$k/(100(r+1))$ for both choices.

For **any** current $j$ realizing slot $t$ in the refined class,
the digits at $j+h_t,\ldots,j+h_t+d$ agree with the periodic
extension at $i_t,\ldots,i_t+d$. This uses $j\equiv j_t\bmod p_t$
and $j+h_t\equiv i_t\bmod p_t$. Therefore the actual digits at
$j+h_t$ and $i_t$ disagree and the next $d$ agree. The two
indices are congruent modulo $F$. By (2), this slot is impossible
whenever
$$
             |V_{n+D_t}-V_{i_t+m_t}|<\rho/4 .
$$

Take $n$ uniformly in the refined progression without first
conditioning on its tail. Let $E$ require $|V_n-v|<\rho/4$
and **all** $r$ of these comparisons. The
[local lower bound](offset-tails.md#1-the-two-estimates)
with target indices $i_t$ gives
$$
                    \Pr(E)\gg\rho^{r+1}.                       \tag{3}
$$
All hypotheses hold with $C=14$ and some fixed $\gamma>0$
depending only on $d$. Choose $c$ at the outset sufficiently
small for all $0\le r\le2^d$. The estimate allows arbitrary
fixed moduli selected later. No fixed-period slot is possible
on $E$.

## 4. Excluding the slots of growing period

Set $M_*=m_0+12k$. Partition $[0,2)$ into intervals of length
$\rho$. For each bin collect every length $l=\lfloor7k/8\rfloor$
word ending at some $i\in I$ with $V_{i+M_*}$ in that bin.
By (2) a bin has at most $F2^d$ distinct such words since the
residue modulo $F$ and next $d$ digits determine even the last
$k$ digits. Write $\mathcal B(w)$ for the bins containing $w$.
Thus
$$
                \sum_w \rho|\mathcal B(w)|\le 2F2^d.            \tag{4}
$$

Fix one slot whose central least period $p$ tends to infinity.
Choose $h$ independently and uniformly on the integers in
$[-k/8,-k/16]$. Write $w_h$ for the length $l$ subword in this
slot ending at relative position $h$. It fits inside the slot
and contains the whole central interval. If two such words
coincide, their displacement is a period on the central interval.
Indeed for $h<h'$ the equality gives equality of letters at
$t,t+h'-h$ whenever both are in that interval. Consequently
each word occurs for at most $1+O(k/p)$ choices of $h$.
Equation (4) gives
$$
          \mathbb E_h\big[\rho|\mathcal B(w_h)|\big]
                         \ll_{F,d}1/k+1/p=o(1).
$$
If this slot is realized at $j$, **every** such $h$ gives
$V_{n+D_*}$ in a bin of $\mathcal B(w_h)$ for
$D_*=M_*-m_0+h=12k+h$. The offset is separated from the
others by at least $k$. The [extra observation bound](offset-tails.md#1-the-two-estimates)
therefore implies that the probability of $E$ together with
this slot is $o(\rho^{r+1})$.

There are at most $2^d$ slots. Their union must cover $E$ by
construction, yet its intersection with $E$ has probability
$o(\rho^{r+1})$, contradicting (3). This proves the theorem.

The use of several offsets is essential to this argument. The
interval for the first tail fixes a short list, and the independent
choices of offsets give a single event that excludes every
periodic option on the list. The last observation has enough
possible subwords to rule out all the remaining options.
