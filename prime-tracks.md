# Recovering a block and its carries from interleaved prime dilations

Put $a_i=\varphi(i)/2$, $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$,
$S=\sum_{i\ge1}2^{-i}\varphi(i)$. Under rationality one can
recover almost every individual entry of a consecutive block
**and the exact tails at all its selected prime multiples**.
The observations on a prime track are just the intervening
values, omitting every multiple of its prime. There are no
backward or forward margins. The longest run read on any
track is $O(\sqrt{\ln X}\ln\ln X(\ln\ln\ln X)^2)$.
The total number of observations per individual entry recovered
is $(1+o(1))\log_2 X$.

The argument eliminates a sequence of common inputs to several
carry recurrences modulo powers of two. An odd common denominator
then gives exact real equations. It combines ideas from
[prime interpolation in double holes](double-holes.md#4-wider-holes-with-prime-dilations)
and [boundary block prediction](boundary-blocks.md).
For the integer targets, Section 5 compresses the observations
to $(1+o(1))\log_2 X$ **bits** per recovered entry.

## 1. Parameters and claim

Take large integer scales $X$ and set
$$
 \begin{aligned}
 Z&=\log_2 X, & b&=\ln Z, & w&=\ln b, & Q&=\lceil Z\rceil,\\
 D&=\lceil\sqrt Z\, b w^2\rceil,&
 H&=\lfloor\sqrt Z/w\rfloor,&
 m&=\lceil(1+1/w)Z/D\rceil,&
 L&=\lceil Z w/D\rceil .
 \end{aligned}
$$
In particular $m\to\infty$, $m=o(L)$ and $L=o(D)$.
Choose $m$ distinct primes $p\in[D,D+H]$, with $p_0$ the
smallest. There are $\sim H/\ln D\gg wm$ available by
the [prime number theorem with logarithmic saving](https://kskedlaya.org/ant/chapter-11.html),
since $D/H\asymp b w^3$.

For each $n\asymp X/D$ with $X/(2D)\le n\le2X/D$, omit
$y_i=a_{n+i}$, $0\le i<L$, except at the marked indices
$$
            \mathcal B=\{i:p\mid n+i\text{ for some selected }p\}.
$$
For each mark choose one witnessing prime $p$ and read just
$a_{(n+i)/p}$ below the base block. It gives $y_i$ by multiplying
by $p$ or $p-1$ according as $p^2$ does or does not divide $n+i$.
For each selected $p$ read the
intervening entries
$$
 a_{p(n+i-1)+j},\qquad 0\le i<L,\qquad 1\le j<p .             \tag{1}
$$
All prime tracks are disjoint from one another and from the
base block for large $X$, since $DL=o(n)$. No base entry is
queried directly.
No $a_{p(n+i)}$ is read. The number of marks is at most $m$,
because $p>L$. The number of observations is
$$
        |\mathcal B|+L\sum_p(p-1)=(1+o(1))L Z .
$$

A deterministic rule either rejects or outputs

* integers for every $y_i$ with $m-1\le i\le L-m$,
* rational numbers for all $s_{p(n+i)}$ with $m-2\le i\le L-m$.

There are $L-o(L)$ unmarked base targets. The assertion is
trial by trial. Data for different trials may overlap.
For almost all $n$ there is a choice of the primes with no marks.
Indeed fix a pool of $2m$ eligible primes. Each is excluded at
a fraction $O(L/D)$ of the starts by counting its $L$ forbidden classes,
so the proportion of starts losing more than $m$ primes is
$O(L/D)=o(1)$. This optional observation does not require a
mark-free choice in (2).

If $S$ is rational the rule eventually never rejects and every
entry and tail is exact. If $S$ is irrational then on unbounded
scales, for **every**
$$
 n=\lceil (X+1)/p_0\rceil-(m-2)+t,\qquad
                       0\le t\le\lfloor L/8\rfloor,             \tag{2}
$$
the rule rejects or gets at least one **unmarked integer** wrong.
Thus a failure on unbounded scales, counting rejections and
checking only integer targets, is equivalent to irrationality.
We have not forced such a failure for the actual totients.

## 2. Small weights for the common input

Write $B_p=2^p$ and $x_p=2^{p-D}$, so $B_p=2^D x_p$.
There are nonzero integer weights $u_p$ with
$$
 \sum_p u_p B_p^j=0\qquad(0\le j\le m-2),\qquad
                 \log_2\max_p|u_p|=O(H^2).                    \tag{3}
$$
In fact the Lagrange interpolation formula gives these moments
for the weights $1/\prod_{r\ne p}(x_p-x_r)$ by extracting
the leading coefficient of a polynomial of degree at most $m-2$.
A common multiple of all the denominators is
$$
         2^{mH}\prod_{j=1}^H(2^j-1)^2 .
$$
Each difference uses at most $H$ powers of two, and for fixed
$p$ each positive distance $|p-r|$ occurs at most twice.
This proves (3). Using the full Vandermonde determinant here
would cost much more.

Let $M=\prod_p(p-1)$. Then
$$
 \log_2 M=O(m\log D),\qquad
 H^2+m\log D+D+\log(mQ)=o(Z/w).
$$
In particular for $R=2^{D(m-1)}$ and
$A=3X M\sum_p |u_p|$ we have
$$
                        2 A Q^2<R                              \tag{4}
$$
eventually. Indeed $D(m-1)\ge Z+Z/w-D$.

## 3. The decoder

Use the nominal variables $T_{p,i}=M s_{p(n+i)}/(p-1)$ for
$-1\le i<L$. Define the integers
$$
 E_{p,i}=\frac M{p-1}\left(
   \sum_{j=1}^{p-1}2^{p-j}a_{p(n+i-1)+j}
           +1_{p\mid n+i} y_i\right) .
$$
These are observed, since the correction only uses marked
indices. Multiplicativity gives
$a_{p(n+i)}=(p-1+1_{p\mid n+i})y_i$.
Thus the true tails satisfy
$$
             T_{p,i}=B_p T_{p,i-1}-M y_i-E_{p,i}.               \tag{5}
$$

We look for the rational number $V_i=\sum_p u_p T_{p,i}$
for each $m-2\le i<L$. Iterating (5) for $m-1$ steps and
using (3) to cancel all the $y$ terms gives the rule
$$
 \begin{gathered}
 |V_i|\le A,\qquad V_i\text{ has odd denominator at most }Q,\\
 V_i\equiv -\sum_p u_p\sum_{j=0}^{m-2}B_p^j E_{p,i-j}
                          \pmod R .                            \tag{6}
 \end{gathered}
$$
Here congruences of rationals use inverses of odd denominators.
Clearing the denominators in a
difference of two answers gives an integer multiple of $R$ of
magnitude at most $2AQ^2<R$. Hence an answer is unique.
One can try all odd denominators through $Q$
and take the small representative after multiplication.
Reject if there is no answer.

If $S$ is rational with odd denominator part $q$, then
$q s_v$ is integral for all sufficiently large $v$, by
$s_v\equiv 2^{v-1}S\pmod1$. For large $X$ we have $q\le Q$,
and $|s_{p(n+i)}|\le 3X$ by $s_v\le(v+2)/2$.
Thus the true $V_i$ satisfy (6), since all initial terms
$B_p^{m-1}T_{p,i-(m-1)}$ vanish modulo $R$.

Now for each $m-2\le i\le L-m$ solve over the rationals for
the $m$ unknowns $T_{p,i}$ using
$$
 \sum_p u_p B_p^j T_{p,i}
      =V_{i+j}+\sum_p u_p\sum_{v=1}^j B_p^{j-v}E_{p,i+v},
                      \qquad 0\le j\le m-1 .                   \tag{7}
$$
These equations follow from (5) and (3), since $j-v\le m-2$.
The coefficient matrix is an invertible Vandermonde matrix
times a nonsingular diagonal matrix. In the rational case this
recovers all the indicated true tails after multiplying by
$(p-1)/M$.

Require each reconstructed tail to be in $[0,3X]$ with odd
denominator at most $Q$. Solve (5) for $y_i$ for
$m-1\le i\le L-m$ and require the answer to be a common
nonnegative integer across all tracks, equal to the observed
value at every mark in that range. Reject on any failure.
These final checks do not inspect an unmarked base entry.
They all succeed under rationality at every sufficiently large
scale.

## 4. The converse

On unbounded integer scales $X$, if $S$ is irrational we have
$$
 \|u2^X S\|_{\mathbb R/\mathbb Z}\ge 1/(16\cdot 2^J)
       \qquad(1\le u<2^J),\qquad J=\lfloor Zw/3\rfloor .       \tag{8}
$$
This is the [successive-scale determinant](pair-split.md#3-simultaneous-separation-at-unbounded-scales).
Indeed $J$ increases by zero or one eventually. If the
inequality failed at all large scales, let $u,v$ and $u',v'$
be multipliers and nearest integers on two consecutive scales.
Then $|2vu'-v'u|<(4+1)/16$, so the rational approximations
$v/(u2^X)$ would eventually be identical and tend to $S$.

At such a scale suppose a trial (2) is accepted with all
unmarked integer targets correct. By the final checks all the
inputs to (5) on $m-1\le i\le L-m$ are then correct.
The errors of the reconstructed tails at successive indices on
the $p_0$ track grow exactly by the factor $2^{p_0}$.
Consequently at $l=p_0(n+m-2)$ the predicted rational differs
from $s_l$ by at most
$$
                       6X 2^{-p_0(L-2m+2)}.
$$
Its denominator $q\le Q$ therefore gives
$$
 \|u2^X S\|\le 6QX 2^{-p_0(L-2m+2)},\qquad
                         u=q2^{l-1-X}.
$$
Here $0\le l-1-X\le p_0(1+L/8)$, so $1\le u<2^J$ since
$p_0 L=(1+o(1))Zw$. The upper bound is $o(2^{-J})$ by
$m=o(L)$ and $w\to\infty$. This contradicts (8), proving
the claimed converse.

## 5. One residue per prime

If the output requested is just the base integers, one may
compress all the observations to a total of
$(1+o(1))L\log_2 X$ **bits**. This is an input-size bound.
Forming the residues still uses the indicated observations.

Write $G_{p,i}=(p-1)E_{p,i}/M$, the unscaled integer in
parentheses in Section 3. Supply only
$$
         C_p=\sum_{i=0}^{L-1} B_p^{L-1-i}G_{p,i}
                             \pmod {B_p^L}                       \tag{9}
$$
for each $p$, and the smaller cofactor data for marks as before.
These use $L\sum_p p=(1+o(1))LZ$ bits and
$O(mZ)=o(LZ)$ further bits for the marks.

Take canonical base-$B_p$ digits $G'_{p,i}$ of the representative
in $[0,B_p^L)$, in order from most significant to least significant.
For the proof, the original entries and these digits are related by
$$
              G_{p,i}=G'_{p,i}+B_p c_{p,i-1}-c_{p,i}
                     \qquad(0\le i<L),                          \tag{10}
$$
where $c_{p,L-1}=0$ and all $c_{p,i}$ are integers between zero
and $6X$. Indeed divide $G_{p,i}+c_{p,i}$ by $B_p$ starting
from the right. The quotient is $c_{p,i-1}$, and the remainder
is $G'_{p,i}$. Since $G_{p,i}\le 3XB_p$ the bound follows
inductively. The leftmost quotient $c_{p,-1}$ may be nonzero.

Run the same decoder with $E'_{p,i}=MG'_{p,i}/(p-1)$.
Replace the allowed tail interval by $[-6X,3X]$ and
$A$ by $6XM\sum_p|u_p|$, still satisfying (4).
By (10) the exact recurrence (5) now holds for
$$
                 T'_{p,i}=\frac M{p-1}(s_{p(n+i)}-c_{p,i})
$$
with precisely the same $y_i$. Under rationality the adjusted
tails still have odd denominators at most $Q$, so every base
answer is exact. The decoder does not need the $c_{p,i}$.

If the trial is accepted and all base answers are correct, add
the true $c_{p,i}$ back to the reconstructed adjusted tails in
the proof of Section 4. The recurrence errors then propagate
as before and the denominators are unchanged. Replacing $6X$
in the approximation error there by $12X$ makes no difference.
This proves the same converse for the compressed input.
It gives a direct linear-algebra procedure with $O(L)$
unknown rational reconstructions in (6), each trying $Q$
denominators, without enumerating candidate base blocks.
