# One depth for all dyadic midpoints

Let $a_n=\varphi(n)/2$, $S=\sum_{n\ge1}2^{-n}\varphi(n)$,
and use $W_K$ and the allowed columns of the
[eleven-column test](eleven-test.md). Write $d=\lfloor2\log_2 K\rfloor$.
At precision $m$ seek a signed sum of distinct columns such that
$$
             \sum y_n a_n\text{ is odd},\qquad
             \sum y_nW_K(n)\equiv 2^{m-1}\pmod{2^m}.
$$

**Theorem.** The sum $S$ is irrational if and only if there
exist unbounded $K$ at which **every** $1\le m\le d$ admits
a solution using at most **13** columns and exactly one odd
current entry. The positions and signs may depend on $m$.
At the same depths **11** suffice for every
$2^m\le K\exp(c(\ln K)^{1/9})$ with an absolute $c>0$.

More precisely, under irrationality there are intervals of
$\gg X$ consecutive depths $K\asymp X$ at arbitrarily large
scales with the following properties.

* Every depth works with 14 in place of 13 and the same bound
  of 11 in the smaller range, requiring just odd pairing.
* All but $o(X)$ depths also allow exactly one odd entry in
  both of these bounds.
* A positive proportion of the depths give the stated
  13 and 11 with exactly one odd entry.

Consequently for **any** prescribed sequence of dyadic moduli
$M(K)\le K^2$ with $M(K)/K\to\infty$, the bound of 13 at that
sequence alone at unbounded depths is equivalent to irrationality.
One can replace 13 by 11 when the sequence lies in the smaller
range. The lower bound under rationality is
$M(K)/(q(3K+4))\to\infty$, with $q$ the odd denominator part,
by [the midpoint argument](halfway.md#1-why-the-midpoint-is-special).
This also proves the reverse implications.

## 1. Following the first hit

Assume irrationality. Use the initial pair $i,i+p$, scale $X$,
label $A_j(l)$, and varying precisions $l_t$ of
[the folded-pair argument](folded-pair.md#1-a-single-pair-and-a-decreasing-precision).
On unbounded scales we have a first success $t$ as we step down
from $i$ to $4H$, where $H=\lceil0.307X\rceil$. Let $d=l_t$,
$V_t=\min(X,t/2)$. Keep the interval of consecutive depths
$$
       0.998V_t\le K\le0.9995V_t,\qquad
                         \lfloor2\log_2 K\rfloor=d
$$
from [the return to columns](folded-pair.md#4-returning-to-the-original-columns).
It has length $\gg X$. At all $0\le h<d$ both endpoints
$t-h,t+p-h$ are legal throughout. Indeed $t\ge2V_t$,
$t+p\le2.5V_t$ and $d=O(\ln X)$.

Write $\Delta a_j=a_{j+p}-a_j$. At the initial pair choose
an integer $E_i$ with $|E_i-\Delta a_i/9|\le0.815X$ such
that the label difference modulo $2^{l_i}$ is either
$E_i$ or $E_i+2^{l_i-1}$. Continue with
$$
                       E_{j-1}=(E_j-\Delta a_j)/2.             \tag{1}
$$
Up to the first success the values equal the centered
differences at all failures by
[the recurrence proof](folded-pair.md#2-a-failed-test-forces-a-real-recurrence).
At the first success the label difference equals
$E_t+2^{d-1}\bmod 2^d$. For $t=i$ this follows from the
initial bound. For $t<i$ the previous step proposed the
small value $E_t$. A precision drop would have forced the
difference to be $E_t$ uniquely. At equal precisions the
only alternative is exactly the required midpoint translate.

Now **drop one bit at each step**, regardless of $l_j$.
The label recurrence $A_j(m)=a_j+2A_{j-1}(m-1)\bmod 2^m$
shows inductively that (1) stays integral through $j=t-d+1$
and
$$
 W_K(t+p-h-K)-W_K(t-h-K)
           \equiv 2^{d-h-1}+E_{t-h}\pmod{2^{d-h}}.            \tag{2}
$$
Dividing by two carries the midpoint to the next midpoint
since the precision before division is at least two.

The bound $|E_{t-h}|<0.99K$ holds throughout. Use the same
unrolled real recurrence (4) of the folded-pair proof
beginning at $i$. Its numerical estimates do not use failure
after the initial choice of $E_i$. For $j=t-h\ge2X$
they give $|E_j|<0.988X$ including the first eight steps.
For $j<2X$ the initial term is exponentially small and the
bound from the periodic majorant there is
$$
        |E_j|\le \frac{j+p}{2}\frac{149}{189}+1+o(1)
            \le \frac54 V_t\frac{149}{189}+1+o(1).
$$
Here $j+p\le t+p\le 2.5V_t$, so the bound works even if
$j<4H$. Both estimates suffice since $0.988<0.99\cdot0.998$.

## 2. Putting the parity back

At any one depth and precision use the two positions in (2)
and correct $-E_{t-h}$, avoiding those positions. If their
pairing is odd, [nine even columns](even-nine.md) finish.
If their pairing is even, [the odd adjustment](odd-adjustment.md)
takes 12 columns, or nine in the smaller range (take
$\epsilon=0.1$). All positions are distinct. This proves
the assertion for every depth.

The only way the resulting support can have more than one
odd entry is when **both** original columns are odd. For a
fixed $h$ their gap is $p\ne0$. The
[two-residue estimate](halfway.md#2-two-positions-within-42k-of-the-target)
bounds such depths by $O(X(\ln\ln X)^2/(\ln X)^2)$ uniformly
in the endpoints and gap. Summing over $O(\ln X)$ values
of $h$ discards $o(X)$ depths.

## 3. One auxiliary pair for all precisions

Shorten the interval, retaining length $\gg X$, to be within
$0.001K_0$ of a depth $K_0$ in it. From the integer endpoints
in $(2.05K_0,2.95K_0)$ remove the $O(\ln X)$ endpoints used
in (2). For the remaining endpoints $u$ take their distances
$|A_u(d)|_{2^d}$ from zero in $[0,2^{d-1}]$. While at least
$0.7K_0$ remain, two distances differ by at most
$$
             \frac{K_0^2}{2(0.7K_0-1)}<0.72K_0.
$$
Pair and remove those two endpoints. This gives $\gg K_0$
disjoint pairs, each with a signed sum congruent to some
$b$ of magnitude $\le0.72K_0$ modulo $2^d$. All remain
allowed throughout the shortened interval.

For each such pair, at $\gg X/\ln X$ depths its first current
index is prime congruent to three modulo four and its second
entry is even, by the same prime and two-residue estimates.
At any depth at most $O(X/\ln X)$ pairs can have this property
since their first indices are distinct primes. Counting incidences
therefore gives $\gg X$ depths supporting a pair. Discard
the $o(X)$ exceptions in Section 2.

Fix one such pair at each remaining depth. If (2) already has
one odd entry, keep the earlier eleven-term construction.
Otherwise both entries there are even. Append the auxiliary
pair, orienting its signs so that
$$
              |E_{t-h}\pm b|=\big||E_{t-h}|-|b|\big|
                                      \le0.99K .
$$
The congruence for $b$ persists at every lower precision.
Nine even columns now finish, avoiding all four positions.
This gives 13 with exactly one odd entry. In the smaller
range Section 2 still gives eleven. The argument does not
supply the first hit in Section 1 without assuming irrationality.
