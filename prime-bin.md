# Recovering prime residues from a single bin of forward tails

Let $a_n=\varphi(n)/2$ for $n\ge3$ and use
$$
 s_i=\sum_{j\ge1}2^{-j}a_{i+j},\qquad
 P_i=\sum_{t=3}^i2^{i-t}a_t,\qquad A_m(i)=P_i\bmod2^m.
$$
The question is whether $S=\sum_{n\ge1}\varphi(n)/2^n$ is irrational.
Here is a target involving just **two primes at one fixed offset**.
The construction supplies many comparisons. It remains open whether
two prime residues in one bin differ at unbounded scales.

## 1. The test with no correction terms

At large integer scale $X$ set
$$
 \begin{gathered}
 I=[2.4X,2.7X]\cap\mathbb Z,\qquad L=\ln X,\quad B=\ln L,\quad
 E=LB,\qquad k=\lceil\log_2(LB^2)\rceil,\\
 b=\lfloor2B-20\sqrt{2B\ln B}\rfloor-1,\qquad d_0=b-k .
 \end{gathered}
$$
In particular $d_0\to\infty$ and $2^{d_0}=L^{2\ln2-1-o(1)}$.
Keep primes $p\in I$ at distance more than $2b$ from the ends,
with no other prime within $2b$, satisfying
$$
           2^b\mid a_{p+j} \qquad(1\le |j|\le b).             \tag{1}
$$
This keeps all but $o(X/L)$ primes. The
[common divisor estimate near a prime](prime-collisions.md#1-a-common-divisor-on-a-short-block)
gives (1) from the factors $\ell-1$ contributed by prime divisors
$\ell\mid p+j$. It holds on $I$ by the same progression counts
on a translated interval of length comparable with $X$.
The [prime pair sieve](seven.md#1-prime-endpoints-with-even-current-entries)
costs $O(Xb/L^2)$ for isolation, summing the factor in its (2)
by expansion over squarefree divisors.

The full condition (1) simplifies counting. For the label formula
alone at any $d$ in place of $d_0$ it suffices to have
$$
  2^{k+d-j}\mid a_{p+k-j}\qquad(0\le j<k+d,\ j\ne k).
$$
Indeed after multiplication by $2^j$ each such term vanishes
separately modulo $2^{k+d}$. This weaker condition is useful
at finite scales.

Group the primes by the bin of width $E/2$ of a forward sum
starting **after** $p+k$. Use $F=\lceil\log_2(32X/E)\rceil$ terms.
One may first replace every retained $a_p$ by
$2^{d_0}\lfloor a_p/2^{d_0}\rfloor$ simultaneously. Thus the
bin calculation can omit all the low $d_0$ bits being tested,
even at other retained primes. The omitted part of the true tail
is below $E/8$ and the change from masking is below
$2^{d_0}=o(E)$. Two primes in the same bin therefore satisfy
$|s_{p+k}-s_{q+k}|<E$.

**One mixed bin suffices.** Suppose two primes $p<q$ in that
bin differ modulo $2^{d_0+1}$. Then the endpoints and the exact
first differing bit are
$$
                   e=p+k,\qquad f=q+k,\qquad
                   m=k+v_2(q-p).                              \tag{2}
$$
Indeed the weighted sum for $A_b(p+k)$ contains only the
central contribution modulo $2^b$, by (1). Hence
$$
 A_b(p+k)\equiv 2^{k-1}(p-1)\pmod{2^b}.
$$
This proves (2) and gives
$$
 k<m\le b,\qquad A_m(e)-A_m(f)\equiv 2^{m-1}\pmod{2^m},
           \qquad |s_e-s_f|/2^m<1/(2B).                       \tag{3}
$$
In particular **one prime in each odd class modulo four**
in the same bin gives the first possible bit $k+1$.
The [pairing sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/L$ depths $X\le K\le1.05X$ for which $e-K$
is prime $3\bmod4$ and $a_{f-K}$ is even. Thus coefficients
$+1,-1$ give odd pairing and the exact midpoint on the weighted
columns. Under rationality with fixed odd denominator part $Q$,
$Qs_i$ would eventually be integral and congruent to
$-Q A_m(i)\bmod2^m$ here. This would give a normalized lower
bound $1/(2Q)$, excluding (3) at unbounded scales.

There are $O(X/E)=O(X/(LB))$ bins, versus $\asymp X/L$
retained primes. Comparing every prime to the first in its
bin gives $(1-o(1))$ times the number of primes in comparisons.
Alternatively, disjoint pairs cover all but $o(X/L)$ primes.
If there is no mixed bin, the bin index predicts
$p\bmod 2^{d_0+1}$ on every retained prime using a table
with only $O(X/(LB))$ entries. This is a statement about the
joint distribution of two quantities. A uniform count of primes
by residue alone would be compatible with this prediction.

### Adding a noncollinear triple

In each bin set the first prime aside and compare only the others.
This costs at most one comparison per bin. If two remaining
primes disagree, the triple with that earliest member is
noncollinear in the sense of the [triangle theorem](three-close.md).
In fact, on a line through $(2^i,P_i)$ at the earliest index
$i$ and later indices $j,l$ one would have
$$
 P_j+U=2^{j-i}(P_i+U),\qquad P_l+U=2^{l-i}(P_i+U)
$$
with $U$ of odd denominator. Gaps at least $m$ would give
$A_m(j)=A_m(l)$. This contradicts the split since the retained
prime spacing exceeds $b$. The triangle has diameter below $2^k$
and common label $A_k=0$, so at least one of its edges has
full order. That edge need not be the one in (2).

## 2. How much can be hidden with a correction?

Choose any $1\le d\le \lceil\log_2(2X)\rceil$ and take
sites with spacing at least $k+d$, keeping (1). Write
$$
 T_p=\sum_{\substack{0\le j<k+d\\j\ne k}}
                          2^j a_{p+k-j},\qquad R_p=T_p/2^k .
$$
Here $R_p$ is integral by (1) for the terms $j<k$.
None of these sums reads any selected entry. At every selected
site withhold the low $d$ bits of $a_p$. Group by the forward
bins of Section 1 using this new mask. Even for large $d$
the change at a sampled tail is less than one, since the
next masked entry has weight at most $2^{-d}$ and
$$
            \frac{(2^d-1)2^{-d}}{1-2^{-k-d}}<1 .
$$
Thus, if there is no split up to $k+d$ in a bin, then
$$
      a_p\equiv a_q+R_q-R_p\pmod{2^d}                          \tag{4}
$$
for every member $p$ and the first member $q$. This follows
directly from $A_{k+d}(p+k)\equiv2^k(a_p+R_p)\bmod 2^{k+d}$.
A failed prediction gives (3) with upper limit $k+d$, at
$m=k+1+v_2(a_p+R_p-a_q-R_q)$. Equation (4) has a private
variable at each nonreference prime. One entry per occupied
bin suffices for simultaneous recovery if all predictions hold.

For $d=o(L)$ the separation costs only $O(X(k+d)/L^2)=o(X/L)$
primes by the averaged prime pair bound. At the maximum $d$
the same bound gives $O(X/L)$ close neighbors in total,
so the [independent set argument](masked-triples.md#3-choosing-the-samples-without-the-hidden-digits)
still retains $\gg X/L$ sites. In this last case (4) predicts
the entire central half-totient. This is an identity between
the exterior data and the prime values. Knowing the site index
itself of course reveals the prime.

## 3. An odd modulus and two forward bins

There is a different way to check a prediction using just
signed sums of primes after forming the bins. It exploits
divisibility of the neighbors by many **odd** primes. It
combines the [short reference paths](exterior-cycles.md#3-reference-edges)
with the [unit pair extraction](translated-loops.md#1-a-loop-test-using-only-the-forward-shifts).
The precision cap for the resulting midpoint is
$(3+o(1))\log_2 L$.

Keep Section 1's notation. Write $M$ for the odd part of the
[common divisor](prime-collisions.md#1-a-common-divisor-on-a-short-block),
so $\ln M=(1+o(1))B\ln B$. Require
$$
           2^b M\mid a_{p+j}\quad(1\le |j|\le b).
$$
Keep sites at distance greater than $B^2$ from the ends
and from other primes. These conditions still remove only
$o(X/L)$ primes, by the same estimates. Choose an odd divisor
$D\mid M$ with $L\le D\le LB$, multiplying prime factors in
succession until reaching $L$. The prime factors are at most
$B$. For the bin construction replace every retained $a_p$
by $D\lfloor a_p/D\rfloor$. To leave room for truncation one
may take the first crossing of $L$ as just described, since
the largest prime factor of $M$ is $O(B/\ln B)$ and hence
$D=o(E)$.

Make two copies of the forward bins. For each retained prime
join the bin at $p-1$ on the left to that at $p+k$ on the
right. Both positions have $A_k=0$, and same-side bin mates
are close, including on the left since the changes are $o(E)$.
Set aside the earliest edge in each bin on either side as
a possible witness. This costs $O(X/E)$ edges. Process the
remaining edges greedily. Let $R=\lceil L\rceil$. Keep an
edge as a reference unless its ends are already joined by
a path of length $\le 2R-1$ made up of references. The
reference graph is simple and has girth above $2R$.
On $V=O(X/E)$ vertices it has at most $V(1+V^{1/R})=O(X/E)$
edges by the cited path argument.

Each nonreference edge now closes an even cycle of length
$l\le2R$. Assign alternating signs $\sigma_p$ with the new
edge positive. Our prediction is
$$
                     \sum_{\rm cycle}\sigma_p p
                                 \equiv0\pmod M .              \tag{5}
$$
In particular (5) modulo $D$ determines the hidden residue
of $a_p$ on that edge from the reference edges, since
$2a_p=p-1$. This uses just the incidence data, the chosen
paths and reference prime residues. Each equation has its
own nonreference edge.

### The exact defect from prime residues

On the cycle put
$$
 \begin{aligned}
 Z_p&=2^{k+1}s_{p-1}-s_{p+k}
       =2^k a_p+\sum_{j=1}^k2^{k-j}a_{p+j},\\
 \delta&=2^{-k}\sum_{\rm cycle}\sigma_p Z_p .
 \end{aligned}
$$
Each $Z_p$ is divisible by $2^k$. Pair consecutive edges
at each vertex. Their same-side tails differ by less than
$E$. Thus
$$
    |\delta|\le(l/2)(2+2^{-k})E<M/2,\qquad
    2\delta\equiv\sum_{\rm cycle}\sigma_p p\pmod M .          \tag{6}
$$
The congruence uses the odd divisor on every neighboring
half-totient. In particular the centered residue of the
signed prime sum times $2^{-1}\bmod M$ gives **the exact integer**
$\delta$. A failure of (5) is equivalent to $\delta\ne0$.

Now take $t=1+k+v_2(\delta)$ for a nonzero defect. If every
meeting of two consecutive edges had equal labels at $t$
on its side then
$$
          \sum_{\rm cycle}\sigma_p(P_{p+k}-2^{k+1}P_{p-1})
                            \equiv0\pmod{2^t}.
$$
The left side equals $2^k\delta$, a contradiction. Taking
the first differing bit at such a meeting gives a pair as in
(3) with upper limit
$$
             m\le t\le k+\log_2(LE)+O(1)
                          =(3+o(1))\log_2 L .
$$
Both endpoints have the same offset, either $-1$ or $k$.
The witness edge set aside at the relevant bin gives the
noncollinear triple of Section 1 since its gap exceeds $B^2>t$.
This works for any failed row, with no need for the prime
residues to be independent. We have not proved that one fails
at unbounded scales.

## 4. Finite two-prime checks

The [program](experiments/adjacent/prime_bin.py) tests
$X=2^j$, $14\le j\le21$ and four small choices of $k,d$.
Select prime sites greedily with spacing at least $k+d$.
Omit the low $d$ bits of each central half-totient and group by

* the bin of width $2^{k-2}$ of the first 128 masked forward
  terms after $p+k$, and
* the exterior correction $C=T_p\bmod2^{k+d}$.

This permits the finite calculation to include sites failing
(1). Equal corrections suffice for the exact formula (2)
at a disagreement modulo $2^{d+1}$. As in Section 2 the change
from masking is less than one. Together with the truncation
error it is still below one at these parameters, as also
verified for the splits with the true sums. In each bin compare
all sites with the first. The [table](experiments/adjacent/prime_bin.tsv)
records the splits and the number with $A_k=0$ or $C=0$.
The last column below counts splits where each neighboring
term vanishes separately for both primes as in Section 1.
Different runs have overlapping samples.

| $k$ | $d$ | Comparisons | Splits | Splits with $A_k=0$ | Splits with $C=0$ | Separate divisibility |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 1 | 925 | 451 | 389 | 271 | 182 |
| 3 | 3 | 204 | 172 | 154 | 23 | 1 |
| 5 | 1 | 989 | 453 | 115 | 61 | 5 |
| 5 | 3 | 181 | 156 | 40 | 4 | 0 |

In ten bins a mismatch was possible even after setting the
earliest prime aside. In the $k=5,d=1$ sample at $X=2^{19}$
take $p=1360847$ and $q=1380241$. Both corrections vanish.
The prime difference is $2\bmod4$ and the endpoints
$1360852,1380246$ split at $m=6$. The verified depth
$K=524361$ has current half-totients $418245$ and $228232$,
so the pairing is odd. The normalized error is below $4.1053\cdot10^{-5}$. The 128-term bounds use the
omitted part $\le 2^{-128}(i+130)/2$ at endpoint $i$.
These runs check the one-bin criterion, leaving the longer
prime cycles of Section 3 as a separate test.

Run from `experiments/adjacent`.

```sh
python3 -B prime_bin.py > /tmp/prime_bin.tsv
cmp /tmp/prime_bin.tsv prime_bin.tsv
```
