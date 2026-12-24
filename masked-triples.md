# Testing close triples using hidden totient residues

Write $a_n=\varphi(n)/2$ for $n\ge3$ and
$$
 S=\sum_{n\ge1}\varphi(n)2^{-n},\qquad
 s_i=\sum_{j\ge1}2^{-j}a_{i+j},\qquad
 P_i=\sum_{j=3}^i2^{i-j}a_j,\qquad A_k(i)=P_i\bmod 2^k .
$$
Take $I=[2.4X,2.7X]\cap\mathbb Z$, $L=\ln X$, $B=\ln L$,
$k=\lfloor2B\rfloor$, $E=2^k/B$. A triple is close if its
three labels $A_k$ agree and its three tails have diameter below $E$.

We isolate a test modulo **three** that works even if every gap
is even. We can choose the close triples while withholding a
digit at every selected site. The number of independent tests
is almost the number of sites. The independence here is linear
algebra over a finite field. The true residues of totients
need not behave like independent draws.

## 1. Two sets of sites

Take either of the following lists in $I$.

* All primes, of cardinality $\asymp X/L$.
* All hits, meaning $3\nmid\varphi(n)$, of cardinality
  $\asymp X/\sqrt L$. These are the sites where the prefix
  changes after removing the doubling factor modulo three.

**Theorem.** For either list, at every large integer scale select
all but a vanishing fraction of its sites. At each selected site
$t$ withhold $x_t$ in the representation
$$
         a_t=\epsilon_t+2(3q_t+x_t),\qquad
         \epsilon_t\in\{0,1\},\quad x_t\in\{0,1,2\}.
$$
The procedure is given the list, the exposed parts and the
unmasked entries. It forms close triples without reading the
withheld digits. If there are $n$ selected sites, it gives
$r$ affine equations in their digits over $\mathbb F_3$, with
$$
            \operatorname{rank}=r\ge n-O(XB/2^k).             \tag{1}
$$
A **single failed equation** gives a noncollinear close triple.
This forces a full-order pair in the sense of the
[triangle theorem](three-close.md#1-the-triangle-theorem)
and gives a pair $e,f$ from the same triple with
$$
 \begin{gathered}
 k<m<X,\quad A_m(e)-A_m(f)\equiv2^{m-1}\pmod {2^m},\\
              |s_e-s_f|/2^m<1/(2B).                         \tag{2}
 \end{gathered}
$$
The two pairs need not coincide. The pair in (2) has odd
current pairing with coefficients $+1,-1$ at $\gg X/L$ legal
depths $K\in[X,1.05X]$. Failures at unbounded scales would
therefore prove irrationality.

There is also a version on $\gg X/L$ primes with the **entire
half-totient except its parity** withheld, using a power of three.
In either version, if every equation holds then revealing
$O(XB/2^k)=o(X/L)$ reference sites determines all the remaining
withheld entries. This describes a constraint on the actual
data. The list itself carries arithmetic information. For instance,
a prime position $p$ already tells us that $a_p=(p-1)/2$.
We have no inference from the rank to a failure for $\varphi$.

## 2. Removing the common divisor

Put $J_d=2^d-1$. For $i<j<l$ define
$$
 g=\gcd(j-i,l-i),\qquad
 D(i,j,l)=\frac{J_{l-i}}{J_g}(P_j-P_i)
                 -\frac{J_{j-i}}{J_g}(P_l-P_i).              \tag{3}
$$
Both coefficients are integers. The usual determinant is
$J_g D$. Dividing before reducing matters since $3\mid J_g$
whenever all three indices have the same parity. For example,
if $g$ is even, the coefficients in (3) before their signs
reduce to $(l-i)/g,(j-i)/g$ modulo three by geometric summation.
When $g$ is odd the quotients reduce to $0$ or $1$ according
as the corresponding gap is even or odd.

In a bin of $m\ge3$ indices use its least index $i$. Choose
$b>i$ minimizing $v_3(J_{b-i})$, breaking ties by index.
Test (3) on $i,b,c$ in increasing order, for every other
$c$. Use the equations $D=0\bmod 3^u$ with any $u\ge1$.
The coefficient of $P_c$ is a unit modulo three. Indeed
$J_g=\gcd(J_{b-i},J_{c-i})$ has the same valuation as
$J_{b-i}$. The $m-2$ rows thus have a diagonal minor of units.

These rows test **all triples in the bin**. To see this, let
$h$ be the gcd of every positive $v-i$ in the bin, and set
$H_v=J_{v-i}/J_h$, including $H_i=0$. Then $H_b$ is a unit
modulo three by the same gcd identity. If the selected rows vanish,
multiply each by $J_g/J_h$ to obtain
$$
             P_v=P_i+\theta H_v\pmod{3^u},\qquad
             \theta=(P_b-P_i)H_b^{-1}\pmod{3^u}.              \tag{4}
$$
Conversely, for any integer representatives of $P_i,\theta$
the values $P_i+\theta H_v$ lie exactly on a line as a function
of $2^v$. Every reduced determinant therefore vanishes on them,
and its integer coefficients give the claim modulo $3^u$.

Modulo three this has a simple form. When $h$ is odd, $P_v$
must be constant on each parity in the bin. When $h$ is even,
it must be affine in $(v-i)/h\bmod3$. In either case one
can compute the prefix at a sample using only the hits since
the beginning of $I$, weighting a hit at $t$ by $(-1)^{v-t}$.
Dropping the earlier prefix adds a multiple of $2^v$ and
does not affect (3).

## 3. Choosing the samples without the hidden digits

Use the length $G=L^{o(1)}$ from the
[zero-label gap estimate](jump-predictions.md#3-how-many-entries-are-needed).
For a site $t$ look for $v(t)\in[t+k,t+k+G)$ with $A_k(v(t))=0$.
Take the first one. The gap estimate at $t+k+G$ costs at most
$O(X/L^5)$ exceptions in the whole interval. Ignore boundary
sites within $2G+2k$ of its ends.

First consider a single trit. Discard sites with another site
within $2(G+k)$. For the hit list this costs $O(X(G+k)/L)$
by the [pair estimate at level zero](odd-valuations.md#1-simultaneous-bounds-at-all-levels).
The upper bound on the total number of hits follows there too.
The [squarefree product construction](odd-dilations.md#2-a-positive-proportion-of-nonzero-states-modulo-three)
gives the lower bound on $I$ by the same count of products
$dR$ with $R\equiv2\bmod3$ prime. For the prime list the loss is
$O(X(G+k)/L^2)$ by the
[prime pair sieve](seven.md#1-prime-endpoints-with-even-current-entries)
and averaging its factor over the shifts by expansion over
squarefree divisors. Both losses are negligible relative to
the corresponding list.

Only the separated sites are considered for masking. Testing
$A_k$ at a candidate uses $k$ entries strictly after its own
site and strictly before the next. Discard any remaining site
without a sample. Replace $a_t$ by $\epsilon_t+6q_t$ at each
selected site. Use the first $F=\lceil\log_2(32X/E)\rceil$
terms of each forward tail on the resulting array and put the
samples into half-open bins of width $E/2$. The omitted true
tail is below $E/8$ and all withheld trits together alter a
truncated sum by at most $4<E/8$ eventually. Thus every bin
is close and the number of bins is $O(X/E)$.

For the larger mask take $u=\lceil\log_3(4X)\rceil$, write
$a_t=\epsilon_t+2(3^u q_t+x_t)$, $0\le x_t<3^u$, and space
prime sites more than $F+2(G+k)$ apart. Now no forward query
touches a selected site. Connect the interior primes at distance
at most $F+2(G+k)=O(L)$. The same sieve bounds the number of
edges by $O(X/L)$. A random ordering keeps each vertex preceding
all its neighbors with probability $1/(1+\deg)$. The kept set
is independent and its expected size is $\gg X/L$ by
Cauchy–Schwarz. Take a spaced set at least that large before
searching, then discard the $O(X/L^5)$ missing samples.
For actual primes $q_t=0$.

## 4. Rank in the original entry variables

At the chosen samples the map from $(x_t)$ to $(P_{v(t)})$
is affine with a lower triangular linear part, in chronological
order. Its diagonal entries are $2^{1+v(t)-t}$, units modulo
$3^u$. This uses $t\le v(t)<t'$ for consecutive selected
sites $t,t'$. Consequently the rows in Section 2 still have
full row rank modulo three in the withheld variables. Their
number is
$$
              r=\sum_{\rm bins}(\text{size}-2)_+
                   \ge n-2\cdot\#\{\text{bins}\}.
$$
Take any $r$ columns independent modulo three. Their determinant
is invertible modulo $3^u$ too. Once the other $n-r$ sites
are supplied, all $r$ entries are uniquely determined modulo
$3^u$ if the equations hold. In the unrestricted residue box
there are exactly $3^{u(n-r)}$ solutions.

If one row fails then $W=J_gD$ is a nonzero integer. Since
$|W|<2^{l-i}E$, the [determinant extraction](three-close.md#exact-extraction-on-a-noncollinear-triple)
gives (2) at a first differing bit $m\le1+v_2(W)\le l-i+k$.
The [current pairing sieve](pair-split.md#4-obtaining-the-odd-pairing)
applies to these two endpoints. In particular the statement
uses the true half-totients at the two current positions.
Under rationality with odd denominator part $q$, $qs_i$
would eventually be integral and congruent to $-qA_k(i)$
modulo $2^k$. Hence the true tails would agree exactly within
every bin for large $X$, since $qE<2^k$. All rows would vanish
over the integers by $P_i+s_i=2^i(S/2-3/8)$.

## 5. Finite calculation

The [program](experiments/adjacent/masked_triples.py) uses
$X=2^j$ for $14\le j\le21$, $k=3,6$. To obtain samples at
these smaller scales it takes sites greedily with spacing at least
$k+2$ and uses $v(t)=t+k-1$, discarding sites too near the
right boundary. The masked digit changes the half-totient by
an even number, hence does not change $A_k(v(t))$. Group by
this label and by bins of width $2^{k-1}$ on the first 128
masked forward terms. The change from all later masks is at most
$4\cdot2^{-3}/(1-2^{-k-2})$. Including truncation the change
is less than one. Every triple has true diameter below $2^k$.

The [table](experiments/adjacent/masked_triples.tsv) counts
only the $m-2$ independent rows in each bin of size $m\ge3$.
The test modulo nine scores the same triples after revealing
the one hidden trit. The samples overlap across runs.

| Site list | Rows | Nonzero raw determinant mod 3 | Nonzero reduced mod 3 | Nonzero reduced mod 9 |
|---|---:|---:|---:|---:|
| Primes | 391 | 0 | 253 | 345 |
| Hits | 845 | 187 | 569 | 765 |

Every prime sample in a given run has the same parity. Thus
the original determinant is always zero modulo three there.
In 29 of the 32 runs some reduced determinant was nonzero
modulo three. The other three runs had no rows.

For each such detection the program checks a first differing bit
from the earliest endpoint. For each run with a detection it
verifies the best recorded pair's odd current pairing and gives
a normalized upper bound rounded up in $10^{-9}$ units. At
$X=2^{21}$ the hit sample gave the triple
$(5089248,5137552,5660344)$ with reduced determinant
$5\bmod9$. The outside pair works at $m=14$ and $K=2097205$
with normalized error below $9.077\cdot10^{-6}$.
Its current half-totients are $1496021$ and $1181488$.

Run from `experiments/adjacent`.

```sh
python3 -B masked_triples.py > /tmp/masked_triples.tsv
cmp /tmp/masked_triples.tsv masked_triples.tsv
```
