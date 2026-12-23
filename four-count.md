# Four signed columns give linearly many odd-pairing residues

Use the notation of [the six-column count](six-count.md).
For all sufficiently large $K$, uniformly over powers of two
$K\le M\le2^K$,
$$
                         N_4(K,M)\gg K.
$$
We may exclude $K/(\ln K)^3$ positions. Exactly one selected entry
is odd, with positive sign. Its position can be required to be a
prime $3\bmod4$ at every sufficiently large depth.
With **any one prescribed available odd anchor** we get the same
bound using at most five positions, all others even.

This counts residues. The conclusion that small **integer**
representatives are possible in the second case of the six-column
argument is not claimed here. Nor does a linear count prove
irrationality.

Put $L=\ln K$, $B=\ln L$. If the difference set of available even
labels has size at least $K$, just adjoin the odd anchor with positive
sign. Otherwise apply the
[doubled-label argument](six-count.md#1-removing-a-doubled-label-in-a-group-of-arbitrary-dyadic-order).
For all but $K/L^4$ available even positions the doubled label is a
sum of two distinct even labels avoiding the original position and
any ten specified others. Call such positions good.

## 1. Many different odd anchors already in the low bits

We need $R\gg L^{1.1}$ different labels on available prime
indices $p\equiv3\bmod4$. In fact this holds in the first part
of the interval, say $1.1K<p<1.3K$.

Apply [(2)–(3) of the low valuation theorem](experiments/support/anchor-tails.md)
with $c=1.9$, $v=\lfloor0.1 B\rfloor$ and $k=\lfloor cB\rfloor$.
The family there has size at least $K/L^{2+o(1)}$ since its rate
function is at most one. Deleting $K/L^3$ positions therefore
leaves at least half the family. Dividing the remaining count by
the multiplicity bound in (3) there gives at least
$$
          2^{k-v}\exp(-O(B^{2/3}))
            =L^{1.8\ln2-o(1)}\gg L^{1.1}
$$
distinct labels modulo $2^k$. Since $2^k\mid M$, they remain
distinct at the desired precision. The proof below uses only
this much separation of the anchor labels from one another.

## 2. Semiprime endpoints with a rough coefficient

Put $Z=L^5$. Use the primes $u$ in
$[K^{1/50},K^{1/25}]$ such that $u\equiv3\bmod4$ and
$$
               A_u=(u-1)/2\quad\text{has no prime factor }\le Z.
$$
Call this set $\mathcal U$. We have
$$
   V=\sum_{u\in\mathcal U}1/u\asymp1/B,\qquad
   \sum_{\substack{u\in\mathcal U\\u\equiv b\bmod l}}1/u
                      \ll V/l\quad(2<l\le Z\text{ prime}).     \tag{2}
$$
On a dyadic interval $[U,2U)$ sieve the primes $u\equiv3\bmod4$
by removing $u\equiv1\bmod r$ for odd primes $r\le Z$.
These have densities $1/(r-1)$ over the reduced classes, giving
dimension one and product $\asymp1/\ln Z$. With one prescribed
class modulo $l$, impossible classes are discarded and otherwise
one omits $l$ and gains the initial factor $1/(l-1)$. Apply the
fundamental lemma with level $Z^s$ for sufficiently large fixed
$s$. All moduli are $\le4 Z^{s+1}$, so by
[Siegel–Walfisz, Theorem 11.5](https://kskedlaya.org/ant/chapter-11.html)
all remainders together are $O(U/L^{10})$ by choosing the power
saving sufficiently large. Thus the unrestricted count is
$\asymp U/(LB)$ and the restricted count is $\ll U/(l LB)$.
Summing the reciprocal bounds over $\asymp L$ dyadic intervals
gives (2), using complete intervals for the lower bound.

Use endpoints $f=up$ with $u\in\mathcal U$, $p$ prime,
$2.5K<f<2.8K$. They are distinct by size and number $\asymp KV/L$
by the prime number theorem. Keep those for which $n=f-K$ and
$n-1$ are available and even and $n-1$ is good. This retains
$$
                          T\asymp KV/L                        \tag{3}
$$
endpoints. Indeed the exclusions and bad positions cost
$O(K/L^3)$. Failures of evenness through higher prime powers or
their doubles cost $O(\sqrt K L)$. For the rest, for each $u$
sieve $p(up-a)$ with $a=K,K+1$ at odd primes, as in the
[two-form bound](seven.md#1-prime-endpoints-with-even-current-entries).
Omit primes dividing $u a$, costing $O(B^2)$ in the product.
This bounds the number by $O(K B^2/(u L^2))$ for each $u$.
The sum is negligible. Each retained value
$$
              x_f=a_f=A_u(p-1)
                     \equiv W(n)-2W(n-1)\pmod M              \tag{4}
$$
is available on three distinct even positions, avoiding any one
further prescribed position outside $n$.

## 3. Uniform difference bound

Let $r(t)$ count ordered pairs of retained endpoints with
$x_f-x_{f'}=t$ over the integers. We prove
$$
 r(t)\ll T^2/K\quad(0<|t|\le3K),\qquad
                   r(0)\ll (T^2/K)L B^6 .                   \tag{5}
$$
Write $A=A_u$, $D=A_v$, $g=(A,D)$, $a=A/g$, $b=D/g$.
We require $g\mid t$ and
$$
               a p-b p'=(t+A-D)/g.                           \tag{6}
$$
If $t+A-D=0$ this is impossible unless $A=D$ and $p=p'$,
since $a,b\le K^{1/25}$ and the primes exceed $K^{.9}$.
For nonzero right side the number of pairs for fixed $u,v$ is
$$
 \ll\frac{Kg}{uv L^2}
     \prod_{\substack{l\mid AD(t+A-D)\\l>2\ {\rm prime}}}
                                                    (1-2/l)^{-1}.
                                                                    \tag{7}
$$
Indeed the integral solutions run along one line with steps
$b,a$ in the prime coordinates. The parameter interval can
be enlarged to length $\asymp Kg/(uv)\gg K^{.9}$.
Sieve out the two distinct forbidden classes at each odd prime
not dividing the product shown. As in Section 1 use the
fundamental lemma with level $K^{1/3}$ and small fixed sifting
exponent. Rounding errors are $O(K^{1/3} L)$.

For $t\ne0$ prime factors above $Z$ in (7) have bounded product.
The remaining product is
$G_Z(t+A-D)=\prod_{2<l\le Z,\ l\mid t+A-D}(1-2/l)^{-1}$
over primes, as $AD$ is rough. Allow the same finite product
definition at zero for this averaging. By (2),
$$
   \sum_{u,v\in\mathcal U}\frac{G_Z(t+A_u-A_v)}{uv}\ll V^2 .
$$
Indeed insert the factors in order. Up to $l$ the product is
$O((\ln(2l))^2)$ by Mertens' estimate, so the increment at $l$
is $O((\ln(2l))^2/l)$ on one class of $v\bmod l$ for each $u$,
and zero otherwise. Sum using (2). This controls the part $g=1$.

For $g>1$ and $g\mid t$ all prime factors of $g$ exceed $Z$.
Using $G_Z\ll B^2$ and summing over possible common divisors,
the extra weighted sum, including the factor $g$, is at most
$$
 \ll B^2\sum_{\substack{d\mid |t|,\ d>1\\p\mid d\Rightarrow p>Z}}
       d\left(\sum_{u\in\mathcal U,\ u\equiv1\bmod d}1/u\right)^2
   \ll B^2 L^2\left(\prod_{p\mid t,\ p>Z}(1-1/p)^{-1}-1\right)
   \ll B^2 L^3/Z\ll V^2.
$$
Here the inner sum is $O(L/d)$ even over all integers $u>1$
in the class. This proves the first part of (5).

For $t=0$, the identical pairs cost $T$. For distinct endpoints
$A\ne D$ and the full product in (7) is $O(B^2)$ by size.
For $g\le K^{1/100}$, sum over the common divisor as before.
Now
$$
          \sum_{u\in\mathcal U,\ u\equiv1\bmod g}1/u
                           \ll1/\varphi(g)
$$
by Brun–Titchmarsh on dyadic intervals, since $u\ge K^{1/50}$.
Mertens gives $g/\varphi(g)\ll B$ and hence
$\sum_{g\le K^{1/100}}g/\varphi(g)^2\ll LB^2$.
The total contribution in (7) is $O(K B^4/L)$.

When $g>K^{1/100}$, write
$$
        u=2ag+1,\qquad v=2bg+1,\qquad
                    p=bh+1,\qquad p'=ah+1
$$
with $a\ne b$ and positive integer $h$ by (6).
Fix $a,b\le K^{1/25}$ and $G\le g<2G$ dyadic.
Then $h\ll K/(abG)$. Sieve the first pair of linear forms in
$g$ and the second pair independently in $h$, restricting the
count to the original lower bounds on the primes. Both interval
lengths may be taken $\gg K^{1/100}$ up to constants.
The only odd primes to omit divide $ab(a-b)$, costing $O(B^2)$
in each bound. Taking the sifting exponent sufficiently small
for both intervals gives a product upper bound
$O(KB^4/(abL^4))$. Summing $1/(ab)$ costs $O(L^2)$ and summing
over $G$ costs $O(L)$. This again gives $O(K B^4/L)$, proving
(5) by (3).

## 4. Adding a fourth column

Select $R\gg L^{1.1}$ distinct anchor labels modulo $M$ from
Section 1 at primes $p_0$, possible by $2^k\mid M$. By (4) all $RT$ sums
$W(p_0)+x_f$ are available on four positions with just that one
positive odd entry. For each pair of distinct anchor labels
there are $O(1)$ nonzero integers $|t|\le3K$ in their prescribed
difference class modulo $M$, as $M\ge K$. For identical labels
one must allow zero as well. By (5) the number of coincidences
is
$$
              \ll (R^2+R L B^6)T^2/K\ll R^2 T^2/K .
$$
Cauchy–Schwarz now gives $\gg K$ distinct residues.

For the prescribed-anchor assertion use a variable even label
in place of the labels in Section 1, then add the fixed odd
entry. There are $\gg\sqrt{K/L}$ distinct even labels in
$1.1K<n<1.4K$. Indeed for $\gg K/L$ primes $f$ in a strictly
interior subinterval of $(2.1K,2.4K)$ both $f-K,f-K-1$ are
available and even by the two-form sieve. The ordered label
pairs are different as $W(f-K)-2W(f-K-1)\equiv(f-1)/2\bmod M$.
Use the replacement in (4) avoiding the chosen extra even
position. All five columns are then distinct and the same
count applies.

## 5. Uniform growth in the support and the modulus

For all dyadic $1\le M\le2^K$ and $4\le d\le K$ this gives
$$
                         N_d(K,M)\gg\min(M,dK).
$$
One can use just one odd entry with positive sign, prescribing
any available odd entry for $d\ge5$. When the entry is free
it can be a prime $3\bmod4$. The exclusion allowance is unchanged.

Indeed for $M<K$ reduce the result for the smallest dyadic
modulus $\ge K$, with multiplicity at most $2K/M$. For bounded
$d$ the result is immediate from Sections 1–4. Suppose $d\ge15$,
$M\ge 8K$. Use the [two disjoint endpoint families](grow.md#1-two-families-of-disjoint-pairs)
and [greedy extraction](grow.md#2-greedy-extraction) with all
labels reduced modulo $M$. Discarding endpoints touched by the
exclusions leaves the orders of magnitude unchanged. If either
family keeps at least $\lfloor K^{2/3}\rfloor$ endpoints at
termination, the distinct three-element sums already give
$\gg K^2$ outputs before adding the prescribed anchor.

Otherwise there are $\gg K/\ln K$ disjoint prime blocks and
$\gg K$ further disjoint blocks of value $a_n\ge K/2$.
All blocks are on even positions, use at most seven signed
terms each and represent their stated integer values modulo $M$.
Prime block differences give $\gg K$ distinct integer values
in $[0,0.4K]$ by the prime energy bound there. Add to each
of these differences a prefix of the other blocks of any length
from zero to
$$
  \min\big(\#\text{ other blocks},\lfloor(d-15)/7\rfloor,
                          \lfloor M/(4K)\rfloor\big).
$$
There are $\gg\min(d,M/K)$ choices. Successive prefixes differ
by at least $K/2$ and at most $2K$. The translated intervals
are disjoint inside $[0,M)$, proving the bound after addition
of the common odd entry. For $K\le M<8K$ the four- or
five-position result by itself suffices.

## 6. A quantitative gain from separated prime labels

Let $M\ge K$ be as in the theorem. Take **all distinct** labels
$W(p)$ at available prime anchors $p\equiv3\bmod4$, or any
nonempty subset of these labels. Write $R$ for their count,
$C$ for the number of **ordered** pairs of these labels at
circular distance $\le2K$ modulo $M$, including the diagonal,
and $\sigma$ for the [doubling lemma constant](six-count.md).
Then
$$
 \frac{N_4(K,M)}K\gg
   \min\left(\exp(\sigma L^{1/9}),
                  \frac{R^2}{C+R L B^6}\right).              \tag{6}
$$
Indeed if the available even difference set exceeds
$K\exp(\sigma L^{1/9})$, add one positive prime anchor.
Otherwise the entire construction of Sections 2–4 applies.
There is no need to restrict the anchor to the first interval,
since each of the three positions giving $x_f$ has even
current entry. A collision between sums with two anchor labels
requires their distance to be at most $2K$ by $0<x_f<2K$.
The collision bound becomes $O((C+R L B^6)T^2/K)$ by (5),
which proves (6).

In particular $C=o(R^2)$ at unbounded depths with **all** distinct
prime labels would give superlinear growth by Section 1. Even
without the four-position calculation one sees the direct
rational obstruction. With fixed odd denominator part $q$ the
labels are $jM/q-s_{K+p}\bmod M$ for integers $j$ at all large
depths, by the [tail identity](seven.md#3-the-two-growth-laws).
They lie in at most $q$ arcs of length $2K$, giving $C\ge R^2/q$.
The value of (6) is the quantitative conclusion for four terms at a
single depth, with no rationality assumption.

For the [spacing experiment](experiments/support/spacing.tsv) use
$M=K^2$ at the 17 powers of two $128\le K\le8{,}388{,}608$ with
no exclusions. All prime labels are distinct on every row and
no arc of length $2K$ contains more than four of them. At the
last depth, $R=256856$ and there are 15,872 **unordered** close
pairs off the diagonal. Thus $C=288600$ there. These finite
data leave open whether $C/R^2$ ever tends to zero along a sequence.

From the repository root run

~~~sh
c++ -O3 -std=c++17 experiments/support/spacing.cpp -o /tmp/erdos249-spacing
/tmp/erdos249-spacing > experiments/support/spacing.tsv
python3 -B experiments/support/spacing.py
~~~

The [scanner](experiments/support/spacing.cpp) sorts the distinct
labels and appends their translates by $M$ to count pairs
including wraparound. The [independent check](experiments/support/spacing.py)
uses trial division, direct column sums and all unordered pairs
through $K=4096$.
