# A single odd column for the entire range of precisions

Use $a_n=\varphi(n)/2$, $S=\sum_{n\ge1}2^{-n}\varphi(n)$
and $W_K$ on the columns $[K+3,2K+2]$ of the
[simultaneous midpoint test](all-midpoints.md).
Put $d=\lfloor2\log_2 K\rfloor$.

**Theorem.** The following are equivalent.

1. $S$ is irrational.
2. At unbounded depths $K$ there is a **single** column $n_0$
   with $n_0$ prime congruent to three modulo four such that
   for **each** $1\le m\le d$ one can write
   $$
       W_K(n_0)+\sum_{n\in J_m}y_n W_K(n)
                         \equiv 2^{m-1}\pmod{2^m}
   $$
   with $y_n=\pm1$, distinct columns $n$ having $a_n$ even
   and $|J_m|\le12$. One may require $|J_m|\le10$ whenever
   $2^m\le K\exp(c(\ln K)^{1/9})$ for an absolute $c>0$.

Thus the bounds of 13 and 11 in the simultaneous test still
hold with the **same positive odd entry** throughout. In the
forward direction we obtain $X^{1-o(1)}$ such depths $K\asymp X$
at unbounded scales, each admitting $\gg K/\ln K$ choices of
$n_0$. The reverse implication at the top precision alone
follows from the [rational lower bound](halfway.md#1-why-the-midpoint-is-special).
The [prime-restricted search](experiments/support/midpoints.md#requiring-a-prime-anchor)
finds a common prime with only two additional entries at every
depth from 33 through 65,536. The theorem does not prove the existence of
the initial pair below without assuming irrationality.

## 1. Simultaneous avoidance

Take $0<\eta<\delta<1/325565$. Write
$$
 x=\frac{\ln X}{(\ln\ln X)^\eta},\qquad
 P=\prod_{3\le r\le 2x}r,\qquad y=\lceil x(\ln x)^\delta\rceil
$$
with prime indices $r$. In particular $P=X^{o(1)}$ and
$y/\ln X\to\infty$.

For any integer $p$ we can choose a residue $u\bmod P$ so that
both $u-h$ and $u+p-h$ have a common factor with $P$ for
every integer $|h|\le 6\ln X$. Here is the precise use of
[Gabdullin, equation (2.2) and the cleanup on pp. 4–5](https://arxiv.org/pdf/2209.03058#page=5).
Choose $N\equiv-2p\bmod 2P$ large. The intermediate sieved-set
estimate (2.2) gives a residue $b$ modulo the product of primes
through $x/2$. Of the shifts in $[-y,y]$, at most
$(1/2-\epsilon)x/\ln x$ leave either $b$ or $N-b$ free of
prime factors through $x/2$. To count the two lists separately
we allow twice this number and use fresh primes in $(x/2,2x]$,
of which there are $(3/2+o(1))x/\ln x$. Assign a different prime
to each remaining hit to extend $b$ modulo $2P$ by the Chinese
remainder theorem. Thus every integer in the two intervals now
has a divisor among the primes through $2x$.

Choose $j=0$ or $1$ with $b+j$ odd and take $2u\equiv b+j\bmod P$.
For the indicated shifts both
$$
                    b+j-2h,\qquad N-b-j+2h
$$
are odd, so both have **odd** prime divisors through $2x$.
Modulo $P$ they are $2(u-h)$ and $-2(u+p-h)$, as needed.
Forcing odd divisors rules out twice a large prime as well
as a large prime.

Now assume irrationality and take the endpoints $t,t+p$ and
the depth interval of [the first hit](all-midpoints.md#1-following-the-first-hit).
At precision $d-h$ their translates $t-h,t+p-h$ have signed
difference within $0.99K$ of the midpoint throughout the interval.
As in [the auxiliary pair construction](all-midpoints.md#3-one-auxiliary-pair-for-all-precisions),
shorten to an interval $I$ of length $\gg X$ and prepare $\gg X$
disjoint endpoint pairs $(e,f)$ avoiding all the translates.
Each pair has a signed sum of size at most $0.72K_0$ modulo $2^d$,
with $|K-K_0|\le0.001K_0$.

Take $k_0=t-u$, and restrict depths to
$$
           K\in I,\qquad K\equiv k_0+j\pmod P,\qquad
                    1\le j\le J=\lfloor\ln X\rfloor.          \tag{1}
$$
The shifts $h+j$ are below $6\ln X$ since $d\le3\ln X$ eventually.
Hence all the current indices $t-h-K,t+p-h-K$ have small odd
prime divisors. For $n>4$ odd $a_n$ requires an odd prime
power or twice such a power. The cases with exponent one are
excluded, and higher powers cost $O(\sqrt X(\ln X)^2)$ depths
over all shifts by [the parity classification](seven.md#1-prime-endpoints-with-even-current-entries).
Thus apart from these exceptions all the translated pairs
have both current entries even.

## 2. Many possible anchors in the selected classes

We show that for all but $o(X)$ integers $e$ in the endpoint
range for auxiliary pairs, at $\gg XJ/(P\ln X)$ depths (1)
the number $e-K$ is a prime congruent to three modulo four.
The count must hold for a dense set of endpoints selected
**before** choosing the classes. We average over $j$ to handle
both coprimality and a possible exceptional zero.

Put $w(v)=(P/\varphi(P))\mathbf1_{(v,P)=1}$ and
$$
                     U(v)=J^{-1}\sum_{j=1}^J w(v-j).
$$
For uniform $v\bmod P$, we have $U=1+o(1)$ in mean square.
Indeed the mean is one, the diagonal contribution to the
second moment is $P/(J\varphi(P))=o(1)$ by Mertens' theorem,
and for $1\le l<J$ the correlation is
$$
  C(l)=\mathbb E w(v)w(v-l)=
      \prod_{3\le r\le 2x}\left(1-\frac1{(r-1)^2}\right)
      \prod_{\substack{r\mid l\\3\le r\le 2x}}
                                  \left(1+\frac1{r-2}\right).
$$
Expand the second product over $d\mid(l,P)$ with coefficients
$c_d=\prod_{r\mid d}1/(r-2)$. In
$2J^{-2}\sum_{l=1}^{J-1}(J-l)C(l)$ the multiples of each
fixed $d$ have weight tending to $1/d$ and bounded by $2/d$.
Since $\sum_{d\ {\rm odd,\ squarefree}}c_d/d<\infty$, the
limiting product cancels the first product exactly.

If there is a real exceptional character modulo $4P$ in the
sense of [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/2108.10878v2#page=1),
write $\chi$ for its component on $P$. Its conductor on $P$
has a prime factor $r_0\to\infty$ as $X$ grows along such
cases. Otherwise only boundedly many primitive characters
could occur and their fixed zero-free neighborhoods of one
would exclude them eventually. We claim
$$
          U_\chi(v)=J^{-1}\sum_{j=1}^J w(v-j)\chi(v-j)=o(1)
                    \quad\text{in mean square}.
$$
At $r_0$ the component is the Legendre symbol. For
$r_0\nmid l$ the sum of its product at $v$ and $v-l$ modulo
$r_0$ is $-1$, by the substitution $v/(v-l)$ on $v\ne l$.
Its correlation is thus smaller in magnitude than the unsigned
one by the factor $1/(r_0-2)$. All other prime factors admit
the unsigned bound. Multiples of $r_0$ contribute
$$
           \ll \sum_{d\mid P}\frac{c_d}{[r_0,d]}\ll 1/r_0
$$
by splitting according as $r_0\mid d$ or not, with brackets
denoting least common multiple. The diagonal is as before.
This proves the claim.

Apply the cited theorem to $e-I$ of length $\gg X$ and
endpoints comparable to $X$, with modulus $4P=X^{o(1)}$.
For each reduced $e-k_0-j\bmod P$ use the class congruent
to three modulo four. The sum of log weights of primes in
this class is
$$
 \frac{|I|}{2\varphi(P)}
       \left(1-\lambda_e\chi(e-k_0-j)+o(1)\right),
                   \qquad |\lambda_e|\le1,
$$
where the character term is omitted in its absence. Indeed
the factor from the character modulo four is fixed, and the
average of $s^{\beta-1}$ over $s\in e-I$ is independent of $j$.
The size hypothesis holds since $1-\beta\gg(4P)^{-1/2}$
by (1.2) there, giving main term $X^{1-o(1)}$ even in the
smaller case. The relative error is $o(1)$ by $\ln P=o(\ln X)$.
Nonreduced classes contain no relevant primes. Both mean-square
estimates transfer to $v=e-k_0$ on our interval since $P=o(X)$.
Summing in $j$ gives log weight
$(1+o(1))|I|J/(2P)$ for all but $o(X)$ endpoints.
The classes in (1) are distinct, proving the count.

## 3. Keeping the anchor and completing every precision

For each auxiliary pair $(e,f)$ counted in Section 2 we can
also require $a_{f-K}$ and $a_{e-K-1}$ even. For either
offset $l=f-e,-1$, bound the number of primes $s=e-K$
with $s+l$ prime or twice prime. In each class modulo $P$
use [the progression sieve](odd-valuations.md#11-a-sieve-in-one-progression)
with two forbidden residues at odd primes not dividing $Pl$.
As $P=X^{o(1)}$ and $0<|l|=O(X)$, the cost per class is
$$
       O\left(\frac{X(\ln\ln X)^2}{P(\ln X)^2}
                                     +X^{6/100}\right)
$$
by the same product bound as in
[the two-residue estimate](seven.md#1-prime-endpoints-with-even-current-entries).
Higher powers cost $O(\sqrt X\ln X)$ in total per pair.
These losses, and all exceptional depths of Section 1, are
$o(XJ/(P\ln X))$ per pair.

There are therefore $\gg X^2J/(P\ln X)$ incidences of pairs
and depths with all the stated conditions. There are
$O(XJ/P)$ possible depths and $O(X/\ln X)$ possible pairs
per depth since $e-K$ is prime and the $e$ are distinct.
Thus at $\gg XJ/P=X^{1-o(1)}$ depths there are
$\gg X/\ln X$ choices of pair.

Fix such a depth $K$. For each such pair choose its orientation
with coefficient $+1$ on $e-K=n_0$. It has a representative
$b$ of magnitude $\le0.72K_0$. Choose the sign of the translated
difference in (2) of [the simultaneous argument](all-midpoints.md#1-following-the-first-hit)
at each precision to give
$$
                      |b\pm E_{t-h}|\le0.99K .
$$
Negation preserves the midpoint. The four positions are
distinct with the required parities, and [nine even positions](even-nine.md)
correct the error while avoiding the four. This gives the
same anchor with positive sign throughout.

For the smaller moduli keep only the endpoint $e$ of the
auxiliary pair and use $R_e-2L_e=a_e$ modulo the largest
power of two in the smaller range. As in
[the doubling argument](odd-adjustment.md#1-doubling-at-two-resolutions),
for all but $o(X/\ln X)$ choices of $e$ the doubled term
can be realized **exactly** at this modulus on two even
positions avoiding $e-K$ and all $O(\ln X)$ translates.
Here $a_{e-K-1}$ is even by construction, and the
[larger blocker allowance](odd-adjustment.md#4-nine-terms-with-the-same-three-initial-positions)
applies. Keep these three signed positions fixed in this range.

At each precision include the corresponding two even translated
positions with their original signs. It remains to represent
$-E_{t-h}-a_e$ whose absolute value is less than $2.50K$.
The two-prime completion in
[Section 4 of the odd adjustment](odd-adjustment.md#4-nine-terms-with-the-same-three-initial-positions)
covers the compact interval $[-2.50,2.50]$ in units of $K$.
Here the shifts $E_{t-h}$ are fixed at this depth independently
of $e$. The same exceptional-set proof applies to this list
of $O(\ln X)$ shifts. In detail, discard $O(X/(\ln X)^4)$
endpoints to bound multiplicity of $a_e$ by $Q^{1/100}$
with $Q$ as there and a sufficiently large constant.
The exceptional prime equations then cost
$O(X(\ln X) Q^{1/100-1/40})=o(X/\ln X)$ endpoints over
all the shifts and types, including zero differences.
For each surviving $e$ all the needed completions use six
fresh even columns each, avoiding the fixed three and all
translated positions as allowed there. This gives eleven
in all, still with $\gg K/\ln K$ choices of the shared
positive prime column. All arguments use ordinary distinct
columns at a single depth.
