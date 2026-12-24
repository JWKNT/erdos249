# Exact returns with two composite cofactors

Fix an integer gap $g\ge2$. Write $I=(0,1,-g,1-g)$ with
respective weights $w=(2,1,-2,-1)$. We count $X\le n\le2X$
satisfying
$$
                       \sum_{i\in I}w_i\varphi(n+i)=0 .          \tag{1}
$$
Let $L=\ln X$, $B=\ln L$ and $Z=\exp(4L/(5B))$. For a fixed
finite set $S$ of primes containing all primes through $g+1$, put
$n+i=m_i R_i$ where $m_i$ is the entire part supported on $S$.
Constants below may depend on $g,S$.

The number of solutions with **one or two** composite $R_i$ is
$$
                           O(X B^8/L^6).                          \tag{2}
$$
In particular this applies at gap two with $S=\{2,3\}$. The
contribution from these cases saves a further power of $\ln X$,
up to powers of $B$, over the bound for all exceptions in
[the short-gap count](short-return-count.md). This leaves
configurations with three or four composite cofactors untreated.

Here are sharper statements with the following explicit hypotheses
on the factors. Here $C>0$ is fixed and the implied constants
may also depend on $C$ and on $k$ where it occurs.
$$
      m_i\le L^C,\qquad R_i>1,\qquad
      p\mid R_i\ \Longrightarrow\ p>Z\quad (i\in I).             \tag{3}
$$
The prime support of the $m_i$ need not itself be specified in (3)
beyond lying in $S$. Thus the results also apply to arbitrary fixed
multipliers with rough cofactors.

* Any composite cofactor requires a second one on the opposite
  side of (1).
* If exactly two cofactors are composite, one is semiprime and
  the other has at most $k$ prime factors with multiplicity, for
  fixed $k\ge2$, the count is $O(X^{1-1/k+o(1)})$.
  In particular two semiprimes cost $X^{1/2+o(1)}$.
* With exactly two composite cofactors, one semiprime and the
  other arbitrary, the count under (3) is $O(X L/Z)$.

The last two bounds concern only (3). The initial removal of
exceptions to (3) in the proof of (2) does not preserve them.

## 1. Reduction and signs

For (2) we can impose (3) with $C=10|S|$ at cost $O(X/L^{10})$.
Indeed use the
[small prime estimate](short-return-count.md#1-an-estimate-using-only-small-primes)
with $h=L/B$, $r=4$. The proof works verbatim for fixed $g$
after replacing six in the residue specification by the product
of primes in $S$, and using the primes outside $S$ in the
subproduct argument. Those primes belong to unique offsets.
The bounded shifts cost $O_g(1)$ in front of the Euler products.
Consequently outside $O_A(X/L^A)$ exceptions for every fixed $A$,
the weighted sum of Euler products truncated at $Z$ vanishes.
Its largest prime cannot exceed $g+1$. Otherwise the prime
occurs in just one denominator after reduction and is coprime to
the corresponding weight. Finally discard any prime power from
$S$ exceeding $L^{10}$ on a slot by counting multiples of the
first such power. The surviving cofactors exceed one by size.

Throughout (3), writing $f(t)=\varphi(t)/t$, we have
$$
                \sum_i w_i f(m_i)=0.                            \tag{4}
$$
Indeed the sum is $O_{g,C}(B/Z+1/X)$ by (1) since each cofactor
has $O(B)$ prime factors. It takes only finitely many values
depending on $S$.

Put $J_i=|w_i|\varphi(m_i)$ and $E_i=J_i(R_i-\varphi(R_i))$.
Then (1) is exactly
$$
       \sum_i \operatorname{sgn}(w_i) E_i=\sum_i w_i i f(m_i).     \tag{5}
$$
At a prime cofactor $E_i=J_i\ll L^C$. At a composite cofactor
with smallest prime factor $p$, we have $E_i\ge R_i/p>Z$.
The right side of (5) is bounded. This proves the claim on signs.

## 2. A semiprime opposite a composite

Let $i,j$ be the two composite slots with $R_j$ semiprime.
Write
$$
 R_i=uP,\qquad R_j=qr,\qquad A=m_i u,\qquad b=m_j,\qquad
 \Delta=j-i,\qquad J=J_j,
$$
where $P$ is the largest prime factor of $R_i$. For now assume
$P\nmid u$ and $q\ne r$. Put
$$
 T=\operatorname{sgn}(w_i)
       \left(\sum_l w_l l f(m_l)-\sum_{l\ne i,j}w_l\varphi(m_l)\right),
 \qquad H=J_i(u-\varphi(u)),\qquad C_0=T-J_i\varphi(u)-J.
$$
Here $T$ must be an integer by (5). The two equations become
$$
           HP-J(q+r)=C_0,\qquad bqr=AP+\Delta.
$$
Eliminating $r$ gives
$$
       (Hbq-JA)P=Jbq^2+C_0 bq+J\Delta .
$$
After multiplying the right side by $H^2b$ and reducing modulo
$Hbq-JA$, its residue is
$$
                M=J\big(J^2 A^2+C_0 H b A +\Delta H^2 b\big).
                                                                    \tag{6}
$$
This integer is nonzero. If $p^e$ is the exact power of the
largest prime in $u$, then $v_p(\varphi(u))=e-1$ and
$v_p(H)=e-1$, while $v_p(A)=e$. Here $p>Z$ exceeds $J_i,J,b$
and $|\Delta|$. The last term in parentheses has valuation
$2e-2$ and the other two have strictly larger valuations.
The same polynomial identity shows $Hbq-JA$ cannot be zero,
since that would imply $M=0$.

Thus for fixed $m_l,u$, the nonzero signed divisor $Hbq-JA$
of $M$ determines $q$, then $P$, hence $n$. Since
$|M|\le X^{3+o(1)}$, there are $X^{o(1)}$ choices by the
elementary divisor bound. When $R_i$ has at most $k$ prime
factors with multiplicity, $P\ge X^{1/k-o(1)}$ and
$u\le X^{1-1/k+o(1)}$. The excluded case $P\mid u$ costs
$X^{1-1/k+o(1)}$ by summing $O(X/P^2)$ for such repeated
factors, and $q=r$ costs $X^{1/2+o(1)}$ by counting squares
for each $b$. There are just $B^{O_S(1)}$ choices for the
multipliers under (3), proving the fixed $k$ bound.

### 2.1. Arbitrarily many prime factors on the other side

For the stronger uniform saving remove any $n+i$ divisible by
$p^2$, or by $p p'$ for primes $p,p'>Z$ with $p'\equiv1\bmod p$,
and do the same at the other slots. This costs $O(XL/Z)$ since
$$
 \sum_{p>Z}\left(\frac1{p^2}
      +\sum_{1\le a\le3X/p}\frac1{p(ap+1)}\right)\ll L/Z .
$$
Now $(u,\varphi(u))=1$. When $u\le X^{.9}$ the divisor bound
above suffices. Otherwise $P\le3X^{.1}$, so
$H\ge u/P\gg X^{.8}$. Also
$$
  d=(Hb,JA)\le J_i b Jm_i,\qquad h=Hb/d\ge X^{.78}
$$
for large $X$, by $(u,u-\varphi(u))=1$. The positive integers
$|Hbq-JA|/d$ divide $|M|$ and lie in at most two reduced
classes modulo $h$.

For clarity, a nonzero integer $|M|\le X^{3.01}$ has only
$O(1)$ positive divisors in any single reduced class modulo
$h\ge X^{.78}$. Group divisors in intervals
$X^a\le v<X^{a+.005}$ with $a$ a nonnegative multiple of
$.005$. For $t$ distinct divisors $v_i$ in one interval and
one class, each pair with $i\ne j$ has gcd dividing
$(v_i-v_j)/h$, since the gcd is coprime to $h$. Moreover
$$
 \frac{(\sum_i\ln v_i)^2}{\ln |M|}
       \le \sum_{i,j}\ln (v_i,v_j)
       \le t^2(a+.005)L-t(t-1)\ln h .
$$
The first inequality is Cauchy–Schwarz applied to counts of
$v_i$ divisible by each prime power in $|M|$, with weight
$\ln p$ for a power of $p$. The case $|M|=1$ is immediate.
It follows that
$$
 .78(1-1/t)\le a+.005-a^2/3.01\le .005+3.01/4,
$$
giving the assertion. Hence the number of possible $q$ for
each $u$ is bounded. Since $u\le 3X/Z$, even after summing
over the multipliers the cost is $O(XL/Z)$.

## 3. A third comparable prime

We prove (2) under (3). By Section 2 we may suppose both
composites have at least three prime factors with multiplicity.
Discard repeated prime factors above $Z$ at cost $O(X/Z)$.
Let $p$ be the least prime among the four cofactors. It lies
at a composite slot $i$, and $Z<p\le(3X)^{1/3}$. By (4),
$$
           \sum_l w_l f(m_l)(1-f(R_l))=O_g(1/X).               \tag{7}
$$
The term from $i$ has magnitude $\gg_S 1/p$, while the two
prime slots cost only $O(L^C/X)$. Thus at the opposite
composite slot $j$ the least prime $q$ satisfies $p<q\ll_S Bp$.

If every other prime of the two composites exceeds $p L^{10}$,
then (7) implies
$$
   \left|\frac{|w_i|f(m_i)}p-\frac{|w_j|f(m_j)}q\right|
                                      \ll_{S,C} B/(pL^{10}).
$$
Consequently $q$ lies within $O_{S,C}(pB/L^{10})$ of a fixed
multiple of $p$ from a finite list. Each $p,q$ fixes one class
of $n$ modulo $pq$, with $pq<X$. Even counting all integers
in the short interval for $q$ costs in total at most
$$
         \ll X B L^{-10}\sum_{p\le(3X)^{1/3}}1/p
                        \ll X B^2/L^{10}.
$$

Otherwise there is a third distinct prime $r\le p L^{10}$
on one of the same two composite slots. Relabel the slots
$i,j$ so that $r$ lies on $i$. Call the first prime on that
slot $a$ and the first prime on $j$ now $v$. Thus
$$
     n+i=raw,\qquad raw\equiv i-j\pmod v,\qquad
     v/L^{11}\le r,a\le vL^{11},\qquad
     Z<v\le X^{1/3}L^{11}.                                      \tag{8}
$$
Here $r,v$ are distinct primes above $Z$.

## 4. Counting (8)

Fix $v,r$ and a dyadic interval $P\le a<2P$ meeting (8).
We can require $Pr\le3X$. Put $R=\lceil3X/(Pr)\rceil$.
Count pairs of integers in the box for $a$ and $1\le w\le R$
with $aw\equiv(i-j)r^{-1}\bmod v$, sieving to forbid any
prime $l\le Z^\epsilon$ outside $S$ in
$$
                aw\prod_{k\ne i}(raw+k-i)
$$
where the product uses the three other slots. The excluded
residue density is $5/l-4/l^2$, since $r$ is a unit
and the three nonzero products are distinct.

By [the modular hyperbola calculation](short-return-count.md#3-counting-the-two-comparable-primes),
equations (8) and (9) there with $D=Z^{.01}$ and sufficiently
small fixed $\epsilon$, the count is
$$
 \ll_{g,S} \frac{X}{rv(\ln Z)^5}
          +D^8v^{.51}\left(1+\frac{P+R}{v}\right).              \tag{9}
$$
The change of the nonzero right side of the congruence modulo
$v$ does not affect the Kloosterman bound, and removing the
finitely many small sieving primes affects only constants.
Here the volume of the box is $PR\ll X/r$.

There are $O(B)$ choices of dyadic $P$ for each $v$.
By the elementary prime counting upper bound in dyadic intervals,
$$
 \sum_{\substack{v/L^{11}\le r\le vL^{11}\\r\ {\rm prime}}}1/r
        \ll B/\ln v,\qquad
 \sum_{\substack{v>Z\\v\ {\rm prime}}}1/(v\ln v)\ll1/\ln Z .
$$
The total main term is therefore $O(XB^2/(\ln Z)^6)$.
In the error term $P\ll vL^{11}$, $R\ll XL^{22}/v^2$ and
there are at most $vL^{11}$ possibilities for $r$. Even
summing over all integers $v$ gives total error
$$
 \ll D^8L^{O(1)}\left((X^{1/3} L^{11})^{2.51}
                         +X Z^{-.49}\right)\ll X Z^{-.3}.
$$
Since $\ln Z=4L/(5B)$, this proves (2).

## 5. A parity test at gap two

Take $g=2$, $S=\{2,3\}$. Suppose $n=2\bmod6$, the cofactors
at $n,n-1$ are prime, and those at $n+1,n-2$ are both greater
than one. **Any** exact return then has
$$
         2\varphi(n)=\varphi(n-1),\qquad
         2\varphi(n-2)=\varphi(n+1).                             \tag{10}
$$
This needs no size cutoff on the primes.

Indeed $n-1$ is prime, and both $n-2,n+1$ are divisible by
three and by at least one prime above three. Their totients
are multiples of four. By (1), $4\mid\varphi(n-1)=n-2$.
Thus $n$ is twice a prime, giving $2\varphi(n)=n-2$ and
then (10). The [fixed-shift bound](shifted-pascadi.md) therefore
applies to this entire case outside the four-prime family.
The residue condition on $n$ holds for all solutions under (3)
at sufficiently large scales by (4) and
[the gap-two classification](gap-two-return.md#3-classification-at-gap-two).

Here is the breakdown of the
[84 exceptions](experiments/adjacent/returns/outside.tsv) in
$101\le n\le10^8$. A cofactor equal to one is neither prime
nor composite. It occurs once, at $n=5308418$.

| Composite cofactors | Exact outside family | Strict with odd pairing | Strict satisfying (10) |
|---:|---:|---:|---:|
| 0 | 1 | 0 | 0 |
| 1 | 3 | 3 | 0 |
| 2 | 17 | 7 | 3 |
| 3 | 31 | 11 | 0 |
| 4 | 32 | 12 | 0 |

The three strict cases satisfying (10) all come from the parity
test above. The converse implication from an exact return to
(10) would fail without the residue restriction even with the
same cofactor types. At $n=46654$ we have $n=4\bmod6$ and
$2\varphi(n)-\varphi(n-1)=15552$. The
[checker](experiments/adjacent/returns/check.py) verifies this
table and the test on the listed cases. These finite counts
give no lower bound for growing $X$.
