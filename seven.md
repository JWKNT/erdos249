# Seven nonzero coefficients and an odd pairing

Write $a_n=\varphi(n)/2$ for $n\ge3$. Use the $K$ columns with
$n\in I_K=[K+3,2K+2]\cap\mathbb Z$, and set
$$
 W(n)=\sum_{j=1}^K 2^{K-j}a_{n+j},\qquad
 F_0(y)=\sum_n y_n a_n,\qquad W(y)=\sum_n y_n W(n).
$$
For $d\ge1$ let $N_d(K)$ count the distinct residues $W(y)\bmod 2^K$
from $y\in\{-1,0,1\}^{I_K}$ with at most $d$ nonzero entries and
$F_0(y)$ odd.

**Theorem.** For all sufficiently large $K$,
$$
                N_7(K)\gg K.
$$
In fact one can prescribe a single position $b\in I_K$ with $a_b$ odd,
use $y_b=1$, and require that all other selected columns have $a_n$ even.
There is a dichotomy for $S=\sum_{n\ge1}\varphi(n)2^{-n}$.

* Under rationality $N_7(K)\asymp_S K$ and $N_d(K)\ll_S dK$ for every $d$.
* Under irrationality $N_7(K)\asymp K^7/\ln K$ at unbounded depths.
  Even with the prescribed position and the extra restrictions,
  the count is $\gg K^6$ at those depths.

In particular **any unbounded gain over linear growth** proves
irrationality. The lower bound counts residues. It does not put
zero among them or make the integer $W(y)$ vanish.

## 1. Prime endpoints with even current entries

At odd primes $p\in[2.1K,2.9K]$ take
$L_p=W(p-K-1)$ and $R_p=W(p-K)$. The pairs of indices are disjoint and
$$
                 R_p-2L_p\equiv (p-1)/2\pmod{2^K}. \tag{1}
$$
Indeed the difference on the left is $a_p-2^K a_{p-K}$.
We retain only primes for which both current entries $a_{p-K-1}$
and $a_{p-K}$ are even. The resulting set $\mathcal P$ still has
$\asymp K/\ln K$ elements, even after excluding the pair containing
$b$ if present.

To see this, the totient formula shows that for $n>4$ an odd $a_n$
requires $n=q^e$ or $2q^e$ with $q$ a prime congruent to $3\bmod4$.
Powers with $e\ge2$ cost $O(\sqrt K\ln K)$ exceptions. For $e=1$
one is counting simultaneous prime values of $q$ and $dq+t$ with
$d\in\{1,2\}$ and $t\in\{K,K+1\}$. The
[upper sieve used for prime pairs](modular-height.md#3-sampling-at-prime-starts)
gives the bound
$$
 \ll \frac{K}{(\ln K)^2}\,G(t)+O(K^{6/100}),\qquad
 G(t)=\prod_{\ell\mid t,\ \ell>2}(1-2/\ell)^{-1}, \tag{2}
$$
where the product is over primes. Indeed the two forbidden residues
are distinct at every odd prime not dividing $t$, which is all the
[progression sieve](odd-valuations.md#11-a-sieve-in-one-progression)
uses. The primes through $\ln K$ give $G(t)\ll(\ln\ln K)^2$ up to
a bounded factor by the reciprocal prime sum. Larger factors cost
$\exp(O(\ln K/(\ln\ln K\cdot\ln K)))$ by counting them. This
discards $o(K/\ln K)$ primes. The [prime number theorem in fixed
progressions](https://kskedlaya.org/ant/chapter-11.html) supplies
the original count and also many choices of $b$.

## 2. Removing the coefficient two

Group primes by the label $L_p\bmod 2^K$. Either at least half
belong to classes with at least two members, or at least half have
unique labels. Use that half as $\mathcal Q$.

In the first case every pair $p\ne q$ in $\mathcal Q$ can realize
$(p-q)/2$ with at most six signed columns. If the labels agree,
use $R_p-R_q$. Otherwise choose copies $L_{p'}=L_p$ and
$L_{q'}=L_q$ modulo $2^K$ with $p'\ne p$ and $q'\ne q$, and use
$$
             R_p-R_q-L_p+L_q-L_{p'}+L_{q'}.
$$
In the second case consider the ordered differences $L_p-L_q$
on distinct members of $\mathcal Q$. If there are at least $K$
different residues we already have the desired lower bound on
adjoining $W(b)$. Otherwise all but $O(K)$ ordered pairs have
another representation $L_{p'}-L_{q'}$ avoiding both $p,q$.
Indeed for any one difference and any fixed vertex there is at most
one representation beginning and one ending there, by uniqueness
of labels. A difference with more than four representations
therefore works for every pair giving it. Use the same six-term
expression as above. In both cases (1) proves the identity, and
all positions used are distinct.

There are $\gg K^2/(\ln K)^2$ successful ordered pairs. They give
$\gg K$ distinct nonzero differences $p-q$. In detail, for $t>0$
the number of prime pairs with this difference is bounded by (2)
with $d=1$. The sum of $G(t)^2$ for $1\le t\le K$ is $O(K)$,
by expanding over squarefree divisors and using convergence of
$$
        \prod_{\ell>2}\left(1+\frac{(1-2/\ell)^{-2}-1}{\ell}\right).
$$
Cauchy–Schwarz now gives the assertion. Distinct differences stay
distinct after halving and reducing modulo $2^K$. Adjoin $W(b)$
to each representation to finish.

## 3. The two growth laws

Under rationality let $q$ be the odd part of the denominator and set
$s_n=\sum_{j\ge1}2^{-j}a_{n+j}$. For large $K$, $q s_n$ is integral
for $n\ge K$ and $qW(n)\equiv-q s_{n+K}\pmod{2^K}$.
Since $s_{n+K}=O(K)$ on $I_K$ and multiplication by $q$ permutes
the residues, the asserted upper bound follows.

Under irrationality the [binary packing theorem](packing.md)
gives unbounded depths with every binary subset sum distinct on
the first $K-O(\log K)$ columns. Choose six of their $\asymp K$
even entries, then add $W(b)$. All results are different, whether
or not $b$ lies in that initial interval. Allowing $b$ to vary
inside it gives $\gg K^7/\ln K$ different binary subsets because
$\gg K/\ln K$ entries are odd. Conversely the classification in
Section 1 gives only $O(K/\ln K)$ odd entries on the entire interval,
and every admissible signed vector must use at least one of them.
This gives the matching upper bound.
