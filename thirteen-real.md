# Thirteen signed positions at one depth

Take the notation of [the joint correction](joint-correction.md).
**If $S$ is irrational**, at arbitrarily large scales $X$ there
are $\gg X$ depths $K\asymp X$ such that **simultaneously**
for every $1\le m\le d=\lfloor2\log_2 K\rfloor$ there is a
choice of at most thirteen distinct positions with signs $\pm1$
and exactly one odd current entry satisfying
$$
   P(y)\equiv 2^{m-1}\pmod{2^m},\qquad
        2^{-m}|s(y)|\ll \frac{\ln\ln\ln X}{X}.              \tag{1}
$$
The positions may depend on the precision. This gives real
control in the [earlier thirteen-term result](all-midpoints.md#3-one-auxiliary-pair-for-all-precisions).
Compared with [fourteen positions](joint-correction.md#6-all-precisions-at-one-depth)
we lose a factor of $\ln\ln\ln X$ in the error bound and
obtain a positive proportion of depths in the chosen interval.
Even one precision per scale with vanishing normalized error
would imply irrationality by the denominator argument there.

## 1. Reducing to a pair

Use [the first successful pair and its descent](joint-correction.md#5-the-run-with-eleven-signed-positions).
As there, $d$ is constant on an interval $I$ of $\gg X$ depths,
which we shorten if needed so $|K-K_0|\le0.001K_0$ for some
$K_0\in I$. At each $m$ the corresponding two endpoints are
fixed on $I$. Their signed prefix sum is $M/2+E\bmod M$ with
$M=2^m$ and $|E|\le0.99K$. Their signed real sum is
$-E+O(M/K)$. Discard $o(X)$ depths at which both current
entries are odd for some $m$, as in the linked proof.

If one current entry is odd, use nine even positions to correct
by $-E$. Otherwise both are even. Put
$$
    L=\ln X,\qquad B=\ln L,\qquad U=A\ln B
$$
for a sufficiently large fixed $A$. We seek two fresh endpoints
with one odd and one even current entry, signed prefix sum
$b\bmod M$ and signed real sum $-b+O(UM/K)$ for some integer
$|b|\le0.99K$. On reversing both signs if needed we have
$|E+b|\le\max(|E|,|b|)$. Apply the unconditional
[nine-position correction](joint-correction.md#1-statements)
with $z=-E-b$, avoiding all four used positions. This proves (1)
once such pairs are supplied.

Take the endpoints in $(2.05K_0,2.95K_0)$ excluding the
$O(L)$ used anywhere in the descent. All are legal on $I$.
For $M\ge K_0^2/(1000U)$ use
[one auxiliary pair](all-midpoints.md#3-one-auxiliary-pair-for-all-precisions)
from these endpoints. At $\gg X$ depths its signed residue has
a representative $|b|\le0.72K_0$ modulo $2^d$, hence also
modulo all these $M$, with the required parities. Its real sum
plus $b$ is $O(K)=O(UM/K)$. We show next that the smaller moduli
are covered at all but $o(X)$ depths of $I$.

## 2. Pairs at a smaller modulus

Fix $M<K_0^2/(1000U)$. Group the available endpoints $i$ by
two intervals, using the following widths.

| Quantity | Width |
|---|---|
| $s_i$ | $K_0/100$ |
| $(P_i+s_i)\bmod M$ in $[0,M)$ | $UM/K_0$ |

There are $O(K_0/U)$ groups as $0\le s_i<2K_0$. In each,
make as many disjoint triples as possible, putting the remaining
endpoints in $F$. Thus $|F|\ll X/U$. These choices are independent
of $K$. If a triple contains endpoints $i,j$ of opposite current
parities, subtraction gives an integer $b\equiv P_i-P_j\bmod M$
with
$$
       |s_i-s_j+b|\le UM/K_0,\qquad
       |b|\le K_0/100+UM/K_0<0.011K_0.
$$
Indeed subtract from $P_i-P_j$ the multiple of $M$ coming
from the two representatives in the second row.

For every depth mark endpoints for which $i-K$ is prime
$3\bmod4$. There are at least $3cX/L$ marks for some absolute
$c>0$ by the prime number theorem in fixed progressions. A triple
with a mark works unless all three current entries are odd. By
[the parity classification](seven.md#1-prime-endpoints-with-even-current-entries)
triples containing a higher prime power or twice one cost
$O(\sqrt X L)$ endpoints per depth. For the others all three
indices must be prime or twice prime to have all three entries
odd. At a uniform random depth in $I$ the expected number of
endpoints in triples of this latter kind is
$$
                 O\big(X(B^4/L)^3\big)=o(X/L^2)
$$
by the [simultaneous sieve](prime-pair-candidates.md#2-uniform-control-in-the-depth-block)
with three distinct endpoints. Only the proportional length
and lower bound on the prime arguments are used here.
Hence these triples cost $cX/L$ marks or more at only $o(X/L)$
depths. It remains to control the marks in $F$.

## 3. Marks on a small exceptional set

Let $\mathcal D$ be the set of depths in $I$ with at least
$cX/L$ marks in $F$, and put $T=|\mathcal D|$. Suppose
$T\ge X/L^2$. Counting incidences by endpoint and applying
Cauchy–Schwarz gives
$$
 (cTX/L)^2\ll |F|\left(XT+\frac X{L^2}
             \sum_{\substack{K,K'\in\mathcal D\\K\ne K'}}
                        G(|K-K'|)\right),                  \tag{2}
$$
where
$$
            G(r)=\prod_{\substack{p\mid r\\p>2}}
                           \left(1+\frac1{p-2}\right)
$$
over primes. Indeed for distinct depths bound simultaneous
marks by simultaneous primes in the full endpoint interval.
Use [the upper sieve](odd-valuations.md#11-a-sieve-in-one-progression)
with two forbidden classes at odd primes through $X^\alpha$
for small fixed $\alpha$, taking **one** forbidden class at
primes dividing $K-K'$. Its proof uses the local count at
each prime separately and the same upper bound two for
rounding errors. The product with two classes is $\ll L^{-2}$
by Mertens' theorem. The change at $p$ costs
$(1-1/p)/(1-2/p)=1+1/(p-2)$. The sieve error $O(X^{6/100})$
is absorbed in $O(X/L^2)$.

Primes $p\le B$ contribute $O(\ln B)$ to $G$ by Mertens' theorem.
For the remaining product $G_>$ take $j=\lfloor B\rfloor$.
For any fixed $C_0>0$ we have
$$
 \sum_{1\le r\le C_0X}G_>(r)^j
 \le C_0X\prod_{p>B}\left(1+
                \frac{(1+1/(p-2))^j-1}{p}\right)\ll X .
$$
Expand over squarefree divisors and use
$(1+1/(p-2))^j-1\ll B/p$ and $\sum_{p>B}B/p^2=O(1)$.
Each positive distance occurs at most $2T$ times in (2).
Hölder therefore bounds the sum in (2) by
$$
      O\big((\ln B) T^2(X/T)^{1/j}\big)=O(T^2\ln B),
$$
since $X/T\le L^2$. Consequently (2) requires
$|F|\gg X/\ln B$. This contradicts $|F|\ll X/(A\ln B)$
for large enough absolute $A$. All constants in these estimates
are independent of $A$ and $m$.

Thus $T<X/L^2$. Together with Section 2 the loss is $o(X/L)$
depths per small modulus. Summing over $O(L)$ moduli costs
$o(X)$ depths in all. Intersect with the $\gg X$ depths in
Section 1 to conclude. The use of irrationality is confined
to obtaining the original descent.
