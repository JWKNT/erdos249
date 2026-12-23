# Growing truncations of the binary totient series

Write $[x]_m$ for the least nonnegative residue modulo $m$. Given a function
$k:\mathbb N_{\ge1}\to\mathbb Z_{\ge0}$, put

$$
 A_k(n)=[\varphi(n)]_{2^{k(n)}},\qquad
 F(k)=\sum_{n\ge1} A_k(n)2^{-n},\qquad
 S=\sum_{n\ge1}\varphi(n)2^{-n}.
$$

Both series converge since $0\le A_k(n)\le\varphi(n)\le n$.
The following results concern $F(k)$. They leave the irrationality of $S$ open.

* **Individual irrationality.** If $A_k(n)$ is nonzero infinitely often and
  $\limsup k(n)/\sqrt{\log_2 n}<\sqrt{5/6}$, then $F(k)$ is irrational.
* **Linear independence.** For each $0<c<\sqrt5/3$ choose any one $k_c$
  with $k_c(n)/\sqrt{\log_2 n}\to c$. The numbers $1$ and all $F(k_c)$
  are linearly independent over $\mathbb Q$. In particular this works for
  $k_c(n)=\lfloor c\sqrt{\log_2 n}\rfloor$.
* **Elementary versions.** With $\sqrt{\log_2 n/\log_2\log_2 n}$ as the
  scale for large $n$, the respective bounds are $\sqrt 2$ and $1$.
  The proofs for this scale require no estimates for primes in progressions
  or exponential sums.

An infinite family is independent when every finite subfamily is independent.
The second assertion implies that all but countably many of the indicated
values are transcendental, since the algebraic numbers are countable. It
does not identify any specific transcendental member.

For comparison, [W. Cook's notes on the binary totient series](https://github.com/wcook04/plectis-erdos/blob/605b2735ee308e1d1c621c81b8a363e1d4e05925/paper/249/erdos-249-binary-totient-series.pdf)
discuss the fixed-modulus problem. The argument here allows the modulus to
grow and uses the classical idea of arranging divisibility at consecutive
positions by the Chinese remainder theorem (CRT). No priority claim is made.

## 1. The common construction

Write $v_2(m)$ for the exponent of $2$ in a positive integer $m$,
with $v_2(0)=+\infty$. Logs without a subscript are natural.
For large integer $K$, choose pairwise coprime odd $m_j$ for $1\le j\le K$,
each with every prime divisor greater than $K+1$, such that

$$
 2^j\mid\varphi(m_j),\qquad M=\prod_{j=1}^K m_j .
$$

Let $a$ be the CRT class given by
$a\equiv K+1-j\pmod{m_j}$ for every $j$. The class is a unit modulo $M$.
If $P\equiv a\pmod M$ and $N=P-K-1>0$, then $m_j\mid N+j$. The
prime-power formula for $\varphi$ shows that $\varphi(m)\mid\varphi(n)$
when $m\mid n$. Consequently

$$
 2^j\mid\varphi(N+j),\qquad 2^j\mid A_k(N+j)\quad(1\le j\le K).
$$

Indeed if $k(N+j)<j$ the residue is zero, and otherwise it retains the
divisibility. Thus for **every** choice of truncation

$$
 2^N F(k)\equiv 2^{-K-1}\sum_{h\ge0}2^{-h}A_k(P+h)\pmod 1.                 \tag{1}
$$

The right side is positive if the coefficients are nonzero infinitely
often. If $F(k)=b/q$, the right side belongs to $q^{-1}\mathbb Z$, so
it cannot be both positive and tending to zero. We will use the same
observation for signed linear combinations.

The following two constructions use different scales $f$ and give a bound
$\log_2 M\le (B+o(1))W(K)$ with $f(2^{\gamma W(K)})\sim\sqrt\gamma K$ for
each fixed $\gamma>0$.

| Construction | $f(n)$ for large $n$ | $W(K)$ | $B$ |
|---|---|---|---|
| Elementary | $\sqrt{\log_2 n/\log_2\log_2 n}$ | $K^2\log_2(K^2)$ | $1/2$ |
| Primes in progressions | $\sqrt{\log_2 n}$ | $K^2$ | $6/5$ |

**Elementary construction.** Take $K(K+1)/2$ distinct primes greater than
$K+1$ and at most $K^2(\log K)^2$, and group them into products $m_j$ of
$j$ primes each. Every factor contributes at least one power of $2$ to the
totient. There are enough primes by the elementary estimate
$\pi(x)\gg x/\log x$. To see that estimate, the central binomial
coefficient $\binom{2r}{r}$ is at least $4^r/(2r+1)$ and at most
$(2r)^{\pi(2r)}$, since each power $p^e\le 2r$ contributes at most one
to its $p$-adic valuation by the factorial formula. The bound for $M$
now follows by summing the logarithms of the chosen primes.

**Construction with primes in progressions.** By
[Mei-Chu Chang, *Short character sums for composite moduli*, Corollary 11](https://arxiv.org/pdf/1201.0299#page=4),
for $q=2^\ell$ each odd residue class contains a prime at most
$q^{12/5+o(1)}$ as $\ell\to\infty$. The hypothesis on prime divisors
holds since $\log 2=o(\log q)$. Put $s=\lceil\log_2(K+2)\rceil$
and choose $m_j$ prime with

$$
 m_j\equiv 1+2^{j+s}\pmod{2^{j+s+1}},\qquad
 \log_2 m_j\le(12/5+o(1))(j+s+1).
$$

They exceed $K+1$ and are distinct because $v_2(m_j-1)=j+s$.
The estimate is uniform for $1\le j\le K$ since $s\to\infty$.
Summing gives $\log_2 M\le(6/5+o(1))K^2$.

## 2. Individual irrationality

For either row, suppose $\limsup k(n)/f(n)<c<1/\sqrt B$ with $c>0$.
Choose $B<\gamma<1/c^2$ and put $X=2^{\gamma W(K)}$. There is a
representative $P$ of $a$ in $[X,2X]$ since $M=o(X)$.

For $P$ in this interval put $L=\lceil 2\log_2 X\rceil$. Uniformly for
$0\le h\le L$, $f(P+h)=(\sqrt\gamma+o(1))K$. For $h>L$ use
$A_k(P+h)\le 2X+h$. This proves

$$
 \sum_{h\ge0}2^{-h} A_k(P+h)
 \le 2^{(c\sqrt\gamma+o(1))K}+O\big((X+L)2^{-L}\big).
 \tag{2}
$$

Since $c\sqrt\gamma<1$, (1) has a positive right side tending to zero
under the infinite support assumption. This proves both individual
irrationality claims. If $k(n)\ge2$ eventually, infinite support follows
already from the infinitely many primes $p\equiv3\pmod4$, for which
$v_2(\varphi(p))=1$. The usual elementary proof takes a prime divisor
congruent to $3$ modulo $4$ of four times the product of any proposed
finite list minus one.

**General growth criterion.** For either row, let $g(n)$ be nonnegative
integers, positive infinitely often, such that eventually
$v_2(g(n))\ge v_2(\varphi(n))$ and

$$
 \limsup_{n\to\infty}\frac{\log_2(1+g(n))}{f(n)}<\frac1{\sqrt B}.
$$

Then $\sum_{n\ge1}g(n)2^{-n}$ is irrational. The divisibility condition
gives (1) with $g$ replacing $A_k$. The growth condition gives (2) with
$c$ strictly between the limsup and $1/\sqrt B$, since $f(n)=o(\log n)$
also ensures $g(n)\le n$ eventually. Positivity again completes the proof.
For $g=A_k$, the valuation condition is automatic, even at a zero residue.

For example, if $k(n)=\lfloor c f(n)\rfloor$, then all the first
$(1-c\sqrt\gamma-o(1))K$ binary digits after position $N$ of $F(k)$
are zero for these choices of $P$, by (1) and (2).

## 3. Separating the largest truncation

Here we give the elementary proof of linear independence and isolate
the only estimate needed to extend its range. Let
$0<c_1<\dots<c_d$, let $k_i(n)/f(n)\to c_i$, and let $b_i$ be integers
with $b_d>0$. It suffices to prove $\sum_i b_i F(k_i)$ irrational,
since any rational linear relation with $1$ can be cleared of denominators
and its sign chosen this way. Set $c_0=0$.

Choose $\gamma$ with $2B<\gamma<1/c_d^2$. This is possible for
$c_d<1/\sqrt{2B}$, giving $c_d<1$ in the elementary row and
$c_d<\sqrt{5/12}$ in the other. Section 5 below improves the latter
range by allowing $\gamma>3B/2$ in place of $\gamma>2B$.

Set $X=2^{\gamma W(K)}$, choose a real $\theta$ strictly between
$c_{d-1}\sqrt\gamma$ and $c_d\sqrt\gamma$, and put
$t=\lfloor\theta K\rfloor$, $Y=X/2^t$. We want an odd integer $u$ with

$$
 Y\le u\le 2Y,\qquad u\equiv a2^{-t}\pmod M,\qquad v_2(\varphi(u))=o(K).
 \tag{3}
$$

Here $2^{-t}$ denotes a modular inverse and $\gcd(a2^{-t},M)=1$.
Section 4 establishes (3) for $Y\ge M^{2+\varepsilon}$, which follows
for some fixed $\varepsilon>0$ from $\gamma>2B$ and $t=O(K)$.
Section 5 proves it for $Y\ge M^{3/2+\varepsilon}$.

Take $P=2^t u$. The CRT class holds and $X\le P\le2X$. Then

$$
 v_2(\varphi(P))=t-1+v_2(\varphi(u))=(\theta+o(1))K<k_d(P).
$$

Hence $A_{k_d}(P)\ge2^{t-1}$. In the combination of (1), the
largest-index series contributes only nonnegative terms. Its contribution
inside the sum is at least $b_d2^{t-1}$. All lower-index terms together
have absolute value at most $2^{(c_{d-1}\sqrt\gamma+o(1))K}$ by (2)
with $k_i(n)=(c_i+o(1)) f(n)$, and so cannot cancel that contribution.
For $d=1$ there are no lower-index terms. Finally the entire expression
after multiplication by $2^{-K-1}$ tends to zero by (2) and
$c_d\sqrt\gamma<1$. This proves irrationality of the combination.

## 4. Finding $u$ by counting divisors

We work uniformly in a reduced residue class $b\bmod M$, with $M$ odd,
$Y\ge M^{2+\varepsilon}$, and $Y\to\infty$. Write $Z=Y/M$.
There are $Z/2+O(1)$ odd $u$ in $[Y,2Y]$ in this class. We show that
all but $o(Z)$ have $v_2(\varphi(u))=O((\log\log Y)^3)$.
This is $o(K)$ at both scales above.

First, all but $o(Z)$ integers in the class have at most
$O((\log\log Y)^2)$ distinct prime divisors. Indeed, the mean number
of distinct prime divisors $p\le Z$ is

$$
 \ll Z^{-1}\sum_{p\le Z}(Z/p+1)\ll\log\log Y,
$$

by counting multiples in the progression, since a prime dividing $M$
cannot divide $u$. The reciprocal prime bound follows by taking
$\sigma=1+1/\log Z$ and using
$\sum_{p\le Z}1/p\le e\log\zeta(\sigma)\le e\log(1+\log Z)$
from the Euler product and the integral test. Markov's inequality gives
the assertion for these primes. The number of larger prime factors is
at most $\log(2Y)/\log Z=O(1)$. This paragraph works whenever
$Y\ge M^{1+\varepsilon}$.

Now let $D=2^{\lceil 3\log_2\log Y\rceil}$.
We exclude integers with any divisor $d>1$ satisfying $d\equiv1\pmod D$.
For $d\le Z$, the number excluded is at most

$$
 \sum_{1<d\le Z,\ d\equiv1\bmod D}(Z/d+1)
 \ll Z(1+\log Z)/D=o(Z).
$$

For $d>Z$ write $u=dv$. Then $v\le2M$ and $(v,M)=1$. For fixed $v$,
the divisor $d$ lies in one residue class modulo $DM$ by CRT, since
$d\equiv b v^{-1}\pmod M$. The number of pairs is at most

$$
 \sum_{v\le 2M}\left(\frac{2Y}{vDM}+1\right)
 \ll Z(1+\log M)/D+M=o(Z),
$$

where the last estimate uses $Y\ge M^{2+\varepsilon}$.
For each remaining odd $u$ the prime-power formula gives
$v_2(\varphi(u))=\sum_{p\mid u}v_2(p-1)$, with each term smaller than
$\log_2 D$. This proves (3) and completes the elementary proof.

## 5. Extending the range using the Weil bound

We replace the divisor exclusion in Section 4 with a bound valid for
$Y\ge M^{3/2+\varepsilon}$. The estimate on the number of prime
divisors and the conclusion about $v_2(\varphi(u))$ are unchanged.
The only additional input is the classical
[Weil bound for Kloosterman sums, as stated in equation (1.4) here](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/jlms.70291).

For $d>1$, $d\equiv1\pmod D$, $dv\le2Y$, $dv\equiv b\pmod M$,
split $d$ into intervals $R\le d<2R$ for powers of two $R\le2Y$,
and enlarge the range of $v$ to $1\le v\le2Y/R$.
In each nonempty interval, $R>D/2$. Write $d=1+D w$.
The variables $w$ and $v$ now belong to integer intervals of lengths
$U\ll R/D$ and $V\le 2Y/R$ respectively. In particular $UV\ll Y/D$.
The number of pairs in the rectangle is

$$
 \ll UV/M+M^{1/2+o(1)}.                                      \tag{4}
$$

If $U\ge M$ or $V\ge M$, fix the variable in the shorter interval.
The other variable, when solutions exist, is determined modulo $M$,
so the first term suffices. Otherwise, translate the interval for $w$
modulo $M$ by $D^{-1}$ and put $b'=bD^{-1}\bmod M$. The count becomes

$$
 \#\{(x,v)\in I\times J:xv\equiv b'\pmod M\}
$$

for intervals of residues of lengths $U,V<M$. To verify (4), write
$e_M(z)=\exp(2\pi i z/M)$ and
$\widehat I(h)=\sum_{x\in I}e_M(-hx)$, with $\widehat J$ defined likewise.
Fourier inversion gives the count as

$$
 M^{-2}\sum_{h,k\bmod M}\widehat I(h)\widehat J(k)
 \sum_{x\bmod M,\ (x,M)=1}e_M(hx+kb'x^{-1}).
$$

The pair $(0,0)$ contributes $UV\varphi(M)/M^2\le UV/M$.
For every other pair the inner sum has absolute value at most
$\tau(M)\sqrt M\sqrt{\gcd(h,k,M)}$ by the Weil bound, since $b'$ is
a unit. Here $\tau$ counts positive divisors. For each $r\mid M$,
the geometric series bound on the interval yields

$$
 \sum_{h\ne0\bmod M,\ r\mid h}|\widehat I(h)|
 \ll (M/r)\log(2M),
$$

by using $|\widehat I(h)|\le M/(2|h|)$ for
$0<|h|\le M/2$. The same holds for $J$. Majorize the square root of
the gcd by $\sum_{r\mid M,\ r\mid h,\ r\mid k}\sqrt r$.
Keeping the cases with one zero frequency gives total error at most

$$
 \ll \tau(M)\sqrt M
 \sum_{r\mid M}\left(
 \frac{\log^2(2M)}{r^{3/2}}+
 \frac{(U+V)\log(2M)}{M\sqrt r}\right)
 \ll \sqrt M\,\tau(M)^2\log^2(2M).
$$

This is $M^{1/2+o(1)}$ as claimed. In the prime construction
$\tau(M)=2^K$ and $\log_2 M\ge K(K+1)/2$ already suffice.

Summing (4) over $O(\log Y)$ intervals excludes at most

$$
 \ll (Z/D+M^{1/2+o(1)})\log Y=o(Z)
$$

integers, because $D\ge(\log Y)^3$ and $Y\ge M^{3/2+\varepsilon}$.
For the error term one can use
$M^{3/2+o(1)}\log Y/Y\le Y^{-\delta}\log Y$ for a fixed $\delta>0$.
This proves (3) in the larger range. In Section 3 we can now choose
$3B/2<\gamma<1/c_d^2$ whenever $c_d<\sqrt{2/(3B)}$.
For $B=6/5$ this is exactly $c_d<\sqrt5/3$.

## 6. Consequences and the remaining gap

The same independence holds for $1$ and the family of remainders
$S-F(k_c)$ **if** $S$ is rational, by subtracting rational multiples of
$1$ in any finite relation. Unconditionally, at most one of those
remainders can be rational, since their pairwise differences are irrational.

The CRT divisibility itself survives without truncation. Write
$T_m=\sum_{j\ge1}2^{-j}\varphi(m+j)$. For every $P,N$ constructed above,

$$
 2^N S\equiv 2^{-K}T_{P-1}\pmod 1.
$$

Thus if $qS$ were integral, $qT_{P-1}$ would be an integer divisible by
$2^K$ throughout the corresponding progression. The size of the quotient
is the obstruction. The elementary upper bound $2^{-K}(P+1)$ grows on
these scales. In fact $2^{-K}T_{P-1}\ge 2^{-K-1}\sqrt{P/2}$ grows too,
since $\varphi(P)\ge\sqrt{P/2}$ by multiplying the prime-power bounds
$\varphi(p^e)\ge\sqrt{p^e}$ except for $p^e=2$. Thus estimating this
positive tail by its size cannot give the small nonzero quantity used
in (1). One would have to control its fractional part or obtain
additional cancellation.
