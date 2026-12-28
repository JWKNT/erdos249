# Growing truncations of the binary totient series

Write $[x]_m$ for the least nonnegative residue modulo $m$. Given a function
$k:\mathbb N_{\ge1}\to\mathbb Z_{\ge0}$, put

$$
 A_k(n)=[\varphi(n)]_{2^{k(n)}},\qquad
 F(k)=\sum_{n\ge1} A_k(n)2^{-n},\qquad
 S=\sum_{n\ge1}\varphi(n)2^{-n}.
$$

Both series converge since $0\le A_k(n)\le\varphi(n)\le n$.
The truncation results below leave the irrationality of $S$ open.

* **Individual irrationality.** If $A_k(n)$ is nonzero infinitely often and
  $\limsup k(n)/\sqrt{\log_2 n}<\sqrt{13/15}$, then $F(k)$ is irrational.
* **Linear independence.** For each $0<c<\sqrt{143/246}$ choose any one $k_c$
  with $k_c(n)/\sqrt{\log_2 n}\to c$. The numbers $1$ and all $F(k_c)$
  are linearly independent over $\mathbb Q$. In particular this works for
  $k_c(n)=\lfloor c\sqrt{\log_2 n}\rfloor$.
* **Elementary versions.** With $\sqrt{\log_2 n/\log_2\log_2 n}$ as the
  scale for large $n$, the respective bounds are $\sqrt 2$ and $1$.
  The proofs for this scale require no estimates for primes in progressions
  or exponential sums.
* **Cost of forcing a block.** Even allowing cancellation between terms,
  forcing $\sum_{j=1}^K 2^{-j}\varphi(N+j)$ to be integral throughout
  an arithmetic progression of step $M$ requires
  $\log_2 M\ge K^2/2-2K\log\log K-O(K)$. Sections 7–8 give finite
  bounds and count the union of such progressions with bounded step.

The first two bounds use the prime-power estimate of Chen, Gupta and Li
(preprint, see Section 1 below). The second also uses Irving's estimate
for short Kloosterman sums (Section 5.1). The alternatives below let
one use either improvement independently.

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
| Primes in progressions | $\sqrt{\log_2 n}$ | $K^2$ | $15/13$ |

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
Summing gives $\log_2 M\le(6/5+o(1))K^2$. This already gives the
individual range $c<\sqrt{5/6}$.

**Improved prime input.** Use the same residue class with
$q=2^{j+s+1}$, $a_j=1+q/2$. For any fixed $\lambda>30/13$, put
$x=q^\lambda$. Apply [Chen, Gupta and Li, Corollary 1.5
(arXiv v2)](https://arxiv.org/pdf/2507.08296v2#page=4) with $h=x$.
The underlying prime is $2$, the class is odd, and we can fix
$0<\epsilon<13/30-1/\lambda$. Thus

$$
 \frac{x}{\varphi(q)}=2x^{1-1/\lambda}\ge x^{17/30+\epsilon}.
$$

The von Mangoldt weight in this class on $(x,2x]$ is asymptotic to
$x/\varphi(q)$. Higher prime powers contribute at most
$O(\sqrt{x}\log^2 x)$ even without the congruence, so the interval
contains a prime. Taking the least prime in each class gives
$\log_2 m_j\le (30/13+o(1))(j+s+1)$, uniformly since $s\to\infty$.
The distinct valuations are unchanged. Summing gives the table entry
$B=15/13$. In both prime constructions $M$ is squarefree with
$\log_2 M\gg K^2$ and every prime factor has logarithm $O(K)$.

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
$c_d<\sqrt{13/30}$ in the other. For the prime construction, Sections 5
and 5.1 successively reduce the required lower bound on $\gamma$ to
$3B/2$ and $82B/55$.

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
For $B=6/5$ this gives $c_d<\sqrt5/3$. For $B=15/13$ it gives
$c_d<\sqrt{26/45}$.

### 5.1. Using the factorization of the CRT modulus

We show that $Y\ge M^{82/55+\varepsilon}$ suffices for (3) in either
prime construction. The translation by $D^{-1}$ in Section 5 leaves
an interval of residues. We apply [A. J. Irving, Theorem 1.3 and
Section 2](https://arxiv.org/pdf/1403.8031#page=3) to intervals directly.
A bound for the usual divisor summatory function alone would not cover
this translation.

Write $q=M$. Since $q$ is squarefree with largest prime factor $q^{o(1)}$,
we can split its primes into four groups with products

$$
 q_i=q^{\alpha_i+o(1)},\qquad
 (\alpha_0,\alpha_1,\alpha_2,\alpha_3)=(20,10,12,13)/55.
$$

For the first three groups stop when the product reaches the target.
Each overshoot is at most a factor of one prime. Use the remaining
primes for the fourth.

Consider a rectangle in Section 5 with both lengths below $q$. Write
$I,J$ for integer intervals representing the residues, exchanging them
so $U=|I|\le |J|=V$. Then $U\ll\sqrt Y$. With $b'=bD^{-1}\bmod q$,
expand only the indicator of $J$. The zero frequency contributes at
most $UV/q$. The absolute error is bounded by

$$
 \frac1q\sum_{k=1}^{q-1}|\widehat J(k)|
 \left|\sum_{\substack{x\in I\\(x,q)=1}}e_q(kb'\bar x)\right|,
$$

where the bar denotes multiplicative inversion. Group by $g=(k,q)$,
and put $Q=q/g>1$. The total weight $q^{-1}\sum|\widehat J(k)|$
in this group is $O(\log(2q)/g)$ by the geometric series bound.
The phase now has modulus $Q$. Since $(g,Q)=1$, inclusion-exclusion
for $(x,g)=1$ gives sums over $e\mid g$ with $x=ez$ and phase
$e_Q(c\bar z)$ for the unit $c=(k/g)b'\bar e\bmod Q$.

Each complete period over units in $z$ contributes $\mu(Q)$ by the
Ramanujan sum, so the complete periods cost $O(U/Q+1)$ per divisor.
On the remaining interval of length at most $\min(U,Q)$ apply Irving's
Theorem 1.3 with $\ell=3$ and factors $Q_i=q_i/(q_i,g)$. In the first
four terms we may enlarge $Q,Q_i$ to $q,q_i$ and drop the weight $1/g$.
For the last use $Q_0\ge q_0/g$, giving
$g^{-1}Q^{1/2}Q_0^{-1/16}\le q^{1/2}q_0^{-1/16}$.
The total error is therefore bounded by

$$
 q^{o(1)}\left(
 1+\frac{\sqrt Y}{q}
 +Y^{1/4}q_3^{1/2}
 +Y^{1/8}q^{1/4}q_2^{1/4}
 +Y^{1/16}q^{3/8}(q_1^{1/8}+q_0^{1/16})
 +q^{1/2}q_0^{-1/16}\right).
$$

Here $q^{o(1)}$ absorbs the logarithm, divisor counts and the arbitrarily
small exponent in Irving's estimate. At $Y=q^{82/55}$ the four terms
involving a positive power of $Y$ and a factor $q_i$ each have exponent
$27/55$ in $q$, equal to that of $Y/q$. The last term has exponent
$21/44<27/55$. Every power of $Y$ in the bound is at most $1/2$.
Consequently $Y\ge q^{82/55+\varepsilon}$ gives a power saving relative
to $Y/q$, even after summing over the $O(\log Y)$ rectangles.
The main terms sum to $O(Y\log Y/(qD))=o(Y/q)$, including the
rectangles with a side at least $q$ as in Section 5. This proves (3).

We can now take $82B/55<\gamma<1/c_d^2$ in Section 3, since
$Y=2^{\gamma K^2-O(K)}$. With Chang's input this gives
$c_d<\sqrt{275/492}$. With Chen, Gupta and Li it gives
$c_d<\sqrt{143/246}$.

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

## 7. A lower bound for any progression forcing a whole block

The [Erdős research notes on windows, Lemma B](https://erdosproblems.ai/wiki/research/leads/totient_binary_series/window_cost)
already give a quadratic lower bound for termwise divisibility. Their
[weighted isolation theorem and Corollary 3](https://erdosproblems.ai/wiki/research/leads/totient_binary_series/arithmetical_windows)
also give the per-shift obstruction with cancellation. Combining those
arguments gives the same leading term. We include the short proof for
the factorial version and then sharpen the shared-factor estimate.
Unsubscripted logarithms in Sections 7–8 are natural.

Could a much shorter CRT modulus suffice if terms in a block were
allowed to cancel? Suppose $K,M\ge1$ and for every sufficiently large
$N\equiv a\pmod M$ we have

$$
 \sum_{j=1}^K 2^{-j}\varphi(N+j)\in\mathbb Z .
$$

Then

$$
 \boxed{\displaystyle
 M(K-1)!\ \ge\ 2^{\sum_{j=1}^K\max(0,j-2)} .} \tag{5}
$$

Thus $\log_2 M\ge K^2/2-O(K\log K)$ even for a single weighted
congruence. For example, at $K=128$ we get $M\ge 2^{8001}/127!>2^{7291}$.
No factorization of $M$ into separate moduli for the different shifts
is assumed.

**Isolating one shift.** Fix $j$, and put $d_j=\gcd(a+j,M)$.
There are arbitrarily large $N\equiv a\pmod M$ for which

$$
 2^K\mid\varphi(N+i)\quad(1\le i\le K,\ i\ne j),\qquad
 v_2(\varphi(N+j))\le v_2(\varphi(d_j))+2 .
$$

Indeed, for each $i\ne j$ choose a distinct prime $r_i>K$ coprime
to $M$ with $r_i\equiv1\pmod{2^K}$, by Dirichlet's theorem.
Impose $N\equiv-i\pmod{r_i}$ as well. These congruences give the
required divisibilities. Write $N+j=d_j u$. The constraints on $u$ are

$$
 u\equiv (a+j)/d_j\pmod{M/d_j},\qquad
 u\equiv (j-i)d_j^{-1}\pmod{r_i}\quad(i\ne j).
$$

They specify a unit class $c$ modulo $H=(M/d_j)\prod_{i\ne j}r_i$,
since $0<|j-i|<r_i$. Every such class contains arbitrarily large
products of at most two distinct primes congruent to $3\bmod4$.
We may avoid all primes dividing $d_j$.

* If $4\nmid H$ or $c\equiv3\pmod4$, the conditions $p\equiv c\pmod H$
  and $p\equiv3\pmod4$ are compatible and give a reduced class.
  Take $u=p$ using Dirichlet's theorem.
* Otherwise $4\mid H$ and $c\equiv1\pmod4$. Choose distinct primes
  $p\equiv-1\pmod H$ and $p'\equiv-c\pmod H$ by the same theorem.
  Both are $3\bmod4$ and $u=pp'$ works.

Multiplicativity now gives the claimed valuation bound. When $M$ is
odd the first case always applies and the loss is only one.

**Cost.** At these $N$ all terms except the $j$th are integral,
so the hypothesis forces $2^j\mid\varphi(N+j)$. It follows that
$d_j\ge\varphi(d_j)\ge 2^{\max(0,j-2)}$. To account for shared
factors, for each prime power $p^e\mid M$ at most
$1+\lfloor(K-1)/p^e\rfloor$ indices satisfy $p^e\mid d_j$, since they
are all congruent to $-a\bmod p^e$. Summing over $e$ gives

$$
 v_p\left(\prod_{j=1}^K d_j\right)
 \le v_p(M)+v_p((K-1)!).
$$

Hence $\prod_j d_j$ divides $M(K-1)!$, proving (5). For odd $M$
the exponent on the right can be increased to $K(K-1)/2$.

The same argument applies to a fixed integer linear combination
$\sum_j w_j\varphi(N+j)\equiv0\pmod{2^t}$ for $t\ge1$. Choose the
auxiliary primes modulo $2^t$ and replace $j-2$ in (5) by
$t-v_2(w_j)-2$, omitting zero weights.

**A smaller loss from shared factors.** Put $v(u)=v_2(\varphi(u))$,
including $v(1)=0$. We have

$$
 \sum_{j=1}^K\max(0,j-2)
 \le\sum_{j=1}^K v(d_j)
 \le v(M)+\sum_{i=1}^{K-1}v(i). \tag{6}
$$

Indeed $v(u)$ counts one for each $2^h\mid u$ with $h\ge2$, and
$v_2(p-1)$ for each odd prime $p\mid u$. For each such divisor of $M$
the first occurrence is covered by $v(M)$. All additional occurrences
are covered by the corresponding multiples up to $K-1$.

For $Y\ge3$,

$$
 \sum_{2<p\le Y}\frac{v_2(p-1)}p
 =\sum_{1\le e\le\log_2 Y}
   \sum_{\substack{p\le Y\\p\equiv1\bmod 2^e}}\frac1p
 =2\log\log Y+O(1).
$$

Here and below $p$ denotes a prime. The uniform estimate of Norton
and Pomerance, as stated in [Lebowitz-Lockard, Pollack and Singha Roy,
Lemma 2.3](https://www.pollack-math.net/equidistributionphis.pdf#page=4),
gives $(\log\log Y)/2^{e-1}+O((e+1)2^{-e})$ for each inner sum,
since the least prime in the class is at least $2^e+1$.
The floor errors in summing $v(i)$ cost
$O(\sum_{p\le Y}\log p)=O(Y)$ by Chebyshev, and powers of two
contribute $O(Y)$. Thus $\sum_{i\le Y}v(i)=2Y\log\log Y+O(Y)$.
Since $v(M)\le\log_2 M$, (6) proves

$$
 \boxed{\log_2 M\ge K^2/2-2K\log\log K-O(K).}
$$

## 8. How many positions can these progressions cover?

Fix $\gamma>15/13$ and $X=2^{\gamma K^2}$. Let $C_K(X)$ count the
integers $N\in[X,2X)$ lying in **at least one** progression of step
$M\le X$ on which the weighted block of Section 7 is integral for
all sufficiently large starting points. The progression can depend on
$N$. Then for some constants $c,C>0$ depending on $\gamma$ and all
sufficiently large $K$,

$$
 cK^{3/2}\ \le\ \log_2(C_K(X)/X)+K^2/2
 \ \le\ CK^{3/2}\sqrt{\log K}. \tag{7}
$$

This builds on [JWKNT's count of high-divisibility blocks](https://github.com/JWKNT/erdos249/blob/b135f66bce6333e2a4b3a5c84476f4593fad4b92/crt-density.md).
The lower bound already holds with $2^j\mid\varphi(N+j)$ forced
separately. The upper bound allows cancellation. It does **not**
bound the number of isolated solutions with no progression of the
indicated size.

### 8.1. Upper bound over all the progressions

For any counted $N$, let $d_j=\gcd(N+j,M)$ for a witnessing $M$.
By Section 7 we have $\min(K,v(d_j))\ge\max(0,j-2)$ for every $j$.
The powers of two can account for at most
$\sum_{h=2}^{K+1}(1+K/2^h)=O(K)$ of this capped sum. The odd
primes $p\le K$ account for at most

$$
 \sum_{2<p\le K}(1+K/p)v_2(p-1)=O(K\log\log K)
$$

by Section 7. The remaining primes divide at most one $N+j$ each.
Consequently some squarefree $D\le X$, formed of primes $p>K$
dividing $M$ and hitting one of the shifts, satisfies

$$
 v(D)\ge V=K^2/2-O(K\log\log K).
$$

For each possible $D$, there are at most $K^{\omega(D)}$ choices
of the hit shifts, each giving one class modulo $D$ and at most
$2X/D$ positions. Here $\omega$ counts distinct prime factors.
For $0<\delta<1/2$, weight each qualifying $D$ by
$2^{(1-\delta)(v(D)-V)}\ge1$. Dropping the product-size restriction
after counting gives

$$
 \frac{C_K(X)}{2X}
 \le 2^{-(1-\delta)V}
 \prod_{K<p\le X}\left(1+\frac{K\,2^{(1-\delta)v_2(p-1)}}p\right).
$$

For $q=2^e$, $e\ge1$, we use
$\sum_{p\le X,\ p\equiv1\bmod q}1/p\ll(\log\log X)/q$.
Indeed at most $q+1$ can occur up to $2q$, and in
$(2^i q,2^{i+1}q]$, $i\ge1$, the
[Brun–Titchmarsh inequality](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)
gives $O(2^i/i)$ primes, as in the counting note. The logarithm of
the product is therefore

$$
 \ll K(\log\log X)\sum_{e\ge1}2^{-\delta e}
 \ll_\gamma K(\log K)/\delta .
$$

Take $\delta=\sqrt{(\log K)/K}$ to obtain the upper bound in (7).

### 8.2. Splitting the valuation at a shift

Fix $30/13<\alpha<\beta<2\gamma$. Put
$s=\lceil6\log_2 K\rceil$. For each $s\le e\le K+s$, let
$q=2^{e+1}$ and use the prime pool

$$
 \mathcal P_e=\{q^\alpha<p\le q^\beta:\ p\equiv1+q/2\bmod q\}.
$$

These pools are disjoint. For some fixed $c_0>0$ each has reciprocal
sum at least $c_0 2^{-e}$, even if $K^2$ primes have been removed.
Indeed each full dyadic interval $(x,2x]$ in that range has
$\gg x/(q\log x)$ primes in the class by
[Chen, Gupta and Li, Corollary 1.5, v2](https://arxiv.org/pdf/2507.08296v2#page=4),
with fixed $\epsilon<13/30-1/\alpha$ and the prime-power error
absorbed as in Section 1 of the counting note. There are
$\gg_{\alpha,\beta}\log q$ disjoint such intervals. Removing primes
costs at most $K^2q^{-\alpha}=o(1/q)$, uniformly in $e$.

For $1\le j<K/2$ take one prime from $\mathcal P_{j+s}$. For each
$K/2\le j\le K$ set

$$
 r=\lfloor\tau\sqrt K\rfloor,\qquad H=\lfloor K/(8r)\rfloor ,
$$

where $\tau>0$ is a sufficiently small fixed constant. Choose an
ordered list of $r$ integers $e_i\in[H,2H)$ and set
$e_*=j-\sum_i e_i$. We have $e_*\ge K/4>2H$ and $H\ge s$
eventually. Take a prime from each $\mathcal P_{e_i}$ and one from
$\mathcal P_{e_*}$. Use distinct primes throughout, across all shifts.
Fewer than $K^2$ primes are chosen.

Weight each choice by the reciprocal of the product of its primes.
At a large shift, after forgetting the order of the first $r$ primes,
the total available weight, uniformly in all earlier choices, is at
least

$$
 \frac{H^r}{r!}c_0^{r+1}2^{-j}
 \ \ge\ c_0\,2^{-j}\left(\frac{c_0 H}{r}\right)^r .
$$

Indeed the last prime is distinguished by its valuation and the
others determine their exponents, so at most $r!$ ordered lists
produce a given set. Choose $\tau$ so that $c_0 H/r\ge2$ eventually.
The smaller shifts contribute at least $c_0 2^{-j-s}$ each.
Multiplying the bounds gives a total reciprocal weight at least
$2^{-K^2/2+\Omega_\gamma(K^{3/2})}$ since the loss
$O(K\log K)$ is absorbed.

### 8.3. From reciprocal weights to distinct positions

Write $M$ for the product of all selected primes. They force
$N\equiv-j\bmod p$ for each prime assigned to $j$, giving one
class modulo $M$ on which every $2^j\mid\varphi(N+j)$.
Moreover

$$
 \log_2 M\le\beta\big(K(K+1)/2+O(K\log K+Kr)\big),
$$

so $M\le X^{1-\epsilon_0}$ for some fixed $\epsilon_0>0$. Each
class supplies $(1+o(1))X/M$ positions. To avoid counting a position
twice, discard it if **any unused prime in any pool** hits one of
the $K$ shifts.

For a fixed selection the discarded proportion is at most

$$
 O\left(K\sum_{p\in\bigcup_e\mathcal P_e}1/p
    + K\,\left|\bigcup_e\mathcal P_e\right|M/X\right)=o(1).
$$

In fact each unused prime is coprime to $M$, so the cost for one
shift is $O(1/p+M/X)$. Each pool has reciprocal sum $O(2^{-e})$
by the same Brun–Titchmarsh dyadic bound, now summed from
$i\asymp(\alpha-1)\log q$ to $i\asymp(\beta-1)\log q$.
Thus the first term is $O(K2^{-s})$. The total number of pool
primes is at most $2^{O_\gamma(K)}$, which handles the second.

Every remaining position identifies the whole selection. All pool
primes hitting the shifts must be selected, and each exceeds $K$
so it identifies its assigned shift uniquely. The order within
each shift was already removed. Summing the surviving counts proves
the lower bound in (7).
