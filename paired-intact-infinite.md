# Infinite extensions of the observed proper divisors

Use the [original odd pairing](paired-disjoint.md) at frequency
one. Fix a scale and retain every proper divisor that occurs
in the actual trials. Extend the table to a set $A$ of allowed
divisors, keeping each one at **all** its allowed multiples.
The following are unconditional.

* Any infinite extension with
  $\sum_{d\in A}\ln(2d)/d<\infty$ gives irrational complete
  row lifts. This includes every infinite extension of size
  $O(x/(\ln x)^{2+\eta})$ through $x$, for any fixed $\eta>0$.
* There is also an extension missing only $O((\ln x)^2)$
  divisors through $x$ with this property for **every infinite
  subtable**, simultaneously for every sieve. It can keep
  any prescribed finite prefix.
* The two statements allow signed integer weights of absolute
  value $O(d)$ in place of $\varphi(d)$, provided infinitely
  many are nonzero. In particular, a rational lift on the
  **true** table would become irrational on changing the weights
  at any infinite set in either class, at any fixed sieve.
  Changing finitely many weights only adds a rational number.

Indeed put $a_1=0$ and let $S_\Pi(a)$ denote the series in (3)
below. By [the exact row formula](paired-intact-denominators.md),
the full lift $Y$ satisfies
$$
   Y\equiv
    2^{t+ih}(2^G-1)(2^h-1)(2^{(2r-i)h}-1)S_\Pi(a)\pmod 1 .
$$
Its multiplier is a nonzero integer. In the first two assertions
we take $a_d=\varphi(d)$ on the specified support, and in the
last use linearity on the difference of the weights.

For the untouched totient table the unrestricted identity
$\sum_{d\mid n}\varphi(d)=n$ gives $S_\Pi(a)=-S$ plus a
rational number for every $\Pi$. In fact the proper-divisor
coefficient for $n>1$ is
$n\prod_{p\mid(n,\Pi)}(1-1/p)-\mathbf1_{(n,\Pi)=1}-\varphi(n)$.
The first two terms are linear or constant on each residue
modulo $\Pi$. The complementary pieces of the full table may
still cancel. The original question remains open.

The construction avoids each large divisor $d$ for just
$O(\ln d)$ translated positions. The rest of its contribution
is small in absolute value. A mixed change of two prime-power
residues detects signed coefficients with no positivity
hypothesis. An [integer verifier](experiments/paired_intact_infinite.py)
checks the residue separation and compares all coefficients in
the mixed difference for 168 small test moduli. The proof uses
no numerical extrapolation.

## Theorem

Let $w(d)\ge0$ be any function satisfying
$$
                    \sum_{d\ge2}\frac{w(d)\ln(2d)}d<\infty.    \tag{1}
$$
For every $\varepsilon>0$ there is a set $A\subseteq\{2,3,\ldots\}$ with
$$
       \sum_{d\notin A,\ d\ge2}w(d)<\varepsilon,\qquad
       \#([2,x]\setminus A)=o\big((\ln x)^2(\ln\ln x)^2\big)   \tag{2}
$$
such that the following holds simultaneously for **every** positive integer $\Pi$ and **every** polynomially bounded sequence of signed integers $a_d$ supported in $A$ with infinitely many nonzero terms.
$$
 S_\Pi(a)=\sum_{n\ge1}2^{-n}
 \sum_{\substack{d\mid n,\ d<n\\(n/d,\Pi)=1}}a_d
                            \quad\text{is irrational}.         \tag{3}
$$
Here $a_1=0$. One may include any prescribed finite prefix in $A$. Section 5 sharpens the count to $O_C((\ln x)^2)$ for a fixed weight exponent $C$, or $O((\ln x)^2 g(x))$ for all exponents and any $g(x)\to\infty$, when there is no additional weighted requirement. The second bound in (2) can use any increasing majorant $F(x)$ with $\sum \ln(2d)/(dF(d))<\infty$ in place of the displayed function. In particular $(\ln x)^2(\ln\ln x)^{1+\eta}$ works for every fixed $\eta>0$.

Taking $w$ to be the indicator of a set $B$ and $\varepsilon<1$ gives a universal result for arbitrary sparse supports.
$$
         \sum_{d\in B}\frac{\ln(2d)}{d}<\infty
    \quad\Longrightarrow\quad
    \text{(3) for all such sequences with infinite support in } B.         \tag{4}
$$
This includes counts $O(x/(\ln x)^{2+\eta})$ for any fixed $\eta>0$. More generally any rational linear combination with common $\Pi$ is irrational if its combined sequence on $A$ is nonzero infinitely often. In particular two supports in $A$ differ in their series by a rational number exactly when their symmetric difference is finite, with the original weights $\varphi(d)$. Increasing the given weight by $1$ on the desired finite prefix and adding $1/F(d)$ everywhere, with tolerance at most $1$, proves the prefix assertion and the count in (2) from the weighted conclusion. Indeed summability of $1/F(d)$ over the deletion set gives count $o(F(x))$ by splitting off a fixed prefix.

## 1. Residue choices

A compatible system of residues $x$ has one coordinate $x_p$ modulo every power of each prime $p$. Write $d\mid x+n$ for the corresponding congruences. We will prescribe countably many such systems. Each has at most two nonzero prime coordinates. We first give the choices at their lowest required powers.

For each prime power $P=p^v$ include a single-prime test of modulus $R=P$. For each pair of powers $P=p^v$, $Q=q^u$ of distinct primes $p<q$ include a two-prime test of modulus $R=PQ$. In either test write $J$ for its set of primes. For $p$ choose
$$
                r_p=R\lfloor p/2\rfloor/p.
$$
In a two-prime test set $r_q=R\lceil q/8\rceil/q$. For every subset $I\subseteq J$ take the system $x_I$ having zero outside $I$, and for $l\in I$ prescribe
$$
                  x_{I,l}\equiv-r_l\pmod{l^{v_l(R)}}.          \tag{5}
$$
Use the same higher digits for a given $l$ across all subsets of a test. The residues $\sum_{l\in I}r_l\bmod R$ are distinct and have circular separation at least $R/12$. Indeed the first fraction is in $[1/3,1/2]$ and the second in $[1/8,1/4]$ when $q\ge5$. For $q=3$ the pair is $1/2,1/3$.

Choose higher digits independently and uniformly, with the following harmless conditioning on each test of sufficiently large $R$. At each selected coordinate require
$$
              l^{v_l(n+x_{I,l})}\le n^4
                  \quad\text{for all integers }n\ge R/12.     \tag{6}
$$
The probability of a violation at $n$ before conditioning is $\le R/n^4$, by uniformity above the prescribed power. The sum over all $n$ and both coordinates is $O(R^{-2})$. Hence each whole-test conditioning has probability at least $1/2$. The finitely many small tests require no conditioning, since the same summable bound gives (6) almost surely for all sufficiently large $n$ on each such test. Almost surely no selected coordinate equals $-n$ exactly for any positive integer $n$.

Consequently for each system and $n$ only finitely many $d$ satisfy $d\mid x_I+n$. For every sufficiently large test and $n\ge R/12$, each such $d$ is at most $n^9$. Indeed the portion away from selected primes divides $n$ and each of the two remaining prime powers is at most $n^4$. In particular every series
$$
 T(x_I)=\sum_{n\ge1}2^{-n}
      \sum_{\substack{d\mid x_I+n\\ ((x_I+n)/d,\Pi)=1}}a_d    \tag{7}
$$
converges absolutely, for every polynomial bound on $a$. The cofactor condition here is just a test modulo $d\Pi$. All these assertions hold simultaneously almost surely.

## 2. A common set of deletions

We construct $A$ independently of $a$ and $\Pi$. Its purpose is that for every prescribed $x_I$, every $\Pi$ and every such sequence on $A$,
$$
 S_\Pi(a)\in b^{-1}\mathbb Z\quad\Longrightarrow\quad
                     T(x_I)\in b^{-1}\mathbb Z               \tag{8}
$$
for each positive integer $b$.

Enumerate tasks $(x_I,\Pi,K)$ with $\Pi,K$ positive integers, repeating every task infinitely often. At the $j$th task choose a deterministic cutoff $U$ tending to infinity, larger than the protected prefix and all prescribed prime powers. Write
$$
       M=\Pi\,\mathrm{lcm}(1,\ldots,U),\qquad
       L=b_I+M s,\quad b_I\in[0,M),\quad b_I\equiv x_I\bmod M,
$$
with $s$ uniform on $\{1,\ldots,S\}$ independent of the coordinates. We will choose $U$ and then $S$ large enough. Delete every $d>U$ for which
$$
          d\mid L+n\quad\text{for some }1\le n\le K\ln(2d).    \tag{9}
$$
Only finitely many $d$ can occur, since for $U$ sufficiently large $n<d/2$ in (9), so $d\le 2M(S+1)$.

To bound the expected deleted weight, first omit the conditioning (6). Reduce the exponent of each modified prime $l\in I$ in $M$ to $v_l(R)$ and call the resulting integer $M_0$. Then $L$ is uniform on a single progression of step $M_0$ and length $SM/M_0$. This is because $b_I$ is uniform among the $M/M_0$ lifts of the prescribed class, and $s$ is uniform independently. Let $g=(d,M_0)$. Any compatible $n$ is in one class modulo $g$. The part of $g$ away from $I$ divides $n$, hence $g\le R n$. There are at most $K\ln(2d)/g+1$ compatible positions. At each position the hit probability is at most $g/d+1/S$. It follows that
$$
                  \Pr\{\text{(9)}\}\ll_{R,K}
                     \frac{\ln(2d)}d+\frac{\ln(2d)}S .         \tag{10}
$$
The conditioning costs at most a factor two. Tests reusing higher digits may be dependent. Only the marginal law at this one task has been used.

By (1) the expected cost from the first term can be made arbitrarily small by taking $U$ large. For fixed $U,M$ the cost from the second tends to zero as $S\to\infty$, since
$$
           \sum_{d\le Y} w(d)\ln(2d)=o(Y)
$$
by (1) and splitting at a fixed cutoff. Thus we can take the expected deleted weight at task $j$ below $\varepsilon\,2^{-j-2}$. The expected total weight of the union is less than $\varepsilon/2$. Fix one realization with total deletion weight less than $\varepsilon$ satisfying the almost sure conditions of §1. The undeleted set is $A$.

For (8), suppose $|a_d|\ll d^C$, and follow repetitions of the task with $K\ln 2>C+2$. Along these shifts,
$$
               \sum_{n\ge1}2^{-n} V_a(L+n)
                            \longrightarrow T(x_I),
$$
where $V_a$ denotes the inner proper-divisor sum in (3). Indeed for $d\le U$ each membership is identical by the residue modulo $d\Pi$, and all are proper since $L>U$. On the left the total contribution of $d>U$ in absolute value is at most
$$
                    O\left(\sum_{d>U} d^{C-K\ln 2}\right)=o(1)
$$
by (9). The omitted part of (7) tends to zero by absolute convergence. Each shifted sum differs from $2^L S_\Pi(a)$ by an integer. Closure proves (8).

## 3. The signed coefficients are detected

Write
$$
 b_d=\sum_{\substack{h\mid d\\h\mid\Pi}}\mu(h)a_{d/h}.
$$
These are polynomially bounded integers, and the inner unrestricted sum of (7) equals $\sum_{d\mid n+x_I} b_d$ by inclusion-exclusion. Suppose $S_\Pi(a)$ is rational with denominator $b$. For a test of modulus $R$ form
$$
 D_R=\sum_{I\subseteq J}(-1)^{|I|}T(x_I)
       =\sum_{n\ge1}2^{-n} c_R(n)\in b^{-1}\mathbb Z.
$$
The coefficient $c_R(n)$ is the mixed difference of the unrestricted divisor sums. A term $b_d$ vanishes in this difference unless $R\mid d$. Indeed if $v_l(d)<v_l(R)$ then (5) is zero modulo $l^{v_l(d)}$, so the two terms with and without $l$ agree. For a surviving $d$, the allowed positions in the summand for $I$ must satisfy
$$
                 n\equiv\sum_{l\in I}r_l\pmod R,
$$
since $r_l$ is divisible by all the other prime powers of $R$. Thus distinct possible positions are separated by $\ge R/12$, the first position is $\ge R/12$, and at multiples of $R$ we have exactly
$$
                         c_R(n)=\sum_{R\mid d\mid n} b_d.       \tag{11}
$$

By (6), $|c_R(n)|\le C_1 n^{C_2}$ at every possible position, uniformly over all sufficiently large tests. The constants depend on the sequence and $\Pi$, never on the test. Therefore $D_R=o(1)$ and is zero for all sufficiently large $R$ by the fixed denominator. Every coefficient with $n\le e^{cR}$ is then zero for some fixed small $c>0$. Otherwise the first nonzero one has magnitude at least one, while the entire remainder after scaling by $2^n$ is
$$
                O\left(2^{-R/12}(n+R+1)^{C_2}\right)<1
$$
for $c$ sufficiently small. By (11) and divisor inversion,
$$
                      b_d=0\qquad(R\mid d,\ d\le e^{cR}).     \tag{12}
$$

For every sufficiently large $d$ one of these tests applies. Take $R$ equal to the product of the two largest exact prime powers in $d$, using just the largest if $d$ is a prime power. If they have sizes $P_1\ge P_2$, then
$$
               \ln d\le\ln P_1+P_2\ln P_2=o(P_1P_2)
$$
since $P_1\to\infty$. The prime-power case is immediate. Equation (12) proves that $b_d$ is finitely supported.

## 4. The remaining finite transformed support

For the original signed totient weights finite support of $b$ is already impossible. Indeed the inverse formula is
$$
       a_d=\sum_{\substack{k\mid d\\p\mid k\ \Rightarrow\ p\mid\Pi}}b_{d/k}.
                                                               \tag{13}
$$
Thus all $a_d$ would be bounded, whereas the nonzero totient weights tend to infinity. Here is a proof for general signed integers as well.

By (13) the support of $a$ is contained in the integers with prime factors in a fixed finite set $\mathcal P$, and $|a_d|\le A_0$ for a fixed constant. Moreover
$$
       S_\Pi(a)=\sum_d\frac{b_d}{2^d-1}-\sum_d a_d 2^{-d}.
$$
So $\sum_d a_d2^{-d}$ is rational. Since $a$ has infinite support, there are a prime $p\mid\Pi$ and an integer $u$ such that $a_{up^j}$ is one fixed nonzero integer for all sufficiently large $j$. To see this, choose an index with nonzero $a$ and at which one prime in $\Pi$ has exponent exceeding its maximum on the finite support of $b$. Such an index exists since all other exponents are bounded by (13). Increasing that exponent leaves the sum (13) unchanged.

For every fixed $H$ and a set of exponents $j$ of density one, no $up^j+h$, $0<|h|\le H$, is supported on $\mathcal P$. For fixed $h$ the $p$ valuation is eventually fixed. For each $q\ne p$ in $\mathcal P$, arbitrarily large valuations occur on a set of arbitrarily small upper density. Indeed modulo $q^v$ the congruence $up^j\equiv-h$ either has no solutions or fixes one residue class of $j$ modulo the order of $p$ modulo $q^{v-v_q(u)}$, when $v>v_q(u)$. These orders tend to infinity since no fixed positive power of $p$ is one modulo all those prime powers. For a number tending to infinity to have only the indicated prime factors, at least one valuation must tend beyond any fixed bound. A finite union and then $v\to\infty$ prove the assertion.

Choose $H$ so large that $A_0 2^{-H}<1/2$ and $2A_0 2^{-H}$ is below the reciprocal of the denominator of $\sum a_d2^{-d}$. At such an isolated $n=up^j$, the tail after multiplying by $2^{n-H}$ and removing its integer prefix has magnitude between $2^{-H}/2$ and $2A_0 2^{-H}$. This contradicts that denominator and proves (3).

## 5. Removing at most a constant times $(\ln x)^2$ integers

For the density-one conclusion alone there is a deterministic construction with
$$
               \#([2,x]\setminus A)\ll_C(\ln(2x))^2           \tag{14}
$$
working simultaneously at every $\Pi$ and for **every** signed integer sequence as in the theorem with $|a_d|\ll d^C$, for fixed $C$. A single set handles all polynomial growth exponents with right side $O(g(x)(\ln(2x))^2)$ for any prescribed $g(x)\to\infty$. This section permits an arbitrary protected finite prefix. It does not impose the general additional weight restriction in (2).

Use exactly the residue tests of §1 with **deterministic** higher digits. Choose each modified coordinate to be the positive ordinary integer $t_l$ in $[1,l^{v_l(R)}]$ satisfying (5). Thus (6) holds for large $R$, since $n\ge R/12$ implies $n+t_l\le13n$. Fix an integer $K$ with $K\ln 2>C+2$. Repeat each task $(x_I,\Pi,K)$ infinitely often. Use (9) with this $K$ or even with the larger bound $K(1+\lfloor\log_2(2d)\rfloor)$ in place of $K\ln(2d)$. This gives finite tests involving integers only. It suffices to show a bound (14) for the deletions at **one stage**, uniform once the stage parameter is sufficiently large for the prescribed residues and $\Pi$. Then take successive cutoffs $U$ strictly increasing and so large that earlier deletions together number at most $(\ln U)^2$, proving (14) for their union. For an arbitrary $g$ schedule every positive integer $K$ infinitely often and take $U$ so large at each step that $g(x)$ dominates the current one-stage constant for $x\ge U$. The proof of (8) and §§3–4 then proceed unchanged.

Put $S=\lceil e^{U^2}\rceil$ and use
$$
         M=\prod_{p\le U}p^{\lceil 12\ln U/\ln p\rceil},
       \qquad L=b_I+M s,\qquad b_I\equiv x_I\pmod M,
              \quad 0\le b_I<M ,
$$
with uniform $1\le s\le S$. We take $U$ arbitrarily large with $\ln U\ge R$ and $\Pi\le U$. Then $M$ is divisible by $\Pi\,\mathrm{lcm}(1,\ldots,U)$, and $\ln M=O(U\ln U)=o(\ln S)$. Each hit in (9) has $d\le4 M S$ since $n<d/2$ for $d>U$. Even for the enlarged integer test we need only $n\le C_K\ln(2d)$. All such $n$ are $\le O_K(U^2)$.

For $v\in[\ln U,2\ln S]$ and $n\le C'_K v$ write $G_n$ for the part of $L+n$ supported on primes $\le U$, and $a(n)=\tau(G_n)$ for the number of its divisors. This is deterministic since $n+t_l<U^{12}$ at every selected coordinate, and $n<U^{12}$ at the others. The prime factors outside the modified coordinates in $G_n$ contribute a divisor of $n$, and the modified parts divide $n+t_l$ at those primes. Hence uniformly
$$
      G_n\ll_K v^3,\qquad a(n)\le v^{o(1)},\qquad
                 \sum_{n\le C'_K v} a(n)\ll_K v\ln(2v).       \tag{15}
$$
For the middle bound use the elementary divisor estimate $\tau(y)\ll_\delta y^\delta$, obtained by bounding $j+1\le p^{j\delta}$ at all sufficiently large primes and using one constant for each smaller prime. For the last bound expand the divisors of $G_n$ at the at most two modified primes into their powers, whose product $h$ fixes one class of $n$ modulo $h$. For the remaining divisor count use twice the number of divisors of $n$ up to $\sqrt{C'_K v}$ coprime to the modified primes. This follows by pairing divisors of the unmodified part with their complementary divisors. For each $h$ the bound is
$$
             O_K(v\ln(2v)/h+\sqrt v).
$$
Sum using $\sum_h1/h\le4$ and $O_K((\ln(2v))^2)$ choices of powers.

For $v\le (\ln S)/3$ majorize the number of deletions through $x=e^v$ at this stage by
$$
 Z_v=\sum_{n\le C'_K v}a(n)
       \sum_{\substack{r\le e^v\\p\mid r\Rightarrow p>U}}
                         \mathbf1_{r\mid L+n}.               \tag{16}
$$
Use a fixed $C'_K$ sufficiently large. Here $r$ denotes the large-prime part of a divisor, allowing $r=1$. In the model of uniform independent prime residues of $s$, the mean is
$$
        \ll_K v\ln(2v) \prod_{U<p\le e^v}(1-1/p)^{-1}
                    \ll_K v^2                                 \tag{17}
$$
by the reciprocal-prime estimate, since $\ln(2v)\ll\ln U$ in this range. Equivalently use the elementary bound $\prod_{p\le y}(1-1/p)^{-1}\asymp\ln y$. The lower estimate follows by the harmonic sum, and the upper follows by comparing to the Euler product at $1+1/\ln y$, using $\sum_{p\le y}\ln(p)/p\ll\ln y$ by Chebyshev's bound. The same bound gives $\sum_{p\le y}1/p\le\ln\ln y+O(1)$.

The $r$ with $\tau(r)>v^{.9}$ contribute $O_K(v^{1.98})$ in mean, even dropping the large-prime restriction from the reciprocal sum. Indeed
$$
 \sum_{r\le e^v}\frac{\tau(r)^{1/4}}r\ll v^{2^{1/4}},
 \qquad 2^{1/4}-.9/4<.965.
$$
Use the Euler product and $\sum_{p,j\ge2}(j+1)^{1/4}/p^j=O(1)$, where $p$ ranges over primes. Apply (15). The mean of this discarded part transfers to the actual interval with error $O_K(v^{2} e^v/S)$ by unit stride modulo $r$.

For the remaining $r$ the model variance of (16) is $\ll_K v^{3.95}$. For fixed $n$, the diagonal-in-$n$ contribution before weight $a(n)^2$ is at most
$$
 \sum_{r,r'}\frac{(r,r')}{rr'}
 \le\sum_r\frac1r \sum_{h\mid r}\ \sum_{r'\le e^v,\ h\mid r'}\frac{h}{r'}
                    \ll v^2 v^{.9},
$$
using $\tau(r)\le v^{.9}$. Multiplying by $\sum_{n\le C'_K v}a(n)^2\le v^{1+o(1)}$ suffices. For $n\ne n'$ a positive covariance requires $g=(r,r')>1$ and $g\mid n-n'$. In particular $g>U$. For each such $g$, summing the upper bound $g/(rr')$ over multiples of $g$ costs $O(v^2/g)$. Thus for this pair of positions the covariance before weights is at most
$$
                O(v^2\tau(|n-n'|)/U)\le v^{1.5+o(1)}
$$
since $v\le 2\ln S\ll U^2$. Summing over positions with (15) proves the variance bound. The first two moments on the actual interval differ by $O_K(v^4e^{2v}/S)$ at most, since each joint congruence has absolute rounding error $\le1/S$. The same variance bound holds there.

Chebyshev for the retained part and Markov for the discarded part now give $\Pr(Z_v>C''_K v^2)\ll_K v^{-.02}$ for a suitable constant. Sum over $v=2^j\ln U$ up to $(\ln S)/3$, obtaining probability $o_K(1)$ of any failure. For the remaining top range it suffices to bound the entire deletion count by $O_K((\ln S)^2)$. Sum over $n\le C'_K(2\ln S)$ using twice $a(n)$ times the number of large-prime divisors $r\le\sqrt{4MS}$ of $L+n$, where the divisors may be composite and have all prime factors above $U$. Indeed pair divisors of the large-prime part with their complements. The mean of this upper bound is $O_K((\ln S)^2)$ by the same calculation as (17) and the rounding error $O_K((\ln S)^2\sqrt{4MS}/S)=o(1)$. Markov gives a probability at least $1/2$ for a suitable bound. This overlaps the good dyadic choices. Monotonicity between the dyadic values and the top range proves (14) at one stage, as claimed. For a deterministic choice take the first $s$ minimizing the largest ratio of the stage deletion count through an integer $x\le 4MS$ to $(1+\lfloor\log_2 x\rfloor)^2$. One may equally take $S=2^{2U^2}$ and use the enlarged integer test above, leaving the bounds unchanged.

## 6. Linear independence across different sieves

For any of these sets $A$, let $a$ satisfy the corresponding polynomial growth condition, with support in $A$ containing integers divisible by infinitely many distinct primes. Then
$$
                1,\quad S_\Pi(a)\quad(\Pi\text{ squarefree})
$$
are linearly independent over the rationals. In particular this holds for $a_d=\varphi(d)\mathbf1_{d\in A}$ with the density-one construction of §5. The prime condition follows there since the support of integers with all factors in a fixed set of $k$ primes has size $O((1+\ln x)^k)$.

Indeed for any nonzero finite family of integers $c_\Pi$ suppose $\sum_\Pi c_\Pi S_\Pi(a)$ rational. Take the tasks of §2 or §5 with sieve parameter the lcm of these $\Pi$, so all the shifts for (8) can be taken identical across the family. Apply the mixed-difference argument of §3 to this combination. It forces finite support for
$$
        b_d=\sum_{h\mid d}u_h a_{d/h},\qquad
                     u_h=\mu(h)\sum_{\Pi:\,h\mid\Pi}c_\Pi.
$$
But $u$ is nonzero at any divisibility-maximal $\Pi$ with $c_\Pi\ne0$. Put $\mathcal P$ equal to all primes dividing any selected $\Pi$. For each distinct $\mathcal P$-free part $d_0$ of an index in the support of $a$, take the smallest such index $n$ with that part. If $h_0$ is the smallest index with $u_{h_0}\ne0$, then $b_{h_0 n}=u_{h_0}a_n\ne0$. All larger possible $h$ in the divisor sum would lead to smaller indices with the same $\mathcal P$-free part. Infinitely many distinct $d_0$ occur by hypothesis, giving the contradiction.

This conclusion is specific to the constructed dense set or the prescribed sparse supports. For the full totient table the unrestricted divisor identity $\sum_{d\mid n}\varphi(d)=n$ makes the analogous sieve differences rational.

## 7. Protected sets with full ranges of multiples, and corrections

We give an additional family of sets that the construction in §§1–4 can preserve. We can require **simultaneously** in (2) that $A$ include any prescribed set
$$
 C\subseteq\bigcup_{r\in\mathcal R}\{d\in[2,M_r]:r\mid d\},
 \qquad \sum_{r\in\mathcal R}\ln(2M_r)/r<\infty ,
 \quad M_r\ge r.
$$
Fix also any $Z\subseteq\mathbb N$ with $\sum_{n\in Z}1/n<\infty$. We can ensure, for all the sieves and all the sequences of the theorem on the **same** density-one $A$, that
$$
 S_\Pi(a)+\sum_{n\in Z} e_n 2^{-n}\in\mathbb Q
   \quad\Longrightarrow\quad
            (b_d)_{d\ge1}\text{ is finitely supported},       \tag{18}
$$
where $e_n$ are arbitrary polynomially bounded integers, and $b_d$ is the transformed sequence of §3. In particular (18) is impossible for arbitrary nonzero signed multiples of the totients on an infinite support when those multiples have polynomial growth. The linear independence in §6 is preserved even modulo all such additive corrections. Here $Z$ is fixed before constructing $A$. For applying (18) to a given $C$ it is arbitrary.

Here are the additions to §2. At stage $j$ choose $R_0$ large enough that the tail of the displayed covering sum for $r>R_0$ is arbitrarily small. Choose also $U\ge\max_{r\le R_0} M_r$, taking the maximum over the finite list of applicable $r$. Forbid the stage if any $r>R_0$ in $\mathcal R$ divides $L+n$ with $1\le n\le K\ln(2M_r)$. This contains all possible unwanted deletions from $C$. Estimate (10) with $r$ in place of $d$ and $\ln(2M_r)$ in place of $\ln(2d)$ is unchanged. Here $\ln(2M_r)=o(r)$ by summability so only $r\ll MS$ enter for large $R_0$. The same split into the convergent tail and an $o(S)$ sum of logarithms for fixed $M$ proves the forbidden probability can be made arbitrarily small.

To handle $Z$ sample $S\le s<2S$ and forbid also any $L+n\in Z$ at $1\le n\le K\ln(4MS)$. Take $S$ along a dyadic subsequence with
$$
        \frac{\ln(4MS)}{S}\#(Z\cap[MS,4MS])\longrightarrow0 .
$$
This exists for each fixed $M$, since for $S=2^j$ the quotients without the logarithm are summable in $j$ and $\sum 1/j=\infty$. Counting $s$ at each $n$ bounds the forbidden probability by $o(1)$. Thus at stage $j$ both forbidden probabilities can be kept below $2^{-j-4}$, simultaneously with the previous expected-weight bound. A union bound and Markov give a realization avoiding all the forbidden events. For (8) now use $K$ with $K\ln 2$ greater by at least three than the maximum of the two growth exponents. The extra shifted tail after $K\ln(4MS)$ is $o(1)$ in absolute value by polynomial growth. Therefore (8) holds with the corrected series in its hypothesis and exactly the original right side. Sections 3 and 6 give the claims.
