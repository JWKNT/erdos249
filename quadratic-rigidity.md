# Uniqueness of the nonzero residual in a quadratic construction

The [quadratic example](quadratic-gap-two.md) has two semiprime
cofactors at $n,n-1$ and two prime cofactors at $n-2,n+1$.
We prove a converse **for this layout**. The proof includes a
[finite computation](experiments/adjacent/returns/rigidity.cpp).
It makes no assumption on the distribution of primes.

Let $n$ be a quadratic polynomial in one parameter with positive
leading coefficient. Prescribe fixed positive integral multipliers
$A,B,C,D$ and factorizations over the rationals
$$
 n=A p q,\qquad n+1=B Q,\qquad n-2=C P,\qquad n-1=D r s,       \tag{1}
$$
where $p,q,r,s$ are nonconstant affine polynomials with positive
slopes and $P,Q$ are quadratic. Assume $p\ne q$, $r\ne s$.
Use the totients predicted by multiplicativity when all six
values are distinct primes larger than the multipliers and three.
Suppose the two expressions
$$
        2\varphi(n)-\varphi(n-1),\qquad
        2\varphi(n-2)-\varphi(n+1)                              \tag{2}
$$
agree identically with these substitutions and are not identically
zero. Require that at some integral parameter the six cofactors
are integers coprime to six.

Then
$$
               (A,B,C,D)=(64,81,6,1)
$$
and the two residuals are **identically 48**. In particular any
fixed construction (1) producing infinitely many nonzero-residual
returns at prime hits must have these multipliers. This does not
classify isolated hits. [The layout argument](quadratic-layouts.md)
allows both semiprimes to move and includes prime squares.
The example shows that the conclusion is attained at a strict
return with odd pairing. Infinitely many actual prime hits are
still unproved.

## 1. A square discriminant

Write $f(m)=\varphi(m)/m$. Comparing quadratic coefficients gives
$$
                 2f(A)+f(B)=2f(C)+f(D).
$$
Here replacing $\varphi(pq)$ by $(p-1)(q-1)$ affects only the
lower terms relative to $pq$. The
[gap-two slope argument](gap-two-return.md#3-classification-at-gap-two)
applies unchanged. A prime greater than three cannot be shared
between offsets, and the largest such prime would survive in just
one denominator. The possible positions of two and three then
give $n=2\bmod6$ and
$$
 A=2^a,\quad B=3^b,\quad C=2^c3^d,\quad D=1,\qquad
 \min(a,c)=\min(b,d)=1
$$
with positive exponents. These conditions on $n$ refer to the
parameter giving compatible divisibilities.

The right side of (2) is the constant
$$
        E=2(3^{b-1}-2^c3^{d-1}-1).
$$
On the left, $rs=A p q-1$ gives $r+s-A(p+q)+A=E$. Eliminate
$q$ to obtain
$$
                 (r-p)(p-s)=(A-1)p^2+(E-A)p+1 .                \tag{3}
$$
Since $p$ is a nonconstant affine coordinate, the polynomial
on the right splits over $\mathbb Q$. Its discriminant
$(E-A)^2-4(A-1)$ must be the square of an integer. Equivalently
there are positive integers $u\le w$ and $\epsilon\in\{1,-1\}$
such that
$$
   uw=A-1,\qquad E=A+\epsilon(u+w)=(u+\epsilon)(w+\epsilon).
                                                                    \tag{4}
$$
Indeed the monic polynomial with sum of roots $|E-A|$ and
product $A-1$ has integral roots. In particular $E>0$, so
$b>1$, $d=1$. If $u=1$, then $E=2A$ and
$3^{b-1}=2^a+2^c+1$. Since one of $a,c$ equals one, this is
impossible modulo three. Hence $3\le u\le w$, $a\ge4$ and $c=1$.

Now $uw=-1\bmod4$, so $8\mid E$ by (4). Since $E=6(3^{b-2}-1)$,
$b$ must be even and at least four. Also $3\mid E$ but $9\nmid E$.
If $a$ were odd, $uw=1\bmod3$ would force $u=w\bmod3$ and
(4) would contradict this exact divisibility. We have reduced to
$$
   a=2j,\qquad b=2k+2,\qquad A=4^j,\qquad E=6(9^k-1)
$$
where $1\le k<j$ since $3^{2k+1}<4^j+3$.
We will show that
$$
     (6(9^k-1)-4^j)^2-4(4^j-1)
                          \quad\text{is a square}                \tag{5}
$$
only at $(j,k)=(3,1)$ for the exponents in question.

## 2. An explicit bound for the exponents

Put $h=1+\ln(2j)$. We use
[Matveev's bound, Theorem 2 in Integers 13 (2013), A33](https://math.colgate.edu/~integers/n33/n33.pdf#page=3)
for positive rational numbers. For a nonzero product difference
$\Lambda=\prod_{i=1}^t\gamma_i^{b_i}-1$ with nonzero integer
exponents $|b_i|\le2j$, this gives
$$
 \ln|\Lambda|>
   -1.4\cdot 30^{t+3}t^{4.5}h\prod_{i=1}^t H_i ,
$$
where for a reduced fraction $x/y>0$ we can take
$H_i=\max(\ln\max(x,y),.16)$.

First use $2,3$. From (4),
$$
 0<|3^{2k+1}2^{1-2j}-1|
     =\frac{|6+\epsilon(u+w)|}{A}\le\frac4u.
$$
The inequality uses $u^2<A$ and $u\ge3$. The left side is
nonzero by unique factorization. Since
$1.4\cdot30^5\,2^{4.5}\ln2\ln3<10^9$ this gives
$\ln u<\ln4+10^9h$.

Now include the rational number $u/(u+\epsilon)$ with exponent
one. The corresponding difference is
$$
 \Lambda=3^{2k+1}2^{1-2j}\frac{u}{u+\epsilon}-1
        =\frac{6u+\epsilon(u^2-1)}{(u+\epsilon)A}.
$$
It is nonzero since the numerator quadratics have discriminant
40, and $|\Lambda|\le5u/A$. The third height is at most
$\ln(u+1)$. Since $1.4\cdot30^6\,3^{4.5}\ln2\ln3<2\cdot10^{11}$,
$$
 2j\ln2<\ln(5u)+2\cdot10^{11}h\ln(u+1)<5\cdot10^{20}h^2 .
$$
Consequently $j<10^{25}$. Indeed $j/(1+\ln(2j))^2$ is increasing
for $j\ge2$, and the inequality already fails at $10^{25}$.

## 3. The exponent sieve

Put $L=27720=2^3 3^2\cdot5\cdot7\cdot11$. For a multiple $m$
of four define $T_m$ by the following two alternatives on
$(j,k)\bmod m$.
$$
 \begin{array}{c|cc}
      &j&k\\\hline
  1 &3\bmod(m/2)&1\bmod m\\
  2 &1\bmod(m/4)&-1\bmod m
 \end{array}
$$
There are six residue pairs for the moduli used here. The
computation verifies two implications for **each prime
$13\le r\le149$** assuming (5).
$$
  \begin{aligned}
     r\nmid jk &\quad\Longrightarrow\quad (j,k)\in T_{Lr},\\
     (j,k)\in T_L &\quad\Longrightarrow\quad (j,k)\in T_{Lr}.
  \end{aligned}                                                  \tag{6}
$$
The two checks handle zero exponents modulo the test primes.
The product $\prod_{13\le r\le149,\ r\text{ prime}}r$ is
greater than $10^{53}$, while $jk<10^{50}$.
Thus some $r$ does not divide $jk$, giving $(j,k)\in T_L$ by
reduction. The second implication then applies at every $r$.
The two alternatives are distinct already modulo $L$, so either
every $r$ divides $k+1$, impossible by size, or every $r$ divides
both $k-1$ and $j-3$. Hence $j=3,k=1$. In this case the square
in (5) is four, and (3) factors as $(7p-1)(9p-1)$.

### Reproducing the finite step

For a modulus $m$ and any prime $\ell=2d+1$ with $d\mid m$
and $\ell>3$, Fermat's theorem shows that $4^j,9^k\bmod\ell$
depend only on $j,k\bmod m$. Reject a pair only when the
expression in (5) is a nonsquare modulo such a prime. Retain zero
as a possible square.

* For the first implication begin with $m=r$ and both coordinates
  nonzero modulo $r$. Lift successively by factors
  $2,2,2,3,3,5,7,11$ to $Lr$. At a lift by $q$ try all $q^2$
  pairs over every surviving pair. Test only the new divisors
  $d$ at each step. If needed continue with factors $2,2,3,5$
  until every survivor projects into $T_{Lr}$.
* For the second implication lift the six pairs of $T_L$ directly
  to $Lr$ by trying all $r^2$ choices, including those with a
  coordinate zero modulo $r$. Use the new divisors only and check
  membership in $T_{Lr}$ for every survivor.

The [C++17 verifier](experiments/adjacent/returns/rigidity.cpp)
tests small primes by trial division and checks squares by direct
tables or Euler's criterion. All tested moduli are at most
$60\cdot149L$ and the prime moduli below $5\cdot10^8$. Products
of two residues and the squares of differences fit signed 64 bits.
The [output](experiments/adjacent/returns/rigidity.tsv) records the
extra lifting factor and both survivor counts. Run from the root with

~~~sh
cd experiments/adjacent/returns
c++ -O3 -std=c++17 rigidity.cpp -o /tmp/rigidity249
/tmp/rigidity249 | diff -u rigidity.tsv -
~~~
