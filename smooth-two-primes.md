# A conditional strict return from two prime tests on four exponents

Let $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$,
$P_i=2P_{i-1}+a_i$ and $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$.
This gives an alternative to the [three affine prime tests](three-prime-return.md).
There are **only two primality requirements**. The parameters lie
on a sparse multiplicative set, so Dickson's conjecture for two
linear forms does not justify infinitude here. No claim of a
logical weakening of ordinary Dickson is intended.

## 1. The restricted prime-pair question

Put
$$
 A=97268380,\qquad B=78144110,\qquad
 D=2530\cdot31250,\qquad \mathcal S=\{2,5,11,23\}.
$$
Consider positive integers $x$ supported on $\mathcal S$, with
$$
       16\mid x,\qquad
       Dx\equiv1\pmod{27\cdot19\cdot257\cdot313\cdot37}.
                                                               \tag{1}
$$
Are both
$$
                    p=(Ax+1)/9,\qquad q=(Bx-1)/3               \tag{2}
$$
prime for infinitely many such $x$?

Every sufficiently large hit gives a strict unit-coefficient
two-step return at $n=Ax$, $v=Bx-1$. In fact
$$
 2a_n+a_{n+1}=2a_v+a_{v+1},\qquad
 P_{n-1}\equiv P_{v-1}\equiv0\pmod8,\qquad
                    v_2(a_n-a_v)=2.                            \tag{3}
$$
Thus the interior level is exactly three and both differences
are nonzero. If the starting level is $s=1+v_2(P_{n-1}-P_{v-1})$,
the levels are $(s,3,s+2)$ with $s\ge4$. The ending prefix and
tail differences equal four times the corresponding starting
differences, by the two-step recurrences.

At $\gg v/\ln v$ integer depths $.44v\le K\le.46v$ the
positions $n-1-K,v-1-K$ have odd current pairing by
[the prime translate argument](pair-split.md#4-obtaining-the-odd-pairing).
Indeed $n/v\to A/B<1.25$ so both positions are in
$[K+5,2K+2]$ at large sizes. The argument takes $v-1-K$
prime $3\bmod4$ and rules out odd half-totient on the other
position for all but a negligible fraction of these prime hits.
The interior level is visible at depth $K+1$. The [visibility bound](smooth-visibility.md) gives a
sufficient spacing condition on hits for seeing the outer levels
as well. It does not ensure their visibility at every hit.

## 2. Exact cancellation

For even $A,B$ and a positive integer $x$ supported on primes
common to $A$ and $B$, one has $\varphi(Ax)=x\varphi(A)$ and
$\varphi(Bx)=x\varphi(B)$. At prime hits (2) with $p,q>3$,
$$
 \begin{aligned}
 2\varphi(n)+\varphi(n+1)&=2\varphi(A)x+6(p-1)
               =(2\varphi(A)+2A/3)x-16/3,\\
 2\varphi(v)+\varphi(v+1)&=4(q-1)+\varphi(B)x
               =(4B/3+\varphi(B))x-16/3.
 \end{aligned}
$$
It suffices to solve $6\varphi(A)+2A=3\varphi(B)+4B$.
In our example
$$
 \begin{array}{c|c|r}
      &\text{factorization}&\varphi\\ \hline
 A&2^2\cdot5\cdot11\cdot23\cdot47\cdot409&33031680\\
 B&2\cdot5\cdot11\cdot23\cdot67\cdot461&26716800
 \end{array}
$$
gives this identity directly. Since $16\mid x$, we have
$v_2(q-1)=v_2((Bx-4)/3)=2$ and $16\mid a_n$, so
$v_2(a_n-a_v)=2$.

In fact the cancellation and middle increment calculation use
only the weaker conditions $8\mid x$, $Dx\equiv1\bmod9$ and
support on $\mathcal S$, together with the two prime tests.
Indeed $16\mid Bx$ already gives $v_2(q-1)=2$.

The construction uses the fixed-support exception in
[the two-hit obstruction](return-obstructions.md#3-the-remaining-cofactor-is-usually-a-third-prime-hit).
Here the equation for the cofactor has zero constant term,
allowing four free exponents.

## 3. Forcing the entering prefixes

Under (1) the values of $n,v$ at all the odd moduli there
are the values at the formal rational parameter $x_0=1/D$.
The six predecessors at $x_0$, after multiplication by $31250$,
have the following numerators.
$$
 \begin{array}{c|r|r}
 j&31250(n-j)&31250(v-j)\\ \hline
 1&2^2\cdot7\cdot257&-101\cdot313\\
 2&-2\cdot3\cdot19\cdot211&-37\cdot1699\\
 3&-2^3\cdot31\cdot223&-3^2\cdot10457
 \end{array}
$$
Only factors at the moduli in (1) are forced by this table.
We show that $v_2(\varphi(w-j))\ge5-j$ for $w=n,v$ and
$j=1,2,3$.

* For $n-1$ use $257$. For $v-1$ use $313$ with
  $v_2(313-1)=3$. Also $(v-1)/2\equiv3\bmod4$, so it
  has a prime factor $3\bmod4$, different from $313$.
* The odd integer $(n-2)/2$ is $7\bmod8$ and divisible by
  $3$ and $19$. Those two primes alone could give only residues
  $1,3\bmod8$. Thus a third odd prime divides it.
  For $v-2$ use $37$, together with the fact that
  $v-2\equiv-3\bmod11$ is a quadratic nonresidue and
  $37\equiv4\bmod11$ is a square. There is another odd prime.
* We have $n-3\equiv5\bmod8$. An odd integer with totient
  valuation at most one must be one or a power of a prime
  $3\bmod4$, which cannot give that residue. Also $v-3$
  is divisible by four and by three.

These inequalities give $8\mid P_{w-1}$ on expanding the
last three terms of the prefix. This proves (3).

## 4. No obstruction from any finite set of primes

The question is sparse but satisfies a simultaneous local test.
For **every** finite collection $T$ of primes, a positive
proportion of exponent vectors in $[0,L]^4$ satisfy (1) and
have both expressions (2) integral and coprime to all members of
$T$, as $L\to\infty$. The proportion may depend on $T$.

Indeed at the formal parameter $x_0$,
$$
        p_0=\frac{2^6\cdot11^2}{31250},\qquad
        q_0=\frac{-11^2}{31250}.
$$
These are units away from $\mathcal S$. Take $R$ a common multiple
of $18,256,312,36$ and of $r-1$ for $r\in T\setminus\mathcal S$.
Choose all four exponents of $x$ congruent to the negatives of
the respective exponents of $D$ modulo $R$, taking them large.
Then $Dx$ is an $R$-th power supported on $\mathcal S$. Euler's
theorem gives (1), including the modulus $27$, and $x\equiv x_0$
at every prime of $T$ outside $\mathcal S$. At three, (1) gives
integrality and reduction to $p_0,q_0\bmod3$ even after division
by $9,3$. At primes in $\mathcal S$ the factors $A,B$ ensure
units automatically. This proves the stated positive proportion.

In particular $\asymp_T(\ln X)^4$ candidates $x\le X$ survive
any fixed finite sieve. The lower bound follows by inscribing
an exponent box of side $c\ln X$ with $c$ small and the upper
bound by enclosing the parameters in a box of side
$\log_2 X$. Even on the subfamily $Dx=u^R$ the candidate
numerators $38446u^R+31250$ and $30887u^R-31250$ have no
nonconstant rational polynomial factorization. Their reversed
polynomials satisfy Eisenstein at $47$ and $67$, respectively.
None of these local or algebraic facts gives a prime-pair lower
bound. The infinitude question in Section 1 remains open.

## 5. An exact example without the forced predecessor classes

Under these weaker conditions there is a hit at
$$
 \begin{gathered}
 x=2^3 5^4 11^6=8857805000,\\
 p=95731593633988889,\qquad q=230728429426183333,\\
 n=861584342705900000,\qquad v=692185288278549999,\\
 K=311483379725347719 .
 \end{gathered}
$$
This example does not satisfy (1). We verify the entering
level directly. In this case
$$
 \begin{aligned}
  2(P_{n-1}-P_{v-1})
  &\equiv\sum_{j=1}^5 2^{j-1}
          (\varphi(n-j)-\varphi(v-j))\equiv32\pmod{64},\\
  a_n-a_v&=-84434339294983332,\qquad
  a_{n+1}-a_{v+1}=-2(a_n-a_v).
 \end{aligned}
$$
All terms further back vanish in the displayed congruence since
the totients are even. Thus all three levels **$5,3,7$** are
visible at depths $K,K+1,K+2$. At the two legal positions
$n-1-K$ is a multiple of four larger than four and $v-1-K$
is the prime $380701908553202279$ equal to three modulo four.
Their half-totients have opposite parities.

The [exact checker](experiments/adjacent/returns/smooth.py)
checks each required prime recursively by factoring its predecessor
and exhibiting a unit of full order. Such a unit forces primality
since its order is at most the totient, which is at most the
predecessor with equality only for primes. The checker also
verifies the factorizations of all ten preceding integers,
the levels, and the local arithmetic used in the construction.
Run from the repository root with
~~~sh
python3 -B experiments/adjacent/returns/smooth.py
~~~
