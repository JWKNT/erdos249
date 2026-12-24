# Variable gaps with two semiprimes and sublinear increments

This companion to [the gap-two construction](quadratic-gap-two.md)
gives a different family at every gap
$$
       g=C+4,\qquad C=2^\gamma,\qquad
       \gamma\ge5,\qquad \gamma\equiv1\pmod4 .
$$
The residual is $-2C-4$. The two half-totient increments are
of order $\sqrt n$ for each fixed gap. Schinzel's hypothesis H
for six polynomials would give strict drops at levels
$(g,3,g+2)$ with odd pairing and arbitrarily large centers.
There is a finite example at gap $36$ with levels $(5,3,7)$
and odd pairing. All infinitude assertions below are conditional.

## 1. Factorization

Choose the parameter $k$ and put
$$
 \begin{gathered}
    p=16k+C+3,\qquad q=39k+13C/4+9,\\
    r=13p-4,\qquad s=12k+C+3,\\
    n=4pq,\qquad v=n-g,\qquad P=v/C,\qquad Q=n+1.
 \end{gathered}
$$
The key identities are
$$
          rs=v+1,\qquad r+s=4(p+q)-3C-10 .
$$
They follow from $r-p=4(3p-1)$ and $p-s=(p-C-3)/4$, whose
product is the factorization obtained by eliminating $q$.

For simultaneous large prime values of $p,q,r,s,P,Q$,
multiplicativity gives the nonzero residual
$$
 \begin{aligned}
  2\varphi(n)-\varphi(v+1)
    &=4(p-1)(q-1)-(r-1)(s-1)=-2C-4,\\
  2\varphi(v)-\varphi(n+1)
    &=C(P-1)-(Q-1)=-2C-4.
 \end{aligned}
$$
Write $a_j=\varphi(j)/2$, $P_2=0$, $P_j=2P_{j-1}+a_j$,
$s_j=\sum_{i\ge1}2^{-i}a_{j+i}$,
$\Delta f_j=f_{n+j}-f_{v+j}$ and $M_j=1+v_2(\Delta P_j)$.
Then
$$
     2\Delta a_0+\Delta a_1=0,\quad
     \Delta P_1=4\Delta P_{-1},\quad \Delta s_1=4\Delta s_{-1}.
$$
We have $pq\equiv1\bmod2^{\gamma-1}$ because $P$ is odd,
so $p\equiv q\equiv3\bmod8$. Thus
$$
     \Delta a_0=(p-1)(q-1)-(C/4)(P-1)=-p-q+C/2+2,
                    \qquad v_2(\Delta a_0)=2.
$$
This gives the stated size and $M_0=3$ whenever $M_{-1}>3$.

At $C=32,k=2745702$ one gets $n=18817078012584388$ and
$K=7526831205033572$ with the claimed finite levels and pairing.
The [checker](experiments/adjacent/returns/quadratic_gaps.py) verifies the prime hits and
factors enough predecessors to evaluate the entering difference
modulo $32$. Run `python3 -B experiments/adjacent/returns/quadratic_gaps.py` alongside
[the first checker](experiments/adjacent/returns/quadratic.py) from the project root.

## 2. The prime conditions

To make $P$ an odd integer impose $pq\equiv1\bmod2^{\gamma-1}$
on $k$. There is a unique class since $pq-1$ has a unique root
modulo two and its derivative is odd. Indeed, at each step adding
$2^i$ toggles the next bit at a root modulo $2^i$.
On substituting this progression the polynomial $P$ has integer
coefficients. All six polynomials have positive leading coefficients.

To test irreducibility of $Q$ and $P$, the equivalent quadratics
$pq+1/4$ and $pq-(C+4)/4$ have discriminants
$$
          (13C+27)^2-624,\qquad (13C+51)^2+624.
$$
Each lies strictly between adjacent squares for $C\ge32$.
The linear polynomials are pairwise nonproportional.
In particular $16q-39p=13C+27$, and at $p=0$ we have $r=-4$
and at $s=0$ we have $p=C+3$. No root of $p,q$ coincides
with a root of $r,s$ by $rs=4pq-C-3$. The two quadratics have
different roots since $n+1$ and $n-g$ differ by $g+1$.

At two, the progression makes all values odd. At three take
$k=0$ locally since $C\equiv2\bmod3$. At five take $k=1$
since $C\equiv2\bmod5$. At seven the values
$C\equiv1,2,4$ allow $k\equiv6,0,1$ respectively by direct
substitution. At all primes above seven the product is a
nonzero polynomial of degree at most eight. Indeed the linear
forms have unit slopes except possibly at thirteen, where
$q=9$ and $r=-4$ locally. The product $pq$ is still nonconstant.
These checks prove admissibility.

## 3. Prescribing levels

The following elementary observation allows all extra congruences.
For any fixed integer $j$ the polynomial $n-j$ has a root
modulo every prime in some class $1\bmod D_j$. Take $D_j$
divisible by eight, the odd prime factors of its nonzero
discriminant and the prime factors of twice the leading coefficient.
Quadratic reciprocity makes the discriminant a square at those
primes. If it is zero, omit its prime factors. At every sufficiently
large such prime, none of the six prime candidates vanish at that
root provided $j\notin\{0,-1,g,g-1\}$. This follows from the
identities in Section 1.

For $j\in[1,g-2]\cup[g+1,2g]$ choose separate large primes
$1\bmod 2^{g+1}D_j$ by Dirichlet's theorem and impose the
corresponding roots. Then $2^g\mid a_{n-j}$ for all these shifts.
The Chinese remainder theorem leaves an admissible progression.
At any large prime hit,
$$
         \Delta P_{-1}\equiv 2^{g-2}(2a_v+a_{v+1})\pmod{2^g}.
$$
Here $a_v=(C/4)(P-1)$ is divisible by $16$. Both $r,s$ are
$3\bmod8$ by $r=13p-4$ and $rs=v+1\equiv1\bmod8$, so
$v_2(a_{v+1})=1$. This gives $M_{-1}=g$ and $M_1=g+2$.
The [prime translate argument](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg n/\ln n$ depths $.38v\le K\le.40v$ with odd
pairing on $n-1-K,v-1-K$ and all three levels visible.

## 4. Real differences

One can impose simultaneously
$$
            \varphi(w)/w\le4^{-g}\quad
       (v+2\le w\le n-1\ \text{or}\ n+2\le w\le n+1+2g).
$$
For each shift take a fresh finite set of the permissible primes
in Section 3 whose factors $1-1/l$ have product at most $4^{-g}$.
The reciprocal sum in each fixed class $1\bmod D_j$ diverges by
the prime number theorem in progressions. Impose the roots again.
For each fixed gap, Schinzel's hypothesis H would supply arbitrarily
large simultaneous prime values on the resulting progression.

Choosing the centers sufficiently large for each successive gap
gives $s_{n+1}=O(n4^{-g})$ and
$$
 \Delta s_1
 = (1-2^{-g})s_{n+1}
    -\sum_{j=1}^{g-2}2^{-j}a_{v+1+j}
    -2^{-g}(2a_n+a_{n+1})
 =-(1+o(1))n2^{-g}.
$$
Here $2a_n+a_{n+1}=n+O(\sqrt n)$ for large $k$ at fixed $C$.
The other differences are $\Delta s_{-1}=\Delta s_1/4$
and $\Delta s_0=\Delta s_1/2-\Delta a_0$.
In particular all three are $o(n)$ along the chosen sequence,
and both outer normalized differences are
$-(1/4+o(1))n4^{-g}$. There is no upper bound on $n$ relative
to $g$ here to make these normalized errors tend to zero.

## 5. Approaching zero from either side at a fixed gap

An extra prime test allows a different conclusion under the same
qualitative hypothesis H. Fix **one** of these gaps $g$ and any
tolerance $\epsilon>0$. For either prescribed sign, we can obtain
arbitrarily large hits at that gap with the levels $(g,3,g+2)$,
odd pairing and
$$
                     0<\pm\Delta s_1<\epsilon n.                \tag{3}
$$
In particular all three real differences can be $o(n)$ along a
sequence for this one gap. The scale of the middle increment stays
$\asymp_g\sqrt n$.

Indeed set $b=1-2^{-g}$. The identity in Section 4 gives
$$
  \frac{\Delta s_1}{n}
   = \frac b4 f(n+2)-2^{-g}+
      \frac b{2n}\sum_{h\ge2}2^{-h}\varphi(n+1+h)
      -\frac1n\sum_{h=1}^{g-2}2^{-h}a_{v+1+h}
      +O_g(n^{-1/2}),\qquad f(y)=\varphi(y)/y.
$$
Choose $0<\eta<\min(\epsilon/10,2^{-g}/10)$.
We will arrange
$$
              3\eta<\pm\big(b f(n+2)/4-2^{-g}\big)<4\eta.       \tag{4}
$$
All later terms can then be treated by upper bounds.

The seventh prime candidate is $(n+2)/D$ with a fixed multiplier
$D$ chosen as follows. Start with an integer $k_0>0$ satisfying
the classes at $2,3,5,7$ in Section 2. At each of those primes
keep the valuation of $n(k_0)+2$ fixed by restricting $k$ to
a sufficiently fine congruence class. Let $D_0$ be the part of
$n(k_0)+2$ on these four primes, so $f(D_0)\ge8/35$. As a
polynomial in $k$, $n+2$ is irreducible. In fact the discriminant
of $pq+1/2$ is $(13C+27)^2-1248$, strictly between
$(13C+25)^2$ and $(13C+26)^2$ for $C=32$ and strictly between
$(13C+26)^2$ and $(13C+27)^2$ for $C\ge512$.

By the root argument in Section 3, $n+2$ has simple roots
modulo arbitrarily large primes in a fixed progression with
divergent reciprocal sum. Multiply $D_0$ by a finite product
of distinct such primes to obtain $D$ satisfying (4) with
$f(D)$ in place of $f(n+2)$. More explicitly, both target
intervals for $f(D)$ are strictly inside $(0,8/35)$. Start
beyond a prime cutoff making each decrease smaller than the
interval length and stop upon entering the interval.
At each selected prime impose divisibility of $n+2$ exactly
once by choosing a lift of a simple root modulo the prime
squared. None of the first six candidates vanish there, by
taking the primes larger than $g+2$ and the fixed multipliers.

Apply the level conditions of Section 3 with fresh primes.
Choose $J$ large enough that $2^{-J}<\eta/8$. As in Section 4
force $f(w)<\eta/8$ on $v+2\le w\le n-1$ and
$n+3\le w\le n+1+J$, again with fresh primes. Every imposed
shift is different from $n+2$, so all the new primes may be
chosen to keep $n+2$ a unit. Take the progression step divisible
by all the indicated prime powers and by the denominators.
The seventh polynomial then has integer coefficients and stays
a unit at every prime dividing the step. At remaining primes
$\ell\ge11$, the product of the seven polynomials is nonzero
modulo $\ell$ by Section 2, and its degree is at most ten.
The extra quadratic has no common root with any of the other
polynomials, by the offset identities. This proves admissibility.

At sufficiently large simultaneous prime hits $f(n+2)$ tends
to $f(D)$, so (4) holds. The two explicit sums following
$-2^{-g}$ in the display above have combined absolute contribution
below $\eta$ by the imposed bounds and the geometric tail. This
proves (3). Since $\Delta s_{-1}=\Delta s_1/4$ and
$\Delta s_0=\Delta s_1/2-\Delta a_0$, the other two differences
are sublinear on choosing $\epsilon\to0$ and increasing the
centers. The argument gives no control of $\epsilon$ in terms of
the size of the first prime hit.
