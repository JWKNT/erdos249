# Shorter gaps at almost every rough prime anchor

Write $a_i=\varphi(i)/2$, $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$,
$A_m(i)=\sum_{j=0}^{m-1}2^j a_{i-j}\bmod2^m$ and
$S=\sum_{n\ge1}2^{-n}\varphi(n)$.

Fix $0<\lambda<1/4$ and $\kappa>(1-\lambda)\ln 2$.
For a large integer $X$ put
$$
  L=\ln X,\quad V=\ln L,\quad H=\lceil e^{\kappa L/V}\rceil .
$$
Use the primes $p\in[2.46X,2.51X]$ with $p\equiv3\bmod8$,
$a_{p-1}$ even and every prime factor of $a_p=(p-1)/2$ greater
than $X^\lambda$. There are $\gg_\lambda X/L^2$ such primes
by the [lower sieve](one-bit-unit.md#1-a-short-interval-of-rough-shifted-primes).

**Theorem.** Except for $O(Xe^{-cL/V})$ of these primes for
some $c>0$, for every $1\le M\le\lceil\log_2 X\rceil$ there
exist $p-H\le i<p$ with $a_i$ even, coprime positive $A,B$,
and $1\le m\le M$ with
$$
 \begin{aligned}
  A A_m(p)-B A_m(i)&\equiv2^{m-1}\pmod{2^m},\\
  |A s_p-B s_i|&\le1,\qquad \max(A,B)\ll X^2/2^M.             \tag{1}
 \end{aligned}
$$
For nondyadic $S$ one can require strict inequality in the
error. For rational $S$ with odd denominator part $q$, the
minimum is eventually exactly $1/q$ at these primes, already
with $m=1$ and height at most $2qX$. There are $\gg X/L$
legal depths giving odd current pairing for each pair by the
[two-position sieve](pair-split.md#4-obtaining-the-odd-pairing),
putting a prime current position on an odd coefficient.

Thus any $\kappa>\tfrac34\ln 2$ is available, compared with
$\tfrac32\ln 2$ in the [absolute bound of one](one-bit-unit.md).
The gain comes from counting the prime supports of two neighboring
integer coordinates **jointly** and allowing some prime factors
on each side of a coloring to be shared.

## 1. A counting bound independent of the denominator

Let $\omega(n)$ count distinct prime divisors. Exclude
$O_\eta(X^{1-c_\eta})$ primes $p$ for any fixed $\eta>0$.
At all remaining primes the following estimate holds simultaneously
for every choice of positive integers $D\ll X$, $g\mid a_p$ and
coprime $b,c\le 2DX/g$ with
$$
                 2c-b=D a_p/g.
$$
Write $u=\ln(X/g)/L$, $\tau=\ln D/L$. Then
$$
              \omega(bc)\le (u+2\tau+\eta)L/V .                \tag{2}
$$
Here $u\ge-O(1/L)$ and replacing negative $u$ by zero only
weakens the bound.

To prove this, put the parameters in boxes
$u_0\le u\le u_0+\delta$, $\tau_0\le\tau\le\tau_0+\delta$
of fixed small side $\delta<\eta/10$. The number of ordered
pairs $b,c\le W=2X^{u_0+\tau_0+2\delta}$ with
$\omega(bc)\ge l$ is at most
$$
               W^2\frac{(2\sum_{r\le W,\ r\ {\rm prime}}1/r)^l}{l!}.
$$
Indeed choose $l$ prime factors, assign each to one coordinate
and count multiples. For $l=\lceil(u_0+2\tau_0+\eta)L/V\rceil$
this is at most $X^{u_0+4\delta-\eta+o(1)}$ by Mertens' theorem
and the factorial bound. Start the boxes at $u_0=-\delta$
and $\tau_0=0$, so $l\asymp_\eta L/V$.

Each pair with $2c>b$ permits $X^{o(1)}$ choices of $D$, since
$D\mid 2c-b$ and the divisor bound applies to this nonzero
integer of polynomial size. For each of those choices and
$g\le X^{1-u_0}$, the formula
$p=1+2g(2c-b)/D$ specifies at most one prime. The total over the
finitely many boxes is $O_\eta(X^{1-c_\eta})$, proving (2).

## 2. A small cross gcd

Choose constants
$$
        (1-\lambda)\ln2<\kappa_1<\kappa_2<\kappa .
$$
In an interval of length $H$, take at least $e^{\kappa_2 L/V}$
of our nonexceptional primes. Suppose each carries positive
coordinates $b_p,c_p\le2DX$, with a common $D\ll X$, satisfying
$$
           2c_p-b_p=D a_p,\qquad
           g_p=\gcd(b_p,c_p)\mid a_p.
$$
We claim that some $p\ge r$ in the set satisfy
$$
               \gcd(b_p,c_r)\le\max(1,DX^{-\epsilon})          \tag{3}
$$
for fixed sufficiently small $\epsilon,\eta>0$.

A unit $g_p$ gives (3) directly. Otherwise $g_p>X^\lambda$.
The $a_p$ are pairwise coprime since their differences are
smaller than $X^\lambda$. Join two indices if a prime in the
gcd at one divides either coordinate at the other. Each
$b_pc_p\ll X^4$ meets only $O_\lambda(1)$ of these disjoint
prime supports, so the graph on any subset has bounded average
degree. Greedy independent selection keeps a positive fraction
of the primes. For this subset no factor of any $g_p$ can occur
in a cross gcd at distinct indices.

Ignore all primes in those gcds. At each remaining index
the two remaining supports are disjoint. Write $K_p$ for
their total size and put $u=\max(0,\ln(X/g_p)/L)$.
By (2) applied to $b_p/g_p,c_p/g_p$,
$$
 K_p\le (u+2\tau+\eta)L/V,\quad u\le1-\lambda,\qquad
 \sum_{\ell}\ln(\ell^{e_\ell})\le 2(u+\tau)L+O(1) .
$$
Here $\ell^{e_\ell}$ is the full power in its coordinate,
and the sum runs over the remaining support at this index.

Give each remaining prime an independent fair red or blue
color. At one index count the blue factors of $b_p$ and
the red factors of $c_p$ as errors. The aim is to keep the product of the blue prime
powers at $b_p$ and the red prime powers at $c_r$ below the
bound in (3) for a pair $p>r$. This controls the cross gcd
since every common prime is an error on at least one side.
We first bound the product of all errors at one index, then
match the split of this budget between the two coordinates.

If $\tau\le2\epsilon$ require zero errors.
Otherwise put
$$
                z=\frac{\tau-2\epsilon}{2(u+\tau)} .
$$
At the individual index, temporarily give each prime its
error color independently with probability $z$. The expected
logarithm of the error product is at most
$(\tau-2\epsilon)L+O(1)$. By Markov's inequality the chance
it is at most $(\tau-3\epsilon/2)L$ is bounded below by a
positive constant depending only on $\epsilon$. Impose this
bound on the total log weight of errors. After the fair coloring,
group retained indices according to the logarithm of the
blue part of $b_p$ in intervals of width $\epsilon L/2$.
There are $O_\epsilon(1)$ groups. For two indices in one
group the log of the blue part of $b_p$ plus the log of the
red part of $c_r$ is at most $(\tau-\epsilon)L$, as required.
Here and throughout these color counts ignore the removed
prime supports.

## 3. Cost of the coloring

Set $z=0$ when $\tau\le 2\epsilon$, and let
$\mathcal H(z)=-z\ln z-(1-z)\ln(1-z)$ with $0\ln0=0$.
At one index the probability under fair coloring of passing
the stronger bound is at least
$$
        \exp\big(-K_p(\ln2-\mathcal H(z))-o(L/V)\big).          \tag{4}
$$
Indeed under the temporary probabilities the number of errors
differs from $zK_p$ by at most $(L/V)^{2/3}$ with probability
$1-o(1)$ by Chebyshev. The stronger bound therefore holds at
some such count. At a fixed count, the conditional chance of
passing may depend on the log weights, but averaging over
those counts gives at least one with conditional chance bounded
below. The conditional law is uniform over subsets of that
size in either coloring. The binomial coefficient estimate
and uniform continuity of $\mathcal H$ give (4), using the
zero-error event directly for $K_p=o(L/V)$ or $z=0$.

For $0\le x\le1$,
$$
            \ln2-\mathcal H((1-x)/2)\le x^2\ln2 .
$$
Indeed the series on the left is
$\sum_{j\ge1}x^{2j}/(2j(2j-1))$ with sum $\ln2$ at $x=1$.
At $\epsilon=\eta=0$, taking $x=u/(u+\tau)$ gives
$$
 (u+2\tau)\left(\ln2-\mathcal H\left(\frac{\tau}{2(u+\tau)}\right)\right)
             \le (u+2\tau)\frac{u^2\ln2}{(u+\tau)^2}
             \le u\ln2.
$$
At the origin use zero by continuity. Taking $\epsilon,\eta$
small makes $(u+2\tau+\eta)(\ln2-\mathcal H(z))<\kappa_1$
uniformly for $0\le u\le1-\lambda$, $0\le\tau\le 2$.
This follows by continuity off any neighborhood of the origin,
and the bound $(u+2\tau+\eta)\ln2$ near it. The expected number
kept tends to infinity by (4). Hence a group with at least
two indices exists for some coloring, proving (3).

## 4. Applying the gcd bound at failed anchors

For fixed $M$, call a prime bad if it cannot serve as the
anchor in (1), asking for strict inequality when $S$ is
nondyadic. We handle failure of the separate rational
assertion independently at the end.

Partition the prime interval into pieces of at most $H$ consecutive integers.
If any piece has at least $e^{\kappa_2 L/V}$ nonexceptional
bad primes, take the last of them $p_0$ and discard the primes
within $20\log_2 X$ of it and the first four positions.
This leaves at least half the original count. Section 2 works
with this constant factor loss. All the following pairs use
anchors among the bad primes and partners in the same piece.

For the absolute height assertion take
$$
 Q=16X,\qquad T=\lceil 2^{10}Q\max(1,X2^{8-M})\rceil .
$$
Test $p_0$ against every multiple of four preceding it in the
piece. If it fails the required bound, all these trials in
particular fail to give strict error below one. The
[backward determinant proof](height-precision.md#2-a-determinant-divisible-by-the-full-modulus)
with $J=4$ and tolerance one gives an odd $1\le D\le32Q$
and integral coordinates $h_j$ from the first multiple of four
through $p_0$, with
$$
 \begin{aligned}
  h_j&=2h_{j-1}-D a_j,\qquad h_j+D A_M(j)\equiv0\pmod{2^M},\\
  D s_j-h_j&=2^{j-p_0}(D s_{p_0}-h_{p_0}),\qquad
                        |D s_{p_0}-h_{p_0}|\le128X/T.
 \end{aligned}                                                 \tag{5}
$$
The gap and precision argument at tolerance one is also given
in [the height corollary](one-bit-unit.md#5-an-absolute-bound-of-one-at-linear-height-with-a-choice-of-bits).
Divide out the common gcd with $D$, the same at every index
since $D$ is odd. The congruences are preserved.

Take $b_p=h_p,c_p=h_{p-1}$ at every retained bad prime.
These are positive and at most $2DX$ by (5), with $b_p$ odd
and $c_p$ even. Their gcd divides $a_p$ since it is coprime
to $D$. Use (3) to choose $p\ge r$ and put $i=r-1$,
$g=\gcd(b_p,c_r)$. We have $p-i\le H$ by construction. Failure at the
bad prime $p$ tested against $i$ gives coprime $u,v\le Q$
with $|u s_p-v s_i|\le8X/T$ and $u A_M(p)=v A_M(i)\bmod2^M$
by the [small approximant argument](height-precision.md#1-a-list-of-test-indices).
Thus $u b_p-v c_r$ is divisible by $2^M$ and has magnitude at
most $(32Q\cdot8+2Q\cdot128)X/T<2^M$. It vanishes, so
$b_p/g=v,c_r/g=u$.

The [two Bézout signs](one-bit-unit.md#4-choosing-the-sign-in-bzouts-identity)
now give positive coprime $A,B\le Q$, $A$ odd, satisfying
$$
        D(A s_p-B s_i)=\pm g+
                    (A-2^{i-p}B)(D s_p-h_p).
$$
For both signs the perturbation coefficient is positive.
Indeed $A b_p-B c_r=\pm g$ and the recurrence give
$2^{p-i}A-B=(A D\sum_{j=i+1}^p2^{p-j}a_j\pm g)/c_r>0$
since $g\le D$ and $a_p>1$. The perturbation is $o(1)$ by
the buffer below $p_0$. Choosing the opposite sign yields
error at most $g/D\le1$ and the one-bit midpoint. Equality
requires $g=D$, hence $D=1$ by (3), and zero perturbation,
so $s_p$ is integral and $S$ dyadic. This contradicts failure.

For the separate rational assertion repeat the count of bad
primes using only failure to attain $1/q$ at one bit and
height $2qX$. Use $D=q,h_j=q s_j$ directly. Then (3) gives
$g=1$ for large $X$, and the Bézout solutions have height
at most $2qX$ with zero perturbation. Conversely the
[tail congruence](pair-split.md#2-when-the-equality-persists)
implies a lower bound $2^{m-1}/q$ on the absolute error of
any midpoint in (1).

Thus each piece has at most $e^{\kappa_2 L/V}$ nonexceptional
failures per test. Summing over $O(X/H)$ pieces, adding the
exceptional primes from (2) and allowing $O(L)$ values of $M$
proves the asserted bound after taking $c$ small enough.
