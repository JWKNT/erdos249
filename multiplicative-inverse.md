# An integral Laurent right inverse for consecutive totients

The [multiplicative determinant](multiplicative-minors.md) gives
a nonzero polynomial minor. Here we show that the full set of maximal
minors generates the unit ideal, after adjoining inverse monomials.
The coefficients are integral. The argument works in every
characteristic, including two.

One application is an exact identity on a family of reciprocal starts.
It leaves a single freely varying input at a designated offset and
cancels all other offsets in a prescribed block, identically in the
parameter. An [explicit construction on a larger interval](multiplicative-explicit.md)
gives size bounds for the slopes. We give the result directly for the series and
specify which paired conclusions follow.

## 1. Statement

Put $a(n)=\varphi(n)/2$ for integers $n\ge3$. Let $d$ be any positive
integer and set
$$
        H=33d,\qquad
        \mathcal R=\mathbb Z[x_p:p\le H+d][x_p^{-1}:p\le\sqrt H].
$$
Here $p$ ranges over primes. For a positive rational $u$ supported on these primes with denominator supported on primes through $\sqrt H$, write
$[u]=\prod_p x_p^{v_p(u)}$. Consider the matrix
$$
 A_{j,l}=a(j+l)[j+l],\qquad
          0\le j<d,\quad 3\le l\le H .                         \tag{1}
$$
**Theorem.** There exists a matrix $B$ over $\mathcal R$ with
$AB=I_d$. In particular (1) has full row rank for every assignment
of field elements to its variables with $x_p\ne0$ for $p\le\sqrt H$.
The larger variables may vanish.

The length $H$ controls the starting offsets. It does not bound the exponents in
the inverse.

## 2. Consequences of a rank defect

Fix an algebraically closed field and a specialization as in
the theorem. Write $f(n)$ for the image of $a(n)[n]$. If the rows
are dependent, then for some $0\le j_0\le j_1<d$ and coefficients
$c_j$ with $c_{j_0}c_{j_1}\ne0$,
$$
             \sum_{j=j_0}^{j_1}c_j f(l+j)=0
                         \qquad(3\le l\le H).
$$
This gives a doubly infinite sequence $F$ over the field agreeing
with $f$ throughout $[d+3,H]$, with the dimension of the span of
all its integer translates at most $d-1$. Indeed the recurrence on
$[3+j_0,H+j_1]$ of order $j_1-j_0$ extends in both directions
using the nonzero end coefficients. For order zero take $F=0$.

For such sequences write $T$ for the shift $TF(n)=F(n+1)$
and $D_p F(n)=F(pn)$. The span of translates of $D_p F$ has
dimension at most that for $F$ by $TD_p=D_p T^p$. Multiplying
by a sequence of period $p$ increases the dimension by at most
a factor of $p$, by spanning with products of translates.
A sequence of dimension at most $s$ vanishing on $s$ consecutive
positions is identically zero. This follows by applying
Cayley–Hamilton to the shift on its span, where the shift is
invertible.

In characteristic two use $D_3 F$. For $3n\ge3$ we have
$$
         a(3n)\text{ odd}\quad\Longleftrightarrow\quad
                      n=3^k\ \text{or}\ 2\cdot3^k,\quad k\ge0 .
$$
In fact the prime three contributes exactly one factor of two to
the totient, leaving room for no other odd prime factor or factor
four in the input. Choose $N$ a power of three in $[3d,9d)$.
The $d-1$ entries before $N$ in $D_3 F$ vanish and its entry at $N$
is nonzero. All these positions lie in the agreement range after multiplication
by three. This is impossible by the dimension bound.

## 3. Dilation forces many distinct frequencies

Suppose the characteristic is zero or an odd prime $r$. The sequence
$F$ is nonzero since the agreement interval contains a power of
two $2^k$ with $a(2^k)=2^{k-2}$. For this proof also define the
specialized $f(n)=\varphi(n)[n]/2$ at $n=1,2$ in the field.

We adapt the [prime removal argument](odd-interpolation.md)
to the specialized monomials. Use the primes $p$ in increasing
order for which $p$ and $p-1$ are nonzero in the field.
If $P$ is the product of those already used, the next prime satisfies
$$
                    p(p+1)\le33\varphi(P)                       \tag{2}
$$
as an inequality of integers. In positive characteristic this is
the [elementary prime bound](odd-interpolation.md#3-an-elementary-uniform-bound-for-the-primes).
In characteristic zero it follows from the same bound by taking
a characteristic larger than the primes being considered.

For each chosen prime write $h_p(n)=p-1+\mathbf1_{p\mid n}$.
We propagate the dilation identities
$$
                  F(pn)=x_p h_p(n)F(n)                          \tag{3}
$$
to **all** integer $n$ for successive primes until
$\varphi(P)\ge d$. The first prime is two. By multiplicativity
(3) holds from $d+3$ through $\lfloor H/2\rfloor$, more than
$3(d-1)$ consecutive positions. The translate dimension of the
difference is at most $3(d-1)$, proving (3) everywhere for two.
Descending by that identity extends agreement of $F$ and $f$
to $1\le n\le H$. Here $2n\le H$ for $n<d+3$, and $h_2$ is
invertible everywhere.

Suppose we have proved (3) for the primes dividing $P$.
Let $V(n)=F(Pn)$. Multiplying (3) for distinct primes gives
$$
 V(n)=[P]\prod_{p\mid P}(p-1+\mathbf1_{p\mid n})F(n),\qquad
                    V(Pn)=P[P]\,V(n).
$$
Thus $V$ is nonzero. On its finite-dimensional translate span the
set $\Lambda$ of eigenvalues of $T$ consists of nonzero elements.
The eigenvalues for $D_P V$ are among $\{\lambda^P:\lambda\in\Lambda\}$,
since the translate span of $D_P V$ is the image under $D_P$ of
the span of $T^{jP}V$, $j\in\mathbb Z$, intertwining $T^P$ with $T$.
But $D_P V$ is a nonzero scalar multiple of $V$. Hence
$\lambda\mapsto\lambda^P$ permutes $\Lambda$. Every $\lambda$ has
finite order prime to $P$, since $\lambda^{P^k}=\lambda$ for some $k>0$.

Now
$$
         F(n)=[P]^{-1}V(n)
            \prod_{p\mid P}(p-1+\mathbf1_{p\mid n})^{-1}.
$$
Each inverse factor is a constant plus a nonzero multiple of
$\mathbf1_{p\mid n}$. In its expansion in the $p$ characters of
$\mathbb Z/p\mathbb Z$, every nontrivial coefficient is nonzero,
since $p$ is invertible. Thus the product has at least $\varphi(P)$
nonzero character coefficients by the Chinese remainder theorem.
For each such character $\zeta^n$, the sequence $\zeta^n V(n)$
has shift spectrum $\zeta\Lambda$. These spectra are disjoint since
all ratios of members of $\Lambda$ have order prime to $P$.

For clarity, the annihilating polynomials of these summands are
pairwise coprime if taken to be their minimal polynomials.
By polynomial interpolation modulo them, a polynomial in $T$
applied to $F$ can extract each individual nonzero summand.
Hence, writing $D(U)$ for the dimension of the translate span,
$$
                d-1\ge D(F)\ge\varphi(P)D(V).
$$
This allows repeated roots in a minimal polynomial.

If $\varphi(P)\ge d$ we have the desired contradiction. Otherwise
take the next $p$ from (2), so $p(p+1)\le33(d-1)$, and in particular
$x_p$ is invertible. Since $h_q(pn)=h_q(n)$
for $q\mid P$, we have
$$
                    V(pn)=x_p h_p(n)V(n)
$$
from $1$ through $\lfloor H/p\rfloor$. Indeed $F$ agrees with $f$
through $H$, and $V(n)=[P]F(n)\prod_{q\mid P} h_q(n)$.
By (2) this gives at least $(p+1)D(V)$ consecutive agreements,
so the identity holds everywhere. Dividing by the same invertible
factors gives (3) for $F$ at $p$. This completes the induction
since the integer $\varphi(P)$ eventually exceeds $d$.

## 4. Integral coefficients

If the maximal minors generate a proper ideal of $\mathcal R$,
choose a maximal ideal containing it. Reduction to its residue
field, followed by passage to an algebraic closure, gives one of
the excluded specializations. Indeed all the $x_p$ with $p\le\sqrt H$ are units.
Thus a linear combination of the maximal minors over $\mathcal R$
equals one. Insert the corresponding adjugates in the selected
rows of a right inverse with the same coefficients and zeros
in the unused rows of each term. The identity with the adjugate
proves the theorem.

## 5. Exact isolation of one free input

Choose any target $0\le i<d$ and a prime $p>2(H+d)$ with
$p\equiv3\bmod4$. There are a positive multiple $N$ of four
coprime to $p$, finitely many positive rational indices $u$
with $s_u=N/u$ positive integers, and fixed integer coefficients
$z_{u,l}$ such that for **every** positive integer $n$,
$$
 \begin{aligned}
 A_j(n)&=a(Nn+p-i+j)
          +\sum_{u,\,3\le l\le H} z_{u,l}\,a(s_u n+l+j)\\
       &=\begin{cases}
              a(Nn+p),&j=i,\\
              0,&0\le j<d,\ j\ne i.
          \end{cases}                                         \tag{4}
 \end{aligned}
$$
In particular the surviving input is precisely the one in the
first term, with coefficient one. Its large prime factors need
not have been prescribed.

To see this, adjoin variables for any additional primes dividing
$k_j=p-i+j$ with $j\ne i$. No such prime is $p$. Put
$$
 b_i=0,\quad b_j=-a(k_j)[k_j]\ (j\ne i),\qquad
                     (Bb)_l=\sum_u z_{u,l}[u].
$$
For each $j$ the monomials cancel exactly in $A(Bb)-b=0$, with
$A$ now denoting the matrix (1). Choose $N$ so that for each
product $v=u(l+j)$ occurring on the left and each $v=k_j$ on
the right, $N/v$ is an integer divisible by every prime in the
enlarged ring. This needs only primes other than $p$. In
particular every $s_u$ is integral, and we may require $4\mid N$.
The coefficient $a(l+j)$ times the common factor
$\varphi((N/v)n+1)$ equals $a(s_un+l+j)$ by coprimality.
The same holds with $a(k_j)$ for the terms of $b$. Applying
these factors monomial by monomial proves (4).

The row patterns can be summed with independent integer coefficients,
so (4) also gives arbitrary integer profiles times the same $a(Nn+p)$
on taking a common admissible $N$.

## 6. A paired odd endpoint and the scale limitation

Extend $A_j$ by the first line of (4) to all $j\ge0$.
Take $i=0$ and the gap $G$ of a strict pair at scale $X$ as in
[the original disjoint test](paired-disjoint.md#1-the-statistic).
Use the same larger-minus-smaller order and put
$F_j(n)=A_j(n+G)-A_j(n)$. For each fixed $d$ there are
$\gg_d X/\ln X$ choices with $X\le Nn\le2X$ for which
$$
             F_0(n)\text{ is odd},\qquad
             F_j(n)=0\quad(1\le j<d).                           \tag{5}
$$
Here $p,N$ are fixed with $d$. Indeed choose $Nn+p$ prime. By the
prime number theorem in this fixed reduced progression there are
$\gg_d X/\ln X$ choices. For any odd $z\equiv3\bmod4$, $a(z)$ is
odd precisely for prime powers. Prime powers of exponent at least two
at the upper input cost $O(\sqrt X\ln X)$ choices since $N$ is
fixed. For simultaneous primes adapt the
[Selberg square](odd-valuations.md#11-a-sieve-in-one-progression) to $Nn+p$ and
$Nn+p+NG$. Explicitly, in the Selberg square omit primes dividing
$2NG$ and sieve two residues at each remaining prime. With support
$X^{.005}$ and sieving primes through $X^{.0001}$, the same
[weight computation](paired-mobius-law.md#a-sieve-on-the-modular-hyperbola)
with density $2/l$ gives
$$
           \ll_d \frac{X}{(\ln X)^2}
                    \left(\frac{2NG}{\varphi(2NG)}\right)^2
                    +X^{.1}.
$$
The number of excluded classes for a squarefree product $b$
is $2^{\omega(b)}\le b$ and each class has rounding cost at most
one. The bound is $o_d(X/\ln X)$ by Mertens' theorem, splitting
the prime factors at $\ln X$. This proves (5).

For each slope $s$ the difference of the two evaluations can be
written by telescoping $s$ translates at the original gap $G$ with
the original unit signs. This uses the same signed separation as
the odd pair. There is no bound here keeping all translations in
the original depth interval. Thus (5) is a direct identity for the
series, without the assertion that it supplies a trial in that scan.

If the totient series is rational then
$\sum_{j\ge1}2^{-j}F_j(n)$ is an odd integer on (5) for large $X$.
Indeed for any of the exponents $t$ in the telescopes the difference
of the two tails of $a$ is congruent to $2^{t-1}(2^G-1)S$ modulo one
by dropping the integer prefixes, with the two initial half-integer
terms absorbed by powers of two. The gap prescription absorbs any
fixed odd denominator. This gives integrality, and applying it one
step earlier gives the asserted parity.

The remaining absolute bound has size $O_d(X2^{-d})$. With
$d\ge2$, Section 5 already makes $N$ divisible by every prime
through $34d$, using any one off-target $k_j$. Hence
$\ln(2X)\ge\ln N\ge(34+o(1))d$ as $d$ grows, before considering
any additional size costs from the inverse. Even just making
$N$ divisible by the off-target inputs forces
$$
       N\ge \frac{\prod_{j\ne i} k_j}{(d-1)!}
         \ge \exp((1+\ln 67+o(1))d).
$$
Indeed every prime power $q$ occurs among these inputs at most
$1+\lfloor(d-1)/q\rfloor$ times. The excess over one occurrence
is accounted for in the factorial. These restrictions concern
this construction. It does not reach the length needed to make
the geometric tail small.
