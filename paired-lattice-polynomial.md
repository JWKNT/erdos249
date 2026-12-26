# A common polynomial for short integer combinations of half-totients

For $f(t)=\varphi(t)/2$ on $t\ge3$, the [integer interpolation
argument](interpolation.md) realizes polynomially bounded integer
targets at $n$ consecutive offsets by signed combinations of cost
$\exp(O(n\ln n))$. Here cost means the sum of the absolute
integer coefficients. We prove two results at cost
$\exp(\epsilon n)$ for any fixed $0<\epsilon<1/10$, on starts
$n+3\le t\le (15.5+\delta)n$ for any fixed $\delta>0$, and for the actual paired
differences on a polynomial scale. Throughout, implied constants may
also depend on the fixed parameters of the support and the shift
family.

* Polynomially bounded integer targets can be prescribed exactly
  outside $O_\epsilon(\ln n)$ intervals each of length
  $O_\epsilon(\ln n)$. At the exceptional slots one can simultaneously
  prescribe residues to any modulus up to $\exp(\epsilon n/8)$.
  The intervals can be fixed before seeing the targets.
* On the full interval, including the exceptional slots, one
  **primitive integer polynomial** of degree $O_\epsilon(\ln n)$
  and polynomial height gives attainable targets by applying its
  coefficients to any sequence bounded by $\exp(\epsilon n/4)$.
  In particular we can obtain any translate of a fixed short
  string with gcd one, with exact zeros everywhere else.
  Rationality of $S=\sum_{j\ge1}2^{-j}\varphi(j)$ would force
  this polynomial to vanish at two. The same polynomial works
  simultaneously for all paired differences specified in Section 5,
  even if their shifts vary over the entire permitted range there.

In [the paired absolute-tail construction](paired-absolute-tail.md)
we can consequently arrange that **all but $O_\eta((\ln m)^2)$
prefixes are exactly zero** through $L=\lfloor(1+\gamma)m\rfloor$,
and likewise all but that many individual slots. The
valuation alternative for the actual centered labels extends to a
positive multiple of $m$, including the exceptional slots.
Section 7 also gives an unnormalized current of one with all
nonzero slots after the current and before the cutoff confined to
a single short interval. The normalized absolute bound in the
paired construction still approaches two. The argument does not
exclude equality of the signed magnitude with two.

At the original base two we also obtain a simultaneous rational
approximation bound for $S$ and the first $O(\ln\ln H)$ weighted
sums $\sum j^k\varphi(j)2^{-j}$ with denominator at most $H$.
For the unweighted sum alone, the bound holds outside a set of
integer bases whose product in absolute value is $O(\ln H\ln\ln H)$.
The base two may belong to this exceptional set. Section 8
also gives a fixed power of $H$ with a slightly larger number
of weighted sums.

## 1. A lemma on a finite sequence

Let $I$ be an interval of consecutive integer starts, $n\to\infty$,
$g$ an integer sequence on $I+[0,4n]$. Assume
$|I|,\max|g|\le n^C$ for a fixed $C$. For $l\ge0$ write $I_l^-$
for $I$ shortened by $l$ points on the right. Fix $0<\sigma<1/4$,
$s=\lfloor\sigma n\rfloor$ and $I_0=I_s^-$. Suppose the columns
$$
                (g(t+j))_{0\le j<n+s},\qquad t\in I_0
$$
generate $\mathbb Z^{n+s}$.

Fix $0<\epsilon<1/10$. There is a polynomial
$P=\sum_{i=0}^r p_i x^i\in\mathbb Z[x]$ with
$$
 \gcd_i p_i=1,\qquad p_0p_r\ne0,\qquad
 r\le C_1\ln n,\qquad \|P\|_1\le n^{C_1},                     \tag{2}
$$
where $C_1$ depends only on $C,\sigma,\epsilon$, having the following
property. For **every** choice of integers
$w_0,\ldots,w_{n+r-1}$ with $|w_i|\le e^{\epsilon n/4}$,
there are integers $y_t$ satisfying
$$
 \sum_{t\in I}|y_t|\le e^{\epsilon n},\qquad
 \sum_{t\in I} y_t g(t+j)=\sum_{i=0}^r p_i w_{j+i}
                                 \qquad(0\le j<n).              \tag{3}
$$
All the conclusions concern finite matrices. For example a suitable
$P$ can be found by exhaustive search testing (3) just on the unit
vectors with cost $e^{2\epsilon n/3}$, as follows from the proof.

The main point is that all sufficiently accurate approximate
integral linear forms on these columns have **one common
denominator as polynomials in the shift**. The proof first bounds
the degree by a determinant, then the height by a longer relation.
Section 5 uses a common multiple of many difference polynomials
to make this denominator simultaneous across a family.

### Coefficient recovery from rank

Write $E$ for forward shift and use polynomial norms on the
coefficient vector. For every real polynomial $V$ of degree
less than $n+s/2$,
$$
 \|V\|_2\le \exp(O(\sqrt n\ln n))
       \max_{t\in I_{\lfloor s/2\rfloor}^-}|V(E)g(t)|.           \tag{1}
$$
Only full real rank of the indicated matrix is needed. Normalize
$\|V\|_2=1$, call the maximum $D$ and put $d=\lfloor\sqrt n\rfloor$.
For every polynomial $U$ of degree at most $d$ we have
$\|UV\|_2\ge n^{-O(d)}\|U\|_2$. Indeed division of an exact
multiple of $x-z$ by this factor costs at most
$(n+s+1)/\max(1,|z|)$ in coefficient maximum norm. For $|z|\le1$
recover coefficients from the high end, otherwise from the low
end. Iterate over the factors of $U$ and use
$\|U\|_1\le2^d M(U)$, where the Mahler measure $M(U)$ is the
absolute leading coefficient times the product of $\max(1,|z|)$
over roots.

The map $W\mapsto(W(E)g(t))_{t\in I_0}$ on polynomials of degree
below $n+s$ has norm $n^{O(1)}$. On the $(d+1)$-dimensional
subspace of products $UV$ its norm is $\le n^{O(d)}D$, since
all needed shifts fit in $I_{\lfloor s/2\rfloor}^-$. Use an
orthonormal basis adapted to this subspace. The image volume
is at least one by integrality of the Gram determinant in the
original monomial basis, and at most
$n^{O(n)}(n^{O(d)}D)^{d+1}$ by Hadamard's inequality. This
proves (1).

## 2. The rational function of an approximate integer row

Put $a=\epsilon/2$, $\delta=e^{-an}$. Call $B(x)$ an admissible
polynomial here if $\deg B<n$, $\|B\|_\infty\le n^5$, and there
are integers $u(t)$ such that
$$
           |u(t)-B(E)g(t)|\le n^5\delta
                                      \qquad(t\in I).           \tag{4}
$$
These integers are unique. We seek identities
$$
            R(E)u=A(E)g\quad\text{on }I_l^-,\qquad
         \deg R\le l,\quad\deg A<n+l,\quad R\ne0              \tag{5}
$$
with integer coefficients. Throughout $l\le s/2$. Any two such
identities define the same rational function $A/R$. Indeed apply
the other denominator and subtract, which is valid on at least
$I_0$. The resulting polynomial on $g$ has degree
below $n+s$ and must be zero by real full rank. The same elimination gives
additivity for sums of rows whenever the sum of the bounds $l$ in the
identities being combined is at most $s$.

Consider the $n+2l+1$ integer column vectors on $I$ shortened by $l$
given by the $n+l$ shifts of $g$ and $l+1$ shifts of $u$.
The $g$ columns are independent. Each $u$ column differs from a
linear combination of these $g$ columns by a vector of Euclidean
norm at most $n^{C/2+5}\delta$. In an independent list comprising
the $g$ columns and $b$ of the $u$ columns, the Gram volume is at
least one by integrality, whereas by subtracting those combinations
it is at most
$$
              n^{(3C/2)(n+l)}
                        (n^{C/2+5}\delta)^b.
$$
Hence $b\le C_2\ln n$ uniformly in $l$. Taking
$l_0=\lceil(C_2+1)\ln n\rceil$ proves (5) there with rational
and therefore integer coefficients. In particular the reduced
denominator has degree at most $l_0$.

We also have (5) with $l=\lfloor\tau n\rfloor$ and **all
coefficients bounded by $n^{O_{C,\tau}(1)}$**, for any fixed
$0<\tau<\sigma/4$. Indeed the rank of the displayed columns is
$D\le n+l+C_2\ln n$. Restrict to $D$ independent rows. On integer
coefficient vectors in $[0,H]^{n+2l+1}$ there are at most
$(H n^{O_C(1)})^D$ outputs since $u(t)$ is polynomially bounded.
Taking $H$ a sufficiently large fixed power of $n$ gives two equal
outputs. Their difference is the required relation, with $R\ne0$
by independence of the $g$ columns.

Write the reduced pair as $A_0,R_0\in\mathbb Z[x]$, relatively
prime over $\mathbb Q[x]$, with joint integer content one. Normalize
the leading coefficient of $R_0$ to be positive. Then
$$
              R=R_0 F,\qquad A=A_0 F,\qquad F\in\mathbb Z[x].
$$
The integrality of $F$ follows from Gauss's lemma, applied prime by
prime to the member of the pair having content prime to that prime.
If $A=0$ use $(A_0,R_0)=(0,1)$. By the long relation,
$$
    \|R_0\|_1\le 2^{l_0} M(R_0)\le 2^{l_0} M(R)
               \le 2^{l_0}\|R\|_1\le n^{O_{C,\epsilon,\tau}(1)}.   \tag{6}
$$
The last Mahler measure inequality
follows by taking the geometric mean on the unit circle.

We claim that
$$
              \|R_0 B-A_0\|_\infty\le e^{-3an/4}.               \tag{7}
$$
Indeed (1), (4) and the long relation give
$\|RB-A\|_\infty\le e^{-an+o(n)}$. To divide by $F$ without a
loss exponential in $n$ with a large constant, divide first by
the factors of roots of modulus at least one, expanding the
reciprocal in increasing powers, then by the other factors using
reversed coefficients. For a group of $b$ roots each individual
reciprocal series has coefficients bounded by one in magnitude
after this choice of direction. The sum of the absolute coefficient
bounds through order $2n$ for their product is at most
$\binom{2n+b}{b}$ by counting weak compositions. This suffices
because the resulting quotient is polynomial of degree below $2n$,
and the leading scalar of the full $F$ has magnitude at least one.
The total loss is at most
$\binom{2n+l}{l}^2\le\exp(O(\tau\ln(2/\tau)n))$.
Choose $\tau$ sufficiently small in terms of $a$. This proves (7).

Consequently $R_0(E)u=A_0(E)g$ on $I_{\lfloor s/2\rfloor}^-$ and
hence on $I_0$. Both sides are integral
and their difference is $o(1)$ by (4), (6), (7) and the size of
$g$. If any prime divided every coefficient of $R_0$, it would
divide all coefficients of $A_0$ by integer generation on $I_0$,
contradicting joint content one. Thus $R_0$ is primitive. We may
strip powers of $x$ from $R_0$ in (7), since $A_0$ would have
the same initial zeros by integrality. In fact no such powers
remain in the reduced pair.

We record a distinction needed later. The degree estimate, the
polynomial height estimate (6) and uniqueness of the rational
function in (5) use only **real full rank** of the $g$ columns
on $I_0$ and the polynomial size bounds. Estimate (1) and generation
over the integers enter in (7) and the proof of primitivity.

## 3. One denominator and exact attainment

Now restrict to $B$ with coefficients in $[-1/2,1/2]$ and error
at most $\delta$ in (4). The least common multiple over
$\mathbb Q[x]$ of all their reduced denominators, taken primitive
over $\mathbb Z$, has degree at most $l_0$ and polynomial height.

To see this, take any list of at most $l_0+1$ such polynomials
$B_j$ and let $D$ be the least common multiple for this list.
A linear combination of their rational functions with integer
coefficients in $[0,n]$ can have reduced denominator exactly $D$.
Indeed for each irreducible factor of $D$, after clearing $D$ the
linear condition that the numerator vanish modulo this factor
is proper. At least one summand has the highest required power
in its denominator. Thus the condition excludes at most a fraction
$1/(n+1)$ of the choices. There are $O(l_0^2)$ factors. The chosen
combination of $B_j$ satisfies (4), with $u$ the corresponding
integer combination. Its rational function is the chosen combination
by eliminating the short relations, whose total denominator degree
including the additional relation is $O(l_0^2)<s$. Thus (6) and
the degree bound for a single input apply to $D$. Greedily adjoining
a denominator only when it increases the degree must therefore stop
by $l_0$ steps. This proves the claim.

Call the resulting primitive polynomial $P$. By (6), multiplicativity
of $M$ and the degree bound, $P/R_0$ has polynomial height for every
one of these inputs. By (7) each coefficient of $PB$ is within
$e^{-2an/3}$ of an integer. Thus if $z_j=\sum_{i=0}^r p_i w_{j+i}$
as in (3), and $B=\sum_{j<n}\beta_j x^j$ has error at most $\delta$,
$$
             \|\beta\cdot z\|_{\mathbb R/\mathbb Z}
        \le (n+r)e^{\epsilon n/4-2an/3}=o(1).                   \tag{8}
$$

For completeness take $y_t$ independent, each the sum of $n^3$
independent differences of two uniform integers in
$[0,\lfloor e^{5\epsilon n/8}\rfloor]$. Their total absolute cost
is at most $e^{2\epsilon n/3}$ for large $n$. In Fourier inversion
for the target $z$, each characteristic factor is a nonnegative
real number. Outside the set in (8) defined by the error bound on
$B(E)g$, some single uniform factor has magnitude
$O(e^{-5\epsilon n/8}/\delta)=o(1)$ by geometric summation.
The total contribution there is bounded in magnitude by
$e^{-n^3}$ eventually. Inside that set, the real part of the
target phase is at least $1/2$ by (8). In the cube
$\|\beta\|_\infty\le e^{-n}$ all characteristic factors together
are $1-o(1)$ by the deterministic size bounds, since
$\epsilon<1/10$. This cube is inside the set and its volume exceeds
$e^{-n^2}$. Fourier inversion gives positive probability, proving
(3).

### A restriction on every irreducible factor

For the primitive least common denominator constructed above,
each irreducible primitive factor $Q$ satisfies
$$
                     \ln M(Q)\ge(a-O(n^{-1/2}\ln n))\deg Q.                \tag{8a}
$$
In particular no root of unity can occur. To see this, choose
a row with reduced denominator $R_0$ divisible by $Q$. Apply (1) to the
exact relation $R_0(E)u=A_0(E)g$ obtained after (7). Since
$\deg R_0=O(\ln n)$, all needed translates of (4) fit, and we get
$$
       \|R_0 B-A_0\|_\infty
        \le e^{O(\sqrt n\ln n)}\|R_0\|_1 n^5 e^{-an}
        =e^{-an+O(\sqrt n\ln n)}.
$$
The coefficients of $A_0$ above the degree bound $n+\deg R_0-1$ vanish
by integrality and (7). Thus for each root $\alpha$ of $Q$,
$$
       |A_0(\alpha)|\le(n+r)e^{-an+O(\sqrt n\ln n)}
                              \max(1,|\alpha|)^{n+r}.
$$
The nonzero integer resultant of $Q$ and $A_0$ has absolute
value at most $M(Q)^{n+r}((n+r)e^{-an+O(\sqrt n\ln n)})^{\deg Q}$
by the root formula. This proves (8a). It holds for every
factor in the simultaneous construction of Section 5 as well,
by applying it to one of the original rows.

## 4. Arbitrary targets outside short intervals

There are constants $c_3,C_3>0$ depending only on $C,\sigma,\epsilon$
such that the following holds. In $[0,n-1]$ specify any union
$J$ of runs of length at most $c_3 n/\ln n$, separated by gaps
of at least $C_3\ln n$ unprescribed coordinates. For a target
$z\in\mathbb Z^n$ of fixed polynomial height and any modulus
$1\le q\le e^{\epsilon n/8}$ there are integers $y_t$ of total
absolute cost at most $e^{\epsilon n}$ with
$$
   \sum_t y_t g(t+j)=z_j\quad(j\in J),\qquad
   \sum_t y_t g(t+j)\equiv z_j\pmod q\quad(0\le j<n).           \tag{9}
$$
The size of the fixed power in the height bound can affect how
large $n$ must be. A regular pattern with $O(\ln n)$ gaps of
length $\lceil C_3\ln n\rceil$ suffices, and the first and last
runs can both have length $\gg n/\ln n$.

Indeed the map $w\mapsto z$ in (3) is onto over the integers for
any output length. Its transpose is multiplication by $P$, which
is injective over every prime field since $P$ is primitive.
A nonzero finitely generated cokernel would have a quotient of
prime order. Choose $0\le w_i<q$ giving the desired residues
at all coordinates. Correct the output divided difference
$(z-P(E)w)/q$ exactly on each run by adding $q$ times an integer
vector to $w$. The variables used by distinct runs are disjoint
when $C_3>C_1$.

For a run of length $s$, all entries of the output matrix and
of the divided target are polynomially bounded. An integer
solution has height at most $n^{C_4 s+O(1)}$, with $C_4$ independent
of the fixed target-height power. To verify this, choose $s$
independent columns. Their determinant in absolute value is at
most $s! n^{C_1 s}$. In the quotient by their span the remaining
columns generate, so the desired class can be reached by at most
that many signed steps. Cramer's rule on the remaining vector
gives the stated bound. Choosing $c_3$ small enough gives the
total height of the corrected $w$ at most $e^{\epsilon n/4}$.
Now (3) gives (9).

### Larger moduli

For every fixed $0<\theta<1/4$ the modulus in (9) can go up to
$e^{(1-\theta)\epsilon n}$ at the same cost $e^{\epsilon n}$,
changing the run and gap constants. Indeed choose
$a=(1-\theta/3)\epsilon$ in (4). As in the proof of (8a), on
each small row the coefficient distances of $PB$ to integers
are at most $e^{-an+O(\sqrt n\ln n)}$. This allows the input
height $e^{(1-2\theta/3)\epsilon n}$ in (8). Use independent
differences of uniforms through $\lfloor e^{(1-\theta/6)\epsilon n}\rfloor$
instead. The exterior uniform factor has magnitude
$O(e^{-\theta\epsilon n/6})$, and the total cost fits.
On reducing the run constant we can make the divided correction
height at most $e^{\theta\epsilon n/4}$, so (9) follows.
The original choices suffice if this greater modulus is unneeded.

### A refinement using the roots

Here is a bound sensitive to the particular polynomial obtained.
If $r=0$ then $P=1$ up to sign and (9) needs no gaps.
Otherwise let
$$
 \begin{aligned}
 H_\infty&=\max(1,\max_{P(\alpha)=0}|\alpha|),\\
 b_p&=\max\left(0,\max_{1\le i\le r,\ p_{r-i}\ne0}
              \frac{v_p(p_r)-v_p(p_{r-i})}{i}\right),\\
 L(P)&=\ln H_\infty+\sum_{p\mid p_r} b_p\ln p,\qquad
 L_* =\min(L(P),L(x^rP(1/x))).
 \end{aligned}
$$
Here $p$ in a valuation or sum ranges over primes.
Since $b_p\le v_p(p_r)$ we have $L_*\le\ln M(P)$.
The runs in (9) may have length $s\le \epsilon n/(16(1+L_*))$,
with gaps of exactly $r$ allowed. Thus we need only
$O_\epsilon(r(1+L_*))$ exceptional positions. For example for a
power of $x-2$ the run length is a positive multiple of $n$
independent of the exponent.

Indeed one can solve $P(E)w=z$ on one run at height
$\exp(sL_*+O((\ln n)^2))$ for polynomially bounded integer $z$.
By reversal it suffices to prove the bound with $L(P)$. Start
with any integer solution, reduce its first $r$ entries to least
nonnegative residues modulo
$$
                    D=\prod_{p\mid p_r}p^{\lceil s b_p\rceil}
$$
and extend by forward substitution. The change solves the
homogeneous recurrence. At the $j$th new entry, $1\le j\le s$,
the change has valuation at least $\lceil s b_p\rceil-j b_p$ for
each prime of $p_r$, by induction since the coefficient at lag
$i$ loses at most $i b_p$. No other denominators can occur.

In $(\sum_{i<s+r} w_i x^i)x^rP(1/x)$ the first $r$ coefficients
are bounded by $D\|P\|_1$ and the next $s$ equal the targets.
Expanding the factors $(1-\alpha x)^{-1}$ over the roots bounds
the sum of absolute coefficients of $1/(x^rP(1/x))$ through
degree $s+r-1$ by
$|p_r|^{-1}\binom{s+2r}{r}H_\infty^{s+r}$. This proves the
height estimate since $\ln D\le s\sum b_p\ln p+\ln|p_r|$ and
$r+\ln\|P\|_1=O(\ln n)$. The factor $q$ in correcting the
initial residue lift still fits the bound of (3).

## 5. The actual sequences and the binary root

First take $g(t)=\varphi(t)/2$ on
$$
            I=[n+3,\lfloor(15.5+\delta)n\rfloor]
$$
for any fixed $\delta>0$. By the support calculation below,
choosing $\sigma$ with $16.5\sigma<\delta$ gives the required
integer generation since $\lceil15.5(n+s)\rceil$ fits in $I_0$.
Thus (2), (3), (9) hold on this linear support. One can also use
$32+\delta$ directly by the
[earlier linear support theorem](interpolation.md#5-linear-support-and-uniform-cost).
For an improved height bound we also consider
$$
                   I=[n+3,\lceil C_5 n\ln n\rceil]
$$
with an absolute constant $C_5$ sufficiently large.

### A shorter support in odd characteristic

We verify the change of $32$ to $15.5$ in the
[odd-characteristic support argument](odd-interpolation.md).
With its notation we may take
$R=\max(2B+5k,\lceil31k/2\rceil)$. The
[binary support bound](binary-rank.md) covers characteristic two
for $B=n+3$, $k=n+s$, so this suffices.

A single shift cannot vanish identically on the interval, since
it includes an input equal to a power of two. Under a hypothetical
relation with first and last indices $i,j$
and $d=j-i>0$, the periodic extension $u$ has translate dimension
at most $d$ and $Z=R+j\ge(33/2)d$. Propagate the identity at
two and extend the agreement to $[1,Z]$ as in
[Section 2 there](odd-interpolation.md#2-iterating-on-the-given-interval),
using $R\ge2B+5k$. For the usable primes
$p_1=2,p_2,\ldots$ let $D_m=\prod_{t\le m}(p_t-1)$.
We use the [proved bound](odd-interpolation.md#3-an-elementary-uniform-bound-for-the-primes)
$p_{m+1}(p_{m+1}+1)\le33D_m$.
In characteristic at least five, $1/h_2$ has translate dimension
two since its cyclic values $1,1/2$ have nonzero sum and
difference. Thus the first dimension reduction gains two, and the
dimension after $m$ steps is at most $d/(2D_m)$. For
$p=p_{m+1}$ this gives $p(p+1)d/(2D_m)\le Z$, sufficient to
continue all the propagations and reach a contradiction.

In characteristic three we have
$$
               u(9n)=0,\qquad u(3n)=-u(n)\quad(3\nmid n),
$$
where the first equality holds for all $n$. Indeed $u(9n)$ has
at least $d$ consecutive initial zeros and dimension at most $d$.
If the minimal annihilator $U$ of $u$ had a simple irreducible
factor $F$, the sequence $((U/F)(E))^9u$ would be nonzero and
annihilated by $F$, hence have period prime to three. But it
vanishes on multiples of nine by Frobenius, a contradiction.
With $U=\prod F^{m_F}$, all $m_F\ge2$, so
$\prod F^{\lceil m_F/3\rceil}$ has degree at most $d/2$.
By Frobenius it annihilates both $u(9n+3i')$ and $u(3n+i')$
for $i'=1,2$. Their sum vanishes at least $\lfloor Z/9\rfloor$
times consecutively by the totient identity, proving the
second equality.

For any periodic $v$ of translate dimension $D$ satisfying both
equalities, the two sequences $v(3n+i')$ have dimension at most
$D/6$. Write their generating functions in characteristic three
as $C_1/L,C_2/L$ with least common denominator $L$, so
$\gcd(C_1,C_2,L)=1$. The generating function of $v$ is
$$
         \frac{(xC_1^3+x^2C_2^3)L^6-x^3(C_1^3+xC_2^3)^3}{L^9}.
$$
For an irreducible factor $F$ of $L$ with multiplicity $m$,
the polynomial $C_1^3+xC_2^3$ has multiplicity at most one there,
since if it vanishes modulo $F$ then $C_2^3$, its derivative,
is nonzero modulo $F$. Thus the reduced denominator retains at
least $9m-3\ge6m$ powers. For periodic sequences its degree is
the translate dimension by reversing the minimal recurrence, so
$6\deg L\le D$ as claimed.

The two equalities persist under multiplication by any unused
$h_p$ and dilation by $p\ne3$. At step $m$ of the linked proof
the periodic $v$ has dimension at most $d/D_m$. The discrepancy
$v(pn)-h_p(n)v(n)$ satisfies both equalities, so we need only
check its vanishing on $n=3t+i'$, $i'=1,2$. On each progression
it has dimension at most $(p+1)d/(6D_m)$ by the preceding
dimension estimate and multiplication by a period-$p$ sequence.
The first $\lfloor Z/(3p)\rfloor$ entries vanish by agreement,
which suffices by $p(p+1)\le33D_m$ and $Z\ge(33/2)d$.
The [dimension reduction](odd-interpolation.md#1-removing-one-prime-factor)
can thus continue indefinitely, again a contradiction.

### A sharper degree and height on the ordinary interval

For the least primitive common denominator on the longer interval,
$$
       ar\le\ln n+O(1),\qquad
       M(P)\ll n\max(1,\ln n-ar).                              \tag{9a}
$$
It suffices to consider $r>0$. We use
[the row volume bound for half-totients](determinants.md#1-singular-values-and-row-volume).
The greedy argument of Section 3 realizes the least common
denominator in a single admissible combination. Write its
reduced identity as $P(E)u=A(E)g$ on $I_0$, with $\deg A<n+r$
by (7).

Let $r\le l\le\lceil n\ln n\rceil$, $k=n+l$. Use the integer matrix
with rows
$$
    (g(t),\ldots,g(t+k-1),u(t),\ldots,u(t+l)),
                        \qquad n+3\le t\le 100k .
$$
The interval together with $l+r$ extra positions fits inside
$I_0$ for large $n$ by taking $C_5=200$. Its rational kernel has basis given by
the coefficient vectors of
$$
                  (x^i A,-x^i P),\qquad 0\le i\le l-r .        \tag{9b}
$$
Indeed a relation $U(E)g=V(E)u$ with $\deg U<k$ and $\deg V\le l$
gives $(UP-VA)(E)g=0$ through $100k-r$. Its polynomial has
degree $<k+r$, so it vanishes identically by
[linear support](interpolation.md#5-linear-support-and-uniform-cost).
Now use coprimality of $P,A$. Conversely (9b) gives relations
by translation.

Choose $k+r$ independent rows of the original matrix. Their
maximal minors are proportional up to complementary signs to
the complementary maximal minors of the matrix with rows (9b).
This follows by writing the two orthogonal row spaces as graphs
over complementary coordinate sets, when the two graph matrices
are negative transposes. The proportionality factor from (9b)
to the chosen rows is a nonzero integer. Indeed the minors of
(9b) have gcd one since multiplication by $P$ is injective over
every prime field.

Projected to the last $l+1$ positions, the rows in (9b) have
volume at least $M(P)^{l-r+1}$. The distance of each $x^iP$
from the span of earlier rows is at least $M(P)$, since any
candidate difference is $P$ times a monic polynomial and the
Euclidean coefficient norm dominates Mahler measure by Parseval.
By Cauchy–Binet some minor on these positions has absolute
value at least $M(P)^{l-r+1}/\sqrt{\binom{l+1}r}$. Its
complementary minor in the chosen rows is at least as large
and contains all $k$ columns of $g$ and $r$ columns of $u$.

The volume of those $g$ columns is at most $(C k)^k$ by the
linked bound, since every argument is $O(k)$. Each selected
$u$ column has index $j\le l$, so we may subtract its corresponding
shift of $B(E)g$ using the $k$ available columns, where $B$ is
the admissible combination giving (4). The remaining column
has Euclidean norm at most $e^{-an+O(\ln n)}$ by (4). Hence
$$
        (l-r+1)\ln M(P)\le k\ln(C k)-anr+O(r\ln n).
$$
At $l=r$ this gives the degree bound in (9a), using $r=O(\ln n)$
from (2). Set $D=\max(1,\ln n-ar)$ and $l=\lceil nD\rceil$.
The upper bound now equals
$$
        l\ln(Ck)+n(\ln n-ar+\ln(Ck/n))+O(r\ln n)
                            \le l\ln(Ck)+O(l),
$$
which proves the second bound of (9a). In particular the
nonzero integer roots counted with multiplicity have product
in absolute value $O(n\ln n)$.

### Uniform high intervals

We need a small strengthening of the
[high interval generation lemma](paired-absolute-tail.md#3-integer-generation-in-a-high-interval).
Fix $\sigma=10^{-4}$ and $0<\alpha<1$. For **every** sufficiently
large integer $V$ and $k\le V^{1-\alpha}$, the vectors
$$
           (f(t+i))_{0\le i<k},\qquad V\le t\le(1+\sigma)V
$$
generate $\mathbb Z^k$. In the linked proof $V$ was chosen so
the middle half of this interval contained powers of both two
and three. We replace the two uses of that choice.

As there, a prime-field relation yields a periodic sequence $U$
of translate dimension at most $k$, agreeing with $f$ from
$V+k$ through $(1+\sigma)V$. For characteristic two choose a
fixed integer $a>1/\alpha$ and a prime $p\equiv3\pmod4$
such that $p^a$ is in the middle half. This follows from the
prime number theorem in a fixed progression
since the endpoints for $p$ have fixed ratio greater than one.
On positive multiples of $p$, the odd half-totients occur precisely
at powers of $p$ and twice such powers. Since $pk=o(V)$, on the
sequence $U(pn)$ the $k$ positions preceding $p^{a-1}$ are
zero while that position is nonzero. This contradicts its
translate dimension bound.

In odd characteristic $\ell$, use $p=3$ for $\ell\ne3$ and
$p=5$ for $\ell=3$. We can put $2^b p^a$ in the middle half
with $a$ bounded and $b\to\infty$. Indeed a finite initial
segment of the multiples of $\log_2 p$ is dense to any fixed
positive tolerance modulo one. This input has nonzero
half-totient modulo $\ell$. In the proof of the linked lemma,
the two nonproportional pairs for the first usable prime give
fixed unequal positive exponents $c,d$ such that
$U(2^{1+c}n)\ne0$ if and only if $U(2^{1+d}n)\ne0$ for all $n$.
Starting at $2^b p^a$ we can therefore raise $b$ indefinitely by
$|c-d|$. This proves nonvanishing of every sequence $U(2^{t+1}n)$
as a function of $n$. The coprime-period argument there then
applies without change. This proves the strengthening.

### Paired differences on a polynomial scale

Fix $0<\xi<1/2$ and a positive integer $b_0$, take $A>2/(1-\xi)$
and put $Y\asymp n^A$. For a fixed $Y$ all of (2), (3), (9)
hold with **one common $P$** for all the sequences
$$
 \begin{aligned}
       g(t)&=J(E) f(t),\qquad
       J(x)=\prod_{v=1}^b(x^{a_v}-1),\\
       0&\le b\le b_0,\qquad 1\le a_v\le Y^{1-\xi}.
 \end{aligned}
$$
For each sequence the weights $y_t$ are allowed to differ. We can
use the common interval $I=[2.589Y,2.591Y]\cap\mathbb Z$, or any
larger interval containing it. The same conclusion applies to all
scales $Y_b\in[Y,1.0001Y]$ with shifts in the displayed range and
the ordinary starts $[2.588Y_b,2.592Y_b]$, by inclusion. In the
[two-pair construction](paired-absolute-tail.md#2-original-labels-and-effective-translations)
take $b=3$ with shifts $D,h,R$, reducing $\xi$ if needed.
All ordinary labels in this trial retain the original signs and odd
pairing. A single pair with $G$ in the allowed range can equally
use $G,h,R$ as the three shifts.

For the individual sequences, the high interval just proved fits
inside $I_0$ with room to spare. Use width $1+3n+\sum_v a_v$
and $\alpha=\xi/2$, then the triangular map to the differences
with leading sign $(-1)^b$. This proves integer generation, and (1)
follows automatically. With the construction run at size
parameter $m$ this also works for $m\le n\le2m$, since the
offsets there may be chosen $\le Y^{1-\xi}$ for a fixed $\xi>0$.
The larger fixed $A$ in the paired absolute-tail application is
used there for a separate real approximation.

### One denominator for all these differences

For each permitted $J(x)$ take the reduced denominators of the
small rows in Section 3 for $g=J(E)f$. We prove that even the
least common multiple **over the entire family** has degree
$O(\ln n)$ and polynomial height.

Consider any list of at most $(\ln n)^2$ such rows $B_j$, with
possibly different polynomials $J_j$, and denote their nearest
integer sequences by $u_j$. We find a nonzero ternary polynomial
$F$ of degree at most $L_0=\lfloor Y^{1-\xi/2}\rfloor$ divisible
by every $J_j$. For each distinct shift $a$ in the list, prescribe
the $b_0$ sets of integer sums
$$
                 \sum_{i\equiv b\bmod a} i^h c_i
                         \qquad(0\le b<a,\ 0\le h<b_0)
$$
on binary vectors $c_0,\ldots,c_{L_0}$, with $i^0=1$.
There are $O((\ln n)^2Y^{1-\xi})$ sums and polynomially many
values per sum. Two vectors give the same data since the logarithm
of the number of outputs is $o(L_0)$. Subtracting, each residue
polynomial in $x^a$ vanishes to order at least $b_0$ at one,
by writing the derivatives of order below $b_0$ using these sums.
Consequently $(x^a-1)^{b_0}$ divides $F$. Each $J_j$ divides
$F$ since a root of $J_j$ has multiplicity at most $b_0$
and is a root of at least one $x^a-1$. Division is integral since $J_j$ is monic.

Put $D_j=F/J_j$. The bounds
$$
               \|D_j\|_1\le(L_0+1)^{b_0+1},\qquad
               \|F\|_1\le L_0+1
$$
follow by successive divisions by $x^a-1$, each of which takes
partial sums along residue classes and costs at most $L_0+1$ in
coefficient norm. Thus $U_j=D_j(E)u_j$ is an integer sequence
approximating $B_j(E)G$, with **the same** $G=F(E)f$ for every
$j$, on $I$ shortened at the right by $L_0$. Each error is at
most $(L_0+1)^{b_0+1}\delta$. Real rank on the shortened interval with
another $n$ points removed follows from the high interval result at
width $1+3n+L_0$ and $\alpha=\xi/3$, followed by multiplication
by the nonzero polynomial $F$.

More precisely, take any linear combination with integer
coefficients in $[0,n]$ of these $U_j$ and the same combination
of the $B_j$. The bounds on their sizes and approximation errors
are fixed powers of $n$ and a fixed power of $n$ times $\delta$,
respectively. In the determinant and counting arguments of
Section 2 the exponent five in (4) can be replaced by any such
fixed exponent. They give a relation (5) on $G$ with denominator
degree $O(\ln n)$ and the height bound (6) for the reduced pair's
denominator. These bounds depend on $A,\xi,b_0,\sigma,\epsilon$, uniformly
in the list. Each original short relation
$R_j(E)u_j=A_j(E)J_j(E)f$ gives
$R_j(E)U_j=A_j(E)G$ on the shortened interval with its prescribed
end loss. Eliminating as in Section 2, the new rational function
is the same linear combination of $A_j/R_j$, since the sum of
all short lengths is $O((\ln n)^3)<s$. Only real rank for $G$
is needed here.

Choose the coefficients so that the combination has full least
common denominator, using the counting argument of Section 3.
There are only $O((\ln n)^3)$ irreducible factors to avoid. The
primitive associate of this least common denominator therefore
has degree $O(\ln n)$ and polynomial height by (6). The greedy
procedure stops before $(\ln n)^2$ rows, proving the assertion
over the entire family. Applying (7) separately on each original
sequence and then (8) with this common $P$ proves (3) for each.
The positions excluded in (9) can likewise be identical across
the family.

### Consequences on either sequence

1. With $w_0=1$ as the only nonzero input, (3) gives exact zeros
   at $1,\ldots,n-1$ and nonzero current $p_0$ of polynomial
   size. With a unit input at any $b$ between $r$ and $n-1$
   we get the entire reversed string $p_r,\ldots,p_0$ ending
   at $b$, with exact zeros on either side. For some $b<r+1$
   a unit input gives an **odd current** and an even value at
   each positive slot through $n-1$, with slots $b+1,\ldots,n-1$
   zero. Take the
   first $b$ with $p_b$ odd. The nonzero current in the first
   construction need not itself be odd.
2. If the binary totient sum is rational, then
   $$
                            P(2)=0                              \tag{10}
   $$
   for every sufficiently large $n$. Indeed take the unit input
   at $b=\lfloor n/2\rfloor$. On summing the output slots over
   all $j\ge0$ with weights $2^{-j}$ we obtain
   $$
                       2^{-b}P(2)+O(n^{O(1)} e^{\epsilon n}2^{-n}).
   $$
   Here use the actual sequence on the whole future, bounded
   by $n^{O(1)}+O(j)$ at offset $j$. Under rationality this
   number belongs to a fixed rational lattice, by clearing
   prefixes of the original series at each translated start.
   By (2) it tends to zero and must vanish. The error is
   $o(2^{-b})$, proving (10) by integrality. In particular
   $p_0$ must be even.
3. More generally, for the **same** $P$ all integers $b$ with
   $|b|\ge2$ for which $\sum_{j\ge1}\varphi(j)b^{-j}$ is
   rational with reduced denominator at most $e^{n/8}$ are
   roots. Apply the same calculation with input at
   $u=\lfloor n/2\rfloor$ and weights $b^{-j}$. The absolute
   bound is $n^{O(1)}|b|^{-u+r}+O(n^{O(1)}e^{\epsilon n}|b|^{-n})$.
   This is $o(e^{-n/8})$, and the weighted sum belongs to
   $(2q_b)^{-1}\mathbb Z$ with $q_b$ its original denominator.
   The error after multiplying by $|b|^u$ is $o(1)$ uniformly.
   Thus the product of the absolute values of **all such
   distinct bases** is at most $|p_0|\le n^{C_1}$, by division
   by their monic linear factors. There are consequently only
   $O(\ln n/\ln\ln n)$ such bases. The isolated possibility
   of the base two is untouched.

### A simultaneous rational-approximation bound at two

Write
$$
          S_h(b)=\sum_{j\ge1} j^h\varphi(j)b^{-j}
              \qquad (h\ge0,\ b\in\mathbb Z,\ |b|\ge2).
$$
There is an absolute $C_7$ such that for every sufficiently large
$H$, some integer $0\le h\le\log_2(\ln H\ln\ln H)+O(1)$ satisfies
$$
 \max_{0\le j\le h}|S_j(2)-a_j/q|
      \ge 2^{-C_7(\ln H)\ln\ln H}
          \qquad(1\le q\le H,\ q,a_j\in\mathbb Z).                \tag{10a}
$$
Here $S_0(2)=S$. In fact the same result holds at each integer
base $b$ of absolute value at least two, with $|b|$ in place of
two on the right. The respective indices $h_b$ can be chosen with
$$
                     \prod_{|b|\ge2}|b|^{h_b}
                                       \le C_7\ln H\ln\ln H.       \tag{10b}
$$
In particular at every base outside this small exceptional list,
(10a) holds for $S_0(b)$ alone. The list may change with $H$.

Use $n=\lceil8\ln H\rceil$, $\epsilon=1/20$ and the longer
ordinary half-totient interval of Section 5. Choose $h_b$ to be the
multiplicity of $b$ as a root of $P$, including zero for a
nonroot. The product in (10b) is at most $M(P)$, proving (10b)
by (9a). Write $h=h_b$ and take a unit input at $u=\lfloor n/2\rfloor$,
the same input at every base. For $F_j=\sum_t y_t f(t+j)$ put
$$
     A_h=\sum_{j\ge0}j^h b^{-j}F_j
        = b^{-u}\sum_{i=0}^r (u-i)^h b^i p_i
                +O\left(e^{\epsilon n+O((\ln n)^2)}|b|^{-n}\right),
$$
with $0^0=1$. The error bound uses $h=O(\ln n)$ and the linear
growth of the individual half-totients, since successive terms
of $j^h(j+\max I)|b|^{-j}$ have ratio at most $.6$ for $j\ge n$.
The integer sum multiplying $b^{-u}$ is
$(-1)^h b^h P^{(h)}(b)\ne0$ by the root multiplicity, by
expanding $(u-x\,d/dx)^h P(x)$ at $b$. Therefore uniformly
$$
                   |b|^{-u}/2\le |A_h|<1/(4H).
$$
For the upper bound use $\|P\|_1 n^h |b|^{-u+r}$ for the
main term.

Clearing prefixes and expanding $(j-t)^h$ gives
$$
               2A_h=Z+\sum_{i=0}^h M_i S_i(b),\qquad
   M_i=\binom hi\sum_t y_t b^t(-t)^{h-i},\qquad Z\in\mathbb Z .
$$
Replacing all the series by $a_i/q$ puts the expression in
$q^{-1}\mathbb Z$, at distance at least $2|A_h|$ from $2A_h$.
Since
$$
             \sum_i |M_i|\le e^{\epsilon n}|b|^{\max I}
                                         (1+\max I)^h ,
$$
this proves (10a). In particular if the first $d+1$ weighted
sums at two are all rational, the least common multiple of their
denominators must exceed $\exp(c\,2^d/d)$ for large $d$ and some
absolute $c>0$. Indeed take $H=\exp(c\,2^d/d)$ in (10a) with
$c$ small enough that $C_7\ln H\ln\ln H<2^{d+1}$.
No conclusion about a single fixed derivative follows from this
growing list alone.

## 6. Dense exact prefixes in the paired absolute-tail theorem

Keep $X,m,\eta,\gamma=\eta/10,L,Q$ and the trials of
[the absolute-tail theorem](paired-absolute-tail.md#1-statement).
In particular $X^\gamma\le Q\le X^{2\gamma}$ is any prescribed
odd integer and the outer coefficient budget is $X^\eta$.
Fix $0<\delta<1/3$. There exists a set $\mathcal H\subset[1,L-1]$ of
$O_{\eta,\delta}((\ln m)^2)$ offsets in $O_{\eta,\delta}(\ln m)$ short intervals,
fixed independently of the initial start and the targets, such
that the cost, nonzero moment, valuation alternative on the initial
run, and absolute and signed tail estimates there hold with the
following choice of exact cuts.
Write $J=[0,L]\setminus\mathcal H$ and choose **any** modulus
$1\le q\le Q X^{-(1/3+\delta)\gamma}$.
$$
 \begin{aligned}
   W_j&=0 &&(j\in J),\\
   F_j&=0 &&(1\le j\le L,\ j-1,j\in J),\\
   q&\mid W_j,\quad q\mid F_j &&(1\le j\le L).
 \end{aligned}                                                  \tag{11}
$$
In a regular placement the first and last runs of $J$ both have length
$\gg_{\eta,\delta} m/\ln m$. More generally the runs of $J$ can be placed
arbitrarily subject to the upper length and separation conditions
of (9), including $0$ and $L$. Exact initial slots and additional
specified cuts are permitted wherever those runs cover the required
prefixes.

For
$$
        v=\lfloor\log_2 Q-(1/3+\delta)\gamma\log_2 X\rfloor,
                   \qquad q=2^v,
$$
either some original centered comparison exceeds $1/8$ in magnitude
or
$$
                     v_2(Z_j)=j+2\quad(0\le j\le v-2).          \tag{12}
$$
This adds an assertion on the exceptional intervals as well as
at exact prefixes.

For the proof put $n=L+1$. Use the [profile construction](paired-absolute-tail.md#5-the-profile-and-the-remaining-slot)
through $L+\lfloor\gamma m\rfloor+1$, including all real
approximations and roundings. In its notation let $H^{(0)}$
be the rounded combination before the exact bottom correction.
The remaining target
$$
                 z_j=Qw_{j+1}-H^{(0)}_{j+1}
                          \qquad(0\le j\le L)
$$
is integral and polynomially bounded in $m$. To use (9) shift
the interval of starts at the bottom by one, or equivalently
replace $g(t)$ by $g(t+1)$ there. Both checks in Section 5 have
ample room. Use the [larger modulus version](#larger-moduli) of
(9). Before rounding the exponent, set
$$
                 e^{\epsilon n}=QX^{-(1/3+\delta/2)\gamma}.
$$
The possible $\epsilon$ lie in a fixed compact subinterval of
$(0,1/10)$. Round them down on a fixed finite mesh with spacing
below $\delta\gamma\ln2/100$, then choose $\theta$ sufficiently
small in terms of $\delta$. The allowed moduli still include all
$q\le Q X^{-(1/3+\delta)\gamma}$. Use the smallest run constant
and largest gap constant from this finite mesh. Add the integer
correction of (9) to $H^{(0)}$. Its cost is at most
$Q X^{-(1/3+\delta/2)\gamma}$ and its contribution on every
other required slot is at most $Q X^{-(1/3+\delta/3)\gamma}$
since $Y_b$ is polynomial in $m$.

Thus $E_{j+1}=Qw_{j+1}-H_{j+1}$ vanishes on $J$ and is always
divisible by $q$ through $L$. In particular $H_1=Qb$ with the
original choice of $b$. Using $F_j=QF_j^*+2H_j-H_{j+1}$ gives
$W_j=E_{j+1}$ for $0\le j\le L$, proving (11).
The added cost fits the original bound $O(Q X^\gamma m^{O(1)})$.
The normalized maximum through $L$ and the normalized absolute
sum away from $L+1$ are
$O(X^{-(1/3+\delta/3)\gamma}+X^{-\gamma}m^{O(1)})=o(X^{-\gamma/3})$
by the estimates of Section 5 there. This retains the original
absolute bound with exponent $\gamma/3$, including the factor
two between the absolute and signed estimates. The nonzero
formal moment and strict excess follow as in Sections 5–6 there.
For (12) use the same individual comparisons through the stated
shifts, which remain inside the scan even at the bottom scale.
In the absence of any large comparison we have
$Z_j=2^j Z_0-2W_j$ with $v_2(Z_0)=2$. Equation (11) gives
$v_2(2W_j)\ge1+v>j+2$ in that range.

The small omitted set in (11) cannot simply be dropped by the
present interpolation lemma. For example the primitive polynomial
$2-x$ would require $2w_j-w_{j+1}=0$ on a run of zero targets.
An odd current followed by $n-1$ zeros would force $w_1$ odd
and $|w_n|\ge 2^{n-1}$. The determinant and height estimates
above leave exactly this type of binary obstruction possible.

## 7. A single short interval with current exactly one

There is also an unnormalized construction with the ordinary odd
current, on **either** sequence of Section 5. Choose any
$$
         1\le d\le c_6 n/\ln n
$$
with $c_6>0$ sufficiently small depending on $\epsilon$ and the
constants in (1). There are integer $y_t$ of total absolute cost
at most $e^{\epsilon n}$, with $\sum_t2^t y_t\ne0$, such that
$F_j=\sum_t y_t g(t+j)$ satisfies
$$
 \begin{aligned}
    F_0&=1,\\
    F_j&=0 &&(1\le j\le d\text{ or } d+C_6\ln n<j<n),\\
    \sum_{j=1}^{n-1}2^{-j}F_j&=-1,\\
    \left|1+\sum_{j\ge1}2^{-j}F_j\right|
                              &\le e^{\epsilon n} n^{O(1)}2^{-n}.
 \end{aligned}                                                  \tag{13}
$$
In particular every weighted prefix from the end of this one
short interval through $n-1$ equals $-2^j$ at its respective
endpoint $j$. The unnormalized absolute weighted sum on the short
interval may exceed one.

Indeed apply the polynomial construction for $n+1$ with cost
parameter $\epsilon/2$. On a single initial run prescribe
$$
                  H_0=0,\qquad H_j=-2^{j-1}\quad(1\le j\le d+1),
                  \qquad H=P(E)w .
$$
The proof of Section 4 gives $w$ supported on $[0,d+1+r]$ with
$\|w\|_\infty\le n^{O(d+1)}2^d$. The sole change in Cramer's rule
is the multiplicative target-height factor $2^d$. Choose $c_6$
small enough to meet the height bound of (3). The rest of the
output through $n$ vanishes beyond $d+1+r$. Write these $H_j$
as $\sum_t u_t g(t+j)$ by (3), using $I$ shortened at its last
point so a further shift is legal. For linear support use a smaller positive
slack in the endpoint. The paired high interval has room for
the new dimension and this trimming by using $1+3n+\sum_v a_v$
as the available width.

Take $F_j=2H_j-H_{j+1}$ by the corresponding signed combination of
the $u_t$ and their one-step translates. This gives (13) by
telescoping since $H_n=0$. This combination has formal binary
moment zero. To make the moment nonzero, add a nonzero integer
kernel vector of polynomial height on these $n$ slots.
Such a vector exists by pigeonholing the outputs of vectors
in $[0,n^{C'}]^I$ for sufficiently large fixed $C'$, since
$|I|\ge 2n$ and each output coordinate is bounded by
$n^{C'+O(1)}$. If its coefficient polynomial in the start index
vanishes at two, divide by $2-x$ over the integers. The quotient
has cost no larger by the power series of $1/(2-x)$, stays
supported in $I$, and its outputs $V_j$ satisfy
$V_{j+1}=2V_j$ for $0\le j<n$. Thus $V_n=2^n V_0$ forces
$V_0=0$ by integrality and polynomial height. The quotient
is still a kernel vector, of lower degree. Iterate until the
moment is nonzero.
For the paired trial this nonzero moment gains the further nonzero
factors $2^D-1,2^h-1,2^R-1$ on expansion in the individual
half-totients. The total cost stays within the budget and the
last error in (13) follows from the linear growth bound.

A shorter variant uses the full interval of starts when the
current must be **one** and each positive slot even, with all but
the first $O(\ln n)$ positive slots zero through $n-1$. Use
(3) directly. Set $w_b=1$ and all other coordinates zero at
the first index $b$ for which $p_b$ is odd. This gives current
$p_b$ and even positive entries. Add twice a vector $w'$ supported
on $[0,r]$ solving the single equation
$\sum_i p_i w'_i=(1-p_b)/2$. To obtain such a vector of polynomial size,
choose representatives modulo $|p_0|$ for the other entries in
any Bézout solution and recover the zeroth entry by division.
This proves the claim, independently of the signed condition
in (13). As before a small kernel vector can be used if
the moment vanishes.

## 8. A fixed power of the denominator height

Allowing a slightly larger set of exceptional indices gives a
fixed power of $H$ in (10a). This argument uses only the
[determinant bound across bases](determinants.md#2-denominators-for-the-full-series-in-several-bases)
and [binary rank](binary-rank.md).

For any $\rho>0$ and all sufficiently large $H$ there are integers
$h_b\ge0$ for $b\in\mathbb Z$, $|b|\ge2$, such that
$$
 \begin{aligned}
  \prod_b |b|^{h_b}&\le (\ln H)^{1+\rho},\\
  \max_{0\le j\le h_b}|S_j(b)-a_j/q|
     &\ge H^{-C_\rho\log_2|b|}
             \qquad (1\le q\le H,\ q,a_j\in\mathbb Z).
 \end{aligned}                                                   \tag{14}
$$
In particular $h_2\le(1+\rho)\log_2\ln H$. Conversely, we can
require $C_\rho=4+\rho$ if the product bound is relaxed to
$(\ln H)^{O_\rho(1)}$.

Put $L=\ln H$, fix a constant $\lambda>1$ and set
$k=\lceil\lambda L/\ln2\rceil$. Suppose for finitely many bases
$b$ we can approximate the first $d_b$ weighted sums starting
with $S_0(b)$ to within $|b|^{-(4+\theta)k}$ by $a_{b,j}/q_b$
with $1\le q_b\le H$. Here $\theta>0$ is fixed, $d_b\ge1$,
and $d=\sum_b d_b\le C'\ln k$ for a sufficiently large constant
$C'$ depending on $\lambda$. We claim
$$
               \sum_b d_b\ln |b|\le \ln(C k)+dL/k+o(1).        \tag{15}
$$

Put $R=3k+10d+20$. For $5\le t\le R+d$ form
$$
  v_{b,j}(t)=q_b\sum_{m\ge t}(m-t)^j\varphi(m)b^{t-m},
                       \qquad 0\le j<d_b .
$$
Replace each $q_b S_i(b)$ by the corresponding integer $a_{b,i}$
after expanding $(m-t)^j$ and subtracting prefixes. The result
$u_{b,j}(t)$ is integral and differs from $v_{b,j}(t)$ by at most
$H(1+t)^j|b|^{t-(4+\theta)k}$. This bound is exponentially small
even after multiplication by $|b|2^j$, since
$L/k\le(\ln2)/\lambda$ and $\lambda>1$. The recurrence
$$
 u_{b,j}(t+1)=b\sum_{i=0}^j\binom ji(-1)^{j-i}u_{b,i}(t)
                    - b q_b(-1)^j\varphi(t)
$$
holds by integrality from the recurrence for $v$. Consequently
$$
        (E-b)^{j+1}u_{b,j}=C_{b,j}(E)\varphi,\qquad
        \deg C_{b,j}\le j,\qquad
        C_{b,j}(b)=(-b)^{j+1}j!q_b.
$$
Indeed the coefficient of $u_{b,j-1}$ in $(E-b)u_{b,j}$ is
$-bj$ for $j>0$, and all lower terms acquire an extra factor
$E-b$ in the induction.

Use the rows $\varphi(t+i)$, $0\le i<k$, and these $d$ integer
rows $u_{b,j}(t)$ on $5\le t\le R$. They are independent.
Apply $\prod_b(E-b)^{d_b}$ to any rational dependence. The
resulting polynomial of degree below $k+d$ acting on $\varphi$
must vanish identically. Indeed $R-d$ meets the binary rank
bound for the first $k+d$ shifts starting at five, applied
to the half-totient rows and then over $\mathbb Q$. Dividing
the polynomial identity by the product, the term for a highest
participating $j$ at any base has a pole of order $j+1$ there
with nonzero leading coefficient. This is impossible. The
ordinary shifted rows are independent as well.

Choose a nonzero square minor on all these rows. Its absolute
value is at least one. On every added row subtract the first
$k$ terms of $v_{b,j}$ using the ordinary rows. The remaining
norm is at most $H |b|^{-k}k^{j+O(1)}$, by geometric summation
as in Section 5 and the error bound above. The first $k$ rows
have volume at most $(C k)^k$ by the
[row volume bound](determinants.md#1-singular-values-and-row-volume).
Hence
$$
          k\sum_b d_b\ln |b|
                  \le k\ln(C k)+dL+O(d^2\ln k),
$$
proving (15).

Since $d\ln2\le\sum_b d_b\ln|b|$, (15) gives
$$
               (1-1/\lambda)\sum_b d_b\ln|b|\le \ln(C k)+o(1).
$$
For $C'$ large the case $d=\lfloor C'\ln k\rfloor$ is therefore
impossible. Consequently the maximal counts $h_b$ of simultaneously
approximable initial sums at the above tolerance have total below
that cutoff, since any successful list can be shortened. Use
these counts in the last bound and choose $\lambda$ so that
$(1-1/\lambda)^{-1}<1+\rho$. Taking $C_\rho>(4+\theta)\lambda$
proves (14). For the second version take $\lambda$ sufficiently
close to one and $\theta$ sufficiently small that
$(4+\theta)\lambda<4+\rho$. The bounds allow $h_2$ to be
positive at every height.
