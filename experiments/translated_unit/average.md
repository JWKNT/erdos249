# A prescribed residue at a positive proportion of depths

Let $a_n=\varphi(n)/2$ for $n\ge3$. For a signed set of distinct
columns in $[K+3,2K+2]$ use
$$
 F_0=\sum_n y_na_n,\qquad W_K=\sum_n y_n\sum_{j=1}^K2^{K-j}a_{n+j}.
$$
Here $y_n\in\{0,1,-1\}$. Put $\theta=.4736$, $\rho=1-\theta$ and
$$
     \alpha_L=\frac{\theta(1+\rho)}
         {2+\theta+L\theta+2\rho(L-3)}.
$$

**Theorem.** Fix a row and $0<\alpha<\alpha_L$. At every sufficiently
large $X$ take $m=\lfloor\alpha\log_2 X\rfloor$, $M=2^m$. For
**every** residue $t\bmod M$, at least $c_\alpha X$ depths
$K\in[X,1.01X]$ admit the indicated number of signed columns with
$$
                     F_0=1,\qquad W_K\equiv t\pmod M.          \tag{1}
$$

| Signed columns | Variable offsets $L$ | $\alpha_L$ |
|---:|---:|---:|
| [42](README.md) | 11 | $0.04488519\ldots$ |
| [41](forty-one.md) | 12 | $0.04099949\ldots$ |

The depths may depend on $t$, and $c_\alpha>0$ is independent of $t$.
We may also use $m=\lfloor\alpha\log_2 K\rfloor$ as detailed below.
For $t=M/2$ the modulus still grows more slowly than $K$.

The earlier proofs chose the three primes first and then searched for
a fourth prime in one progression. We instead vary all four together.
Two coordinates of the first three primes help average the congruences.
A sieve at fixed depth prevents the solutions from concentrating at
a small set of depths.

## 1. The common setup

Use the retained prime triples $q,r,s$ and the integer vector in
[the first proof](README.md#2-matching-the-current-pairing) or
[the second](forty-one.md#3-the-prime-equation-and-legal-positions),
including the filter for small multiplicities. In either case we have
a set $\mathcal A$ of $\gg X^2/(\ln X)^3$ pairs $(q,r)$, each
determining $s$. Introduce a fourth prime $p=K+2q$. The formula for
$W_K$ includes $-a_p$ in both cases. It suffices to require
$$
  p\equiv1-2t\pmod{2M},\qquad
  2M\mid\varphi(p+h)
$$
for $h=1,2$ and for $L$ more offsets $h=h(q,r)$. The latter are
affine with fixed rational coefficients and integral on $\mathcal A$.
Here are their gradients, with multiplicities in parentheses.
Each line lists the coefficients after subtracting $2q$.

* For 42 use $(-2/3,0)$ (2), $(-2,110)$ (3), $(-2,220/3)$ (2),
  and $(3z-2,-120z)$ for $z=1,14/13,14/15$ (2, 1, 1).
* For 41 use $(-2/3,0)$ (2), $(-2,2)$ (3), $(-2,4/3)$ (2),
  and $(z-2,z)$ for $z=.99$ times $1,3/4,9/16,9/10$ (2, 1, 1, 1).

Within each line the indicated directions are distinct. In particular
the largest group has size three. At fixed $K$, **before** subtracting
$2q$, the full list of $L+3$ arguments (including $p$) splits as
five depending only on $q$, five only on $r$, and $L-7$ only on $s$.
All have nonzero fixed slopes in their respective variables.

Take an interval $I$ of depths of length at least $.004X$ within
$[X,1.01X]$. We may shrink the box of $q$ in the original prime
count by a fixed factor, retaining width at most $.001X$ and
positive proportional area. The filter still applies. Thus the
intervals $I+2q$ contain a common interval $J$ of length $\gg X$.
We use $p\in J$. This also permits the version with the floor at
$K$, by taking $I$ where that floor is constant. Throughout, changing
$m$ by $O(1)$ leaves all estimates valid.

## 2. Auxiliary primes

Choose $w$ just above $\alpha/\theta$, put $\eta=1-\alpha/w$,
and write $x_+=\max(0,x)$. We need
$$
 \begin{gathered}
   \alpha+2w<5/12,\qquad (L-2)w<1,\qquad 6w<1,\\
   (L+2)w+\alpha-1+\eta(2(L-3)w-1)_+ < L(w-\alpha).           \tag{2}
 \end{gathered}
$$
Indeed at $w=\alpha/\theta$ the last inequality when the positive
part is active reduces to $\alpha<\alpha_L$. When inactive it is
$2w+(L+1)\alpha<1$, which holds even at the stated cutoffs.
All the inequalities have strict slack.

Fix a sufficiently large integer $N$ and then a sufficiently small
$\epsilon>0$, as in Section 4. For each of $h=1,2$ choose one
auxiliary prime in $[X^{w-\epsilon},X^w]$, congruent to $1\bmod 2M$.
For each of the $L$ variable offsets choose $N$ primes, one from
each of $N$ separate lists, in
$$
      [X^{(w-\epsilon)/N},X^{w/N}],\qquad
                 \ell\equiv1\pmod{2^{\lceil(m+1)/N\rceil}}.
$$
Require each assigned prime to divide its argument $p+h$. All
lists are disjoint. The prime-power formula gives the required
divisibilities of $\varphi(p+h)$, even for repeated factors.

By the [prime pool estimate](../pair_translation/modular.md#2-the-prime-divisors-of-the-shifted-columns)
the reciprocal sums are $\gg M^{-1}$ per constant list and
$\gg M^{-1/N}$ per variable list. The same partial summation
works for the rounded exponent, since $(w-\epsilon)\theta>\alpha$.
One can give each list a disjoint subinterval of exponents with
positive width. Remove from the constant lists all prime factors
of the bounded number of exceptional conductors in the
[progression estimate](../pair_translation/modular.md#1-a-uniform-progression-estimate)
at scale $X$ with a fixed exponent between $\alpha+2w$ and $5/12$.
This does not change these bounds.

Fix the two constant primes $\ell_1,\ell_2$. The conditions on $p$
so far specify a reduced class $p=p_0+D u$, with
$D=2M\ell_1\ell_2$, since the primes exceed 2. No exceptional
conductor divides $D$ by the cited estimate. Write $Y=X/D$.
The set $\mathcal B$ of $u$ giving primes in $J$ has
$|\mathcal B|\gg Y/\ln X$ and lies in an interval of length $O(Y)$.
It is independent of $\mathcal A$.

## 3. Separating the Fourier sums

Let $R$ be the product of all variable primes for an assignment.
Weight the assignments proportionally to $1/R$. This chooses each
prime independently, with probability proportional to its reciprocal.
We claim
$$
 \mathbb E_{\rm assignment}
  \frac R{|\mathcal A||\mathcal B|}
  \#\{(q,r,u)\in\mathcal A\times\mathcal B:
                \ell\mid p_0+Du+h(q,r)\text{ in every variable list}\}
                           =1+o(1).                            \tag{3}
$$
The estimate will be uniform in the two constant primes and $t$.

Use additive characters for each divisibility, so multiplication
by $R$ cancels their denominators. The all-zero term is 1. Group
the other terms by the set of active lists, those with nonzero
character index $j_\ell\bmod\ell$. The inactive assignments
average out. Let $kN$ lists be active, the largest number in a
single direction be $dN$, and put $A=k-d$. Then
$$
        0<k\le L,\quad 0<d\le3,\quad A\le L-3 .
$$
The last inequality follows by deleting the direction with three
full offsets, which leaves at most $(L-3)N$ active lists even if
it was not a largest active direction.

Write $F,G$ for the normalized exponential sums over $\mathcal A$
and $\mathcal B$, using uniform probability weights. Each Fourier
term apart from a phase is $F(\xi)G(\zeta)$, where
$$
          \xi=\sum_\ell j_\ell g_\ell/\ell,\qquad
          \zeta=\sum_\ell j_\ell D/\ell \pmod1.                \tag{4}
$$
Here $g_\ell$ denotes the two coordinates of the gradient of
the relevant $h$, reduced modulo $\ell$. Rational coefficients
are reduced using modular inverses. All auxiliary primes exceed
the fixed denominators, nonzero numerators and nonzero minors for
large $X$. The constant terms influence only the phase.

There are $O_N(X^{k(w-\alpha)})$ active assignments by counting
integers in the progressions. Their individual probabilities are
$O_{N,\epsilon}(X^{-k(w-\alpha)+k\epsilon})$ by Section 2.
Thus by Cauchy–Schwarz each active set contributes in absolute
value at most
$$
 O_{N,\epsilon}(X^{-k(w-\alpha)+k\epsilon})
 \left(\sum |F(\xi)|^2\sum |G(\zeta)|^2\right)^{1/2},            \tag{5}
$$
with both sums over all active assignments and all their active
indices, using counting measure. We may group the two sums differently.

For a sequence on $O(H)$ consecutive integers and frequencies
spaced by at least $\Delta$ on the circle, sampling its Fourier
sum has squared operator norm $O((H+\Delta^{-1})\ln X)$ at the
polynomial scales here. Indeed the row Gram matrix has entries
bounded by $O(\min(H,\|x-y\|^{-1}))$ by geometric summation, and
spacing bounds its absolute row sums by the claimed quantity.

For $G$ fix the entire active assignment. All frequencies $\zeta$
are distinct for this assignment by the Chinese remainder theorem,
since $D$ is a unit at each active prime. Their spacing is at least
$X^{-kw}$. Using the squared norm $1/|\mathcal B|$ of the input
weights and then summing over assignments gives
$$
 \sum |G(\zeta)|^2
   \le X^{k(w-\alpha)+((k+2)w+\alpha-1)_++o(1)}.               \tag{6}
$$

For $F$ project first perpendicular to a largest direction. More
precisely, take a primitive integer vector perpendicular to it and
complete that vector to the columns of a unimodular integer matrix.
Use the corresponding change of variables in $(q,r)$, leaving the
support in a box of side $O(X)$. The first frequency coordinate
sees exactly the $AN$ nonparallel lists.

Fix just
$$
              f=\left\lceil N(2A-1/w)_+\right\rceil
$$
of the nonparallel prime choices, leaving their character indices
free. This is possible since $Aw<1$. Between any two resulting
first coordinates the denominator of the difference divides the
least common multiple of the two nonparallel products, at most
$X^{(2A-f/N)w}\le X$. Distinct first coordinates are therefore
spaced by at least $1/X$.

A first coordinate identifies all the nonparallel primes by its
reduced denominator, since their coefficients and indices are
units. The disjoint lists identify their roles. Reduction at
each such prime then identifies its index. Thus inside a fiber
of this coordinate the nonparallel contributions to the second
coordinate are fixed. The remaining primes and indices are
recovered from the residual second coordinate in the same way.
There is no multiplicity, and within each fiber the spacing in
the second coordinate is at least $X^{-2dw}\ge1/X$.

Apply the sampling bound in the second variable separately in
each fiber, then in the first variable for each physical value
of the second variable. This costs $O(X^2(\ln X)^2)$ times the
squared input norm $1/|\mathcal A|$. Counting the choices of the
$f$ fixed primes gives
$$
             \sum |F(\xi)|^2\le X^{(f/N)(w-\alpha)+o(1)}.       \tag{7}
$$

## 4. Combining the bounds

Before rounding $f$, the inequality needed in (5)–(7) is
$$
       ((k+2)w+\alpha-1)_+ +\eta(2Aw-1)_+ < k(w-\alpha).
                                                               \tag{8}
$$
When the first positive part is active, subtract the right side.
The result increases in $k,A$, so (2) suffices. When it vanishes
and the second is active, the slack is at least $\eta(1-Aw)>0$
since $A\le k$. Both cases allow a uniform positive margin where
rounding is needed. Choose $N$ large enough to absorb the rounding
loss of at most $(w-\alpha)/N$. When both positive parts vanish,
$f=0$ and $k\ge1/N$. Now fix $\epsilon$ small enough to absorb
$2k\epsilon$ in the remaining margin for all of the finitely many
active sets. Equation (5) then saves a power of $X$, proving (3).

Let $\mathcal S$ be the sum over **all** assignments of the
reciprocal of their prime product, including the two constant
primes. By Section 2, $\mathcal S\gg M^{-(L+2)}$. Undoing the
normalization in (3) gives a lower bound
$$
                \gg \frac{X^3\mathcal S}{M(\ln X)^4}           \tag{9}
$$
for the total number of incidences of $(q,r,K)$ and assignments,
summing over the constant choices. Each incidence gives the two
desired labels with the original integer coefficients.

Each tuple $(q,r,K)$ has bounded multiplicity, since all the
assigned primes are at least $X^{(w-\epsilon)/N}$ and divide
specified positive integers of size $O(X)$. The poor pairs in the
[replacement argument](README.md#4-prescribing-the-residue-and-removing-repetitions)
cost at most $X^{2+o(1)}M$ incidences. This is negligible against
(9) since $(L+4)\alpha<1$. Every remaining tuple gives (1) on
distinct columns by the respective matching. We now show that
these incidences require a positive proportion of all depths.

## 5. An elementary upper sieve

Suppose two integral linear forms $an+b,cn+d$ have nonzero slopes
and determinant $ad-bc\ne0$. In an interval of length $H\ge X^\delta$
for fixed $\delta>0$, $H=O(X)$, the number of $n$ for which both
forms have no prime divisor below $H^{1/10}$ is
$$
        \ll_\delta \frac{H}{(\ln X)^2} U(ac(ad-bc)),\qquad
        U(b)=\prod_{\ell\mid b,\ \ell>2}(1+6/\ell)             \tag{10}
$$
with products over primes. We may instead require the condition
only at primes outside a fixed finite set, changing the constant.

Let $B=H^{1/10}/2$ and use odd primes $\ell\le B$ avoiding the
integer in $U$. There are two forbidden residues at each. On
squarefree products $m\le B$ of these primes put
$g(m)=\prod_{\ell\mid m}2/\ell$,
$h(m)=\prod_{\ell\mid m}2/(\ell-2)$ and $G_0=\sum_{m\le B}h(m)$.
Define weights on the same products by
$$
        \sum_{m\mid d}\lambda_d g(d)=\mu(m)h(m)/G_0 .
$$
Möbius inversion gives $\lambda_1=1$ and
$|\lambda_d|\le1/g(d)\le d$. For every survivor the sum of
$\lambda_d$ over products $d$ dividing the product of the two
forms equals one. Summing the square over the interval gives
an upper bound
$$
 H\sum_{d,e}\lambda_d\lambda_e g([d,e])+O(B^6)
                   = H/G_0+O(B^6).
$$
Indeed $1/g((d,e))=\sum_{m\mid(d,e)}1/h(m)$, and each counting
error before weighting is at most $[d,e]\le B^2$.

Restrict the primes to $\ell\le B^\nu$ for a small fixed
$\nu>0$. Under the product weights $h$ without the size cutoff,
normalized to mass one, the expected logarithm of the product is
$\sum 2\ln\ell/\ell\ll\nu\ln B$ by the elementary Chebyshev
bound. Thus at least half the mass has product at most $B$.
Consequently $G_0$ is bounded below up to a constant by the
product of $(1-2/\ell)^{-1}$ over these allowed primes.
Over all odd primes up to $B^\nu$ this product is $\gg(\ln B)^2$
by comparison with the square of the harmonic Euler product.
The omitted factors cost at most $U(ac(ad-bc))$ up to the fixed
constant, proving (10).

## 6. Counting at fixed depth

Fix $K$ and one complete assignment. Let $D_q$ be $M$ times the
product of the four primes or prime blocks assigned to the
$q$-dependent positions other than $p$. Let $D_r$ be the product
of all remaining assigned primes. Thus
$$
 D_qD_r=M\ell_1\ell_2 R,\qquad
 D_q\le X^{\alpha+4w+o(1)},\qquad D_r\le X^{(L-2)w}.
$$
In fact there are five $r$-positions and $L-7$ positions depending
on $s$. By (2) both moduli are at most $X^{1-\delta}$ for some
fixed $\delta>0$. The congruences at $p$ and the other four
$q$-positions specify at most one class of $q$ modulo $D_q$.
Here $K+2q\equiv1-2t\bmod 2M$ is either impossible or a class
modulo $M$. For each $q$, the other divisibilities specify one
class of $r$ modulo $D_r$, since $s$ has a nonzero fixed slope in
$r$ and all assigned primes are large.

Write $H_q=X/D_q,H_r=X/D_r$. In its class, $r$ must give two
primes $r,s$. As functions of $r$ these forms after clearing
fixed denominators are $r$ and
$$
                 -120r+3q+116\quad\text{or}\quad 3r+3q+92.
$$
Apply (10) to the progression parameter in a covering interval
of length $O(H_r)$ comparable to $H_r$. Ignore the fixed primes
dividing 100 in the second case. The slopes and determinant add
only fixed factors and primes of $D_r$ to those of $b(q)=3q+116$
or $3q+92$. The factor $U(D_r)$ is bounded since the number of
assigned primes is fixed. This gives at most
$$
                     \ll H_r U(b(q))/(\ln X)^2
$$
choices for each $q$.

For the sum over $q$ we claim
$$
    \sum_{\substack{q\ {\rm in\ its\ class}\\q,\ K+2q\ {\rm prime}}}
               U(b(q)) \ll H_q U(K)/(\ln X)^2,                 \tag{11}
$$
where $q$ stays in its original interval. To see this, discard
the bounded factors at primes dividing $6D_q$ from $U(b(q))$.
Expand what remains into $6^{\omega(d)}/d$ over squarefree
$d\mid b(q)$ coprime to $6D_q$. For each $q$ the part
$d>H_q^{1/2}$ is $O(H_q^{-1/2}X^{o(1)})$ by the divisor bound,
since $7^{\omega(b(q))}=X^{o(1)}$ uniformly. Each smaller $d$
imposes one further class modulo $d$. Apply (10) to $q,K+2q$
on this progression of step $D_q d$ and length comparable to
$H_q/d$ in the progression parameter. Its determinant is
$K D_q d$ and its slope factors are supported on $2D_q d$.
Since $U(D_q)$ is bounded, the resulting bound summed over $d$
is
$$
     \ll\frac{H_q U(K)}{(\ln X)^2}
                \sum_{d\ {\rm squarefree}}\frac{6^{\omega(d)}U(d)}{d^2}.
$$
The series converges by its Euler product, proving (11).

Thus at fixed $K$ the number of incidences summed over assignments
is at most
$$
                   \ll \frac{X^2\mathcal S}{M(\ln X)^4}U(K).
$$
Also $\sum_{K\in I}U(K)^2\ll X$, by expanding the product and
using $\#\{K\in I:d\mid K\}\ll X/d$ for $d\le 2X$. Indeed each
Euler factor of the resulting bound is $1+O(1/\ell^2)$.
Comparing with (9) after the poor pairs have been omitted, the
sum of $U(K)$ over successful depths is $\gg X$. Cauchy–Schwarz
gives $\gg X$ such depths, as claimed.
