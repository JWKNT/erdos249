# Real windows in the matching sieve

The [deletion argument](chen-tail.md) suffices to separate real tails.
Here we charge the full relative width of a window in the collision
count, up to factors $(\ln X)^{o(1)}$.

Put $L=\ln X$, $B=\ln L$, $J=\lceil B^2\rceil$,
$Z=\exp(B^3)$, $U=\exp(B^{1/3})$ and $e(z)=\exp(2\pi i z)$.
Write $s_i=\sum_{h\ge1}2^{-h-1}\varphi(i+h)$.

## 1. A window on one line

Let $n(t)=Nt+n_0$, $v(t)=Vt+v_0$ be distinct integral affine
forms with positive slopes. On an interval of $T\ge X^\delta$
integer parameters both lie in $[2.4X,2.7X]$, where $\delta>0$
is fixed. All coefficients have size at most $X^C$ for fixed $C$.
Form a nonzero integer $\mathcal D$ from $NV$ times all
**nonzero** pairwise determinants among the $2J$ forms
$$
             n+j,\quad v+j,\qquad 2\le j\le J+1.
$$
Assume
$$
         \#\{p\text{ prime}: U<p\le L^2,\ p\mid\mathcal D\}
                              \le B^{10}.                       \tag{1}
$$
Take any four more integral affine forms with nonzero slopes,
coefficients of size $\le X^C$ and distinct rational roots.
Count only parameters at which all four are primes exceeding
$X^\delta$. For any real $z$ and $0\le D\le C B\ln B$, the number with
$$
              |(s_{n+1}-s_{v+1})/X-z|\le \exp(-D)
$$
is
$$
                     \ll T L^{-4+o(1)} \exp(-D).               \tag{2}
$$

Divide the parameter interval into $\lceil\exp(B^2)\rceil$
subintervals of nearly equal length and fix a representative
$t_*$ on each. Write $f_Z(w)=\prod_{p\le Z,\,p\mid w}(1-1/p)$
and use the record variable
$$
 R=\sum_{j=2}^{J+1}2^{-j}
       \left(\frac{n(t_*)+j}{X} f_Z(n+j)
                -\frac{v(t_*)+j}{X} f_Z(v+j)\right).
$$
The change from the normalized tail difference is at most
$O(2^{-J}+L/Z+\exp(-B^2))=o(\exp(-D))$, as in
[the truncation estimate](chen-tail.md#1-a-finite-record-of-the-real-tails).

## 2. Fourier estimate with excluded primes

In the independent record model choose $t\bmod p$ uniformly and
independently at primes through $Z$. We claim
$$
             |\mathbb E e(uR)|\ll |u|^{-2},\qquad
              \exp(\sqrt B)\le |u|\le \exp(CB\ln B).          \tag{3}
$$
We detail the changes to the [marked prime argument](carry-density.md#3-rapid-decay-in-the-independent-residue-model).
Put $w=|u|$ and condition on all residues except at primes
$w^\alpha<p\le w^{1/2}$ with $p\nmid\mathcal D$,
for a sufficiently small fixed $\alpha>0$. The omitted primes
dividing $\mathcal D$ in this band have reciprocal sum
$$
 \ll B^{10}w^{-\alpha}
    +\frac{J^2 L}{\max(L^2,w^\alpha)}
                    \ll w^{-\alpha/3},                        \tag{4}
$$
since $\ln|\mathcal D|=O_C(J^2L)$ and $w^\alpha>U$ eventually.

Index the hits by the $b\le2J$ distinct rational roots of
the forms. At each remaining prime the probability is $1/p$ per
root and $1-b/p$ for no hit. Choose $\gg\ln w$ early roots.
For $N>V$ take $n+j$ with $2\le j\le\lfloor(\log_2 w)/4\rfloor$
and $N/(N,V)\nmid n_0+j$. These roots are private by the
[root calculation](chen-tail.md#3-deleting-one-prime).
Exchange forms if $V>N$. For equal slopes take the larger
form and all its early slots. Each shared root then has
identical arguments in the two sums with weights in ratio
$1:2^{-h}$ for some integer $h\ge1$.

The remaining primes have reciprocal sum $\ln(1/(2\alpha))+o(1)$.
For any fixed $l$, fewer than $l$ distinct early roots receive
hits with probability $\ll_l w^{-4}$ if $\alpha$ is sufficiently
small independently of $l$. Indeed take a union over the
$O_l((\ln w)^l)$ possible sets and bound the probability of
missing the other early roots by the exponential of minus their
number times the reciprocal sum. The total hit count is at
most $C_\alpha J$ outside probability $\ll\exp(-J)$ by the
factorial moment bound.

Mark one prime uniformly at each of the first $l$ distinct hit
early roots. Temporarily deleting these hits leaves an assignment
with at most $C_\alpha J$ occupied primes. At each marked root
the phase change on restoring a prime $p$ is $e(\pm v_*/p)$ with
$$
                 w^{3/4}/B^3\ll v_*\le 4w .
$$
Indeed the fixed product there is at least
$\prod_{p\le Z}(1-1/p)\gg B^{-3}$, and the equal-slope factor
if present is at least $1/2$. Different marked roots affect
disjoint slots. The probability ratio on restoration is
$1/(p-b)$ per prime. The uniform marking factors are at most
one and depend only on the counts at the chosen roots.

The [reciprocal prime sum estimate](carry-density.md#2-an-exponential-sum-over-primes)
on dyadic intervals and partial summation give
$$
          \left|\sum_p\frac{e(\pm v_*/p)}{p-b}\right|
                          \ll w^{-\xi}
$$
for some fixed $0<\xi<\alpha/3$, where the sum runs over free
primes in the band. Indeed at dyadic scale $P$ we have
$P^{1/4}\le v_*/P\le P^{O(1/\alpha)}$ eventually. Equation (4)
and the cost $O_\alpha(Jw^{-\alpha})$ of the occupied primes
preserve a power saving. Impose distinct labels by inclusion-exclusion.
A group of $s\ge2$ coincident primes costs
$O_s(w^{-\alpha(s-1)})\ll_s w^{-\xi s}$ by absolute values.
For any fixed list of marked roots the probabilities of
unmarked assignments sum to at most one. Taking $l$ with
$\xi l>4$ absorbs the $O_l((\ln w)^l)$ choices and proves (3).

The model probability of $|R-z|\le2\exp(-D)$ is at most
$\exp(-D+o(B))$. Indeed majorize the indicator by a constant
times $(\sin(\pi x)/(\pi x))^2$ at $x=(R-z)\exp(D)/5$,
whose Fourier transform is triangular. The resulting bound is
$$
      O\left(\exp(-D)\int_{|u|\le\exp D}
                        |\mathbb E e(uR)|\,du\right).
$$
Use the trivial estimate below $\exp(\sqrt B)$ and (3) above it.

## 3. Transferring and sieving simultaneously

On each subinterval of length $T_0$ take the upper expansions in
[the record comparison](chen-tail.md#2-independence-with-a-sufficiently-small-error)
for the event in Section 2. Here the mean number of nonempty
outcomes is $O(J\ln B)$. Use $m=\lceil B^4\rceil$ and the
binomial coefficient of order $m$ to majorize overflow. Sum
the upper Bonferroni bounds (even order among $m-1,m$) for
the prescribed records with
at most $m$ nonempty outcomes. The resulting nonnegative
majorant has independent mean at most the model probability
plus $O(\exp(-B^3))$, and contains at most
$O(Z^{2m}(4J)^{2m})=X^{o(1)}$ signed residue tests.

Multiply by the [upper sieve](chen-collision.md#2-the-one-dimensional-sieve)
at primes $Z<p\le T_0^\sigma$ for the four forms. Use fixed
$\sigma>0$ small enough that the expansion has at most
$T_0^{1/2}$ residue tests and $T_0^\sigma<X^\delta$.
The primes dividing the slopes or nonzero determinants cost
at most $L^{o(1)}$ as there. The mean of this nonnegative
upper bound in the independent model is
$$
    \ll L^{o(1)}(\ln Z/\ln T_0)^4=L^{-4+o(1)} .
$$
The two expansions use disjoint primes. By CRT their main
term is the product of their means times $T_0$ and the rounding
cost is $T_0^{1/2}X^{o(1)}$. This proves (2) after summation.

## 4. How many lines can fail the determinant test?

Take the integers from [the averaged Chen argument](chen-average.md)
with $\ln Y\asymp B\ln B$ and $\alpha=1-1/a$ for $5/2\le a\le a_*$.
Write $\mathcal C$ for the multiplier family, $N_c$ for its
cardinality and $F$ for its common totient. Use
$$
 n=cp,\quad n+1=d\ell q,\qquad v=c'p',\quad v+1=d'\ell' q',
$$
in $[2.4X,2.7X]$, with $\ell,\ell'\le X^{1/2-\delta}$ as there.
Retain only one type. Either all $\ell=1$ or all $\ell$ are
prime above $X^{.09}$. Fix $0\le k\le C B\ln B$ integral.
For equal $W(n)=W(v)$, where $W(n)=\varphi(n)+\varphi(n+1)/2$,
and $2^k\mid p-p'$, use [the line of integer solutions](chen-collision.md#3-four-distinct-forms-and-the-step-of-the-progression).
Denote its common weighted parameter by
$$
      w=2p+b(q-1),\quad b=\varphi(\ell),\quad H=2d\ell+cb,
      \quad g=(H,H'),\quad J_0=(2^k,(d\ell H'-d'\ell'H)/g).
$$
Use $H',b'$ from the other center. Then
$$
   n=\frac{cd\ell w+c b(d\ell-1)}{H},
   \qquad w=w_0+\frac{HH'}g\frac{2^k}{J_0}t,                   \tag{5}
$$
and similarly for $v$. Choose the smallest positive $w_0$ on
this progression as origin. The coefficients are polynomially
bounded. Include only parameter choices admitting a nondiagonal
prime match. In particular the two functions are distinct and
the four prime forms have distinct roots as proved in the link.
That argument uses $H,H'\le X^{1/2-\delta+o(1)}$.

For $\ell=\ell'=1$ the slopes and all determinants in (1) have
logarithmic size $O(B\ln B)$ per integer by (5). Thus (1)
holds automatically. In the prime case hold $c,d,c',d'$ fixed
and view $\ell,\ell'$ as two variables. Every prime in (1) must
divide at least one **nonzero value** on a list of $O(J^2)$
integer polynomials of bounded degree and coefficient sizes
$\exp(O(B\ln B))$. Indeed include $cc'dd'\ell\ell'HH'$.
Away from its prime divisors the change of variable from $w$
to $t$ is invertible at odd primes. Determinants within a row
then cause no further losses above $U$. For cross determinants
include
$$
 cd\ell\left(c'b'(d'\ell'-1)+hH'\right)
     -c'd'\ell'\left(cb(d\ell-1)+jH\right)
                      \qquad(2\le j,h\le J+1).
$$
Identically zero polynomials can be omitted.

In each dyadic box of the two variables with side lengths at
least $X^{.09}/2$, the proportion of **all integers** violating
(1) is at most $\exp(-B^3)$. First set aside primes
at which some remaining polynomial vanishes identically modulo
that prime. There are $O(J^2 B\ln B)$ such primes by choosing
one nonzero coefficient per polynomial. At any other prime
$r>U$ the fraction of residue pairs on which some polynomial
vanishes is at most $O(J^2/r)$ by the root bound in two variables.
Take $m=\lceil B^7\rceil$. Failure of (1) requires at least $m$
such primes through $L^2$. Products of any $m$ of them are
$\le L^{2m}=X^{o(1)}$, so CRT and the interval lengths give
the upper bound
$$
    \frac{4}{m!}\left(C_1J^2\sum_{r\le L^2,\ r\ {\rm prime}}1/r
                     \right)^m \le \exp(-B^3)
$$
for the proportion. Complete dyadic boxes may be used even at
the endpoints of the ranges.

## 5. The joint collision bound

With either one of the two types in Section 4, suppose
$0\le D\le\ln N_c$ and $0\le k\le C B\ln B$.
The number of ordered pairs $n\ne v$ with
$$
   W(n)=W(v),\quad p\equiv p'\pmod{2^k},\qquad
        |s_{n+1}-s_{v+1}|\le X\exp(-D)
$$
is at most
$$
           \boxed{\frac{X N_c^4}{F^3 L^4}
                      2^{-k}\exp(-D+o(B)).}                    \tag{6}
$$
To see this, first discard lines whose parameter interval
contains fewer than $X^\delta$ integers. There are at most
$X^{1-2\delta+o(1)}$ lines, hence this costs $X^{1-\delta+o(1)}$,
negligible in (6). By (5) and $w\ll X/F$, each longer interval
has length at most
$$
           \ll \frac X{F^3 2^k}\frac{gJ_0}{\ell\ell'} .        \tag{7}
$$
On lines satisfying (1) apply (2). It remains to sum
$gJ_0/(\ell\ell')$, accounting separately for the other lines.

Here are the details for the larger multipliers. The
[fixed determinant](chen-collision.md#4-a-fixed-determinant)
is bounded by $Y^{O(1)}$ and is nonzero apart from the case
of identical multipliers in two prime slots. Outside this
exception $g\le Y^{O(1)}$. Since $J_0\le2^k$, summing (7)
even without any sieve on the lines failing (1) costs
$\ll X\exp(-B^3+O(B\ln B))$ by Section 4. This includes the
$O(L^2)$ dyadic boxes and all multipliers.

For each integer $1\le A\le Y^{O(1)}$ and each fixed $\rho>0$,
$$
                        \sum_{m\mid A}m^{-\rho}=\exp(o(B)).
$$
Indeed the log of the Euler product is
$O_\rho(\sum_{p\mid A}p^{-\rho})=o(B)$ by splitting at $B$
and using $\ln A\ll B\ln B$. We use this bound in two cases.

* If both $\ell,\ell'$ are prime and the determinant is nonzero,
  follow [Section 5 of the matching sieve](chen-collision.md#5-at-least-one-active-slot-and-nonzero-determinant).
  Sum over odd parts $m$ of $g$ dividing the fixed determinant
  and $0\le j\le k+O(\ln Y)$ with
  $2^j\mid d\ell c'b'-d'\ell'cb$. Both primes have one
  prescribed class modulo $m$ if consistent. Given $\ell'$,
  the class of $\ell$ modulo $2^{j-1}$ is fixed for $j\ge2$.
  The reciprocal sum is $\ll L^{o(1)}/(m^2 2^j)$ by the
  single-form sieve on each dyadic interval. This estimate
  remains uniform for moduli up to $\exp(O(B\ln B))$ since
  each interval has length at least $X^{.09}/2$. The weight
  $m2^j$ leaves a factor $1/m$, giving $\exp(o(B))$ for
  the sum at fixed multipliers.
* If $\ell=\ell'=1$, the [congruence calculation](chen-collision.md#6-two-inactive-slots)
  forces $c'\equiv c$ and $d'\equiv d$ modulo $gJ_0$.
  Since multiplier pairs are distinct we have $gJ_0\le 4Y$.
  At fixed $c,d,g,J_0$, apply [the unit class bound (3)](chen-average.md#1-the-two-families-and-the-divisor-condition)
  to $c'$ and $d'/2$ in moduli $gJ_0$ and $gJ_0/(2,J_0)$
  respectively. After weighting this costs at most
  $N_c^2\exp(o(B))(gJ_0)^{1-2\theta}$ with $\theta=.55$.
  The sum over $g\mid c+2d$ and $J_0\mid2^k$ has the same
  bound without the last factor, by $2\theta>1$.

Thus these regular cases contribute at most
$N_c^4\exp(o(B))$ to the weight sum. Finally for two prime
slots with identical multipliers we can ignore the real
window and (1) altogether. The [same-multiplier divisor average](chen-collision.md#7-two-active-slots-with-the-same-multipliers)
bounds the weight sum by $N_c^2 L^{1+o(1)}$. Its proof uses
only $c,d=X^{o(1)}$, $k=O(B\ln B)$ and the one-form upper
sieve with polynomially bounded coefficients. Even using (7)
without sieving, the resulting contribution is negligible in
(6) since $\exp(D)\le N_c$ and $\ln N_c\asymp B\ln B$.
This completes the proof.
