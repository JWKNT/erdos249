# Two full addresses across a strict gap on the original row progression

For almost every strict pair of a large family, at almost every
physical start, we obtain independent uniform words from two
actual inputs on opposite sides of the gap. The random variable
is the **original row**, with all $N$ rows included. One can also
keep the entire opposite side intact in a first harmonic, with
the full reference and the true omission.

In particular the absolute error is inside the start average.
The [strict-site theorem](paired-intact-strict-sites.md) studies
the other order of averaging and reaches different slot ranges.
The proof below uses a linear twist on the sparse progression
and applies the gap majorant to autocorrelations.

## 1. The trial and the conclusions

Use the [disjoint trial](paired-disjoint.md#1-the-statistic).
For a large integer $X$ let
$$
 \begin{gathered}
  m=\lfloor\log_2 X\rfloor+1,\quad B=\ln m,\quad P=m/10,
  \quad \Pi=\prod_{p\le P}p,\\
  h=2p_*\Pi,\quad d_0=2h,\quad N=\lfloor X^{.8}\rfloor,\quad
  L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor ,
       \qquad e(y)=\exp(2\pi i y).
 \end{gathered}
$$
Here $p$ in a product runs over primes. Use the strict
pairs of [the gap majorant §3](paired-gap-correlation.md#3-a-majorant-for-strict-gaps)
with the multiplicities there. There are at least $X m^{-O(1)}$
pairs at every sufficiently large scale. For each gap $G$
use any prime $p_*\in[m^3,2m^3]$ dividing none of the integers
$G+b$, $|b|\le3m$. The start $t$ ranges over the original
consecutive scan of $3a-3+j$ with $4\mid a$, $.852X\le a\le.878X$
and $0\le j\le11$.

Write
$$
 \begin{aligned}
 V(y)&=\sum_{\substack{d\mid y,\ 1<d<y\\ (y/d,\Pi)=1}}\varphi(d)
       =yF_P(y)-\chi(y)-\varphi(y),\\
 F_P(y)&=\prod_{p\le P,\ p\mid y}(1-1/p),\qquad
             \chi(y)=\mathbf1_{(y,\Pi)=1},\\
 Y_k(y)&=\sum_{j=1}^k 2^{-j}V(y+j),\qquad
 D_k(y)=\Delta_h\Delta_G Y_k(y),\qquad \Delta_a f(y)=f(y+a)-f(y).
 \end{aligned}
$$
The identity for $V$ follows by factoring out the entire part
supported on the primes through $P$ and summing the totients
over divisors of the remaining factor, then removing the two
possible endpoints. With $r$ uniform on $[N,2N)\cap\mathbb Z$,
$x=t+d_0r$ and $i=0,1$, set
$$
   A_i=D_L(x)-D_m(t+ih),\qquad
   U_i=A_i-D_\infty(x)+D_\infty(t+ih).
$$
These are the actual and omitted turns with both original lengths.

Fix a range $C_*B^2\le n_*\le n_{\max}=o(m)$ and use integer parameters
$$
 n_*\le n_0\le n\le n_{\max},\qquad
 J=\lfloor c\sqrt{n_0}\rfloor,\qquad D=2^J,\qquad
 s=\lfloor\kappa n_0\rfloor
$$
for sufficiently small fixed positive $c,\kappa$ and sufficiently
large fixed $C_*$, so that $J\ge100B$.
For a fixed constant $C_0\ge500$ give the record $\mathcal R$ of
$r\bmod 2^{J+1}$ and the valuations at primes through $D$
at up to $C_0 J$ integer affine forms of $r$, capped at
$1+\lfloor\log_p D\rfloor$ for prime $p$. A zero value gets
the cap. The forms may be chosen after the pair, step and
start are known, before drawing the row. Take $c$ sufficiently
small in terms of $C_0$, allowing an extra $500J$ forms
for the end blocks used in the signed estimates.

### Uniformity and exceptional sets

For every choice of the prescribed families of tests below,
all but a proportion $O(2^{-c_2n_*})$ of strict pairs have the following
property. At each such pair all but $O(X2^{-c_2n_*})$ starts
satisfy the conclusions simultaneously for every legal step,
reference, indicated slot and choice of record, with uniform
errors tending to zero. All prescribed functions, messages
and multipliers must be fixed before the gap search. They
may depend on $X$, the step, slot parameters, signs and
reference. Dependence on $G,t,r$ is allowed only through
the displayed arguments. The exceptional pairs and starts may depend
on these families. Here $c_2>0$ is absolute. By decreasing
$c_2$ the conclusions can be required throughout every
window $|t'-t|\le 2^{c_2 n_*}$ within the scan at each
remaining start. Either orientation of the gap is allowed.
In particular the assertions hold on a common set of pairs
representing at least $X^{1/2+\delta-o(1)}$ distinct gaps
by the multiplicity bound in the gap majorant.

### Two words and a message

Set $z=x+uh+n$, $z'=x+G+u'h+n'$, for $u,u'\in\{0,1\}$.
Let $F,F'$ each be either $V$ or $\varphi$. For $[y]_s=\lfloor
2^s\{y\}\rfloor$, write
$$
             W_s=[2^{-n}F(z)]_s,\quad W'_s=[2^{-n'}F'(z')]_s .
$$
Then for $n_0\le n'\le n_{\max}$,
$$
 \boxed{\displaystyle
 \mathbb E_{\mathcal R}\left\|
   \mathcal L(W_s,W'_s\mid\mathcal R)-\mathcal U_s\otimes\mathcal U_s
             \right\|_{\rm TV}=o(1),}                         \tag{1}
$$
where $\mathcal U_s$ is uniform on the $2^s$ words.
In this range one may first multiply $F(z),F'(z')$ by
prescribed odd integers, allowing $2^s$ choices of multiplier
pairs. Also one may condition on any prescribed $s$-bit
message $M_0(r)$ of the **row alone**, with $2^s$ choices
of its map.
Section 8 extends (1) itself to $.001m\le n'\le .04m$ for $F'=V$
and $(.4+\epsilon)m\le n'\le(.6-\epsilon)m$ for
any fixed $0<\epsilon<.05$ and $F'=\varphi$.

In addition $W_s$ is uniform in the same mean conditional
total variation given $\mathcal R$, $M_0(r)$ and **any
prescribed $s$-bit message** $M_*(x+G)$ from the opposite side. Up
to $2^s$ choices of message map may be specified. No
uniformity is needed for the message.

### Keeping the entire opposite side

For $1\le|l|\le 2^s$ and up to $2^s$ prescribed pairs of
functions $b,b_0$ bounded by one, we have
$$
 \sup_{|a|\le1}
 \left|\mathbb E_r a(\mathcal R)b_0(r)b(x+G)e(l2^{-n}F(z))\right|=o(1).
$$
Thus in $A_i$ keep the reference and the entire opposite
remote side $\Delta_hY_L(x+G)$. On the marked side
$-\Delta_hY_L(x)$ keep every eligible $d\le D$ together
with the **whole** marked address $(-1)^u2^{-n}V(z)$,
counting each term once. One may also keep the entire
slots $j\le 2B-B^{4/5}$ and $j\ge L-J/4$ on the marked side.
Call the resulting turn $Z_i$. Then
$$
             |\mathbb E_r e(Z_i)|+
             |\mathbb E_r e(Z_i-U_i)|=o(1).
$$
The opposite remote side can equally use only the low list
or that list with any one address restored. The same estimates
hold reversing the sides, keeping the signs in $A_i$.
In fact the first $\lfloor J/4\rfloor$ bits of each turn
$Z_i,Z_i-U_i$ are uniform in mean conditional total variation
given the short record, $M_0(r)$, the first $J$ bits of the opposite
remote turn and a prescribed $s$-bit message from that side.
This leaves the full remaining terms on the marked side
unresolved.

## 2. The single-site estimate needed

Here and below $Q=2^n$. In the notation of
[the rank proof §§2–5](paired-intact-slot-rank.md), use
a progression $z=z_*+d_0r$ of length $N$ in $[X,5X]$ and put
$$
 g=(z_*,d_0),\quad H=d_0/g,\quad W=z/g,\quad
 \tau=d_0N/X=X^{-.05573\ldots+o(1)} .
$$
Assume $v_2(\varphi(g))\le n_0/1000$ for now. There is a subset
of the progression, independent of the frequency and linear
twist, of relative size $1-o(1)$ such that, for some absolute
$\nu>0$,
$$
 \sup_{\xi\in\mathbb R}
 \left|N^{-1}\sum_{r\ \rm retained}
                 e(l\varphi(z)/Q+\xi r)\right|\le Q^{-\nu},
                \qquad l\ne0,\quad (l,Q)\le Q^{.01}.          \tag{2}
$$
This immediately includes $V$ in place of $\varphi$ by its
affine correction. The restriction $n=o(m)$ matters in the
argument. In particular the arbitrary linear twist is allowed
even when it cancels that correction exactly.

Fix $0<\eta<.003$ and put $\epsilon=\eta^2$. We first work
with parameters fixed in terms of an arbitrary desired loss.
Require at least two primes
$$
          X^\epsilon<p\le X^\eta,\qquad p\equiv3\pmod4       \tag{3}
$$
in $W$. The mean tends to $\frac12\ln(1/\eta)$ and the
variance is at most the mean plus $o(1)$ by counting single
and double hits as in
[the early-slot estimate §4](paired-intact-early.md#4-two-medium-primes-and-a-separated-factorization).
The loss tends to zero with $\eta$. Exclude squares of
primes above $X^\epsilon$ at cost
$O(X^{-\epsilon}+\sqrt X/N)$.
By [uniform valuation control](paired-intact-early.md#3-uniform-valuation-control)
with threshold $B^{3/2}$, the probability that
$v_2(\varphi(gW))-v_2(\varphi(g))>n_0/1000$ is $o(1)$.
Also $v_2(W)$ has a geometric upper tail since $(W,H)=1$.
In the factorization $W=uv$ below impose
$v_2(u),v_2(\varphi(gu)),v_2(\varphi(v))\le .002n_0$ separately.
In the giant-prime branch impose only the first two
conditions, so the prime variable stays unrestricted.
The preceding bounds cover all losses, since $\varphi(a)$
divides $\varphi(b)$ whenever $a\mid b$.

## 3. Giant primes and arbitrary frequencies

Use the giant-prime branch of the rank proof, $W=up$ with
$p>X^{.735}/g^3$ the largest prime and
$Y=X/(gu)$, $R=\tau Y/H=N/u\gg X^{.535}/g^2$.
Require $p>P^+(u)$, and impose the square and medium-prime
conditions on $u$ alone since $p>X^{.30}$. At fixed $u$ the phase on
the prime variable is affine with linear coefficient
$$
              A=\alpha u+l\varphi(gu)/Q,
$$
where $\alpha$ is an arbitrary common number. We first remove
from the **estimate**, without changing the retained set,
those $u$ such that
$$
       \|d H^i A\|\le 2Q^{.1}/R_i
        \quad\text{for some }1\le d\le Q^{.1},\quad i=1,2,   \tag{4}
$$
where $R_1=R$ and $R_2=R\tau/H\gg X^{.335}/g\gg X^{.19}$.
Their total nominal length $\sum R$ is $\ll N Q^{-.7}$.
Indeed write $u=a q$ using a prime (3), and fix $a,d,i$
and a dyadic range of $q$. Then $dH^iA$ is an affine
function of $q$ with constant
$-dlH^i\varphi(ga)/Q$. Its reduced denominator exceeds
$Q^{.88}$ since $v_2(\varphi(ga))\le .002n_0$. Two hits $q,q'$
force the constant times $q-q'$ to be within
$O(X^\eta Q^{.1}/\min R_i)$ of an integer by cross multiplication.
This is $o(1/Q)$. Hence all hits lie in one class modulo
the denominator. The range has scale $\gg X^\epsilon\gg Q$.
Harmonic summation over $a$ and the ranges and summing $d,i$
give the claim.

For all other $u$ use Vaughan's identity as in the
[rank proof §3](paired-intact-slot-rank.md) with
$U=\lfloor X^{.245}/g\rfloor$. For each $H^iA$,
Dirichlet gives a reduced approximant of denominator $b$
between $Q^{.1}$ and $R_i/Q^{.1}$ to error at most $1/b^2$.
In Type I the elementary sum over $a\le U^2$ of
$\min(R/a+1,1/\|a HA\|)$ is
$$
              \ll m^2(R/b+U^2+b).
$$
Indeed on dyadic ranges of $a$ split into blocks of length
$\lfloor b/2\rfloor$ and use spacing $1/(2b)$, with no
near-zero exception below $b/2$. This gives the bound up
to powers of $m$ also with the log weights. In Type II
the two side lengths on progressions are
$S=\tau A_1/H,T=\tau B_1/H\gg X^{.045}$ for factor
scales $A_1,B_1$. Cauchy as in that proof costs in squared
relative size at most a polynomial in $m$ times
$$
   (ST)^{-1}\sum_{|j|\ll T}\min(S,1/\|j H^2 A\|).
$$
Here $ST\asymp R_2$, so the spacing estimate with the
second approximant saves $Q^{-.1}$ up to polynomial
factors, using $S,T\gg Q$. The logarithmic weights, prime powers, and
summation over $u$ are handled as in the rank proof. This
gives (2) in this branch with any sufficiently small
absolute $\nu$.

## 4. Balanced factors and a collision bound

Use [the separated factorization](paired-intact-early.md#4-two-medium-primes-and-a-separated-factorization)
with $\eta$ in place of its $\epsilon$. In detail, color all
primes above $X^\epsilon$ with $K_0$ colors. The first two
primes of (3) in color order are assigned to $v$ and $u$
respectively. Repeated colors among divisors of $W$ are
discarded, with loss $O(\eta^{-4}/K_0)$ for some coloring by
averaging. Keep all further prime factors up to $X^\eta$ in
$u$. Order the larger primes with those above $X^{.25}$
first, then by color. Adjoin to $v$ the shortest initial
segment making $v\ge X^{.25}$, and put $u=W/v$. Failure to
cross costs $O(\eta)+o(1)$ by the logarithmic moment there.
Do not impose a size cutoff on the small-prime part.

This gives finitely many separated patterns by specifying
the colors present, their size categories and membership
in (3), and the stopping color. The crossing and failure
before the last prime are tested on $v$ alone. We have
$(gu,v)=1$ and $u\ge X^{.265-\eta}g^2$ if a prime
above $X^{.25}$ occurs, otherwise $u\ge X^{.5}/g$.
Group the ranges of $u$ dyadically at scales $A_1$ and put
$B_1=X/(gA_1)$ so $v\asymp B_1$ and both scales are
$\gg X^{.25}$. Use a grid in $u$ of ratio $1+\xi\tau$
for small fixed $\xi>0$, keeping only the common interval
of $v$ in each box as in that factorization. This discards
a proportion $O(\xi+1/N)$ by uniqueness and the product
interval endpoints. There are $O_\xi(1/\tau)$ rectangles
per dyadic range, of lengths $O(\tau A_1),O(\tau B_1)$.
Use $\xi$ here only for this grid constant.

The following collision bound works on **either** factor.
Write $A$ for its dyadic scale,
$g_1=g$ or $1$ as appropriate, and $y$ for the factor.
Use intervals in the dyadic range of length $O(\tau_1 A)$
and bounded overlap, where $\tau_1=\tau Q^{-4}$. Let
$1\le d\le Q^4$. The number of pairs in matching intervals
of retained individual factors satisfying
$$
         y\equiv y'\pmod {Hd},\qquad
         \varphi(g_1y)\equiv\varphi(g_1y')\pmod Q
$$
is bounded by
$$
                 \frac{\tau_1 A^2}{Hd Q}\,Q^{.002+o(1)}.         \tag{5}
$$
The retained restrictions may depend on the individual
factor and its separated pattern only.

To prove (5), split the factors by $e=v_2(y)$,
$f=v_2(\varphi(g_1y))$, the odd part $b$ of $(y,Hd)$, and
the dyadic scale $P'$ of one chosen prime $p$ of (3) in $y$.
This costs $Q^{o(1)}$ by Cauchy on each collision class,
since $b\mid d$ as $(y,H)=1$. Write $y=2^e b a p$ and
$D'=Hd/(Hd,2^e b)$. The prime $p$ exceeds $Q^4\ge d$ and
all prime divisors of $H$ since $n=o(m)$. Thus $a,p$ are
units modulo $D'$, by construction of $b$ and $(y,H)=1$.
A collision requires equality of $ap$ modulo $D'$ and of
$$
      \frac{\varphi(g_1 2^e b a)}{2^{f-1}}\frac{p-1}2
                   \pmod {K},\qquad K=2^{n-f}.
$$
Here $e,f\le .002n_0$ on retained factors. In the positive
count replace $p$ by an integer $t\equiv3\bmod4$ in its
range, retaining the displayed formula. Keep the restrictions
on $a$ for that odd quotient to be defined. Put
$A_0=A/(2^e b P')\gg X^{.24}$. Matching intervals require
$|\ln(at)-\ln(a't')|\ll\tau_1$. For a fixed nonnegative
smooth compactly supported bump $w$ equal to one on a
sufficiently large interval around zero, majorize this
condition by a constant times
$$
  \tau_1^{-1}\int_{\mathbb R}
     w((\ln(at)-y)/\tau_1)\, w((\ln(a't')-y)/\tau_1)\,dy .
$$
This absorbs bounded overlap. Orthogonality of multiplicative
characters for both congruences and Plancherel in $y$ give
an upper bound by a constant times
$$
 \frac{\tau_1}{\varphi(D')\varphi(K)}
 \sum_{\chi\bmod D',\psi\bmod K}\int
  |\widehat w(\tau_1 v)|^2
         |P_{\chi,\psi}(v) B_{\chi,\psi}(v)|^2\,dv,           \tag{6}
$$
where $w$ is a fixed smooth bump, and
$$
 P_{\chi,\psi}(v)=
     \sum_{t\asymp P',\ t\equiv3\ (4)}
          \chi(t)\psi((t-1)/2)t^{iv}.
$$
The $B$ sum is
$$
 B_{\chi,\psi}(v)=\sum_a\chi(a)
       \psi\left(\varphi(g_1 2^e b a)/2^{f-1}\right)a^{iv}
$$
over the enlarged $a\asymp A_0$ range with the stated
unit and odd quotient conditions. The Fourier tail beyond
$X^{.06}$ is negligible to any power by rapid decay since
$\tau_1^{-1}=X^{.05573\ldots+o(1)}$. For each $\psi$ the
sum over $\chi$ of the integral of $|B|^2$ through this
height is
$$
          \ll D' X^{.06}A_0+A_0^2m\ll A_0^2m .
$$
Indeed the character sum forces $a\equiv a'\pmod{D'}$
at cost $\varphi(D')$. Off the diagonal,
$|\int_{-X^{.06}}^{X^{.06}}(a/a')^{iv}\,dv|\ll A_0/|a-a'|$.
Use $D'X^{.06}\le X^{.205+o(1)}$.

If $2^j$ is the conductor of $\psi$, uniformly in $\chi$
and the retained Mellin range,
$$
                   |P_{\chi,\psi}(v)|\ll P'2^{-j/2}.           \tag{7}
$$
Indeed split $D'$ into an odd squarefree divisor $R_0$
of $H$ coprime to $2d$ and the remainder $D_1\mid 8d^2$.
Apply [the short character sum (10)](paired-intact-activation.md#6-a-character-sum-on-a-short-interval)
with $\theta=\epsilon$ to $\chi_{R_0}$ in classes modulo $[4,2K,D_1]=X^{o(1)}$,
which is coprime to $R_0$. Its power error absorbs the
number of classes and the right side of (7). Its principal
term leaves a bounded integral times an odd complete mean
of modulus at most one and the dyadic complete mean of
$\chi_2(t)\psi((t-1)/2)$ on $t\equiv3\bmod4$.

For clarity let $2^i$ be the conductor of $\chi_2$, and
$R=\max(i,j+1)$. Bounded $R$ is trivial. Group the complete
mean by $t$ modulo $2^a$, $a=\lceil R/2\rceil+1$.
For shifts $2^a h$ the character quotients are evaluated
at $1+2^ah/t$ and $1+2^ah/(t-1)$, respectively. These
are linear characters in $h$ since $2a-2\ge R$.
The coefficients at nontrivial restrictions are odd by
primitivity at the corresponding conductors, testing the
last nonzero binary level. Thus the inner sum vanishes unless
$$
  2^{R-i}A'/t+2^{R-j}B'/(t-1)\equiv0\pmod{2^{R-a}} ,
$$
with odd coefficients at the active conductors. Only
$i=j+1$ is possible by valuation. In that case clearing
$t(t-1)$ gives a linear polynomial with odd slope,
leaving $O(2^{-j/2})$ of the classes. This proves (7).

Since the number of characters of conductor $2^j$ is
$O(2^j)$, inserting (7) in (6) costs just $O(m)$ in that
sum. Use $\varphi(D')\gg D'/m$, $K\ge Q^{1-.002}$ and
$(P'A_0)^2/D'\le A^2/(Hd)$ to obtain (5).

## 5. The product matrix with a real linear twist

Fix a dyadic factor range, a separated pattern and a compatible
pair of classes $u=a+Hi,v=b+Hj$. Apart from row and column
phases the matrix of the summands is
$$
        e(\beta i j) e(l\varphi(gu)\varphi(v)/Q) .
$$
Here $\beta$ is arbitrary but the same for all the rectangles
and classes in the range, since $r=(uv-x_0)/H$ with fixed
$x_0$. Put $T_1=\tau A_1/H,T_2=\tau B_1/H$, both
$\gg X^{.048}$. Take a reduced Dirichlet approximation
$b'/d$ with $1\le d\le T_1T_2/Q^4$ and
$|d\beta-b'|\le 2Q^4/(T_1T_2)$, also of error $\le1/d^2$.

For $d>Q^4$ the squared operator norm of the first matrix
on one rectangle is
$$
 \ll T_1T_2 m(1/d+1/T_1+1/T_2+d/(T_1T_2)).
$$
Use absolute row sums of the Gram matrix and the same
spacing bound as for Type II. The other matrix has rank
at most $Q$ and squared Frobenius norm $O(T_1T_2)$ even
with separated indicators. The rank inequality of
[the slot proof §5](paired-intact-slot-rank.md) therefore
bounds the sum by $T_1T_2 Q^{-1.5+o(1)}$. Aggregating the
$O_\xi(H/\tau)$ class rectangles costs only the nominal
volume $O_\xi(N)$ in that dyadic range.

For $d\le Q^4$, split each rectangle into $O(Q^4)$ intervals
in either coordinate, of respective lengths
$O(\tau_1 A_1),O(\tau_1 B_1)$ before progression restriction.
Within each resulting cell $e((\beta-b'/d)ij)$ is a product
of row and column phases up to $O(Q^{-4})$ by expanding
about the two initial indices. This error is charged once
over the actual retained tuples. The remaining finite Fourier
matrix uses the row feature
$(i\bmod d,\varphi(gu)\bmod Q)$ and the column feature
$(j\bmod d,\varphi(v)\bmod Q)$. Its norm on the two
full finite groups is at most
$$
                       \sqrt{d Q(l,Q)}
$$
by orthogonality. The squared norms of the vectors grouped
on each side are bounded by the two collision counts in
(5), since equality of indices modulo $d$ within an original
class specifies equality modulo $Hd$ in that factor.
For each split row interval and row class the other class
is determined, and there are at most $O(Q^4)$ split column
intervals. The same bound holds in reverse. As the original
rectangles vary, their one-coordinate projections have bounded
overlap depending only on $\xi$. Indeed the first projections
form a grid, and the second lie within relative $O(\tau)$
of its reciprocal grid. Thus the total row collision count
over all the cells and classes is at most
$$
       Q^{4.002+o(1)}\frac{\tau_1 A_1^2}{H d Q},
$$
and similarly on the column side. Cauchy bounds the total
sum by
$$
          N Q^{.002+o(1)}\sqrt{(l,Q)/(dQ)} .
$$
This proves (2), for example with $\nu=.01$, after summing
over dyadic scales and the fixed patterns. For any prescribed
loss choose $\eta$, the color count and the fixed grid
constant as in the rank proof. The savings just obtained
are by a fixed power of $Q$, with the lower threshold on $X$
allowed to depend on these choices. Taking losses down to
zero sufficiently slowly proves §2 uniformly.

## 6. A strict-gap transfer for sparse row progressions

Here is the part that avoids losing $X/N$ in the gap estimate.
Use the cyclic group $M=16X$ and the positive strict-pair
measure $\lambda$ of
[the gap estimate (3)](paired-gap-correlation.md#3-a-majorant-for-strict-gaps).
Put $Q_0=2^{n_0}$. For any bounded functions $|f|,|b|\le1$
on the group, suppose $f$ is supported in $[X,5X]$ and,
on each residue modulo $d_0$, its support range is tiled
by blocks of $N$ consecutive progression positions, with
$$
             \sup_\xi\left|\sum_{j=1}^N f(a+d_0j)e(\xi j)\right|
                                     \le N Q_0^{-\nu}            \tag{8}
$$
on each block. Zero padding is allowed. Then
$$
 \sum_G\lambda(G)\mathbb E_{t\bmod M}
    \left|\mathbb E_{N\le r<2N}
        f(t+d_0r)b(t+d_0r+G)w(r)\right|^2
                               \le Q_0^{-c_1}                  \tag{9}
$$
for an absolute $c_1>0$ and any prescribed weight $|w(r)|\le1$
independent of the start and gap.

Expand the square and translate $t$. With
$\Delta_j f(x)=f(x+d_0 j)\overline{f(x)}$ in this section,
the inner average is a weighted sum over
$|j|<N$ of
$$
       \mathbb E_x\Delta_j f(x)\Delta_j b(x+G).
$$
Each weight $N^{-2}\sum_r w(r+j)\overline{w(r)}$ with both
indices in range has modulus at most $1/N$. Fourier expand in
$x$ and $G$. For $T_*=Q_0^{\nu/4}$ all except
$O(T_*^2)$ frequencies cost $m^{O(1)}T_*^{-1/2}$ in total
by the gap bound and Parseval. The allowed range of $T_*$
contains this choice for all large scales since $n_0\ge C_*B^2$
and $n_0=o(m)$.

For each exceptional frequency $a/M$ one has
$$
       N^{-1}\sum_{|j|<N}
                 |\widehat{\Delta_j f}(a)|^2\ll Q_0^{-2\nu}.
                                                                  \tag{10}
$$
Indeed split $x$ into the blocks of (8). Each block interacts
with itself and at most its two neighbors. There is no wrap
for the nonzero terms because $Nd_0=o(X)$. For a pair of
blocks the unnormalized correlation sequence in $j$ is,
up to translation, the cross correlation of two length-$N$
sequences extended by zero, one carrying the extra additive
twist $e(-ax/M)$. Its squared $\ell^2$ norm is at most
$N^3 Q_0^{-2\nu}$ by (8) and Plancherel on the circle.
There are $O(M/N)$ pairs, so the triangle inequality and
the Fourier normalization prove (10). Bound the other
Fourier coefficient by one, use Cauchy in $j$, and pay
the total mass $m^{O(1)}$ per exceptional frequency.
This gives (9) with, say, $c_1=\nu/10$ after polynomial
costs. The proof applies to $-G$ as well.

## 7. Selection, conditioning and the genuine two-site law

Tile $x\in[2X,4X]$ in progression blocks as in §6, allowing
the last blocks to extend their full length. Use (2) on
each block with the corresponding $x\mapsto z$ offset.
Set the function to zero on classes with
$v_2(\varphi(g))>n_0/1000$, and use the retained exponential on
all remaining blocks, setting it to zero elsewhere. For each
choice of step, index and offset the number of blocks is
$O(M/N)$. The supports contain the required scan ranges,
before the row deletions. The analogous second function uses
the same construction in its own variable $x+G$, independently
of $G$. When a frequency vanishes retain just the indicator
of the same selected rows. If a given start uses good classes,
its row interval in either variable meets at most two blocks,
so the fraction deleted is $o(1)$ uniformly.

Bad classes cost $o(X)$ starts, simultaneously over all the
parameters for fixed $G$. Indeed for a uniform scan start
and $g=(z_*,d_0)$,
$$
 \mathbb E\,2^{v_2(\varphi(g))/2}
   \ll \prod_{p\mid d_0,\ p>2}
             (1+2^{v_2(p-1)/2}/p)\le \exp(O(B)).
$$
Expand over odd divisors of $d_0$ and use
$\Pr(d\mid z_*)\le1/d+O(1/X)\le 2/d$. The factor at two
is bounded, and the reciprocal sum over $p\le2m^3$ with
$2^j\mid p-1$ is $O(B2^{-j})$ by counting integers.
Thus the failure probability for $v_2(\varphi(g))\le n_0/1000$
is $2^{-\Omega(n_0)}$ even after summing polynomially
many choices. The same holds for the shifted input.

For every nonzero joint frequency with
$|l|,|l'|\le Q_0^{\kappa_1}$, take the nonzero frequency
as $f$ in (9), reversing the gap if needed. Include every
row weight $w(r)=b_0(r)e(\alpha r)$ with $\alpha$ rational
modulo one of denominator $\le Q_0^{\kappa_1}$, including
$b_0=1$ or a row message cell indicator. Take $\kappa_1$
sufficiently small relative to $c_1$. The
number of choices is $Q_0^{4\kappa_1+o(1)}$ including the
indices, steps and frequencies, with one further factor
$Q_0^{\kappa_1}$ for extra prescriptions. This accommodates
the $2^s$ pairs of odd multipliers since they do not change
the dyadic gcd in (2). It also covers all message cells and
opposite functions used below, since $2^{6s}\le Q_0^{\kappa_1}$
for sufficiently small $\kappa$.
The lower mass $1/X$ per strict occurrence and the supply
$X m^{-O(1)}$ give by (9), two applications of Markov and
the union bound, for all but a vanishing proportion of pairs
and then all but $o(X)$ scan starts, a simultaneous bound
$Q_0^{-c_1/4}$ on all these absolute row means. Indeed
the proportion of failing pair-start combinations is
$O(Q_0^{-c_1/2+5\kappa_1+o(1)})$ at fixed $n_0$.
Sum over $n_0\ge n_*$ and bound the exceptional proportion
of pairs and conditional proportion of starts by the square
root of this total bound. The claimed window follows by
a union bound. For a two-site test involving
a zero frequency this step uses the reflected estimate when
needed, so the common trimmed measure is independent of the
Fourier test.

For details of conditioning, use the prime-block expansion
in [the short-record proof §2](paired-intact-information.md).
At a prime remove the levels forced by the common factors
of a form's two coefficients. Each additional level $a$
requires one class modulo $p^a$ or is impossible. Thus for
a bounded test of the specified record the expansion has a
common positive error majorant of row mean
$\exp(-\Omega(J))$, and the retained terms are linear
combinations of row characters with total coefficient norm
and denominators at most $\exp(C J^2)$. To see the error
bound, use the independent uniform
prime residues in that proof. Each active level costs at
most $\min(1,(C_0+500)J/p^a)$ in probability. The rounding error
on rows for each simultaneous residue is $O(1/N)$, acceptable
after $\exp(O(J^2))=X^{o(1)}$ terms. One may omit prime
two from the expansion and supply $r\bmod 2^{J+1}$ exactly
at cost $2^{O(J)}$. These estimates are uniform for
the forms chosen after the good start and pair are known.
For $c$ small this cost is $\le Q_0^{\kappa_1/2}$.

For a union of the joint binary cells depending arbitrarily
on the record, enlarge by $Q_0^{-\kappa_1/4}$ in each
coordinate and smooth by product Fejér kernels of order
$\lfloor Q_0^{\kappa_1}\rfloor$. Dividing by
$1-O(Q_0^{-\kappa_1/2})$ gives a pointwise majorant of
size at most two, with uniformly vanishing excess in
integral if $\kappa<\kappa_1/8$. Apply the record expansion
to **this bounded test with the two angles as parameters**.
The positive error is therefore paid once, independent of
the number of frequencies. By linearity each angular Fourier
coefficient has the same retained expansion bound. Apply
the simultaneous row estimates to all nonconstant terms,
paying $O(Q_0^{2\kappa_1})$ for their number. The constant
term just integrates against the actual record distribution,
up to the common error and $o(1)$ trimmed mass. Apply also
to the complementary union. Duality proves the total
variation statement. In the asymmetric version the same
argument with one bounded record test suffices.

### Restoring the ends and the whole opposite side

Give the records of the first $20J$ and the last
$1+\lfloor J/4\rfloor$ slots of each remote column, and the
first $20J$ slots past $L$. The reference depends only
on fixed data. All these records fit within the allowance
of §1. For each slot in the initial block they give exactly
the low sum, using the extra valuation level to check
complementary coprimality at primes through $P<D$.
Even summed over all $d\le D$ the weights $\varphi(d)$
total $O(D^2)$, so all the remaining low terms per column
cost $O(D^2 2^{-20J})$.

For $y$ in a terminal or omitted slot use
$$
 \varphi(y)=yF_D(y)+O(Xm/D)
$$
by the bound $O(m)$ on the number of prime factors.
Evaluate $F_D$ from the record and freeze the linear factors
$y$ at $r=N$, at cost $O(d_0N)$ per input. Since
$X2^{-L}=m^{1+o(1)}$ and $J\ge100B$, this determines
the genuine remote omission and the terminal block to
$$
   O\big(m^3 2^{J/4}(2^{-J}+d_0N/X)\big)=o(2^{-J/2}),
$$
including the infinite tail by $V(y)\le y$.

For a fixed remote input $y$ consider
$$
 T(y)=\sum_{m^{10}<p\le X^{1/B^5},\ p\mid y}v_2(p-1).
$$
Its independent mean is $2B+O(\ln B)$ by
[the score estimate §2](paired-intact-slot-word.md#2-the-score-and-the-fourier-test),
with hit probabilities $1/p$. For each fixed $1\le k\le4$,
$\sum v_2(p-1)^k/p\ll B$ on the same prime range by summing
the level estimates of
[uniform valuation control](paired-intact-early.md#3-uniform-valuation-control)
against $O_k(j^{k-1})$ at level $j$.
The fourth moment about that independent mean is $O(B^2)$.
Indeed for independent hits only patterns without singletons
survive in the expansion, bounded by $O(B+B^2)$. Each
actual intersection of up to four hits differs by $O(1/N)$
by the progression, so the rounding error in this moment
is $O(m^4 X^{4/B^5}/N)$.
Consequently $T(y)\ge 2B-B^{4/5}$ simultaneously at all the
$O(B)$ addresses with $j\le 2B-B^{4/5}$ apart from
$O(B^{-1/5})$ of the rows,
by the fourth moment bound and a union bound.
At those addresses $\varphi(y)$ therefore vanishes modulo
$2^j$. The affine correction $yF_P(y)-\chi(y)$ is determined
modulo $2^j$ from $r\bmod 2^{J+1}$ because $d_0F_P(y)$
is an integer.

Now take $b(x+G)=e(\Delta_hY_L(x+G))$, or the indicated
restricted variants. The other factors in either claimed
first harmonic, except for the entire marked address, are
bounded functions of the record up to $o(1)$ in mean.
The asymmetric estimate proves the assertions about $Z_i$.

## 8. Giving a message from the opposite side

Let the first address of §1 be in the stated range. Give
an arbitrary message $M_*(x+G)$ of $\lfloor\kappa n_0\rfloor$
bits, where the function $M_*$ is fixed before choosing the
gap and the start. For instance, one can give a block from
one or several actual addresses, or from the aggregate of
**all** the opposite remote inputs. The first address still
has the conditional uniform word law of §1 given this message
and all the valuation data there. The functions may be
specified separately for every step and parameter choice.
Up to $2^{\kappa n_0}$ alternative prescriptions are allowed
simultaneously on reducing $\kappa$.

Indeed in (9) choose $b$ to be each message-cell indicator.
For the row message choose $b_0$ to be each of its cell
indicators, here and in the two-word proof of §7.
For a union of binary cells in the first angle depending on
the message and record, smooth only in the first angle and
apply the same record expansion separately at each message
value. Only nonconstant angular coefficients need (9).
Sum those estimates over message values, which costs an
extra $Q_0^\kappa$ per $s$-bit message at most. Neither the discarded mass,
the smoothing error nor the positive truncation majorant
pays this factor. They are bounded pointwise or in mean
once on the disjoint message cells. In particular the
positive majorant depends on the valuation sites only,
independently of the bounded test. The same proof applies
on reversal of the two sides. As throughout, any additional
sites used for the valuation data are fixed within the row
average.

Taking the message to be $W'_s$, it remains only to verify
its conditional marginal to prove (1). The triangle
inequality adds the two errors. This gives two extensions,
both without the row message $M_0(r)$.

* For $.001m\le n'\le .04m$ and $F'=V$ use
  [the conditional word theorem §1](paired-intact-joint-word.md#1-statement).
  Indeed $J^2=o(m)$, $s=o(m)$ and the extra row residue
  has modulus $X^{o(1)}$. Here one may additionally
  condition both words on any prescribed $s$-bit function
  of $\varphi(z')\bmod 2^{n'}$. Include those bits in the
  message with $W'_s$, and use the marginal conditioned on
  the entire residue, then average.
* For $(.4+\epsilon)m\le n'\le(.6-\epsilon)m$ and
  $F'=\varphi$ use
  [the middle bits theorem (3)](paired-intact-chirp.md#theorem-1-middle-bits-after-affine-subtraction).
  Its disclosed record contains the shorter one here and
  it supplies a linear number of uniform bits. Likewise
  one may condition both words on the low $s$ bits of
  $\varphi(z')$.

The proof permits the combined $2s$-bit messages in these
applications, since even with $2^s$ prescriptions their
cells cost at most $Q_0^{3\kappa}$ against the
$Q_0^{\kappa_1}$ allowance. The functions supplying the
additional bits are prescribed before the gap search.

### Uniformity of the partially restored turns

For either $Z_i$ or $Z_i-U_i$ give the first $J$ bits
of the specified opposite remote turn along with the
prescribed $s$-bit message and keep $M_0(r)$ separately.
Since $s/J\to\infty$
the combined message fits within $2s$ bits. Use the extra
record in §7 along with any $C_0J$ forms of §1. Outside
$o(1)$ of the rows the turn equals a rotation known from
these data plus the marked term $(-1)^u 2^{-n}V(z)$
to $o(2^{-J/2})$. Couple its unsigned $s$-bit word,
conditional on these observations, to a uniform word and
fill in the suffix independently, at mismatch probability
$o(1)$ on average. The resulting continuous uniform angle
after reflection if needed and rotation lies within
$2^{-J/2}$ of a boundary for the first $\lfloor J/4\rfloor$
bits with probability $O(2^{-J/4})$. This proves the claim
for both turns separately.

### A necessary law on the remaining actual high divisors

Suppose the original cosine mean $\Re\mathbb E_r e(A_i)$
for one reference stays above $.31$ throughout the scan.
Work at a good pair and good start from §1 inside
$[2.57X,2.58X]$. Denote by $B_+$
the actual full upper remote turn $\Delta_hY_L(x+G)$, where
$Y_L(x)=\sum_{j=1}^L2^{-j}V(x+j)$. Let $P_{\rm site}$ be
the **whole** signed term $\pm2^{-n}V(z)$ on the lower
remote side, let $B_{\rm low}$ denote the other lower-side
terms through $2^J$, and write $R$ for the remaining
$d>2^J$ terms of that side, at all its other addresses.
Thus
$$
 A_i=P_{\rm site}+B_{\rm low}+R+B_+-D_m(t+ih).
$$
The first $\lfloor J/4\rfloor$ bits of $R$ are uniform in
mean conditional total variation given the short record
and the first $J$ bits of $B_+$, even with the extra $s$-bit
message from the upper side and $M_0(r)$. In fact the assertion
holds also with $R$ replaced by the lower-side sum of all
terms outside the chosen address.

To see this use [the small-lift estimate](paired-intact-point.md)
to replace $A_i$ by the true $U_i$ modulo one to uniform error
$O(2^{-5h})$ in turns. Thus $R$ equals $-(Z_i-U_i)$ up
to this error with the low list and the marked site on
the lower side, using the entire upper side. Apply the
same coupling with this additional error. Adding back
$B_{\rm low}$ only changes the known rotation, up to
$O(2^{-18J})$. It remains consistent with exact
agreement on recombining the four parts of $A_i$.
