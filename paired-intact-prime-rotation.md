# Prescribed rotations with two long intervals of controlled slots

This supplement to [Block rotation](paired-intact-block-rotation.md)
allows the active slot and its odd numerator to be prescribed.
At a chosen row we control the first $\asymp\sqrt m$ slots and
the true tail starting $\asymp\sqrt m$ slots before the original
short cutoff. Both statements hold at the same starts, with the
same gap, references and original odd pairing.

The construction writes one physical input as a fixed product
times a variable prime. We sieve the prime to keep the actual
omissions small at all the required vertices. Grouping the
sieve primes by size keeps the conductors within the range of
Gallagher's prime number theorem. The resulting bounds still
allow exact compensation by the intervening proper-divisor sum.

## 1. The trial and the counts

Use the cells and notation of [Early rotation §1](paired-intact-early-rotation.md#1-notation-and-results).
Write $X$ for the first scale of the cell and $x$ for any scale
in it. In particular
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\quad B=\ln m,\quad
 P=m/10,\quad H=2\prod_{q\le P}q,\quad N=\lfloor x^{.8}\rfloor,\\
 L=\left\lfloor\log_2\frac{x}{m\exp(\sqrt B/4)}\right\rfloor,
 \qquad L_0=\min_x L,\qquad \rho=\exp(-1/(8\ln2)).
 \end{gathered}
$$
Products indexed by $q$ use primes. For a legal gap $F$ use
a legal step $h=pH$ with $m^3\le p\le2m^3$ prime and
$p\nmid F+j$ for $|j|\le3m$. Put $\Delta_d f(t)=f(t+d)-f(t)$,
and use $N\le r<2N$, $i=0,1$ and
$$
 \begin{aligned}
 V(z)&=\sum_{\substack{1<d<z,\ d\mid z\\(z/d,H)=1}}\varphi(d),&
 Z_j(t)&=\sum_{l=1}^j2^{-l}\Delta_F V(t+l),\\
 D_j(t)&=\Delta_h Z_j(t),&
 P^j_{r,i}(t)&=D_j(t+2rh)-D_j(t+ih),\\
 A_{r,i}(t)&=D_L(t+2rh)-D_m(t+ih),&
 Y_{r,i}(t)&=P^\infty_{r,i}(t),\qquad U_{r,i}(t)=A_{r,i}(t)-Y_{r,i}(t).
 \end{aligned}
$$
Thus $P^j$ uses a common cut, $A$ uses the two original cuts
and $U$ is the true omitted angle. All angles are in turns.

**Theorem.** Fix $0<\epsilon<1/10$. For sufficiently small
constants $c,c_\epsilon>0$ put
$$
 W=\lfloor c\sqrt m\rfloor,\qquad J=\lfloor c\sqrt{m/B}\rfloor,
 \qquad s_*=\lfloor J/4\rfloor,\quad s_1=\lfloor W/2\rfloor,\quad
 w=\lfloor c_\epsilon\sqrt B\rfloor .
$$
In every sufficiently late cell prescribe **any legal strict gap,
legal step and row** $r_*$ occurring in that cell. Also prescribe
any integer $2\le k\le W/2$ and any odd $b\bmod 2^{s_1+1}$.
There are at least $X^{1-\epsilon}$ centers
$u\in[2.58X,2.61X]$ with the following properties.

For a row $r$ and $0\le s\le s_1$, use three placements
$t=u+ah-s$ with turns
$$
 \theta_{a,i,s}=\frac b{2^{s+1}}
   \begin{cases}
      (-1)^i & a=-1,\\
      1 & a=-2r,\\
      -1 & a=-2r-1 .
   \end{cases}
$$
At each center consider the two assertions with parameters
$K,D,s_0$. They are required simultaneously for both references
and all $0\le s\le s_0$.
$$
 P^j_{r,i}(t)\equiv\theta_{a,i,s}\mathbf1_{\{j\ge k+s\}}
                         \pmod1\qquad (1\le j\le K),             \tag{1}
$$
$$
 |Z_j(t+vh)-Z_\infty(t+vh)|\le e^{-D}
              \qquad (j\ge L_0-D,\ v=0,1,2,2r,2r+1).          \tag{2}
$$
The bound (2) is in the reals. In (1) each slot other than
$k+s$ contributes an integer.

The following counts hold together throughout the cell.
Each row count refers to (1) and (2) together.

| $K$ | $D$ | $s_0$ | Placements | At least this many rows |
|---|---|---|---|---|
| $W$ | $W$ | $s_1$ | all three | $N^{1-\epsilon}$ |
| $J$ | $W$ | $s_*$ | all three | $N^{1-o(1)}$ |
| $J$ | $w$ | $w$ | all three | $(\rho^3-\epsilon)N$ |
| $J$ | $w$ | $w$ | $a=-1$ | $(\rho-\epsilon)N$ |

**The prescribed row is included in all four conclusions**
whenever present. For $K=J$ and $s_0=w$, (1) alone holds
at all three placements on all but $Nm^{-1+o(1)}$ rows.
Taking $k\le J/2$ places the rotation within the prefix
for all four conclusions. For larger $k$ and $K=J$, (1)
asserts integrality throughout whenever $k+s>J$.
At $a=-1$ the start is common to all rows. The other two
placements allow the start to depend on the row.

All starts are interior to $I=[2.56X,2.63X]\cap\mathbb Z$ since
$Nh=X^{.8+.1/\ln2+o(1)}=o(X)$. Section 7 gives the corresponding
signed estimates, including a sum over distinct starts across
all prescribed numerators.

## 2. The active slot and the first $J$ slots

We use the assignments of [Block rotation §2](paired-intact-block-rotation.md#2-congruences-at-the-inactive-slots)
with a common factor on the reserved inputs. Write $\mathcal P$
for the primes of $(P/2,P]$. At most one $|z|\le W$ has $F+z$
divisible by more than three quarters of $\mathcal P$, since
$2W<P/2$. If this offset exists and is positive set $\sigma=-1$,
otherwise $\sigma=1$. For $F'=\sigma F$ the exceptional offset
$z_*$ is now nonpositive whenever present.

Choose $S$ to be the product of $k-2$ distinct primes in
$\mathcal P$ congruent to $3\bmod4$, each dividing $F'+z_*$
if there is an exceptional offset. The prime number theorem
for the fixed progression gives at least $(1/4-o(1))|\mathcal P|$
choices even under this restriction. For $k=2$ take $S=1$.
In particular $\ln S=O(WB)=o(m)$.

Set $f=(1-\sigma)F/2$. The active input is $n=S\ell$ for
a variable prime $\ell$ with
$$
      n\in(2.585X,2.605X]+f,\qquad u=n-f-k .
$$
Put $v_S=\varphi(S)/2^{k-2}$, an odd integer, and impose
$$
              \ell\equiv1-2\sigma b v_S^{-1}\pmod{2^{s_1+2}} .
$$
Since $\ell=X^{1-o(1)}$ exceeds all primes of $S$, we have
$v_2(\varphi(n))=k-1$ and
$-\sigma\varphi(n)/2^{k-1}\equiv b\bmod2^{s_1+1}$.
Changing $\sigma$ chooses which side of the gap contains $n$.
The sign of the original difference $\Delta_F$ is retained.

At the three placements the physical labels at slot $j$ have
the form
$$
 \begin{gathered}
      n+dh+\nu F'+z,\qquad z=j-k-s,\qquad \nu=0,1,\\
      d\in\mathcal B(r)=\{0,1,-1,2r-1,2r,-2r,-2r+1,-2r+2,-2r-1\}.
 \end{gathered}
$$
For $1\le j\le J$ and $0\le s\le s_*$ the offsets satisfy
$1-k-s_*\le z\le J-k$. This interval is contained in
$[-W,W]$ and has at most $2J$ integers.
Reserve $(\nu,z)=(0,0)$ and also $(1,z_*)$ if present.
Include these labels even when their offsets lie outside
this shorter interval.
For every other $(\nu,z)$ in the shorter interval assign $J$ distinct
unused primes $q\in\mathcal P$, disjoint from $S$, with
$q\nmid\nu F'+z$. Impose
$S\ell\equiv-\nu F'-z\bmod q$.
There are at least $|\mathcal P|/4$ initial candidates at
each assignment and at most $(4J+2)J+k$ primes used in total.
Since $|\mathcal P|\sim m/(20B)$, this is possible for small
$c$. We may exclude one specified odd prime from all the
assignments on $\ell$, as needed in §3. Since $q\mid H$,
the totient at every unreserved label is divisible by $2^J$
for every row.

For each reserved label with $d\in\mathcal B(r_*)$ other than
$n$ itself, force divisibility by $s_*+2$ fresh distinct primes
in $(e^{6W},2e^{6W}]$. Use disjoint sets across labels.
Avoid the one excluded prime and all divisors of
$dh+\nu F'+z$. This difference is nonzero for $\nu=1$ by
$p\nmid F'+z$, and for $\nu=0$ by $d\ne0$. Its logarithmic
size is $O(m)$, so the prime number theorem supplies ample
choices. The conditions on $\ell$ are again reduced residue
classes. Write $R$ for the product of these fresh primes.
Then $\ln R=O(JW)=o(m)$.

For every $r\equiv r_*\bmod R$ all the forced divisibilities
persist. Moreover all reserved labels are divisible by $S$,
since $S\mid H$ and $S\mid F'+z_*$ when that label is present.
Thus the reserved totients other than $\varphi(n)$ have
valuation at least $(k-2)+(s_*+2)=k+s_*$. Both reserved
offsets are nonpositive, so their slot numbers are at most $k+s$.

Use the [pointwise identity of Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation)
$$
 V(y)=y\prod_{\substack{q\le P\\q\mid y}}(1-1/q)
                       -\mathbf1_{(y,H)=1}-\varphi(y).
$$
The first two terms are affine along $y+dh$ and cancel in
$P^j_{r,i}$ slot by slot. The only surviving totient is at $n$
in slot $k+s$, if present. Its coefficient before the weight $2^{-k-s}$
is $-\sigma$ at $a=-1,i=0$ and $+\sigma$ at $a=-1,i=1$.
At $a=-2r$ it is $-\sigma$ for both references, and at
$a=-2r-1$ it is $+\sigma$. This gives (1) with $K=J$ and
$s_0=s_*$ on the indicated row progression.

The conditions on $\ell$ so far give one unit class modulo
$M_0$, independent of $b$ in its modulus, with
$$
       \ln M_0\le (4J+2)J\ln P+O(JW+W)
                      \le(4c^2+o(1))m.
$$
All its odd prime factors are at most $P$ or above $e^{6W}$.

## 3. Prime estimates and extension through $W$

### The estimate over primitive characters

We use [Gallagher's prime number theorem in the form of
Zaccagnini, Lemma 6.3](https://people.dmi.unipr.it/alessandro.zaccagnini/psfiles/didattica/circle.pdf#page=14).
See also the [Landau–Page lemma and Gallagher estimate,
Ramaré, Theorems 11.1–11.2](https://ramare-olivier.github.io/Maths/ChennaiLectures2010.pdf#page=61).

Fix $\tau=1/10$. The following consequence holds with an
absolute $\xi_0>0$. For large $y$ take
$e^{\sqrt{\ln y}}\le Q\le y^{\xi_0}$ and $y/200\le H'\le y$.
Write
$$
 E(\chi)=\sum_{\substack{y-H'<\ell\le y\\\ell\ {\rm prime}}}
               (\ln\ell)\chi(\ell)-\mathbf1_{\{f_\chi=1\}}H'
$$
for a primitive character of conductor $f_\chi$. Then
$$
       \sum_{\substack{\chi\ {\rm primitive}\\ f_\chi\le Q\\
                        \chi\ne\chi_{\rm exc}}}|E(\chi)|
                           \le \tau H'.                         \tag{3}
$$
There is at most one excluded real primitive character
$\chi_{\rm exc}$ and $|E(\chi_{\rm exc})|\ll H'$ if it exists.

Indeed apply Lemma 6.3 with the upper size parameter $y$,
conductor limit $Q$, and the indicated interval. The lemma
bounds the sum after the principal and exceptional corrections
by
$$
    \ll (H'+y/Q)\,G(Q)\exp(-c_2\ln y/\ln Q)
$$
for $Q\le y^{c_3}$ with absolute $c_2,c_3>0$. Here $G(Q)=1$
in the absence of an exceptional zero and
$G(Q)=(1-\beta)\ln Q=O(1)$ for the possible exceptional zero
$\beta$ near one. Drop the exceptional summand before undoing
its correction. The principal integer count differs from $H'$
by at most one. Since $y/Q=o(H')$, choosing $\xi_0<c_3$
small enough gives (3). The ordinary prime number theorem
bounds the dropped character trivially. In the von Mangoldt
version, the additional prime power cost over the whole family
is $O(Q^2\sqrt y\ln^2 y)=o(H')$ on taking $\xi_0<1/10$.
The exceptional conductor, if present, has an odd prime divisor
for large $y$. Real primitive characters of two-power conductor
have conductor at most eight, so their fixed real zeros are
bounded away from one.

### The primes for the longer prefix

First apply (3) with $y=\exp(C_2W)$, $H'=y/2$ and $Q=e^W$,
where $C_2>\max(12,2/\xi_0)$ is fixed. Then
$\sqrt{\ln y}=\sqrt{C_2W}\le W$ for large $W$, and
$Q=y^{1/C_2}$. The modulus $2^W$ is at most $Q$.
Its characters have distinct primitive inducers and none can
be exceptional. All tested primes are odd. Orthogonality
therefore gives total weight at least
$(1-\tau)y/(2\varphi(2^W))$ to primes $1\bmod 2^W$ in
$(y/2,y]$. There are at least $e^{8W}$ of them for large $W$.

For each $d\in\mathcal B(r_*)$, $\nu=0,1$ and each integer
$$
                     1-k-s_1\le z\le W-k ,
$$
except the single triple $(d,\nu,z)=(0,0,0)$, take one
distinct such prime $q$. Avoid the one excluded prime
for the main application of (3) below, and all divisors of
$dh+\nu F'+z$. We have $|z|\le W<h$, so
for $\nu=0$ this difference is nonzero by the excluded triple.
For $\nu=1$ this follows by legality. There are
$O(m)$ forbidden primes at each choice and $O(W)$ choices to
make. Impose $q\mid n+dh+\nu F'+z$, a reduced condition on
$\ell$. This gives $2^W\mid\varphi(n+dh+\nu F'+z)$.

Write $R'$ for this product of new primes. Since $|\mathcal B(r_*)|=9$
and there are $W+s_1\le3W/2$ offsets,
$$
                       \ln R'\le 27 C_2 W^2 .
$$
The primes exceed $2e^{6W}$ for large $W$. For every
$r\equiv r_*\bmod RR'$ the extra divisibilities cover
$1\le j\le W$ for all $0\le s\le s_1$ except the central
input $n$. The signs in §2 and the prescribed class of $\ell$
give (1) through $W$ with $s_0=s_1$. On the larger progression
$r\equiv r_*\bmod R$ the first $J$ slots still obey (1) for
$0\le s\le s_*$.

### The main prime interval

For the prime $\ell$ of §2 take
$$
      y=(2.605X+f)/S,\quad H'=.02X/S,\quad Q=X^\xi ,
$$
with $0<\xi<\min(\xi_0/2,\epsilon/10,1/100)$ fixed. Here
$y=X^{1-o(1)}$, $H'\ge y/200$ since $F\le .076X$, and
$e^{\sqrt{\ln y}}\le Q\le y^{\xi_0}$ for large cells.
The choice of $S$ precedes this application. If there is
an exceptional conductor, leave out one of its odd prime
divisors from all the assignments on $\ell$ in §§2–3.
That divisor can belong to $S$ without affecting the argument.
Thus the combined modulus $M=M_0R'$ has no exceptional
conductor dividing it. For fixed $p,r_*,k$ the same $S,M$
and prime assignments can be used for every $b$.

We take $c$ small enough that $M\le Q$ with room for additional
factors. Section 4 specifies this choice and proves that a sieve
on the terminal inputs can be imposed in the same interval.

## 4. A sieve with bounded character coefficients

For each prime $P<q\le e^{5W}$ specify a set $\mathcal H_q$
of at most $120W$ forbidden unit classes for $\ell\bmod q$.
We claim that the total $\ln\ell$ weight of primes in the main
interval satisfying the required class modulo $M$ and avoiding
all these restrictions is at least
$$
       \frac{H'}{2\varphi(M)}\,\mathfrak S,\qquad
       \mathfrak S=\prod_{P<q\le e^{5W}}(1-z_q),\qquad
       z_q=|\mathcal H_q|/(q-1).                               \tag{4}
$$
The sieve primes are coprime to $M$. The proof keeps the product
of moduli in each term small, then bounds the coefficient of
each primitive character **after** collecting all contributions
to that character.

### Truncation in each band

Group the primes in bands $\mathcal Q_j$ given by
$5W/2^{j+1}<\ln q\le5W/2^j$ intersected with the indicated range,
$j\ge0$. There are $O(B)$ nonempty bands. By Mertens' theorem
$\sum_{q\in\mathcal Q_j}1/q\le\ln 2+o(1)$ uniformly, since
the upper endpoint is at most the square of the lower endpoint
and every lower endpoint is at least $P$ after intersection.
Thus $\mu_j=\sum_{q\in\mathcal Q_j}z_q\le C_1W$ for an absolute
$C_1$. Also $\max z_q\ll W/m=o(1)$, whence
$\mathfrak S\ge\exp(-O(BW))=X^{-o(1)}$.

Write $I_q$ for the indicator of $\mathcal H_q$ on the unit
group. Fix $K_0$ sufficiently large depending only on $C_1$
and put $K'=2\lceil K_0 W/2\rceil$. In each band form
$$
 U_j=\sum_{\substack{D\subseteq\mathcal Q_j\\|D|\le K'}}
              (-1)^{|D|}\prod_{q\in D} I_q,\qquad
 V_j=\sum_{\substack{D\subseteq\mathcal Q_j\\|D|=K'}}
                            \prod_{q\in D} I_q .
$$
For $f_j=\prod_{q\in\mathcal Q_j}(1-I_q)$ we have
$0\le f_j\le U_j$ and $0\le U_j-f_j\le V_j$ by Bonferroni.
Telescoping the product gives the pointwise lower bound
$$
    \prod_j f_j\ge\mathcal L
      :=\prod_j U_j-\sum_j V_j\prod_{i\ne j}U_i .
$$
Each monomial uses primes of log product at most
$\sum_{j\ge0}5K'W/2^j=10K'W$.

All fixed constants used to define $K_0,C_2,\xi$ can be chosen
before $c$. In addition to the greedy assignment bound in §2
take $c$ so small that
$$
   (4+27C_2+10K_0+1)c^2<\xi\ln2 .
$$
Since $\ln X=(m+O(1))\ln2$, the bounds on $M_0$ and $R'$
imply $M\exp(10K'W)\le Q$. In particular $R'\le X^\xi$.

### The coefficients

Use normalized Fourier coefficients on products of the unit
groups, writing $\widehat I_q(\chi_q)$ for the average against
$\overline{\chi_q}$. Put
$\mathfrak S_j=\prod_{q\in\mathcal Q_j}(1-z_q)\ge e^{-2C_1W}$.
We claim
$$
 \begin{array}{ll}
  \widehat U_j(1)=\mathfrak S_j(1+O(e^{-W})),&
  |\widehat V_j(\chi)|\le e^{-W}\mathfrak S_j,\\
  |\widehat U_j(\chi)|\le
       \mathfrak S_j(2\max_q z_q+e^{-W})&(\chi\ne1).
 \end{array}                                                   \tag{5}
$$
Let $\mathcal A$ be the primes of this band where $\chi$ has
nonprincipal component, and $a=|\mathcal A|$. If $a>K'$ the
coefficients vanish. Otherwise the coefficient of $U_j$ is
$$
   (-1)^a\left(\prod_{q\in\mathcal A}\widehat I_q(\chi_q)\right)
       \sum_{\substack{D\subseteq\mathcal Q_j\setminus\mathcal A\\
                       |D|\le K'-a}}
                   (-1)^{|D|}\prod_{q\in D}z_q .
$$
For $V_j$ take only degree $K'-a$ with positive sign.
If $a\le K'/2$, the cost of replacing the last sum for
$U_j$ by the full product is bounded by
$$
   \sum_{b'\ge K'/2}\mu_j^{b'}/b'!
                     \le e^{-(2C_1+2)W}
$$
by taking $K_0$ large, using $b'!\ge(b'/e)^{b'}$.
This also bounds the corresponding degree for $V_j$.
After dividing by $\mathfrak S_j$, the full product term
has magnitude at most
$\prod_{q\in\mathcal A}(z_q/(1-z_q))$ since
$|\widehat I_q|\le z_q$. For $a>K'/2$ use the direct bound
$(\max z_q)^{K'/2}e^{\mu_j}$ for both coefficients. This
proves (5). Taking products across bands gives
$$
     \widehat{\mathcal L}(1)=(1+o(1))\mathfrak S,\qquad
     \sup_{\chi\ne1}|\widehat{\mathcal L}(\chi)|
                                     =o(\mathfrak S).           \tag{6}
$$
Indeed the sum of terms with a $V_j$ costs only $O(Be^{-W})$
relatively. In the product of the $U_j$ every nonprincipal
character uses at least one nonprincipal band.

Expand the required class modulo $M$ by characters and multiply
by the Fourier expansion of $\mathcal L$. The resulting
characters have distinct primitive inducers. Indeed they all
live on the same product of unit groups, and each primitive
character has a unique lift to this modulus. A character with
nonzero coefficient has conductor dividing $M$ times the
product of the sieve primes of some monomial, hence at most
$Q$. All tested primes $\ell$ exceed every prime in the ambient
modulus. Thus their values under induction are unchanged.

Each coefficient has magnitude at most
$(1+o(1))\mathfrak S/\varphi(M)$. By (3) the total error from
the nonexceptional characters is at most
$(\tau+o(1))H'\mathfrak S/\varphi(M)$. The possible exceptional
character has nonprincipal component outside $M$, so by (6)
contributes $o(H'\mathfrak S/\varphi(M))$. The principal
coefficient in (6) now gives (4).

### A count on a row progression

We also need a sieve on an interval of $Y\ge X^{.7}$ consecutive
integer parameters. Here each prime may forbid at most $120W$
arbitrary classes, including zero. The same lower polynomial with
$z_q=|\mathcal H_q|/q$ has independent mean
$(1+o(1))\mathfrak S$ by the principal calculation in (5)–(6).
Its interval mean differs from that mean by
$$
             O(B\exp(20K'W)/Y)=o(\mathfrak S).
$$
Indeed group monomials by the squarefree product
$d\le\exp(10K'W)$ of their primes. Each occurs with coefficient
bounded by $O(B)$, and the number of occurrences of its residue
conditions has rounding error at most $d$ by CRT. Sum over
these products and use $\exp(20K'W)\le Q^2$.

## 5. Terminal tails and the long interval counts

Apply (4) to forbid all prime factors in $(P,e^{5W}]$ at
each of the labels
$$
 u+dh+vF+L_0+1+j,\qquad
 d\in\mathcal B(r_*),\quad v=0,1,\quad -2W\le j\le4W .          \tag{7}
$$
There are at most $18(6W+1)\le120W$ labels. Each excludes at
most one unit class of $\ell$ at each prime because $u=S\ell-f-k$
and $S$ is invertible there. Each prime $\ell$ counted gives
a different center $u$. Their number is at least
$$
      \frac{H'\mathfrak S}{2\varphi(M)\ln y}
        \ge X^{1-\xi-o(1)}\ge X^{1-\epsilon},
$$
using $H'=.02X/S$, $S=X^{o(1)}$, $\mathfrak S=X^{-o(1)}$
and $M\le X^\xi$.

At any cut in (2) with $D=W$ the tail for $u+dh-s$ uses only
indices $j\ge-2W$ of (7) and later labels, because $s\le W$.
At a label $z$ in (7), [Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation)
gives
$$
         V(z)\le z\sum_{\substack{q\mid z\\ q>P}}\frac1q
                         \ll Xm e^{-5W}
$$
since $z=O(X)$ has $O(m)$ prime factors. The weight is
$2^{-L_0-1-j-s}$ and $X2^{-L_0}\ll m\exp(\sqrt B/4)$.
The cost through $4W$ is therefore
$O(m^2\exp(\sqrt B/4)2^{2W}e^{-5W})$. The cost past $4W$
is $O(m\exp(\sqrt B/4)2^{-4W})$ by $V(z)\le z$ and the
geometric sum, even including the linear growth in $j$.
Together these give (2) with room to spare for $r_*$.

For a moving row impose (7) with $r$ in place of $r_*$.
Use successively $r=r_*+R_0z'$ with $R_0=R$ and $R_0=RR'$,
where $z'$ varies over consecutive integers. The moving labels
have slopes $\pm2hR_0$, invertible at each sieve prime except
$p$. At $p$ the residues are already good for all rows by
(7), and the three fixed vertices remain good. Thus the count
at the end of §4 applies to the moving labels.

In detail, write $N_{\min},N_{\max}$ for the extreme row counts
in the cell. They satisfy $N_{\max}<1.01N_{\min}$ at late cells.
Even in the common row interval $[N_{\max},2N_{\min})$ there
are $\gg N/R_0$ possible $z'$. Since $R=X^{o(1)}$ and
$R'\le X^\xi$, this length exceeds $X^{.7}$ in both applications.
The number remaining is at least
$$
       \frac{N}{R_0}\exp(-O(BW))\gg
       \begin{cases}
          N^{1-o(1)} & R_0=R,\\
          X^{.8-\xi-o(1)} & R_0=RR',
       \end{cases}
$$
with fixed constants absorbed in the exponential. In the second
case $X^{.8-\xi-o(1)}\ge N^{1-\epsilon}$ since $\xi<\epsilon/10$.
These counts are in addition to the separate verification at
$r_*$ whenever it occurs. Applying §§2–3 proves the first two
rows of the theorem's table.

## 6. The high-density estimates

For unrestricted rows and $s\le w$, it suffices at every moving
reserved label to have at least $w+2$ more prime factors outside
$S$. This is the argument of [Block rotation §4](paired-intact-block-rotation.md#4-the-rows-and-signs).
For clarity count distinct primes $m^5<q\le N_{\min}^{1/B^2}$
dividing each such label. If the count is $Z$, then
$$
   \mathbb E_r B^{-Z}
       \le\prod_q(1-(1-1/B)/q)+o(m^{-10})
       \le m^{-1+o(1)}
$$
with the product over this range. Indeed the slope $\pm2h$
is invertible there. Use even Bonferroni near order $100B$
on the hits independently retained with probability $1-1/B$.
The reciprocal sum is $B-O(\ln B)$, so the independent error
is at most $B^l/l!=o(m^{-10})$ for the chosen even order
$l=100B+O(1)$ by the factorial bound. The aggregate rounding
error is at most $N^{-1}N_{\min}^{O(1/B)}$. Since
$B^{w+2}=m^{o(1)}$, Markov over the bounded number of moving
reserved labels gives the claimed exceptional proportion
$m^{-1+o(1)}$. The fixed labels were already treated in §2.

For the short terminal bound, the three fixed vertices satisfy
(2) with $D=W$. For the moving vertices apply
[Early rotation §6](paired-intact-early-rotation.md#6-the-true-tails-and-the-remaining-rows).
In detail, use the labels in (7) with $r$ variable, for
$-2w\le j\le10B$, excluding prime factors
$$
      P<q\le Q_j=P\exp((1/4+2c_\epsilon)\sqrt B)2^{-j}.
$$
There are two moving vertices at $a=-1$ and six at the three
placements together. Write $b_0=2$ or $6$. Since $Q_{-2w}<p$,
each label forbids one class modulo each such prime. If $h_q$
is the size of the union of classes, Mertens' theorem gives
$$
 \sum_{q>P}h_q/q
    \le 2b_0\sum_{j\ge-2w}\frac{(\ln(Q_j/P))_+}{\ln P}+o(1)
    \le \frac{2b_0(1/4+2c_\epsilon+2c_\epsilon\ln2)^2}{2\ln2}+o(1).
$$
Here the first sum on the right uses the usual prime number
theorem error uniformly on $O(\sqrt B)$ nonempty intervals.
Also $\max h_q/q=o(1)$. The proportion passing these exclusions
is $\prod_{q>P}(1-h_q/q)+o(1)$ by fixed-order Bonferroni and
CRT, followed by increasing the order. Each fixed order costs
$m^{O(1)}/N$ in rounding and the independent error at order
$j$ is bounded by $O(1)^j/j!$. The resulting lower bound for
the proportion is $\exp(-b_0/(16\ln2))-\epsilon/2$ for small
enough $c_\epsilon$ and large cells.

In the bound for $V$ in §5 the other primes at each label cost
on average, after weighting, at most
$$
 O\left(m\exp(\sqrt B/4)2^{-j}
 \left[\frac1{\max(P,Q_j)\ln P}+\frac1p+\frac{P^4}N+
                    \frac m{P^4}\right]\right).
$$
Use the residue count through $P^4$ except at $p$, partial
summation for the squared reciprocals and the trivial factor
count above $P^4$. Summing over $j$ gives
$O(\exp(-2c_\epsilon\sqrt B))$. The contribution past $10B$
is negligible. This common bound over the cuts and predecessors
proves (2) with $D=w$ after deleting $o(N)$ rows by Markov.
Together with (1) this gives the last two rows of the table.

## 7. Bounds for the original gains

For each line of the table let
$$
 \mathcal M_{r,i}(t)=P_{r,i}^{L_0-D}(t)-P_{r,i}^{K}(t),\qquad
 d_{r,i}(t)=\|\mathcal M_{r,i}(t)
                 +\mathbf1_{\{k+s\le K\}}\theta_{a,i,s}\|.
$$
Use the prescribed placements and predecessor range in that
line. In particular $k+s\le K$ throughout the first line,
and throughout the other lines whenever $k\le J/2$.
Equations (1)–(2) give
$$
 |U_{r,i}|\le4e^{-D},\qquad |Y_{r,i}-P^{L_0-D}_{r,i}|\le4e^{-D},
 \qquad |A_{r,i}-P^{L_0-D}_{r,i}|\le8e^{-D}.
$$
Thus the original gain summand obeys
$$
 \cos(2\pi U_{r,i})-\cos(2\pi A_{r,i})
                        \ge 4d_{r,i}^2-O(e^{-2D}) .             \tag{8}
$$
Use $1-\cos(2\pi x)\ge8\|x\|^2$ and the triangle inequality.
For the last row of the table the intact mean criterion
[Early rotation (6)](paired-intact-early-rotation.md#2-consequences-for-the-intact-comparison)
also applies, with the indicated middle and rotation.
It keeps all $N$ rows, bounding the actual cosine by one off
the controlled set.

Here is a sum over **distinct starts** using the first row
of the table. Fix a scale, pair, legal step $h=pH$, row
$r_*$ at this scale and active index $k$. For each odd
$b\bmod 2^{s_1+1}$ choose $\lfloor X^{1-\epsilon}\rfloor$
centers $\mathcal V_b$ as constructed. With $K=D=W$ define
$$
 \mathcal D(p,r_*,k)=
    \sum_b\sum_{u\in\mathcal V_b}
    \sum_{a\in\{-1,-2r_*,-2r_*-1\}}
    \sum_{s=0}^{s_1}
       (d_{r_*,0}(u+ah-s)-4e^{-W})_+ .
$$
The same primes and modulus $M$ were used for all $b$.
At least one assigned prime of $\mathcal P$ divides every
difference of two selected $n$, exceeds $s_1$ and divides $h$.
Thus equal starts require equal $s$. The possible absolute
differences of two distinct placements are
$1,2r_*-1,2r_*$. Each positive displacement by that many steps
from a selected $n$ gives a label whose totient is divisible
by $2^W$ by §3. Hence it cannot be another selected $n$ with
valuation $k-1$. The odd numerators themselves give disjoint
centers by the class of $\ell$ modulo $2^{s_1+2}$.
The sum therefore has exactly
$3(s_1+1)2^{s_1}\lfloor X^{1-\epsilon}\rfloor$ distinct starts.

Each summand is at most $\|Y_{r_*,0}(u+ah-s)\|$ by (1)–(2).
Write
$$
  g_{i,p'}(t)=\mathbb E_{r}
     [\cos(2\pi U_{r,i}(t))-\cos(2\pi A_{r,i}(t))]
$$
at step $p'H$, with all $N$ original rows. It follows from
[Excess (1)](paired-intact-excess.md) that for all but any
fixed small proportion of legal primes $p'$,
$$
 \boxed{\displaystyle
  \sup_{p,r_*,k}\mathcal D(p,r_*,k)\ll
      \sum_{t\in I}(\min_i g_{i,p'}(t)-1/N)_+ +O(2^{-c_0 X})}    \tag{9}
$$
for an absolute $c_0>0$. Indeed all the starts lie in the
middle third of $I$ for late cells, and $|I|\gg m^2Nm^3H$.
This invocation of Excess is independent of the construction.

In particular the prescribed rows in (9) would need the
middle discrepancy to be very small at nearly all of these
starts if the intact excess were small. Rationality of the
totient series would force $Y_{r,i}$ to be integral at late
scales by [affine cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation),
so that $d_{r,i}\le4e^{-W}$ on every row in the first line of
the table. The construction does not exclude this possibility.
