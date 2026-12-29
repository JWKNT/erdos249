# Joint congruence tests on the gaps of strict pairs

For the strict pairs of [Fixed Linear](paired-intact-fixed-linear.md)
we can test many primes at once on the difference of the two
centers. At each prime we observe only which of a prescribed
list of classes is hit, with a separate answer if none is hit.
The lists may use the common weighted totient and both
distinguished primes of the pair.

The joint law of these answers is asymptotically the one
obtained from independent uniform residues. The proof uses
the equal-key count from the construction, with one extra
modulus, followed by Fourier inversion on products of small
sets of primes. The centers themselves need no individual
equidistribution estimate.

## 1. The law

Work in a cell of [Fixed Linear §1](paired-intact-fixed-linear.md#a-sumset-of-normalized-gaps)
with first scale $X$. Write
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\quad B=\ln m,\quad P=m/10,\quad
 L_{\rm ar}=\ln X,\quad B_{\rm ar}=\ln L_{\rm ar}=B+O(1),\\
 Q=12\operatorname{lcm}
     (1,\ldots,\lfloor\sqrt{\ln((m+1)\ln2)}\rfloor),\qquad
 D_0'=\prod_{\substack{r\le B^{1.2}\\ r\nmid Q}} r .
 \end{gathered}
$$
The product runs over primes. Use the sample of
[Fixed Linear §§2–6](paired-intact-fixed-linear.md#2-the-constrained-count-in-the-fixed-walk-construction).
Recall that $n$ and $v$ have a common key
$$
           w=(W_n,n\bmod Q)=(W_v,v\bmod Q),\qquad
           W_n=\varphi(n)+\varphi(n+1)/2 .
$$
Their respective distinguished primes $\ell,\ell'$ lie in
$(Y,2Y)$ with $Y=B_{\rm ar}^a$ for a sufficiently large fixed
$a>10$. In particular $\ell\mid n+1$, $\ell'\mid v+1$.
Choose a uniform retained pair and independently give its
two centers either order with probability $1/2$. Put $D=n-v$,
allowing either sign. Keep the side information
$$
        \mathcal I=(w,\ell,\ell', n\bmod D_0',v\bmod D_0').
$$
For every prime $B^{1.2}<r\le m^5$ prescribe a list
$\mathcal D_r(\mathcal I)$ of at most $C\sqrt B$ distinct
classes modulo $r$, for fixed $C$. The report $R_r$ gives
$D\bmod r$ if it belongs to the list and a symbol $*$ otherwise.

**Theorem.** Keep $\mathcal I$ with its true law. In the comparison
experiment use a fresh independent uniform residue at each
reporting prime, independent also of $\mathcal I$, to compute
$R_r^*$ using the same lists. Then uniformly in the lists,
$$
  d_{\rm TV}\left(
   \operatorname{Law}(\mathcal I,(R_r)_r),
   \operatorname{Law}(\mathcal I,(R_r^*)_r)\right)=o(1).        \tag{1}
$$
This also holds with the ordering fixed by $n>v$.

In particular at any prescribed $O(\sqrt B)$ translated
arguments $z\pm D$, one can record all prime divisibilities
through $m^5$. At primes of $Q$ use $Q\mid D$ and at the other
primes through $B^{1.2}$ use $\mathcal I$. Above that cutoff
report the classes $\mp z$. Distinct labels using the same
prime share the same residue in the comparison experiment.
Both the arguments $z$ and the signs may use $\mathcal I$.
The result applies before any further selection by the reports
or by phase discrepancies.

## 2. An upper count with an extra modulus

Use first the sample **before** the pair deletions. Take the
centers of the chosen type in Fixed Linear §2 with its prefix
condition, trimmed as in [Sums §3](chen-sums.md#3-two-supplies-with-coprime-odd-factors).
Use all ordered pairs with the same key, including the diagonal.
Write $\mathcal C_{w,\ell}$ for the centers with the indicated
key and distinguished prime. In the notation of the construction
put
$$
 \begin{gathered}
  \mathcal R(A)=A\prod_{\substack{r\mid A\\r>2}}(1-2/r),\qquad
  \mathcal U(A)=\prod_{r\mid A}(1-1/r)^{-4},\\
  M_0=X\mathfrak P/L_{\rm ar}^2,\qquad
  E_0=M_0^2G/X,\qquad W=E_0/\mathcal R(Q),\qquad
  \lambda_\ell=(\ln Y)/Y .
 \end{gathered}
$$
Here $\mathfrak P$ is the reciprocal multiplier mass and
$G$ is the divisor of $2W_n$ from Fixed Linear §2.
There are $\asymp M_0$ centers, $\sum_\ell\lambda_\ell\ll1$,
and both the initial and retained ordered counts are $\asymp W$
by the supply and zero-frequency estimate there.

**Collision estimate.** For a sufficiently small fixed
$\kappa>0$, let $d$ be any squarefree product of primes at most
$m^5$ with $(d,Q\ell)=1$ and $\ln d\le\kappa B^2/\ln B$.
Then uniformly
$$
 \boxed{\displaystyle
  \sum_w\sum_{a\bmod d}
       \#\{n\in\mathcal C_{w,\ell}:n\equiv a\bmod d\}^2
                     \ll \lambda_\ell^2 W/d .}                 \tag{2}
$$
All prime products here and below use distinct primes.

We detail the changes to the zero-frequency argument of
Fixed Linear §§2–6. Use $Q'=Qd$ in the upper count only,
restricting both distinguished primes to the given $\ell$.
All prime factors of $n(n+1)$ apart from $2,\ell$ exceed
$m^5$ by the ranges in the construction. Thus the extra
unit restrictions at primes of $d$ are automatic. The
reciprocal sum of those primes is bounded. Up through $B^3$
use Mertens from the upper endpoint of the lcm in $Q$,
and above $B^3$ use the log budget. Consequently
$\mathcal R(Q')\asymp d\mathcal R(Q)$.

### Exceptions and local precision

Off the diagonal, the short lines, vanishing determinant and cases $t=t'$
in [Sums §4](chen-sums.md#4-matching-lines-with-a-nonnegligible-slope)
cost $O(X^{1-\epsilon})$ for some fixed $\epsilon>0$ before
imposing the extra congruence. The distinctness of the four
roots on the remaining contributing lines is proved there
before separating the distinguished primes. The diagonal
costs $O(M_0)$. The [supply estimate (3)](chen-sums.md#3-two-supplies-with-coprime-odd-factors)
with the change of distinguished prime range in
[Gap Walk §2](chen-gap-walk.md#2-a-family-of-strict-pairs)
gives
$$
            E_0/M_0=G\mathfrak P/L_{\rm ar}^2
                         \ge \exp(c_0 B^2/\ln B)
$$
for a fixed $c_0>0$. Thus all these costs are negligible
on taking $\kappa<c_0/4$, since $\mathcal R(Q)=m^{o(1)}$,
$\lambda_\ell^{-1}=B^{O(1)}$ and $W=X^{1+o(1)}$.

In [Fixed Linear §3](paired-intact-fixed-linear.md#3-localizing-the-line-weight-at-primes-of-the-modulus)
use $K_r=\lceil100B^2/\ln r\rceil$ for every $r\mid Q'$.
The normalized cost relative to $E_0$ of lines with
$v_r(g)>K_r$ at any such prime is $O(e^{-90B^2})$ by the
same sum over divisors of the fixed determinant. Indeed
each odd prime costs $r^{-K_r}B^{O(1)}$ including the pointwise
sieve factor, there are $O(B^2)$ primes, and $4\Vert g$.
With $b_r=K_r+v_r(Q')+10$ the enlarged modulus
$Q_*=2\prod_{r\mid Q'}r^{b_r}$ has $\ln Q_*=O(B^4)$.
It remains below every fixed power of the ordinary slot
lower endpoint $X^{\epsilon_0/s}$ with
$s=\lfloor B_{\rm ar}/8\rfloor$. The odd denominators $c(u/2)t$ of
the local calculation are units at all primes of $Q'$.
Division by two uses the extra binary digit as in Fixed
Linear (5). The slope modulus in that formula is one.

### The ordinary slots

For [Fixed Linear §4](paired-intact-fixed-linear.md#4-mixing-the-first-multiplier),
designate **nine** ordinary slots of the first multiplier
of each tuple. In a slot the prime has the form $1+2u_i v_i$,
where $u_i$ is the product of the allocation primes in its
box and $v_i$ has no factors through $L_{\rm ar}^{100}$.
An odd prime of $Q'$ may now divide $u_i$. In this case
the fraction of allowed $v_i$ classes at that prime is
$1-1/r$ in place of $1-2/r$. The single-slot upper sieve
omitting primes of $Q'$ still gives majorization by a bounded
multiple of the uniform law on allowed classes. Even using
the original upper factor with $1-2/r$ costs at most the extra
$$
           \prod_{r\mid (u_i,Q')}\frac{1-1/r}{1-2/r}\ll1
$$
when normalizing by the actual count of allowed classes.
All these primes are odd and in $[s^2/8,s^2/2]$.
The sieve truncation remains valid since $u_i Q_*$ is
smaller than every fixed power of the slot lower endpoint.
As there, relax the slot coprimality filters in this upper
estimate with the original permutation factors.

In the resulting independent model for these nine slots the
residue law factors over primes. For **each** $r\mid Q'$
at most one of the nine $u_i$ is divisible by $r$, because
the allocation uses each prime once. Apply the local character
bound of Fixed Linear §4 to eight good slots at that prime
and the trivial bound one to the remaining coefficient.
The eight slots can vary with $r$. The sum of nonconstant
coefficient moduli at each prime remains $O(r^{-2})$, uniformly
in the precision. All other slots give fixed unit multipliers
in both coordinates. Thus the joint density of the two
coordinates $(c,C_*)$ with $C_*=\prod_i v_i$ is bounded relative to
independent uniform units modulo $Q_*$ in this upper count.
On the original tuples $C_*=\varphi(c)/G$.
The averaging in Fixed Linear (6) gives the local factor
$$
        \ll (Q')^{-1}\prod_{r\mid Q',\ r>2}(1-2/r) ,
$$
which is $O(1)$ after multiplication by
$\mathcal R(Q')\mathcal U(Q')$.

### The complementary sieve

In [Fixed Linear §5](paired-intact-fixed-linear.md#5-combining-the-complementary-sieve-with-the-local-bound)
take both slope moduli equal to one. The sums over the
complementary divisors of the fixed determinant and the
Euler product expansion omit all primes of $Q'$. The additional
modulus $Q_*=X^{o(1)}$ is coprime to the remaining moduli
and preserves all the fixed power margins for the
Brun–Titchmarsh estimates. In particular the upper estimates
(7) and (8) there hold with the new local factor. The product
on $\ell(\ell-1)$ outside $Q'$ is bounded pointwise, since even
outside $Q$ this follows from $\ell\le 2B_{\rm ar}^a$.
After the local averaging just proved, restricting both tuples
to $\ell$ costs $O(\lambda_\ell^2)$ by the separate reciprocal
multiplier weights.

Finally the line sieve of [Fixed Linear §6](paired-intact-fixed-linear.md#6-fourier-bound-in-the-normalized-gap)
at zero frequency uses the parameter classes modulo $Q'$,
with padded lengths comparable to $V/Q'$ in its notation.
These lengths still have a fixed power lower bound.
Its independent mean gains the factor $\mathcal U(Q')$
when the primes of $Q'$ are omitted. The preceding local
and complementary bounds therefore give
$O(\lambda_\ell^2 E_0/\mathcal R(Q'))$, proving (2).

### Consequence for specified classes

For a squarefree $d$ as above avoiding all possible
distinguished primes, Cauchy–Schwarz in (2) gives, for
any $a\bmod d$,
$$
                 \Pr(D\equiv a\bmod d)\ll 1/d .                \tag{3}
$$
Indeed the squared Euclidean norm over keys and residue
classes of the count summed over $\ell$ is $O(W/d)$ by
the triangle inequality and $\sum\lambda_\ell\ll1$. A shift
of its residue index preserves its norm. The bound holds
also for retained pairs by their lower count. This includes
any one or two distinct primes in $(P,m^5]$.

## 3. Simultaneous reports

Still use the initial ordered sample. Temporarily hide the
reports at the two primes $\ell,\ell'$ in both experiments
by making their lists empty. Put $h=\lceil C\sqrt B\rceil$
and
$$
      \Lambda=\sum_{B^{1.2}<r\le m^5} h/r\ll\sqrt B\ln B,
        \qquad s_1=\lfloor c_1 B/\ln B\rfloor ,
$$
with $c_1>0$ sufficiently small. For every product $d$ of at most
$2s_1$ reporting primes,
$\ln(D_0'd)\le\kappa B^2/\ln B$ since
$\ln D_0'=O(B^{1.2})$ and each reporting prime costs at most
$5B$ in the logarithm. Use $e(z)=\exp(2\pi\mathrm i z)$.

### Summing the Fourier energies

For each such $d$ define
$$
 \begin{aligned}
 S_{w,\ell,a}(b/d)
      &=\sum_{\substack{n\in\mathcal C_{w,\ell}\\
                         n\equiv a\bmod D_0'}} e(bn/d),\\
 J_d&=\frac{D_0'}{W}
   \sum_{w,\ell:\ \ell\nmid d}\frac1{\lambda_\ell}
      \sum_{a\bmod D_0'}
      \sum_{\substack{b\bmod d\\(b,d)=1}}
                          |S_{w,\ell,a}(b/d)|^2 .
 \end{aligned}
$$
The term $d=1$ uses frequency zero. For **any** set
$\mathcal S$ of at most $2s_1$ reporting primes,
$$
           \sum_{d\mid\prod_{r\in\mathcal S}r}J_d\ll1 .          \tag{4}
$$
Indeed for each fixed $\ell$ the reduced frequencies run
once over all additive characters modulo
$D_\ell=\prod_{r\in\mathcal S,\ r\ne\ell}r$.
By Parseval the sum of squares for this $\ell$, before
its weight, is $D_\ell$ times the left side of (2)
at $D_0'D_\ell$. This costs $O(\lambda_\ell)$ after the
weight and hence $O(1)$ in total.

Independently include each reporting prime in $\mathcal S$
with probability
$$
                   \pi_r=\frac{c_2 B}{r(\ln B)^2}
$$
for a sufficiently small fixed $c_2>0$. The expected size is
at most $s_1/4$ by Mertens. Conditional on including any
specified set of at most $s_1$ primes, the probability of
size at most $2s_1$ is at least $1/2$ by Markov on the other
primes. Taking the expectation of (4) restricted to those
sizes yields
$$
            \sum_{\omega(d)\le s_1}J_d\prod_{r\mid d}\pi_r
                                  \ll1 ,                       \tag{5}
$$
where $d$ runs over squarefree products of reporting primes
and $\omega(d)$ counts their factors.

### Truncating arbitrary tests of the reports

Take any test function of the side information and reports
of absolute value at most one. For fixed side information
expand it about all reports being $*$, using the indicators
of the specified classes. Each monomial uses at most one
class at each prime and its coefficient is the iterated
difference of the test in the chosen coordinates, thus of
absolute value at most $2^j$ in degree $j$. The coefficients
may depend on all the side information.

Truncate at degree $s_1$. At a report with $b$ nonempty
answers the error vanishes if $b\le s_1$. Otherwise it
is at most $(1+3^{s_1})\binom b{s_1}$, since
$\binom bj\le\binom b{s_1}\binom{s_1}j$ for $j\le s_1\le b$.
In either experiment we claim
$$
                   \mathbb E\binom b{s_1}\ll
                                  \Lambda^{s_1}/s_1! .         \tag{6}
$$
The independent case is immediate. In the true law fix
a support $d$ of $s_1$ primes. At fixed side information
there are at most $h^{s_1}$ classes modulo $d$ on which all
these primes report a hit. Necessarily $\ell,\ell'\nmid d$.
For a given class the number of matches is bounded by the
product of the Euclidean norms of the two center counts in
bins modulo $d$, even for a shift depending on the side
information. Denote such a norm by $U_{w,\ell,a}$ with
$a$ the base class modulo $D_0'$. The sum of the norm
products is bounded by
$$
 \sum_w\left(\sum_{\ell\nmid d,\ a}U_{w,\ell,a}\right)^2
 &\le D_0'\Big(\sum_\ell\lambda_\ell\Big)
        \sum_{\ell\nmid d}\lambda_\ell^{-1}
                          \sum_{w,a}U_{w,\ell,a}^2
 \ll W/d .                                                     \tag{7}
$$
Here (2) at $D_0'd$ bounds the last inner sum by
$O(\lambda_\ell^2 W/(D_0'd))$. Divide by the total pair
count and sum $O(h^{s_1}/d)$ over the supports to obtain
(6). Hence the expected truncation error tends to zero
since $\Lambda/s_1\to0$.

### Centering the indicators

In the truncated test expand each indicator as its centered
version plus $1/r$. For a fixed monomial of centered indicators
of degree $j\le s_1/2$, its new coefficient has absolute value
at most $2^{j+1}$. To check this, first center the full expansion.
Then the coefficient is the independent-product average over
the other primes of the $j$-fold difference in the selected
coordinates, bounded by $2^j$. The deleted terms change it
by at most
$$
             2^j\sum_{i>s_1-j}\frac{(2\Lambda)^i}{i!}
                              =o(2^j),
$$
since an extension by $i$ coordinates uses at most $h$ classes
per new prime with factors $1/r$. For $j>s_1/2$ use the
crude absolute bound $2^j e^{2\Lambda}$.

All nonconstant centered monomials have zero mean in the
comparison experiment. For a fixed support $d>1$ with
$j=\omega(d)$, the sum of their true expectations with
arbitrary coefficients bounded by one is in absolute value
$$
                          \ll h^j J_d/d .                      \tag{8}
$$
Indeed the product of centered indicators at these primes
expands in just the reduced frequencies $b/d$, each with
coefficient of modulus $1/d$. At fixed side information
there are at most $h^j$ choices of classes. Drop the phases.
For each frequency the two center sums factor as
$S_{w,\ell,a}(b/d)\overline{S_{w,\ell',a'}(b/d)}$ since
the initial sample contains all matches. Apply the
Cauchy–Schwarz step of (7) to the absolute values of the sums,
then sum over frequencies and normalize by the pair count.
This gives (8) with precisely the restriction $\ell\nmid d$
in $J_d$.

Put $\alpha=\max_r 2h/(r\pi_r)\ll(\ln B)^2/\sqrt B=o(1)$.
Summing (8) with the new coefficient bounds by (5) costs
$$
              O(\alpha+e^{2\Lambda}\alpha^{s_1/2})=o(1).
$$
The constant term is a function only of the side information
and agrees in expectation. Together with the truncation bound
this proves (1) in the initial sample with the two reports
hidden.

## 4. Restoring the distinguished primes and conditioning

The probability of $\ell=\ell'$ is
$O(\sum_\ell\lambda_\ell^2)=o(1)$ by (2) at $d=1$.
Fix $r=\ell\ne\ell'$. Since $n\equiv-1\bmod r$, for each
choice of side information a hit at $r$ permits at most $h$
classes of $v$ modulo $r$. The number of such pairs with
this $\ell$ is therefore at most
$$
     \sqrt h\sum_w \#\mathcal C_{w,r}
            \sum_{\ell'\ne r,\ a'} U_{w,\ell',a'}
        \ll W\lambda_r\sqrt{h/r}.
$$
Use the norms for $d=r$ in (7). The first factor inside
the outer sum has squared sum $O(\lambda_r^2 W)$ over $w$
by (2) at $d=1$, and the squared sum of the second factor
is $O(W/r)$ by (7). Summing over $r$ gives $o(W)$ since
$r>Y$. Interchanging the two centers gives the same bound
at $\ell'$. The independent hit probability at these two
primes is $O(h/Y)$. Thus restoring their reports changes
the two laws by $o(1)$ in total variation.

The retention cut $|\ell-\ell'|\ge\tau Y$ in Fixed Linear
§6 is measurable from $\mathcal I$ and has probability
bounded below. Conditional on this cut the comparison still
uses independent residues with the same lists. The variation
distance increases by at most a bounded factor. The remaining
deletions have total cost $o(W)$, as can be seen directly
from [Gap Walk §2](chen-gap-walk.md#2-a-family-of-strict-pairs)
and [Fixed Linear §2](paired-intact-fixed-linear.md#2-the-constrained-count-in-the-fixed-walk-construction).
The level and tail losses before imposing the congruence are
$$
        O\left(E_0\big(2^{-\lfloor B_{\rm ar}\rfloor}
                   +L_{\rm ar}^{-1}\big)L_{\rm ar}^{o(1)}\right)
                      =o(W)
$$
since $\mathcal R(Q)=L_{\rm ar}^{o(1)}$. Visibility costs
$X^{1/2+o(1)}$ or less, and the diagonal and fixed-power
exceptions were bounded in §2 above. Removing these pairs
changes the true law by $o(1)$ in variation and likewise its
side-information marginal, so the effect on the comparison
experiment is $o(1)$ too. This proves (1) for retained ordered
pairs.

Finally, after the separation cut, the sign of $n-v$ is
the sign of $\ell'-\ell$. In fact [Gap Walk §3](chen-gap-walk.md#3-the-step-of-the-gap)
gives
$$
       2W_n/n=2+(1-1/\ell)/2+O(s/X^{\epsilon_0/s})
$$
and similarly for $v$ with $W_n=W_v$. The two displayed
main terms differ by $\gg1/Y$. Thus $n>v$ is also a cut on
the side information, of probability $1/2$. Conditioning
once more proves the assertion for that orientation.
