# Complete inputs with a distinct large prime in each cofactor

For a fixed sufficiently small $c>0$, one can mark
$\lfloor c\sqrt m\rfloor$ complete inputs of a single remote
column on a proportion $1-o(1)$ of the trials. Each cofactor
has a large prime that divides no other marked cofactor.
The construction allows a prescribed set of primes of
negligible reciprocal mass to be excluded.

This extends the supply estimate of
[Many Density](paired-intact-many-density.md) by allowing
shorter gaps between marked slots. We keep the original odd
pairing and all the rows. The statement concerns input
selection alone and does not prove a gain on the intact trial.

## 1. Statement

Use [Many Cofactors §1](paired-intact-many-cofactors.md#1-marks-disclosures-and-results)
at a legal gap $G$ and step $h$. Write $m=1+\lfloor\log_2 X\rfloor$,
$H=2h$, $N=\lfloor X^{.8}\rfloor$, and $p_*$ for the
step prime. Fix $0<a_1<a_2<1$ and $0<\epsilon\le .01$.
For a sufficiently small $c>0$ depending only on these
constants, take
$$
       k\to\infty,\qquad k\le c\sqrt m,\qquad
       w=\lfloor\epsilon m/k\rfloor,\qquad 1\le g=o(w).
$$
Let $\mathcal B$ be any prescribed set of primes in
$(2^w,2^{5w/4}]$ with reciprocal sum $o(1)$, common to
the whole scan.

At the block anchor $t_0$ and row $N\le r<2N$, take
one column $\sigma\in\{0,h,G,G+h\}$. Seek $k$ integer
positions $j_1<\cdots<j_k$ in $[a_1m,a_2m]$, with
$j_{d+1}-j_d\ge g$. At each $j=j_d$ require
$$
 \begin{gathered}
 z=t_0+Hr+\sigma+j=ap,\qquad p\text{ prime},
              \qquad 2^w\le a\le 2^{2w},\\
 \prod_{\ell\le m\ {\rm prime}}\ell^{v_\ell(a)}\le m^2,
             \qquad p_*\nmid a,\\
 q\mid a\text{ for a prime }m<q<m^2,\qquad
 Q\mid a\text{ for a prime }2^w<Q\le2^{5w/4},
                                      \quad Q\notin\mathcal B .
 \end{gathered}                                                \tag{1}
$$
Each $Q$ is automatically distinct from those at the other
slots, since the positions differ by less than $m$.
Moreover $Q$ is the largest prime divisor of $a$ and has
exponent one, as $a<Q^2$.

**Theorem.** At each fixed row, all but $o(X)$ starts $t$
of the scan $I$ have the desired selection simultaneously
for every anchor $t_0=t-s$ with $0\le s<m$ in the scan,
and for each of the four column choices. The estimates
are uniform in the row and legal gap and step. Thus any
origin for blocks of length at most $m$ gives success on
a $1-o(1)$ fraction of the trials, counting partial blocks
as failures. As usual, to retain the same physical inputs
through a block one must keep their slots $j_d-s$ positive.
If $k=o(\sqrt m)$ and $5\epsilon<a_2-a_1$, the same theorem
also holds with $g=5w$.

Here is one useful property of these cofactors. For
$P=m/10$ and $F_P(a)=\prod_{\ell\mid a,\,\ell\le P}(1-1/\ell)$
over primes, the slope factor
$\beta=F_P(a)-\varphi(a)/a$ in
[Many Cofactors (5)](paired-intact-many-cofactors.md#3-a-progression-for-each-possible-list)
satisfies
$$
     v_2(\beta)=v_2(F_P(a))\in[-1,2\log_2m],
                \qquad v_Q(\beta)=-1 .                         \tag{2}
$$
Indeed after factoring $F_P(a)$ the remaining factor is
$1-\prod_{\ell\mid a,\,\ell>P}(1-1/\ell)$, where the
product has even numerator and odd denominator because of $Q$.
Use the smooth part bound in (1) for the upper dyadic
valuation. Also $Q\nmid\varphi(a)$ since all other prime
divisors of $a$ are smaller, and $Q$ does not divide the
denominator of $F_P(a)$.

## 2. From interval counts to spaced marks

Call an integer $n$ eligible if $n=ap$ satisfies the
arithmetic restrictions in (1). We will show in §§3–4
that for any integer length $R$ satisfying
$$
       1\le R\le m,\qquad Rw/m\to\infty,
$$
all but $o(X)$ integer bases $2X\le x_0\le2.9X$ satisfy
$$
    \#\{x_0<n\le x_0+R:\ n\text{ eligible}\}
                    \ge c_1 R w/m                             \tag{3}
$$
with an absolute $c_1>0$.

To apply (3) put $\Delta=a_2-a_1$. Choose a small
constant $0<\lambda<\Delta/4$ and set
$D=\lfloor\lambda m\rfloor$. For the optional $5w$ gaps
choose $\lambda$ small enough that $5\epsilon<\Delta-2\lambda$.
It suffices to fill a segment of length
$R_0=\lfloor(\Delta-2\lambda)m\rfloor$ at each of the
finitely many bases
$$
      x_0=t+Hr+\sigma+\lceil a_1m\rceil-vD,\qquad
                              0\le v\le\lceil m/D\rceil .
$$
Indeed take $v=\lfloor s/D\rfloor$. Every integer in
$(x_0,x_0+R_0]$ has slot in $[a_1m,a_2m]$ measured from
$t-s+Hr+\sigma$. All bases are in the indicated range
since $NH=o(X)$ and $G\le .075X$. At fixed row and column
a translation preserves the $o(X)$ exceptional count.

First suppose $k\asymp\sqrt m$. By (3) there are
$\gg_{\Delta,\lambda}w$ eligible integers in the segment
outside $o(X)$ bases. Almost all bases have only $o(w)$
pairs of eligible inputs at distance below $g$. Indeed
use the integrated Selberg bound of
[Many Density (4)](paired-intact-many-density.md#4-cofactor-moments-and-the-integrated-selberg-bound)
with the cofactor restrictions omitted, i.e. with
$\alpha\asymp w/m$ and no $\delta_0$ factor. The
cofactor-weight bound there is just
$\sum_{a\le e^{4w}}(a/\varphi(a))^8/a\ll w$ for unit
coefficients. Use the support $p\ge X2^{-2w}$ and
$a\le 2^{2w}$ in that argument. A pair contributes to
at most $R_0$ intervals, so the expected count is
$\ll R_0g(w/m)^2=o(w)$ since $w=O(\sqrt m)$ in this case.
Delete one endpoint of every close pair. The remaining
count exceeds $k$ if $c$ is sufficiently small, by
$k/w\le (1+o(1))c^2/\epsilon$ and the absolute constant
in (3).

Now suppose $k=o(\sqrt m)$, so $w^2/m\to\infty$.
Choose fixed $d,\eta,\xi>0$ with
$(1+\eta)d<\Delta-2\lambda$ and $\xi<d$.
For the optional $5w$ gaps choose them with
$d-\xi>5\epsilon$. Take windows of length
$R=\lfloor\xi m/k\rfloor$ at bases
$x_0+\lfloor idm/k\rfloor$ for $0\le i<\lceil(1+\eta)k\rceil$.
These windows lie inside the segment, with gaps at least
$g$ eventually, and $Rw/m\to\infty$. For each $i$ the
window is empty for only $o(X)$ bases by (3). Averaging
over $i$ gives at least $k$ occupied windows for all but
$o(X)$ bases. This yields the selection. These two cases
suffice by passing to a subsequence where $k/\sqrt m$
converges. Taking the finite union over $v$ and the four
columns finishes the reduction.


## 3. A bounded lower weight

In [Many Density §§3–7](paired-intact-many-density.md)
write $A=\ln X$, use the $R$ of §2, and restrict the giant-prime
weight $W(p)$ to full dyadic intervals within
$$
          [8X2^{-2w},\, X 2^{-7w/4}/2].
$$
Take **unrestricted** residual multipliers $d$,
thus $\delta_0=1$, $\alpha\asymp w/m$ and
$\tau=R\alpha\asymp Rw/m\to\infty$.
Keep the same auxiliary bands $i\ge1$ and medium band $0$.
The reciprocal masses $\lambda_i$ for $i\ge1$ are all at
least five eventually, by the bounds there. Include the
private band $*$ consisting of the allowed $Q$ of §1 with
$\lambda_*=\ln(5/4)+o(1)$. Its size does not enter the
auxiliary-band argument. Let $\omega_i(a)$ count distinct
prime factors in each band. Put
$$
 \begin{aligned}
  f(a)&=\prod_i\omega_i(a)/\lambda_i,\qquad
  L(a)=\frac1{\ln m}\sum_{p\le m}v_p(a)\ln p,\\
  f_2(a)&=\prod_i \frac{\omega_i(a)+
          \sum_{q,q'\text{ in band }i}\mathbf1_{qq'\mid a}}{\lambda_i^2}.
 \end{aligned}
$$
The products defining the weights include $0,*$. Pairs are ordered and may repeat.
Thus $f_2\ge f^2$. Take the three weights
$F=f,fL,f_2$ in turn. For
$$
       c_n=\sum_{ap=n}\frac{\ln p}{A} W(p) F(a)
$$
we claim the Plancherel estimate of Many Density §7.
In detail, for $\delta=R/X$ and a smooth $0\le J\le 1$
supported compactly in $(-1/3,0)$ with $\int J>.29$,
$$
  \int_{\ln(2X)}^{\ln(3X)}
     \left|\sum_n\frac{c_n}{n\delta}
        J\left(\frac{x-\ln n}{\delta}\right)-\alpha_F\int J
                  \right|^2dx=o(\alpha^2),
$$
with the three main coefficients respectively
$$
    \alpha,\qquad \le (1.2+o(1))\alpha,\qquad \le C\alpha
                                                           \tag{4}
$$
for an absolute constant $C$. In the last weight the private
band may contribute only one prime in the original support,
since the product of two exceeds $2^{2w}$.

First assume (4). For a sufficiently small fixed $\kappa>0$,
combine the estimates with signed cofactor weight
$$
                  f(1-L/2)-\kappa f_2 .
$$
The main coefficient is at least $.3\alpha$. The signed
weight is at most $1/(4\kappa)$, since $f_2\ge f^2$.
Positive weight requires $L<2$, the medium prime and the
private prime. On $X\le n\le4X$ the giant weight ensures
$2^w\le a\le 2^{2w}$. Remove all contributions with
$p_*\mid a$. We need only remove positive terms, at cost
$o(\alpha)$ in mean by counting their multiples, since each
$n$ has at most one giant-prime representation on this support,
the weights are bounded above and $p_*\gg m^3$.
Thus outside $o(X)$ intervals the number of valid inputs is
$\gg R\alpha\gg Rw/m$ by the logarithmic window argument of
Many Density §7. Explicitly the averaged positive sum with
its cutoff $J$ exceeds $.05\alpha$ outside logarithmic
measure $o(1)$, while each summand contributes $O(1/R)$.
This proves (3).

## 4. The three Plancherel estimates

Here are details verifying (4). Throughout, $w=o(m)$ and
$w\gg\sqrt m$, and the estimates involving $R$ use only
$\tau\to\infty$ and $R\le m$. For the high frequencies
use the auxiliary bands exactly as in Many Density §5.
Extracting a prime $q$ of band $i\ge1$ leaves the factor
$\lambda_i^{-1}$ times the product defining $f$ without
that band. For $fL$ split $L(aq)=L(a)+L(q)$ after extraction.
On a dyad of extracted primes $L(q)$ is either zero or
$(\ln Z+\ln(q/Z))/\ln m$, so can be included in the
smooth Fourier expansion there with bounded derivatives.
For $f_2$ the remaining weight on $a$ is
$$
      \frac{1+\omega_i(a)}{\lambda_i^2}
       \prod_{j\ne i}\frac{\omega_j(a)+
          \sum_{q,q'\text{ in band }j}\mathbf1_{qq'\mid a}}{\lambda_j^2}.
$$
This is exact even for repeated primes. The private band
stays on the complementary factor in every extraction.

All these complementary weights and all unextracted
weights have bounded fixed moments in the normalized
Euler product of Many Density §4. Indeed each $f_2$ factor
is bounded by $(\omega_i+\omega_i^2)/\lambda_i^2$,
whose fixed positive integer moments are $\le1+O(1/\lambda_i)$
by factorial moments. The product is bounded as
$\sum_i1/\lambda_i\ll1$, and the changed band contributes
a bounded factor as well. For $L$ use $\mathbb E\exp(L)\ll1$
by $p^{1/\ln m}-1\ll\ln p/\ln m$ at $p\le m$ and summability
of the geometric prime-power tails. These majorants are
nondecreasing under divisibility. Inserting the additional
$u$ ordered primes of a dyad $Y$ costs at most $\omega_Y^u$,
with moments $\exp(O(u\ln(2+u)))$ by $\mathbb E\exp(\omega_Y)\ll1$.
Hölder proves (3) there for all needed coefficients with
$\delta_0=1$. The pointwise bounds for rounding remain
$X^{o(1)}$ by the same trivial count. Thus (4)–(6) there
apply unchanged, including the first band estimate
$Z\le\tau$. On the exceptional set use §6 unchanged.
All extracted sizes from auxiliary bands have combined
logarithm $o(w)$. The absolute cofactor sum costs $O(w)$.

For the low frequencies write the cofactor as the indicated
marked primes times $d$. Take one prime per band for the
first two weights. For $f_2$ expand the product using one
or two primes per band, keeping the one-prime term only
for the private band. Indeed on the support of the enlarged
cutoff $\psi(n/X)$ we still have $n\le6X$, and
$6X/(8X2^{-2w})<2^{2w}$. The scale
$Z=X/(p\prod q)$ of $d$ is at least $2^{w/2-o(w)}$
in every remaining term. Thus integral comparison gives
the common logarithmic transform with exponentially small
error as in Many Density §7, now without any sieve.
For $f$ the marked reciprocal product is exactly one.
For $f_2$ it is at most
$\lambda_*^{-1}\prod_{i\ne *}(1+\lambda_i^{-1})\ll1$.

For $fL$ the marked sum of $L(q)$ in this normalization
is at most
$$
    \frac1{5\ln m}\sum_{q\le m}\frac{\ln q}{q}
                         \le .2+o(1).
$$
For $L(d)$ sum over prime powers by divisibility. At
$p^v\le2^{w/4}$ the comparison on multiples has factor
$1/p^v$ and error $O((1+|t|)/Z)$ each, with $O(mw)$ such powers.
For larger powers the sum over multiples costs $O(1/p^v)$
by the fixed support ratio, including when no multiples occur.
Their total is $O(m2^{-w/4})$ also in the comparison integral.
Thus the extra normalized constant is
$\sum_{p\le m}\ln p/((p-1)\ln m)=1+o(1)$.
All errors remain exponentially small after integration up to
$\exp(3A^{1/3})$. This proves (4) by the same Plancherel step,
with logarithmic smoothing width $R/X$.
