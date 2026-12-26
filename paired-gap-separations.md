# Two intact differences and a deterministic change of sieve

At two neighboring scales where the original sieve changes by a
single prime, we bound the **ordinary first harmonic** of the intact
four-argument difference. Enlarging the auxiliary prime to $X^{.055}$
gives an upper bound $.725+o(1)$ at one scale for almost every such
prime, uniformly in the lengths. All the original remote indices
still fit. With the original auxiliary primes we obtain $1/2+o(1)$
for almost every separation between a reference and a remote start
in the signed two-position lists. The estimates include the infinite
lists, whose omitted phases vanish. [Section 7](#7-almost-every-nearby-deterministic-cutoff-gives-cancellation)
improves the bounds to $o(1)$ at every large scale if the sieve
can move through the first $\lfloor\ln m\rfloor$ primes above
the original cutoff.

The [rectangle argument](paired-gap-differences.md) gives an
upper bound $1-c/B$ for most auxiliary primes of the original size
on the unit-step difference. Here we use longer steps to distinguish
the possible dyadic increments of the change of sieve. We condition
on all but one label, as in the [single-deletion problem](paired-single-divisor.md).
There is no random choice of divisor indices.

These are bounds before taking a second progression difference.
They do not resolve the comparison of the four-argument difference
against its own reference, where the increment used below cancels.

## 1. Statements

Use primes $p\to\infty$ and the data in
[the coupled-step construction](paired-gap-differences.md#1-results).
In particular $m=10p$, $X=2^{m-1}$, $B=\ln m$, $X_-=X-1$, $X_+=X$.
Fix **any** of the common controlled strict pairs there, with
gap $G$. Retain the original signs, two positions and odd pairing.
Write
$$
 d_-=12\prod_{5\le l<p} l,\qquad d_+=p d_-,
 \qquad e(t)=\exp(2\pi i t).
$$
Products over $l$ here are over primes. Write $I_s$ for the
interval of consecutive starting exponents and $V_s$ for the
original proper-divisor sum at scale $s$, with cutoff $m_s/10$.
For $k\in\mathcal K_s=[L_s,m_s]\cap\mathbb Z$ or $k=\infty$ put
$$
 Z_{s,k}(a)=\sum_{j=1}^k2^{-j}
                 \big(V_s(a+G+j)-V_s(a+j)\big).
$$
Adjoin $\infty$ to $\mathcal K_s$ below. For positive integral $u$ set
$$
      b_s(u)=\max_{k,l\in\mathcal K_s}
       \left|\mathbb E_{a\in I_s}
           e\big(Z_{s,k}(a+d_s u)-Z_{s,l}(a)\big)\right|.      \tag{1}
$$
The two lengths may be chosen separately after fixing $u$.

**Enlarged auxiliary primes.** Fix $0<\theta<.2-.1/\ln 2$.
At one of the two scales,
$$
                          b_s(q)\le 1-5\theta+o(1)             \tag{2}
$$
for all but $o(1)$ of the primes $X^\theta\le q\le2X^\theta$ in
proportion. Discard as usual primes dividing some $G+e$ with
$|e|\le 3m$. They have negligible proportion. At $\theta=.055$
the bound is $.725+o(1)$. When $k=l$ this is precisely the
intact $D_{s,k}$ with auxiliary prime $q$. Replacing the initial
progression index by any original remote or reference index
does not change the estimate since $N_s qd_s=o(X)$.
The bound in (2) even holds with $10\theta$ in
$1-10\theta/2$ replaced by
$10\theta+\min(10\theta,1-10\theta,\|G/p\|)$, where the norm
is distance to an integer.
If only the individual differences on the scan are needed, (2)
holds with $1-5\theta$ replaced by $1/2$ for $.1<\theta<.3$.
One can then reduce the number of remote indices to keep the scan.

**Original auxiliary primes.** At one scale, for every admissible
original auxiliary prime $q_s$ and $i=0,1$,
$$
                   b_s(q_s(2r-i))\le 1/2+o(1)                 \tag{3}
$$
for all but $o(N_s)$ integers $N_s\le r<2N_s$. The exceptional
indices may depend on $q_s,i$. This is a difference of the two
original signed lists at indices $2r$ and $i$, by translating
the interval through $i q_s d_s$. We also have, at one scale,
uniformly in $q_s$,
$$
 \mathbb E_{a\in I_s}
       \left|\mathbb E_{N_s\le r<2N_s}
               e\big(Z_{s,k}(a+2r q_s d_s)\big)\right|^2
                              \le 1/2+o(1)                     \tag{4}
$$
for all lengths $k$. Any reference independent of $r$ can be
subtracted inside this last exponential. The preferred scale may
depend on the strict pair. One scale works jointly in (3) and (4).

For example at $k=l=\infty$ the analogous differences of omitted
terms are identically zero, so their first harmonics are one.
The estimates remain compatible with rationality because of
the affine part in the intact signed lists.

## 2. What large means imply about frequencies

We work with fixed $\varepsilon>0$, proving the bounds with
arbitrarily small constant errors and exceptional proportions
uniformly for large $m$. Replace $I_s$ by $I_+$, at cost $O(1/X)$.
Use as a common truncation $K=m-1$. To check simultaneously many
lengths we first make the family finite of bounded cardinality.

**Length selection.** In (1), it suffices for a given positive
exceptional proportion to keep $O(B^2)$ possible pairs of lengths,
by taking $m_s+\lceil20 B\rceil$ for $\infty$. This last change
costs $O(m^{-12})$ throughout. In fact a bounded number of pairs
suffices to accuracy $\varepsilon$ in the means. To see this, for
$j\ge L_s+1$ put $Y_j=X2^{-j}$. At any such argument $x$ on a
translated interval of length $\asymp X$,
$$
  \mathbb E_a \min(1,2^{-j} V_s(x))\ll
     \sum_{m_s/10<l\le\max(m_s/10,Y_j)}\frac1l+
                 \frac{Y_j}{B\max(m_s/10,Y_j)}+O(m^3/X).
$$
Indeed use $V_s(x)\le x\sum_{l\mid x,\ l>m_s/10}1/l$,
splitting at $Y_j$, with the prime-counting upper bound and the
rounding error for each prime. The right side is $O(1/\sqrt B)$
for each $j$ and its sum from $L_s+1$ through $m_s+\lceil20 B\rceil$
is $O(1)$, since $\ln(X2^{-L_s}/m)=\sqrt B/4+O(1)$ and the
remaining $Y_j$ decay geometrically. Thus partitioning lengths by
the cumulative bound in increments of size $c\varepsilon$ gives
$O_\varepsilon(1)$ representatives whose errors in (1) and (4)
are $O(\varepsilon)$. This holds uniformly over the shifts.

**Blocks and spectra.** For each $s$, split $I_+$ into complete
fibers modulo $d_s$, taking the common subinterval of indices
$n$ for which $a=c+d_s n$ is in $I_+$ for each standard
representative $0\le c<d_s$. In the lower scale use the union of
exactly the complete successive blocks of $d_+$ consecutive starts
used at the upper scale, so both retain the same interval.
Only $O(d_+)$ starts have been lost. Let $R_s\asymp X/d_s$ be
the number of retained indices in each fiber. Write
$f_{s,k,c}(n)=e(Z_{s,k}(c+d_s n))$ there and zero elsewhere.
Use the Fourier transform
$\widehat f(\xi)=\sum_n f(n)e(-n\xi)$ on the circle and let
$$
  \mu_{s,k,c}(d\xi)=R_s^{-1}|\widehat f_{s,k,c}(\xi)|^2\,d\xi,
      \qquad \mu_{s,k}=\mathbb E_c\mu_{s,k,c}.
$$
These are probability measures. Extending the shifted functions
by zero costs $O((1+u)/R_s)=o(1)$ in all correlations in question.
For (4) the same comparison gives an upper bound by the mean
square over the whole integer line, normalized by $R_s$, plus
$o(1)$.

Suppose a fixed positive proportion of the shifts in (2) or (3)
has $b_s(u)>b$. After fixing a pair of representative lengths,
a positive proportion still has modulus $>b-O(\varepsilon)$.
Choose unit phases $z_u$ to make the integrals representing
these correlations positive. Put
$$
              \Psi(\xi)=|\mathcal D|^{-1}
                             \sum_{u\in\mathcal D} z_u e(u\xi)
$$
over this last set of shifts. In case (2), the set
$|\Psi|\ge\varepsilon$ is contained in $O_\varepsilon(1)$ arcs
of radius $1/X^\theta$, with constants also depending on the
fixed exceptional proportion. This follows from
$\int|\Psi|^4\ll_\varepsilon X^{-\theta}$ as proved in Section 6
and $|\Psi'|\ll X^\theta$. In case (3) the corresponding cover
is by the inverse images under $\xi\mapsto 2q_s\xi$ of
$O_\varepsilon(1)$ arcs of radius $1/N_s$. Indeed remove the
common factor $e(-i q_s\xi)$ and use Parseval and the derivative
bound in the new variable. In case (4) the geometric sum itself
has modulus $<\varepsilon$ outside such a cover.

Let $S_s$ denote the cover. By Fourier inversion and
Cauchy–Schwarz on $S_s$, the average correlation is bounded by
$$
              \varepsilon+
              \sqrt{\mu_{s,k}(S_s)\mu_{s,l}(S_s)}+o(1).
$$
Thus for at least one $k$,
$$
                          \mu_{s,k}(S_s)\ge b-O(\varepsilon).
                                                                    \tag{5}
$$
The same holds if the mean square in (4) exceeds $b$, directly
by Parseval. In particular a violation on either original-prime
test supplies the same type of cover.

## 3. Moving the cover to a common length

Write $\mathcal R$ for all rational points of the circle having
denominator at most $\exp(B^6)$. We prove
$$
                 \mu_{s,k}(S_s)\le
                   \mu_{s,K}(S_s+\mathcal R)+o(1) .              \tag{6}
$$
No factor equal to the number of rational points occurs. That
feature is needed below.

Fix one fiber. On its retained interval the ratio
$f_{s,k,c}/f_{s,K,c}$ is a unit function $W(n)$ of only $O(B)$
late slots with $X$ times the size of each coefficient at most
$m^{1+o(1)}$. Use the identity
$$
               V_s(x)=x(F_{m_s/10}(x)-F_Y(x))-\chi_s(x)
                              +O(Xm/Y),\qquad Y=m^{40},
$$
where $F_y(x)=\prod_{l\le y,\ l\mid x}(1-1/l)$ and $\chi_s$
detects avoidance of the sieve primes. The replacement costs
$O(m^{-35})$ in the phase. Partition the full interval of
starts into cells of length at most $X m^{-40}$ by replacing
each linear factor $x$ by its value at the left endpoint.
This introduces another $O(m^{-35})$ error. For the spectral
argument it is convenient to take these cells as the blocks
in Section 2 from the outset. More precisely, split the common
interval into consecutive blocks, each beginning at a multiple
of $d_+$ and of length a multiple of $d_+$ between
$X m^{-40}/3$ and $X m^{-40}$. Use the measures defined there
separately in each block and average them with their length
weights. All boundary errors stay $o(1)$ since
$R_s\asymp X m^{-40}/d_s$ still exceeds $X^{.85}$.
In the rest of the proof we use these block averages throughout.

In each block and fiber we now have a unit function $W_0(n)$
defined for all integers by the frozen factors and the prime
divisibility records. All primes dividing $d_s$ have fixed data.
At each other prime $l\le Y$, at most $C B$ nonblank residues
of $n$ occur. There is a trigonometric polynomial $P(n)$
with frequencies in $\mathcal R$ such that on **every** interval
$J$ of $R_s$ consecutive integers
$$
           R_s^{-1}\sum_{n\in J}|W_0(n)-P(n)|^2\le m^{-30}.     \tag{7}
$$
Here is a direct verification. Expand in successive differences
at the nonblank primes about the blank record and retain subsets
of at most $t=\lceil B^3\rceil$ primes. Each term has frequency
denominators dividing a product of at most $t$ primes through
$Y$, hence is allowed. When $D$ primes are nonblank the error is
at most $2^{t+1}\binom D{t+1}$ by stopping at the first $t+1$
chosen differences. In the independent model the expected
nonblank count is $O(B\ln B)$. The square of the error bound
has expectation $\exp(-\Omega(B^3\ln B))$, by expanding the two
subsets by union size $j=t+1,\ldots,2t+2$, with multiplicities
at most $3^j$, and bounding the expected number of nonblank
$j$-subsets by $(CB\ln B)^j/j!$. CRT transfers this bound to
every $J$ at cost $\exp(O(B^4))/R_s$ by expanding the same
counts in individual residue prescriptions. This gives (7).

For $u$ the orthogonal Fourier projection of $f_{s,k,c}$ to
$S_s$, the kernel of an interval projection at distance $v$ is
$O(1/(1+|v|))$. The cover contains at most $O_\varepsilon(m^3)$
arcs including the original-prime preimages, and hence
$$
 |u(n)|\ll_\varepsilon m^3\ln(2R_s)
    \min\left(1,\frac{R_s}{1+\operatorname{dist}(n,J_0)}\right)
$$
for the retained interval $J_0$ of this fiber. By (7), applied to
successive intervals of length $R_s$ in both directions,
$\|(P-W_0)u\|_2=o(\sqrt{R_s})$. In particular
$\|\overline P u\|_2\le\|u\|_2+o(\sqrt{R_s})$, since $W_0$ has
unit modulus everywhere. In the identity
$$
                 \|u\|_2^2=\langle W f_{s,K,c},u\rangle
$$
replace $W$ by $P$, at cost $o(R_s)$ by the same estimates.
The Fourier support of $\overline P u$ is contained in
$S_s+\mathcal R$. Cauchy–Schwarz gives the claimed inequality
on this fiber, uniformly, and proves (6) on averaging.

## 4. The increment of the change of sieve

At length $K$ use exactly the same starts at both scales.
Restrict the lower sequences to the fibers modulo $d_+$ by
splitting each into its $p$ subprogressions. The average of the
new spectral measures is the pushforward of $\mu_{-,K}$ under
$\xi\mapsto p\xi$. This follows by taking Fourier coefficients
since a correlation at distance $v$ in the new fibers is a
correlation at distance $pv$ in the old ones, with the same
zero extensions. In particular the mass on $pS_-'$ after averaging
these finer measures is at least $\mu_{-,K}(S_-')$ because the
preimage contains $S_-'$.

On each finer fiber the ratio of the upper and lower sequences
is a constant times $e(n T(c))$, where $c$ is the residue
modulo $d_+$ and
$$
  T(c)=d_-\sum_{\substack{1\le j\le K\\ p\mid c+j}}
             2^{-j}F_{p-1}(c+j)
      -d_-\sum_{\substack{1\le j\le K\\ p\mid c+G+j}}
             2^{-j}F_{p-1}(c+G+j).                            \tag{8}
$$
Indeed the change of $V$ at a multiple $x$ of $p$ is
$-(x/p)F_{p-1}(x)+\chi_-(x)$, and its increment under translation
by $d_+$ is $-d_- F_{p-1}(x)$. All these divisibilities are fixed
on the fiber. Thus the two probability measures on a fine fiber
are translates through $T(c)$.

Put $S_s'=S_s+\mathcal R$. A lower frequency in $p S_-'$ and its
upper translate in $S_+'$ can coexist only when
$$
                            T(c)\in S_+'-p S_-'.                \tag{9}
$$
Here $pS$ denotes dilation of a set. In the enlarged-prime test,
the right side is contained in $O_\varepsilon(1)$ translates of
the $w$-neighborhood of the rational points with denominator
at most $\exp(3B^6)$, where $w=O(p X^{-\theta})$.
In the original-prime tests this holds with $w=O(p/N_-)$.
Indeed preimages of an arc under multiplication by $2q_s$
are contained in one translate of the corresponding neighborhood
of rationals with denominator $2q_s\ll m^3$. This also allows
different auxiliary primes at the two scales.

## 5. A single hidden label

We estimate the probability of (9) for uniform $c\bmod d_+$.
Use
$$
   \sigma=\min(10\theta,1)
       \quad\hbox{in the enlarged-prime test},\qquad
   \sigma=1\quad\hbox{in the original-prime tests}.
$$
We claim that (9) has probability at most $1-\sigma+o(1)$
uniformly over all the covers. The least positive offset $r$
with $p\mid c+r$ is uniform on $[1,p]$. Restrict to
$$
                  B^8\le r\le \sigma p-B^8.                    \tag{10}
$$
All other prime residues through $p-1$ are still independent
and uniform by CRT. We condition on all but the divisibilities
at the target $c+r$ in the first sum of (8).

Use the primes $B^{10}<l<p$, excluding every prime at which
a hit at this target also hits a different argument of (8).
There are at most twenty arguments. On the same side, the
differences are nonzero multiples $jp$ with $|j|\le10$.
Across sides the [controlled-gap exclusions](paired-gap-primes.md)
apply since the differences are $G+e$, $|e|\le m$.
Thus the surviving band has reciprocal mass
$\ln B-\ln\ln B+O(1)$ by Mertens.
Reveal all the prime data outside this band and all hits at
other arguments within it. Primes at which another argument
is hit can now be dropped. The expected reciprocal sum dropped
this way is $\ll\sum_{l>B^{10}}l^{-2}=o(1)$. Except on a set
of probability $o(1)$ the remaining mass is therefore at least
$\ln B-\ln\ln B-O(1)$.

Conditional on this data the hidden hits form independent
Bernoulli trials with probabilities $1/(l-h_l)$, where
$h_l\le 19$ counts the distinct residues at the other arguments.
The probability of any one configuration is at most the
no-hit probability, $O(\ln B/B)$. In Poisson terminology the
conditional count is within $O(\sum_{l>B^{10}}l^{-2})$ in total
variation of a Poisson variable with the corresponding mean,
by coupling each Bernoulli with a Poisson. We use the stronger
distinction of the individual prime sets.

The expected total number of prime factors below $p$ at the
target, counted without multiplicity, is $O(\ln B)$. Discard
the configurations where it exceeds $B^2$, at unconditional
cost $o(1)$. Every remaining choice $S$ of prime factors on that
label gives the increment
$$
                \text{constant} +2^{-r}d_-
                                  \prod_{l\in S}(1-1/l).       \tag{11}
$$
The constant is determined by the revealed data.
For two distinct choices the difference of the products is
nonzero, as seen from the largest differing prime. Its numerator
over the common squarefree denominator has logarithmic size
$O(B^3)$, and that denominator divides $d_-$. Thus the difference
of the two increments modulo one has reduced dyadic denominator
between $2^{r-O(B^3)}$ and $2^r$. In particular it cannot be
within $2w$ of any rational with denominator at most $\exp(6B^6)$.
Indeed exact equality is excluded by (10), and otherwise the
distance is at least $2^{-r}\exp(-6B^6)>2w$ by (10) and the
definition of $\sigma$.

Consequently each of the $O_\varepsilon(1)$ translates describing
(9) can contain at most one surviving configuration. Applying the
conditional atom bound, then averaging over the revealed data
and $r$, proves the claim. For the stated improvement in (2),
the same proof works with the upper-side offset $r'$, defined by
$p\mid c+G+r'$, in (10) whenever the lower one fails. The union of
the two ranges on the residue circle has relative size
$\sigma+\min(\sigma,1-\sigma,\|G/p\|)+o(1)$.

On each fine fiber where (9) fails, the two masses tested in
(6) sum to at most one. On the other fibers they sum to at most
two. Averaging and applying the claim gives
$$
               \mu_{+,K}(S_+')+\mu_{-,K}(S_-')
                       \le 2-\sigma+o(1).
$$
This contradicts two simultaneous instances of (5) with
$b>1-\sigma/2+C\varepsilon$ for a sufficiently large absolute
$C$. The two tests were chosen independently, proving the
common-scale conclusions on letting $\varepsilon$ tend to zero.

## 6. Fourth moment for the enlarged auxiliary primes

Let $Q=X^\theta$. It suffices to show that the number of solutions
$q_1-q_2=q_3-q_4$ in primes of $[Q,2Q]$ is $O(Q^3/(\ln Q)^4)$,
by the prime number theorem and expansion of the fourth moment.
Here are elementary details of the upper-bound sieve used for this.

For $0<|h|\le Q$ the number of pairs of these primes with
difference $h$ is zero for odd $h$ and for even $h$ is
$$
            \ll\frac{Q}{(\ln Q)^2}
                    \prod_{\substack{l\mid h\\l>2}}
                               \frac{l-1}{l-2}.                \tag{12}
$$
To check this take $z=Q^{1/20}$ and let $\rho(l)$ be the number
of roots of $x(x+h)=0\bmod l$. Put $g(l)=\rho(l)/l$,
$w(l)=g(l)/(1-g(l))$, and extend multiplicatively over squarefree
numbers. In the following sums take squarefree indices and put
$J=\sum_{d\le z} w(d)$. For $d\le z$ define
$$
     \lambda_d=\frac{\mu(d)w(d)}{g(d)J}
                       \sum_{\substack{k\le z/d\\(k,d)=1}}w(k).
$$
Then $\lambda_1=1$ and $|\lambda_d|\le1$ since
$w(d)/g(d)=\sum_{t\mid d}w(t)$. Möbius inversion gives
$\sum_{r\mid d,\ d\le z}\lambda_d g(d)=\mu(r)w(r)/J$ for fixed
$r\le z$. Hence
$$
  \sum_{d,e\le z}\lambda_d\lambda_e g([d,e])
        =\sum_{r\le z}\frac1{w(r)}
                \left(\sum_{r\mid d,\ d\le z}\lambda_d g(d)\right)^2
        =1/J .
$$
Sum $(\sum_{d\mid x(x+h),\,d\le z}\lambda_d)^2$ over
$Q\le x\le 2Q$. This majorizes the pair count and gives
$O(Q/J+z^4)$ by CRT since the number of roots at each
$[d,e]$ is at most $z^2$.

In the product $\prod_{l\le z^\eta}(1+w(l))$ for small fixed
$\eta>0$, the weighted mean of $\ln d$ is
$\sum_{l\le z^\eta} g(l)\ln l\le 2\eta\ln z+O(1)$.
At least half its mass therefore occurs by $z$. By Mertens,
this proves
$$
           J\gg(\ln Q)^2
                 \prod_{\substack{l\mid h\\l>2}}\frac{l-2}{l-1}
$$
and (12). The average of the square of the product in (12) is
bounded, by expanding into a divisor sum and using convergence
of $\prod_{l>2}(1+(((l-1)/(l-2))^2-1)/l)$. The zero difference
costs $O(Q^2)$, completing the fourth-moment bound.

## 7. Almost every nearby deterministic cutoff gives cancellation

Allowing the cutoff to move through a short range of nearby primes
strengthens the constant bounds to $o(1)$. This version works at
**every** sufficiently large integer $X$. Take its bit length $m$,
$B=\ln m$, the original interval $I$, $L$, $N$ and any controlled
strict pair at $X$ with the original odd pairing. Let $p_1,p_2,\ldots$
be the successive primes above $P_0=m/10$. Take
$$
        J=\lfloor B\rfloor,\qquad P_s=p_s\ (1\le s\le J),
        \qquad d_s=12\prod_{5\le l\le P_s}l\quad(0\le s\le J).
$$
Here $V_s$ is the actual proper-divisor sum with cutoff $P_s$,
and the lengths in (1) are $[L,m]\cap\mathbb Z$ and $\infty$
throughout. No slots or individual divisors are removed after
fixing the cutoff. We have $P_J\sim m/10$,
$d_J=X^{.1/\ln 2+o(1)}$, and $d_J/d_0\le\exp(O(B^2))$.

Fix $0<\theta<.2-.1/\ln 2$ and $\epsilon>0$. Except at
$O_{\epsilon,\theta}(1)$ values of $s$ in $[0,J]$, **all** of
the following hold.

* At most an $\epsilon$ proportion of primes
  $X^\theta\le q\le2X^\theta$ have $b_s(q)>\epsilon$.
* For every admissible original auxiliary prime $q_s$ of size
  $[m^3,2m^3]$ and $i=0,1$, at most $\epsilon N$ remote indices
  have $b_s(q_s(2r-i))>\epsilon$.
* The left side of (4) is at most $\epsilon$ for every such
  $q_s$ and every allowed length.

The exceptional cutoffs may depend on the gap. Equivalently, off
$o(J)$ cutoffs all bounds hold with a common error $o(1)$.
There is no assertion that cutoff zero avoids the exceptional set.

To prove this, use the blocks of Section 3 aligned to $d_J$
and the common length $K=m$. Every failed test produces a cover
$S_s$ with
$$
                     \mu_{s,m}(S_s+\mathcal R)\ge\epsilon/2
$$
by applying Sections 2–3 with a sufficiently small internal
tolerance depending on $\epsilon$. On the common fibers modulo
$d_J$ dilate these sets by $d_J/d_s$ as in Section 4. Any difference
of the dilated sets is contained in $O_{\epsilon,\theta}(1)$
translates of neighborhoods of rational points of denominator at
most $\exp(3B^6)$, now with width at most
$$
                         w=X^{-\theta}\exp(O(B^2)).
$$
This estimate uses the slower of the two resolutions and permits
different types of failed tests.

On each fine fiber all the spectral measures are translates of
one common measure. For $s<t$ the increment between them is
$$
 \begin{split}
 T_{s,t}(c)&=R_{s,t}(c)-R_{s,t}(c+G),\\
 R_{s,t}(c)&=d_J\sum_{j=1}^m2^{-j} F_{P_s}(c+j)
    \left(1-\prod_{\substack{P_s<l\le P_t\\ l\mid c+j}}
                                     (1-1/l)\right).
 \end{split}
$$
This follows from the same affine identity as (8).

First reveal all residues at the new primes $P_s<l\le P_t$.
For any one of these primes the chance of a hit on the lower
side at some offset
$$
                          B^8\le r\le \theta m/2
$$
is at least $3\theta$ for large $m$, since $l\sim m/10$ and
$\theta m/2<l$. These tests are independent across primes.
If at least one succeeds take the least such $r$. All labels
in the two sums where the bracket is nonzero are known, at
most $O(B)$ labels. Use this $c+r$ as target in Section 5.
For each other label the primes above $B^{10}$ dividing a
difference from the target number $O(B)$, by the size of a
same-side difference or the controlled gap across sides. The
total reciprocal mass thus removed is $o(1)$. The expected
mass dropped on revealing hits at the other labels is
$O(B\sum_{l>B^{10}}l^{-2})=o(1)$, so the conditional atom
bound still applies.

The coefficient of the product at the target in (11) now has
$d_J$ in place of $d_-$, times the nonzero bracket in $R_{s,t}$.
Its denominator divides $d_J$ before multiplication by $d_J$,
and its numerator has logarithmic size $O(B^2)$. This bracket
uses primes disjoint from the hidden primes. Hence the same
dyadic separation holds, with the additional $O(B^2)$ absorbed
in the $O(B^3)$ loss. In particular
$2^{-r}\exp(-6B^6)>2w$ by the new choice of $r$.
It follows that the probability that the supports being tested
can overlap after translation to the common measure is at most
$$
                            (1-3\theta)^{t-s}+o(1),             \tag{13}
$$
uniformly over any two failed tests.

Take $M_0=\lceil 6/\epsilon\rceil$ and a fixed $C_0$ large enough
that $\binom{M_0}{2}(1-3\theta)^{C_0}<1/2$.
If $M_0$ exceptional cutoffs could be chosen at pairwise distance
at least $C_0$, the sum of their tested masses would be at least
$M_0\epsilon/2\ge3$. On each fine fiber the sum is at most
one plus the number of pairs whose translated sets intersect,
by integrating the corresponding elementary inequality for
indicators. By (13) the resulting average is at most $3/2+o(1)$.
This contradiction bounds the total number of exceptional
cutoffs by $O(M_0 C_0)$, as claimed.

## 8. Separation from the omitted phases at the same lengths

Write $U_{s,k}=Z_{s,k}-Z_{s,\infty}$ and put
$$
  \lambda_s(k)=\frac{(\ln(X2^{-k}/P_s))_+^2}{B\ln 2},
  \qquad \lambda_s(\infty)=0 .
$$
Use $P_s=m_s/10$ at the two original scales, or the cutoffs in
Section 7. For the shifts in (2) and (3) we have uniformly
$$
 \mathbb E_{a\in I_s}
     e\big(U_{s,k}(a+d_su)-U_{s,l}(a)\big)
    =\exp(-\lambda_s(k)-\lambda_s(l))+o(1).                    \tag{14}
$$
The corresponding mean square in (4) with $U$ in place of $Z$
is $\exp(-2\lambda_s(k))+o(1)$. Both main terms are at least
$\rho-o(1)$ with $\rho=\exp(-1/(8\ln 2))$, including at the
exceptional shifts of the actual bounds.

To prove this, apply the
[omitted-prime calculation](paired-poisson.md#2-reduction-to-individual-large-primes)
on residue classes modulo $d_s$ in intervals of lengths between
$Xm^{-5}/2$ and $2Xm^{-5}$ partitioning $I_s$. Each piece has
$X^{1-.1/\ln2+o(1)}$ terms. The small prime data are fixed and
the step is invertible at all primes above $P_s$. Freeze $x/X$
at the first start of each piece in the linear approximation for
argument $x$, at cost $O(m^{-5}m^{1+o(1)}B)=o(1)$. The indicators
$\chi_s$ cost $O(m^{1+o(1)}/X)$ even without cancellation.
Keep $\lceil2\sqrt B/\ln2\rceil$ slots past each finite cutoff.
The same truncation and linearization estimates apply since
$X2^{-k},X2^{-l}\le m\exp(\sqrt B/4+O(1))$.

All labels are distinct since the shift is larger than $3m_s$,
divisible by the auxiliary prime, and that prime divides none
of $G+e$ for $|e|\le 3m_s$. The same holds off the diagonal
in the mean square with shift $2d_sq_s|r-r'|$. The diagonal
costs $1/N_s$. There are $O(\sqrt B)$ distinct nonzero differences,
of total logarithmic size $O(m\sqrt B)$. Thus the
[collision estimate and prime expansion](paired-poisson.md#3-which-primes-can-have-two-labels)
apply. Each finite length uses two arguments per slot, so
the [prime integral](paired-poisson.md#4-the-poisson-exponent-and-cancellation)
gives the contribution
$$
 -\frac{2}{B}\sum_{h\ge1}(\ln(X2^{-k}/P_s)-h\ln2)_++o(1)
                   =-\lambda_s(k)+o(1)
$$
to the logarithm of the independent product for length $k$,
and likewise for $l$. The frozen positive coefficients stay
between a constant times $1/B$ and an absolute constant, as
required there. Averaging the pieces proves the estimates.

In particular (3) separates the two means at both original
lengths for the same parameters. This takes one difference
between progression indices. The second difference in the
[irrationality test](paired-disjoint.md#1-the-statistic) kills
the linear phase in Section 4, so the proof leaves that test open.
