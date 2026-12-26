# One scale for every legal gap, step, row and reference

Let $p$ tend to infinity through primes, and put
$$
     m=10p,\qquad X=2^{m-1},\qquad X_-=X-1,\qquad X_+=X .
$$
At one of these two scales the **original** ordinary first
harmonic averaged over starts has modulus below **$.99864$**
simultaneously for every legal strict pair, every admissible
auxiliary prime, every remote row and both references. The
scale can be chosen before any of these parameters. There is no
extra control condition on the prime factors of shifts of a gap.
We can choose unrelated pairs on the two scales. On restricting
to gaps $o(X)$ the bound is **$.97671$**, possibly at the other
scale.

These estimates are weaker numerically than the
[fixed-pair result](paired-grid-adjacent.md#1-tests-and-bounds)
and the [estimate with exceptional parameters](paired-grid-joint.md).
They remove all parameter exceptions at once. The prediction
$\rho+o(1)$ under rationality is still allowed, where
$\rho=\exp(-1/(8\ln 2))=.83498887\ldots$.

## 1. The precise uniformity

Use the [disjoint test](paired-disjoint.md#1-the-statistic)
at each scale $s\in\{-,+\}$ with its bit length $m_s$, original
cutoffs $L_s,m_s$, original odd pairing and unchanged signs.
Use its own strict gap $G_s$, step $h_s=3H_s$, row $r_s$ and
reference $i_s$. Write $R_s=(2r_s-i_s)h_s$ and
$$
 W_{s,l}(t)=\sum_{j=1}^l 2^{-j} V_s(t+j),\qquad
 D_{s,l}=\Delta_{G_s}\Delta_{h_s} W_{s,l},\qquad
 \Delta_w=E_w-1,\quad E_w f(t)=f(t+w).
$$
Here $V_s$ is the actual sum over the nontrivial proper divisors
in the sieve at scale $s$. Put
$$
 A_s(t)=D_{s,L_s}(t+2r_sh_s)-D_{s,m_s}(t+i_sh_s).
$$
For fixed $k\ne0$ integral and fixed degree bound $d\ge0$ take
$$
      b_s=\sup_f|\mathbb E_{t\in I_s}e(k A_s(t)+f(t))|,\qquad
                         e(u)=\exp(2\pi i u),                   \tag{1}
$$
where $I_s$ is the full consecutive scan $t=3n-3+j$,
$4\mid n$, $.852X_s\le n\le .878X_s$, $0\le j\le11$.
Use any partition of $I_s$ into at most $X_s^{.02}$ intervals.
On each interval and each residue class modulo $h_s$, $f$ may
be a separate real polynomial of degree at most $d$. The
partition itself may vary with the test. The result includes
the mean of the absolute conditional biases given the interval
and residue, by choosing the constant terms separately.

We prove for every pair of tests with a common $k$ that
$$
 \min(b_-,b_+)<.99864,\qquad
 \min(b_-,b_+)<.97671\quad\text{if }\max(G_-,G_+)=o(X).          \tag{2}
$$
For the second assertion one may prescribe any upper bound
$g(X)=o(X)$ in advance. Choosing a violating test on each
scale would contradict (2), proving the opening assertions
for $k=1$, and the same assertions for each fixed $k$.

## 2. Commuting two different gaps

Let $T=.078X$, so $|I_s|=T+O(1)$. Write $a=t+i_s h_s$ and
$y_s(a)=A_s(a-i_s h_s)$. Define
$$
 Q_s=\Delta_{G_s}\Delta_{h_s}\Delta_{R_s},\qquad
 F(a)=-\sum_{j=1}^{m-1}2^{-j}\varphi(a+j),\qquad
 U=W_{+,L_+}-W_{+,m}.
$$
Use $a$ on the intersection $J$ requiring that
$a+w-i_s h_s+j\in I_s$ for each term $E_w$ in $Q_{-s}$
and each $0\le j<12$, for both $s$. Here $-s$ means the other
scale. Since $h_s,R_s\le X^{.8+.1/\ln2+o(1)}$,
$$
               |J|=T-\max(G_-,G_+)+o(X)\ge .003X+o(X).          \tag{3}
$$
Use $o_{L^1}(1)$ for errors in mean circular distance on $J$.
At each such translate,
$$
 \begin{aligned}
 y_s(a+w+j)&=2^j y_s(a+w)+o_{L^1}(1),\\
 y_s&=Q_s F+E_{R_s}\Delta_{G_s}\Delta_{h_s}U+o_{L^1}(1).
 \end{aligned}                                                   \tag{4}
$$
For the second line evaluate both sides at $a+w$.
Indeed $Q_s W_{s,m-1}=Q_s F$ exactly by
[affine cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation)
using the two shifts $h_s,R_s$. The last slot at $m$ costs
$O(1/\ln m)$ uniformly. At either short endpoint the
[entering slot](paired-grid-doubling.md#4-consecutive-starts-on-a-fixed-set-of-translates)
costs $o(1)$ in mean circular distance. This gives the first
line by iteration and allows $|L_--L_+|\le1$ in the second.
At the $O(\ln m)$ common late slots only multiples of $p$ can
change with the cutoff, costing $O((\ln m)/p)+o(1)$ in hit
probability. These comparisons use ordinary interval averages,
before taking residue classes.

Commuting the translations in (4) gives
$$
 Q_- y_+-Q_+ y_-=
 \Delta_{G_-}\Delta_{G_+}\Delta_{h_-}\Delta_{h_+}
                  (E_{R_-}-E_{R_+})U+o_{L^1}(1).               \tag{5}
$$
There are sixteen terms on the left counted with multiplicity.
The right side, up to sign and a common translation, has the
coefficients of
$$
                 \prod_{j=1}^5(1-z^{d_j}),\qquad
 (d_1,\ldots,d_5)=(h_-,h_+,R_+-R_-,G_-,G_+).                   \tag{6}
$$

## 3. Counting distinct terms after cancellation

Write $s_0$ for the support size of (6). We claim
$$
      s_0\ge16,\qquad s_0\ge24\ \text{if }\max(G_-,G_+)>.04X.   \tag{7}
$$
The first three entries have successive ratios tending to infinity
since $h_+/h_-\asymp m$ and $R_+/R_-\asymp m$.
Thus they have no nonzero relation with bounded integer coefficients.
Consider the space spanned over $\mathbb Q$ by all relations
$v\cdot d=0$ with $v\in\{-1,0,1\}^5$. Projection onto the last
two entries is injective on this space. Otherwise elimination
among at most five such rows would give a bounded nonzero
relation on the first three, by the finiteness of the row alphabet.
In particular the dimension is at most two.

Dimension zero gives all 32 terms. In dimension one the relation
is unique up to sign among nonzero rows. Groups of equal subset
sums are singletons or pairs since no three cube vertices are
collinear. If the relation has $j$ nonzero entries there are
$2^{5-j}$ pairs. We have $j\ge2$ by positivity. Same-sign
pairs cost one term in counting support, opposite-sign pairs
cost two, and the latter require odd $j$. Thus at most eight
terms are lost in total.

In dimension two, solve two independent equations $v,w$ for the
gaps over the first three variables, clearing the common determinant.
Every subset sum is now a vector of three bounded integer
coefficients after this clearing. Equality of subset sums is
equivalent to equality of the vectors. The
[finite check](experiments/paired_grid_uniform.py) enumerates
each possible row up to sign by requiring its first nonzero
entry positive. It tries each unordered pair with nonsingular
last two columns, discards zero solutions for either gap, and
adds the signs at the 32 vectors. The counts are

| Support | 16 | 18 | 20 | 22 | 28 |
|---|---:|---:|---:|---:|---:|
| Row pairs | 216 | 432 | 936 | 1624 | 848 |

This case requires both gaps to be $o(X)$, since the first
three entries are $o(X)$. This proves (7).

## 4. Independence of the omitted terms from polynomial twists

Choose twists for the two tests in (1). Partition $J$ using all
their interval boundaries pulled back by the sixteen translations
in (5) and the twelve shifts in (4). Discard pieces shorter than
$X^{.95}$ at cost $o(1)$. On a retained piece fix a residue of
$a$ modulo $D=\operatorname{lcm}(h_-,h_+)$. Then
$D=X^{.1/\ln2+o(1)}$ and there are $\gg X^{.80}$ samples.
Every translated twist used here is a polynomial in the progression
index on this piece and residue.

Let $U_l=U(a+c_l)$ be the distinct terms surviving on the right
of (5), $1\le l\le s_0$. Their joint law, uniformly in the
pieces and residues, tends in continuous tests to independent
variables with common law
$$
              \rho^{1/4}\delta_0+(1-\rho^{1/4})\,du             \tag{8}
$$
on the circle, with $du$ uniform probability. Indeed this is the
[raw endpoint calculation](paired-grid-joint.md#3-omitted-labels-doubling-and-the-twist-record).
All shifts are multiples of the product of primes through
$\lfloor\sqrt{\ln\ln(X-1)}\rfloor$, which exceeds the
$O(\sqrt{\ln m})$ retained slots. All arguments stay between
fixed positive multiples of $X$. The two possible auxiliary
primes dividing $D$ are above the cutoff $m\exp(2\sqrt{\ln m})$
and contribute $o(1)$ even if fixed to hit. Freezing linear
factors separately on subintervals of length $\asymp X^{.95}$
is allowed as in the cited proof. This also proves (8) jointly
on any fixed number of additional translates by fixed multiples
of $D$, combining repeated sites first.

In any weak limit on such a progression the vector of $U_l$ is
independent of the vector of all the twist values modulo one.
To prove this, center any fixed character of the $U_l$ by its
limiting mean, calling the result $C(a)$. We have
$$
                \mathbb E C(a)e(P(a))=o(1)                     \tag{9}
$$
uniformly in real polynomials $P$ of bounded degree. For degree
zero this is (8). For the induction, choose any fixed number $H$
of translates by bounded multiples of $D$ such that all their
site sets are disjoint. Each previous translate forbids at most
$s_0^2$ multiples. Bound the square of the mean in (9) by
the mean square of the average on these translates, with
boundary error $o(1)$. The diagonal costs at most $4/H$.
For each off-diagonal the polynomial degree drops by one and
the product of the centered characters, one conjugated, is a
finite linear combination of centered characters on the enlarged
set by (8) and disjointness. The same argument applies to
any fixed number of sites. Induction and then $H\to\infty$
give (9). Apply this to integer combinations of the twist
polynomials to obtain independence by the Fourier criterion.

## 5. Passing from a variance on the intersection to the two scans

Use $\omega_j=(12-j)^2/650$ and
$$
 g(v)=\sum_{j=0}^{11}\omega_j\cos(2\pi 2^jv),\qquad
 H_n(u)=\max_{\sum_l u_l=u\ \mathrm{in}\ \mathbb T}
                       \sum_{l=1}^n g(u_l).
$$
For each test choose a twist approaching (1) to $o(1)$, denote
its complex mean by $z_s$, and put $V_*=\max_s(1-|z_s|^2)$.
For the sixteen occurrences $(s,w)$ on the left of (5), define
$$
 \mathcal D=\frac1{16}\sum_{(s,w)}\sum_{j=0}^{11}\omega_j
 \mathbb E_{a\in J}\left|
    e(k y_s(a+w+j)+f_s(a+w-i_sh_s+j))-z_s\right|^2 .
$$
Pass to pieces and residues as above, discarding a further set
of total mass $o(1)$ on which the conditional mean errors in (4)
or (5) exceed a quantity tending sufficiently slowly to zero.
On any remaining piece and residue take a subsequential weak
limit of the joint angles, with fixed support multiplicities,
signs and convergent $z_s$. Write $x_l$ for the sixteen limiting
values of $k y_s(a+w)$ and $P_*$ for the full vector of twist
values. By (5), (8) and (9) the signed sum $\theta$ of the
$x_l$ is independent of $P_*$ with law
$$
          \lambda\delta_0+(1-\lambda)\,du,\qquad
                            \lambda=\rho^{s_0/4}.
$$
Indeed any nonzero integer multiple of a uniform circle variable
is uniform.

By (4), conditional on $P_*$ the squared deviations in
$\mathcal D$ dominate in expectation the corresponding variances
of $e(2^j x_l)$. Take two independent copies of the $x_l$ given
$P_*$. Their weighted average variance equals
$$
    1-\frac1{16}\mathbb E\left[\sum_l g(x_l-x_l')\mid P_*\right]
        \ \ge\ (1-\lambda^2)
                     \left(1-\frac1{16}\int_0^1 H_{16}(u)\,du\right).
$$
This follows by evenness of $g$ and the law of $\theta-\theta'$,
whose atom has mass $\lambda^2$. The deviations themselves are
continuous tests. Thus the same lower bound up to $o(1)$ holds
uniformly on the retained pieces and residues and hence for
$\mathcal D$.

The [certificate](experiments/paired_grid_uniform.py) uses one
more doubling of the [grid calculation](paired-grid-adjacent.md#5-constants).
The grid numerator is $320204078578464$ with denominator
$650\cdot10^6\cdot32768$. Including the rounding error gives
$\int_0^1H_{16}<15.03503$. Using (7) we get
$$
 \mathcal D>.04605,\qquad
 \mathcal D>.05338\quad\text{if }\max(G_-,G_+)>.04X .
$$

On the full scan the sum of the squared deviations for test $s$
is $|I_s|(1-|z_s|^2)$. Thus
$\mathcal D\le(T/|J|)V_*+o(1)$. For gaps $o(X)$ this is
$V_*+o(1)$, giving the second bound in (2). For gaps at most
$.04X$ the factor is at most $78/38+o(1)$, sufficient for the
first bound. Finally if one gap exceeds $.04X$, then $|J|$
is at most $.038X+o(X)$. In the eight occurrences of the
other test, pair the translations differing by this large gap.
For each fixed $j$ the two translated intervals in each pair
are disjoint. Thus we need only twelve full-scan sums for the
sixteen occurrences and
$$
           .05338<\mathcal D\le\frac34\frac{T}{|J|}V_*+o(1)
                            \le\frac{39}{2}V_*+o(1).
$$
This proves (2). The support counts and numerical inequalities
can be checked with `python3 -B experiments/paired_grid_uniform.py`.
