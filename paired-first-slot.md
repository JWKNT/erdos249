# A separation at prescribed dyadic frequencies using the first slots

At frequencies $1+\nu/2^k$ with $k=2\ln m+O(\sqrt{\ln m})$
we give a strict separation for the intact **real** comparisons
on a positive proportion of starts. The same selection works
for every fixed odd numerator $\nu$, with no exceptional numerator.
One can make the selection using only divisibilities of a bounded
number of first slots. For two starts there is also a version on
the entire scan using a level chosen from those divisibilities.

The proof uses an integer jump in the actual sum, equidistribution
of some of its low bits, and a deterministic inequality for
consecutive phases. A jump is invisible at exact frequency one.
The result is compatible with rationality.

## 1. Tests

Use the [original disjoint lists](paired-disjoint.md#1-the-statistic),
strict pair, signs and odd pairing. Fix any legal gap, step $h=3H$,
row $N\le r<2N$ and reference $i=0,1$. Write
$$
 \begin{gathered}
 t=3n-3+j,\quad x=t+ih,\quad b=(2r-i)h,\quad
 \mathcal D=\Delta_G\Delta_h\Delta_b
       =\sum_{w\in\mathcal W}\sigma_w E^w,\quad\Delta_a=E^a-1,\\
 A_K(t)=D_K(2r)-D_m(i),\qquad
 U_K(t)=A_K(t)-D_\infty(2r)+D_\infty(i),\qquad K=L,m.
 \end{gathered}
$$
Here $E$ is forward shift, $\mathcal W$ consists of the eight
subset sums, and the dependence of the $D$ lists on $t$ is
understood. Set $B=\ln m$, $Z=X^{1/B^{24}}$, $R=\lfloor B^{1/3}\rfloor$.
For $d=1$ or $4$ take $t$ uniform in the consecutive start scan
trimmed by $d$ places on the right. We will also allow restriction
to a fixed residue class modulo a fixed positive integer.
Give each of $8d$ arguments the score
$$
   S_{w,j}=\sum_{\substack{2<p\le Z\\p\mid x+w+j}} v_2(p-1),
                      \qquad 1\le j\le d .
$$
For a fixed real $\tau$ put $k=\lfloor2B+\tau\sqrt{6B}\rfloor$,
$p_0=\Phi(\tau)$ with $\Phi$ the standard normal distribution
function. Select $t$ if **exactly one** score is below $k$ and
it occurs at $j=1$. The selected fraction tends to
$$
                    f_d=8p_0(1-p_0)^{8d-1}.                    \tag{1}
$$
For example at $p_0=1/(8d)$ the proportions are above $.392$
for $d=1$ and $.093$ for $d=4$.

Let $\lambda=a+\nu2^{-k}$ for any fixed integer $a\ne0$ and
any integer $1\le|\nu|\le 2^{R/2}$. Independently sample a
position $J$ from $0,\ldots,d$ with weights proportional to
the following lists. The expectations are over the selected
$t$ and $J$, with $e(y)=\exp(2\pi i y)$.

| $d$ | Weights | Upper bound on $\lvert\mathbb E e(\lambda A_K(t+J))\rvert$ |
| --- | --- | --- |
| 1 | $2,1$ | $3\sqrt3/(2\pi)+o(1)<.8271$ |
| 4 | $630,255,60,35,20$ | $.789$ |

For both choices,
$$
 \mathbb E e(\lambda U_K(t+J))=\rho_K+o(1),\qquad
 \rho_L=\exp(-1/(8\ln 2))=.83498887\ldots,\qquad \rho_m=1.       \tag{2}
$$
All assertions are uniform in the initial choices and in the
indicated numerators. In fact $\nu$ can be chosen separately
for each record of Section 2, held fixed on the $d+1$ positions.
In the actual bounds one may multiply by an arbitrary complex
record function of modulus at most one, again the same at all
positions.

**All starts, two positions.** For $d=1$ one may omit the
selection and take $k=R+\min_w S_{w,1}$ separately at each base,
keeping the level fixed across the two positions. The same
bounds apply. With a fixed level, without selection or residue
restriction, the unweighted mean over the scan satisfies
$$
  |\mathbb E_t e(\lambda A_K(t))|
     \le 1-f_1(1-3\sqrt3/(2\pi))+o(1)                           \tag{3}
$$
for common $\nu$, by the triangle inequality on the complement
and translation of the whole scan. At $p_0=1/8$ this is below
$.933$, giving full-scan separation at $K=m$.

## 2. The integer jump

Define the jump $I_j(t)=\mathcal D\varphi(x+j)$. We show that
on the indicated starts
$$
 \nu I_1(t)/2^k\bmod1\ \text{is asymptotically uniform},\qquad
            I_j(t)\equiv0\bmod 2^k\quad(2\le j\le d).            \tag{4}
$$
The uniformity holds in mean conditional on the following record.
Include the fixed residue, the odd primes through $Z$ dividing
each scored argument, and the primes through $\exp(4T)$ dividing
any $O(T)$ fixed translates of $t$, where $T=m^{1/3}$.
One can also record a cell of any fixed partition of the scan
into at most $\exp(3T)$ intervals. Mean conditional uniformity means
that each fixed nonzero Fourier coefficient of the conditional law
has mean absolute value tending to zero.

The [score coupling](paired-dyadic-bits.md#2-one-site-supplies-the-bits)
applies to these $8d$ distinct translates. At odd primes through
$m^{10}$ and above $Z$ the total valuation contribution per site
is $O_{\Pr}(\ln B)$. The same holds for the additional excluded
primes dividing differences of translates. The power of two has
a geometric upper tail. In a fixed residue class the discarded
costs increase by at most a constant factor in probability,
and the retained primes are coprime to the modulus. Thus the
standardized scores $(S_{w,j}-2B)/\sqrt{6B}$ tend jointly to
independent standard normals by the compound Poisson coupling
(the marks have first and second moments two and six).

This proves (1). With probability $1-o(1)$ on the selection
the winning score is at most $k-R$. On the adaptive version
the next score exceeds the minimum by more than $2R$ with
probability $1-o(1)$, and $B<k<3B$ there up to a further
$o(1)$ loss. All nonwinning sites then contribute multiples
of $2^k$. Only $\sigma_w\varphi(x+w+1)$ at the winner remains.
The divisibility assertion for $j>1$ on the fixed selection
holds exactly.

Here are the changes to the
[three-prime calculation](paired-dyadic-bits.md#3-three-prime-factors-and-short-boxes)
in Sections 3–6 there. At the winning site factor the argument
as $a' p q l$ with the three largest prime factors distinct and
above $X^{1/B^8}$. This fails with probability $o(1)$ by the
same prime-band count over boundedly many sites. The cutoff
on $a'$ is now just
$$
                   v_2(\varphi(a'))\le k-R+C\ln B .
$$
It loses $o(1)$ by the valuation comparison, for an absolute
$C$ sufficiently large. In the fixed-level case the winner can
lie far below $k-R$, so the upper bound for the effective
exponent in that calculation must be enlarged. For a fixed
nonzero Fourier index $l_0$ use
$$
 w'=k-v_2(\varphi(a'))-v_2(|l_0\nu|),\qquad
     R/2-C\ln B-O_{l_0}(1)\le w'\le 3B .
$$
The phase on this box is an odd multiple of
$(p-1)(q-1)(l-1)/2^{w'}$. Use the common dyadic group at
exponent $\lceil3B\rceil$ enlarged if necessary for the fixed
residue. The box bounds are unchanged since this modulus is
$X^{o(1/B^8)}$. The record expansion uses $O(T)$ and $O(1)$
possible hits per prime in its two ranges. Only the counts
of translates enter that step.

To allow a changing numerator, split a bounded record weight
according to its chosen $\nu$, giving squared weight sum at
most one on each record. The norms $\gamma_\nu$ in
[(7) of the calculation](paired-dyadic-bits.md#4-expanding-the-record)
then satisfy $\sum_\nu\gamma_\nu^2\le1$. After summing over
the odd characters, the saving per box in its (11), summed over
$\nu$, is bounded by
$$
 \begin{aligned}
  &\ll \left(B2^{-R+C\ln B}
            \sum_{1\le|\nu|\le2^{R/2}}2^{v_2(|\nu|)}\right)^{1/2}
        +2^{1+R/2}e^{-B^3}\\
  &=2^{-R/4+O(\ln B)} .
 \end{aligned}
$$
The constant can depend on $l_0$. The box summation and the
choices of site and level cost only $B^{O(1)}$. The discarded
set can be taken common to the numerators. This proves (4)
by duality against record weights, since the selection has
positive limiting probability.

## 3. The omitted law survives selection

Uniformly $V(y)\ll X/B$ for $y\asymp X$ by
[the divisor estimate](paired-disjoint.md#2-disjointness-and-exact-cancellation).
Thus $|U_K|\ll m e^{\sqrt B/4}/B$ and $U_m=o(1)$.
The crude first bound alone would not suffice when $k$ is near $B$.
On both versions $k=(2+o_{\Pr}(1))B$, so
$|\nu|2^{-k}|U_K|=o_{\Pr}(1)$ since $2\ln2>1$.
We can use $a$ in place of $\lambda$ on the omitted side.

For $K=L$ first use $J=0$. As in the
[change of averaging variable](paired-grid-rank.md#2-the-omitted-factors-on-finitely-many-translates),
subdivide the scan into intervals of length $\asymp X^{.95}$,
then into classes modulo the lcm of $h$ and the fixed starting
modulus. Each nonempty class on a piece contains
$X^{.95-.1/\ln2+o(1)}$ points. This fixes the small-prime factors.
The [omitted-prime calculation](paired-poisson.md#2-reduction-to-individual-large-primes)
for the fixed multiplier $a$ uses divisibilities at $O(\sqrt B)$
remote translates by primes in $(P,m^3)$, $P=m/10$, apart from
an $o(1)$ error in mean phase. The linear prefactors may be
frozen on each piece. Primes in that range are coprime to
the progression step. The same calculation therefore gives
the mean $\rho_L+o(1)$.

For the extra selection replace the scores by their contributions
from primes above $m^{10}$ only, at a total probability cost
$o(1)$ before subdivision by the normal limit and the discarded
weight bound. On each progression the two groups of prime tests
now have disjoint prime ranges. Their joint law differs by $o(1)$
in total variation from the model of independent uniform residues
at distinct primes. Indeed at a given prime list its possible hit
residues, combining coincidences, with no hit as the default.
The sum of hit probabilities is $O(B^2)$. Expand a bounded
function of all outcomes by inclusion-exclusion through
$\lceil B^4\rceil$ hits as in the
[record expansion](paired-dyadic-bits.md#4-expanding-the-record).
The product-model factorial error is $o(1)$. The sum of
rounding errors in the truncated expansion and its factorial
majorant is at most
$(O(B)Z)^{\lceil B^4\rceil+2}/X^{.95-.1/\ln2+o(1)}=o(1)$.
Consequently the selection factors out and has model probability
$f_d+o(1)$ independent of piece and class. This proves (2) at
the base.

For $j$ fixed we have $U_K(t+j)=2^j U_K(t)+o_{\Pr}(1)$.
Indeed the discarded terms involve only the first $j$ slots of
each tail. At $K=L$ a given such argument has a prime divisor
between $P$ and $m\exp(2\sqrt B)$ with probability $O(B^{-1/2})$.
By the reciprocal-prime bound for $V$, the larger primes
contribute $o(1)$ in mean at this weight. Use $O(1/p)$ for
divisibility and sum $O(m e^{\sqrt B/4}/p^2)$ over those primes.
At $m$ the claim follows from the uniform bound.
The probability statements survive conditioning on any event of
positive limiting probability. Apply the base result with $2^j a$
to get (2).

## 4. Two and five positions

The infinite comparison $A_K-U_K$ equals minus the signed
$\mathcal D$ difference of $\sum_{s\ge1}2^{-s}\varphi(x+s)$,
by exact affine cancellation. Thus
$$
 (A_K-U_K)(t+1)=2(A_K-U_K)(t)+I_1(t).
$$
With $y=\lambda A_K(t)$ and $v=\nu I_1(t)/2^k$, equations (4)
and the omitted shift estimate give, modulo one,
$$
         \lambda A_K(t+j)=2^{j-1}(2y+v)+o_{\Pr}(1)
                              \qquad(1\le j\le d).               \tag{5}
$$
The exponential errors tend to zero in mean.

For two positions the projection of the weighted mean onto
a direction $\theta$ is bounded, up to the errors, by the mean of
$$
 \max_z \frac{2\cos(2\pi z)+\cos(2\pi(2z+v+\theta))}{3}.
$$
This equals $\cos(2\pi\|v+\theta\|/3)$. The stationary points
have $3z=-v-\theta\bmod1$ or $z=1/2-v-\theta\bmod1$,
and the latter value of the objective is at most $1/3$.
By (4) the limiting upper bound is
$2\int_0^{1/2}\cos(2\pi u/3)\,du=3\sqrt3/(2\pi)$.
This works also with a record-dependent rotation since the
fixed continuous function admits uniform trigonometric
approximation. A multiplier of modulus less than one is allowed
by convexity.

For the five weights $a_0,\ldots,a_4$ from the table set
$c(u)=\cos(2\pi u)$, $z=2y+v-\theta$ and $v'=v+\theta$.
For fixed $z$ there are two lifts for $y$ giving opposite
cosines in the first term. The desired upper bound is thus
$$
 \max_\theta\int_0^1\max_z
 \frac{a_0|\cos(\pi(z-v'))|+
     \sum_{j=0}^3 a_{j+1}c(2^j z+(2^j-1)\theta)}{1000}\,dv' .
$$
Again the functions after maximizing in $z$ are continuous
jointly in the other two variables, so (4) applies by uniform
trigonometric approximation, even with a record-dependent
direction.

The [integer check](experiments/paired_first_slot.py) uses
$N_0=192$ equally spaced points per variable. Independently
round each of $z,\theta,v'$ to adjacent grid points with
probabilities preserving the mean. The variance in each
coordinate is at most $1/(4N_0^2)$. For the absolute cosine
keep the original maximizing sign when estimating the loss.
Taylor's inequality bounds the total expected loss by
$$
 \frac{5}{1000N_0^2}
   \left(\frac{a_0}{2}+
      \sum_{j=0}^3 a_{j+1}(4^j+(2^j-1)^2)\right).
$$
The rounded $v'$ is uniform on the grid and independent of
the rounded $\theta$ when the latter starts fixed. The grid
may reoptimize $z$ at each point. The check uses the
degree-twelve Taylor upper bound for cosine on $[0,\pi]$,
decreasing the argument first by replacing $\pi$ by $3.14159$,
and rounds up in units of $10^{-8}$. Running

~~~sh
python3 -B experiments/paired_first_slot.py
~~~

gives a grid numerator of $15121308628485$ on denominator
$1000N_0\,10^8$. Including rounding, the bound is
$1008782554399/1280000000000<.789$.

## 5. Equal weights on distinct starts

Restrict the bases to a single residue modulo $d+1$.
Independently for each such base draw one position with the
weights of the table. This can be done before the gap, row,
reference, fixed level and step are chosen. For each choice
apply the score selection to the bases, then use just the
drawn positions of the retained bases. All the output starts
are distinct, of asymptotic density $f_d/(d+1)$ in the scan.
For any fixed $\tau,a$, with probability $1-o(1)$ the two
conclusions in Section 1 hold with equal weights on these
starts, simultaneously for all gap, row, reference and step
choices and all **common** numerators in the stated range.
Indeed there are only polynomially many tests in $X$, all with
$\gg X$ independent choices, so Hoeffding's inequality and
a union bound suffice for error $X^{-1/4}$ in the complex
means. This assertion concerns the displayed unweighted
exponentials, without further record multipliers.
