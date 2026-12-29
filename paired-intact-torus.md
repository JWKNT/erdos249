# Conditional tests of many linear phases after one late cut

Use [Bellman §§5–9](paired-intact-bellman.md), retaining
the signs of the paired columns, the original step and gap,
$N=\lfloor X^{.8}\rfloor$, rows $N\le r<2N$, and
$m=1+\lfloor\log_2 X\rfloor$. At a prescribed depth $m-s$
with $\ln m=o(s)$ and $s=o(\sqrt m)$, reveal the later slots
of the four remote columns as in Bellman §8. The omitted
phases stay unchanged throughout.

## 1. Result

Take any growing interval of consecutive starts $t$.
Let $A_i$ be the intact turn of Bellman §1, and $Z_t$
any change of Bellman §8 with a guaranteed nonzero
change at a private site at depth $m-s$. This includes
shortening the remote columns to $m-s-1$. Allow additional report sites with
cutoffs $2^{o(s)}$ as in Bellman §5, or the report
budget of §2 below.
Let $\mathcal R_t$ comprise the allowed reports,
including every later slot. Use
$$
              \Lambda\ge1,\qquad K\ln(m\Lambda)=o(m).
$$
All choices below can be made separately at each start
and arbitrarily from its reports. Then
$$
 \boxed{\displaystyle
    \mathbb E_t\left|\mathbb E_r e(A_i+Z_t)
          f_{\mathcal R_t}(r\Theta_{\mathcal R_t})\right|<.67946,}
                                                               \tag{1}
$$
where $\Theta_{\mathcal R_t}\in\mathbb T^K$ is arbitrary
and each $f:\mathbb T^K\to\mathbb C$ has modulus at most
one and Lipschitz constant at most $\Lambda$ in the
sup distance. Here $e(v)=\exp(2\pi\mathrm i v)$.

With the actual mean-square constraint
$$
      P(r)=\sum_{j=1}^K c_j e(\theta_j r),\quad
      \sum|c_j|\le\Lambda,\qquad
      \mathbb E_r|P_{\mathcal R_t}(r)|^2\le1,
$$
the left side of (1) with $P_{\mathcal R_t}(r)$ in place
of the torus test is below $.75336$. In particular the
translated Fourier projection bound in Bellman (14)
holds for any $K=o(m/\ln m)$ frequencies, by duality
with $\Lambda=\sqrt K$. For (1) this dimension order at
polynomial Lipschitz cost is sharp up to constants.
Indeed the points $r(m^{-j})_{1\le j\le\lceil\log_m N\rceil}$
are separated by $1/m$ in sup distance, using the first
coordinate at which two points differ. Any unit test of
the rows thus extends with Lipschitz constant $2m$ by
linear tents of radius $1/(2m)$.

Section 4 extends the $.83486$ bound in Bellman §7
close to the original length, with the same bounded
torus tests as in (1).

We do not obtain the same inequality for $Z_t=0$.
For the proof it suffices to extend Bellman (8) to
the stated torus tests. Indeed in the Poisson rotation
argument of Bellman §9, products of fixed powers still
have $O(K)$ coordinates and Lipschitz cost $O(\Lambda)$.
The first active depth after translation still has a
private site as in §8 there. In the mean-square case
the smooth compact angular tests $g(P)$ of Bellman (15)
likewise have Lipschitz constant $\le2\pi\Lambda
\operatorname{Lip}(g)$ as torus functions. Thus (15)
follows directly by testing products of these functions
after taking out their changes, without planar inversion.
The optimizations of Bellman §§3 and 9 now give both
constants.

## 2. Expansion by prime reports

Use Bellman §5 including all fixed enlargements of the
cutoffs needed for a fixed number of translations.
More generally use any primes $p\le Y=X^{o(1)}$.
At each, the full report tests $h_p$ residue classes of
the row, identifying the class at a hit, otherwise
giving one miss symbol. This includes all hidden and
visible tests, apart from deterministic ones.
Assume
$$
               \sum_p h_p\ln p/p=o(m).
$$
Additional visible reports at primes $\le2^{o(s)}$
are arbitrary under this budget. In particular we allow
the main and additional reports of Bellman §5 with
total log cutoff $o(m)$, by Mertens. The result also
covers sparse masks in Bellman §6 with $s=o(m)$ and
this sublinear report cost. In passing to any fixed
block of starts we combine the reports used, retaining
this budget. For the visible reports in Bellman §8,
as there, use only the active times, so the earliest
relevant site stays private.

Use the independent model and the positive expansion of
[Affine Budget §4](paired-intact-affine-budget.md), now in **one** band above $m/\sqrt{\ln m}$,
at threshold $M=X^{o(1)}$ with
$\sum h_p\ln p/p=o(\ln M)$ and $\ln M\to\infty$.
Full smaller residues are given, at modulus $D_0$.
The argument by positivity there gives $o(1)$ mean absolute
approximation error. In particular independent and actual
laws on full reports agree to $o(1)$ in total variation.

The expansion lists patterns of positive hits
and their classes up to the band threshold $M$. Always include primes with $h_p=p$ among the hits. With $I$
the indicator of the prescribed hits, at all remaining
primes let $I_p$ indicate any hit and put
$$
 a_p=h_p/p,\quad u_p=(a_p-I_p)/(1-a_p),\quad
 v_p=a_p/(1-a_p),\qquad
 T=\sum_E\prod_{p\mid E}u_p,\qquad S=\sum_E\prod_{p\mid E}v_p
$$
over squarefree products $E\le M$ at these remaining
primes. Replace the pattern indicator by $I(T/S)^2$.
It equals one on the exact pattern, and its independent
mean is at most $1+o(1)$ times the exact probability by
orthogonality and Markov on the omitted products.
Every subfamily has $o(1)$ mass above the threshold,
also on actual rows by one-prime CRT and Markov.
The absolute expansion coefficient mass divided by
progression modulus is bounded by
$\prod_p(1+4h_p/p)=X^{o(1)}$ by Affine Budget §4.
As all moduli are $\le D_0 M^3=X^{o(1)}$, rounding errors
are negligible even after expanding all the patterns.

### Erasure of one private prime

Fix $0<\epsilon<1/4$ and the eligible private-site
primes of Bellman §5 in $[2^{\epsilon s},2^{(1-\epsilon)s}]$.
Restrict the table to states with a private hit there.
All primes in this interval are above the cutoffs
of the extra small tests. Remove divisors of the
stride and of differences from this site to distinct
main sites, ensuring that each retained private hit is
separate from all other main sites. At these primes
$h_q/q=o(1)$ uniformly. The cost of the restriction is $\epsilon/(1-\epsilon)+o(1)$, to be removed
at the end. Freeze the Euler products and approximate the
bounded torus factor by its
product Fejér mean at degree $R=\lceil m^3\Lambda\rceil$,
still bounded by one. The uniform error is
$O(\Lambda K\ln R/R)=o(1)$ by the first absolute moment
of the one-dimensional kernel. The coefficient sum is
at most $(2R+1)^K=X^{o(1)}$.

Expand first. Group listed candidates by erasing the least
such private hit $q$, setting its state to no hits.
For a fixed erased state let $A$ be its positive hit
product above the full residue range. The congruence
of these hits and the lower residues fixes the row
modulo $D=D_0 A$. Eligible restorations are primes not
dividing $A$, less than every remaining private hit,
subject also to $q\le M/A$, the prime interval and the
fixed exclusions in Bellman §5. There are $O(m)$ prime
divisors of $A$ and polynomially many fixed exclusions,
all negligible in reciprocal mass. Thus
$$
     \sum_{q\ {\rm eligible}}e(v/q)/q=o(1),
                            \qquad 2^s/s\ll |v|\ll 2^s,        \tag{2}
$$
by [Carry Density Lemma 1](carry-density.md#2-an-exponential-sum-over-primes)
and partial summation as there. Here
$e(v/q)$ is exactly the varying part of the frozen phase
up to an overall unit. All other factors, including
the combined torus test $f(\Theta r)$, are fixed functions
of the row since the visible reports are unchanged.

On the fixed class modulo $D$ write the positive weight's
square root at the erased state in the Fourier basis
$$
             T/S=\sum_{\lambda\in\mathcal L} c_\lambda e(\lambda r).
$$
Recall the sums defining $T,S$ above are over
squarefree products through $M$ on nonhit primes. Thus
$\mathcal L$ consists of rational frequencies modulo
one of denominator $\le M$ coprime to $D$, of cardinality
$X^{o(1)}$. Their squared coefficient norm is exactly the
independent mean of $(T/S)^2$ by orthogonality. At the
restored state we need to omit prime $q$ from the
two sums and also impose its private hit indicator $I_q^*$.
Since $u_q$ in $T$ has zero mean, dropping all root
terms containing $q$ projects $c$ exactly onto its
coordinates of denominator coprime to $q$. Write $P_q$
for this projection.
Also the new denominator $S_q$ in this expression
satisfies $1\le S/S_q\le1+h_q/(q-h_q)$ by positivity
and deleting $q$ from products. It may be replaced by
$S$ at $o(1)$ total cost by positivity and bounded total
mass. Uniformly at these primes
$$
         \|(I-P_q)c\|^2\le (h_q/(q-h_q))\|c\|^2
$$
by orthogonality since the relative cost of root terms
containing $q$ is bounded by $v_q=h_q/(q-h_q)$ in
the squared norm.

## 3. The discrepancy matrix

On the given row class let $\mathbb E'$ be normalized
averaging over its $N/D+O(1)$ rows. Write
$$
   (L_g)_{\lambda,\mu}=
      \mathbb E' g(r) f(\Theta r) e((\mu-\lambda)r),
   \qquad B_q=P_q L_{qI_q^*-1}P_q.
$$
Then $\|L_1\|_{\rm op}\le1+o(1)$ and
$\|B_q\|_{\rm op}\le2+o(1)$. Indeed rational characters
have Gram matrix $I$ up to operator error $X^{-.8+o(1)}$
by geometric summation and spacing $1/M^2$. This applies
on the $D$ progression and on the private $Dq$
subprogression using only the coprime frequencies.
There are $X^{o(1)}$ indices, their character matrix
has normalized operator norm at most $1+o(1)$ on each
side of the bounded multiplication by $f$, and the
private progression has relative mass $(1+o(1))/q$.

The contribution before multiplying by the outer class
probability is therefore, up to a fixed bounded factor,
$$
        \sum_q \frac{e(v/q)}q
                 c^* ( B_q+P_q L_1 P_q ) c .
$$
The $L_1$ term costs $o(\|c\|^2)$ by removing the two
projections as above and using (2).
It remains to prove
$$
               \left\|\sum_q\frac{e(v/q)}q B_q\right\|_{\rm op}
                    =o(1).                                    \tag{3}
$$
Indeed summing $\|c\|^2$ with outer class probabilities
gives at most $1+o(1)$ by the mean of the positive expansion
in the independent model.

### Proof of (3)

Zero each entry of $B_q$ unless for a Fourier mode
$k$ of $f$ and some $1\le a<q$ one has
$$
    \|D(\mu-\lambda+k\cdot\Theta+a/q)\|\le X^{-.5}.
$$
The discarded part has exponentially small operator
norm by the geometric estimate since $qI_q^*-1$ has
only nonzero modes modulo $q$ and the dimension, $q$
and total Fourier costs are $X^{o(1)}$. Denote the
retained matrices by $M_q$ and the corresponding sum by
$M_0$, so $\|M_q\|_{\rm op}\le3$.
Take $n=\lfloor\ln X/(100s)\rfloor\to\infty$.
Expand $\operatorname{Tr}((M_0M_0^*)^n)$ as a sum over
ordered tuples of $2n$ eligible primes with product weights
$\prod 1/q_i$ and unit factors. Each tuple's trace has
modulus $\le X^{o(1)}3^{2n}$. For a nonzero trace there
is a closed path through the retained entries, and the
frequency differences on that path telescope. Hence
$$
     \left\|D k\cdot\Theta+\sum_{j\le2n} D a_j/q_j\right\|
                            \le2n X^{-.5}
$$
for some $0<|a_j|<q_j$ and vector of size $\le2nR$
in $O(K)$ coordinates, $R=\lceil m^3\Lambda\rceil$.
Only $X^{o(1)}$ such vectors exist. At each vector
the rational sum modulo one is unique by spacing
since its denominator is at most $2^{2ns}<X^{.02}$.
Every singleton prime in the tuple must divide this
denominator, since $(D,q_j)=1$.

If there are $\ge n$ singleton entries, specify any
$n$ of them and use that their combined reciprocal
sum per position is $O(m2^{-\epsilon s})$ for the
fixed denominator. Otherwise at least $n/2$ draws
are repetitions of an earlier draw, again costing at
most $2n\,2^{-\epsilon s}$ each in reciprocal weight
given the past. Each other position costs
$O_\epsilon(1)$ by Mertens and each choice of
positions costs at most $2^{2n}$. Consequently
the trace is bounded by
$$
             X^{o(1)} C_\epsilon^{2n}
                   (m 2^{-\epsilon s})^{n/2}.
$$
Since $\|M_0\|_{\rm op}^{2n}$ is bounded by this trace and $ns\gg m$, its $2n$th root tends to zero.
This proves (3). Letting $\epsilon$ tend to zero proves
the torus version of Bellman (8), completing §1.

## 4. At logarithmic distance from the original cutoff

Bellman (11) still holds averaged over starts with the
tests in (1) chosen separately at each start $t$, taking $s\ge c\log_2m$, fixed $c>1$, $s=o(m)$
and common remote cutoff $d=m-s$. Each test can use an
arbitrary common prime report budget $o(m)$ as in §2
through $Y\le 2^{(1/c+o(1))s}$, including the omission
activation reports through $m e^{2\sqrt{\ln m}}$. Thus
$c=1.179$ gives $<.83486$ uniformly against these bounded
tests. The common eight-column ordinary scan of Bellman §7
likewise admits the torus test on the scan variable at
$c=\sqrt{1.179}$, where the same test and report are used
throughout the scan (with adaptive choices from the report).

To prove this absorb reference rotations and witness
alignments into the tests, taking a fixed-length block
as in Bellman §7. Use the random rotations of Bellman §9
with conditional moments the integer powers of the
tests. Add to each entering increment of that proof the
next such rotation angle minus twice the current one.
In the joint Fourier moments of the increments, testing
also the entire mark pattern, this inserts only bounded
torus factors from the combined reports, with at most
a fixed multiple of the dimension and Lipschitz cost.
Here a mark is as there, meaning that one of the four
entering sites has a hit at
$2^{as}<q\le 2^{a's}$ for fixed $1/c<a<a'<1$
outside the prescribed stride and difference exclusions.
There are only $O(m)$ such exclusions in a fixed block.

Each Fourier coefficient nonzero at a marked increment
is $o(1)$. Apply §§2–3 at that increment, erasing its least
marking hit and splitting into the four possible sites.
All restorations at the given site preserve the pattern,
and the probe reports use no prime in this range.
No initial miss discard is needed. The log budget remains
$o(m)$ and the trigger law remains that of Bellman §7.
The trace argument uses the same singleton denominator
bound, now with $m2^{-as}$ instead of $m2^{-\epsilon s}$.
It works since even $m2^{-as}$ is exponentially
small in $s$, enough for the trace bound, and the
restoration cost of exclusions stays negligible.
The resulting conditional law is exactly that required
by Bellman §7. Maximizing over the initial angle and
applying that proof gives $\mathcal C(c^{-4})+o(1)$.

For the common eight-column cutoff at fixed row, partition
the ordinary scan into long blocks of length
$\lfloor X^{.8}\rfloor$ as in Bellman §7. On each such block
apply the same proof with stride one and row variable
replaced by the scan variable, including all eight sites
per increment and shifting the report tests accordingly.
A short block of consecutive starts for the Bellman
maximization is averaged by sliding its anchor throughout
the long block with negligible boundary cost. Reference
terms now move in the same way as remote terms. This
gives $\mathcal C(c^{-8})+o(1)$ as there.
