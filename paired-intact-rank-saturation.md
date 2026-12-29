# Fourier and singular energies as the rank reaches the row count

At a cut about a constant times $\sqrt m$ slots before the
end, the Gaussian transition in log rank reaches the number
of rows. The remaining Fourier energies, after removing a
part on $o(N)$ coordinates, have an exponential distribution.
The corresponding remaining squared singular values are
asymptotically equal. These two laws give distinct tests
of the original intact comparison at frequency one.

The formulas below hold on almost every start for the
prescribed suffix with or without the true omission.
Under exact agreement they are necessary for the genuine
earlier prefix. We have no proof that the actual prefixes
depart from these predictions.

## 1. The two profiles and the intact comparison

Use [Gaussian Ranks §§1–2](paired-intact-gaussian-ranks.md).
In particular $N=\lfloor X^{.8}\rfloor$, $M=\lfloor N/m\rfloor$,
$N\le r<2N$, $x=t+2hr$ and
$$
 \begin{aligned}
       A_i&=D_L(x)-D_m(t+ih),\qquad
       Y_i=D_\infty(x)-D_\infty(t+ih),\qquad O_i=A_i-Y_i,\\
       F&=e(A_i-E-Z),\qquad
       W=e(O_i-E-Z),\qquad W'=e(-E-Z).
 \end{aligned}
$$
Keep the legal step and strict gap, both references and
the original odd pairing. Take the early and late terms
$E,Z$ of Gaussian Ranks §2 with its range I growth
conditions, replacing the upper bound there on $R$ by
$$
   R_*=\ln N+o(\ln X),\qquad
   R=4\sum_l d_l,\quad R_*=4\sum_l(d_l-\ln P),\qquad
   v^2=\sum_l(d_l^2-(\ln P)^2).
$$

Here $d_l=\ln(X2^{-j_l})$ for the distinct late labels.
The main example is a complete suffix $Z=D_L(x)-D_{j_0}(x)$
and $E=0$. Choosing $j_0$ nearest to
$$
         \log_2(X/P)-\sqrt{(\ln N)/(8\ln2)}
$$
gives $R_*=\ln N+o(v)$ by the progression sum in
Gaussian Ranks §2. The corresponding $F$ uses exactly
the uninterrupted prefix and a constant reference rotation.

Write
$$
  Z_0(K)=\Phi((\ln K-R_*)/(2v)),\quad q=1-Z_0(N),\qquad
  G_0(a)=a(1-\ln a)\quad (0<a\le1).
$$
Use zero at argument zero. In particular $Z_0(N)$ here
retains the actual Gaussian value before adding the last
portion of the spectrum.

Take any $H=\lfloor X^{.81}\rfloor$ consecutive starts on
a progression $t_s=t_0+2hs$, $0\le s<H$, in the scan.
Prescribe $E,Z$ on this progression, including addresses
and coefficients. The same statements allow the longer
early blocks of Gaussian Ranks §7 on its residue classes.

**Theorem.** At all but $o(H)$ starts, uniformly in
$1\le K\le N$,
$$
  \boxed{\begin{aligned}
       \mathcal L_K(W)^2 &=Z_0(K)+qG_0(K/N)+o(1),\\
       s_K(W)^2          &=Z_0(K)+q\min(1,K/M)+o(1).
  \end{aligned}}                                                \tag{1}
$$
Both laws hold also for $W'$. The formula for $s_K$ extends
to the larger range $.7999\ln X\le R\le .80002\ln X$
by §6. In particular, there it gives
$s_K(W)^2=\min(1,K/M)+o(1)$ when $(R_*-\ln N)/v\to+\infty$.

The exceptional fraction and all errors are uniform in
the prescribed words with uniform growth conditions.
One may include a fixed number of words simultaneously.
Over any interval of physical starts of length $\gg X^{.96}$
group by stride $2h$ and discard at most $2hH=
X^{.81+.1/\ln2+o(1)}$ remaining endpoints. Thus (1)
holds also on all but a vanishing fraction of that interval,
with words prescribed separately on each full progression.

### Application to the intact pairing

At $R_*=\ln N+o(v)$ the top half of the Fourier list carries
$3/4+(\ln2)/4+o(1)$ of the mass, while the top half of the
$M$ singular values carries $3/4+o(1)$. For the genuine
earlier prefix these are simultaneous necessities under
exact agreement. Both tests can be used unconditionally
by comparing the spectra of $F$ to (1).

More precisely use any fixed finite partition of the ranks
as in Gaussian Ranks §1. Use either right side of (1) without
the $o(1)$ for the comparison CDF, taking its increments
$B_j^*$ and the matching observed increments $A_j^*$ of
the squared norms of $F$. Both profiles are nondecreasing
and equal one at $N$. Then on the good starts,
$$
    |\mathbb E_r e(Y_i)|\le U+o(1),\quad
    g_i\ge\rho-U-o(1),\qquad U=\sum_j\sqrt{A_j^* B_j^*}.
$$
Indeed the two comparisons use $W$ and $W'$ respectively.
The deficit $1-U^2$ may thus be included in the maximum
in [Gaussian Ranks (3)](paired-intact-gaussian-ranks.md)
using the full scan. The exceptional starts cost $o(1)$ in
the normalized taper average, since the taper is bounded
and has a plateau of length $\gg X$. Partition choices can
depend on the individual start.

For example fix $R/\ln X\to\lambda$ in $(.8,.80002)$ on
complete suffixes. For any $K=o(M)$, a prefix carrying at
least $.31$ of its singular energy through rank $K$ then
gives $g_i\ge\rho-\sqrt{.69}-o(1)>.004$ for both references
at such a good start. This does not give a lower bound for
the actual prefix energy.

## 2. Local moments of rational frequencies

Let
$\mathcal F$ be any set of distinct reduced fractions
$\theta=b/D\bmod1$ with
$$
                     \sqrt N\le D\le\sqrt N X^{o(1)}.
$$
Let $J=X^{o(1)}$, $J\ge1$, and allow an arbitrary real
$\beta$. For $n\bmod N$ let
$$
            \mathcal F_n=\{\theta\in\mathcal F:
                          \|\theta+\beta-n/N\|\le J/N\}.
$$
Write
$$
           Y_n(s)=\sum_{\theta\in\mathcal F_n}
                        a_{\theta,n} e(s\theta)
$$
for arbitrary coefficients of modulus at most $X^{o(1)}$.
In computing any fixed joint moment
$$
            \mathbb E_{s,n,n'}
                        |Y_n(s)|^{2a}|Y_{n'}(s)|^{2b}             \tag{2}
$$
with nonnegative integers $a,b$, one can keep just the
terms where **within each bin separately** the multiset
of positive frequencies equals the multiset of negative ones,
at cost $o(1)$. Here $s$ is uniform on the $H$ shifts, $n,n'$
independent uniform bins, and an additional weight of absolute
value at most one depending on the bins alone is allowed.

### Proof of the moment rule

By spacing each bin has $X^{o(1)}$ terms. The tuples
with total signed sum at distance at least $X^{-.805}$
from an integer cost $O(X^{-.005+o(1)})$ by geometric
summation. For the remaining tuples, assume by symmetry
there is a nontrivial relation in the first bin, meaning
that the two multisets there differ. Fix the second bin
and its tuple. Denote by $\lambda$ its signed sum with
all its fractions lifted to the same interval of length
$2J/N$ about that bin center minus $\beta$. In particular
$|\lambda|=O_b(J/N)$. Lift the first bin in the same way,
taking $0\le\beta<1$. Its required relation is now
$$
          \left|\lambda+\sum_{i=1}^{2a}\epsilon_i\theta_i\right|
                     < X^{-.805},\qquad \sum_i\epsilon_i=0,
                                                                  \tag{3}
$$
as an ordinary real inequality.

Choose any two distinct entries as $\theta_1,\theta_2$,
reordering the signs as well. With $\theta_i=b_i/D_i$
write $\delta=b_1D_2-b_2D_1$ and
$$
          (b_i,D_i)=\frac{u_i(b_1,D_1)+v_i(b_2,D_2)}{\delta}.
$$
All determinants $\delta,u_i,v_i$ are integers of magnitude
$X^{o(1)}$, and $\delta\ne0$. Put $x=D_2/D_1$. Then
$$
         \frac{\theta_i-\theta_1}{\theta_2-\theta_1}
                   =\frac{v_i x}{u_i+v_i x},\qquad
         \sum_i\epsilon_i\frac{v_i x}{u_i+v_i x}
                   =\frac{P(x)}{Q(x)},
         \quad Q(x)=\prod_i(u_i+v_i x).
$$

The polynomials have integer coefficients of size $X^{o(1)}$
and bounded degree. The rational function $P/Q$ is nonzero.
Indeed every term with $u_i v_i\ne0$ has a simple pole at
$-u_i/v_i$, and equal poles correspond to equal fractions
with equal rational functions. Vanishing would force equal
positive and negative multiplicities at each such fraction.
Then the remaining terms at $\theta_2$ (constant one)
must cancel, and so must those at $\theta_1$ (constant
zero) by balance of signs. This contradicts the choice
of the first bin tuple. Also $P/Q$ is bounded at infinity,
so $P$ and $xQ$ are linearly independent polynomials.

Fix all determinants and $D_1$. Since
$\theta_2-\theta_1=-\delta/(D_1^2 x)$, (3) implies
$$
             |P(x)-c xQ(x)|\le X^{-.005+o(1)},\qquad
                      c=\lambda D_1^2/\delta.
$$
Here $x=X^{o(1)}$ and all $|u_i+v_i x|\le X^{o(1)}$.
Some coefficient of $P-c xQ$ has modulus at least
$X^{-o(1)}$ uniformly in real $c$, by a nonzero integer
minor between the coefficient vectors of $P,xQ$.
Thus all possible $x$ lie in a bounded number of
intervals of length $O(X^{-\eta_a})$ for some
$\eta_a>0$. Explicitly, for degree bound $r=2a+1$
take $\eta_a=.002/r$. If there were $r+1$ points
pairwise separated by at least $X^{-\eta_a}$,
Lagrange interpolation on these points would bound every
coefficient by $X^{-.005+r\eta_a+o(1)}$, a contradiction.
A maximal separated set gives the claimed cover.

There are $X^{o(1)}$ determinant choices,
$\sqrt N X^{o(1)}$ choices for $D_1$ and now only
$\sqrt N X^{-\eta_a+o(1)}$ choices for $D_2$.
The numerator pair then has $O(\gcd(D_1,D_2))=X^{o(1)}$
possibilities in the lifted range since the gcd divides
$\delta$. Every other entry is determined and only $O(J)$
bins are possible. Hence for each fixed second bin tuple
there are at most $N X^{-\eta_a+o(1)}$ nontrivial near
tuples including the first bin choice. Averaging and
bounding all coefficients absolutely proves the rule
for (2). The proof includes a single bin by taking $b=0$.

## 3. The low and high denominators

Fix one progression. Throughout §3 we can allow
$.7999\ln X\le R\le.80002\ln X$ with the same other
conditions. Approximate the suffix, including any remote
omission multiplier, on **one** longer list with arguments
$t_0+2hu$ for $N\le u<2N+H$. Ignore the reference rotation
and early twist for now. For $u=s+r$ this gives the actual
arguments of the trial at $t_s$.

Apply [Prefix Spectrum §§3–6](paired-intact-prefix-spectrum.md)
on the enlarged interval of length $H+N$. The freezing
error tends to zero since $d=\max_l d_l=o(m)$ and
$$
                   e^d(H+N)h/X=X^{-.19+.1/\ln2+o(1)} .
$$
The omission truncation and hit estimates there apply
unchanged, since the stride is the same, the inputs remain
in $[X,5X]$ and CRT rounding errors only decrease.
The model statement [Gaussian Ranks (5)](paired-intact-gaussian-ranks.md)
applies, with center $R_*/2$ and scale $v$ for the logarithm
of the denominator. For the norm transfer in Prefix
Spectrum take $a=R/(4\ln X)$ and $\delta=.000005$.
Then $4a+4\delta<.81$ with fixed slack. In particular the
denominators through $X^{2a+\delta}$ give a polynomial
approximating the frozen unit to $o(1)$ normalized $L^2$
error on the enlarged interval, and
$$
                     X^{2a+\delta}\le\sqrt N X^{.00002}.
$$
Their squared coefficient sums on any denominator interval
agree with its model mass up to $o(1)$.

Choose
$$
             B+(k+1) B^2=o(w_0),\quad
             w_0=o(w),\quad w=o(v).
$$
This is possible since $k=O(\sqrt m)$ and
$v\gg m^{3/4}$ by Cauchy on $\sum_l d_l\asymp m$.
Keep only supports $D$ with $\omega(D) B\le w_0$, where
$\omega(D)$ counts prime factors. This costs $o(1)$
in model mass by $\mathbb E\omega(D)=O(kB+1)$ from
Prefix Spectrum (10) and Markov. When $R_*=\ln N+o(\ln X)$
keep only $\ln D\le\tfrac12\ln N+W_0$, where
$W_0=o(\ln X)$ tends to infinity sufficiently fast that
$v+|R_*-\ln N|=o(W_0)$. This again costs $o(1)$.
In the larger range used for §6 skip this last cut.

In both cases remove the middle denominators
$\sqrt N e^{-w}<D<\sqrt N e^{w}$ at cost $o(1)$
by the Gaussian model law. Keep all primitive numerators
of each retained denominator. Distinct fractions have
spacing at least $1/(N X^{.00004})$. Thus the squared
norm on the enlarged interval of any discarded portion
above equals its model mass up to $o(1)$ by the Gram
bound of Gaussian Ranks §6 at length $H+N$.
Counting multiplicities shows the total error still has
mean squared norm $o(1)$ averaged over the $H$ windows
$u=s+r$. Reinsert the reference rotation and common
early twist at each start. This costs only $o(1)$ more
in norm by Gaussian Ranks §2 or §7 applied to the actual
unit before twisting.

Up to an overall rotation at each
start the short row approximant is now
$$
       \sum_\theta c_\theta e(s\theta)e((\theta+\beta)r),
                \quad |c_\theta|\le e^{O(w_0)}/D ,
$$
where $\theta=b/D$ runs over the retained reduced fractions,
with the common real twist $\beta$ from the early block,
independent of $s$ since the fixed small prime data are the
same on a progression of stride $2h$. The approximation
error on the short windows has mean squared norm $o(1)$
over $s$. The low part $D\le\sqrt N e^{-w}$ has squared
coefficient sum $Z_0(N)+o(1)$ and the high part $D\ge\sqrt N
e^w$ has sum $q+o(1)$, by the Gaussian support law.

The largest $K$ squared discrete Fourier coordinates of
the low part sum to $Z_0(K)+o(1)$ uniformly. This follows
from Gaussian Ranks §6 with thresholds
$\tfrac12\ln K\pm2w$ for $K\le N e^{-20w}$, since both are
below the removed interval and the low denominators
give spacing at least $e^{2w}/N$. Thus their exponential
Gram bound holds even on every short window. Extend to all
ranks by monotonicity and the total norm since $w=o(v)$.
Moreover the low part can be
truncated to $o(N)$ coordinates at cost $o(1)$ in norm by
this assertion at $K=\lfloor N e^{-20w}\rfloor$.

### Uniformity of the diagonal weights

On the high part define
$$
     a_{\theta,n}=\sqrt N c_\theta K_N(\theta+\beta-n/N),
       \quad K_N(y)=\mathbb E_r e(yr),\qquad
     M_n=\sum_{\theta\ {\rm high}} |a_{\theta,n}|^2 .
$$
Then
$$
       \max_{\theta,n}|a_{\theta,n}|\le e^{-w+O(w_0)},\qquad
       \mathbb E_n |M_n-q|^2=o(1).                               \tag{4}
$$
For the second assertion use Ramanujan sums on the weights
$M_n/N$ (their total is $q+o(1)$). We use only the
centered hit expansion at each retained denominator and
the original $N$-row kernels.

For $0<l<N$ the transform of the squared kernel is the
convex combination with weights $1-l/N,l/N$ of the
phases of $\theta+\beta$ at $z=l,l-N$ respectively.
For each such $z$ it suffices to bound
$\sum_{\theta\ {\rm high}} |c_\theta|^2 e(z\theta)$.
At reduced numerators $b$ the centered hit expansion gives
$$
           c_{b/D}=D^{-1}\sum_{c\bmod D}
                         \gamma_D(c)e(-bc/D),\qquad
           \sum_c|\gamma_D(c)|\le e^{O(w_0)}.
$$
Here at each prime dividing $D$, a contributing class
$c$ fixes a hit $2hc+y_l\equiv0\bmod p$ at a physical
label $y_l=t_0+u_l h+v_lG+j_l$, including possible
omission labels. This is Prefix Spectrum §6 using
$\omega(D)B\le w_0$.

After expanding the square, summation over $b$ gives
a Ramanujan sum bounded by $\gcd(D,z-c+c')$. This gcd
is a squarefree divisor of
$$
                \prod_{l,l'} |2hz+y_l-y_{l'}|.
$$
No factor vanishes, since a gap term contradicts legality
of the step prime and without one the label difference
has magnitude less than $2h$. The product has logarithm
$m^{O(1)}$, hence at most $e^{O(w_0)}$ squarefree divisors
built from at most $w_0/B$ primes. In a dyad $A\le D<2A$
each possible gcd $g$ costs at most $g\lfloor2A/g\rfloor$
on summing over $D$. Consequently the total bound over
all high denominators is
$$
                   \ll N^{-1/2}\exp(-w+O(w_0)).
$$
Parseval on the grid proves (4).

## 4. The empirical law and the top ranks

Use the high fractions in §2, truncating each bin to
$\mathcal F_n$ with $J=e^{w/4}$. Thus $Y_n(s)$ there is
the truncated high Fourier coordinate multiplied by
$\sqrt N$. The truncation costs $o(1)$ in mean square
averaged over both $s$ and $n$. Indeed for each $\theta$
the sum of squared kernels at the discarded bins is $O(1/J)$
by the geometric bound. Hence the omitted diagonal weights
have mean $O(1/J)$. At each $n$ the Gram bound over $s$
of length $H$ bounds the mean square of the discarded terms
by $1+o(1)$ times their omitted diagonal sum.
By (4) there is a set of good bins of relative
size $1-o(1)$ on which uniformly
$$
               \sum_{\theta\in\mathcal F_n}|a_{\theta,n}|^2
                              =q+o(1).
$$
The truncated high energy of the bad bins has expectation
$o(1)$ over $s$ by the single-bin moment rule with their
indicator as weight and Cauchy applied to (4). Set $Y_n(s)=0$
on those bins.

In a good bin the contribution of the matched multisets
of order $a$ in (2) is $a!q^a+o(1)$ uniformly. Indeed tuples
with repeated frequencies cost $o(1)$ by the maximum in
(4) and the bounded diagonal sum, and for distinct entries
there are exactly $a!$ permutations. Thus (2) equals
$a!b! q^{a+b}+o(1)$. In particular, for each fixed
positive integer $a$,
$$
        \mathbb E_n |Y_n(s)|^{2a}
                     = a! q^a+o_{\Pr_s}(1)                       \tag{5}
$$
by its first and second moments over $s$.

To see the consequence for ranks, take any subsequence
along which $q\to q_\infty$. Outside $o(H)$ shifts the
moment bounds hold to vanishing error simultaneously up to
an order tending to infinity sufficiently slowly by (5).
Along any sequence of such shifts, the empirical law of
$|Y_n(s)|^2$ converges weakly to that of $q_\infty E$ for
$E$ a standard mean-one exponential variable. Indeed the
moment bounds give tightness and convergence of moments
on any weakly convergent subsequence by uniform
integrability. The moments determine this law since the
exponential moment series converges near zero.
In particular the first moments are uniformly integrable.

It follows that the largest $K$ of these energies divided
by $N$ sum to $qG_0(K/N)+o(1)$ uniformly. For a fixed
fraction $0<\alpha<1$ and $q_\infty>0$ use the limiting
tail above $-q_\infty\ln\alpha$, of mean contribution
$q_\infty\alpha(1-\ln\alpha)$, bracketing the threshold
by nearby levels. At zero and one use uniform integrability
and total mass. If $q_\infty=0$ the total mass vanishes.
Monotonicity and continuity then give uniformity.
This conclusion for arbitrary subsequences proves the same
formula outside $o(H)$ shifts. All $o(1)$ mean square
errors above may be removed outside a further $o(H)$ shifts,
since a vanishing norm error changes the top-$K$ norms
uniformly by $o(1)$.

In particular the high part carries negligible energy on
any $o(N)$ coordinates. Remove its overlap with the retained
low part of §3, giving disjoint coordinates. For the
upper bound in (1) add their two separate top-$K$ estimates.
For the lower bound first use the low top-$K$ estimate
alone when $K/N\to0$. When $K/N$ tends to a positive limit
keep all retained low coordinates and spend the remaining
$K-o(N)$ on the high part, at cost $o(1)$ by continuity
of $G_0$. This proves the matching lower bound along every
sequence of ranks, and hence the Fourier assertion of (1).

## 5. A flat portion of the singular spectrum

Under the same hypotheses, on the same set of typical
starts after removing a further $o(H)$ shifts, with
$M=\lfloor N/m\rfloor$ we have
$$
     \boxed{\displaystyle
        s_K(W)^2=Z_0(K)+q\min(1,K/M)+o(1)
                 \quad\text{uniformly for }1\le K\le N.}          \tag{6}
$$
Thus the limiting high energy above the transition contributes
linearly in rank to the singular profile, and by (1) contributes
the larger quantity $qG_0(K/N)$ to the Fourier profile at the
same fraction of the respective dimensions. The profile remains
a necessary condition on the genuine earlier prefix under exact
agreement.

### Covariance at nearby bins

Use here all the bins in §4 before dropping bad bins,
with the same truncation to $\mathcal F_n$, and set
$$
        T_n(s)=|Y_n(s)|^2,\qquad
        M'_n=\sum_{\theta\in\mathcal F_n}|a_{\theta,n}|^2.
$$
We have
$$
   \mathbb E_{n,s}T_n(s)^2=O(1),\qquad
   \mathbb E_{n,s}(T_n(s)-q)(T_{n+l}(s)-q)=o(1)
                      \quad(0<|l|\le m^2).                      \tag{7}
$$
The first estimate follows directly from the one-bin moment
rule and (4), since paired quadruples cost at most $2(M'_n)^2$.
Also $\mathbb E_n|M'_n-q|^2=o(1)$ since the discarded nonnegative
quantity $M_n-M'_n$ is bounded by $M_n$, has vanishing mean
and hence vanishing second moment by (4).

For the second estimate both bins are in a single interval
of radius $2J/N$ since $m^2=o(J)$. The one-bin moment
argument applies to the mixed product: it bounds absolutely
all unmatched terms in the expansion after summing in $s$,
allowing any coefficient choices in each factor with the
same size bound. With
$$
        C'_{n,l}=\sum_{\theta\in\mathcal F_n\cap\mathcal F_{n+l}}
                  a_{\theta,n}\overline{a_{\theta,n+l}},
$$
the pairings give
$$
        \mathbb E_{n,s} T_n(s) T_{n+l}(s)
            =\mathbb E_n(M'_n M'_{n+l}+|C'_{n,l}|^2)+o(1).
$$
The overcount from a fully repeated entry costs $o(1)$
by the maximum in (4) and the bound on mean $M_n$.

Let $C_{n,l}$ be the same sum over all high fractions.
Then $\mathbb E_n|C_{n,l}|^2=o(1)$ uniformly in nonzero
$l\bmod N$. Indeed repeat the proof of (4) with the two
kernels at $n,n+l$ instead of equal ones. The zero Fourier
mode in $n$ vanishes because the kernels are orthogonal
translates for $l\ne0$. For a mode $0<j<N$ their product
again gives a linear combination of $e(j(\theta+\beta))$
and $e((j-N)(\theta+\beta))$ with coefficients of total
absolute value at most one. This follows by expanding both
geometric means: the two row indices must differ by $j$
or $j-N$, and the extra phase from $l$ has modulus one.
Thus the same Ramanujan bound gives the result.

Finally the squared difference $|C_{n,l}-C'_{n,l}|^2$
is at most twice the sum of
$(M_n-M'_n)M_{n+l}$ and $M_n(M_{n+l}-M'_{n+l})$ by Cauchy,
so has mean $o(1)$. This proves (7).

### Cyclic extension and Gram matrix

Extend any row vector $f$ periodically to define the
$M$ by $N$ matrix
$$
             \mathcal C(f)_{u,z}=f(N+u+z)/\sqrt{MN},
                  \qquad 0\le u<M,\quad0\le z<N.
$$
The map is isometric from row $L^2$ to Frobenius norm.
For the original unit this differs from the normalized
Hankel matrix padded with zero columns by $O(\sqrt{M/N})$
in Frobenius norm, by counting the added entries and changing
the normalization. Thus we can work in this cyclic model,
where the row approximation errors apply directly.

For each shift let $B_s=\mathcal C(f_s)$ where the
discrete row Fourier vector of $f_s$ is $Y_n(s)/\sqrt N$.
Then
$$
   \frac1M\|M B_s B_s^*-q I_M\|_F^2
    =\mathbb E_{l\bmod N}
        \frac1M\left|\sum_{u=0}^{M-1}e(ul/N)\right|^2
                  \mathbb E_n (T_n(s)-q)(T_{n+l}(s)-q).
$$
Indeed by Fourier orthogonality the $(u,u')$ entry of
the matrix inside the norm is
$\mathbb E_n(T_n(s)-q)e((u-u')n/N)$.

The weights in $l$ have total mass one, mass $M/N=o(1)$
at zero, and mass $O(N/(Mm^2))=o(1)$ at circular
distances greater than $m^2$ by geometric summation.
After averaging over $s$ the correlations are uniformly
$O(1)$ by Cauchy and $o(1)$ at the other indices by (7).
Hence the displayed nonnegative quantity is $o(1)$
for all but $o(H)$ shifts. By Cauchy this gives
$$
       \sum_{j=1}^M|\sigma_j(B_s)^2-q/M|=o(1)
$$
at these shifts, where $\sigma_j$ denotes the ordered
singular values. This proves the claimed linear high profile.

### Combining the two spectra

The low part has top-$K$ squared singular norm
$Z_0(K)+o(1)$ also in the cyclic model. The proof of
Gaussian Ranks §6 applies as in §3 here. Each rank-$K$ unit
Frobenius test projects to a row test of norm at most one
and discrete Fourier $\ell^1$ cost $\le \sqrt{NK/M}$.
Indeed the adjoint applied to a unit rank-one matrix
has Fourier coefficients given, up to conjugation, by
the product of the transforms of its two singular vectors
divided by $\sqrt{MN}$, using unnormalized transforms of
length $N$ and zero extension on the shorter side. Apply
Cauchy and Parseval, and then sum the rank-one costs.
For the lower bound truncate the low-denominator portion
to $K$ discrete frequencies exactly as in the Fourier
argument, since a discrete exponential gives cyclic rank
one. Extend beyond $N e^{-20w}$ by monotonicity as before.
At $L_0=\lfloor N e^{-20w}\rfloor=o(M)$ all the low
energy is captured up to $o(1)$, so we may further replace
this matrix by one of rank at most $L_0$.

Project $B_s$ on the left and right onto the orthogonal
complements of the column and row spaces of the retained low
matrix. This costs $o(1)$ in Frobenius norm by the high
profile at rank $L_0=o(M)$. Now the two matrices have
orthogonal column and row spaces, so their singular lists
combine by disjoint union. The same two cases as at the end
of §4, now with $K/M$ and the linear profile, establish (6).

## 6. A fixed power beyond saturation for the singular profile

To prove (6) in the larger range
$$
             .7999\ln X\le R\le .80002\ln X
$$
the only additional estimate needed is the one-bin moment
rule at orders two and four in (7). The high denominators
in §3 now satisfy
$$
                \sqrt N\le D\le\sqrt N X^\gamma,
                              \qquad \gamma=.00002.
$$
Take $J=e^{w/4}=X^{o(1)}$ as before. Both bins of (7)
fit in a single interval of radius $2J/N$. There are
$O(J X^{2\gamma})$ fractions per such interval by spacing.
The normalized coefficients are at most $X^{o(1)}$.
For the second moment, distinct frequencies have spacing
at least $1/(NX^{2\gamma})$, so averaging the unmatched
terms over $s$ costs $O(X^{-.01+6\gamma+o(1)})=o(1)$.

For the fourth moment, the terms with signed sum at
distance at least $X^{-.805}$ from an integer cost
$O(X^{-.005+8\gamma+o(1)})=o(1)$ by geometric summation.
For the other terms, lift all four fractions to the
common interval about the bin center minus $\beta$.
Reorder within and between the sides of
$\theta_1+\theta_2-\theta_3-\theta_4$ if necessary.
For a nontrivial pairing we can take $\theta_1\ne\theta_2$
on the same side. Indeed if both sides are constant the
near-relation forces equality by spacing.

Use the determinants $\delta,u_3,v_3,u_4,v_4$ of §2,
all in absolute value at most $L'=4JX^{2\gamma}$.
For $x=D_2/D_1$ divide the near-relation by
$|\theta_2-\theta_1|\ge1/(NX^{2\gamma})$ and clear
the denominators $|u_j+v_j x|=|\delta|D_j/D_1\le L' X^\gamma$
for $j=3,4$. This gives
$$
     |u_3u_4-v_3v_4 x^2|
          \le X^{-.005+4\gamma}(L')^2 < X^{-.004}.
$$
If both products vanish, one fraction equals $\theta_1$
and the other $\theta_2$ since neither pair $(u_j,v_j)$
vanishes. The pairing is then trivial. Otherwise the
admissible $x>0$ lie in an interval of length $O(X^{-.002})$
using integer coefficients, with no solutions if $v_3v_4=0$.

For each of $O((L')^5)$ determinant choices this leaves
$O(N X^{2\gamma-.002})$ denominator pairs $(D_1,D_2)$.
As in §2 the equation for $\delta$ allows
$O(\gcd(D_1,D_2))=O(L')$ numerator pairs. The third and
fourth fractions are determined, with at most $O(J)$ possible
bins. Thus averaging over $n$ the remaining unmatched terms
cost
$$
            \ll X^{o(1)}(L')^6 J X^{2\gamma-.002}
                    =o(1)
$$
since $14\gamma<.002$. This proves (7) and the rest of
§5 applies unchanged. The upper endpoint here is a range
of validity of the estimates. No sharp endpoint is claimed.
