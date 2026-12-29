# The column profile in the Wiener norm

The Wiener norm of a true omission can be estimated uniformly
to bounded error in the exponent $\mathcal W$ of
[Wiener §1](paired-intact-wiener.md#1-statement-and-intact-consequences).
The relevant quantity is the mean absolute value of a short
trigonometric polynomial in each column. Using the largest
individual coefficient instead can lose information when many
of the first coefficients have comparable sizes.

Keep the legal trial, odd pairing, $m,B,b,P,N,u,j,Y$, $a_j$,
$w_J$ and $\mathcal W=B\log_N\|\cdot\|_A$ of Wiener §1. Let
$J$ be any positive integer or infinity. We use
$w=w_J^\nu$ for any fixed nonzero integer $\nu$. Use the
model of [Wiener §2](paired-intact-wiener.md#2-the-model-and-a-bound-for-all-numerators-at-one-denominator),
with signed radian coefficients
$$
 \begin{aligned}
 n_\alpha(r)&=t+2hr+dh+vG+j+l,\qquad \alpha=(d,v,l),\\
 c_\alpha(r)&=2\pi\nu(-1)^{d+v}2^{-j-l} n_\alpha(r)
             \prod_{\substack{p\mid 2h\\ p\mid n_\alpha(N)}}(1-1/p).
 \end{aligned}
$$
Use $d,v\in\{0,1\}$ and $1\le l\le\min(J,3m)$. For the shorter
length $L_*=\lceil100B\rceil$ put
$$
 \begin{aligned}
  A=A_J(t;\nu)&=\max_{d,v}
      \int_0^1\left|\sum_{l\le\min(J,L_*)}c_{d,v,l}(N)e(lx)\right|dx,\\
  T&=C\sum_\alpha |c_\alpha(N)|,\qquad R=\sqrt B,\quad
  L_0=\ln N,\quad K=\lfloor L_0/\ln P\rfloor,
 \end{aligned}
$$
for a sufficiently large fixed $C$. Here $T$ is only a coefficient
bound.

**Theorem.** Uniformly in every trial and $J$,
$$
 \boxed{\displaystyle
     \mathcal W(w_J^\nu)=\ln(A/m)+\ln R+O_{u,\nu}(1).}           \tag{1}
$$

In particular the error $\ln\min(J,1+\delta)$ of Wiener (1)
can be replaced on both sides by the same explicit correction
$\ln(A/(Ye^{-\delta}))$ up to bounded error, since
$\ln(Y/m)=uR+O(1)$. This is also a necessary estimate on the
intact lists in case of exact agreement. Indeed
$a_j(t,r)=w_\infty(t,r)e(D_\infty(t+2hr))$, so if the last
factor is constant on the rows then (1) holds for $a_j^\nu$
with $A_\infty(t;\nu)$. At $j=L$, frequency one, these are
the actual and omitted units up to constant rotations at both
references.

Two unconditional bounds on actual powers follow. For every
finite $J$,
$$
 \boxed{\displaystyle
 \mathcal W(a_j(t,\cdot)^\nu)+\mathcal W(a_{j+J}(t,\cdot)^\nu)
            \ge \ln(A_J(t;\nu)/m)+\ln R-O_{u,\nu}(1).}         \tag{2}
$$
For every fixed positive $l$ and any starts $t,t+l$ in the scan,
$$
 \mathcal W(a_j(t,\cdot)^{2^l\nu})+
 \mathcal W(a_j(t+l,\cdot)^\nu)
        \ge\ln(A_l(t;2^l\nu)/m)+\ln R-O_{u,l,\nu}(1).
$$
These are consequences of submultiplicativity, using
$w_J=a_j\overline{a_{j+J}}$ and
$a_j(t+l,\cdot)=a_{j+l}(t,\cdot)^{2^l}$ by integrality.
They do not yield an unconditional separation of the two
lists at the original cutoff.

We will repeatedly use
$$
       Y/B\ll A\le T\ll Y,\quad
       T/A\ll1+\ln B,\quad
       \ln(A/m)=uR+O(\ln B).
$$
Indeed $A$ dominates every individual coefficient through $L_*$
by Fourier inversion. The first coefficient has size $\gg Y/B$
by Mertens, and the tail beyond $2\ln B/b$ has absolute sum
$O(Y/B^2)$ by geometric decay. Implicit constants may depend
on fixed $u,\nu$. We use Wiener §§2,4,5 also for $\nu$ outside
$\{1,2\}$. The bounds there on the model expansion, transfer
error and nonvanishing model mean are unchanged in order, since
the coefficients and their variations are scaled by a fixed
factor and the counts of affected residues are unchanged.

## 1. A signed functional on a large prime

Put $Q=Y B^5$. For any model prime $p\ge Q$ denote the hit
class for label $\alpha$ by $r_{\alpha,p}$, with indicator
$I_{p,\alpha}$ as a function of its model residue. Define
$$
 M_p=\frac1p\sum_{k=1}^{p-1}
   \left|\sum_\alpha c_\alpha(N)e(-k r_{\alpha,p}/p)\right|.
$$
We claim
$$
      M_p\ll A,\qquad M_p\gg A
            \quad\text{if the four columns are separated}.     \tag{3}
$$
Here separation means that $dh+vG$ are at least $B^3$ apart
in circular distance modulo $p$. At most $O(B^3m)$ primes
can fail this condition by the product of the corresponding
shifted differences. All such differences are nonzero by the
gap and stride separation. The labels through $L_*$ occupy
distinct residues at separated primes. The later labels in
$M_p$ have total amplitude $O(Y2^{-L_*})=o(1)$.

To prove (3) reindex the summation variable by multiplication
by $2h\bmod p$. Up to a common modulation we have a sum of
four column polynomials translated in frequency by $dh+vG$.
For the upper bound use the triangle inequality. For the lower
bound on separated columns, the frequency supports through
$L_*$ are disjoint intervals separated by at least $B^3/2$.
Isolate the desired column by a Fourier multiplier of
uniformly bounded $L^1$ convolution norm. Translate the
trapezoid multiplier $2F_{2L_*}-F_{L_*}$ where $F_M$
has coefficients $(1-|n|/M)_+$. The grid Fejér kernels
have mean one and are nonnegative, so the cost is at
most three. The discrete mean absolute value of each
single column after demodulation differs from the
continuous mean by $O(T L_*/p)=o(A)$ by variation.
The single $k=0$ term contributes $O(T/p)$. This proves
(3), including after restoring the tail.

For each prime with $M_p\gg A$ let $\mathcal L_p$ be the linear
functional on functions of the prime residue given by a
combination of its nonconstant Fourier coefficients with
multipliers of modulus at most one chosen so that
$$
 \mathcal L_p(1)=0,\qquad
 \mathcal L_p\left(-i\sum_\alpha c_\alpha(N)I_{p,\alpha}\right)
                                                         =M_p.
$$
In particular evaluating any indicator of one residue
under $\mathcal L_p$ costs at most one in absolute value.


## 2. Many simultaneous signed functionals

For a set $I$ of $k\le K$ model primes $p\ge Q$
with $M_p\gg A$ and a complex
coefficient vector $c=(c_\alpha)$ put
$$
  H_I(c)=\left(\prod_{p\in I}\mathcal L_p\right)
       \exp\left(i\sum_\alpha c_\alpha
             \left(\prod_{p\in I}(1-I_{p,\alpha}/p)-1\right)\right).
$$
Let $c^0=(c_\alpha(N))$. We claim
$$
 \begin{split}
  |H_I(c^0)|&\ge \exp(-o(k))\prod_{p\in I}(M_p/p) ,\\
 |\ln(H_I(c)/H_I(c^0))|&\ll k\|c-c^0\|_1/A
                        \quad(\|c-c^0\|_1\le c_1 A),          \tag{4}
 \end{split}
$$
using a continuous logarithm, for some fixed $c_1>0$.
The constants here can depend on the implicit lower bound for $M_p/A$.

Here are details of the multivariate extension of the connected
family argument in [Wiener §3](paired-intact-wiener.md#3-large-mixed-differences-of-one-euler-factor).
Work in the complex ball $\|c-c^0\|_1\le 2c_1 A$. Each
singleton factor after applying its functional is
$$
 g_p(c)=\mathcal L_p\exp\left(-\frac i p\sum_\alpha
                            c_\alpha I_{p,\alpha}\right)
       =\frac{M_p+O(\|c-c^0\|_1+T^2/p)}p .
$$
This follows by Taylor expansion, summing absolute errors
over residue classes and using the unit bound on the
functional of each point mass. Thus $|g_p(c)|\gg A/p$,
and at $c^0$ the relative error is $o(1)$ uniformly.
For every subset $e\subset I$ of size $\ge2$ put
$$
 \eta_e=\exp\left(i\sum_\alpha c_\alpha
                              \prod_{p\in e}(-I_{p,\alpha}/p)\right)-1.
$$
Expanding the inner Euler products shows the full
exponential in $H_I$ is the product of the singleton
exponentials and all $1+\eta_e$. On the residue tuple
for $e$, the unnormalized sum of $|\eta_e|$ is at most
$CT/\prod_{p\in e}p$, as each label forces a single tuple.

Factor out $\prod g_p(c)$ and group the remaining sum over
families of edges by connected components (edges are adjacent
if they meet). The functional factors over disjoint components.
For a connected family $\mathcal E$ on $V=\bigcup e$, its
absolute contribution after normalization is at most
$$
    \prod_{p\in V}(C p/A)
       \prod_{e\in\mathcal E}\frac{CT}{\prod_{p\in e}p}
       \le\prod_{e\in\mathcal E}
               C'^{|e|}(T/A^2)^{|e|-1}.
$$
Indeed the singleton exponentials on the affected vertices
are bounded by two. Sum over all their residues, using the
above $\ell^1$ bounds independently on edges by dropping
consistency conditions. Finally $Cp/A\ge1$ and $T\ge A$.
For $z_V$ the sum over connected families on $V$, this
implies
$$
  |z_V|\le (|V|T/A^2)^{|V|-1}e^{C''|V|}
$$
by inserting
$(A^2/(|V|T))^{\sum_e(|e|-1)-(|V|-1)}\ge1$
before dropping connectedness, then using the binomial
sum as in Wiener §3. Here $kT/A^2=o(1)$.

In particular $\sum_{V\ni p}2^{|V|}|z_V|\ll kT/A^2$
for components with at least two vertices. As there,
the sum over disjoint collections of components has
quotients on adjoining each vertex of $1+O(kT/A^2)$,
by induction conditioning on its component. Its logarithm
is analytic and bounded by $O(k^2T/A^2)=o(k)$. The
logarithm of $\prod g_p(c)/g_p(c^0)$ is bounded by
$O(k)$ on the same ball by the singleton estimates.
Applying Cauchy on each line through $c^0$ now proves
(4).

## 3. Sharp bounds in the model at a given denominator

Take any distinct model primes $p\ge Q$ in $I$, $k=|I|\le K$,
$D=\prod_{p\in I}p$, and the bracketed model coefficients of
Wiener §2. The brackets denote averaging over the continuous
row variable. Then
$$
 \begin{aligned}
 \sum_{a\bmod D}^* |[\widehat W_r(a/D)]|
      &\le \exp(o(K))\prod_{p\in I}\frac{M_p+A/R}{p},\\
 \sum_{a\bmod D}^* |[\widehat W_r(a/D)]|
      &\ge \exp(-o(K))\prod_{p\in I}\frac{M_p}{p}
                &&\text{if } M_p\gg A\text{ for all }p\in I.
 \end{aligned}                                                \tag{5}
$$
In the second case the two bounds agree up to $\exp(o(K))$.

Fix the remaining residues and the continuous row prefactor
point $r$, initially with all selected primes missing. The
coefficient vector becomes
$c_\alpha=c_\alpha(r)e^{-z_\alpha}$, including in $z_\alpha$
all the other variable primes. Put $X_0=\|c-c^0\|_1$.
We have, uniformly,
$$
               \mathbb E\exp(m X_0/T)=1+o(1)
$$
if $T$ is chosen with large constant. Indeed deterministic
variation costs $O(T Nh/X)$ and each remaining prime $q>P$
changes the sum of absolute differences by at most $T/q$
and by $O(T/q^2)$ in expectation. Since $m/q=O(1)$, use
the exponential moment of the additive majorant, independence
and $m\sum_{q>P}q^{-2}\ll1/B$.

On $X_0\le c_1A$, (4) therefore gives
$\mathbb E|H_I(c)/H_I(c^0)-1|=o(1)$ restricted to this
event since $k/A=o(m/T)$. On its complement use the
crude derivative estimate
$$
            |H_I(c)|\le(C T+k)^k/\prod_{p\in I}p
$$
from [Smooth Means (7)](paired-smooth-means.md) by summing assignments, since the
functionals annihilate constants and cost at most one on
any point mass. This costs at most $(CT/A)^k$ relative
to the main term. The probability $O(e^{-c_1mA/T})$ more
than pays for this since $A/T=B^{-o(1)}$ and $k=O(m/B)$.
Thus the unrestricted expectation of the absolute relative
error is $o(1)$.

For the lower bound, the model unit with the selected
primes missing has mean of modulus $\gg_{u,\nu}1$ by
[Wiener §4](paired-intact-wiener.md#4-extracting-an-absolute-coefficient-sum-at-each-denominator)
and the cost $O(kY/Q^2)=o(1)$ of removing these primes.
Multiply this unit by $H_I(c)$, average over remaining
residues and integrate over $r$. By the relative error just
proved, the modulus is $\gg_{u,\nu}|H_I(c^0)|$. Every term
of the signed functional uses only nontrivial characters at
each of the selected primes, with multiplier at most one
in modulus. Thus (4) gives the lower bound in (5).

For the upper bound use the Fourier coefficient sum norm on
the product of the selected residue spaces, with normalized
averages defining the coefficients. Write $0\le x_p\le1$ and
$$
       G(x)=\sum_\alpha c_\alpha
                     \prod_{p\in I}(1-x_p I_{p,\alpha}/p).
$$
To bound the sum over characters nontrivial in each variable
we may replace $\exp(iG(\mathbf 1))$ by its full mixed
difference in $x_p$ between zero and one, as every other
term is constant in at least one coordinate. Integrate the
full mixed derivative and use the triangle inequality.

Put $a=A/R$. Each residue indicator has Fourier norm one.
Since $\sum |c_\alpha|\le T$ and the norm of a product
is bounded by the product of norms, we have
$$
 \begin{aligned}
  \|\exp(iG)\|&\le\exp(O(T k/Q))=\exp(o(K)),\\
  \|\partial_p G\|&\le (M_p+X_0+a)/p,\\
  \|\partial_e G\|&\le CT/\prod_{p\in e}p\qquad(|e|\ge2).
 \end{aligned}
$$
Indeed $G-\sum c_\alpha$ has norm $O(T k/Q)$ by expansion.
In the singleton estimate the other prime factors contribute
an error $O(Tk/Q)$ inside the numerator. Restoring $c^0$ costs
$X_0$, and the zero character contributes at most $T/p$.
Both $O(Tk/Q)$ and $O(T/p)$ are $o(a)$.

In the partition formula for the full mixed derivative of
$\exp(iG)$ extract $\prod_{p\in I}\frac{M_p+X_0+a}{p}$. The remaining cost per
block of size $d\ge2$ is at most $CT/a^d\le(C'T/a^2)^{d-1}$.
The sum of these costs over partitions is at most
$(1+C'kT/a^2)^k=\exp(o(K))$, by inserting an element into
a new block or an existing one. Finally
$\mathbb E\exp(k X_0/a)=1+o(1)$ since $K/a=o(m/T)$.
Averaging and integrating gives the first inequality in (5).

## 4. Transfer of the lower bound

Take all separated model primes $Q\le p\le Qe^R$, and set
$k=\lfloor (1-C_3/R)L_0/\ln(Qe^R)\rfloor$ with $C_3>u+5$.
Then $D\le N^{1-C_3/R}$ and the total number of possible
denominators is at most $\exp((u+1+o(1))L_0/R)$ by the
binomial bound. The model lower bound in (5) for each denominator is at least
$\exp(-(1+o(1))L_0/R)$. Therefore the spacing deletion
and transfer argument of [Wiener §5](paired-intact-wiener.md#5-combining-the-denominators) applies. Explicitly
each model coefficient is $\le1/D$ by Wiener §5 with
$Q\gg T$. For each other denominator
$D'$ at most $O(DD'/N)$ primitive numerators are within
$1/N$ of a reduced fraction on $D'$. Thus the lost mass
per denominator is at most $\exp((u+1-C_3+o(1))L_0/R)$.
The transfer error at each denominator by Wiener (4) is at most
$\exp((u-C_3+o(1))L_0/R)$. Hence we retain at least a
fixed fraction of the model sum in separated row coefficients.
Fourier interpolation on the grid costs $O(\ln N)$.

The selected prime reciprocal sum is $(1+o(1))/R$ by
Mertens. Removing $k$ primes changes it by $O(k/Q)=o(1/R)$,
so the sum of $1/D$ over these choices is at least
$((1-o(1))/R)^k/k!$. Inserting this in (5) gives
$$
      \ln\|w\|_A
            \ge k\big(\ln(A/m)+\ln R-O_{u,\nu}(1)\big)
$$
since $k\asymp m/B$. As $k=(1-O_u(1/R))L_0/B$, this proves the lower bound in (1).


## 5. The Fourier norm of completed mixed differences

Expand the model as in Wiener §2, stopping once the selected
product exceeds $N$. Group together all completed terms with
the same product $D\le N$, $k=\omega(D)\le K$. They sum to
the mixed difference $B_D$ of the exponential in its hit
indicators at those primes, all other variable primes absent.
With the model
Fourier norm on the primes dividing $D$, and
$\ln_+ y=\max(0,\ln y)$,
$$
      \|B_D\|_{A,\rm model}\le
      \prod_{p\mid D}\left[C\cdot
           \begin{cases}
               1+\ln_+(Y/p),&p\le T,\\
               A/p,&p>T.
           \end{cases}\right].                    \tag{6}
$$
The bound holds also for the integrated norm of the derivative
in $r$ over the row interval. Coefficients and signs are those
of the omitted labels, including all forced prime factors.

Here are details. For each $p\le T$ call residues hitting
any of the first $\max(0,\lceil\log_2(Y/p)\rceil)$ slots early.
Their number is $O(1+\ln_+(Y/p))$. For $p>T$ no residues
are early. Split the difference operator at each $p$ into
its part on early classes and the rest. On early classes,
fix the class and use the difference as two separate values.
Each required residue indicator has Fourier norm one.
The coefficients $c_\alpha$ then acquire additional Euler
factors on some labels, changing their vector by at most
$O(Tk/P)=o(A)$ in $\ell^1$.

On the other coordinates, replace $I_{p,\alpha}$ by zero
if its prescribed residue is early. This implements exactly
the non-early difference, since it vanishes at early classes.
Write $S$ for the set of remaining primes and
$$
       G=\sum_\alpha c_\alpha
                  \prod_{p\in S}(1-x_p I_{p,\alpha}/p),
                    \qquad 0\le x_p\le1 .
$$
Here $c_\alpha$ includes any previously fixed factors,
and each remaining indicator has model Fourier norm at most
one. Integrate the mixed derivative in these multipliers.
Put $v_p=1$ for $p\le T$ and $v_p=A/p$ otherwise.
For a singleton derivative we have
$$
                       \|\partial_p G\|_{A,\rm model}\ll v_p.
$$
Indeed for $p\le T$ the affected coefficients have absolute
sum $O(p)$ by the shift cutoff and geometric decay. The extra
factors cost at most $(1+1/P)^k=O(1)$. For $p>T$ the main
term without these factors has norm $O(A/p)$ by the column
mean argument of (3), now using the upper triangle inequality
without any column separation. This includes the zero
character. The extra terms cost $O(Tk/(Pp))=o(A/p)$.

For a block $e\subseteq S$ of size $d\ge2$, differentiation
and the same product bound give
$$
 \|\partial_e G\|_{A,\rm model}
     \ll \frac{\min(T,\min_{p\in e}p)}{\prod_{p\in e}p}
     \le C^d m^{1-d}\prod_{p\in e} v_p .
$$
If some $p\le T$ occurs, cancel the smallest such prime
and use $A\gg m$ for the others. If all $p>T$, use
$T/A^d\ll m^{1-d}$, since $A\gg Y/B$ and
$Y=m\exp(uR+O(1))$. The exponential itself has norm
$\le\exp(O(k))$, since after subtracting the constant
$\sum c_\alpha$ the norm of $G$ is $O(k)$ by the singleton
estimate along coordinate segments. In the mixed derivative
partition sum for $e^{iG}$, extract $C^{|S|}\prod v_p$.
A partition into $j$ blocks then costs $m^{j-|S|}$.
The sum of these costs is $\le(1+k/m)^k$, by insertion
into old or new blocks. This proves (6) after summing over
the early choices. For the derivative in $r$ allow $r$
complex within distance $2N$ of the row interval. The extra
$\ell^1$ perturbation of coefficients is $O(T Nh/X)=o(1)$,
so all estimates persist and the constant phase remains
bounded. Use Cauchy's integral estimate with radius $N$.


## 6. Summing over products

Put $s=(\ln(A/m)+\ln R)/B\sim u/R$. On the actual rows each
completed term grouped by $D$ has Wiener norm at most
$O(\ln(2N))$ times its bound (6). Indeed each model character
restricts to a real row frequency, also on any partial
interval, with grid Wiener norm $O(\ln(2N))$ by geometric
summation. Apply partial summation using the derivative estimate
of §5. Insert $(N/D)^s$ and sum over completed products.
For $p\le T$ the resulting Euler exponent is bounded by
$$
       C\sum_{P<p\le T}(1+\ln_+(Y/p))p^{-s}
              \ll (1+\ln_+(Y/T))T^{1-s}/B
              \ll m(1+\ln B)^2/(RB)=o(m/B)
$$
by dyadic subdivision, since $T/A\ll1+\ln B$ and
$P^{-s}\ll m/(A R)$. The exponent above $T$ is at most
$$
        CA\sum_{p>T}p^{-1-s}\ll A T^{-s}/(sB)\ll_u m/B
$$
by the prime counting upper bound. This proves the upper
bound in (1) for the sum of the completed terms.

For the stopped sum $S$, Wiener (3) bounds the unnormalized
sum $\sum_r|S(r)|$ by $\exp((u+o(1))L_0/R)$, since each
residue tuple with product $D>N$ occurs at most once.
Pointwise $S$ is the truncated unit minus the completed
sum. We bound the latter by $\exp(O(K\ln B))$ on every row.

At a given row, only primes hitting at least one label can
give nonzero differences. At most $O(m)$ hit a label through
$L_*$, since each argument has $O(m/B)$ prime factors above
$P$ and $L_*=O(B)$. Each of these differences costs at most
two by taking the two values separately. Fix their residues
and any choices of those values. The remaining primes in
that product affect only later labels, of total amplitude at
most $\epsilon_0\ll Y2^{-L_*}\ll m^{-60}$. For $j'$ such
primes their difference costs at most
$$
       T_{j'}(\epsilon_0)\prod_{p\ {\rm remaining}}\rho_p
$$
by the derivative estimate of Wiener §4, with its Touchard
polynomial $T_{j'}$ and $\rho_p=-\ln(1-1/p)$. These estimates
persist with any of the previous prime hits imposed. Summing
the bound over these remaining choices costs at most
$$
 \sum_{j'\ge0}T_{j'}(\epsilon_0)\frac{v^{j'}}{j'!}
       =\exp(\epsilon_0(\exp v-1))\ll1,\qquad
             v=\sum_{P<p\le 5X}\rho_p,
$$
since $\exp v\ll m$ by Mertens. Hence the pointwise bound for
the completed terms is at most a constant times
$\sum_{l\le K}\binom{O(m)}l2^l=\exp(O(K\ln B))$, as claimed.

Cauchy and Parseval now give
$$
      \|S\|_A\le\left(\sum_r |S(r)|^2\right)^{1/2}
                     \le\exp((u/2+o(1))L_0/R).
$$
This is negligible on the scale of (1). The discarded
geometric tail costs $o(1)$ in Wiener norm by Wiener §2,
completing the proof.
