# Two complete inputs under joint logarithmic observations

For two physical inputs on one side of the original odd
pairing, the first harmonics cancel on an event defined by
their largest prime factors, after averaging over depths.
The observer can read scattered binary digits of the dyadic
logarithms of **both** proper-divisor sums and both totients.

For a consecutive block of depths, §6 includes both complete
columns across the gap. Sections 7–10 give a modified trial
with mean absolute first harmonic below **.6890**. It retains
both references, the actual omissions when desired, the
two complete opposite columns, and a positive constant times
$\sqrt m$ further complete inputs in **each** near column.
They can be selected after seeing the row. Other near slots
are only partly restored. The intact comparison remains open.

Use [Pair Middle §1](paired-intact-pair-middle.md) at **any**
physical start, with $m=1+\lfloor\log_2 X\rfloor$, $P=m/10$,
$\Pi$ the product of the primes through $P$, $h=2p_*\Pi$,
$d_0=2h$, $N=\lfloor X^{.8}\rfloor$, $N\le r<2N$ uniform,
$e(x)=\exp(2\pi\mathrm i x)$ and distinct inputs in $[X,5X]$,
$z_i=z_{*,i}+d_0r=g_iW_i$,
$W_i=x_i+H_i r$, $i=1,2$, $g_i=(z_{*,i},d_0)$ and $H_i=d_0/g_i$.
For a prime cutoff $y$ let $\Pi_y=\prod_{q\le y}q$ and
$F_y(z)=\prod_{q\le y,\ q\mid z}(1-1/q)$, with products over primes.
The proper-divisor identity for $z>1$ is
$$
 V_y(z)=\sum_{\substack{1<d<z,\ d\mid z\\(z/d,\Pi_y)=1}}\varphi(d)
       =zF_y(z)-\mathbf1_{(z,\Pi_y)=1}-\varphi(z).
$$
Write $V=V_P$, $C_i=g_i F_P(g_i)$, $\chi_i=\mathbf1_{(g_i,\Pi)=1}$, so
$V_i=V(z_i)=C_iW_i-\chi_i-\varphi(z_i)$. Set $p_i=P^+(W_i)$ and
$b_i=W_i/p_i$. Fix $0<\delta<.005$ and $A\ge1$. Use the event
$$
              E=\{b_1 b_2\le X^{.8-\delta}\}.                  \tag{1}
$$
Both $p_i$ exceed $X^{.055}$ eventually. This event includes
the entire two-giant box of Pair Middle and has probability
above $.065$ uniformly there. It may include a much larger set.
We do not require any estimate on pairs of primes in progressions.

## 1. Cancellation on this event

Give $b_1,b_2$ **in full**. As in [Log Probes §1](paired-intact-log-probes.md)
write $u=2^{\nu(u)}(-1)^{e_u}5^{L(u)}$ over the dyadic integers,
using arbitrary placeholders at zero. Give the valuations and signs
of all four actual labels
$$
              V_1,\ \varphi(z_1),\ V_2,\ \varphi(z_2).           \tag{2}
$$
Also give any discrete message $D$ with $H(D)=o(m)$ bits, computed
from the entire row. This permits for example the full valuation
record of [Odd Numerators §1](paired-intact-odd-numerators.md)
by the entropy estimate below. Then allow $o(m)$ adaptive probes
total of the ordinary binary digits of the **four logarithms**
$L(u)$ from (2), each through any position $\le Am$. No relative
position is excluded. Denote all this data, with a single common
transcript, by $\mathcal T$.

Take $F_i=V_i$ or $\varphi(z_i)$ independently. For each integer
$j$ in a set $\mathcal J\subset[\delta m,(.8-\delta)m]$ prescribe
an odd integer $l_j$ and arbitrary real $\theta_j,\beta_j$. Then
$$
 \boxed{\displaystyle
 \frac1m\sum_{j\in\mathcal J}
     \sup_{|f|\le1}\left|\mathbb E_r\mathbf1_E f(\mathcal T)
   e\left(\frac{l_j F_1}{2^j}+\theta_j F_2+\beta_j r\right)\right|=o(1).}
                                                               \tag{3}
$$
The coefficients are prescribed before drawing the row. One may
also interchange the inputs. The estimate holds at every start,
with the **same two physical addresses** as $j$ varies. For
$l_j=1$ one can extend $\mathcal J$ to $(\Lambda-\delta)m$ where
$\Lambda=.8+.1/\ln2$. Section 8 reaches $(1-\delta)m$ by hiding one cofactor.
Section 6 gives the transfer to moving
addresses, the original references and the full opposite side.
The conclusion concerns a single signed slot on the marked side.
Section 9 adds many further complete inputs there.

Thus given $\mathcal T$ and $E$, the two turns $(F_1/2^j,F_2/2^j)$
converge to product Haar in mean weak discrepancy, averaged over
$j$ through any interval of fixed positive relative length in this
range. For each fixed nonzero Fourier vector mark a nonzero entry
and absorb its fixed power of two by changing the depths a bounded
amount. Section 5 explains the extension above $.8m$ with arbitrary
fixed multipliers. Bounded rotations from the data and prescribed
linear row twists are allowed. The same conclusions hold on any
subevent of $E$ of mass bounded below because its indicator may be
included in $D$.

For the record example above, one can discard impossible hits and
subtract forced valuation levels. Each remaining form at $q$ either
has no hits or has one hit class modulo $q^k$ at each further level
$k$. Give its depth up to $\lceil 3m/\log_2 q\rceil$, then give
the entire row on a last-level hit. The level probabilities are
$\le q^{-k}+1/N$. The sum of the binary indicator entropies is
$O((\ln q)/q+m^2/N)$ by summing the geometric tail, and the extra
row costs $O(m/N)$. Adding over all forms proves the example since
their total number is $X^{o(1)}$. The same observation allows a
common list of low and omission reports or any small collection
of entire high words from the actual trial within the message budget.

## 2. A positive measure and four separated linear forms

Take any small tolerance $\epsilon>0$. Fix $\sigma<\delta/1000$
and then $0<\alpha<\sigma$ with $\ln(\sigma/\alpha)$ large enough.
Discard at most $\epsilon+o(1)$ of the original rows on $E$ as
follows. Require $p_i$ simple, a simple prime $\ell_i$ of
$b_i$ in $(X^\alpha,X^\sigma]$ not dividing $b_{3-i}$, and
$(b_1,b_2)\le\exp(m^{2/3})$. Specify the largest such band
prime and put $B_i=b_i/\ell_i$. Use the valuation and multiplicity
tests of [Pair Middle §2](paired-intact-pair-middle.md) on
$B_i$, also putting $\nu(b_i),\nu(\varphi(g_i b_i)/\varphi(g_i))
\ll\ln m$. The same costs apply. Indeed the band-hit variance
is at most its mean plus $o(1)$ by CRT, so the band misses cost
at most $2/\ln(\sigma/\alpha)+o(1)$. The square and shared-prime
counts are unchanged. In [Chirp (9)](paired-intact-chirp.md)
replace $.76$ by $.8-\delta$ throughout. The only affected rounding
cost is $O(X^{-\delta})$. Thus $\varphi(g_i B_i)/\varphi(g_i)$
has $X^{o(1)}$ possible admissible preimages. The valuations
$\nu(\varphi(g_i)),\nu(C_i)$ are $o(m)$ uniformly as usual.

Take all pairs $b=(b_1,b_2)$ passing the stated cofactor tests,
including (1), but no primality test on the final quotients.
The divisibilities prescribe at most one class $r=r_0+Mn$,
$M=[b_1,b_2]$. Use the positive Selberg square $S_b(n)$ of
[Pair Deficit §3](paired-intact-pair-deficit.md) on the two
forms $W_i/b_i$ with fixed cutoff $X^{\delta/8}$. All true
pairs retained have weight one. Abbreviate integration as
$$
     \int F\,d\mu=N^{-1}\sum_b\sum_{r\equiv r_0\bmod M}
                          S_b(n)F(r,b).
$$
Then $\int1\,d\mu\ll_\delta1$. Indeed (10)–(12) of Pair Deficit
give this with $\lambda=\delta/8$ and unit weight by bounding the
rough parts in the box through $X$. Rounding costs
$X^{-3\delta/4+o(1)}$ since the number of pairs in (1) is
$\ll m X^{.8-\delta}$. The absolute expansion terms have total
integrated weight $X^{o(1)}$ by (6) of Pair Middle.

Use the affine forms obtained by extending
$\varphi(z_i)$ to $\varphi(g_i b_i)(W_i/b_i-1)$ and $V_i$ via its
formula above. These agree with the labels on the true pairs.
We can require the slopes and all six pairwise determinants of
the four forms, in the variable $n$, to have valuation $o(m)$.
This is solely a test of $b$, unchanged by the starting choice
of $r_0$ in its class. To see this, multiply each form by $b_i$
and use $r$ as the variable first. With $a_i=\varphi(g_iB_i)$
and $t=\ell_i$ the scaled forms are
$$
 \begin{aligned}
   b_i\widetilde\varphi_i&=a_i(t-1)(W_i-B_i t),\\
   b_i\widetilde V_i&=((B_iC_i-a_i)t+a_i)W_i
                  + B_i t(a_i(t-1)-\chi_i).
 \end{aligned}                                                \tag{4}
$$
Each slope is a polynomial having a coefficient of valuation
$o(m)$. The same-site determinant, up to sign, is
$H_iB_it a_i(t-1)(B_i C_i t-\chi_i)$ with leading coefficient
of valuation $o(m)$. For a cross-site pair first retain the other
slope and then vary $t$. The quadratic coefficient of the
determinant is $\pm B_i a_i$ times that slope.

For detail choose $m^{3/4}\le L=o(m)$ (local to this argument) larger than ten times all
relevant uniform initial valuation bounds. Test the slopes and
same-site determinants through $2L$, then cross-determinants through
$10L$. For an integral polynomial of degree at most a fixed $d\ge1$
with one coefficient of valuation $\le L_1$, its values divisible
by $2^{L_2}$ occupy at most $d$ classes modulo
$2^{\lfloor(L_2-L_1)/(2d^2)\rfloor}$ when $L_2>L_1$. Otherwise
the Vandermonde determinant of $d+1$ representatives has valuation
less than $L_2-L_1$, contradicting the adjugate identity. Thus the
bad marker reciprocal sum at each fixed $B_i,b_{3-i}$ is
$m^{O(1)}(X^{-\alpha}+2^{-\Omega(L)})$. Sum by the reciprocal
lcm bound (6) of Pair Middle, since $M=t[B_i,b_{3-i}]$ and
$M<N$. This proves that the deletions cost $o(1)$ on genuine rows.
Returning to $n$ multiplies each slope and determinant by $M$ after
clearing the scaling, at extra valuation $O(\ln m)$.

Finally cap the valuations of the four extended values at $L'=100L$.
This removes $o(1)$ true mass since for each surviving $b$ a violation
forces one class on $n$ modulo $2^{\Omega(L)}$, and $N/M\gg X^\delta$.
Again sum by (6). The cap may either be included inside the test on
$\mu$ or imposed as an extra restriction in its definition.

## 3. Linear and nonlinear tests on the positive measure

For an ordinary additive phase
$$
       P=l\widetilde F_1/2^j+\theta\widetilde F_2+\beta r,
             \qquad \delta m\le j\le(.8-\delta)m,\quad l\text{ odd},
$$
there is a $c_0>0$ depending only on $\delta,\epsilon$ with
$$
        \sum_b \left|\int_{b}\! e(P)\,d\mu\right|
                     \ll X^{-c_0}.                             \tag{5}
$$
Use the measure before the final valuation cap for this formula.
It holds uniformly at arbitrary real $\theta,\beta$ and with the
sites exchanged. Here and below $\int_b$ restricts the integral to
one specified cofactor pair.

For clarity take the proof of [Pair Middle §3](paired-intact-pair-middle.md)
with $T=b_1 b_2[d,e]\le X^{.8-3\delta/4}$. The coefficients of
the Selberg square depend on both markers but enter absolutely.
For fixed $B_1,b_2,d,e$ the progression frequency in the final
index is affine in $\ell=\ell_1$ with intercept
$$
 \pm l[d,e]H_1\varphi(g_1B_1)\frac{b_2}{(B_1,b_2)2^j} .
$$
A distance to the nearest integer above $X^\sigma T/N$ gives
a saving $X^{-\sigma}$ by geometric summation. A single exceptional
prime in one dyad $U\le T<2U$ costs $X^{-\alpha}$ in reciprocal
mass. For two such primes, use (10) there with
$$
    C_2=|\ell-\ell'| |l| H_1\varphi(g_1),\qquad
    v=[d,e]\frac{b_2}{(B_1,b_2)}\frac{\varphi(g_1 B_1)}{\varphi(g_1)},
       \qquad \varepsilon=4X^{2\sigma} U/N .
$$
Then $\|C_2v/2^j\|\le\varepsilon$ and $1\le v\le 2U$. After paying
$X^{2\sigma}$ choices for the markers, each $v$ has $X^{o(1)}$
preimages as there, each of weight $\le X^{o(1)}/U$. Since
$(C_2,2^j)\le X^{\sigma+o(1)}$ the first bound of (10) costs
$O(X^{-\delta/2})$ before the marker choice. This proves (5).
For later use the second bound proves it also for a nonzero real
coefficient $\omega$ replacing $l/2^j$ whenever
$$
                 X^{-\Lambda+\delta/2}\le |\omega|\le X^{-.7} . \tag{6}
$$
Indeed use the same real ratio $C_2/2^j$ with $|\omega|$ in this
place. The middle term is $O(X^{\sigma+.145-.7})$, the last one
$O(X^{2\sigma-\delta/2+o(1)})$, since $H_1\varphi(g_1)=X^{\Lambda-.8+o(1)}$.

We next give a nonlinear estimate that is uniform **for each**
cofactor pair, requiring no cancellation across them. Fix a small
$\kappa>0$. For each of the four extended forms $u$, take any
frequency $a_u/2^{k_u}$ on $L(u)$, with odd $a_u$ when $k_u>0$,
allowing the zero frequency at $k_u=0$. Suppose
$$
                    \kappa m\le\max k_u\le Am .
$$
One may impose fixed valuations $\le L'$ and signs on all four
forms, and an arbitrary class modulo $2^{O(L')}$ in $n$. Let $P_b$
be any affine real phase, even depending on $b$. Then
$$
   \sum_b\left|\int_b \mathbf1_{\rm restrictions}
      e\left(P_b+\sum_u a_u L(u)/2^{k_u}\right)d\mu\right|
                \ll X^{-c_1}                                  \tag{7}
$$
for some $c_1>0$ depending on $A,\delta,\kappa$. This holds also
with the frequencies and restrictions varying by $b$.

After expanding the sieve and fixing a class, the index $n$
advances by $[d,e]$. Split further modulo $2^{O(L')}$, increasing
the exponent as necessary to fix all the valuations and signs.
The new lengths $T_0$ are $\gg X^{\delta/2}$ on each nonempty
class since $[d,e]\le X^{\delta/4}$. In the new integer variable
$y$, after dividing the four forms by their fixed powers of two,
we have odd labels $U_i(y)=A_i y+D_i$, $i=1,\ldots,4$, constant
modulo four, with $\nu(A_i),\nu(A_iD_j-A_jD_i)=o(m)$ for $i\ne j$.
Indeed $[d,e]$ is squarefree, and each additional dyadic step has
valuation $o(m)$.

Set $K=2+\max k_u$. Up to a constant, the nonlinear phase is
$f(y)/2^K$ with derivative
$$
               f'(y)=\sum_i a_i' A_i/U_i(y)
$$
for dyadic integers $a_i'$ with at least one odd. This follows by
taking dyadic logs of the ratios to a fixed center, using the unit
$4/\log 5$ as in [Quarter Extension §2](paired-intact-quarter-extension.md).
The degree-$t$ Taylor coefficients of $f$ have valuation at least
$-\nu(t)$, and those of $f'$ are integral. All reductions here
are interpreted by the corresponding dyadic residues.

Choose $s=\lfloor m\min(\kappa,\delta)/20\rfloor$ and
$D=\lfloor K/s\rfloor-2$, so $1\le D=O_{A,\delta,\kappa}(1)$.
Apply van der Corput $D$ times with shifts $h_i=2^s v_i$,
$1\le v_i\le2^s$. On any interval of length at most $T_0$, the
square of an absolute sum normalized by $T_0$ is bounded by
$O(2^{-s})$ plus $O(1)$ times the average absolute shifted sum
normalized by $T_0$. This follows by zero extension, averaging
translates, Cauchy and expansion, since $2^{2s}\ll T_0$.
Iterate by Cauchy, discarding tuples with some
$\nu(v_i)>s/(2D)$ at a power saving. The affine phase is constant
after the differences. Put $H=\prod_i h_i$ and
$$
      G(y)=H^{-1}\Delta_{h_1}\cdots\Delta_{h_D} f(y),\quad
      K'=K-\nu(H),\qquad 3s/2\le K'<3s .
$$
The phase now has denominator $2^{K'}$ with numerator $G$ times
an odd unit. The Taylor coefficients of $G$ are integral. Indeed
$4\mid A_i$ gives valuation at least $2t-\nu(t)$ for every
initial degree-$t$ coefficient. In a surviving monomial of the
mixed difference each shift occurs at least once, so division by
$H$ preserves this lower bound. Thus the resulting Taylor series
converges with integral coefficients. Also
$$
 G'(y)\equiv (-1)^D D!\sum_i a_i' A_i^{D+1}/U_i(y)^{D+1}
                                     \pmod {2^s}.               \tag{8}
$$
This is the degree-$D$ finite difference of $f'$. All higher
Taylor terms carry at least one further shift.

The phase has period $2^{K'}$, much smaller than $T_0$. In the
complete period, group by classes modulo $2^{K'-q}$ with
$q=\lfloor s/2\rfloor$. Taylor expansion and orthogonality show
that only $G'(y)=0\bmod 2^q$ can contribute. Clear the odd
denominators on the right of (8). The resulting polynomial has
bounded degree $d=3(D+1)$ and some coefficient of valuation $o(m)$.
To see this, homogenize to degree $d$ and evaluate at $(-D_i,A_i)$ for an odd
$a_i'$. Only one term survives, and its factors are powers of
$A_i$ and the pairwise determinants times a fixed factorial and
a unit. The Vandermonde estimate from §2 therefore bounds the
surviving fraction by $X^{-c}$ for some $c>0$. This gives a power
saving on each intersected interval normalized by $T_0$, hence by
the finite differencing also on the original interval. Summing
absolute sieve weights at cost $X^{o(1)}$ proves (7).

## 4. Combining tests and controlling words

In (5), including option (6), we can insert any bounded test
of the cofactors, signs, valuations and $o(m)$ logarithmic
probes from §1 (for now keep the extra message fixed). The
result still saves a fixed power. We use the capped measure.
At fixed $b$ split the valuations and signs at polynomial cost.
On each path, the gate product in the four logarithms has
absolute Fourier coefficient sum
$$
         \exp(O_A(s_0\ln(2+m/s_0)))=X^{o(1)}
$$
for $s_0=o(m)$ probes total by [Odd Numerators §11](paired-intact-odd-numerators.md).
Indeed repeated queries need no new answer, and the product can
be taken in increasing position order separately in each variable.
There are at most $2^{s_0}$ paths. A given path may choose its
positions after seeing the cofactors, valuations and signs.

Fix $0<\kappa<c_0/5$. All terms with at least one reduced log
frequency of position $\ge\kappa m$ are bounded by (7), taking
the maximum separately for each cofactor pair. For all other terms
the log characters, valuation and sign tests combine into a
function of $r\bmod 2^{\kappa m+O(L')}$ on that cofactor class.
Indeed each extended label has denominator dividing $b_i$ before
restriction, whose dyadic valuation is $O(\ln m)$, and reading the
log through $k$ bits after specifying the valuation needs at most
$k+2+L'$ bits of the label. Bound the sum over residues by
$X^{\kappa+o(1)}$, using (5) and additive expansion of each
residue indicator. The rational twists in (5) are taken common
across $b$. The coefficients may depend on $b$. This proves for
some $c_2>0$ the bound
$$
            \left|\int f(\mathcal T)e(P)\,d\mu\right|
                                 \ll X^{-c_2},                  \tag{9}
$$
for all data-only $|f|\le1$ and every fixed value of the additional
message fed to the decision rules. It also holds for at most
$c_3m$ log probes with sufficiently small $c_3>0$ in terms of the
fixed tolerance and parameters. Here and below a message used
in a rule is replaced by a fixed possible value in the extended
measure, never by a selection of true rows under that measure.

Here is a useful consequence for ordinary bits. On the retained
event $E_*\subseteq E$ of §2 and with $D$ omitted, prescribe
$s\le c_4m$ distinct digit positions counting both labels $F_1,F_2$,
all in $[\delta m,(.8-\delta)m]$. The same position on the two
labels counts as two probes. Write $W$ for the word of these
ordinary answers. Uniformly for $c_4>0$ sufficiently small,
$$
    \Pr(E_*,\ W=w(\mathcal T))\ll_\delta 2^{-s}                 \tag{10}
$$
for any guess. To see this, bound the probability by integrating
the corresponding gate product against the capped positive
measure. Sum over all $2^s$ possible words, keeping the equality
to the guess as a function of the data. At fixed word the gate
product is a function of the two integer labels with constant
Fourier coefficient $2^{-s}$ and coefficient sum at most
$\exp(O(s\ln(2+m/s)))$ by the same argument. Every nonconstant
frequency reduces at some coordinate to an odd numerator at a
tested position, so (9) applies. The total nonconstant cost is
$O(2^{-s})$ after the choice of $c_4$. For the constant term sum
the guess indicators first and use $\int1\,d\mu\ll_\delta1$.
This gives (10). The identical proof works for a single word of
$F_1-F_2$ or $F_1+F_2$.

In particular $H(W\mid E_*,\mathcal T)\ge s-O(1)$ by Jensen and
(10), since $\Pr(E_*)$ is bounded below for small fixed tolerance.
The selected event need not be known to the observer. For any
$s=o(m)$ tending to infinity the same words on $E$ have entropy
$s-o(s)$ by concavity and sending the tolerance to zero, still
after adding a message of entropy $o(s)$ **after** the logarithmic
transcript. At each fixed tolerance the first estimate allows a
positive fraction of the ordinary positions as well as a positive
fraction of logarithmic positions. This is a conditional statement
on the two genuine giant inputs and allows knowing both cofactors.

## 5. A positive exponential moment at many depths

For (3) take $D$ with $H(D)=o(m)$ and omit a set of probability
$o(1)$ to restrict $D$ to $\exp(o(m))$ possible values, by applying
Markov to the negative logarithm of the probability of its value.
Split $\mathcal J$ at $(.8-\delta)m$. Write $P_j$ for the phase in
(3), extended as before, and take arbitrary $|f_j|\le1$ on the
common data. For any nonempty subset of indices on the lower side,
any signed sum of $P_j$ has an odd numerator at the largest
position in the first coordinate. Its remaining terms give a
common real multiplier on the second coordinate and a common
linear twist. Thus (9) holds. On the upper side require instead
$l_j=l$ fixed nonzero. A nonempty signed sum of the coefficients
$l2^{-j}$ has magnitude between $|l|2^{-\max j}$ and
$2|l|2^{-\min j}$, giving (6) for large $X$. This proves the
same bound there. One may keep the common multiplier fixed on
each of boundedly many separate subsets.

Keep one side at a time. For $0<\lambda<1/2$ form the nonnegative
product on the selected indices
$$
           R=\prod_{j}\big(1+\lambda\Re(f_j(\mathcal T)e(P_j))\big).
$$
At each fixed message the expansion, (9) and the preceding
signed-sum observation give
$$
              \int R\,d\mu\ll_\delta 1+(1+\lambda)^m X^{-c_2}
                                 \ll_\delta 1                  \tag{11}
$$
for sufficiently small fixed $\lambda$. This uses the common
log transcript just once for each term, since the coefficient
is a product of bounded functions of that transcript. Sum over
the possible messages. On $E_*$ apart from the message tail the
true arithmetic tuple is counted with weight at least one by this
positive sum. Thus the actual integral of $R$ there is $\exp(o(m))$.
Using $\ln(1+u)\ge u-u^2$ for $|u|\le1/2$, and Jensen on that
event, gives
$$
  \sum_j\Re\mathbb E_r\mathbf1_{E_*} f_j(\mathcal T)e(P_j)
                        \le \lambda m+o(m).
$$
The tail is restored using the bounded summands. Optimize all
$f_j$ separately and send $\lambda$ to zero first, then the
selection tolerance to zero. This proves (3).

A version with $m$ replaced in (3) by $w=|\mathcal J|\to\infty$
holds with $H(D)=o(w)$ and the original $o(m)$ log probes. Indeed
(11) remains bounded for any subset, its log is $O_\delta(1)$,
and the message truncation and Jensen now cost $o(w)$ and
$\lambda w+o(w)$, respectively. In particular **every** sequence
of depth sets of diverging size works for the same two physical
inputs, with no requirement on their spacing.

## 6. The original odd pairing with the whole opposite side

Here is a consequence for the physical pair $x,x+h$ and genuine
depths. Take the strict pairs with multiplicity and all legal steps
of Pair Middle. In particular $p_*$ runs over primes of
$[m^3,2m^3]$ dividing none of $G+i$, $|i|\le3m$ for gap $G$.
Use the consecutive scan there and
$L=\lfloor\log_2(X/(m\exp(\sqrt{\ln m}/4)))\rfloor$.
Write $t$ for the anchor, $x=t+d_0r$, and use a
consecutive interval $\mathcal J$ of $w$ depths in
$[\delta m,(\Lambda-\delta)m]$, with
$$
                 \ln m=o(w),\qquad w\ln m=o(m).
$$
At start $t-j$ let the near side contribute the complete signed
slot
$$
       T_j(x)=2^{-j}(V(x)-V(x+h)).
$$
In addition allow turns $P_j(x)$ prescribed independently of the
gap and start, with the following property. For a common integer
$Q_*\le X^{o(1)}$, on any progression $x=x_0+d_0r$, each $P_j(x)$
is affine in the row on each $r\bmod Q_*$. For example one can use
the signed sum of contributions of $V_P-V_{z_{j,k,u}}$ in **every**
other near slot $1\le k\le L$ on both columns $u=0,1$, with
$P\le z_{j,k,u}\le P+o(m)$. Here $V_z$ further restricts the
complementary factor to have no prime divisor through $z$, as in
the proper-divisor identity above. The difference is affine once
the new prime incidences are fixed, so one takes for $Q_*$ the
product of the new primes, subpower by the prime number theorem.

Let $\mathcal D$ include the signs and valuations in (2) and the
joint logarithmic probes of §1 **without cofactor disclosure**.
The rule may use $t,G$, where $G$ denotes the gap, as well as
any common $o(w)$-entropy message and the prime reports specified
below. Include these reports and the message in $\mathcal D$, using
one common transcript for the block. The query positions and prime report forms may be chosen
after the trial is fixed. At each depth take a prescribed opposite
factor $|B_j(x+G)|\le1$ depending on the indicated base, the scale,
step and depth, but independent of the gap and anchor. Write $E_0$
for (1) at $x,x+h$. Outside $o(1)$ of the strict pairs and then
$o(X)$ anchors at every legal step, we have
$$
   \frac1w\sum_{j\in\mathcal J}\ \sup_{|f|\le1}
     \left|\mathbb E_r\mathbf1_{E_0} f(\mathcal D)
         e(\pm T_j(x)+P_j(x))B_j(x+G)\right|=o(1).             \tag{12}
$$
The sign is common, and may be fixed either way. One can also
allow a menu of $\exp(o(m)/w)$ choices per depth prescribed in
advance, the same conclusion with arbitrary selection from it,
and all $O(m^2)$ intervals simultaneously at a prescribed rate.
One may exchange the gap sides, translating the anchor. This
allows **every term of the opposite list** at its original sign,
and both original references as constant rotations.

For example the entire opposite side corresponds, with
the positive near sign, to
$$
    B_j(v)=e\left(-\sum_{k=1}^L
             2^{-k}(V(v-j+k)-V(v-j+h+k))\right).
$$
The reports can test divisibility by every prime through $m^6$
at $O(w)$ prescribed integer affine forms per prime. In particular
include $x+uh+vG-j+L+a$, $j\in\mathcal J$, $u,v=0,1$,
$1\le a\le\lceil 10\ln m\rceil$, which have only $O(w)$ distinct
shifts. Together with the anchor these reports approximate the
genuine omissions at all these starts to $o(1)$ in mean. Indeed
the slots beyond the displayed ones cost $O(X2^{-L}2^{-10\ln m})$,
primes above $m^6$ cost $O(X2^{-L}m/m^6)$, freezing the linear
factors costs $O(d_0N2^{-L})$, and the reference errors are
$O(1/\ln m)$ by Disjoint. This permits the omitted turns themselves
as rotations in (12). The same reports allow complete final slots
within $\ln m$ of $L$ on the marked side, with the same bounds
multiplied by at most $2^{\ln m}$ on the prime truncation and
freezing errors, provided these slots are omitted from $P_j$.
The subtraction $V_P-V_z$ at a disclosed terminal slot can
also be handled by these reports.

### Transfer of the nonconstant terms

Regard each term of (11) with nonempty frequency support as a
function of the near base $x$. Keep one path gate in the four
logarithms and one fixed valuation and sign choice. Specifically
take the sum at $x$ of the capped extended tuples from §2,
weighted by their Selberg squares, this gate and the exponential
of the signed sum of the tested $T_j+P_j$ with the extended values.
This function is intrinsic to $x$. On a residue modulo $d_0$ the
gcd parameters and candidate tests are fixed, and the parameter
in a compatible cofactor progression changes only by translation
when we change the initial row. The determinant and slope tests
are invariant under it, as are the sieve coefficients by
[Pair Deficit §3](paired-intact-pair-deficit.md).
Use support $X\le x\le4X$ containing the physical scan on either
side. Its pointwise norm is $X^{o(1)}$ by divisor bounds, even
after replacing the square expansion by its absolute coefficients.

Split the $j$ range as in §5. The resulting function on either
part has row means bounded by $X^{-c_2+o(1)}$ on every block of
$N$ rows in its support after inserting any real linear twist.
Indeed expand the $Q_*$ classes additively and include the affine
phase from their terms in the row twist in (9). This costs
$Q_*=X^{o(1)}$ and needs no common choice of slope on different
blocks. Now apply [Cofactor Entropy §6](paired-intact-cofactor-entropy.md)
from (11a) through (12), with physical exponent a fixed positive
constant times $m$. The support boundary term in (11a) costs
$X^{\Lambda-1+o(1)}$. The opposite array in this application
is the product of the prescribed factors or their conjugates,
with the same signed support. The independent row weight can
be an arbitrary progression indicator.

All nonconstant contributions consequently save a fixed power
simultaneously after the exceptional sets in (12). Indeed there
are $3^w=X^{o(1)}$ signed supports and $X^{o(1)}$ menu choices.
The individual log gates range over subsets of $O_A(m)$ labeled
positions of size $o(m)$, with assigned binary values, so again
there are $X^{o(1)}$ gates even if the rule depends on the trial.
Sign and valuation choices cost only $m^{O(1)}$. Progression
indicators below have modulus $X^{o(1)}$, giving another subpower
menu of classes. Markov and the strict-pair count, as after
(12) of Cofactor Entropy, give the claim with all these choices
and both orientations. This explains why the full cofactors
were removed here. A coefficient depending arbitrarily on them
at each anchor would no longer be covered by the stated menu.

### Positive report expansion and final averaging

Give all row residues through $m/\ln m$, of combined modulus
$X^{o(1)}$. At each larger prime through $m^6$ remove deterministic
answers and merge the remaining ones into $O(w)$ disjoint possible
hit classes of the row. Let $z$ count hit primes there. The total
independent hit probability is $O(w)$ by Mertens. Choose an integer $J$ with $w=o(J)$
and $J\ln m=o(m)$. Then $\Pr(z>J)=o(1)$ on the true rows. In fact
for $1\le d\le 6J$ the binomial moments satisfy
$$
          \mathbb E_r\binom zd\le(C w)^d/d!+X^{-.8+o(1)}
$$
by CRT, paying $(Cwm^6)^{6J}$ rounding choices. Sum over patterns
of at most $J$ such hits. Impose the designated hits, and for the
others majorize no hits by even Bonferroni through order $2J$.
This is nonnegative, and one on the correct pattern if $z\le J$.
Sum also over the exact small residues with their indicators.
The total over patterns of these positive functions is at most
$$
 1+\sum_{l=0}^J\binom{2J+l}{l}\binom z{2J+l}.
$$
Indeed for a proposed subset of $l$ actual hits the surplus is
bounded by $\binom{z-l}{2J}$. The sum after the one has second
moment $o(m^{-A_0})$ for every fixed $A_0$. To check this,
$\binom zd^2\le\sum_{i=d}^{2d}4^i\binom zi$ by grouping the two
sets by their union. The previous moment bound now gives
$\exp(-\Omega(J\ln(J/w)))+X^{-.8+o(1)}$ since $J\gg w\gg\ln m$.
Thus by Cauchy and the polynomial sieve moment of Pair Deficit §4,
the integral of this total under $\mu$ is still $O_\delta(1)$.
The latter moment is unchanged since the quotient and sieve
indices divide $W_1W_2$ and the individual divisor moments on the
two reduced progressions have the same bounds. The signed expansion
cost of all patterns is $X^{o(1)}$ by the same rounding count.

Apply (11) with $T_j,P_j,B_j$ in place of the single phases and
with these positive report majorants. For each fixed candidate
message sum over all report patterns. The constant term from the
product uses the last $O_\delta(1)$ estimate. Every other term is
transferred as above, after splitting by paths, valuations and
signs, at total cost $X^{o(1)}$ times a fixed power saving. This
works even though the scalar tests at each path vary with $t,G$.
Sum over $\exp(o(w))$ typical messages and apply Jensen as in §5.
This proves (12) after the bounded errors on true rows and then
the selection tolerance are removed. The exceptional sets can
be chosen by a diagonal argument for each prescribed set of rates.

## 7. Coverage and the signed comparison

Take $\delta=.00002$. Uniformly in the gap, averaging over
anchors and legal step primes, we have
$$
              \mathbb E_{t,p_*}\Pr_r(E_0)>.31106               \tag{13}
$$
for all sufficiently large $X$. We give the counting argument
since this strengthens the elementary two-giant box substantially.
Here $H=2\Pi$, $x'=x+p_*H$, $U=\log_X P^+(x)$ and
$V_*=\log_X P^+(x')$.

### Correlating bounded functions with prime counts

The row and anchor average of any bounded function of $x$ may
be replaced by the ordinary scan average with error $O(d_0N/X)$
even separately per step. For $Z=X^{1/\ln m}$ and any prescribed
real $|c_q|\le1$ on primes $Z<q\le X^{1/2}$ set
$$
       R(n)=\sum_{Z<q\le X^{1/2}} c_q
                 (\mathbf1_{q\mid n}-1/q).
$$
For every bounded $F$ independent of the step,
$$
                 \mathbb E_{x,p_*} F(x)R(x')=o(1).
$$
Indeed for distinct step primes $p,p'$ the ordinary mean of
$R(x+pH)R(x+p'H)$ is $o(1)$ uniformly. Distinct prime hits
use CRT with rounding $O(1/m^2)$ in total by prime counting.
The same prime cannot divide $H(p-p')$, costing $O(1/Z)$ after
centering. The diagonal $p=p'$ costs $O((\ln m)^2)$ before
averaging since $R$ has this pointwise square bound. There are
$\gg m^3/\ln m$ legal primes, as the $G+i$, $|i|\le3m$, exclude
only $O(m^2)$ primes. Cauchy proves the claim. Translation gives
the same assertion in reverse, with $R$ at $x$. In either
direction replacing the original anchor average is also harmless
for the bound $O(\ln m)$ just used.

### A symmetric lower bound

Put $a=.5$, $b=.70005$, $S=1+b$ and
$$
   g(t)=\frac2S\left(1+\frac tS\ln\frac{S-t}t\right)
                     \quad (b<t\le1)
$$
and zero elsewhere. Then $0\le g\le1.44$. For instance on
$[b,S/2]$ use $t/S\le1/2$ and $\ln(1/b)<.36$ in the upper
bound, and on $[S/2,1]$ the logarithm is nonpositive.
For $b<u,v\le1$ we have
$$
                          g(u)v+g(v)u\le2 .
$$
In fact $f(t)=g(t)/t$ has derivative $-2/(t^2(S-t))$.
At fixed $u$ the minimum of $2/(uv)-f(u)-f(v)$ is attained at
$v=S-u$ using the one-sided extension to $b$, by the sign
of $2v^{-2}(1/(S-v)-1/u)$. Substitution gives zero.

Use bins $(s,s+.00005]$ for $s=b,b+.00005,\ldots,.99995$ and set
$$
        a_s=\max(.3000,1.20005-s).
$$
For an integer $n$, let $T(n)$ be the sum of the exponents
$\log_X q$ of its distinct prime divisors above $X^a$.
Let $M_s(n)$ sum the following weights over distinct prime
divisors with exponent $v\in(a_s,a]$. Use weight one if
$a_s\ge1/3$, otherwise use
$$
             \min\left(1,\frac23+\frac{v-1/3}{1-3a_s}\right).
$$
These weights are nonnegative. Put
$$
       W(t,n)=g(t)T(n)+\sum_s\mathbf1_{s<t\le s+.00005}M_s(n).
$$
We claim
$$
           W(U,x')+W(V_*,x)\le2\mathbf1_{E_0}+o_{L^1}(1).
                                                                  \tag{14}
$$
Any positive contribution forces the largest exponents to
sum to at least $1.20005$, and both primes survive division by
$g_i$. Hence the reduced cofactor product is at most
$25X^{.79995}<X^{.8-\delta}$. Ignore exponents above one and
those within $O(1/\ln X)$ of the finitely many cutoffs, at
vanishing probability by counting multiples and Mertens.
If both exponents exceed $b$, neither site can have another
prime above any $a_s$, and the bound follows from the symmetric
inequality for $g$.

Otherwise assume $U>b$ in bin $s$, the reverse case being
identical. Only $W(U,x')$ can contribute. If $T(x')=0$ there
are at most three counted primes. Three require $a_s<1/3$,
and then the sum of the three affine weights before clipping is
at most two because their exponents sum to at most one up to
$O(1/\ln X)$. Thus $M_s(x')\le2+o(1)$. If $T(x')>0$ there is
at most one counted medium prime since $.5+2a_s>1$. If its
exponent exceeds $1/3$ then $T(x')\le2/3+o(1)$, giving
$W\le1+1.44(2/3)+o(1)$. For a smaller counted prime
$W\le2/3+1.44(1-.3)+o(1)$. With no medium prime $W\le1.44+o(1)$.
This proves (14).

By the sum of prime exponents,
$T(n)=1-\sum_{Z<q\le X^a,\ q\mid n}\log_X q+o_{L^1}(1)$
on the scan, also after translation. The smaller primes and
repeated powers have mean $o(1)$ in this normalization by
counting multiples. Thus the correlation estimate replaces
$T$ by $1-a$ and $M_s$ by its Mertens mean in (14).
On $(b,1]$ the limiting marginal measure of either exponent is
$dt/t$ by uniqueness of the prime and the same count.
Reflection about $S/2$ gives $\int_b^1 g(t)\,dt/t=2\ln(1/b)/S$.
Consequently the lower bound for (13) is
$$
   \frac{2(1-a)}S\ln(1/b)
    +\sum_s\ln\frac{s+.00005}s
      \overline M_s-o(1).
$$
Here $\overline M_s=\ln(a/a_s)$ for $a_s\ge1/3$. Otherwise
integrate the weights against $dv/v$, splitting at
$r_s=2/3-a_s$, to obtain
$$
 \overline M_s=\ln(a/r_s)+\frac23+
     \left(\frac23-\frac1{3(1-3a_s)}\right)\ln(r_s/a_s).
$$
The constant exceeds $.31106$ by the following integer check,
in units of $1/20000$ for prime exponents. It sums positive
terms in the series for $2\operatorname{arctanh}((x-y)/(x+y))$.
Here the argument has magnitude at most $1/3$, so the error
of the lower approximation in units of $1/Q$ is below 50
including 40 roundings and the tail
$2Q(1/3)^{81}/(1-1/9)$. The upper approximation is used
for the negative coefficient.

```python
Q = 10**25
def lower(x, y):
    assert y <= x <= 2*y
    return sum(2*Q*(x-y)**k // (k*(x+y)**k) for k in range(1, 80, 2))

d = 20000
b = 14001
n = d*Q*lower(d, b)//(d+b)
for s in range(b,d):
    t = max(6000, 24001-s)
    if 3*t >= d:
        M = lower(d, 2*t)
    else:
        # r=2/3-t/d, x=1-3t/d
        h = 2*d-3*t
        M = lower(3*d, 2*h)+(2*Q)//3
        M += (d-6*t)*(lower(h,3*t)+50)//(3*(d-3*t))
    assert M >= 0
    n += lower(s+1, s)*M
assert 100000*n > 31106*Q*Q
```

### Consequence at frequency one

Thus for almost every strict pair, the mean over legal steps,
anchors and depths of the **absolute** row harmonic in (12)
with $\mathbf1_{E_0}$ removed is below $.6890$ for all large
scales. This follows by the triangle inequality on the complement.
Both references and the true omission rotations are permitted.
For the ordinary signed partial trial the comparison with the
omitted cosine therefore gives an averaged gain above $.1459$
at both references, by $\rho=\exp(-1/(8\ln2))$ in
[Poisson (1)](paired-poisson.md). Sections 9–10 retain more of
the actual terms with the same numerical bounds.

## 8. Extending (12) through the late linear depths

In fact (12) and §7 hold all the way up to $(1-\delta)m$ in
place of $(\Lambda-\delta)m$. Likewise (3) with a fixed nonzero
$l_j=l$ works on this extended range if we remove the disclosure
of $b_1$, retaining $b_2$ and all logarithmic probes, valuation
and sign data. The mark is always at input 1 in this assertion.
One may disclose $B_1=b_1/\ell_1$ and the dyad of $\ell_1$ on
the retained event $E_*$ at each fixed tolerance. The precise
choice of the hidden prime then depends on that tolerance.

Here are the changes. Throughout use Selberg cutoff $X^s$ with
$s=\min(\delta/100,\alpha/4)$, and retain the marker choices
of §2. All preceding estimates allow this, changing the implied
constant in the mass bound. In (6) extend the lower endpoint
to $X^{-\Lambda+\delta/3}$ by the very same proof, and split
the depth sets also at $(\Lambda-\delta/2)m$. Every nonempty
signed coefficient sum $\omega$ on the last range now satisfies
$$
        X^{-1+\delta/2}<|\omega|\ll_l X^{-\Lambda+\delta/2}.
$$
At high log frequencies (7) still applies. At low frequencies
we can sum absolute values at fixed $B_1,b_2$ and dyad for
$\ell=\ell_1$, as follows.
Write the row
$r=r_0+P_0v$ before imposing $\ell\mid W_1$, with
$P_0=[B_1,b_2][d,e]\le X^{.8-\delta+2s}$. At the sieving
primes the weights and classes are unchanged, since they are
all below $\ell$. The upper bound from (1) restricts $\ell$
to an interval. Being the largest eligible marker within the
band gives another interval test, once prime divisors of
$B_1b_2$ are excluded and the other marker is held fixed.
On the second site any restriction depending on divisibility
by $\ell$ is unchanged since $\ell\nmid b_2$. By (4) and
the low log argument there, all remaining restrictions and
gates that involve the first marker depend only on
$\ell,r\bmod 2^{\kappa m+o(m)}$, at cost $X^{2\kappa+o(1)}$.
This includes the valuation requirements on the cofactor
and the deterministic label-slope and determinant tests.

In the expression for the extended totient omit the term of
size $|\omega|\varphi(g_1 B_1)(\ell-1)\ll X^{-\delta/2+o(1)}$,
using $g_1\le d_0$ and $b_1\le X^{.8-\delta}$. For the
reciprocal term take
$$
 T_v=\pm\omega\varphi(g_1 B_1)W_1/B_1=T_0+\nu_* v,\qquad
 X^{\delta/3}\le |T_v|\le X^{.07},\qquad
 |\nu_*|\le X^{-\delta/2+2s+o(1)} .
$$
Here we used the Mertens bound, the slope $H_1=d_0/g_1$
and the bound for $P_0$.
Expand the last condition $\ell\mid W_1$ on the progression
by additive characters, each with coefficient of modulus
$1/\ell$. The first term in
$$
   \widetilde\varphi_1=\varphi(g_1 B_1)
        (W_1/B_1-W_1/(B_1\ell)-(\ell-1))
$$
contributes to a linear twist independent of $\ell$. This is
also true of all other affine terms except $T_v/\ell$.
At the nonzero frequencies the progression phases have slopes
$\beta'+(a+\nu_*)/\ell$ with $1\le a<\ell$. Across all distinct
$(a,\ell)$ their circular spacing is $\gg X^{-2\sigma}$ since
the rational parts are reduced and $|\nu_*|\ll X^{-3\sigma}$.
The nearest to zero costs $O(X^{-\alpha}N/P_0)$, the rest
$O(m X^{2\sigma})$ by geometric summation. Both save powers
relative to $N/P_0$ since $P_0\le X^{.8-\delta+2s}$.

For the zero frequency sum over primes first at fixed $v$,
with weights $1/\ell$. The allowed interval of primes in a
dyad is subject only to the fixed residue restriction, apart
from $O(m)$ exclusions costing $O(m X^{-\alpha})$.
[Carry Density Lemma 1](carry-density.md#2-an-exponential-sum-over-primes)
applies since $|T_v|/\ell$ lies between fixed positive powers
of the prime scale. That estimate allows an extra arbitrary
linear twist in $\ell$. Indeed every derivative used for
the integer sum has order at least two. In Type I the added
term is linear in the free variable, and in Type II after
Cauchy and expansion the difference is still linear in that
variable. Thus the extra residue restriction can be imposed
by additive characters with total coefficient cost one.
Partial summation supplies the reciprocal weight.

All terms save a power for sufficiently small $\kappa$ chosen
last. Summing in $B_1,b_2,d,e$ costs only the reciprocal divisor
sums in Pair Middle (6), with the powers of $m$ from the sieve
coefficients and choices of dyads absorbed. Thus (9) holds
in this range with the modified disclosures, proving both
assertions by the same product argument. In the transfer
of §6 no cofactors were given at any depth. The caveat
about $b_1$ is necessary by Pair Middle §8.

## 9. Restoring many further complete inputs in both near columns

Fix the tolerance in §2 to be $\epsilon=10^{-5}$ and use the
cutoff of §8. Write $E_*$ for the retained event, including
the valuation caps, at $x,x+h$. Uniformly
$$
          \Pr_r(E_0\setminus E_*)\le10^{-5}+o(1).
$$
Use §6 with upper endpoint $(1-\delta)m$ and require further
$$
                    \sqrt m\ln m=o(w).
$$
The following enhancement holds with $E_*$ in (12).

In each near column $u=0,1$ one may specify a list of distinct
physical offsets $v\ne0$ at which
$$
         x+uh+v=a p,\qquad p\ \text{prime},\quad
         \prod_{q\le m} q^{\nu_q(a)}\le m^2,\qquad p_*\nmid a .
                                                               \tag{15}
$$
Here $q$ denotes a prime and $p_*$ the step prime.
Use only positions with $1\le v+j\le L$ for every $j\in\mathcal J$.
Give each list of pairs $(v,a)$ **in full**, in addition to
the data in §6. Each list may contain at most $\lfloor\sqrt m\rfloor$
entries. The product of all $a$ in both lists together must be
at most $X^\zeta$ for some sufficiently small fixed $\zeta>0$.
The lists can be selected by any rule on the original trial,
even one using the whole row, and are held fixed across the
depths. Empty lists are allowed.

Restore each listed slot at its original coefficient at each
start, replacing any previous band contribution there. One may
instead retain just a subset of its individual proper-divisor
terms, counting each at most once. The subset may depend on all
the extended data. Keep it fixed throughout the depth interval,
or impose the budget (16) below on varying choices. Use any
mask on the formal indices in the decomposition below, decided
from these data. The result is still (12) with $E_*$ and all
the new data and terms.

In particular for almost every strict pair the **.6890** bound
of §7 holds with these terms restored. Indeed (13) exceeds
$.31106$ with fixed slack, so even the extra $10^{-5}$ loss
fits. There is an absolute $c>0$ allowing at least
$\lfloor c\sqrt m\rfloor$ listed positions in each near column
on $1-o(1)$ of all trials. To see this let $j_0=\max\mathcal J$
and use the supply of [Linear Density §1](paired-intact-linear-density.md)
at $t-j_0$ with factor parameter $\epsilon_1<\zeta/8$,
slot interval $[.35m,.65m]$, separation parameter one and
$\lfloor 2c\sqrt m\rfloor$ positions. Use the two near
columns. The required prime restrictions and (15) hold and the
total product is at most $2^{4\epsilon_1m}$. A slot of index
$i$ there has $v=i-j_0$, so only one slot per column needs
removal for $v=0$. All others remain in range throughout.
The translation of the anchor by $j_0=O(m)$ costs $o(1)$.
The supply is uniform for each fixed row and step.
One may leave the entire trial unchanged on failure since
the total average cost is $o(1)$.

### Affine dependence at a fixed list

The point is that in §§3–6 any **prescribed** linear
twist on a row progression costs no additional power. At a
listed input $z=ap$, on a genuine row $p>P$, $p\nmid a$.
The divisor arguments in the proper-divisor sum are of the
forms $d$ and $dp$ for $d\mid a$. The conditions of properness
and coprime complementary divisor are determined by the list.
In any given subset the terms of the first type have some
constant total $C_0$ and the second type have total
$C_1(p-1)$. Both $C_i$ are integers in $[0,a]$ since
$\sum_{d\mid a}\varphi(d)=a$. Each choice extends to
the affine expression
$$
                  C_0+C_1(z/a-1).
$$
For complete inputs this is also the ordinary extension
$zF_P(a)-\chi_P(a)-\varphi(a)(z/a-1)$.

In a signed product term of §6 the masks can differ between
depths subject to
$$
             w\cdot\#\{\text{positions with varying masks}\}
                                      \le\zeta m.               \tag{16}
$$
Impose this on each transcript. Sum all the chosen terms
with the original dyadic factors. At a varying position each
of the two resulting coefficients is an integer divided by
$2^{v+j_0}$, up to sign, with absolute numerator at most $2^w a$.
At a fixed position first sum the signed powers, using the
common signed support for all positions and just the two
original integers there. Thus the number of possibilities for
the resulting affine terms together at a fixed list and signed
support is at most
$$
             X^{o(1)} 2^{2\zeta m}\prod a^2
                                    \le X^{4\zeta+o(1)}.
$$
The factor $X^{o(1)}$ allows specifying which positions vary.
The number of possible lists is at most $X^{\zeta+o(1)}$,
since the positions cost $\exp(O(\sqrt m\ln m))$ and the
number of choices of the $a$ with the product cap is bounded
by $X^\zeta\prod\sum_{a\le X}1/a$ over the positions.

Apply the positive product as in §6, summing over these lists
before returning to the genuine rows. For each list impose just
$a\mid x+uh+v$ at every listed position in addition to the earlier
conditions. At fixed list this is an intrinsic periodic function
of $x$, either zero or the indicator of one congruence class.
It may be included in the near array in the transfer of §6,
since expanding it on a row progression costs at most one in
absolute Fourier sum. Thus (11a) of Cofactor Entropy keeps the
same power saving after the added affine phases, and the same
pointwise norm bound holds. For a given list, remove the old
bands at its positions before applying this estimate. This is
still a prescribed array affine on the $Q_*$ classes. Restrict
also the final slots restored by reports to avoid double counting.

The cost $X^{5\zeta+o(1)}$ is affordable in the union bound
and summation over all nonconstant terms. More explicitly,
take $\zeta$ small enough that $20\zeta$ is below both the
exponent of the exceptional proportion and the saving in the
individual means given by the transfer in §6, at fixed tolerance.
All possible new arrays for that transfer have now been
enumerated before seeing the gap. After transfer, at a fixed
message and report pattern, the extended logarithm transcript
is split by paths as before. The choices of subtotals are then
fixed, even if the entire rule varies with the anchor and gap.

### Controlling the constant term

The cost in the constant term must be $\exp(o(w))$. We prove
this without any disjointness requirement between the two
columns. For each $u$ let $Z_u(r)$ count the single-column
lists, retaining the product cap and the constraints on the
prime factors of $a$ in (15), but testing just $a\mid x+uh+v$
on the row. We claim
$$
               \mathbb E_r Z_u^4\le\exp(O(\sqrt m\ln m)).       \tag{17}
$$
In a quadruple first fix the positions, and at each occurrence
the part of $a$ supported through $m$. This costs at most the
right hand side. Discard all divisibility tests for these small
parts. At a position shared by several lists let $b_v$ be the
lcm of the remaining parts. For a given $b_v$ there are at most
$\tau_0(b_v)^4$ possible tuples of these parts, with $\tau_0$
the divisor function. At different positions in this column
the $b_v$ are automatically coprime if the conditions are
compatible, because their primes exceed $m$. They are also
coprime to $d_0$. The combined stride $\prod b_v\le X^{4\zeta}$
is less than $N$. Hence the probability of all divisibilities
is at most $2/\prod b_v$. Finally
$\sum_{b\le X}\tau_0(b)^4/b\ll m^{O(1)}$ by the Euler product.
This proves (17).

The positive report total in §6 has bounded fourth moment by
the same binomial argument using moments through $12J$ and
$\binom zd^4\le\sum_{i=d}^{4d}16^i\binom zi$. The fourth
moment of the mass of $\mu$ is polynomial in $m$ by Pair
Deficit §4. By Hölder with (17), the constant term over all
lists and patterns is bounded by $\exp(O(\sqrt m\ln m))$
per message. Here $Z_0 Z_1$ upper bounds the number of
pairs of lists, allowing the separate product caps in place
of the joint one. All message costs included, this is
$\exp(o(w))$. Jensen as in §5 now gives the stated conclusion
on $E_*$, keeping the fixed tolerance. On the true event the
list actually used is always among the positive summands.
This explains why the selection itself can depend on the row
without a rule visible to the observer.

## 10. Further simultaneous restorations

We can strengthen §9 at the same numerical bounds. Put
$B=\ln m$ and choose an integer $J_1$ satisfying
$$
               B=o(J_1),\qquad wJ_1=o(m).
$$
For example one may take $w=\lfloor\sqrt m B^2\rfloor$ and
$J_1=\lfloor\sqrt m/B^3\rfloor$. Fix $0<\xi<1$. In the
remaining slots of the two near columns, with the original
signs and coefficients, keep the union of the following
terms, avoiding duplicates.

* Keep the full inputs at $k\le(2-\xi)B$ and $L-J_1<k\le L$.
* Keep every proper-divisor term with divisor $d\le2^{J_1}$
  in every slot.
* Keep all terms whose complementary divisor has a prime in
  $(P,P+\xi_0m]$ for a sufficiently small fixed $\xi_0>0$.
  A shorter such band can be prescribed separately in each slot.

This is simultaneous with the complete prescribed opposite
columns, extra complete inputs from §9, the entire marked
slot and both reference choices. In particular it continues
to give the bound below $.6890$ with the true omission
unit or its conjugate included. The rest of the middle of
the near columns is unresolved.

### Longer reports

In §6 we may test divisibility of $O(w)$ prescribed affine
forms at each prime through $2^{4J_1}$ and also give
$r\bmod D$ for any $D=X^{o(1)}$. Use these reports
throughout the same depth interval. The extra residue costs
only a subpower by direct splitting with the sum of indicators
equal to one. We give the details of the positive expansion.

As in §6 first give the exact small-prime residues through
$m/B$, and group the remaining primes geometrically by
$\ln q$ in bands $(U/2,U]$ starting with $U=4J_1\ln 2$
and halving. The last group is cut at $m/B$. There are
$O(B)$ groups, and each has total independent hit probability
$O(w)$ by Mertens. Remove deterministic answers as before.
In each group truncate the patterns at $J_2=\lceil Cw\rceil$
positive hits, and use the same even Bonferroni majorant of
order $2J_2$ on the proposed misses. Here $C$ is sufficiently
large. Multiply the nonnegative majorants across groups.

For a group with $z$ hits the total majorant is at most
$1+E(z)$ with
$$
          E(z)=\sum_{l=0}^{J_2}
                    \binom{2J_2+l}{l}\binom z{2J_2+l}.
$$
In the independent model $\mathbb E\binom zi\le(C' w)^i/i!$.
Thus the probability of $z>J_2$ and $\mathbb E E(z)^4$ are
$O(e^{-w})$, by the fourth-power estimate in §9 and the
choice of $C$. The product of all $1+E(z)$ therefore has
bounded fourth moment by independence. All these estimates
transfer by CRT. Indeed the total absolute cost even through
the fourth moments is at most
$$
      \exp\left(O\left(J_2\sum_U (U+\ln w)\right)\right)
                    =\exp(O(wJ_1))=X^{o(1)}
$$
since $U\gg B$ even in the final group. In each factor count
ordered choices of primes and hit classes, allowing the
exponential-in-$J_2$ binomial coefficients as well. The cost
bounds both the rounding errors and the number of terms.
Products of congruence indicators yield either zero or one
class with modulus $X^{o(1)}$. A union bound suffices for the
discarded true rows. This proves the report extension with
the same transfer and Hölder bounds.

### Application to actual terms

The larger band also works by the transfer in §6. Its common
period satisfies
$$
        Q_*=\prod_{P<q\le P+\xi_0m}q=X^{\xi_0/\ln2+o(1)} .
$$
Take $\xi_0$ small enough to absorb the resulting factor
$Q_*$ before (11a) of Cofactor Entropy, then reduce $\zeta$
in §9 as needed. The identity giving the band at input $z$,
for upper cutoff $P'$, is
$$
     V_P(z)-V_{P'}(z)
       =z(F_P(z)-F_{P'}(z))-\chi_P(z)+\chi_{P'}(z).
$$
Use it on the slots where no complete input is already kept.

For the final slots and both true omissions keep through
$L+2J_1$ and use
$$
              V(z)=z(F_P(z)-F_{2^{4J_1}}(z))-\chi_P(z)
                                      +O(Xm2^{-4J_1}).
$$
Indeed at most $O(m)$ larger primes can divide $z$. Freeze the
prefactor at row zero, at cost $O(Nd_0)$ per input. The total
turn error is
$$
   O\left(X2^{-L-2J_1}+
        2^{J_1-L}(Nd_0+Xm2^{-4J_1})\right)=o(1).
$$
Every reference remains a known rotation. The union of all
positions here uses $O(w+J_1)=O(w)$ affine forms per prime.

For small divisors it suffices to treat slots $k\le4J_1$,
since $\sum_{d\le2^{J_1}}\varphi(d)\le2^{2J_1}$ up to an
absolute factor. At each of the $O(w)$ physical addresses
obtain the prime valuations through $2^{J_1}$, including also
the primes in the band. For $q\le m/B$ give the row modulo
the least power of each $q$ exceeding $m^{10}$. The product
is subpower by prime counting. On the original rows averaged
over anchors the probability of any divisibility by these
powers is $o(1)$, by ordinary counting at fixed row and
a union bound. For $q>m/B$ the chance of any square hit
is $O(wB/m+w2^{4J_1}/X)=o(1)$ by the same count and
$\sum_{q>m/B}q^{-2}=O(B/m)$. The other valuations are thus
available from the reports. These suffice to test each
$d\mid z$ and the required complementary divisor conditions,
including nonoverlap with the band. All terms already covered
by complete inputs are excluded from this calculation.

Finally the full initial slots follow by the argument of
[Gap Correlation §6](paired-gap-correlation.md). Choose
a fixed integer $a$ with $\sum_{i=1}^a 2^{1-i}>2-\xi/2$.
For an ordinary translated input $z$ at a fixed row,
$$
       \nu_2(\varphi(z))\ge
          \sum_{\substack{3\le q\le X^{.1}\\q\mid z}}
                                \min(a,\nu_2(q-1)).
$$
The sum is over primes. Its mean exceeds $(2-\xi/2)B$
by Mertens in fixed dyadic classes. Its fourth centered
moment is $O_a(B^2)$ since CRT through products of four
primes gives total rounding $O_a(X^{.4}/X)$ in the comparison
with independent divisibilities. In the independent centered
expansion each index must occur at least twice. Thus outside
a set costing $O_\xi(B^{-2})$ per slot, the totient vanishes
at its required precision. Sum this error at each individual
start over $O(B)$ slots, then average over the depths.
The remaining $zF_P(z)-\chi_P(z)$ modulo $2^k$ is known
from prime hits and $z\bmod 2^{k+1}$, since the denominator
of $F_P(z)$ divides $\Pi$. These are permitted reports.

All the stated approximation losses here are in ordinary
averages of bounded units on genuine rows. They are paid
before the positive extensions, and remain negligible inside
the mean absolute row estimates. This proves the restorations.
No estimate in these arguments controls the entire unlisted
middle of either near column.

## 11. An estimate without determinant conditions

Here is a variant of (7) that allows further logarithmic
probes on the restored actual inputs. We state it also for
independent use with arbitrary additional twists.

Fix $A\ge1,\ t>0$ and an integer $r\ge1$. In this section
$r$ denotes the number of forms. Take integer affine forms
$L_i(n)=a_i+c_i n$ with $a_i$ odd and $1\le\nu(c_i)\le\delta_1m$.
Take characters $\psi_i$ of dyadic units of conductors
dividing $2^K$, $K\le Am+O(1)$. As in §3 take dyadic
integers $A_i$ with
$$
          \psi_i(1+z)=e(2^{-K}A_i\log(1+z)),
                               \qquad z\in4\mathbb Z_2.
$$
Let
$$
   R(y)=\sum_i\frac{A_i c_i}{L_i(y)},\qquad
   B(y)=\prod_i L_i(y),\qquad N(y)=R(y)B(y).
$$
Write $v$ for the minimum valuation of the coefficients of
$N$, allowing infinity if it vanishes. Define
$F(n)=\prod_i\psi_i(L_i(n))$. For sufficiently small fixed
$\delta_1>0$ the following holds.

* $F$ has period $2^{\max(2,K-v)}$.
* Given any fixed $\kappa>0$, if $K-v\ge\kappa m$, then for
  all $T\ge X^t$, any interval $I$ of at most $T$ integers
  and all real $\theta$,
  $$
           T^{-1}\left|\sum_{n\in I}e(\theta n)F(n)\right|
                                         \ll X^{-c}             \tag{18}
  $$
  for a fixed $c>0$. Here $\delta_1$ is taken sufficiently
  small also in terms of $\kappa$.
* For an additive twist of reduced denominator $2^j$ with
  $bm\le j\le(t-b)m$, $0<b<t/2$ fixed, (18) holds
  unconditionally for sufficiently small $\delta_1$.

For finite $v$ write $R_0(y)=2^{-v}R(y)$ and
$R_0(y+x)=\sum_{i\ge0}u_i(y)x^i$. The Taylor coefficients are
integral at each integer $y$ since $B(y)$ is odd. For increments
$z$ divisible by four the phase of $F(y+z)/F(y)$ in turns is
$$
             2^{-(K-v)}
                 \sum_{i\ge1}\frac{z^i}{i}u_{i-1}(y),
$$
by integration of the logarithmic derivative. This proves
the period, including $v=\infty$ by using the zero derivative
directly. The last assertion follows from the first two by
taking $\kappa=b/2$. Below that threshold every complete
interval of length $2^j$ has sum zero by translation through
$2^{j-1}$, and the incomplete interval is negligible.

Suppose now $K-v\ge\kappa m$. At zero one of
$u_i=u_i(0)$ for $0\le i<r$ is odd by multiplication by $B$.

Write $B(y)=\sum_{i=0}^r b_i y^i$. The recurrence
$$
         \sum_{i=0}^r b_i u_{n-i}=0\quad(n\ge r)
$$
reverses at valuation loss at most $\nu(b_r)\le r\delta_1 m$
per step. Thus
$$
          \min_{d\le i<d+r}\nu(u_i)\le d r\delta_1 m .
$$
Indeed if all of these coefficients had higher valuation
the recurrence forces all the first $r$ coefficients even.
It follows that the integral polynomial
$$
                 P_d(y)=B(y)^{d+1}R_0^{(d)}(y)
$$
has degree at most $r(d+1)$ and some coefficient of valuation
at most $dr\delta_1 m+O_{d,r}(1)$. In the series for
$R_0^{(d)}$ the corresponding coefficient is $u_i$ times a
product of $d$ integers at most $d+r$, and multiplying by
$B^{d+1}$ preserves the minimum valuation of coefficients
since that polynomial has unit constant term.

Take $s=\lfloor m\min(t,\kappa)/10\rfloor$ and
$d=\lfloor(K-v)/s\rfloor-2$, so $1\le d\le D=\lceil20(A+1)/\min(t,\kappa)\rceil$.
Use $d$ van der Corput steps with shifts $h_i=2^s w_i$,
$1\le w_i\le 2^s$. As in §3 they cost only fixed
constants and the error $O(2^{-s})$ per step before roots,
since $2^{2s}\ll T$. Discard shifts with $\nu(w_i)>s/(2D)$
at a power cost. Write $H_0=\prod h_i$ and
$$
                K'=K-v-\nu(H_0),\qquad
                  3s/2\le K'<3s .
$$

For $q=\lfloor s/2\rfloor$ and $z=2^{K'-q}l$ the ratio of
the differenced summand at $y+z$ and at $y$ equals
$$
       e\left(\frac{l H_{\rm odd} R_0^{(d)}(y)}{2^q}\right),
             \qquad H_{\rm odd}=H_0/2^{\nu(H_0)} .
$$
To check this, first take the ratio in the undifferenced
summand. Apart from the affine term its phase is
$$
     2^{-(K-v)}\sum_{i\ge1}\frac{z^i}{i} r_{i-1}(y)
       \qquad\text{where}\quad
       R_0(y+x)=\sum_{t\ge0}r_t(y)x^t .
$$
This follows by integrating the logarithmic derivative
on $4\mathbb Z_2$. Each $r_t$ has integral Taylor expansions
near every integer by the binomial theorem. Hence its
$d$-fold mixed difference is divisible by $H_0$, as each
surviving monomial contains all shifts. All $i\ge2$ now
drop out since $i(K'-q)-\nu(i)\ge K'$. For $i=1$ divide
the mixed difference by $H_0$ to get $R_0^{(d)}(y)$ modulo
$2^s$ by taking the degree-$d$ term, as asserted.

In particular the differenced summand has period $2^{K'}$.
Inside a complete period the displayed ratio and the congruence
$R_0^{(d)}(y)=P_d(y)/B(y)^{d+1}$ imply that only classes
$P_d(y)=0\bmod 2^q$ can contribute.
Choose $\delta_1<.001\min(t,\kappa)/(Dr)$. Then the
coefficient bound and the Vandermonde argument of §2 give
a power saving for the surviving fraction of residues. The
incomplete period costs $O(2^{3s})\ll T X^{-t/2}$. Taking
the bounded number of roots proves (18).

## 12. Simultaneous logarithmic probes at additional listed slots

Fix a constant $C>0$ and a positive integer $R$. In §§9–10
select up to $R$ additional positions from the lists, each with
$a\le2^{C\sqrt m}$. Allow both $V(z)$ and $\varphi(z)$ there
as extra labels for the joint logarithmic probes through $Am$.
The observer may also see their signs modulo four after removing
the powers of two, and their valuations. Use the same $o(m)$
total budget for logarithmic digits, with arbitrary interleaving.
The choice of positions can itself be given in the list. Take
$\xi_0,\zeta$ sufficiently small depending also on $C,R$.
The same numerical conclusions hold. In the supply of §9
the cofactors satisfy this size bound for some fixed $C$,
and the first-harmonic estimates below are independent of
$C$ in their saving exponents.

The extra affine labels, expressed on their divisibility
classes, are
$$
        \varphi(a)(z/a-1),\qquad
          z F_P(a)-\chi_P(a)-\varphi(a)(z/a-1).
$$
A constant label can be read from the list and ignored.
After multiplication by $a$, every nonconstant slope in $r$
has valuation $O_C(\sqrt m)$, using $\nu(d_0)=3$.

### Separating the two original sites from the extra ones

In §2 impose the determinant tests also between each original
form and **every possible** extra nonconstant form above,
regardless of selection. Use the integral forms after the
displayed scalings. The extra forms have $X^{o(1)}$ choices,
in fact $\exp(O_C(\sqrt m))$, counting all $a$, all physical
offsets and both near columns.
As in (4), the quadratic coefficient in the original marker
is $\pm B_i a_i$ times the scaled extra slope. Thus the same
argument discards only
$\exp(O_C(\sqrt m))(X^{-\alpha}+2^{-\Omega(L)})m^{O(1)}=o(1)$
additional mass, using here the local valuation scale $L$ of §2.
The tests are unchanged by translating the origin and use
only the same low precision in the late marker in §8.
They do not require any separation among the extra labels
themselves. Cap the valuations of the actual extra nonconstant
labels at $L'=100L$, also at cost $o(1)$ on the original rows
by the single-class bound and the same count of candidates.

As in §9 we work at a fixed list in each nonconstant term.
Impose divisibility by the selected $a$ with logs first.
This gives at most one class modulo $D_a=X^{o(1)}$. For
these labels split by valuations and signs, fixing a
progression of step $D_a2^{O(L')}$ to ensure them, at
subpower cost. After dividing by the powers of two the
nonconstant extra labels are odd affine forms with slope
valuations between two and $o(m)$, taking the step large
enough. The remaining list conditions can still be imposed
by an additive expansion of absolute cost at most one.

Fix one transcript path and its log frequencies from §4.
We need a power saving on the extended progression, with
arbitrary real additive twist. Take $\kappa>0$ sufficiently
small, as in §§4,8 but allowing fixed multiples of $\kappa$
in the residue costs there. Use a common logarithmic
denominator $2^K$ with $K=Am+O(1)$ integral and sufficiently
large. For each character of log frequency reduced to
odd numerator at position $k>0$, the coefficient $A_i$
of §11 has valuation $K-k-2$, by the unit $4/\log 5$.
Use zero for a trivial character.

### The character estimates

After intersecting with the original cofactor and sieve
progressions and the valuation and sign classes, the lengths
still exceed $X^{\delta/2}$ on nonempty classes as in §3.
All new step multipliers relative to either original
progression have valuation $o(m)$, by the cofactor caps
and squarefreeness of the sieve indices.

If a character of one of the four original labels has
$k\ge\kappa m$, use (18) with all characters combined.
Indeed in the common progression parameter homogenize
$N(y)$ of §11 to degree one less than the number of
forms, evaluating it at $(-a_i,c_i)$ for that label.
Only its term survives, giving the product of $A_i c_i$
and the determinants against all other forms. The latter
have valuation $o(m)$ by construction, including all
changes of variable and removal of powers of two.
Hence $K-v\ge\kappa m-o(m)$ in (18). The saving on each
class suffices by the absolute expansion bound as for (7).

Suppose next that all four original labels have $k<\kappa m$.
Evaluate the effective exponent $K-v$ of §11 for the **extra**
log product alone on the progression of step $D_a2^{O(L')}$
before imposing any of the cofactor and sieve tests for the
original pair. This exponent is independent of the first
prime marker $\ell_1$.

* If the exponent is at least $2\kappa m$, restriction to
  the common progression reduces it by $o(m)$ at most.
  In fact on substituting $n=n_0+bn'$ the cleared derivative
  numerator becomes $bN(n_0+bn')$. For a degree-$d$
  polynomial, translation by an integer preserves the minimum
  coefficient valuation by invertibility, and dilation by
  $b$ increases it by at most $d\nu(b)$. Here $\nu(b)=o(m)$.
  On adding the original characters, the extra numerator is
  multiplied by a polynomial with odd constant coefficient,
  preserving its minimum valuation. The added terms have
  coefficient valuations at least $K-\kappa m-2$.
  Thus (18) still applies to the combined character.
* Otherwise the extra product has period at most
  $2^{2\kappa m+O(1)}$ in its own progression index.
  Split by these residues before the cofactor sum. This
  costs at most $X^{2\kappa+o(1)}$ in additional classes
  independent of the markers. The four original logarithms
  have only low frequencies. We are therefore in the
  low-frequency proofs of §§4,8 with these extra progression
  indicators, each inserted by additive characters of
  absolute cost one.

This proves the power estimate needed in the transfer.
In the second case the extra periodic factor is fixed
before the late marker varies, so the prime summation
of §8 is unchanged. In the other cases the estimate
holds separately at every tuple after sieve expansion.
The gate costs remain subpower since the number of labels
is bounded. All margins used here can be fixed in terms
of $R,A,\epsilon,\delta$ before choosing $C$. Thus one can
first choose $\xi_0,\zeta$, then the constants in Linear
Density, and finally $C$ to cover every listed cofactor
in that construction. This completes the extension.
