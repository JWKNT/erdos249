# Prescribed long changes in the corrected Möbius sum

Two-input estimates give short changes in the cutoff a sharp law.
For a long change, many signed terms with overlapping binary digits may
contribute at once. We count cofactor labels on the same start using
simultaneous divisibility. The cost of specifying the other labels in a
weighted count is small enough to test one remaining totient against
exceptional sets of binary words.

## 1. Results

Use $m=\lfloor\log_2 X\rfloor+1$, $L=\ln X$, $b=\ln 2$, the
original odd pairing of gap $G$ and the consecutive interval $I$ of
$M=.078X+O(1)$ starts $t=3n-3+j$ in the
[disjoint test](paired-disjoint.md#1-the-statistic).
Use the [corrected formula](paired-mobius-correction.md) at cutoff
$Y_a=\sqrt X e^{-a/2}$ and write
$$
 B_a(t)=\sum_{h=1}^{2m}2^{-h}
      \big(F^*_a(t+G+h)-F^*_a(t+h)\big)\quad (a>0),
 \qquad B_0(t)=2^t(2^G-1)S\pmod1,
$$
where $S=\sum_{l\ge1}\varphi(l)2^{-l}$. The convention at zero
includes the original phase in the result. Set
$$
 \begin{gathered}
 (\ln m)^2\le R\le\frac{L\ln\ln m}{10\ln m},\quad
 r=0\ \text{or}\ (\ln m)^2\le r\le R-1,\qquad
 u=R-r,\qquad V(t)=B_r(t)-B_R(t),\\
 \rho=uR^2/L^2,\qquad \tau=\min(1,\rho).
 \end{gathered}
$$
All probabilities refer to $t$ uniform on $I$.

**Theorem 1.** There is an absolute $c_0>0$ such that if
$$
                 uR^3\le c_0 L^3,                                \tag{1}
$$
then uniformly for every union $U$ of at most $\exp(\sqrt R)$
circle intervals of total length at most $1/2$,
$$
                \Pr(V(t)\bmod1\notin U)\gg \tau .                 \tag{2}
$$
In particular this holds for **every prescribed pair** through
$R\le c_0^{1/4}L^{3/4}$, and for prescribed narrower bands at
larger $R$. At $r=0$ the bound applies to the error from the
original phase even when the expected number of contributing slots
grows like a sufficiently small constant times $L^{1/4}$.

For a finer statement put $K=\lceil4R\rceil$. A slot $(\nu,h)$,
$\nu=0,G$ and $1\le h\le K$, is occupied if
$$
          t+\nu+h=DPQ,\qquad Y_R<P<Q,\qquad
            P\le Y_r\ \text{if }r>0,                             \tag{3}
$$
where $P,Q$ are primes. This representation is unique and $D\le4e^R$.
For $0\le\lambda\le R$ put
$$
 \mathcal A_\lambda=\{\text{some occupied slot has }bh\le\ln D+\lambda\},
 \qquad p_\lambda=\Pr(\mathcal A_\lambda).
$$

**Theorem 2.** If $uR^3=o(L^3)$ then uniformly for unions $U$ of
at most $\exp(R^{1/4})$ circle intervals,
$$
 \Pr(\mathcal A_0,\ V(t)\bmod1\in U)=|U|p_0+o(\tau).              \tag{4}
$$
For each fixed Lipschitz function $f$ on the circle,
$$
 \mathbb E f(V(t))=(1-p_0)f(0)+p_0\int_0^1 f(x)\,dx+o_f(\tau).
                                                                    \tag{5}
$$
For each fixed $c>0$, uniformly for $0\le\lambda\le R$,
$$
       \Pr(\|V(t)\|>c e^{-\lambda})
                 =(1-2c e^{-\lambda})_+p_\lambda+o(\tau).      \tag{6}
$$
Here and throughout the range of (1),
$$
 p_\lambda\asymp\tau,\qquad
 p_\lambda=\frac{2u}{3bL^2}
      \big(R^2+Rr+r^2+3\lambda(R+r)\big)+o(\rho)+O(\rho^2)
                     \qquad (0\le\lambda\le R).                 \tag{7}
$$
The second estimate gives the constant for small $\rho$.
For large $\rho$ we have no asymptotic for the covering fractions
$p_\lambda$. In (4)–(6) these are arithmetic probabilities involving
only occurrence and cofactor size, with no binary digit tests.

## 2. Counts and truncation

Write $N_t$ for the number of occupied slots. We record the inputs
from the [comparison estimate](paired-mobius-comparison.md#4-the-first-and-second-counts).
For each slot, with $W_D=(R-\ln D)_+-(r-\ln D)_+$,
$$
 \Pr(\text{occupied with label }D)
   =\frac{2}{DL^2}(W_D+E_D)\ll\frac{u}{DL^2},
 \qquad \sum_{D\le4e^R}\frac{|E_D|}D=o(uR).                       \tag{8}
$$
The error bound is uniform in the slot. Also
$$
         \mathbb E N_t\ll\rho,\qquad
         \mathbb E N_t(N_t-1)\ll\rho^2+o(\rho).                 \tag{9}
$$
For $r>0$ the pointwise upper bound in (8) follows by summing the
prime count $O(X/(DPL))$ over the whole band for $P$, of reciprocal
mass $O(u/L)$. For $r=0$ use (4) and (7) of the
[single-cutoff law](paired-mobius-law.md), with parameter there
equal to $R$. Those two input estimates use only $R=o(L)$ and
$R\ge(\ln m)^2$. In particular the prime intervals have endpoints
$X^{1/2+o(1)}$ and the modular hyperbola sieve has the same power
saving. Omitting the diagonal $P=Q$ only decreases the pair bound.

For (7), the count with multiplicity has mean
$$
  \frac4{bL^2}\sum_{D\le4e^R}\frac{W_D}D(\ln D+\lambda)+o(\rho).
$$
Indeed the count of eligible offsets is $(\ln D+\lambda)/b+O(1)$,
below $K$, and (8) handles the error. Integral comparison gives the
displayed main term of (7), and (9) bounds the excess over
$p_\lambda$. For the two-sided order let $N'_t$ count occupied slots
with
$$
              R/4\le h\le R/2,\qquad
                     R/2\le\ln D\le3R/4.                        \tag{10}
$$
All of them contribute to $\mathcal A_0$ and $W_D\ge u/4$ there.
Thus $\mathbb E N'_t\gg\rho$ by (8), so Cauchy–Schwarz and (9)
give $\Pr(N'_t>0)\gg\tau$. The upper bound follows from (9).

Set $d(D)=2\varphi(D)$, $\epsilon_0=-1$, $\epsilon_G=1$, and
$$
             Z(t)=\sum_{\text{occupied }(\nu,h)}
                              \epsilon_\nu 2^{-h} d(D).
$$
Outside a set of probability $o(\tau)$,
$$
                       \|V(t)-Z(t)\|=o(e^{-R}).                \tag{11}
$$
Indeed the [input identity and smooth-number bound](paired-mobius-comparison.md#2-the-inputs-that-change)
exclude multiples of a prime square with prime above $Y_R$, and
integers supported on primes at most $4e^R$, at all $4m$ inputs
at cost $m^{-4+o(1)}=o(\tau)$. The remaining error after $K$ costs
$O(e^R2^{-K})$. At $r=0$ the omitted prefixes are integral and the
additional tail of the original series costs $O(X2^{-2m})$.
Furthermore, uniformly for $0\le i\le R$ such that $t+i\in I$ and
on the same good starts,
$$
                   \|V(t+i)-2^i Z(t)\|=o(e^{-R/2}).           \tag{12}
$$
For this, all input errors through $2m$ are integers, and after
shifting the start the only additional terms are from the last $i$
slots. The corrected input values on $[X,4X]$ are $O(Xm^C)$ by
expanding the fixed convolutions and bounding each summatory
reciprocal factor by $O(m)$, also for the prime extraction in the
correction. Hence the additional cost is $O(Xm^C2^{-2m+i})$.
The error from (11) before multiplication is in fact
$O(e^R2^{-K}+X2^{-2m})$, which suffices.

## 3. Cost of specifying other slots

Condition (1) gives
$$
                \rho R\le c_0 L,\qquad \rho\le R^{1/3}           \tag{13}
$$
for $c_0\le1$, since $\rho\le R^3/L^2$. Retain only starts with
$$
                   N_t\le R^{.35},\qquad N_t\le L/(3R).        \tag{14}
$$
The first exclusion costs $o(\tau)$ by Markov. The second costs
$O(\rho R/L)$, which is $o(\tau)$ in Theorem 2 and at most
$O(c_0)\tau+o(\tau)$ in Theorem 1, using $R=o(L)$ when $\rho<1$.

Let $\mathcal Q$ be all primes dividing any nonzero difference
of two slot offsets $\nu+h$. Their total logarithmic weight is
$O(RL)$, by multiplying the nonzero shifts within $K$ of
$0,G,-G$. Write $s(D)=\prod_{p\in\mathcal Q}p^{v_p(D)}$.
For $\rho\ge1/R$ use
$$
 \sum_{D\le4e^R}\frac{\ln s(D)}D
       \ll R\sum_{p\in\mathcal Q}\frac{\ln p}{p-1}\ll R\ln R.
$$
Indeed here $L\le R^2$ since $\rho\le R^3/L^2$. Split the sum on
primes at $L^3$, using the usual bound for the sum through this
point and the total logarithmic weight above it. By (8) the expected
sum of $\ln s(D)$ on occupied slots is $O(\rho\ln R)$, so excluding
sums above $R^{.36}$ costs $o(\tau)$. If $\rho<1/R$ simply exclude
multiple occurrences at cost $o(\tau)$ by (9). In either case, for
the retained lists $D_1,\ldots,D_k$,
$$
           e^{-R^{.36}}\prod_i D_i
                 \le [D_1,\ldots,D_k]\le X^{1/2}.              \tag{15}
$$
Here the brackets mean least common multiple. Any shared prime must
divide a shift, and the upper bound follows from (14) and
$D_i\le4e^R$.

We also exclude all starts with any occupied $D$ for which
$\Omega(D)>C\ln R$ or $\Omega(p-1)>C\ln R$ for some prime $p\mid D$.
For a sufficiently large absolute $C$ these $D$ have harmonic mass
$O(R^{-4})$. Indeed
$\sum_{l\le4e^R}(3/2)^{\Omega(l)}/l\ll R^{3/2}$, and in summing the
second exclusion one may charge $O(R/p)$ to each bad prime and
apply this estimate at $p-1$. By (8) this costs $o(\tau)$.
Each given $d(D)$ now comes from at most
$$
                     \exp(O((\ln R)^2\ln\ln R))                 \tag{16}
$$
retained labels, by the
[prime-factor allocation argument](paired-mobius-comparison.md#5-counting-the-distances-for-one-input).
Indeed at most $O((\ln R)^2)$ prime factors of $\varphi(D)$ have
to be distributed among $O(\ln R)$ local totients, and fixing a
local totient and exponent fixes the prime.

Here is the counting consequence. Suppose an event on retained
starts designates at least one occupied slot. Given a choice of all
$k$ occupied slots, a designated index $j$ and every other label,
suppose the allowable $D_j$ have harmonic mass at most $W$. Then
$$
        \Pr(\text{event on retained starts})
                        \le \tau W\exp(O(R^{.36})).                   \tag{17}
$$
In fact the simultaneous conditions
$D_i\mid t+\nu_i+h_i$ put $t$ into one class modulo the least common
multiple or are inconsistent. By (15) the proportion of starts is
at most $O(e^{R^{.36}}/\prod_i D_i)$. One may now drop all primality
conditions, sum each other label with cost at most $O(R)$, and
sum over at most $k(2K)^k$ choices of slots and designated index.
For $\rho\ge1/R$, the bound $k\le R^{.35}$ absorbs all these costs
and the factor $1/\tau$ in (17). For $\rho<1/R$ there is only a
single occupied slot, so use (8) directly, which gives $O(RuW/L^2)$
after summing the slots.

## 4. Uniformity from one large label

Write $T(x)=2x\bmod1$. For a union $U$ of at most $A$ intervals,
consider either of the choices
$$
 \begin{array}{c|ccc}
       & A & H & q\\ \hline
   \text{Theorem 1}&\exp(R^{1/2}) &\lfloor R/10\rfloor&
                                      \lceil 3R^{1/2}\rceil\\
   \text{Theorem 2}&\exp(R^{1/4}) &\lfloor R^{.63}\rfloor&
                                      \lceil 3R^{1/4}\rceil .
 \end{array}
$$
For any fixed $\eta>0$ there is a union $\mathcal E$ of at most
$$
              O_\eta(2^{H+q} e^{-c_\eta H/q})                 \tag{18}
$$
dyadic cells of level $H+q$ such that if $x\notin\mathcal E$ then
$$
          \left|\frac1H\sum_{i=0}^{H-1}\mathbf1_U(x_i)-|U|\right|
             \le\eta
      \quad\text{whenever }\|x_i-T^i x\|<2^{-q}.                 \tag{19}
$$
For the upper and lower tests, enlarge and shrink $U$ by $2^{-q}$
then round outwards and inwards to cells of level $q$.
The resulting measures differ from $|U|$ by $O(A2^{-q})=o(1)$.
On a uniform binary word of $H+q$ bits, group the starting positions
of the $q$-bit tests by residue modulo $q$. Within each class the
tests use disjoint bits. The binomial tail bound and a sum over the
$q$ classes prove (18), absorbing the polynomial factor by decreasing
$c_\eta$. All tests may use half-open dyadic cells with the
terminating convention. This argument is uniform for a given $U$,
with no count of possible endpoints needed.

Designate any occupied slot with
$$
                       h\ge H+q,\qquad \ln D\ge bh.           \tag{20}
$$
Given the other labels, $Z(t)=x_0\pm 2^{-h}d(D)$ where $x_0$ is
fixed. On $T_0\le D<2T_0$ satisfying (20), the integer $d(D)$ is
at most $4T_0$ and $2^h\le 2T_0$. In one complete period of the
integers modulo $2^h$ each translated cell of level $H+q$ contains
exactly $2^{h-H-q}$ points, with the same bound after reflection.
By (18) and (16) the harmonic mass of these $D$ giving
$Z(t)\bmod 1\in\mathcal E$ is at most
$$
                 \exp\big(-c_\eta H/q+O_\eta((\ln R)^2\ln\ln R)\big)
$$
on each such dyadic interval. Sum the $O(R)$ intervals and use
(17). Since $H/q\gg R^{.38}$ in both rows, the result is $o(\tau)$.
By (12) and (19), on all remaining retained starts satisfying (20)
and $t+H-1\in I$,
$$
       \frac1H\sum_{i=0}^{H-1}\mathbf1_U(V(t+i)\bmod1)
                                  = |U|+O(\eta).               \tag{21}
$$
In using (21) we also remove the $o(\tau)$ exceptional starts of (11).

## 5. Averaging over starts

For Theorem 1, (10) implies (20) in the first row for large $R$.
Choose the absolute $c_0$ in (1) small enough that the exclusions
in Section 3 leave a proportion $\gg\tau$ of starts with $N'_t>0$.
The endpoints $t+H-1\notin I$ cost $O(H/M)=o(\tau)$.
Use (21) with $\eta=1/8$. Each surviving start gives at least
$3H/8$ visits outside $U$. Each start of $I$ can be counted at most
$H$ times in this sum, proving (2).

For Theorem 2 all exclusions cost $o(\tau)$. By (8) the probability
of an occupied slot with $h<H+q$ is
$$
                        O(\rho H/R)=o(\tau),                  \tag{22}
$$
since $.63+1/3<1$. Thus (20) holds throughout $\mathcal A_0$ up to
an exceptional probability $o(\tau)$. For each $0\le i<H$,
the events $\mathcal A_0$ at $t$ and at $t+i$ differ on a proportion
$O(\rho H/R)+O(H/M)$. To see this, a contributing input leaving the
window had $h\le i$. An input newly contributing at $t+i$ must have
$\ln D<bh\le\ln D+bi$ in the original window, since its original
offset is at most $\ln(4e^R)/b+H<K$. For each $D$ this allows
$O(H)$ offsets, and (8) gives the bound. Consequently averaging
(21) on $\mathcal A_0$ gives (4) with an additional $O(\eta\tau)$
error. Letting $\eta$ tend to zero proves (4).

On the complement of $\mathcal A_0$ one has
$$
     \mathbb E\big(\mathbf1_{\mathcal A_0^c}|Z(t)|\big)
       \ll \frac{u}{L^2}\sum_{D\le4e^R}\frac1D
                            \sum_{bh>\ln D}D2^{-h}
       \ll \rho/R=o(\tau).
$$
Here (8) and $d(D)\le2D$ suffice. This, (11) and approximation by
step functions in (4) give (5).

## 6. Exponential accuracy

Off $\mathcal A_\lambda$, replacing $\ln D$ by $\ln D+\lambda$
in the last inner sum gives
$$
    \mathbb E\big(\mathbf1_{\mathcal A_\lambda^c}|Z(t)|\big)
                          \ll e^{-\lambda}\rho/R .
$$
Hence by Markov and (11) the probability of passing the test off
$\mathcal A_\lambda$ is $o(\tau)$. For $\lambda\le R^{.63}$ this
already proves (6) using (4), since
$$
                p_\lambda-p_0\ll \rho(1+\lambda)/R=o(\tau)
$$
by counting at most $O(1+\lambda)$ extra offsets per label in (8).

For $\lambda\ge R^{.63}$ use $H=\lfloor R^{.63}\rfloor$.
On $\mathcal A_\lambda$ we may designate an occupied slot with
$$
                 h\ge H,\qquad \ln D\ge H,\qquad
                  bh\le\ln D+\lambda-H .                     \tag{23}
$$
Failure costs $O(\rho H/R)=o(\tau)$, using (22), harmonic mass
$O(H)$ for $\ln D<H$, and at most $O(H)$ boundary offsets for each
$D$ in the last condition, always with (8).

Fix the other labels and write $Z=x_0\pm2^{-h}d(D)$ as before.
For $T_0\le D<2T_0$ the number of integers $d\le4T_0$, $d\ge1$
satisfying $\|x_0\pm2^{-h}d\|\le2c e^{-\lambda}$ is
$$
                      O_c\big((1+T_0 2^{-h})(1+2^h e^{-\lambda})\big).
$$
After division by $T_0$ this is $O_c(e^{-bH})$ on intervals meeting
(23), since $T_0\ge e^H/2$, $2^h e^{-\lambda}/T_0\le2e^{-H}$
and $\lambda\ge H$. Summing the intervals and applying (16),
(17) gives probability $o(\tau)$. Equation (11) now proves (6).

## 7. A consequence for common predictions

For $A\ge(\ln m)^2$ with $2A\le c_0^{1/4}L^{3/4}$ fix any prediction
$\beta(t)$ and one integer $1\le k\le\exp(\sqrt{2A}/2)$.
For each $a\in[A,2A]$ choose a list $U_a$ of at most $k$ arcs
of length at most $1/(4k^2)$.
For $0<\nu$ below a sufficiently small absolute constant, the
parameters satisfying
$$
                \Pr(B_a(t)-\beta(t)\bmod1\notin U_a)<\nu
$$
have diameter $O(1+\nu L^2/A^2)$. Indeed if $r<R$ both satisfy
the inequality and $R-r\ge1$, then $V$ is in $U_r-U_R$ except
on a fraction at most $2\nu$. This difference set is covered by
$k^2\le\exp(\sqrt{2A})$ arcs of total length at most $1/2$.
The argument of Theorem 1 works with $\exp(\sqrt{2R})$ arcs as
well, since $\sqrt 2<3\ln 2$ in its dyadic rounding step. Hence
$\min(1,(R-r)R^2/L^2)\ll\nu$, as claimed.

Thus the short-interval packing argument in the
[comparison result](paired-mobius-comparison.md#7-a-growing-list-at-each-parameter)
needs only one interval at these scales. The same diameter bound
holds on any interval in $[A,2A]$ in the initial parameter range
whose length times $(2A)^3$ is at most $c_0 L^3$, with
$k\le\exp(\sqrt A/2)$ directly by (2). None of these bounds
determines whether the original phase is integral.

## 8. Conditional uniformity with one hidden cofactor

For a long change we can reveal the complete list of occupied slots
and all but one of their cofactors. The test may also depend on many
bits of the start and the labels in other disjoint bands.

Assume (1) and $R\ge(\ln m)^3$. Optionally extend the range of
cutoffs to $[r_*,R_*]\supseteq[r,R]$ in the initial parameter range,
with
$$
           R_*-r_*\le 2u,\qquad R_*\le 2R .
$$
The default is $[r_*,R_*]=[r,R]$. At each start reveal the following
data on $\mathcal A_0$.

* Give all occupied slots $(\nu,h)$ for the extended range (3) through
  $K_*=\lceil4R_*\rceil$, and mark which prime pairs meet the target
  prime inequalities (3) for $[r,R]$ even at $h>K$. The sum $Z$
  still uses only $h\le K$. Give the subband of $P$ in any fixed
  partition into at most $R^2$ subbands. The primes themselves
  are hidden.
* Designate the target slot with smallest $h$ satisfying $bh\le\ln D$,
  using $\nu=0$ first in a tie. Mark it explicitly. Give every $D$
  except this one. For the hidden $D$ give any fixed function of $D$
  with at most $\exp(R^{.36})$ possible values.
* Give $t\bmod Q$ and $\lfloor Nt/X\rfloor$, for fixed positive
  integers $Q,N$ with $B=\ln(X/(QN))\ge R$.

Allow $U(t)$ to be any function of these data taking values in unions
of at most $\exp(R^{1/4})$ circle intervals. Then uniformly,
$$
 \left|\Pr(\mathcal A_0,\ V(t)\bmod1\in U(t))
      -\mathbb E\big[\mathbf1_{\mathcal A_0}|U(t)|\big]\right|
                \ll \rho R/B+o(\tau).                           \tag{24}
$$
One may define $U$ arbitrarily off $\mathcal A_0$.
In particular (4) holds with these adaptive tests and the displayed
expectation in place of $|U|p_0$ if $B/((1+\rho)R)\to\infty$.
For $B\ge C(1+\rho)R$ with a sufficiently large absolute $C$, any
such prediction by sets of length at most $1/2$ misses a proportion
$\gg\tau$ of all starts, even counting only misses on $\mathcal A_0$.
Thus for $uR^3=o(L^3)$ one may take either $\ln Q$ or $\ln N$ as
large as $(1-o(1))L$ by choosing $B=o(L)$ with the required growth.

To prove (24), apply Section 3 to all occupied slots in the extended
range, whose first moment is $O(\rho)$ by (8). In (14) retain at
most $R^{.35}$ slots and at most $B/(3R_*)$ slots. Their exclusions
cost $o(\tau)+O(\rho R/B)$. Include also primes dividing $Q$ in
$\mathcal Q$. Its total logarithmic weight remains $O(RL)$.
Since $\ln L\ll R^{1/3}$, use the bound
$O(\rho\ln L)$ for the expected sum of $\ln s(D)$ over these
occupied slots. This is $o(\tau R^{.36})$. In fact if $\rho<1/R$
we use $\ln L\ll R^{1/3}$, and otherwise $\ln L\ll\ln R$ as in
Section 3. Therefore after exclusions costing $o(\tau)$ we have
$$
      e^{-R^{.36}}Q\prod_i D_i\le [Q,D_1,\ldots,D_k]
                               \le Qe^{B/2}\le X/N .
$$
The last inequality permits the CRT estimate even on an interval
of length $X/N$. For fixed observed residue and cell the proportion
of starts in $I$ satisfying all divisibility conditions and these
observations is
$$
                       \ll e^{R^{.36}}/(QN\prod_i D_i).
$$
Summing over $O(QN)$ choices loses only an absolute factor.
The extra subband marks cost $\exp(O(k\ln R))$ and the report
about the hidden cofactor costs at most $\exp(R^{.36})$.
Also $\ln(1/\tau)=O(R^{1/3})$. Thus (17) still holds when the
exceptional set for the hidden $D$ depends on every item of the
observations, provided the harmonic bound $W$ holds for each fixed
choice. Use (16) for the extended list as well.

Take $H,q$ from the second row of Section 4. Discard a further
$o(\tau)$ of starts so that, for every $0\le i<H$, the observed
list at $t+i$ is obtained by subtracting $i$ from the offsets, and
the designation is unchanged as an input. Indeed the probability of
any occupied slot at $h\le H+q$ or entering through the far boundary
of the extended list is $O(\rho H/R)$ by (8), whose pointwise upper
bound works through $K_*+H<2m$. The same bound applies
to a target slot crossing $bh=\ln D$ during these shifts, as in
Section 5. In particular the designated slot satisfies (20).
The coarse cell changes on at most $O(N(H+1)/X)=o(\tau)$ of starts
because $B\ge R$. The residue updates by adding $i$, and the
reported function of the hidden label is unchanged. We discard also
starts within $H$ of the end of $I$.

Consequently on the remaining starts in $\mathcal A_0$ all the
predicted sets $U(t+i)$ are fixed by the initial observations.
The proof of (18)–(19) works with a different prescribed set at
each $i$, comparing the average number of visits to
$H^{-1}\sum_{i<H}|U(t+i)|$. Within each residue class modulo $q$
the tests of a uniform binary word are independent bounded variables
with possibly unequal means, so the same exponential estimate follows
from Hoeffding's inequality. Given the observations, the contributions
to $Z(t)$ of all the other target slots are fixed. The counting
argument after (20), using the extended (17), therefore shows that
the two averages differ by at most $\eta$ except on a further
$o(\tau)$ of starts. Finally average on $\mathcal A_0$ as in Section 5.
The total error is $O(\eta\tau)+o_\eta(\tau)+O(\rho R/B)$, with
an absolute constant in the last term. Letting $\eta$ decrease
proves (24).
