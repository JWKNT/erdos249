# The spectrum of the actual paired suffix

At every physical start the first harmonic of an entire late
suffix has almost all its squared Fourier mass on a prescribed
sparse grid set, yet negligible mass on **any** substantially
smaller set. Both cardinality bounds are exponential in the
square of the suffix length. The suffix uses every actual
proper-divisor term of both signed pairs through their original
cutoffs. The estimate also holds after appending the true tails.

If the two intact gains are small, the same concentration
and spreading must occur in mean for the complementary true
prefix. The comparison keeps frequency one and the original
odd pairing. Section 7 also compares the actual prefix against all cyclic
shifts and many dilations of this suffix. No positive gain has
been proved here.

## 1. Statement

Use [Fourier Union §1](paired-intact-fourier-union.md) at any
legal strict gap $G$ and step $h$. In particular
$$
 \begin{gathered}
    m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad P=m/10,
       \quad H=2h=X^{.1/\ln2+o(1)},\\
    N=\lfloor X^{.8}\rfloor,\quad N\le r<2N,\quad
    L=\lfloor\log_2(X/(m\exp(\sqrt B/4)))\rfloor,\\
    x=t+Hr,\qquad y=t+ih,\qquad
    A_i=D_L(x)-D_m(y),\qquad i=0,1 .
 \end{gathered}
$$
Here $h=2p_*\Pi$, $\Pi=\prod_{p\le P}p$ over primes
and $p_*$ is the legal step prime. With
$\Delta_a f(z)=f(z+a)-f(z)$ the turns use
$$
   V(n)=\sum_{\substack{1<d<n,\ d\mid n\\(n/d,\Pi)=1}}\varphi(d),
   \qquad
   D_j(z)=\Delta_h\Delta_G\sum_{l=1}^j2^{-l}V(z+l).
$$
Write $e(u)=\exp(2\pi\mathrm i u)$. For integers $s$ with
$$
                B=o(s),\qquad s\le 10^{-4}\sqrt m,
$$
split the actual turn as $A_i=Q_i+T_i$, where
$$
          Q_i=D_{m-s-1}(x)-D_{m-s-1}(y).
$$
Thus $T_i$ includes everything from depth $m-s$ through
the respective cutoffs. For the suffix estimate alone either
or both cutoffs may instead be infinite, with the same $Q_i$.

Take $\widehat f(k)=\mathbb E_r f(r)e(-kr/N)$ on the $N$-point
grid. Put $Y=2^{3s}$ and define
$$
 \begin{split}
 \mathcal A_s=\{0\le k<N\mid
   &\|k/N-a/d\|\le 2^{3000000s^2}/N\text{ for some }a,d,\\
   &1\le d\le2^{1000000s^2},\
       d\text{ squarefree},\quad
       (d,H)=1,\quad p\mid d\ \Rightarrow\ P<p\le Y\},
 \end{split}
$$
where the condition on $p$ concerns primes. Thus
$|\mathcal A_s|\le 2^{(5000000+o(1))s^2}\le X^{.05+o(1)}$.
Define
$$
      \mathcal L_s(f)=
          \max_{|J|\le 2^{.0000005s^2}}
                       \sum_{k\in J\cup\mathcal A_s^c}
                                       |\widehat f(k)|^2 .
$$

**Suffix theorem.** Uniformly at every start,
$$
                  \boxed{\mathcal L_s(e(T_i))
                                      \le 2^{-\Omega(s)} .}    \tag{1}
$$
For example at $s=\lfloor 10^{-4}\sqrt m\rfloor$ the
small-set bound allows any $X^{4\cdot10^{-15}}$ frequencies.
The constants are chosen for a direct proof.

**Intact comparison.** With the central taper and one common
bounded weight of Fourier Union, the original signed gains
simultaneously satisfy
$$
       \boxed{\quad [g_i]_\omega
             \ge .82649\,\overline{\mathcal L_s(e(Q_i))}-o(1),
                              \qquad i=0,1 .\quad}              \tag{2}
$$
Here $Y_i=D_\infty(x)-D_\infty(y)$ and
$g_i(t)=\Re\mathbb E_r(e(A_i-Y_i)-e(A_i))$.
The bar denotes the normalized tapered mean, and
$[g_i]_\omega=\overline{\omega g_i}/\bar\omega$.
The frequencies in $J$ may be selected after inspecting
the whole trial, separately at every start.

The proof uses a sparse expansion of prime divisibilities.
We restrict first to rows having many separate hits by primes
in one range. After truncation of the expansion, cancellation
on each such prime can be multiplied across many sites.
The truncation precedes the Fourier estimate so its error
is charged only once in row norm.

## 2. A prime estimate

Let $\mathcal D$ be the primes in $[2^{.52s},2^{.60s})$,
and put $2^{.89s}\le |A|\le 2^{1.01s}$. Uniformly,
$$
      \left|\sum_{b\in\mathcal D}\frac{e(A/b)}b\right|
                                    \le 2^{-c_2 s}              \tag{3}
$$
with $c_2=.001$, also on deleting $2^{o(s)}$ arbitrary primes.

Here is a proof. On dyadic pieces $D\le n<2D$, starting at
$2^{.52s}$, let $T=|A|/D$, so
$2^{.29s}\le T\le2^{.49s}$ and $T/D\le 2^{-.03s}$.
We bound the von Mangoldt sum on any subinterval by
$D 2^{-c_3s}$. Put $U_*=2^{.01s}$ and split $\mu$ and
$\Lambda$ at $U_*$, with subscripts $\le,>$ denoting the
parts. The identity
$$
  \Lambda=\mu_\le *\log +\Lambda_\le
            -\mu_\le *1*\Lambda_\le+\mu_> *1*\Lambda_>
$$
follows from $\log=1*\Lambda$ and $\mu*1$ being the
convolution unit. The first and third terms have outer
variable $d\le U_*^2$ and inner phase $A/(dn)$ in $n$
with monotone derivative of magnitude $\asymp Td/D$
below $1/2$. The elementary first derivative bound gives
$O(D/(Td))$ for the inner sum, allowing a factor $O(s)$
for logarithmic weights by partial summation. The outer
coefficients have divisor bounds $2^{o(s)}$, giving the
claim for these terms. The second term vanishes.

For the last term group as $(\mu_>*1)*\Lambda_>$ and
take dyadic boxes $u\asymp U,\ w\asymp W$, $UW\asymp D$,
with $U,W\gg U_*$ and $U\le W$ after interchanging.
Both coefficient sequences are bounded by $2^{o(s)}$.
Cauchy in $w$ leads to differences of the phases for
$u,u'$ summed over a $w$ interval. For $d=|u-u'|\ge1$
the second derivative has magnitude $\asymp T d/(UW^2)$.
The standard second derivative estimate bounds the sum
divided by $W$ by
$$
           O\left(\sqrt T/W+\sqrt{U/(Td)}\right).
$$
Including the diagonal, the square of the original sum
divided by $(UW)^2$ is therefore at most
$$
        2^{o(s)}(1/U+\sqrt T/W+1/\sqrt T).
$$
Here $\sqrt T/W\ll \sqrt{T/D}$, so this saves exponentially.
The saving in the unsquared bound is at least
$2^{(.005-o(1))s}$. Polynomially many dyads, removal of
proper prime powers and partial summation give (3),
including the allowed deletions by the triangle inequality.

## 3. A short expansion of the suffix

The reference is a constant rotation in $r$. Keep the four
remote columns at the indicated slots, truncating any
infinite continuation after $m+s$ at uniform cost $O(2^{-s})$.
The labels $\nu$ have
$$
   n_\nu=t+Hr+v_\nu+j_\nu,\qquad
   v_\nu\in\{0,h,G,h+G\},\qquad j_\nu=m-s+k_\nu,
$$
with $0\le k_\nu\le2s$ and the prescribed signs
$\sigma_\nu=\pm1$. They are distinct by
[Disjoint §2](paired-disjoint.md). All four labels at
each depth $0\le k_\nu\le\lfloor s/10\rfloor$ are present
since $m-L=O(B)$.

Let $F_b(n)=\prod_{p\le b,\ p\mid n}(1-1/p)$.
The proper-divisor identity of Disjoint gives the suffix,
up to the fixed rotation in turns, as
$$
  T^*(r)=\sum_\nu \sigma_\nu 2^{-j_\nu} n_\nu
                     (F_P(n_\nu)-F_Y(n_\nu))                   \tag{4}
$$
with uniform error $O(2^{-s})$. Indeed primes above $Y$
change the Euler product by $O(m/Y)$ since $n_\nu\asymp X$,
and the bounded correction in that identity costs
$O(2^{s-m})$ in turns.

### Reading the divisibilities

For each prime $b\le Y$ coprime to $H$, report the hit
residue of $r\bmod b$ if any label is divisible by $b$,
and a null state otherwise. Merge coinciding residues.
At primes dividing $H$ the hits are deterministic. In the
model choose the remaining residues independently uniformly.
Split only those remaining primes into bands $2^{L'/2}<b\le 2^{L'}$ with
$L'=3s,3s/2,\ldots$ down to the last $L'\in[1,2)$.
The mean number of hit primes in each band is at most
$160s$. Indeed there are fewer than $40s$ labels, and
the reciprocal sum in each band is at most four by
$\sum_{p\le y}(\ln p)/p\le2\ln y$, counting multiples in
$\lfloor y\rfloor!$ with the rounding error.

Consider any function of this report bounded by one,
possibly also with $r$ as a free argument. Give it a
bounded extension to all formal assignments, including
unattainable null states. In one band expand the function
by inclusion-exclusion from the all-null assignment.
Each term specifies hit residues at a set $S$ of primes
and is multiplied by their hit indicator. Its coefficient
is the alternating sum over subsets $T\subseteq S$ of the
values with just those hits retained, of signs
$(-1)^{|S|-|T|}$. This is the usual subset inversion on
the primes active at the current point. Truncate at $|S|<D$,
where $D=20000s$.

If there are $Z$ hits in this band, the difference between
evaluation and the truncated linear functional has total
variation at most
$$
                 R(Z)=2\cdot 3^D\binom ZD .
$$
Indeed the difference vanishes if $Z<D$. Otherwise bound
it by $1+\sum_{d<D}2^d\binom Zd$ and use
$\binom Zd\le\binom ZD\binom Dd$.
Tensor the truncated evaluations over bands. Expanding
as the exact evaluations plus their errors bounds the
total pointwise error by $\prod(1+R(Z))-1$.
In the model
$$
   \mathbb E R(Z)^2\le
    4\cdot9^D\sum_{d=D}^{2D}3^d(160s)^d/d! \le 2^{-20s}.
$$
The first inequality counts the union of two $D$-sets,
with at most $3^d$ assignments at union size $d$, and
uses $\mathbb E\binom Zd\le(160s)^d/d!$.
The second follows from $9\cdot3e\cdot160/20000<.6$.
By independence over $O(\ln s)$ bands the squared combined
error therefore has mean at most $2^{-8s}$ eventually.

The same squared bound with $2^{-7s}$ holds on actual rows.
Indeed expand the polynomial bounding the squared error.
The unions specify at most $2D$ primes per band. The
base-two logarithm of the term count, including coefficient
sizes, is at most
$$
       \sum_{L'}2D(L'+O(\ln s))
                       \le(240000+o(1))s^2 .                    \tag{5}
$$
This counts the prime choices, the $O(s)$ possible residues
per prime, membership in each set and the numerical factors.
The Chinese remainder theorem gives at most $1/N$ rounding
error per prescription, hence $X^{-.79}$ suffices in total.
The truncated expansion itself has the same term bound.
Consequently every unit-bounded function of the report
alone has actual mean within $2^{-3s}$ of its model mean,
by expanding it in both measures.

### Selecting the marks

Use the primes $\mathcal D$ of §2, omitting the divisors
of $H$ and of every nonzero difference of labels. Denote
the remaining set by $\mathcal D_0$. The excluded primes
number $O(s^2m)=2^{o(s)}$. At a retained prime every
label has its own residue.

Use the event that at least $\lceil s/40\rceil$ labels with
$k_\nu\le s/10$ have exactly one hit from $\mathcal D_0$.
The failure probability in the model is $2^{-\Omega(s)}$.
To see this, replace the categorical choice at each such
prime by independent Bernoulli indicators of probability
$1/b$ at each label. The total variation error is
$O(s^2\sum_{b\in\mathcal D_0} b^{-2})$ by bounding double
hits and the change of null and singleton probabilities.
Then the counts on distinct labels are independent, and
each has probability $\lambda e^{-\lambda}+o(1)>.1$ of
being exactly one, with $\lambda=\ln(.60/.52)$ by Mertens.
There are at least $.4s$ eligible labels, so a Chernoff
bound suffices. The same failure estimate holds on the
actual rows by the report comparison.

Multiply $e(T^*)$ by this event indicator. In every formal
assignment use just the stated hits and the deterministic
primes in the Euler products and the selection rule.
Define $P^\#$ to be the **truncated expansion** of this
masked function, restoring the constant reference rotation.
In normalized row norm this gives
$$
                \|e(T_i)-P^\#\|_2\le 2^{-\Omega(s)} .          \tag{6}
$$
In each term of $P^\#$ the Euler products are fixed,
so its exponential is affine in $r$ and the turn varies
by $O(2^s)$ over the entire row interval.

## 4. Cancellation on many marked primes

We claim that for any real twist $\xi$,
$$
                |\mathbb E_r P^\#(r)e(\xi r)|
                         \le 2^{-.000001s^2}.                  \tag{7}
$$
Keep the notation $S$ for the prescribed hit primes,
with one specified residue per prime, and $T\subseteq S$
for the subset used to evaluate the masked table. Each
term imposes a class $r\equiv r_0\bmod M$ with
$$
       M=\prod_{b\in S} b\le 2^{\sum_{L'}DL'}
            \le 2^{120000s^2}\le X^{.003}
$$
for large $X$. Write $e(a_T+\alpha_T r)$ for the
exponential computed on $T$, so $|\alpha_T|\ll 2^s/N$.

There is at most one reduced rational $a/d$ of denominator
$\le X^{.003}$ within $X^{-.6}$ of $\xi$ modulo one.
If there is none, or if $d\nmid M$, geometric summation
gives a normalized contribution $O(X^{-.2+o(1)})$
from this term. Indeed every multiple of $1/M$ differs
from $\xi+\alpha_T$ by at least $X^{-.6}/2$ modulo one.
Otherwise replace the twisted class mean, normalized
by the full row length, by
$$
       \frac{e(ar_0/d)}M
          \mathbb E_r e(a_T+(\xi-a/d+\alpha_T)r).
$$
The error is $O(X^{-.6+o(1)})$ by partial summation with
the endpoint counting error bounded by one. The bounds
remain negligible in total by (5).

### Erasing and restoring distinct primes

It remains to estimate the resulting sum of main terms
at each fixed $r$. Without any cancellation the absolute
weights sum to at most
$$
          \prod_{b\le Y}(1+O(s)/b)\le \exp(O(s\ln s)).          \tag{8}
$$
This counts the possible residues and two choices of
membership in $T$ for each prescribed prime. Terms
prescribing at least $s/100$ primes from $\mathcal D_0$
dividing $d$ cost at most $2^{-(.0052-o(1))s^2}$.
Indeed $d$ has only $O(m)=2^{o(s)}$ prime factors, so
the sum of the individual costs of these primes in (8)
is at most $2^{-(.52-o(1))s}$. Apply the binomial bound.

In every remaining nonzero term choose the first
$J_0=\lfloor s/100\rfloor$ eligible labels in a fixed
ordering with $k_\nu\le s/10$ and exactly one hit in $T$ from $\mathcal D_0$,
that prime being coprime to $d$. There are enough by the
selection rule and the preceding exclusion, since each
such prime hits only one label. Erase those primes from
both $S$ and $T$, remembering their ordered labels.

Given the remaining prescriptions and these labels, all
possible restorations are exactly the ordered distinct
choices in $\mathcal D_0$ coprime to $d$ outside the
retained support. Indeed these primes all lie in the band
ending at $2^{.75s}$, so every band count is preserved.
Each residue is fixed by its assigned label. The selection
rule, signs, condition $d\mid M$ and $r_0\bmod d$ are
unchanged. This uses the full expansion including formal
assignments. Only the label corresponding to a restored
prime changes its Euler product at that prime.
The restoration sum, retaining just the variable factors,
is therefore
$$
        \sum_{b_1,\ldots,b_{J_0}}^{\rm distinct}
             \prod_{j=1}^{J_0}\frac{e(A_j/b_j)}{b_j},\qquad
        A_j=\sigma_{\nu_j}2^{-j_{\nu_j}}n_{\nu_j}F'_{Y,j},
$$
where $F'_{Y,j}$ is computed on the erased table.
The labels are distinct, $n_{\nu_j}\asymp X$, and
$1\ge F'_{Y,j}\gg 1/s$ by Mertens. Since $k_{\nu_j}\le s/10$,
the hypotheses of (3) hold. Each candidate range omits
only $2^{o(s)}$ primes.

Expand distinctness by summing the signs of permutations
of $J_0$ indices with equality imposed along each cycle.
This identity follows by summing signs inside each class
of equal prime choices. Each singleton contributes at most
$2^{-.001s}$ by (3), and a cycle of length $l\ge2$ costs at
most $O(2^{-.52s(l-1)})$ by summing absolute values.
Thus even after $J_0!$ permutations the restoration sum
costs at most $2^{-(.00001-o(1))s^2}$.
The remaining absolute costs from (8) and $O(s)^{J_0}$
choices of labels are $\exp(O(s\ln s))$ in total.
This proves (7).

## 5. The small sets and the sparse union

From (6), (7) and Parseval, for any $|J|\le 2^{.0000005s^2}$
the grid norm of the true suffix on $J$ is at most
$$
           2^{-\Omega(s)}+\sqrt{|J|}\,2^{-.000001s^2}
                                   \le 2^{-\Omega(s)} .         \tag{9}
$$
The same argument works on a translate of the grid by
any real frequency.

We will need the sparse union estimate also after multiplying
the suffix or its conjugate by a character $e(\gamma r)$.
Allow
$$
       \gamma=a'/d'+\nu,\qquad
       d'\le2^{o(s)},\qquad |\nu|\le2^{o(s)}/N
$$
where $d'$ is squarefree, coprime to $H$, and has all
prime factors in $(P,Y]$. Each term of $P^\#$ has the
exponential of §4 times a class indicator. Expand the latter
in rational characters with denominator $M$ at cost one
in absolute coefficient sum. The new rational center has
denominator dividing $\operatorname{lcm}(M,d')$, hence
at most $2^{1000000s^2}$ and supported on the required
primes. The residual slope has magnitude $O(2^s/N)$.

For a unit exponential the grid norm outside a neighborhood
of radius $W/N$ about its frequency is $O(W^{-1/2})$
by geometric summation and summing inverse squares of
grid distances. Here we may use $W=2^{3000000s^2}/2$.
Summing the absolute coefficients by (5) and using (6)
gives
$$
   \left\|\widehat{e(\pm T_i+\gamma r)}
                        \right\|_{2,\mathcal A_s^c}
                                      \le 2^{-\Omega(s)} .     \tag{10}
$$
The case $\gamma=0$ and (9) prove (1).

## 6. The prefix comparison at frequency one

Use the ordinary remote harmonic in
[Fourier Union §§1–2 and 8](paired-intact-fourier-union.md),
with its projection test $\Gamma_0$ and the same grid width.
Reduce the order for the denominator support there to
$$
        J'=\min\left(\lceil B\rceil,
                            \lfloor\sqrt{s/B}\rfloor\right).
$$
This tends to infinity, and the resulting set $E$ has
size $\exp(O(BJ'))=2^{o(s)}$. Each frequency in it satisfies
the conditions on $\gamma$ in §5, since the prime bound in
Fourier Union is $m\exp(O(\sqrt B))<Y$.

Here are details justifying the cutoff change. The needed
input to the signed proof is the projection inequality
of Fourier Union (2) for the row tests in its §2.
For $\Gamma_0$ and the ordinary harmonic it suffices
that those tests have $o(1)$ projection error outside $E$.
After the approximations there, each is a fixed sum of
bounded step functions times merged prime products, with
a bounded sum of hit probabilities.

Truncate the expansion by positive hits through order $J'-1$.
Its pointwise error is at most $2^{J'}\binom{Z}{J'}$
by expanding in order and stopping when $J'$ hits have
been selected, where $Z$ counts hit primes, as in
[Poisson §3](paired-poisson.md). Its squared mean tends to
zero in the independent model and on actual rows by the
same union-of-two-sets bound as in §3, with bounded hit
mean and CRT rounding $X^{-.8+o(1)}$.
Each retained term is supported on rational centers of the
new order. The separated-mode estimate of
[Critical Products §2](paired-intact-critical-products.md)
applies unchanged, since the number of modes and denominators
only decrease and the truncated function has bounded model
norm. This proves the required projection estimate and hence
the same common weight bound
$$
       [g_i]_\omega\ge
               .82649\,\overline{1-\Gamma_0^2}-o(1),
       \qquad \Gamma_0=\|\operatorname{pr}_E e(A_i)\|_2 .
$$
The reference multiplies the remote harmonic by a constant
rotation at each start.

Finally write $e(A_i)$ as this grid projection plus its
error. Multiply by $e(-T_i)$ and project onto
$J\cup\mathcal A_s^c$. The first part has norm $o(1)$
by (9), (10) and the absolute coefficient bound
$\sqrt{|E|}=2^{o(s)}$. The second contributes at most
$\sqrt{1-\Gamma_0^2}$ since multiplication is unitary.
Therefore at every start
$$
             \mathcal L_s(e(Q_i))\le 1-\Gamma_0^2+o(1).
$$
This proves (2). It leaves open whether the actual
prefix has positive loss.

## 7. Arbitrary cyclic shifts and many dilations of the physical rows

There is an additional signed test which compares the original
prefix to differently placed **actual suffixes** at the same
start. For $0\le b<N$ let
$$
      \pi_{a,b}(r)=N+\big(a(r-N)+b\bmod N\big),
$$
where $a=1$ or $a$ is any prime $Y<a\le X^{.01}$ coprime
to $N$. These are permutations of the original rows. For each
one put
$$
       b_\pi=\sup_{\xi\in\mathbb R}
          \left|\mathbb E_r
               e\big(Q_i(t,r)+T_i(t,\pi(r))+\xi r\big)\right|,
       \qquad \delta=2^{-.001s} .
$$
Uniformly at every start,
$$
       \Gamma_0^2+
          \sum_{\pi\ne{\rm id}}(b_\pi-\delta)_+^2
                                \le 1+o(1).                    \tag{11}
$$
The sum is over **all** the indicated shifts and dilations.
Consequently all but $O(2^{.002s})$ such permutations give
$b_\pi\le 2\delta$, unconditionally. The same signed gains
as in (2) satisfy
$$
   [g_i]_\omega\ge .82649\,
       \overline{\sum_{\pi\ne{\rm id}}(b_\pi-\delta)_+^2}-o(1),
                            \qquad i=0,1.                       \tag{12}
$$
Thus vanishing intact gains would require uniform decorrelation
of the true prefix from *every* nonidentity copy of the suffix,
in the sense that the tapered mean of their maximum squared
correlation tends to zero. The identity term remains untreated.

### Two distinct row permutations

For $P^\#$ in §3,
$$
   \sup_{\xi\in\mathbb R}
     \left|\mathbb E_r P^\#(\pi(r))
           \overline{P^\#(\pi'(r))}e(\xi r)\right|
       \le 2^{-.000001s^2}\qquad(\pi\ne\pi').                  \tag{13}
$$
Split the row interval into $O(X^{.01})$ pieces on which the
two permutations are $ar+\beta$ and $a'r+\beta'$. On each
piece the variable prime states of either report are still
specified by one residue per condition in $r$, since the
slopes $a,a'$ are units at primes through $Y$. The products
of the two expansions satisfy the count (5), with up to
$2D$ prescribed primes per band. A consistent term now
has joint modulus $M\le2^{240000s^2}\le X^{.003}$.
Inconsistent terms vanish. The additional slopes in (4)
after substitution have size $O(X^{.01}2^s/N)$, negligible
compared with $X^{-.6}$. Thus the geometric tail and the
near-rational replacement in §4 apply on each piece,
with normalization still by $N$. Their summed errors
are negligible since $X^{.01}$ pieces and $X^{.003}$ terms
still leave a power saving.

Write the two offset families as
$c_\nu=t+H\beta+v_\nu+j_\nu$ and
$c'_{\nu'}=t+H\beta'+v_{\nu'}+j_{\nu'}$. Exclude from the
marked prime range $\mathcal D_0$ the divisors of all
nonzero $a' c_\nu-a c'_{\nu'}$, at most $O(s^2 m)=2^{o(s)}$
primes. Also exclude from eligibility in the first report any
label involved in an identity $a' c_\nu=a c'_{\nu'}$.

When $a=a'$ the two offsets cannot agree. Indeed a
difference of column-slot positions divisible by $H=2h$
must vanish, since $p_*\nmid G+e$ for $|e|\le3m$ and
the other differences are at most $h+3m$ in magnitude.
Equality of the offsets would therefore force
$\beta=\beta'$, impossible for different shifts. When
$a\ne a'$ the slopes are coprime. If $a>Y$, an identity
requires $a\mid c_\nu$, allowing at most one position in
each of the four columns since $Y>2s+1$. If $a=1$ use
$a'\mid c'_{\nu'}$ instead. The offsets in either family
are distinct, so in all cases at most four labels are
excluded in the first report.

The absolute main weights are again bounded by (8).
Indeed at a prime a joint prescription has only $O(s)$
possible residue choices and a bounded number of flags for
the two prescribed sets and their two evaluation subsets.
The combined cost of terms prescribing at least $s/100$
primes from $\mathcal D_0$ among these exclusions or
dividing the rational denominator is $2^{-(.0052-o(1))s^2}$ as in §4.
For every remaining nonzero term there are at least
$\lfloor s/100\rfloor$ eligible singleton hits of the
first evaluation subset left, even after losing four
labels. Consistency prevents the second report from prescribing
any of these primes, by the exclusions.

Erase the first $\lfloor s/100\rfloor$ such hits in label
order. As in §4 the restorations are exactly the ordered
distinct primes in the marked range outside the excluded
sets and the union of the remaining supports. They have
no effect on the second evaluation. The labels in the first report
have size $\asymp X$ at every fixed $r$ in the piece,
so the same argument using (3) and permutations gives
$2^{-(.00001-o(1))s^2}$ for the remaining main terms
at that point. Average over the row pieces with their
actual lengths to obtain (13).

### The simultaneous bound

The norm in (6) is at most $\delta/2$ eventually. In fact
the independent Bernoulli count in §3 has mean at least
$.04s$ and the exceptional event has count below $.025s$.
The Chernoff upper bound $\exp(-.0028s)$ still suffices
after taking square roots for the norm. The other errors
there are smaller.

Take at most $2^{.0000005s^2}$ nonidentity permutations,
with a separately optimizing twist for each. Form a family
of vectors
$$
       \overline{P^\#(\pi(r))}\, e(-\xi_\pi r)
$$
and add all the identity vectors
$\overline{P^\#(r)}e(kr/N)$ for $k\in E$ from §6.
The Gram operator has norm at most $1+o(1)$. Indeed all
off-block entries for distinct permutations are bounded by
(13), giving $o(1)$ in absolute row sum. Diagonal entries
are $1+o(1)$ by (6). For the identity block compare to
the orthonormal vectors $e(-T_i(r)+kr/N)$. The difference
of synthesis operators has norm at most
$\sqrt{|E|}\delta/2=o(1)$ by (6).

Test this family against the unit vector $e(Q_i)$. The
identity block contributes $\Gamma_0^2+o(1)$ to the sum
of squared correlations. Each other vector contributes
at least $(b_\pi-\delta/2)_+^2$. There cannot be as many
as $\lfloor2^{.0000005s^2}\rfloor$ permutations with
$b_\pi>\delta$, since that many contributions each at
least $\delta^2/4$ would contradict the operator bound.
Apply it to the whole set with $b_\pi>\delta$. This proves
(11), and §6 gives (12).
