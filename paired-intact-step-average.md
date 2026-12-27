# Averaging the intact lists over step primes

Keep the two references, all the original rows with their equal
weights and frequency one. Take the complex mean over starts and
rows before taking a modulus. The larger of the two moduli is
below **$.84555$** for almost all step primes in at least one of
two fixed intervals. Its mean over the entire prime range is
below **$.84727$**.

The key point is that the two endpoints of a step come from a
common sequence. Repeated differences of primes remove a
congruence on the row displacement. A second use of the common
sequence gives bounds independent of the prime and of the
parity of the starting point on a progression. We can then
combine the row displacements at different primes in a single
Fourier estimate.

## 1. Statement

Use the [disjoint test](paired-disjoint.md#1-the-statistic) in
the notation of [Signed Mean](paired-intact-signed-mean.md#1-statement).
For an integer scale $X$ put
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\quad B=\ln m,\quad
 P=m/10,\quad \Pi=\prod_{\ell\le P}\ell,\quad H=2\Pi,\\
 M=m^3,\quad N=\lfloor X^{.8}\rfloor,\quad T=NMH,\qquad
 L=\left\lfloor\log_2\frac{X}{m e^{\sqrt B/4}}\right\rfloor .
 \end{gathered}
$$
Products indexed by $\ell$ use primes. Take any legal strict
gap $G$. The estimates below need only $m^{1.08}\le G\le .075X$.
A step prime is legal if $M\le p\le2M$ and $p\nmid G+j$ for
every $|j|\le3m$. Its step is $h=pH$. At most $O(m^2)$ primes
are excluded by the last condition, by the size of the product
of the $G+j$. We have $T=X^{.8+.1/\ln2+o(1)}=o(X)$.

Take any interval $I$ of physical starts in the scan with
$T=o(|I|)$. In particular we may take the full scan, consisting
of the consecutive integers $t=3n-3+j_0$ with
$4\mid n$, $.852X\le n\le.878X$, $0\le j_0\le11$.
Write $e(x)=\exp(2\pi\mathrm i x)$ and $\Delta_d f(x)=f(x+d)-f(x)$.
Use
$$
 \begin{aligned}
 V(x)&=\sum_{\substack{1<d<x,\ d\mid x\\(x/d,\Pi)=1}}\varphi(d),\\
 Z_k(t)&=\sum_{l=1}^k 2^{-l}\Delta_G V(t+l),\qquad D_k(t)=\Delta_h Z_k(t),\\
 A_{r,i}(t)&=D_L(t+2rh)-D_m(t+ih),\qquad i=0,1.
 \end{aligned}
$$
The complementary divisor $x/d$ in each list is odd. Let
$t$ and $r$ be independent uniforms on $I$ and $[N,2N)$,
respectively, using integer points throughout. Set
$$
              B_p=\max_{i=0,1}|\mathbb E_{t,r}e(A_{r,i}(t))|.
$$

**Theorem.** The following hold uniformly over the stated gaps
and intervals as $X\to\infty$.

* All but $o(1)$ in proportion of the legal primes have $B_p<.84815$.
* Over all legal primes, $\mathbb E_p B_p<.84727$ for large $X$.
* Put $\epsilon=10^{-4}$ and let $\mathcal P_1,\mathcal P_2$
  be the legal primes in $[M,(1+\epsilon)M]$ and
  $[(2-\epsilon)M,2M]$, respectively. For any fixed $\delta>0$
  and any $\mathcal S_i\subseteq\mathcal P_i$ with
  $|\mathcal S_i|\ge\delta|\mathcal P_i|$, for large $X$ we have
  $$
    \boxed{\displaystyle
       \frac23\mathbb E_{p\in\mathcal S_1} B_p+
       \frac13\mathbb E_{p\in\mathcal S_2} B_p<.84555 .}        \tag{1}
  $$
  Consequently in at least one of the two intervals all but
  $o(1)$ in proportion of the legal primes have $B_p<.84555$.
  The choice of interval may depend on $X,G,I$.

Indeed if both intervals had a positive fraction of exceptions
along a subsequence, those exceptions could be used in (1).

The modulus bounds include the signed cosine means for both
references. They leave room for the
[omitted level](paired-poisson.md#1-statements)
$$
        \rho=\exp(-1/(8\ln2))=.83498887288\ldots .
$$
Indeed for $S=\sum_{k\ge1}\varphi(k)2^{-k}$ the
[complete phase identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
gives
$$
   D_\infty(t+2rh)-D_\infty(t+ih)
      \equiv -2^t(2^G-1)(2^h-1)(2^{2rh}-2^{ih})S\pmod1.
$$
For the strict gaps, $G$ is eventually divisible by every
fixed positive integer. If $S$ were rational the displayed
discrepancy would thus vanish modulo one at all sufficiently
large scales. The omitted phase law and the uniform reference
tail bound would give $B_p=\rho+o(1)$. Section 8 gives a
limitation of the argument using the true omissions and a
free complete phase.

## 2. The two sequences and their ratio

Put
$$
 a(t)=e(Z_L(t)),\qquad b(t)=e(Z_\infty(t)),\qquad
 w(t)=a(t)/b(t),\qquad q=\sqrt\rho .
$$
For a sequence $f$ define $E_p f(t)=f(t+pH)\overline{f(t)}$.
For any fixed $J$ put $a_j=a^{2^j}$ and $b_j=b^{2^j}$.
For each $0\le j<J$ we have
$$
 \mathbb E_{t,r} e(A_{r,i}(t))
   =\mathbb E_{t,r} E_p a_j(t+2prH)\overline{E_p b_j(t+ipH)}
        +o(1).                                                \tag{2}
$$
For $j=0$ this is the uniform reference tail estimate of
[Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation).
For larger $j$ translate $t$ by $j$. The complete unit squares
exactly at each translation by one. The multiplier in the
squaring of $a$ is $e(2^{-L}\Delta_G V(t+L+1))$, of mean
distance $o(1)$ from one. Indeed either input has a prime
factor in $(P,m e^{2\sqrt B}]$ with probability $O(B^{-1/2})$.
The larger primes contribute $o(1)$ in mean after scaling, by
the bound $V(x)\le x\sum_{\ell\mid x,\,\ell>P}1/\ell$ and
the sum of reciprocal squares. These arguments apply at
all translates of $I$ used here. Shifting the average of
a bounded quantity by $O(T)$ costs $o(1)$.

### Local Fourier estimate for the ratio

For every $D\asymp M$ and every fixed nonzero integer $k$,
$$
 \mathbb E_{t\in I}\sup_\theta
  \left|\frac1D\sum_{0\le n<D}(w(t+nH)^k-q)e(\theta n)\right|
                                                        =o(1). \tag{3}
$$
This uses the long interval of starts. In particular we need
no uniform Poisson approximation on a single block of length $D$.

We first record the joint moments used to prove (3). Take
$s\le4$ shifts $n_iH$, $|n_i|\ll M$, and fixed nonzero
integers $k_i$. If the $2s$ points $n_iH+vG$, $v=0,1$, are
pairwise separated by more than $3m$, then uniformly
$$
             \mathbb E_t\prod_{i=1}^s w(t+n_iH)^{k_i}
                         =q^s+o(1).                           \tag{4}
$$
Here are the details of the adaptation of
[Poisson §§2–4](paired-poisson.md#2-reduction-to-individual-large-primes).
Split $I$ into residue classes modulo $H$ and each class into
blocks of $W_0=\lfloor\sqrt N\rfloor$ terms. The discarded
ends have total size $O(HW_0)=o(|I|)$. On one block put
$z=X2^{-L}$, $K=\lceil3\sqrt B\rceil$, $U=m e^{2\sqrt B}$.
For each input
$$
       x=t+n_iH+vG+L+l,\qquad 1\le l\le K,
$$
the product $F_P(x)=\prod_{\ell\le P,\,\ell\mid x}(1-1/\ell)$
is fixed. For $P<u\le U$,
$$
 \mathbb E\sum_{\ell\mid x,\,\ell>u}\frac1\ell
                   \ll \frac1{u\ln u}+\frac B{W_0}.
$$
This follows from $1/\ell+1/W_0$ for the divisibility
probability, since $H$ has no prime above $P$. The bound
also holds at $u=P$ and through slot $3m$.

Use $V(x)=xF_P(x)(1-\prod_{\ell>P,\,\ell\mid x}(1-1/\ell))
-\mathbf1_{(x,\Pi)=1}$. Truncating at $K$, discarding the
indicator and removing primes above $U$ costs $o(1)$ in mean
absolute value in the turn. Indeed use the preceding bound
with factors $z2^{-K}$ and $z$ for the two tails, $O(2^{-L})$
for the indicator and $V(x)\le x$ beyond $3m$. Linearizing
the product at the remaining primes costs
$O(z(P^{-2}+B^2/W_0))=o(1)$ by counting pairs of distinct
divisors. Replacing $x/X$ in each coefficient by its value
at the first point of the block costs $O(zB W_0H/X)=o(1)$.
The resulting phase is the sum, over the $2sK$ labels, of
$$
       c z2^{-l}\sum_{P<\ell\le U,\,\ell\mid x}1/\ell ,
       \qquad B^{-1}\ll|c|\ll1 .
$$
The constants $c$ include the signed $k_i$, the frozen ratios
and the small-prime products. Their lower bound follows from
Mertens' theorem.

As in Poisson §3, discard primes through $mB^2$ above $P$,
then all prime divisors of differences of distinct labels.
There are $O(K)$ distinct differences and all are nonzero.
The absolute value of their product has logarithm $O(Km)$, so the total
probability cost is $O((\ln B)/\sqrt B+K^2/B^3+KU/W_0)=o(1)$.
For each remaining prime the labels are exclusive. The
independent-prime model gives the correct expectation up to
$o(1)$ by the stopped expansion of Poisson §3. Its mean count
is $O(K\sum_{P<\ell\le U}1/\ell)=O(1)$, and the CRT rounding
error at any fixed truncation order $R$ is
$O_R((1+KU)^R/W_0)=o(1)$ before sending $R$ to infinity.

In the logarithm of the model expectation, the single-label
sum at slot $l$ is
$$
       \sum_{P<\ell\le U}\frac{e(cz2^{-l}/\ell)-1}{\ell}
       =-\sum_{P<\ell\le z2^{-l}}1/\ell+O((\ln B)/B).
$$
This is the prime integral estimate of
[Poisson §4](paired-poisson.md#4-the-poisson-exponent-and-cancellation),
uniform for the displayed range of $c$. Restoring the discarded
primes and taking the logarithm have combined error $o(1)$
over all labels as there. The sum of the reciprocal sums
over $l$ is
$$
        \frac1B\sum_{l\ge1}\big(\ln(z/P)-l\ln2\big)_++o(1)
                          =\frac1{32\ln2}+o(1).
$$
Each shifted copy contributes twice this quantity to the
negative exponent, proving (4).

Now write $f_n=w(t+nH)^k-q$. For a fixed positive $d$ with
$|G-dH|>3m$, the mean square over $t$ of
$D^{-1}\sum_{0\le n<D-d} f_{n+d}\overline{f_n}$ is $o(1)$.
For each $n$ only $O(1)$ partners $n'$ in its expansion fail
the separation condition for the four shifts
$n,n+d,n',n'+d$, since $H/m\to\infty$. For the others the centered
moment is $o(1)$ by (4) applied to all subproducts.
Use van der Corput with any fixed number $A$ of shifts.
Each twist is constant of modulus one in the corresponding
correlation and at most
one $d$ in $[1,A)$ fails $|G-dH|>3m$. This bounds the left
side of (3) by $O(A^{-1/2})+o_A(1)$. Let $A$ grow.

## 3. Removing the step-prime congruence on the row displacement

Let $\nu$ be any probability measure on the legal primes with
$\max_p\nu(p)\le C\ln M/M$, for any fixed $C$. This includes
the measures in the theorem, and uniform measures on subsets
of fixed positive relative density. Write
$W=\lfloor N^{1/3}\rfloor$. For any common sequence $|f|\le1$,
$$
 \mathbb E_{p\sim\nu,t\in I}
 \left|
    \mathbb E_{0\le l<W,\,p\mid l} E_p f(t+2lH)
       -\mathbb E_{0\le l<W} E_p f(t+2lH)
 \right|^2=o(1).                                             \tag{5}
$$
This removes the divisibility condition even though the
function being averaged depends on $p$ through its upper
endpoint.

For fixed $t$, let $U_p(l)$ denote the mean of $E_p f(t+2nH)$
over $0\le n<W$, $n\equiv l\bmod p$, minus the unweighted
average of these means over the $p$ classes. It is $p$-periodic,
has zero mean and is bounded by two. Average the left side of
(5) also with $t$ translated by $2sH$ for $0\le s<\lfloor\sqrt W\rfloor$,
at cost $o(1)$. Moving the endpoints of the two short windows
back changes the difference inside the modulus to $U_p(s)$
up to $O(W^{-1/2}+M/W)$. This includes the cost of equalizing
the class weights. Since the residues of $s$ are uniform up
to $O(M/\sqrt W)$ in total variation, it suffices to bound
$\sum_p\nu(p)\mathbb E_{l\bmod p}|U_p(l)|^2$ uniformly in $t$.

By the definition of $U_p$ this last expression equals
$$
 \mathbb E_{0\le n<W}\overline{f(t+2nH)}
     \sum_p \nu(p) f(t+(2n+p)H)\overline{U_p(n)}
                      +O(M/W).
$$
Apply Cauchy to remove the first factor. In the resulting mean
square the diagonal costs $O(\max\nu)$. For $d=p'-p\ne0$
translate to $j=n+(p-1)/2$. The two remaining values of $f$
occur at $t+(2j+1)H$ and $t+(2j+1+d)H$, independently of $p$.
The boundary cost summed over all pairs is $O(M/W)$. We can
therefore bound the contribution at difference $d$ by the
root mean square over $0\le j<W$ of
$$
  \sum_{p'-p=d}\nu(p)\nu(p')
    \overline{U_p(j-(p-1)/2)} U_{p'}(j-(p-1)/2).
$$
Distinct summands before their weights are orthogonal up to
$O(M^4/W)$ by CRT. In fact at least one prime occurs only once
and its factor has mean zero. Reversing the pair would reverse
the nonzero difference. Summing the root mean squares gives
$$
 \ll \sqrt M\left(\sum_{p,p'}\nu(p)^2\nu(p')^2\right)^{1/2}
                         +M^2/\sqrt W=o(1).
$$
This proves (5).

Define $F_p(f;t)=\mathbb E_{0\le l<W} E_p f(t+2lH)$.
For each $j$ in (2) we may first smooth both factors
independently over the shifts in (5) with $p\mid l$. Indeed
translating $t$ and adjusting $r$ by the difference of the
two smoothing indices divided by $p$ costs $O(WH/|I|+W/N)$.
Then (5) replaces both factors by the corresponding $F_p$,
with absolute errors tending to zero in $\nu$-mean. To apply
(5) at the remote or reference point translate the $t$ average
back to $I$ at cost $O(T/|I|)$. Finally $F_p$ varies by
$O(M/W)$ under any shift $2lH$, $|l|\le2M$. We may add
an independent uniform residue in $[0,p)$ to $pr$, obtaining
a uniform integer $n\in[pN,2pN)$. This proves
$$
  \mathbb E_{p\sim\nu} B_p\le
    \mathbb E_{p,t,n} |F_p(a_j;t+2nH)|
                    \max_{i=0,1}|F_p(b_j;t+ipH)|+o(1).        \tag{6}
$$

## 4. A common bound for both parities

We will dominate the two local means on the right of (6) by
nonnegative functions independent of $p$. These functions are
averages of squared moduli of conditional means of $a_j,b_j$.
We construct the conditioning so that it preserves the limiting
law of $w$.

### Fourier projection on a short block

Take a large fixed integer $K>1$ and $D=2KM$. For each $u$,
place the $2J$ sequences $a_j,b_j$ on the cyclic block
$u+kH$, $0\le k<D$, and multiply each by either parity
indicator to get $4J$ functions. Denote by $\mathcal L_u$
the union of their frequencies with normalized Fourier
coefficient of modulus $>\eta$, for a small fixed $\eta>0$.
By Parseval $|\mathcal L_u|\le4J/\eta^2$.

For one sequence $f$ and either parity $\sigma$, consider
$$
        \mathbb E_{0\le k<D,\,k\equiv\sigma\ (2)}
                                    E_p f(u+kH).               \tag{7}
$$
Replacing the upper endpoint by its cyclic version costs
$O(1/K)$. The cyclic expression is twice the inner product of
the parity restriction $f_\sigma$ with a translate of the
other restriction $f_{1-\sigma}$, since $p$ is odd. Project
both onto $\mathcal L_u$. The cross terms vanish exactly.
The term from frequencies outside $\mathcal L_u$ has
$\nu$-mean absolute value $O_{K,C}(\eta^{1/4})$.
Indeed up to the factor two it has the form
$\sum_l c_l e(lp/D)$ with $\sum|c_l|\le1$ and
$\max|c_l|\le\eta^2$. We have
$$
             \sum_{d\bmod D}|\mathbb E_{p\sim\nu}e(dp/D)|^4
                                           \ll_{K,C}1
$$
by the [prime fourth moment bound](paired-gap-separations.md#6-fourth-moment-for-the-enlarged-auxiliary-primes).
Explicitly the number of prime quadruples in $[M,2M]$ with
equal differences is $O(M^3/(\ln M)^4)$. Since $D>2M$ the
congruence of differences is equality, and multiplication by
$D(\max\nu)^4$ gives the bound. Expand the second moment of
the sum in $p$. Hölder on one index with
$\|c\|_{4/3}\le\eta^{1/2}$, then the $\ell^1$ bound on the
other, prove the assertion.

### Recording the selected phases

Fix an integer $R\ge2$. Choose $k$ uniformly on the block.
Record its parity and, independently given $k$, a label
$h_l\in\{0,\ldots,R\}$ for every $l\in\mathcal L_u$. Use
$$
 \Pr(h_l=h\mid k)=\frac{1}{R+1}
        K_R\left(\frac{lk}D-\frac{h}{R+1}\right),\qquad
 K_R(x)=\frac1R\left|\sum_{j=0}^{R-1}e(jx)\right|^2 .
$$
These are probabilities by the Fourier expansion of the
Fejér kernel $K_R$. The same expansion gives
$$
 \mathbb E(e(h_l/(R+1))\mid k)=(1-1/R)e(lk/D),\qquad
 \mathbb E|e(h_l/(R+1))-e(lk/D)|^2=2/R .
$$
Denote all the labels, including parity, by $\Lambda$.
This randomization makes the label probabilities finite
trigonometric sums even when the selected frequencies depend
on the whole block.

Let $g=f_\sigma$, and take its conditional mean $g_*$
given $\Lambda$. For $l\in\mathcal L_u$ the coefficient
$\mathbb E[(g-g_*)e(-lk/D)]$ has modulus at most $\sqrt{2/R}$
by subtracting $e(-h_l/(R+1))$ from the character and applying
Cauchy. The functions $e(lk/D)$ remain orthonormal on the
joint probability space of $k,\Lambda$. Thus the norm of
the projection of $g$ onto $\mathcal L_u$ is at most
$\|g_*\|_2+\sqrt{2|\mathcal L_u|/R}$. Apply $2xy\le x^2+y^2$
to the two projected norms. Because parity was recorded,
the sum of the two conditional squared norms is exactly
$\mathbb E_\Lambda|\mathbb E(f\mid\Lambda)|^2$. Thus the
modulus of (7) at **either** parity is bounded by
$$
               \mathbb E_\Lambda|\mathbb E(f\mid\Lambda)|^2
                                  +e_p(u),                     \tag{8}
$$
where $e_p(u)\ge0$ can be taken bounded and, for each $f$,
$$
 \sup_u\mathbb E_{p\sim\nu}e_p(u)
   =O(K^{-1}+\sqrt{J}/(\eta\sqrt R))+O_{K,C}(\eta^{1/4}).
$$
Here and below the labels are used only in bounding the
original means. No rows of the trial are conditioned or omitted.

Let $\mu_{u,\Lambda}$ be the conditional law of $(a,b)$ on
this block. For $u$ uniform on $I$ and then $\Lambda$ drawn
with its block probabilities, any limit of the distributions
of $\mu_{u,\Lambda}$ is supported on laws with
$$
                  a/b\sim q\delta_1+(1-q)d\theta,             \tag{9}
$$
where $d\theta$ is Haar probability on the unit circle.
Indeed for any fixed $k_0\ne0$ the conditional centered moment
of $w^{k_0}$ times the probability of a label tuple is the
block average of $w^{k_0}-q$ times a trigonometric polynomial
in the index $k$. It is the product of the label probabilities
and the parity indicator that supplies this polynomial.
Its coefficient sum in absolute value and the number of
possible tuples are bounded in terms of $J,\eta,R$.
Consequently (3) makes the mean absolute conditional centered
moment $o(1)$, even with the block-dependent frequencies.
All these moments are continuous functions of the law, so
(9) follows by compactness and uniqueness of Fourier moments.

### Returning to the long window

At each $t$, draw $u=t+lH$ with $0\le l<2W$ uniform,
then draw $\Lambda$ as above. Denote expectation over these
draws by $\mathcal E_t$ and set $\mu=\mu_{u,\Lambda}$.
For any law $\mu$ of units $(a,b)$ write
$$
        x_j(\mu)=|\mathbb E_\mu a^{2^j}|^2,\qquad
        y_j(\mu)=|\mathbb E_\mu b^{2^j}|^2.
$$
Put $X_j(t)=\mathcal E_t x_j(\mu)$ and
$Y_j(t)=\mathcal E_t y_j(\mu)$.
For each $l$, use (7) with $\sigma=l\bmod2$. The average
over $l$ of these correlations differs from $F_p(f;t)$ by
$O(D/W)$, since each even index away from the boundaries
receives the same weight. The bounds in (8) average to the
corresponding $X_j(t)$ or $Y_j(t)$ up to the error terms.
Shifting these functions by $pH$ costs $O(M/W)$, so the
reference displacement in (6) can now be dropped. For the
errors in (8), translate the $t$ average back to $I$ for
each fixed displacement before averaging over $p$.
The maximum over two references costs at most the sum of
their errors.

It follows that for each $j<J$ and any fixed $\xi>0$,
$$
          \mathbb E_{p\sim\nu} B_p
             \le\mathbb E_{p,t,n} X_j(t+2nH)Y_j(t)+\xi+o(1).
                                                               \tag{10}
$$
First choose $K$ large, then $\eta$ small, then $R$ large,
with $J,\xi,C$ fixed. The distribution of $\mu$ after also
averaging $t$ over $I$ still satisfies the limiting assertion
(9), by the $O(WH/|I|)$ boundary error.

## 5. Combining the row displacements

For any real functions $0\le X',Y'\le1$, put
$v=X'+Y'-1-\rho$ and $z=X'-Y'$. Then
$$
 \mathbb E_{p,t,n} X'(t+2nH)Y'(t)
      \le \frac14\mathbb E_t
      [(X'+Y')^2+(\alpha-1)v^2+\beta z^2]+o(1)                 \tag{11}
$$
with the following choices.

| Distribution $\nu$ | $\alpha$ | $\beta$ |
|---|---:|---:|
| Any distribution with the weight bound in §3 | $3$ | $.84$ |
| Uniform legal primes | $3$ | $.71$ |
| Endpoint mixture in (1) | $7/2$ | $.455$ |

Periodize on $I$, at cost $O(T/|I|)$. At one Fourier
frequency let $\phi=\mathbb E_{p,n}\exp(\mathrm i n\theta)$
with $\theta$ the angle in radians per stride $2H$.
Use $2X'=1+\rho+v+z$ and $2Y'=1+\rho+v-z$.
Translation invariance cancels the constant and linear terms
in (11) after subtraction. By Parseval the remaining
matrix on the coefficients of $v,z$ has diagonal entries
$\alpha-\Re\phi,\beta+\Re\phi$ and off-diagonal of modulus
$|\Im\phi|$. Its first diagonal entry is positive. The
determinant condition is
$$
               \alpha\beta+(\alpha-\beta)\Re\phi-|\phi|^2
                                                      \ge0.   \tag{12}
$$

Take $\theta$ in $[-\pi,\pi]$. If $MN|\theta|\to\infty$ then
$\phi\to0$ by the geometric sum. Otherwise take a subsequence
with $MN\theta\to s$. At a fixed $p$ the conditional multiplier
is $\Phi(ps/M)+o(1)$, uniformly in the primes, with
$\Phi(y)=\int_1^2\exp(\mathrm i y t)\,dt$. Since the determinant
is concave in $\phi$, in the first line of the table we may
check just $\Phi(s)$ at all real $s$. For the second line
the prime number theorem gives $\int_1^2\Phi(us)\,du$.
For the third we check $(2\Phi(s)+\Phi(2s))/3$ and allow for
the width $\epsilon$ of each interval.

By conjugacy it suffices to use $s\ge0$. For $s\ge4$ the
bound $|\Phi(us)|\le2/(us)$ gives $|\phi|\le1/2$ in the
first two cases and at most $(2/3+1/(3(2-\epsilon)))/2$
in the last, up to vanishing errors. Both are strictly
below the relevant $\beta$, which suffices for (12).
On $0\le s\le4$ the
[verifier](experiments/paired_intact_step_average.py)
checks a lower bound $.008$ for the three determinants on
the grid of step $1/2000$ with the exponential replaced by
its degree $60$ Taylor polynomial. The uniform exponential
error is at most $16^{61}/61!<10^{-9}$. The exact determinant
has derivative bounded by $17$, since the multiplier has
derivative bounded by $3$. The endpoint intervals cost
at most $6\epsilon$ in the multiplier, by $|\Phi'|\le3/2$,
and hence $6\epsilon(\alpha-\beta+2)$ in the determinant.
All errors together are less than $.008$, including the
grid cost $17/4000$. This proves (11).

Use $|z|\le2-X'-Y'=1-\rho-v$ in (11). We obtain
$$
 \mathbb E_{p,t,n} X'(t+2nH)Y'(t)
    \le \rho+\frac{1+\beta}{4}(1-\rho)^2
                     +\mathbb E_t[c v+d v^2]+o(1),             \tag{13}
$$
where $c=((1+\rho)-\beta(1-\rho))/2$ and $d=(\alpha+\beta)/4$.

## 6. Simultaneous doubling and the final bounds

The estimate on laws that we need is the following. If $U,V$
are any two unit random variables with Haar ratio, set
$\gamma_j=\Re\mathbb E(U^{2^j}+V^{2^j})-1$. Then
$$
       \frac1J\sum_{0\le j<J}(\gamma_j+.18\gamma_j^2)
                       \le .00470+O(1/J).                     \tag{14}
$$
Section 7 gives the proof with an absolute error constant.

### Concentrating the atom

We can enlarge the two functions in (10) by concentrating
the common part of the ratio law at a single unit. To do
this before taking limits, take a continuous function
$h_\tau(w)=(1-|w-1|/\tau)_+$ with $\tau>0$. To $x_j(\mu)$ add
$$
   \frac12\mathbb E_{\mu\otimes\mu}
        h_\tau(w_1)h_\tau(w_2)|a_1^{2^j}-a_2^{2^j}|^2 ,
$$
where the subscripts $1,2$ here denote independent draws from
$\mu$ and $w_i=a_i/b_i$. Add the analogous quantity using $b$
to $y_j(\mu)$. These increased functions are continuous in
$\mu$ and bounded by one by the independent-copy variance
identity. Use their $\mathcal E_t$ means for $X',Y'$ in
(10) and (13). Convexity bounds $cv+dv^2$ from above
by the $\mathcal E_t$ average of the same polynomial applied
to the increased sum of squared means minus $1+\rho$.

For fixed $J,\xi$ take a subsequential limit of the
distributions of the conditional laws $\mu$ along a subsequence
realizing the upper limit in (10). The resulting single-law
bound passes to this limit by continuity. Next take
$\tau\downarrow0$ by bounded convergence. By (9) the limiting
ratio law within almost every $\mu$ has atom $q$ at one.
The addition to $x_j$ is now $q^2$ times the variance of
$a^{2^j}$ on that atom, and similarly for $y_j$. Equivalently,
draw $\zeta$ from the common unit on the atom, replace
the entire atom by $(\zeta,\zeta)$ leaving the complementary
law unchanged, and average the new squared means over
$\zeta$. Apply convexity of $cv+dv^2$ once more to use this
last draw separately. Use the same draw for all $j$.

### The complementary law

Divide both units by $\zeta$ before taking powers. This leaves
the squared moduli unchanged. Write $U,V$ for the resulting
units on the complementary law and $A,C'$ for their means
after raising to $2^j$. Their ratio remains Haar, so
$D_*=1-|A|^2-|C'|^2\in[0,1]$ by Bessel with the constant
and the ratio. Put $r_0=1-q$ and $t_*=2qr_0$. Then
$$
   v=|q+r_0 A|^2+|q+r_0 C'|^2-1-\rho
      =t_*\gamma_j-r_0^2 D_* .
$$
Here $|\gamma_j|\le1+\sqrt2<5/2$. All three rows of the
table satisfy
$$
           d(5t_*+r_0^2)<c,\qquad dt_*<.18c .
$$
Expanding the quadratic and using $D_*^2\le D_*$ gives
$$
          c v+d v^2\le c t_*(\gamma_j+.18\gamma_j^2).
$$
Average (10) and (13) over $0\le j<J$ and apply (14).
The bounds after passage to the limit are independent of
the choices made for the error $\xi$. Send $\xi$ to zero
and then $J$ to infinity. This proves
$$
       \limsup\mathbb E_{p\sim\nu}B_p
          \le \rho+\frac{1+\beta}{4}(1-\rho)^2+.00470 c t_* .
                                                               \tag{15}
$$
The right side is strictly below $.84815,.84727,.84555$
respectively, as checked in the verifier. In the first case
one can take $\nu$ uniform on any hypothetical exceptional set
of fixed positive relative density. The other two choices of
$\nu$ give the stated averages directly.

## 7. The two-angle certificate

Write $U=e(x)$, $V=e(x-w)$ with $w$ Haar modulo one.
Let $D_0(x)=1-\cos(2\pi x)$ and put
$$
  C(w,x)=D_0(x)+D_0(w-x)-D_0(w),\qquad F=C-.18 C^2 .
$$
At time $j$ the negative mean of $C$ is $\gamma_j$, since
$2^j w$ is Haar. Thus $\gamma_j+.18\gamma_j^2$ is bounded
above by the negative mean of $F$ at that time.

Take $u$ with $64u=w$ modulo one by choosing a uniform
preimage at the initial time. The two coordinates $u,x$
then advance by simultaneous doubling, with $u$ always
Haar. A bounded periodic potential $P_*$ contributes only
$O(1/J)$ to the average through
$P_*(u,x)-P_*(2u,2x)$. We verify that
$$
       F(64u,x)+P_*(u,x)-P_*(2u,2x)
$$
has mean at least $-.00470$ under **every** law with $u$
Haar. This implies (14).

Use $R_*=256$, $M_*=64R_*$ and $S=2^{26}$.
The [integer verifier](experiments/paired_intact_step_average.py)
constructs an $M_*\times R_*$ table by thirty iterations.
Use its periodic bilinear interpolant divided by $S$ as $P_*$.
The check uses only the resulting entries, whose absolute
values are below $100S$. On the grid with twice the resolution
in each coordinate, compute the displayed expression,
take a minimum over $x$ at each $u$ and sum the minima.
In the integer units of the code the sum is
$$
                          -9779385621 .
$$
The linear interpolant of the row minima is a lower bound
for the bilinear interpolant of the expression. Its integral
against any law with $u$ Haar is the arithmetic mean of the
minima. The two potential terms interpolate exactly on this
grid before integer rounding.

For either coordinate of $C$ we have
$|C|\le4$, $|C'|\le4\pi$, $|C''|\le8\pi^2$. Thus
$|F''|\le3.2\cdot8\pi^2$ in either coordinate.
In the fine grid, both $64u$ and $x$ advance by $1/(2R_*)$
in their respective directions. The one-variable linear
interpolation error is bounded by the second derivative
bound times the squared spacing divided by eight. Applying
this in each variable gives a total error at most
$8\pi^2/(5R_*^2)$.

The code uses a rational enclosure of $\pi$ and the cosine
series through degree $44$. Each integer entry for $D_0$
has error below two units, so the entry for $C$ has error
below six. The map $v\mapsto v-.18v^2$ has derivative of
absolute value below three on $[-4-6/S,4+6/S]$. Including
the division in the quadratic and the two midpoint roundings
of the potential, $32$ integer units suffice. All table
operations fit in signed 64 bits, in particular
$9(4S+6)^2<2^{63}$. We obtain
$$
          \frac{9779385621}{2M_*S}+\frac{32}S+
                    \frac{8\pi^2}{5R_*^2}<.00470 .
$$
The same verifier checks (12) and the numerical inequalities
in §6 using rational arithmetic. Run it with Python 3.9 or
later and NumPy.

~~~sh
python3 experiments/paired_intact_step_average.py
~~~

## 8. A limitation with the true omission field

For one fixed gap at one scale, allow a free complete unit
$b_*(t)=e(2^t\theta)$ and set $a_*(t)=b_*(t)w(t)$ with the
**actual** two-corner ratio $w$ of §2. Use the corresponding
units in the right side of (2) at $j=0$. A single choice of
$\theta$ gives real parts above $.84387$ simultaneously
for both references and every legal step. The same holds
if the actual $o(1)$ reference tail is restored. This model
illustrates why the common sequence, doubling and omission
laws used here cannot by themselves force the level $\rho$.

Let $\sigma(t)$ be a periodic square wave of period $9T$,
zero for the first half and one for the other half, rounding
the midpoint to an integer. With
$d(t)=-\sigma(t)(Z_L(t)-Z_\infty(t))$ put
$\varepsilon_t=\operatorname{ctr}(d(t+1)-2d(t))$, where
$\operatorname{ctr}$ takes representatives in $[-1/2,1/2)$.
By the entering-slot bound in §2 and the frequency of switches,
$\mathbb E_{t\in I}|\varepsilon_t|=o(1)$. The sequence
$$
               d(t)+\sum_{j\ge0}2^{-j-1}\varepsilon_{t+j}
$$
doubles exactly modulo one. Choose $\theta$ to realize it
from the start of $I$ onwards. By geometric truncation,
$b_*(t)=w(t)^{-\sigma(t)}+o(1)$ in mean distance on $I$
and all the needed translates by $O(T)$. Since $h/T=o(1)$,
the two endpoint units of a step use the same value of
$\sigma$ up to $o(1)$ in mean. Thus, with $W_p=E_p w$,
$$
       E_p b_*(t)=W_p(t)^{-\sigma(t)}+o(1),\qquad
       E_p a_*(t)=W_p(t)^{1-\sigma(t)}+o(1)
$$
in the same sense.

On the remote side average first over $r$. There are $O(1)$
intervals of constant $\sigma(t+2rh)$. On those of length
at least $\sqrt N$ the [Poisson law](paired-poisson.md#1-statements)
replaces $W_p$ by $\rho$ in the average, uniformly in the
start. The shorter pieces cost $o(1)$. The resulting weight
$\mathbb E_r\rho^{1-\sigma(t+2rh)}$ varies by $O(k/N)$
under $t\mapsto t+2kh$. In the remaining $t$ average insert
these translations for $0\le k<\lfloor\sqrt N\rfloor$.
The reference square wave changes on a proportion $o(1)$.
Apply the same Poisson estimate to the reference unit along
this progression, rebasing into $[N,2N)$ and discarding
$O(T)$ boundary starts if necessary. The model mean equals
$$
         \mathbb E_{t,r}\rho^{1-\sigma(t+2rh)+\sigma(t)}+o(1).
$$
The autocorrelation of the sign $2\sigma-1$ at displacement
$u$ periods is $1-4\|u\|+o(1)$, where $\|u\|$ is distance
to the nearest integer. Hence the last expression equals
$$
 \left(\frac{1+\rho}2\right)^2
   -\left(\frac{1-\rho}2\right)^2
        \frac1x\int_x^{2x}(1-4\|u\|)\,du+o(1),
          \qquad x=\frac{2p}{9M}.
$$
The normalized integral is $1-6x$ on $[2/9,1/4]$ and
$10x+1/x-7$ on $[1/4,4/9]$. By convexity on the latter
interval and the endpoint values it is at most $-11/36$
throughout. This proves the claimed lower example.
