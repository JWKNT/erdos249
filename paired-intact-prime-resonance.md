# Prime harmonics of two complementary proper-divisor sums

Split the actual proper divisors into two parts using one interval
of large primes. At a positive proportion of starts, the first
part has Fourier norm of order $\sqrt N$, the largest possible
order on $N$ rows. Its omission has norm $N^{o(1)}$.
The second part agrees with the full list on nearly every row
and has an Euler formula with **no divisibility tests at those
primes**. Unless both original signed gains are positive by
a constant on average, this second part must also have Fourier
norm of order $\sqrt N$.

The large coefficients occur at primitive fractions of the
selected primes and on the original Fourier grid. The proof
uses the first harmonic, with the original odd pairing in both
parts. We do not have the upper bound on the second part that
would force a gain for the intact lists.

## 1. Statement

Use [Routes §1](paired-intact-routes.md) with any original strict
gap $G$ and legal step $h=2p_*\Pi$. Write
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad P=m/10,\quad
  \Pi=\prod_{q\le P}q,\quad H=2h,\quad N=\lfloor X^{.8}\rfloor,\\
 I=[2.557X,2.633X]\cap\mathbb Z,\quad
 L=\lfloor\log_2(X/(m\exp(\sqrt B/4)))\rfloor,\quad Y=X2^{-L}.
 \end{gathered}
$$
Products over $q$ are over primes. Use the uniform rows $N\le r<2N$,
$x=t+Hr$ for $t\in I$, and $e(u)=\exp(2\pi\mathrm i u)$.
For a sum $U(n)$ put
$$
 \begin{aligned}
 D_j(U)&=\sum_{s=1}^j2^{-s}\Delta_h\Delta_G U(x+s),\\
 f_U&=e(D_L(U)),\qquad w_U=e(D_L(U)-D_\infty(U)),\\
 F_a(\theta)&=\mathbb E_r a(r)e(-\theta r),\qquad
       \|a\|_A=\sum_{z\bmod N}|F_a(z/N)|.
 \end{aligned}
$$
All statements on Fourier magnitudes are invariant under the
constant rotations at either original reference.

Use a sufficiently small fixed $\epsilon>0$ and put
$$
 Q=\lfloor m\sqrt N\rfloor,\qquad
       \mathcal P=\{p\text{ prime}:Q<p\le(1+\epsilon)Q\}.
$$
Split the original sum
$$
  V(n)=\sum_{\substack{1<d<n,\ d\mid n\\(n/d,\Pi)=1}}\varphi(d)
                   =A(n)+C(n)
$$
by assigning $d$ to $A$ exactly when **every** prime divisor
of $n/d$ belongs to $\mathcal P$. Use the same split at every
slot, column and start.

For fixed large constants $K,K'$ use the two frequency sets
$$
 \begin{aligned}
   \mathcal F&=\{a/p:p\in\mathcal P,\ 1\le a<p,\
                                    \|a\overline H/p\|\le K/m\},\\
   \mathcal B&=\{z/N:z\bmod N,\ \operatorname{dist}(z/N,\mathcal F)
                                                \le K'/N\}.
 \end{aligned}
$$
Here $\bar H$ denotes inverse modulo $p$ and distances are on the circle.

**Theorem.** At $\gg X$ starts in $I$, the following holds for
$U=A$. In each of $\mathcal F,\mathcal B$ there are $\gg N$
distinct frequencies $\theta$ satisfying
$$
 |F_{f_U}(\theta)|\gg N^{-1/2},\qquad
      \max_{W\in\{A,C,V\}} |F_{w_W}(\theta)|\le N^{-3/4}.       \tag{1}
$$
In particular $\|f_U\|_A\gg\sqrt N$, while
$\|w_W\|_A\le N^{o(1)}$ for all three sums at every start.


Moreover, either both original normalized signed gains of Routes
with its common taper centered on $I$ are $\gg1$, or at
$\gg X$ starts (1) holds for **both** $U=A$ and $U=C$.
The frequencies may differ for the two sums.

To see the significance of $C$, let $d_*$ be the full part
of $n$ supported on $\mathcal P$ and $n'=n/d_*$. At all
$X\le n\le5X$ we have $n'>1$ since two pool factors have
product below $X$ and three exceed $5X$. Write
$F_P(n)=\prod_{q\le P,\ q\mid n}(1-1/q)$. Then
$$
 \begin{aligned}
 A(n)&=(d_*-\varphi(d_*))\varphi(n'),\\
 C(n)&=nF_P(n)\left(1-\prod_{\substack{q>P,\ q\mid n\\
                          q\notin\mathcal P}}(1-1/q)\right)
                           -\mathbf1_{(n,\Pi)=1}.             \tag{2}
 \end{aligned}
$$
Indeed the admissible divisors with both endpoints allowed
sum to $nF_P(n)$ by the divisor identity for $\varphi$.
The terms with complement supported on the pool including
complement 1 sum to $d_*\varphi(n')$. Removing endpoints
gives (2). When just one $p\in\mathcal P$ divides $n$ to
multiplicity one, $A(n)=\varphi(n/p)$.
At every trial the whole finite list for $C$ agrees with
that for $V$ on a fraction $1-O(\epsilon)$ of the rows.
Indeed each of the $4L$ labels has pool hit probability
at most $\sum_{p\in\mathcal P}(1/p+1/N)\ll\epsilon/m$ by
the prime number theorem. The implied constant is absolute
for sufficiently large scales depending on $\epsilon$.

## 2. Omission and marked rows

Write $w=w_V$, $f=f_V$, $b=f_A$, $g=f_C=f\bar b$.
For the omission we have
$$
 \begin{gathered}
 \mathbb E_r w=\rho+o(1),\qquad \rho=\exp(-1/(8\ln2)),\\
 \mathbb E_r p\mathbf1_{r\equiv u\bmod p} w
                  =\mathbb E_r w+o(1)
             \qquad(p\in\mathcal P,\ u\bmod p).                \tag{3}
 \end{gathered}
$$
The first assertion is [Poisson §1](paired-poisson.md).
For the second use [Wiener §2 (4)](paired-intact-wiener.md)
at denominator $p$. Its total transfer error over primitive
numerators is $\le pN^{-1+o(1)}=o(1)$. Each primitive
model coefficient is $O(Y/p^2)$ uniformly in the continuous
row parameter. Indeed subtract the model with $p$ always
missing. At each residue the change is bounded by $O(1/p)$
times the sum of absolute phase weights of labels hit there.
Each label hits just one residue, so these weights sum to
$O(Y)$ over the residues. Divide by $p$ for the model
expectation. Summing over numerators now gives (3).
Wiener §2 also gives the claimed $N^{o(1)}$ norm for $w$,
and for $w_C$ since (2) simply deletes prime variables in
the same expansion through the first $3m$ omitted slots.
The remaining tail is negligible by $0\le C\le V$.
Use $w_A=w\bar w_C$ and submultiplicativity for $w_A$.


Take $J=\lfloor .01m\rfloor$. For testing only, discard
from $\mathcal P$ every prime dividing any nonzero difference
between $x+s$, $1\le s\le J$, and another of the $4L$ labels.
All labels are distinct by [Disjoint §2](paired-disjoint.md).
This costs $O(m^2)$ primes by size. Write $\mathcal P'$ for
the remaining set, $M=\#\mathcal P'\asymp_\epsilon Q/m$.
The actual sums keep the original pool. Average $p,s$ uniformly
over $\mathcal P'$ and $1\le s\le J$. Put
$$
 I_{ps}=p\mathbf1_{p\mid x+s},\quad R_t=\mathbb E_{p,s} I_{ps},
 \quad T_t=1-R_t,\qquad
 B_{ps}=e(2^{-s}\varphi((x+s)/p))
$$
with $B_{ps}$ used only on hits. Then
$$
 \mathbb E_r R_t=1+o(1),\quad
 \mathbb E_{t,r} R_t^2\ll_\epsilon1,\quad
 \mathbb E_t E_t\ll\epsilon+o(1),\qquad
 E_t=\mathbb E_{p,s,r}I_{ps}|b-B_{ps}|.                        \tag{4}
$$
Here and below $t$ is uniform on $I$. The first estimate follows
by row counting. For the second, at fixed $r$ count over $t$.
Two different primes $p,q$ cost at most $1+pq/|I|=O(1)$
by CRT. Equal primes at different slots are disjoint and
the diagonal costs $O(Q/(MJ))=O_\epsilon(1)$.
For the last estimate, under weight $I_{ps}$ a second hit
by $p$ elsewhere is impossible. A repeated factor at the
label costs at most $1/p+p/|I|$. Another pool prime $q$
at any label costs at most $1/q+p/|I|$, summing to $O(\epsilon)$
over all other primes and labels. On the remaining rows
$b=B_{ps}$ by (2) and the positive sign at $x+s$.


## 3. Low binary digits of a totient

We claim
$$
         \mathbb E_t D_t>.85,\qquad
         D_t=\mathbb E_{p,s,r} I_{ps}(1-\Re B_{ps}).          \tag{5}
$$
At fixed $p,r$, align $y=t+s$ on the intersection of all
$I+s$, losing only a fraction $O(m/|I|)$ of its length.
The cofactor $z=(y+Hr)/p$ on the hits then runs through
an interval of consecutive integers in $[X/Q,5X/Q]$ of
length $\asymp X/Q$, independently of $s$. Their total
mass with the original marked normalization is $1+o(1)$.
It suffices to lower bound the mean of
$1-\Re e(2^{-s}\varphi(z))$ over $s$ and this interval.

A proportion at least $.92$ of these integers has a prime
$q>X^{.04}$ dividing it simply. Indeed the mean logarithm
of the part supported on smaller primes is at most
$$
       \sum_{q\le X^{.04}}\frac{\ln q}{q-1}
          +O(X^{.04}(Q/X)\ln X)=(.04+o(1))\ln X
$$
by counting multiples of prime powers, whereas
$\ln z\sim .6\ln X$. Multiples of $q^2$ for any
$q>X^{.04}$ have negligible proportion by summing the
integer counts through $5X/Q$.

For such $z=qd$ write $\varphi(z)=(q-1)\varphi(d)$,
$d\le X^{.56+o(1)}$. Except on a negligible fraction we have
$$
             \left|\frac1J\sum_{s=1}^J
                    e(2^{-s}(q-1)\varphi(d))\right|\le .04.     \tag{6}
$$
First discard $v_2(\varphi(d))>.00001m$. Indeed
$$
       \sum_{d\le5X}\frac{2^{v_2(\varphi(d))/2}}d\le X^{o(1)}.
$$
The Euler factor at 2 is bounded. The logarithm of the product
over odd primes is bounded by a constant times
$\sum_{q\le5X,\ q>2}2^{v_2(q-1)/2}/q=o(\ln X)$.
When $2^{v_2(q-1)}\le\ln X$ use Mertens, and for each larger
power $2^j$ use the integer harmonic sum
$\sum_{2\le b'\le5X,\ b'\equiv1\bmod 2^j}1/b'\ll2^{-j}\ln X$.
Hence the discarded $d$ have reciprocal sum $O(X^{-c})$
for some $c>0$, and each has at most $5X/(Qd)$ choices of $q$.


For fixed remaining $d$, let $q$ vary over all integers modulo
$2^J$. The low $J$ bits of $(q-1)\varphi(d)$ are independent fair
bits after the initial $v_2(\varphi(d))$ zeros. Discard the first
$v_2(\varphi(d))+10$ summands in (6) at cost below $.004$.
Keep only the leading ten fractional bits of the other turns,
at cost at most $2\pi/1024$. The resulting units have mean
zero and are independent within each residue class of $s$
modulo ten, since their bits are disjoint.
The fraction violating (6) is at most $\exp(-c' m)$ for some
$c'>0$ by the bounded independent exponential tail inequality
applied to real and imaginary parts on each class. A violation
forces a sum of magnitude $\gg m$ on one of these twenty parts.
Thus the total number of exceptional pairs is at most
$$
        \exp(-c'm)\sum_{d\le X^{.56+o(1)}}
                              (5X/(Qd)+2^J)=o(X/Q).
$$
This proves (6) without any prime distribution estimate at
large dyadic moduli. Now $.92\cdot .96>.85$ proves (5)
by nonnegativity on the remaining integers.

## 4. Correlations with the two actual sums

Since $0\le D_t\le 2+o(1)$, an absolute positive proportion of
starts has $D_t\ge .80$. By (4), on an absolute positive
proportion of these we also have
$$
 E_t\le .005,\qquad \mathbb E_r R_t^2\le C_\epsilon
$$
for sufficiently small $\epsilon$ and then sufficiently large
$C_\epsilon$. At all such starts
$$
               \Re \mathbb E_r T_t b
                  \ge D_t-E_t-O(\epsilon)-o(1)>.7,           \tag{7}
$$
since $\mathbb E_r|b-1|\ll\epsilon$ by §1 and the marked
error is at most $E_t$.

Put $V_0(t)=1-|\mathbb E_r f\bar w|^2$.
If $\mathbb E_{t\in I} V_0(t)$ exceeds a sufficiently small
positive constant depending on $\epsilon$, both normalized
signed gains are $\gg1$ by Routes §1. Indeed $H_i(t)\gg V_0(t)$
there by centering at the original reference as in
[Wiener Constant §7](paired-intact-wiener-constant.md),
and the taper has mass $O(X)$.
Otherwise, by Markov we can retain an absolute positive
proportion of the starts in (7) with $V_0(t)$ as small
as needed in terms of $C_\epsilon$.


At each such start choose a unit $\gamma$ with
$\mathbb E_r|f-\gamma w|^2\le2V_0(t)$. Then
$$
 \Re\mathbb E_r\bar\gamma T_t g
  \ge D_t-\sqrt{(2-2\rho+o(1))\,2D_t}
        -E_t-O(\epsilon)-O_\epsilon(\sqrt{V_0(t)})-o(1)>.03.  \tag{8}
$$
Indeed write $T_tg=T_tf+R_t(f-g)+(g-f)$.
The last term costs $O(\epsilon)$ by §1.
The first costs $O_\epsilon(\sqrt{V_0(t)})+o(1)$ by Cauchy
and (3). In the middle term use $f-g=f(1-\bar b)$, replace
$\bar b$ under the mark by $\overline{B_{ps}}$ at cost $E_t$,
and replace $f$ by $\gamma w$ at cost
$O_\epsilon(\sqrt{V_0(t)})$. The final substitution of
$1$ for $w$ costs at most the displayed square root by
Cauchy since $\mathbb E_r R_t|w-1|^2=2-2\rho+o(1)$ by (3)
and $\mathbb E_{p,s,r}I_{ps}|1-B_{ps}|^2=2D_t$.
The numerical bound follows from $D_t\ge .80$.

## 5. Near neighbors of the selected prime fractions

We need the estimate
$$
  \#\{(\theta,\eta)\in\mathcal F^2:\|\theta-\eta\|\le 1/N\}
                                                   \ll_K N .  \tag{9}
$$
Identical pairs are harmless by cardinality and distinct fractions
of the same prime are separated. For two primes $p,q$ we can use
ordinary distance since all fractions avoid the endpoints by
$\gg1/Q$. Put $j=aq-bp$ for the two fractions $a/p,b/q$.
Then $0<|j|\ll m^2$, and at fixed $p,q,j$ there is at most one
pair. The two conditions in §1 imply
$$
 \|j\overline{H q}/p\|\le K/m,\qquad
 \|j\overline{H p}/q\|\le K/m.
$$
Moreover
$$
                  \|j\overline{p q}/H\|\le3K/m               \tag{10}
$$
by CRT since the three fractions with numerators
$j\overline{Hq},j\overline{Hp},j\overline{pq}$ add to
$j/(Hpq)$ modulo one. Here each inverse uses the
denominator of the displayed fraction.

Fix $p,j$. There are $O_K(\varphi(H)/m)$ unit classes of $q$
modulo $H$ satisfying (10). In fact $H'=H/(H,j)=X^{.144\ldots+o(1)}$
and the inverse is equidistributed on units modulo $H'$ as $q$
runs over units modulo $H$. Multiplication by $j/(H,j)$ and
$\bar p$ preserves that distribution. Counting units in an
interval by inclusion and exclusion costs
$O(\tau(H'))=X^{o(1)}$ in the unnormalized count.


For one of these classes $q\equiv q_0\bmod H$ we count primes
in the pool satisfying just the first inverse condition at $p$.
The count is bounded by
$$
         \ll_K \frac{Q}{m^2\varphi(H)}
                       + X^{.24+o(1)}.                       \tag{11}
$$
Here are details of the upper sieve. For $d$ coprime to $H$,
$d\le X^{.02}$, count integers in the interval with that
class modulo $H$, divisible by $d$, coprime to $p$ and obeying
the inverse condition. The count equals
$$
     \frac{\epsilon Q}{Hd}\frac{\#\{a\bmod p:a\ne0,\
                                \|a/p\|\le K/m\}}p
                     +O(\sqrt p \ln^2 p).
$$
Indeed the progression of step $Hd$ has length $<p$ and its
inverse variable is multiplied by the fixed unit $j\bar H$
modulo $p$. Expand the interval of progression indices and
the target interval on $\mathbb Z/p$. Each has sum of absolute
normalized coefficients $O(\ln p)$ by geometric sums.
The zero frequency in the progression indices gives the
displayed main term up to $O(1)$. Every other term has
complete sum $O(\sqrt p)$ by the Kloosterman bound
[Two Prime Slots (4)](paired-intact-two-prime-slots.md)
after the invertible affine substitution. Zero inverse
frequency is elementary.

Take $D=\lfloor X^{.01}\rfloor$ and put
$$
 G_D=\sum_{l\le D,\ (l,H)=1}\frac{\mu^2(l)}{\varphi(l)},\qquad
 \lambda_d=\frac d{G_D}\sum_{\substack{l\le D,\ (l,H)=1\\d\mid l}}
                     \frac{\mu(l/d)\mu(l)}{\varphi(l)}.
$$
Then $\lambda_1=1$, $|\lambda_d|\le d$ and
$\sum_{d,e}\lambda_d\lambda_e/[d,e]=1/G_D$.
For the last identity expand $(d,e)=\sum_{l\mid d,e}\varphi(l)$
and use Möbius inversion. Also
$G_D\ge(\varphi(H)/H)\sum_{n\le D}1/n$ by grouping the harmonic
sum according to the radical of the part coprime to $H$,
allowing arbitrary powers of primes of $H$ in the upper bound.
Majorize the prime indicator by
$(\sum_{d\mid q}\lambda_d)^2$ on this interval. Substituting
the integer counts at $[d,e]$ gives (11), since the main term
costs $O_K(Q/(HmG_D))$, and the error is
$O(D^4\sqrt p\ln^2 p)=X^{.24+o(1)}$.

Summing (11) over the allowed classes modulo $H$ gives
$O_K(Q/m^3)$, since $.24+.1/\ln2<.4$.
There are $O(Q/m)$ choices of $p$ and $O(m^2)$ of $j$.
Thus the pair count is $O_K(Q^2/m^2)=O_K(N)$ as asserted.


## 6. Localizing the test on primitive fractions

For $\theta=a/p$, $p\in\mathcal P'$, $1\le a<p$, put
$\theta'=a\overline H/p$ modulo one. Then
$$
 T_t=\sum_\theta \beta_\theta e(\theta't+\theta r),\qquad
 \beta_\theta=-\frac1{MJ}\sum_{s=1}^J e(s\theta').
$$
Indeed the constant terms of the marked residue indicators
cancel the 1. By geometric sums
$$
 |\beta_\theta|\ll_\epsilon N^{-1/2}
         \min\{1,(m\|\theta'\|)^{-1}\},\qquad
 \sum_\theta|\beta_\theta|^2\ll_\epsilon1,\qquad
 \sum_{\theta\notin\mathcal F}|\beta_\theta|^2\ll_\epsilon1/K.  \tag{12}
$$
For the last two bounds sum over the least residues of
$a\overline H$ at each prime. Before the $O_\epsilon(1/N)$
factor the squared minimum sums to $O(p/m)$, or $O(p/(Km))$
for the tail.

For any subset of terms, the mean square of their sum over
$t,r$ is bounded by an absolute constant times the corresponding
squared coefficient sum. Indeed for fixed $r$ the primed
frequencies are separated by $\gg Q^{-2}\gg1/|I|$,
so this follows by the elementary large sieve in $t$.
Recall the general bound for a set of frequencies having at
most $D_0$ points in each interval of length $1/n$. For any list
on $n$ consecutive integers its normalized transform has sum of
squares there at most $O(D_0)$ times the list's mean square.
Translate the list to indices $0,\ldots,n-1$. For its transform
$F$ bound $|F|^2$ at each point by its mean on the centered
interval of length $1/n$ plus the integral of $2|F F'|$ there.
Sum using the overlap, Cauchy and Parseval. Duality gives the
corresponding synthesis bound used above.

Discard all terms outside $\mathcal F$. Among those left discard
any having more than $D_0$ neighbors in $\mathcal F$ within
$1/N$. By (9) this second deletion costs $O_K(N/D_0)$ terms.
Write $T'_t$ for the remaining test, on the symmetric set
$\mathcal F'$. Thus
$$
      \mathbb E_{t,r}|T_t-T'_t|^2
                       \ll_\epsilon 1/K+O_K(1/D_0).
$$
By choosing $K$ sufficiently large, then $D_0$ sufficiently
large, Markov and Cauchy give
$$
                  |\mathbb E_r T'_t f_U|\gg1                 \tag{13}
$$
on a positive proportion of the starts from §4 for $U=A$,
and also simultaneously for $U=C$ in the second alternative.
Each interval of length $1/N$ contains at most $D_0+1$ points
of $\mathcal F'$. In particular $\mathbb E_r|T'_t|^2\ll1$
at every start by duality and (12). Constants below may depend
on the parameters just fixed.


## 7. Extracting many coefficients

By (12), (13) and symmetry,
$\sum_{\theta\in\mathcal F'} |F_{f_U}(\theta)|\gg\sqrt N$.
For each omission the analogous sum is $N^{o(1)}$ at most.
Indeed expand on the original grid and use the geometric
kernel bound $\min(1,1/(N\|\theta-z/N\|))$. Its sum on
$\mathcal F'$ for each $z$ is $O(\ln N)$ by local multiplicity,
so the omission estimate follows from §2.

To obtain the lower bound on $\mathcal B$, insert in (13)
a taper $0\le\psi\le1$ on the rows, of mean as close to 1
as needed. This costs arbitrarily little by Cauchy and the
mean square bound for $T'_t$. We can arrange
$$
                |F_\psi(\theta)|\ll_\psi(1+N\|\theta\|)^{-2}
$$
by convolving an indicator of the interval shortened at both
ends by $\lfloor\delta N\rfloor$ with the uniform probability
on integers of absolute value at most $\lfloor\delta N\rfloor$
for fixed small $\delta>0$. The matrix
$F_\psi(z/N-\theta)$ from $\mathcal F'$ to the original grid
has bounded absolute row and column sums by local multiplicity,
and both are $O(1/K')$ on entries beyond $K'/N$.
Thus $|F_{\psi T'_t}(z/N)|\ll N^{-1/2}$ by (12), and its
$\ell^2$ norm outside $\mathcal B$ is $O(1/K')$ by Cauchy
and the same row and column bounds. Fixing $K'$ large enough,
Parseval in (13) with the taper, and symmetry of $\mathcal B$,
give $\sum_{\theta\in\mathcal B}|F_{f_U}(\theta)|\gg\sqrt N$.

On either frequency set the squared sum for $f_U$ is bounded
by the large sieve or Parseval. The frequencies at which any
omission exceeds $N^{-3/4}$ number at most $N^{3/4+o(1)}$.
They contribute $o(\sqrt N)$ to the absolute sum by Cauchy.
Since both sets have size $O(N)$, coefficients below
$c/\sqrt N$ contribute $O(c\sqrt N)$. For sufficiently small
$c>0$ Cauchy gives $\gg N$ remaining frequencies, proving (1).

The argument isolates the role of a single actual
$\varphi(n/p)$ on rows with one simple hit. It leaves open
whether the other proper divisors can cancel this dependence
in the complete first harmonic.
