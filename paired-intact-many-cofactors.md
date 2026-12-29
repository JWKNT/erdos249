# Many complete inputs in one column at consecutive starts

On a positive fraction of the trials we can mark
$k=\lfloor\sqrt m/\ln m\rfloor$ entire inputs in the middle
of one remote column. The positions can depend on the row.
Keep them fixed in physical space through a block of consecutive
starts. All nonempty signed sums of the marked turns have
vanishing first harmonic on these rows, averaged over the
starts. The sum to test may be chosen separately at each
start after seeing all positions and cofactors.

We bound the two **intact signed gains** from below using
correlations of the remaining terms with functions of this
information. We also give positive signed gains for simultaneous
changes, including deletion of all marks at once on a positive
fraction of rows. The unchanged comparison is still open.

## 1. Marks, disclosures and results

Use the [disjoint trial](paired-disjoint.md) at any legal gap
$G$ and step $h=2p_*\Pi$. Thus $m=1+\lfloor\log_2 X\rfloor$,
$B=\ln m$, $N=\lfloor X^{.8}\rfloor$, $H=2h=X^{.1/\ln2+o(1)}$,
$e(x)=\exp(2\pi\mathrm i x)$ and $c(x)=\Re e(x)$.
Keep the original odd pairing and all $N$ rows, $N\le r<2N$.
Use the notation and central taper of
[Adaptive Pair §1](paired-intact-adaptive-pair.md#1-statement).
For $i=0,1$ take
$$
 A_i(t,r)=D_L(t+Hr)-D_m(t+ih),\qquad U_i=A_i-Y_i,\qquad
 Y_i=D_\infty(t+Hr)-D_\infty(t+ih).
$$
Write $g_i(t)=\mathbb E_r(c(U_i)-c(A_i))$ and
$H_i(t)=\mathbb E_r\|Y_i\|$ with circular distance to zero.
Use $\bar F$ for the central tapered mean over the scan $I$
and $[F]_\omega=\overline{\omega F}/\bar\omega$ with the
bounded weight of Adaptive Pair (1).

Partition $I$ into consecutive blocks of length
$w=\lfloor\epsilon m/k\rfloor$ for a sufficiently small
absolute $0<\epsilon\le.01$, with at most two partial blocks.
Write $t=t_0+s$, $0\le s<w$, in a full block.
Fix any one column $\sigma=uh+vG$ with $u,v\in\{0,1\}$.
At the anchor $t_0$ search for $k$ integer positions
$j_1<\cdots<j_k$ in $[.4m,.75m]$ with gaps at least $5w$,
satisfying
$$
 \begin{aligned}
 z_d&=t_0+Hr+\sigma+j_d=a_d p_d,\qquad p_d\text{ prime},\\
 2^w&\le a_d\le 2^{2w},\qquad
 a_d=u_d b_d,\qquad u_d=\prod_{p\le m}p^{v_p(a_d)}\le m^{1000},\\
 &\hspace{7mm}p_*\nmid b_d,\qquad
 b_d\text{ has a prime factor at most }m^{10}.
 \end{aligned}                                                   \tag{1}
$$
Products indexed by $p$ are over primes. Each $p_d$ must
be the largest prime factor. Denote success by $E$, false
in partial blocks. Use any one selection on success. Keep
it fixed through the block. The same inputs now occur at
slots $j_d-s$.

On $E$ give a common record $\mathcal R$ through the block.

* Give every pair $(j_d,a_d)$.
* Give $r$ modulo an integer $D\le X^{.01}$ chosen before the
  row. Give the hits of primes through $m^6$ on the four remote
  columns in slots $L+1$ through $L+w+\lceil10B\rceil$ at $t_0$.
* Give any one message with $\exp(o(w))$ possibilities.
  This message may use the entire row.

At each start choose any integer vector $\ell$ from the
record with $|\ell_d|\le2^w$ and **at least one odd entry**.
Use the turn
$$
       P_s=\sum_{d=1}^k\ell_d 2^{s-j_d}V(z_d).
$$
Taking the original sign at a set of marks and zero elsewhere
deletes those inputs when $P_s$ is subtracted.

**Theorem 1.** Some block origin modulo $w$ gives
$\overline{\Pr_r(E)}\ge c_*>0$. For any origin, in every
full block, uniformly in the selection and disclosures,
$$
  \boxed{\displaystyle
    \frac1w\sum_{s=0}^{w-1}\ \sup_{\ell,\,|f|\le1}
       \left|\mathbb E_r\mathbf1_E f(\mathcal R)e(P_s)\right|
                                                   =o(1).}       \tag{2}
$$
The function $f$ and choice of vector may vary with $s$.
One may include the two $e(U_i)$ as additional factors
with either choice of conjugation.

**Theorem 2.** Put
$$
 F_i(t)=\sup_{\ell,\,|f|\le1}
       \left|\mathbb E_r\mathbf1_E f(\mathcal R)e(A_i-P_s)\right|
$$
on full blocks and zero elsewhere. Both intact gains satisfy
$$
   \boxed{\displaystyle
   [g_i]_\omega\ge \frac{2.29}{2\pi}\,\bar F_i-o(1)
                      \qquad(i=0,1).}                           \tag{3}
$$
We have $F_0=F_1$ since the reference contributes a constant
rotation. A positive lower bound on this mean correlation of
the remaining finite inputs at unbounded scales would suffice.

**Theorem 3.** For the origin in Theorem 1 one can select
a subevent $E'\subseteq E$ of positive tapered mean
probability, fixed through each block, such that simultaneously
for both references and every allowed choice,
$$
 \boxed{\displaystyle
  [\mathbb E_r(c(U_i)-c(A_i-\mathbf1_{E'}P_s))]_\omega
                             \ge 2\bar H_i+c_{**}}               \tag{4}
$$
for an absolute $c_{**}>0$ at all sufficiently large scales.
One can add its indicator to the report. In particular the
coefficients in (2)–(4) can remove any nonempty subset of
the marks, with all other terms unchanged.

## 2. Finding enough marks

Put $w=\lfloor\epsilon m/k\rfloor$ with $\epsilon\le.01$.
We obtain an absolute lower bound $c_0>0$ for the probability
of at least one valid position among $5w$ consecutive slots
in the indicated range. Fix the row and vary $t_0$ uniformly
on the central plateau $[2.557X,2.633X]$, shortened by $w$
at each end. The argument at each slot traverses an interval
of length $\asymp X$ in $[X,4X]$.

For a single slot the probability is $\asymp w/m$. Indeed
at fixed $2^w\le a\le 2^{2w}$ the prime number theorem gives
probability $\asymp1/(am)$ of $ap$ there. These events are
disjoint. In the probability on this cofactor interval
proportional to $1/a$, the expected log of the $m$-smooth
part is $\le(1+o(1))\ln m$. To see this, the probability
that $d\mid a$ is at most $(1+O(1/w))/d$ by harmonic
summation, with the same lower estimate for $d\le2^w$.
Sum over prime powers and use Mertens. The exclusion of
$p_*$ costs $o(1)$. The number of prime factors in $(m,m^2]$
has first moment $\ln2+o(1)$ and second moment
$\ln2+(\ln2)^2+o(1)$ by the same calculation. Cauchy and
Markov therefore leave a fixed positive fraction after
imposing all cofactor conditions.

For $R=5w$, let $Z$ count valid slots in a window. Then
$$
              \mathbb E Z^2\ll Rw/m+(Rw/m)^2.
$$
For two slots at distance $s>0$ write $a'p'-ap=s$ and
$d=(a,a')$, so $d\mid s$. For fixed $a,a',s$ the line
of possible $p,p'$ has coprime slopes $a'/d,a/d$ and
parameter length $O(Xd/(aa'))$. At each prime $l\le X^{.0001}$
outside $2aa'$ there are two forbidden classes, or one if
$l\mid s/d$. Put $W(a)=a/\varphi(a)$. By the
[Selberg square (7)](paired-intact-selected-inputs.md#2-counting-residue-classes-with-exclusions)
with support $X^{.005}$ and Mertens the count is
$$
       \ll\frac{Xd}{aa'm^2} W(a)^2W(a')^2W(s/d)+O(X^{.03}).
$$
Indeed the local hit probabilities weighted by $\ln l$
sum to at most $.0002\ln X+O(1)$, and
$1-2/l\le (1-1/l)^2$. Summed over cofactors the rounding
cost is only $X^{.03+o(1)}$ per shift. Moreover
$\sum_{s\le R,\,d\mid s}dW(s/d)\ll R$ and
$\sum_{a\le2^{2w}}W(a)^2/a\ll w$, by expanding the
Euler factors of $W^2$ as a divisor sum with coefficients
$O(1/p)$ at primes and zero at higher powers.
Summing over starting slots gives the claimed bound.

Since $Rw/m\to\infty$ for every fixed $\epsilon>0$,
Cauchy gives $\Pr(Z>0)\ge c_0$ with an absolute $c_0>0$.
Use $\lceil2k/c_0\rceil$ windows separated by $5w$ unused
slots, choosing $\epsilon$ sufficiently small that all fit.
The expected number occupied is at least $2k$, so the
probability of at least $k$ occupied is bounded below by
a positive constant. Average over the rows and all $w$
origins of the block partition. Each successful anchor
contributes $w$ starts of taper one at exactly one origin,
and the total taper mass is at most $|I|$. This proves
the assertion on $c_*$.

## 3. A progression for each possible list

Fix $t_0$ and a list of positions and cofactors as in (1).
The restrictions $b_d\mid z_d$ put $r$ in one residue class
modulo $M=\prod_d b_d\le 2^{2wk}\le X^{.021}$.
Indeed each $b_d$ is coprime to $H$ and a common prime would
divide a nonzero difference smaller than $m$.
For upper bounds we may drop all additional restrictions on
the row, using on this class the affine extension
$$
   V_d(r)= z_d(F_P(a_d)-\varphi(a_d)/a_d)
                     +\varphi(a_d)-\chi_P(a_d),                \tag{5}
$$
where $F_P(a)=\prod_{p\mid a,\ p\le P}(1-1/p)$ and
$\chi_P(a)=\mathbf1_{(a,\Pi)=1}$. On the actual rows this
is exact by multiplicativity since $p_d>a_d$. Write
$\beta_d=F_P(a_d)-\varphi(a_d)/a_d$. The last condition in
(1) and Mertens give
$$
                  m^{-11}\le\beta_d\le1 .
$$

The total cost of the progression majorants is small on
the scale of the block length. Indeed
$$
 \sum_{\rm lists}\frac1M
 \le\left(m^{1001}\sum_{b\le 2^{2w}}\frac1b\right)^k
            =\exp(O(k\ln m))=\exp(o(w)).                      \tag{6}
$$
Here and below take only possible lists, each specifying
positions and cofactors, without demanding that the
selector actually chose them.

On one progression let $R$ consist of the residue and hits
in the second item of the record. Write $\mathbb E_M$ for
uniform expectation on that progression within the rows.
For every choice of functions of $R$ with $|f|\le1$ and integers
$|n_d|\le2^{2w}$, never all zero, we claim
$$
 \left|\mathbb E_M f(R)
   e\left(\sum_d n_d(R)2^{-j_d}V_d(r)\right)\right|
                                  \le \exp(-\omega(w)).          \tag{7}
$$
Here $\omega(w)/w\to\infty$, unrelated to the weight on starts.

To see this, first fix one residue modulo $D$. On that
progression only primes not dividing $MD$ can still give
variable hits. Merge coincident classes at each such prime.
Let $Z$ count primes hit, let $J=\lceil wB^2\rceil$ and
note $J\ln m=o(m)$. With at most $O(w)$ classes per prime,
the sum of local hit probabilities for independent residues
is $O(w\ln B)$. By CRT, each joint choice through $J$
primes has relative counting error $O(X^{-.76})$, since
$MD(m^6)^J\le X^{.031+o(1)}$. Thus
$$
             \mathbb E\binom ZJ\le 2(Cw\ln B)^J/J!
$$
conditionally on the residue.

For the full set $T$ of variable hits with their classes,
write $F(T,r)$ for the integrand of (7). Extend choices
to unrealized records. Replace it by
$$
    \sum_{\substack{A\subseteq T\\|A|\le J}}
            \sum_{C\subseteq A}(-1)^{|A|-|C|}F(C,r).
$$
This is exact for $Z\le J$, and otherwise has absolute value
at most $3^J\binom ZJ$ by counting extensions to $J$ hits.
The mean error is $\exp(-\omega(w))$.

Enumerating $A,C$ gives $\exp(O(J\ln m))=X^{o(1)}$
terms with fixed coefficients. If $j$ is the first position
with nonzero coefficient, the absolute slope in $r$ is between
$$
      H2^{-j}m^{-11}/2\quad\text{and}\quad H2^{-j+2w+1}
$$
by spacing. Its product with the progression modulus is
$o(1)$ by $j\ge.4m$, and with $N$ exceeds $X^{.19}$
by $j\le.75m$. Thus a geometric sum, normalized even on
the shorter progression, costs $O(X^{-.19})$. This proves (7).

## 4. Averaging over advances
Fix the choices in (2), absorbing rotations so we can
estimate real parts. On one progression of §3 fix also one
possible value of the extra message. Define
$$
   X_s=\Re(f_s(R)e(P_s))
$$
using the affine extensions (5). Extend the choices arbitrarily
to all $R$, retaining the constraints. For $0<\lambda<1/2$,
$$
     \mathbb E_M\prod_{s<w}(1+\lambda X_s)=1+o(1).              \tag{8}
$$
Indeed expand the product. Each nonconstant term uses one
or the other sign at distinct times, with coefficient vector
$\sum_{s\in S}\pm 2^s\ell(s,R)$. Its entries have absolute
value at most $2^{2w}$, and after dividing by $2^{\min S}$
at least one entry is odd. Therefore (7) applies even after
summing $3^w$ estimates.

If $\sum_s X_s>\eta w$ for fixed $0<\eta<1$, choose
$\lambda=\eta/3$. Since $\ln(1+y)\ge y-y^2$ for
$|y|\le1/2$, the nonnegative product exceeds
$\exp(\eta^2w/5)$. Thus the exceptional fraction on this
progression is $O(\exp(-\eta^2 w/5))$.
Each progression has original probability at most $2/M$.
Summing the exception bound over the lists by (6) and over
the $\exp(o(w))$ messages still gives $o(1)$. This uses no
independence of the selection or the message. On the rows
actually selected the affine formulas hold, so averaging and
sending $\eta$ to zero proves (2).

The prime hits in $R$ determine each $e(U_i)$ to uniform
error $o(1)$, with $t_0,s$ given. Indeed the reference is
constant in $r$. In the remote tail after $L$, dropping terms
past $\lceil10B\rceil$ additional slots costs
$O(X2^{-L-10B})=o(1)$. Write $V(z)=zF_P(z)-\chi_P(z)-\varphi(z)$.
In the expression for $\varphi(z)/z$ the cost of unrecorded
prime factors is $O(m/m^6)$, and the linear size factor $z$
can be frozen at the first row, with error $O(NH)$.
Since $X2^{-L}=m^{1+o(1)}$ and $NH/X=X^{-.0557\ldots+o(1)}$,
both errors are negligible in turns. This proves the last
assertion of Theorem 1.

## 5. The two gain comparisons

By the chord bound, replacing $A_i$ by $U_i$ in $F_i$
costs at most $2\pi H_i(t)$. The remaining term has tapered
mean $o(1)$ by (2), since the taper varies by a relative
$o(1)$ over a block. Thus (3) follows by Adaptive Pair (1)
as the central boundary term is $o(1)$.

We need the following assertion for every fixed subset $S$
of the rows on any full block.
$$
  \frac1w\sum_{s<w}
     |\mathbb E_r\mathbf1_S(c(U_i(t_0+s,r))-\rho)|=o(1).       \tag{9}
$$

Write $T_s=(D_\infty-D_L)(t_0+s+Hr)$.
By [Disjoint (5)](paired-disjoint.md), $U_i=-T_s+O(1/B)$.
By [Poisson (1), (5)](paired-poisson.md) at harmonic $-1$,
$\mathbb E_r e(-T_s)=\rho+O(\ln B/\sqrt B)$ and, up to
$O(e^{-\sqrt B})$ in mean absolute error, $e(-T_s)$ is
an exponential of a sum of fixed real coefficients times
the individual prime hit indicators at labels
$$
 t_0+s+Hr+uh+vG+L+l,\qquad u,v\in\{0,1\},
 \quad 1\le l\le K=\lceil2\sqrt B/\ln2\rceil ,
$$
using $P<p\le U_0=m\exp(2\sqrt B)$. Denote the resulting
unit after deleting $p\le mB^6$ by $Z_s$. The deletion
costs $O(K\ln B/B+KU_0/N)=O(\ln B/\sqrt B)$ in mean absolute
error by summing $1/p+1/N$ over primes and labels. Thus
$\mu_s=\mathbb E_r Z_s=\rho+O(\ln B/\sqrt B)$.

For $|s-s'|\ge10B$ the two lists together have distinct
labels. Indeed $w+K=o(m)$, $h>m$, and equality between
opposite gap sides would force $p_*\mid G+e$ for $|e|\le3m$.
We claim
$$
          |\mathbb E_r Z_s\overline{Z_{s'}}-\mu_s\bar\mu_{s'}|
                                                        \ll B^{-4}.
$$
Remove from both lists primes dividing any label difference
between distinct labels of their union. The log of the product
of absolute differences is $O(K^2m)$, so the probability of a
removed hit is
$O(K^3m/(mB^6\ln m)+KU_0/N)=O(B^{-5})$.
All remaining primes are coprime to $H$ since $U_0<p_*$.
At each such prime the residues are disjoint, each of model
mass $1/p$. For either marginal or their product, independent
choices across primes give the true expectation to $o(B^{-5})$:
expand the product of the local units as in
[Poisson (7)](paired-poisson.md), stopping at
$R=\lceil B\rceil$ nonconstant factors. The error is
$O(C^R/R!+(2+16KU_0)^R/N)$ by CRT, since the total hit
mass is $O(K\sum_{P<p\le U_0}1/p)=O(1)$.
Within each prime replace the disjoint hits by independent
Bernoulli indicators, each of mean $1/p$. This costs
$O(K^2/p^2)$ in total variation there by counting double hits
and comparing the zero and single hit probabilities.
Summing costs $O(K^2/(mB^6))$. The resulting two units are
independent, proving the claim.

For $f=\mathbf1_S$ choose unit coefficients $\alpha_s$ to align the
correlations against $f$ after centering $Z_s$. Cauchy gives
$$
 \frac1w\sum_{s<w}|\mathbb E_r f(Z_s-\mu_s)|
 \le \left\|\frac1w\sum_{s<w}\alpha_s(Z_s-\mu_s)\right\|_2
 \ll (B/w+B^{-4})^{1/2}
$$
by expanding the square and bounding the $O(wB)$ close
pairs trivially. Restoring the units and their means proves
(9). No independence of the selected set from the omissions
is needed.

Partition the successful rows into $Q$ classes as evenly as
possible in each block by row order, with $Q$ a fixed integer
large enough that $12\pi K_*/Q\le .29$ where
$1\le\omega\le K_*$. For each class take its indicator
throughout the scan. Some common class $E'$ satisfies
$$
   [\mathbb E_r\mathbf1_{E'}\|Y_i\|]_\omega
              \le (3K_*/Q)\bar H_i\qquad(i=0,1).
$$
Indeed fewer than $Q/3$ classes fail for either one, by
summing the nonnegative quantities. This selection does
not involve the choice of change. Its tapered mean mass is at
least $c_*/Q-O(1/N)$.

The modified gain minus $g_i$ is
$\mathbb E_r\mathbf1_{E'}(c(A_i)-c(A_i-P_s))$.
Replacing both occurrences of $A_i$ by $U_i$ costs at
most $4\pi\mathbb E_r\mathbf1_{E'}\|Y_i\|$. After replacement,
(9) and (2) give the weighted mean
$\rho[\Pr_r(E')]_\omega+o(1)$ since the weights are bounded
and the taper is essentially constant within each block.
Here (2) uses the extra class indicator and coefficient
vector $-\ell$. Applying Adaptive Pair (1) now gives
(4) with $c_{**}=\rho c_*/(2QK_*)$. This result still
allows $H_i(t)=0$ for every start.

## 6. Arbitrary real linear twists

With $|\ell_d|\le 2^{w/20}$ all three conclusions hold after
adding $\alpha_s r$ to $P_s$. At each start specify a menu
of up to eight real frequencies before seeing the row.
The choice $\alpha_s$ from that menu can then depend on the
record. In particular (3) can use a supremum over **all**
individual real row frequencies.

Partition the advances into at most 25 chunks, each of
length between $w/25$ and $w/20$ for large $w$.
Fix all menus. In a chunk beginning at $s_0$, the nonconstant
terms of (8) now have slope
$$
        \gamma+H\sum_d n_d 2^{s_0-j_d}\beta_d ,
               \qquad |n_d|\le 2^{w/10},
$$
where not all $n_d$ vanish for the same parity reason.
There are at most $17^{w/20}$ possible $\gamma$ since
each time contributes zero or a signed menu entry.
For the analogue of (7) it suffices that this slope be
at distance at least $X^{-.7}$ from every rational number
of denominator $\le X^{.04}$. Indeed the geometric sum
then costs $O(X^{-.1})$ on each progression used in §3.

Discard lists if this distance test fails for any possible
vector in the indicated range and any possible $\gamma$.
For fixed $\gamma$ there is at most one rational in question,
since the second term in the slope is $O(X^{-.24})$ and
distinct rationals are separated by at least $X^{-.08}$.
Fix the first position $j_d$ with $n_d\ne0$ and that
integer $n_d$. By the spacing, failure pins $\beta_d$
to an interval of length
$$
 \ll 2^{-5w+w/10}+X^{-.7}2^{j_d}/H=o(2^{-4w}).
$$
As $\beta_d$ has denominator at most $a_d\le2^{2w}$, it
has at most one possible value.

For fixed $u_d$ this determines $\varphi(b_d)/b_d$,
hence the prime support of $b_d$. In fact the largest prime
in this support is the largest prime factor of the reduced
denominator, so divide out its factor and repeat. The
probability on the original rows for a given $b_d$ is at
most $1/b_d+1/N$. For this one support $\mathcal P$ we have
$$
 \sum_{b_d}1/b_d\le
 (2^w/m^{1000})^{-.9}
          \prod_{p\in\mathcal P}(1-p^{-.1})^{-1}
                        \le 2^{-(.9-o(1))w}
$$
by $p>m$ and $|\mathcal P|=O(w)$. The rounding costs at
most $2^{2w}/N$.
Summing over $\gamma,n_d,j_d,u_d$ and chunks costs at
most $17^{w/20}2^{w/10+o(w)}$. The total original probability
discarded is exponentially small in $w$.

On the remaining lists the proof of (8) works on each chunk
separately. Each nonconstant term gives (7) with the added
linear twist since the distance test holds for every possible
record. The loss in (6) and the number of messages are still
subexponential in the chunk length. This proves the extension
of (2). The proofs of (3) and (4) are unchanged, using
negated menus when the turn is subtracted.

## 7. How much of the marked inputs remains unknown

Use the original record $\mathcal R$ of §1 including the extra
message. Write $\{x\}$ for fractional part, put
$b=5w-\lceil30\log_2 m\rceil$, and take the $k$ words
$$
                 T_d=\lfloor 2^b\{2^{-j_d}V(z_d)\}\rfloor .
$$
Thus each word reads almost five times as many bits as there
are advances. Write $\mathbf T=(T_1,\ldots,T_k)$.

**Guessing the whole array.** In each full block there is a
subset $E_0\subseteq E$ with $\Pr_r(E\setminus E_0)\le
\exp(-\omega(w))$, in the notation of (7), such that
$$
       \sup_{\widehat T}\Pr_r(E_0,\ \mathbf T=\widehat T(\mathcal R))
                       \le 2^{-kb+o(w)}.                         \tag{10}
$$
This holds for all guesses on the same subset. One can prescribe
any $a$ bits from the record, meaning that their indices can
depend on the record, and replace $kb$ by $a$ for guessing
those bits. Indeed sum over all completions.

For the Shannon entropy statements use bits and choose the origin
with $\overline{\Pr_r(E)}=p_E\ge c_*$ from §1. Draw the start
with the central taper, the row uniformly and independently.
Include the block identity in the record. Then
$$
         \operatorname H(\mathbf T\mid\mathcal R,E)
                   =kb-o(w)=5\epsilon m-o(w).                    \tag{11}
$$
Here conditioning on an event means using the probability law
on that event. Indeed (10) gives this lower bound with $E_0$
by Jensen's inequality, since conditional entropy is at least
minus the logarithm of the average optimal guessing probability.
Restoring $E\setminus E_0$ costs $o(1)$ by conditioning on its
indicator and using $m\exp(-\omega(w))=o(1)$. The same applies
to $E'$ of Theorem 3 with its indicator added to the record.

### Proof of (10)

Use each possible list and fix the row residue modulo $D$ as
in §3. Take $J$ to be the nearest even integer to $wB^2$.
Delete the rows with more than $J$ variable prime hits in
their selected list. This defines $E_0$. The total original
probability deleted is $\exp(-\omega(w))$ by the factorial
moment in §3 and (6), without any cost for the messages.

For a fixed list, residue and message, enumerate the possible
positive hit patterns $A$ of size at most $J$, including their
labels. Fix the guess at the record with exactly those hits.
For $Q=2^b$ and one guessed word the interval of length $1/Q$
centered at $y_0$ has indicator bounded pointwise on the circle by
$$
             K_{y_0}(y)=3Q^{-2}
                 \left|\sum_{a=0}^{Q-1}e(a(y-y_0))\right|^2 .
$$
This follows by the sine formula. The absolute sum of its
Fourier coefficients is $3$ and its constant coefficient is
$3/Q$. Apply these nonnegative polynomials to $2^{-j_d}V_d(r)$
from (5) and multiply over all $k$ marks.

Every nonconstant frequency vector of this product has entries
of absolute value below $2^{5w}m^{-30}$. The geometric sum
bound in §3 remains $O(X^{-.19})$ on each CRT progression
associated with at most $2J$ hits. Indeed after factoring out
$H2^{-j}$ at the first nonzero coefficient, the later terms
in the slope contribute $O(m^{-30})$ by spacing, against
main magnitude at least $m^{-11}$. The upper slope bound
$H2^{-j+5w+1}$ still gives $o(1)$ times the progression modulus.

To retain the misses as well, multiply the word polynomial
by the indicator that all the specified hits of $A$ occur
and by the upper Bonferroni polynomial
$$
                    \sum_{i=0}^J(-1)^i\binom{Z'}i
$$
where $Z'$ counts hit primes outside $A$. This bounds the
event of the correct guess at exactly that pattern since $J$
is even. Across all $A$ the expansions of the prime conditions
have $\exp(O(J\ln m))=X^{o(1)}$ CRT terms. The total cost
for nonconstant word frequencies is $3^k X^{-.19+o(1)}$.

For the constant coefficient $3^k 2^{-kb}$, evaluate the
prime conditions in the independent model with total error
$X^{-.76+o(1)}$ by §3. Summed over $A$, their model means
are at most $1+o(1)$. Indeed the exact patterns are disjoint,
and given the prescribed positive hits the Bonferroni
overestimate is at most $(Cw\ln B)^J/J!$ in expectation
by the factorial moment for the other primes. The cost of
summing this error is at most $\exp(Cw\ln B)$ from the sum of
probabilities of the prescribed positive hits, which is absorbed.

Average over the row residue, sum over the messages, and use
(6) with original probability at most $2/M$ per list progression.
All these costs together are $\exp(o(w))$. Since $kb\le.05m$
and $k=o(w)$ this proves (10).

## 8. One binary test per advance

Use any vectors $\ell$ allowed in §1, still chosen from the
record separately at each advance. For now omit the linear
twists of §6. Take arbitrary record-dependent rotations $q_s$.
Then the bits
$$
              B_s=\lfloor2\{q_s+P_s\}\rfloor,\qquad 0\le s<w
$$
satisfy in every full block
$$
 \sup_{\widehat B}\Pr_r(E,\ (B_s)_{s<w}=\widehat B(\mathcal R))
                               \le 2^{-w+o(w)}.                   \tag{12}
$$
Thus on the successful sample in (11) they have joint conditional
entropy $w-o(w)$ given the record. Here (12) uses **all** of $E$.

Indeed work at a fixed record and round each marked turn at the
anchor down to $T_d/2^b$. The error at every advance is at most
$k2^{2w-b}=2^{-3w+o(w)}$ in turns. On the full uniform box
$(\mathbb Z/2^b)^k$ the rounded binary tests are jointly uniform.
At each $s$ choose one coordinate with an odd coefficient
and reserve bit $s+1$ after the point of its $T_d/2^b$.
Give every other bit, then reconstruct the reserved bits from
$s=w-1$ down to zero using the prescribed tests. The chosen bit
changes its test by a half turn and affects none of the later
tests. This gives uniqueness.

Each rounded turn separately is uniform on a rotated mesh of
step $2^{s-b}$ by the odd coefficient. Thus a fraction at most
$2^{-3w+o(w)}$ of the full box has any rounded test close enough
to a half-integer for ambiguity. There are at most
$2^{kb-w+o(1)}$ possible arrays per guess and record.
Enumerate these arrays record by record, and sum (10) over
this many guess functions. Restore the $\exp(-\omega(w))$
probability deleted there to conclude (12).

## 9. Real linear twists on shorter intervals

Take $P_s^*=P_s+\alpha_s r$ with the menus and coefficient bound
of §6. Let $L_{\rm msg}$ be a uniform bound on the number of
messages. Choose any integer $\kappa\to\infty$ sufficiently slowly
that
$$
              \kappa(k\ln m+\ln(2L_{\rm msg}))=o(w).
$$
This is possible by (6) and the hypothesis on messages.
Divide the $w$ advances into $\kappa$ consecutive chunks of
lengths differing by at most one. For arbitrary record-dependent
$q_s$, take $B_s=\lfloor2\{q_s+P_s^*\}\rfloor$. On the successful
sample of (11) we have
$$
     \sum_{\text{chunks }J}
        \operatorname H((B_s)_{s\in J}\mid\mathcal R,E)
                                      =w-o(w).                  \tag{13}
$$
This uses the entropy of each chunk separately. We do not have
the same lower bound on their joint entropy with the twists.

### Smoothing the tests

For $a=0,1$ convolve the indicator of the corresponding half
circle with the Fejér kernel of order $\kappa$ and integral one
to obtain $\Phi_a$. The two polynomials are nonnegative and
sum to one. Their constant coefficients are $1/2$, and their
nonconstant harmonics are odd with $|l|\le\kappa$ since a shift
by one half interchanges the two indicators. Define randomized
bits $B'_s$ conditionally independently given the row and start
block, with probabilities $\Phi_a(q_s+P_s^*)$ for outcome $a$.

Fix a chunk $J$ of length $l_0\sim w/\kappa$ starting at $s_0$.
For any guess on the record we claim
$$
             \Pr_r(E,\ (B'_s)_{s\in J}=\widehat B(\mathcal R))
                                     \le 2^{-l_0+o(l_0)}.         \tag{14}
$$
Use §6 with all now possible $\gamma=\sum_{s\in J} l_s\alpha_s$,
where $l_s$ is zero or a nonconstant harmonic of the smoothing
polynomial. The number of possible sums is at most
$(1+16\kappa)^{l_0}=2^{o(w)}$. Every nonconstant term has a
nonzero integer vector with entries
$$
              n_d=\sum_{s\in J} l_s 2^{s-s_0}\ell_d(s),
             \qquad |n_d|\le\kappa 2^{l_0+w/20}\le2^{w/10}
$$
eventually. Nonvanishing follows from the first nonzero $l_s$,
which is odd. Thus the distance test of §6 discards original
probability $2^{-\Omega(w)}$ even for all these sums. On the
remaining lists (7) holds for every such term with its twist.

On each such progression fix the message and expand the product
of the probabilities of the guessed bits. The guess, rotations
and coefficients depend on the remaining report as in (7).
The constant term is $2^{-l_0}$ and there are at most
$(1+2\kappa)^{l_0}$ terms of absolute coefficient at most one.
The errors sum to $\exp(-\omega(w))$. Since the product is
nonnegative, we may use the progression upper bound without
imposing selection or the prescribed message. The loss in
summing over the lists and messages is
$\exp(O(k\ln m)+\ln L_{\rm msg})=\exp(o(l_0))$.
The discarded probability is $o(2^{-l_0})$, proving (14).

### Returning to the binary tests

We record also a consequence of §§4 and 6 valid with either
$P_s^*$ here or $P_s^*=P_s$ as in §8. Under the successful
law of (11), averaging over all $w$ advances, the turns
$q_s+P_s^*$ tend to uniform measure on the circle. Indeed for
each fixed nonzero integer $l$, insert that harmonic throughout
(8). Its common factor does not change nonvanishing and changes
the coefficient bounds by at most a fixed factor. In §6 simply
multiply the menus by $l$ and allow $|l|2^{w/10}$ for the entry
bound. The interval pinning and exponential savings are unchanged.
This proves the assertion by trigonometric approximation.
The uniform advance average can equally use the original tapered
start law since the taper varies by a relative $o(1)$ on a block.

Consequently $B'_s$ and $B_s$ disagree on an average fraction
$o(1)$ of advances. Outside a fixed neighborhood of the
half-integers the smoothed indicators converge uniformly by
the sine formula for the kernel. The neighborhood can be
made arbitrarily small. By Jensen as in (11), (14) gives a sum
of conditional entropies at least $w-o(w)$ for the randomized
chunks. Replacing the bits loses at most the sum of the
entropies of the disagreement indicators, $o(w)$ by concavity
of binary entropy. This proves (13).

## 10. A single word from the remaining finite inputs

Use either of the following two conventions.

* With the vectors of §1 and $P_s^*=P_s$, take the entire
  block as one chunk.
* With the real twists and vectors of §6, take the chunks of §9.

At any advance take $q_s$ from the record arbitrarily and read
the single bit
$$
         C_s=\left\lfloor 2\left\{q_s-
               \big(D_L(t_0+s+Hr)-P_s^*\big)\right\}\right\rfloor .
$$
For ordinary deletions this uses just the remaining finite
remote inputs and the threshold from the record. The same
word tests both references. Put
$$
          \mathcal H_C=\sum_{\text{chunks }J}
                   \operatorname H((C_s)_{s\in J}\mid\mathcal R,E).
$$
For any fixed $0<\eta<1$, a deficit implies both intact gains
$$
 \boxed{\displaystyle
        \mathcal H_C\le (1-\eta)w\quad\Longrightarrow\quad
       [g_i]_\omega\ge
        \frac{2.29\,p_E}{8}\big(h_2^{-1}(\eta)\big)^2-o(1)
                   \qquad (i=0,1),}                            \tag{15}
$$
where $h_2$ is binary entropy in bits with inverse on $[0,1/2]$.
Both conventions also allow $E'$ from Theorem 3 in place of $E$,
including its indicator in the record and using its own probability.

To see this, fix $i$ and use the uniform approximation $U_{i,s}^*$
to $U_i$ from §4, known from the record and the advance. Compare
$C_s$ with the bit at the turn
$$
         Z_s=q_s-D_m(t_0+s+ih)-U_{i,s}^*+P_s^* .
$$
This is a test of §8 or §9 since the first three terms give
a record-dependent rotation. Its sum of conditional entropies
is $w-o(w)$. Under the successful law, let $e_i$ be the
probability of disagreement with $C_s$ at a uniformly chosen
advance. By the chain rule on each chunk, the entropy
difference is at most $w h_2(e_i)$. Thus under the hypothesis
of (15) we have $e_i\ge h_2^{-1}(\eta)-o(1)$.

The circular distance of the two turns is at most
$\|Y_i(t_0+s,r)\|+o(1)$ uniformly. In a disagreement this
distance is at least $d_s=\operatorname{dist}(Z_s,\tfrac12\mathbb Z)$.
Under the same law the distribution function of $d_s$ tends
uniformly to $4u$ on $0\le u\le1/4$ by the uniform circle
limit in §9 and continuity. Integrating the probability of
a disagreement with $d_s>u$, and again using the negligible
relative variation of the taper, gives
$$
       \bar H_i\ \ge\
        p_E\int_0^{1/4}(e_i-4u)_+\,du-o(1)
                    =p_E e_i^2/8-o(1).
$$
Adaptive Pair (1) proves (15). Establishing any fixed such
deficit on the actual remaining inputs is open.

## 11. A whole block with real linear twists

For vectors spread over enough marks, one can retain the whole
block as one chunk in (13) and (15), even with the arbitrary
real frequencies of §6. This includes deletion of all marks
at all advances. It also includes deletion of just one mark
per advance if each mark is used $o(w)$ times, uniformly in
the record.

Use the success event $E_+$ and selections of §1 with the
cofactor range narrowed to
$$
                       2^{1.5w}\le a_d\le 2^{1.9w}.
$$
The proof of §2 gives positive tapered probability for a
suitable origin, taking $\epsilon$ sufficiently small. Indeed
the harmonic mass is still $\asymp w$ and all the estimates
there for factors through $m^2$ are unchanged. Take the
record of §1 and the coefficient and menu bounds of §6.

Assume the following condition for every fixed $\delta>0$.
For any set $S$ of at least $\delta w$ advances, the number of
coordinates $d$ whose first nonzero $\ell_d(s)$ on $S$ is odd
tends to infinity, uniformly over $S$, full blocks and realized
records. For example, it suffices that the minimum number of
odd entries per advance tend to infinity, by using the first
advance of $S$. If all entries are zero or odd, the condition
asks that such sets use a growing number of marks in total.

Then on the successful sample with event $E_+$ we have
$$
              \operatorname H((B_s)_{s<w}\mid\mathcal R,E_+)
                                =w-o(w).                          \tag{16}
$$
Consequently (15) holds for the **joint** entropy of the whole
twisted word with $E_+$ and its own probability. The same holds
for the positive subevent selected in Theorem 3 applied to $E_+$.

### Proof

Choose an integer $a\to\infty$ so slowly that $a\le B$ and
every $S$ of size at least $w/a^2$ has at least $a$ such
coordinates. This is possible by the condition at each fixed
$\delta=1/a^2$. Use §9 with one chunk of length $w$ and
smoothing order $K=\lfloor2^{.04a}\rfloor$. The nonconstant
terms have slopes
$$
                \gamma+H\sum_d n_d 2^{-j_d}\beta_d,
    \qquad n_d=\sum_s l_s2^s\ell_d(s),\qquad
            |n_d|\le K2^{1.05w}\le 2^{1.06w}.
$$
Take $S$ to be the advances with $l_s\ne0$. Each nonzero
$l_s$ is odd, so $n_d\ne0$ whenever the first nonzero
coefficient of $d$ on $S$ is odd. If $|S|\ge w/a^2$ this
gives at least $a$ nonzero coordinates. For smaller nonempty
$S$ it still gives at least one, using the first advance.

As in §6 discard lists failing the distance test. For a fixed
$\gamma$ and an integer $v$ equal to $1$ or $a$, consider
failures with at least $v$ nonzero entries of $n$. Fix the
$j_d,n_d,u_d$ on the first $v$ nonzero positions, in order.
There is still at most one approximating rational since the
whole marked slope has magnitude $O(X^{-.24})$. At the first
position failure pins $\beta_d$ to an interval of length
$$
      \ll 2^{-5w+1.06w}+X^{-.7}2^{j_d}/H=o(2^{-3.8w}).
$$
Its denominator is at most $2^{1.9w}$, so it is uniquely
determined if possible. Subtract that exact term and repeat
at the next nonzero position. This determines all $v$ prime
supports by the argument in §6.

For each such support the sum of $1/b_d$ is now at most
$2^{-1.35w+o(w)}$ by the lower bound on $a_d$. For a fixed
choice of the $v$ cofactors in a possible list, the original
probability is at most $2/\prod b_d$ by §3 applied just to
those positions. Thus even after summing over all $v$ triples
$j_d,n_d,u_d$, which costs at most $2^{(1.06+o(1))wv}$,
the probability of a failure for fixed $\gamma$ is at most
$2^{-(.29-o(1))wv}$.

For $|S|\ge w/a^2$ use $v=a$ and sum over at most
$(1+16K)^w=2^{(.04+o(1))wa}$ values of $\gamma$.
For smaller $S$ use $v=1$ and sum over at most
$$
           \sum_{b\le w/a^2}\binom wb(16K)^b=2^{o(w)}
$$
values. In total the discarded rows have probability
$2^{-\Omega(w)}$.

On retained lists apply the argument for (14) to the whole
block. Extend the vector choices to unrealized reports with
the same condition on $S$, for instance by using all ones.
The $\exp(O(wB))$ Fourier terms are harmless since the
factorial error in §3 is $\exp(-\Omega(wB^2\ln B))$ and the
geometric sums cost $O(X^{-.1})$ before $X^{o(1)}$ losses.
The guessing probability on $E_+$ with discarded lists
excluded is therefore at most $2^{-w+o(w)}$ in each block.
This estimate need not hold on the discarded lists. They
have negligible effect on conditional entropy by conditioning
on the discard indicator as in (11). Restoring the original
bits as in §9 proves (16). The proof of (15) applies unchanged
with (16) for the comparison bits.
