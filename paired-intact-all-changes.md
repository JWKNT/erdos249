# Simultaneous integer changes of the actual proper-divisor inputs

At one start, both intact signed gains are nonnegative, and
every nonempty integer change in the range below gives a
strict positive margin. The choices are independent across
slots and across all four columns, subject to a logarithmic
budget. They include deleting an input, doubling it and
reversing its sign. The bound for the larger changes holds
even in modulus, with arbitrary real coefficients at any
slot. All comparisons keep the original odd pairing, the
original rows and frequency one.

The proof combines the result of
[Terminal](paired-intact-terminal-changes.md) with a
two-start estimate. If two consecutive trials both have
high modulus, every large change in the first trial must
still be present at the same physical input in the second.
Its coefficient can change. The slot index of that input
decreases by one at each step.

## 1. Statement

Use the original [disjoint trial](paired-disjoint.md#1-the-statistic)
with a legal strict gap $G$ and consecutive physical starts
$t=3n-3+j_0$, $4\mid n$, $.852X\le n\le.878X$,
$0\le j_0\le11$. In particular $m^{1.08}\le G\le.075X$.
Let
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad P=m/10,\quad
 \Pi=\prod_{q\le P}q,\quad h_0=2\Pi,\quad h=ph_0,\\
 N=\lfloor X^{.8}\rfloor,\quad T=Nh_0m^3,\qquad
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor .
 \end{gathered}
$$
Products indexed by $q$ use primes. The legal step primes
are $m^3\le p\le2m^3$ with $p\nmid G+a$ for $|a|\le3m$.
Write $e(x)=\exp(2\pi\mathrm i x)$, $\Delta_a f(t)=f(t+a)-f(t)$,
and use uniform $N\le r<2N$. Set
$$
 \begin{aligned}
 V(n)&=\sum_{\substack{1<d<n,\ d\mid n\\(n/d,\Pi)=1}}\varphi(d),&
 D_K(t)&=\sum_{j=1}^K2^{-j}\Delta_h\Delta_G V(t+j),\\
 A_i&=D_L(t+2rh)-D_m(t+ih),&
 U_i&=A_i-D_\infty(t+2rh)+D_\infty(t+ih)
 \end{aligned}
$$
for $i=0,1$. For an address $(u,v,j)$, $u,v\in\{0,1\}$,
$1\le j\le L$, put
$$
    n_{u,v,j}=t+2rh+uh+vG+j,\qquad
     Y_j=X2^{-j},\qquad c_j=\ln Y_j/B .
$$
Fix $1<c_-<2$. At each address with $c_j\ge c_-$ choose
an integer $k_{u,v,j}$ and subtract from $A_i$ the turn
$$
                (-1)^{u+v} k_{u,v,j}\,2^{-j}V(n_{u,v,j}).
$$
The total subtracted turn is $R$. Make all choices before
sampling the row. References and true omissions are unchanged.
Use $k=0$ elsewhere. Thus $k=1$ deletes an input, $k=-1$
doubles it and $k=2$ reverses its sign.

Write $\ell=k_{u,v,j}Y_j$ at each address and call it
marked if $|\ell|>m^{500}$. The set $\mathcal A$ of
marked addresses has the sole budget restriction
$$
                     \sum_{\mathcal A}\ln|\ell|\le.05\ln X.    \tag{1}
$$
In particular unmarked changes cost nothing in (1).

**Theorem.** For every legal gap and every interval $I$
of $\omega(T)$ consecutive starts in the scan, all but
$o(1)$ in proportion of legal step primes have a start
$t\in I$ with the following bounds simultaneously, at
both references and for all the indicated choices.
With $g_i(R)=\Re\mathbb E_r(e(U_i)-e(A_i-R))$,
$$
 \boxed{\begin{aligned}
       g_i(0)&\ge0,\\
       g_i(R)&\ge .008(1-1/c_-) &&\text{for any nonempty change},\\
       g_i(R)&\ge .004 &&\text{if some change has }c_j\ge2,\\
       |\mathbb E_r e(A_i-R)|&<.8288 &&\text{if }\mathcal A\ne\varnothing .
       \end{aligned}}                                         \tag{2}
$$
Here nonempty means that at least one coefficient is nonzero.
By [Poisson](paired-poisson.md) the omitted real means are
$\rho+o(1)$ uniformly, with $\rho=\exp(-1/(8\ln2))>.83498$.
Thus on a marked trial $g_i(R)>.0061$ for large $X$.

One can make both intact inequalities strict under irrationality.
On $|I|\ge\epsilon mT$ one may also require the quantitative intact
inequalities of [Signed Mean (1)](paired-intact-signed-mean.md#1-statement)
with its exceptional-prime convention and a possibly smaller
constant depending also on the fixed parameters here.

For example, the marked budget permits every deletion subset
among the four columns at every slot with $c_j\ge c_-$ and
$m-j\le .15\sqrt m$. Indeed the cost of deleting all those
inputs is at most $(2\cdot .15^2+o(1))\ln X$. It also permits
a single deletion at $j=\lceil .95m\rceil+1$. These examples
use separate trials at the same start.

### Further choices

At the same start one can also take marks at any
$1\le j\le L$ using **real** $\ell$ with $|\ell|>m^{500}$.
The subtracted turn there is $(-1)^{u+v}\ell V(n_{u,v,j})/X$.
Use the budget
$$
       \sum_{\mathcal A}\ln|\ell|+
            4B\big(|\mathcal A|-\lfloor\sqrt m\rfloor\big)_+
                                                      \le .05\ln X . \tag{3}
$$
All unmarked integer choices are still allowed on the
other addresses. The theorem holds for this full family.
In the integer version (1) already implies (3). Indeed
at most four marks have each index $j$ and each pays at
least $(L-j)\ln2$. Thus $a=|\mathcal A|$ costs at least
$(a^2/8-a/2)\ln2$, forcing $a\le\sqrt m$ for large scales.

There is an option for including the largest summands
separately. Reserve in advance any set of local labels
$(v,j)$ in $c_-\le c_j\le c_+$, for fixed $c_-<c_+<2$.
Replace the unmarked integer choices at these labels on
both endpoints by the prescriptions of
[Late Deletions §1](paired-intact-late-deletions.md#1-statement),
using any fixed bound $D$ on top counts and either of its
rules. A nonzero action counts as a change in (2).
At a marked address only the marked action is used.
This gives another version of the theorem with all choices
simultaneous for the specified reservation.

## 2. The unmarked trials and the two-start estimate

For every unreserved label with $c_-\le c_j\le500$ put
$K_{v,j}=\lfloor m^{500}/Y_j\rfloor$. These and all
the reserved labels total $O(B)$ in number. The sum of
$\ln(K_{v,j}Y_j)$ on the unreserved list is $O(B^2)=o(m)$.
By [Terminal](paired-intact-terminal-changes.md) all the
required assertions for trials without marks hold at
some common start, with the stated prime and interval
quantifiers. We will use this on a fixed subinterval.

Consider any two trials at $t,t+1$, with remote mean
moduli $a,b$ in chronological order. A mark at $(u,v,j)$
in the first trial **disappears** if $j=1$ or the second
trial does not have a mark at $(u,v,j-1)$. For any such
pair of trials with a disappearing mark, we claim
$$
                        (2a+b)/3<.82876+o(1) .                   \tag{4}
$$
All errors here and below are uniform.

Rotate the individual summands by two constants to attain
the moduli. Denote their turns by $Z_0,Z_1$ and write
$x=Z_1-2Z_0$. Then
$$
    \frac{2a+b}{3}\le\mathbb E_r F(x),\qquad
             F(x)=\cos(\arg(e(x))/3),
$$
where $\arg$ takes principal values in radians. Indeed for
$w=\arg(e(x))$ maximize $2\cos z+\cos(2z+w)$ over $z$.
Stationary points have $3z=-w$ or $z=\pi-w$ modulo $2\pi$,
giving the bound. The function $F$ is Lipschitz with
range $[1/2,1]$, and
$$
                  \int_0^1 F(x)\,dx=\frac{3\sqrt3}{2\pi}<.827 .
$$
Only the difference $x$ needs approximation. Integrality
gives
$$
 D_L(t+1+2rh)-2D_L(t+2rh)
       \equiv 2^{-L}\Delta_h\Delta_G V(t+2rh+L+1)\pmod1 .
$$
In particular the first slot drops out of the original
reading even when a real change there must still be included
in the difference of the two modifications.

## 3. A record for the difference

At each mark record prime divisibilities through $m^4|\ell|$
at the corresponding input. At unmarked changed inputs and
the four entering inputs use cutoff $m^{506}$. Use the
largest cutoff at any repeated physical input. At each prime
$q>P$ not dividing $2h$, the record specifies which of the
tested residue classes of $r\bmod q$ contains the row, or
that none does. Merge coincident classes and keep deterministic
tests fixed. There are $O(m)$ physical inputs, of which only
$O(B)$ are unmarked changes or entering inputs.

For each whole contribution $\ell V(n)/X$ with cutoff $Y$
use the prediction
$$
      \frac{\ell}{X}\left(n_0(F_P(n)-F_Y(n))-\chi_P(n)\right),
\quad
      F_y(n)=\prod_{q\le y,\ q\mid n}(1-1/q),\quad
      \chi_P(n)=\mathbf1_{(n,\Pi)=1}.
$$
Here $n_0$ is the input at row $N$ and $\ell$ includes the
appropriate signed coefficient in that trial. This also
works for the entering inputs with $|\ell|=Y_L$. By the
[divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
the error is
$$
             O\left(\frac{m|\ell|}Y+\frac{|\ell|Nh}X\right).
$$
Indeed $n$ has $O(m)$ prime factors. The total error is
$o(1)$ since the first term is $O(m^{-3})$ per label,
$|\ell|\le X^{.05}$, and $Nh/X=X^{-.05573\ldots+o(1)}$.

For a top action use [Late Deletions §2](paired-intact-late-deletions.md#2-late-prime-observations).
Take the smallest prime complements above $P$ through $m^2$
or through $Y_j$ for the visible-only rule. Their predicted
individual unsigned turns are $2^{-j}n_0F_{m^4}(n)/q$.
The errors are $o(1)$ after summing all such actions.
This gives a prediction $\widetilde x$ of $x$ up to uniform
$o(1)$ in circular distance.

### Transferring the predicted test

Let $\nu$ use independent uniform row residues at the
reporting primes, with the same deterministic tests.
At each nondeterministic reporting prime let $v_q$ be the
number of tested classes and $I_q$ the indicator of a hit.
Write
$$
       \beta=.05,\qquad W=\sum_q I_q\frac{\ln q}{\beta\ln X},
       \qquad d\nu_z=\frac{\exp(zW)}{\mathbb E_\nu\exp(zW)}\,d\nu .
$$
We apply the two-start estimates of
[Large Sliding §§2–3](paired-intact-sliding-large.md#3-a-variable-cutoff-in-the-square-for-the-misses).
For any nonnegative report function $J\le L_*$,
with $L_*$ fixed, the estimates (8)–(9) there give
$$
 \begin{aligned}
 \mathbb E_r J\ \le\ &\mathbb E_\nu J+.00036 L_*
      +.00254\,\mathbb E_{\nu_1}J\\
      &+\frac{.000053}{1-.364}\,\mathbb E_{\nu_2}J+o(1).
 \end{aligned}                                                 \tag{5}
$$
Their hypotheses on the reports follow from (3). The
maximum cutoff is $X^{.05+o(1)}$, and the sum of the
logarithms of cutoffs is at most $(2\beta+o(1))\ln X$
because the extra allowance is $O(B\sqrt m+B^2)$.
Since the number of marks is $O(m/B)$ and $q>P$,
$\max v_q/q=o(1)$. Also $\sum_q v_q/q=o(\ln X)$ by
summing $(\ln q)/q$ up to each cutoff and using
$\ln q\ge\ln P$. These are precisely the size and
prime-sum bounds used for Large Sliding (4)–(7). Thus
its exponential moment estimate and square for the
misses apply unchanged to this two-start record, with
its parameters $b=2$, $g=.38$, $a=2.4$, $t_*=2$.
The first row of its
[rational calculation](experiments/paired_sliding_large.py)
gives the constants in (5).

## 4. The disappearing input in the tilted laws

Fix one disappearing mark and set $y=|\ell|$ for its first
coefficient. For each $z=0,1,2$ we will show
$$
       \mathbb E_{\nu_z} F(\widetilde x)
                         \le.827+.173\cdot .0041+o(1).          \tag{6}
$$
Use primes
$$
                     \max(m^{2.01},y^{.001})<q\le y^{.995}
$$
as candidates to divide this physical input. Their range
is inside its cutoff. Discard primes dividing $2h$ or any
difference with a distinct recorded input. The only repeats
are the same column and physical index. Indeed $h>3m$ and
$p\nmid G+a$ for $|a|\le3m$, and $G>3m$ for large scales.
The nonzero differences are independent of the row and the
sum of their logarithmic sizes is $O(m^2)$. Therefore the
discarded reciprocal mass is $o(1)$.

Under each $\nu_z$ the primes remain independent. At $q$
every tested class has probability
$$
               \frac{w_q}{q+(w_q-1)v_q},\qquad
                           w_q=q^{z/(\beta\ln X)}=O(1).
$$
We may replace the candidate class indicator by a Bernoulli
variable with hit odds $w_q/(q-1)$ independent of the other
reports at $q$, leaving the other physical inputs with their
original law. In fact the candidate class is disjoint from
the others. Making its indicator independent at unchanged
marginal costs at most twice the product of its probability
and the probability of any other hit, which is $O(v_q/q^2)$.
Changing its probability to $w_q/(q-1+w_q)$ costs
$O(v_q/q^2)$ as well. Summed over the band this costs
$o(1)$ in total variation. Now the odds are at least
$1/(q-1)$, so by Mertens the probability of no candidate
hit is at most
$$
           \frac{\max(2.01/500,.001)}{.995}+o(1)<.0041+o(1).
$$

### Inserting the least hit

If there is a hit erase the least candidate prime that
hits. At a residual pattern the possible insertions are
exactly the candidates below the next hit, if any. Adding
back $q$ multiplies the pattern probability by $w_q/(q-1)$.
It changes no other physical input.

Let $\ell'$ be the coefficient at this input of a whole
action on the second trial, in the normalization $V(n)/X$.
Use zero if it is absent, has a top action or $j=1$. An
ordinary whole deletion here uses $\ell'=Y_{j-1}$.
By disappearance $|\ell'|\le m^{500}$ in every case. In
the difference of the changes the coefficient, up to the
fixed sign, is $2\ell-\ell'$, so
$$
                          y\le|2\ell-\ell'|\le3y.
$$
A top action is unaffected up to $o(1)$ uniformly. Indeed
the inserted prime is beyond $m^2$, hence cannot be selected.
Its only possible effect is to multiply the Euler product
on the at most $D$ entries by $1-1/q$, at absolute cost
$O_D(m^{c_+}/q)=o(1)$.

For the whole actions at this input the common prediction
uses the Euler product through some $Y$ with
$m^4 y\le Y\le\max(m^{506},m^4 y)$. Inserting $q$ multiplies
this product by $1-1/q$ and leaves the indicator term
unchanged. Hence
$$
             \widetilde x=x_0+\Lambda/q+o(1),
       \qquad  y/\ln y\ll|\Lambda|\ll y,                        \tag{7}
$$
with $x_0,\Lambda$ fixed by the residual pattern. In fact
$|\Lambda|$ is $|2\ell-\ell'|n_0/X$ times the residual
Euler product and $\ln Y=O(\ln y)$, so Mertens gives the
lower bound even for arbitrary sets of hits.

For every fixed nonzero integer $l$ this implies
$$
          \sum_{q\text{ eligible}}\frac{w_q}{q-1}
                                  e(l\Lambda/q)=o(1) .
$$
Indeed on dyadic pieces $q\asymp Q$ of the band we have
$Q^{.003}\le |l\Lambda|/Q\le Q^{1100}$ for large $X$.
Apply [Carry Density, Lemma 1](carry-density.md#2-an-exponential-sum-over-primes)
on each subinterval, then partial summation with the
bounded monotone factor $w_q$ and $1/(q-1)$. The resulting
power savings sum geometrically. Removing discarded primes
costs $o(1)$ by the reciprocal bound above.

Sum against the residual pattern probabilities, which
total at most one. Thus every fixed nonzero Fourier
coefficient of the predicted turn restricted to the hit
event is $o(1)$, since $e(lx_0)$ has modulus one and
the error of (7) is uniform. Approximation by trigonometric
polynomials gives the integral of $F$ times the hit
probability, up to $o(1)$. On the miss event use $F\le1$.
This proves (6).

## 5. From two trials to a common start

Apply (5) to $J=F(\widetilde x)-1/2$, with $L_*=1/2$.
Using (6) and the prediction error gives, for
$c=.827+.173\cdot.0041$,
$$
 \begin{aligned}
 \frac{2a+b}3
  &\le c+.00036/2+
       (c-1/2)\left(.00254+\frac{.000053}{1-.364}\right)+o(1)\\
  &<.82876+o(1).
 \end{aligned}
$$
This proves (4).

Fix a prime for which no start succeeds. At every start
select a failing trial. Each has mean modulus at least
$.8288$ for all sufficiently large scales. Indeed if the
chosen trial contains a mark, modulus below $.8288$ would
give all its required inequalities by the omitted real mean.
An unmarked failure has modulus at least $\rho-.004-o(1)$
by the same mean, including the strict intact option.
For the quantitative version choose the constant small
enough that the requested intact gains never exceed $.004$.
This is possible by the bounded factors in Signed Mean (1).

By (4) every mark of a selected trial must remain marked at
the next start, whenever there is one. It cannot do so for
$m$ steps, as the index decreases by one and is at most
$L<m$. Consequently on the middle half of $I$ all the
selected trials are unmarked. This half still has length
$\omega(T)$, so Terminal (2) there excludes these failures
outside its exceptional set of primes. For the quantitative
version use its interval constant $\epsilon/3$ and the same
allowed exceptional proportion. This proves (2) and the
stated extensions.

The gain for the intact test can still vanish. In particular
if the actual and omitted phases agree exactly, the changed
inputs alone can account for all the positive margins.
