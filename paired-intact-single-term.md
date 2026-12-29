# One prescribed proper-divisor term at a fixed slot

Fix one of the four remote columns. In that column change just
**one summand at one fixed slot**. One rule removes the totient
of the smallest divisor above the full smooth part at a specified
cutoff. Every other term remains, including both complete reference
lists. At every legal gap and step, on **every adjacent pair** of
ordinary starts, at least one start has signed gain above $.007$
against the true omissions at both references. There is a stronger
average estimate on every growing interval of starts.

We also give a version near the beginning of the list. It can use
the smallest divisor above the smooth part at the original cutoff
$P$, with a size cap $m^{f(B)}$ for any $f(B)\to\infty$. It gives
a gain above $.034$ on a positive fraction of every $m$ starts.

The estimates are unconditional for the modified lists. The single
removed term could account for the entire gain. Separation for the
intact first harmonic remains open.

## 1. Statements

Use the consecutive physical starts of
[Moving column §1](paired-intact-moving-column.md#1-notation-and-statements)
at integer scale $X$, writing $F$ for the strict gap and $p_*$
for the step prime. In particular put
$$
 \begin{gathered}
 A=\ln X,\quad m=\lfloor\log_2 X\rfloor+1,\quad B=\ln m,\quad
 P=m/10,\quad \Pi=\prod_{q\le P}q,\quad h=2p_*\Pi,\\
 N=\lfloor X^{.8}\rfloor,\qquad
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor .
 \end{gathered}
$$
Here $q$ denotes a prime, $m^3\le p_*\le2m^3$, and $r$ is
uniform on $N\le r<2N$. For $z\ge P$ write
$$
 D_z(n)=\prod_{q\le z}q^{v_q(n)},\qquad
 V_z(n)=\sum_{\substack{1<d<n,\ d\mid n\\D_z(n)\mid d}}\varphi(d).
$$
These are the full smooth part and the proper-divisor sum with
complementary divisor supported on primes above $z$. Use
$\Delta_a f(u)=f(u+a)-f(u)$ and
$$
 \begin{aligned}
 C_k(u)&=\Delta_h\Delta_F\sum_{v=1}^k 2^{-v}V_P(u+v),\\
 A_i(t,r)&=C_L(t+2rh)-C_m(t+ih),\\
 U_i(t,r)&=A_i(t,r)-C_\infty(t+2rh)+C_\infty(t+ih).
 \end{aligned}
$$
At reference $i=0,1$ these are the actual and omitted turns of
the original odd pairing. Fix one column $b\in\{0,h,F,F+h\}$
of sign $\varepsilon=1$ at $0,F+h$ and $-1$ at $h,F$.

For a fixed slot $j$ let $n=t+2rh+b+j$ and $D=D_P(n)$.
If we remove the summand for a divisor $d'$ at this input,
subtract $T=\varepsilon 2^{-j}\varphi(d')$ from $A_i$.
Use $T=0$ where the rule specifies no deletion, and sum
the indicated turns in the optional multiple-deletion rule.
Leave $U_i$ unchanged. With $e(v)=\exp(2\pi\mathrm i v)$ put
$$
 \mathcal D(t)=\sup_{\substack{T\ \mathrm{allowed}\\
                   |\ell|\le e^{\sqrt B},\ \alpha\in\mathbb R}}
   \left|\mathbb E_r e(A_i(t,r)-T(t,r)-\ell U_i(t,r)+\alpha r)\right|.
                                                               \tag{1}
$$
The omission multiplier $\ell$ is real. Changing $i$ only rotates
the row mean. The supremum permits separate choices at each start.

### Theorem A. Every adjacent pair

Take $j=\lfloor A/\sqrt B\rfloor$. Fix a prime cutoff $Y$ with
$$
                    2^j A^{24}\le Y\le e^{2j}.
$$
When $n$ has at least two distinct prime divisors above $Y$,
take the smallest, $p_1$, and remove the summand for $D_Y(n)p_1$.
Otherwise remove nothing. This is a fixed rule. It removes the
term for the smallest divisor in $V_Y(n)$ strictly larger than
$D_Y(n)$ whenever the count condition holds.

In fact allow any of the following choices inside (1).

* Use $d p_1$ with $d=d(D_Y(n))$ any prescribed function
  satisfying $D\mid d\mid D_Y(n)$. One can instead remove the
  summands for all such $d$ simultaneously.
* Use $D p_1p_2$, where $p_1,p_2$ are the two smallest distinct
  prime factors above $Y$, now requiring at least three such
  factors. If there are fewer, remove nothing.

All listed divisors are nontrivial and proper. The statements are
uniform in the common cutoff $Y$. On every adjacent pair in the scan,
$$
             \boxed{\frac{2\mathcal D(t)+\mathcal D(t+1)}3
                            \le\frac{3\sqrt3}{2\pi}+o(1)<.8271.} \tag{2}
$$
On every interval of consecutive starts of length tending to infinity,
$$
                     \boxed{\mathbb E_t\mathcal D(t)\le .686+o(1).} \tag{3}
$$
One can require three distinct prime factors above $Y$ also
in the one-prime rules, preserving every semiprime rough part
above $P$. Or one can use the one-prime rules whenever
$n/D_Y(n)$ is composite.

### Theorem B. A small divisor near the beginning

Let $j$ be a fixed slot at the given scale with
$$
       j\le\sqrt B,\qquad
       \frac{j-2\ln B}{\sqrt{\ln B}}\longrightarrow+\infty .
$$
Take the smallest prime divisor $p_1$ above **$P$** and remove
the term for $D p_1$ when $n/D$ is composite, otherwise nothing.
Alternatively use $D p_1p_2$ for the first two distinct primes
above $P$, requiring at least three as in Theorem A. Then (3)
holds on every interval of $m$ consecutive starts. In either rule
one may additionally decline to delete on either or both events

* $n$ has at most $B-B^{.6}$ distinct prime factors above $P$,
* the selected divisor exceeds $m^{f(B)}$.

Here $f(B)\to\infty$ is prescribed before taking the
supremum. The error in (3) for B may depend on this
function and on the chosen sequence of slots $j$.

Thus even at a slot $j=(2+o(1))\ln B$ one may keep every
rough semiprime and delete at most one small divisor per row.

By [Poisson §1](paired-poisson.md#1-statements) and
[Disjoint (5)](paired-disjoint.md#2-disjointness-and-exact-cancellation),
$\Re\mathbb E_r e(U_i)=\rho+o(1)$ with
$\rho=\exp(-1/(8\ln2))>.83498$ uniformly. Hence the gains
$$
      \Re\mathbb E_r\big(e(U_i)-e(A_i-T)\big)
$$
exceed $.007$ at both references for all rules of A on at least
one start of every adjacent pair. In (3) at least $.14$ of the
starts have $\mathcal D\le .8$ and both gains above $.034$.

## 2. Reduction to the deleted terms

Consider a block $t_0+a$, $1\le a\le l$, for fixed $l$.
Write $T_a=T(t_0+a,r)$ and $U_{i,a}=U_i(t_0+a,r)$.
We will prove for any fixed nonzero integer vector
$(k_a)_{1\le a\le l}$ and fixed $C>0$ that
$$
 \sup_{\substack{\mathrm{allowed\ rules},\ \beta\in\mathbb R\\
                        |\lambda_a|\le C e^{\sqrt B}}}
 \left|\mathbb E_r e\left(\beta r+
           \sum_{a=1}^l(k_aT_a+\lambda_a U_{i,a})\right)\right|
                           =o(1).                              \tag{4}
$$
For A this is uniform on every block. For B the assertion is
on average over the complete blocks in a partition of the given
$m$ starts into blocks of length $l$. There are fewer than $l$
leftover starts.

To see sufficiency, $A_i-U_i$ doubles exactly modulo one on
incrementing $t$, by shifting the two infinite series of
integer coefficients. Choose maximizing parameters in (1)
and rotations $\gamma_a$ making the means real and nonnegative.
By [Moving column §2](paired-intact-moving-column.md#2-a-bound-for-successive-doubles)
their block average is at most the row mean of
$$
 \Phi_l\big((-T_a+(1-\ell_a)U_{i,a}+\alpha_a r+\gamma_a)_{a=1}^l\big),
 \qquad
 \Phi_l(z)=\sup_{w\in\mathbb R}\frac1l
        \sum_{a=1}^l\cos(2\pi(2^aw+z_a)).
$$
The unknown initial value is $w=(A_i-U_i)(t_0,r)$. A uniform
trigonometric approximation to the continuous $\Phi_l$ uses
finitely many modes. Apply (4) with $C$ large enough for all
of them. Taking the approximation error to zero gives an
upper bound $\int\Phi_l+o(1)$ with product probability Haar
measure, averaged over blocks in B. The cited result gives
$\limsup_{l\to\infty}\int\Phi_l\le .686$, proving (3)
by taking $l$ large after the scale limit. For (2) use the
two-time payoff with weights $2/3,1/3$ instead. Its integral
is $3\sqrt3/(2\pi)$ by
[Moving column (11)](paired-intact-moving-column.md#consecutive-starts).

## 3. Prime ranges and powers of two

Set $Y_0=m\exp(B^{2/3})$. For the proof of (4), use the ranges
$$
 \begin{array}{c|cc}
              &\text{lower endpoint}&\text{upper endpoint}\\ \hline
   \text{A}   &Y& Z=\exp(A/B^{1/4})\\
   \text{B}   &Y=Y_0& Z=\exp(B^2).
 \end{array}
$$
Use $n_a=t_0+a+2rh+b+j$ for the selected inputs. In B, probability
estimates for one start include averaging over the $m$ starts unless
uniformity is specified. All exceptional probabilities $o(1)$ cost
$o(1)$ in (4) by a union bound at fixed $l$.

### The first primes

Primes in $(Y,Z]$ other than $p_*$ are coprime to the physical
step $d_0=2h$. Their divisibilities at one selected input have
the independent first two moments up to $O(Z^2/N)=o(1)$ by
counting on progressions and CRT. Their mean count by Mertens
is $\frac14\ln B+O(1)$ in A and $\ln B+o(1)$ in B, with variance
$O(\ln B)$. Hence there are at least three off probability $o(1)$.
In A we have $p_*<Y$. In B, $p_*$ can hit at most one of the $m$
starts, and the probability of a prime hit in $(P,Y_0]$ is
$O(B^{-1/3})$ by Mertens and rounding. Thus in (4) we may
compute all the rules using the first primes of $(Y,Z]$ other
than $p_*$ and requiring three hits there.

For the first optional restriction in B, repeat the CRT count
using $(P,X^{.2}]$ excluding $p_*$. Its mean is $B-\ln B+O(1)$,
its variance $O(B)$, and $X^{.4}/N=o(1)$. This proves that
the excluded event has probability $o(1)$. For the size cap,
$\mathbb E_{t,r}\ln D=O(B)$ in B. Indeed the first powers use
the hit bound $2/q$ over starts for $q\le P$ and
$\sum_{q\le P}(\ln q)/q\ll B$. At an odd prime hit, the
extra valuation has mean at most $1/(q-1)+O(A/N)$ over the
rows by counting powers after removing the first. Also
$v_2(n)$ has uniformly bounded mean over rows since
$v_2(d_0)=3$. The prime count in $(Y_0,\min(Z,m^{f(B)/3})]$
still has divergent mean and variance of order at most that
mean, so the first two selected primes are at most $m^{f(B)/3}$
off probability $o(1)$. Markov on $\ln D$ proves the cap.

### The coefficient of the first prime

For either theorem write the deleted totient or sum of
totients as $H(p_1-1)$ or $H(p_1-1)(p_2-1)$. Thus
$H=\varphi(d)$ for the chosen lower divisor, including
$d=D$ for the two-prime choice. In the simultaneous rule,
$$
          H=\sum_{D\mid d\mid D_Y(n)}\varphi(d)
                       =\varphi(D)\frac{D_Y(n)}D ,
$$
as $(D,D_Y(n)/D)=1$. In A, $v_2(H)\le v_2(\varphi(D_Y(n)))$
in all cases. In B we simply have $H=\varphi(D)$.

We record the estimates, for $x\ge3$ and $M=2^v$, $v\ge1$,
$$
 \begin{aligned}
 \sum_{\substack{q\le x\\q\equiv1\bmod M}}\frac1q
      &=\frac{\ln\ln x}{\varphi(M)}+O(M^{-1/2}),\\
 \sum_{2<q\le x}\frac{v_2(q-1)}q&=2\ln\ln x+O(1),&
 \sum_{2<q\le x}\frac{v_2(q-1)^2}q&=6\ln\ln x+O(1).            \tag{5}
 \end{aligned}
$$
Up to $\min(x,\exp(\sqrt M))$ the first sum is $O(M^{-1/2})$
by counting all $1+kM$ with $k\ge1$, and the corresponding
main term is $O(v/M)$. Beyond this endpoint use
[Siegel–Walfisz](paired-mobius-correction.md#5-matching-the-observations-when-the-error-vanishes)
with counting error $O(u/(\ln u)^4)$ at $u\ge\exp(\sqrt M)$
and partial summation. This gives the first line uniformly.
Sum with weights $1$ and $2v-1$ to obtain the other two estimates.

In A the odd primes through $P$ contribute at most
$$
                  \sum_{2<q\le P}v_2(q-1)
                      \ll A(\ln B)/B=o(j).
$$
Use the prime count for the first $\lceil2\log_2 B\rceil$
valuation levels, then the count of all integers congruent
to one modulo the corresponding powers of two. Above $P$
through $Y$ the mean contribution is $O(B)$ by (5), including
$O(\ln p_*)$ for the forced prime and $O(Y\ln Y/N)$ rounding.
Together with the bounded mean at two, this gives
$v_2(H)\le j/3$ off probability $o(1)$ uniformly in all rules.

In B the primes $2<q\le m^{1/4}$ have the independent first
two divisibility moments over the $m$ starts with total error
$O(m^{-1/2}B^2)$ even after weighting by $v_2(q-1)$. By (5)
their contribution to $v_2(\varphi(D))$ has mean $2\ln B+O(1)$
and variance $O(\ln B)$. The other odd primes through $P$
cost $O(1)$ in expectation by (5) at the two endpoints and
the hit bound $2/q$. Thus in B
$$
                     j-v_2(H)\longrightarrow+\infty
                              \quad\text{in probability}.       \tag{6}
$$
In fact, writing $\Delta=j-2\ln B$, the left side is at
least $\Delta/2$ off probability $o(1)$. This also explains
the slot range. If $(2\ln B-j)/\sqrt{\ln B}\to+\infty$,
then $\varphi(D)$ is divisible by $2^j$ off probability
$o(1)$. There the indicated B deletions change the turn
only by an integer.

## 4. Records on the row progressions

We reduce (4) to independent prime reports with a linear
phase. First freeze the row residue modulo the product of
the least powers $\ge m^3$ for the primes
$q\le m^{1-1/\sqrt B}$. This product is $X^{o(1)}$, since
$m^{1-1/\sqrt B}B=o(A)$. Use the classes with their actual
weights. For each $n_a$ the forced factor $(n_a,d_0)$ is fixed.
After dividing by it, at each such prime either the remaining
step is a unit or the value is a unit. The capped extra
valuations are therefore fixed. The probability of a cap
error before splitting is $O_l(m(m^{-3}+1/N))$. For the other
primes through $P$ use just the first powers, determined by the
start. Even if they are all forced, the probability of any
extra power on one input is at most
$$
          \sum_{m^{1-1/\sqrt B}<q\le P}(1/q+1/N)=o(1).
$$
This fixes $D$ on each of the selected inputs up to the
stated errors.

In A we also need the primes in $(P,Y]$ at those inputs.
Use only first powers, with $p_*$ already fixed. The error
probability over the original rows is at most
$$
              O_l(1/p_*+\sum_{q>P}q^{-2}+Y/N)=o(1).
$$
In particular the resulting $D_Y(n_a)$ are determined by
the class and these prime reports. Use the same product rule
and a fixed extension of the choices of $d$ satisfying the
divisibility condition on artificial records.

### The true omissions

Retain the reference omissions exactly as constants. For the
remote omissions retain just the first
$J_0=\lceil3B^{2/3}/\ln2\rceil$ slots after $L$, and only prime
incidences through $Y_0$. Use
$$
 V_P(u)=u\prod_{q\le P,\ q\mid u}(1-1/q)
      \left(1-\prod_{q>P,\ q\mid u}(1-1/q)\right)
          -\mathbf1_{(u,\Pi)=1}
$$
and freeze the real prefactor $u$ at its row-zero value.
No linearization is required. The mean error in turns
including the multipliers of (4) is
$$
 \ll_{l,C} e^{\sqrt B}X2^{-L}
       (Y_0^{-1}+B/N+p_*^{-1}+2^{-J_0}/P+Nh/X)+o(1)=o(1).
$$
Indeed [Poisson (4)](paired-poisson.md#2-reduction-to-individual-large-primes)
bounds the prime tail by summing $1/q^2+1/(Nq)$, allowing
$1/p_*$ separately. The same proof works with $Y_0$ here.
Apply it at $P$ for the missing slots up to $3m$, then
use $V_P(u)\le u$ and geometric decay. The last error uses
$Nh/X=X^{-.2+.1/\ln2+o(1)}$.

### Simultaneous reports

At each prime $P<q\le Z$ other than $p_*$ record which
of the relevant residue classes of the free row variable
is hit, or a miss. Merge coincident classes. Through $Y_0$
we need the omission reports and in A the selected inputs.
In $(Y_0,Y]$ in A, and in $(Y,Z]$ in both cases, we
need only the $l$ selected inputs.

On any interval of the free variable with at least $X^{.02}$
terms we may use independent uniform residues at these primes
with total variation error $o(1)$. This also holds after a
progression split of that length, freezing the primes dividing
the step. As in [Early band §2](paired-intact-early-band.md#2-a-distribution-estimate-for-many-simultaneous-prime-observations),
we need positive majorants for retained patterns with total
excess and discarded probability $o(1)$, expansion length
and moduli at most $X^{.001+o(1)}$.

Through $Y_0$ use that reference with its $\epsilon=.01$ and
$W=\lfloor c\sqrt A\rfloor$, since $\ln Y_0<W$ and the number
of requested classes per prime is $O_l(1+B^{2/3})=o(W)$.
For the rest take one block $(Y,Z]$. In A add the blocks
in $(Y_0,Y]$ defined by
$2^{-u-1}\ln Y<\ln q\le 2^{-u}\ln Y$, $u\ge0$.
There are $O(B)$ nonempty blocks. The total hit mean per
block is $O_l(\ln B)$ by Mertens.

Use an even cutoff $E\asymp B^{1/8}$ in each additional
block. The probability of more than $E$ hits per block
is at most $2(C_l\ln B)^E/E!$ by the factorial moment,
in either the independent model or the interval law,
since $Z^E=X^{o(1)}$. For a retained pattern impose
the positive hits and use even Bonferroni through order
$E$ for the remaining misses. This is nonnegative and
in the independent model the excess for the avoidance
probability is at most
$(C_l\ln B)^{E+1}/(E+1)!$. The probability itself is
at least $B^{-O_l(1)}$, so the relative errors summed
over blocks are $o(1)$. The total expansion count and
moduli from these blocks are at most
$$
       \exp\big(O_l(E\ln Z+BE+B\ln(E+1))\big)=X^{o(1)}.
$$
Indeed at most $2E$ primes are selected per block, with
at most $l$ choices of hit class and two tags per prime,
and the logarithmic upper endpoints sum to $O(\ln Z)$.
Multiply the majorants for all blocks, including those
through $Y_0$. Each expansion term is a single progression.
Termwise rounding and the discarded probability bounds
give the claimed total excess on the interval. Summing
positive excesses over patterns gives the total variation
claim.

### The linear twist

Apply [Early band §4](paired-intact-early-band.md#4-removing-the-linear-phase)
on each initial residue class of length $X^{.8-o(1)}$.
In detail, for the resulting slope $\beta'$ use a reduced
approximation $b'/d'$ with $1\le d'\le T_*^8$,
$|\beta'-b'/d'|\le2/(d'T_*^8)$ and $T_*=X^{.02}$.
If $d'>T_*$ use the preceding progression expansion.
For each modulus $v\le X^{.001+o(1)}$ one has
$\|v\beta'\|\ge1/(2d')$, so geometric summation costs
$O(T_*^8)$ per term before normalization. The total
contribution is $o(1)$.

Otherwise split into blocks of lengths between $T_*^3$
and $2T_*^3$ and then classes modulo $d'$. The twist
is constant to $O(T_*^{-5})$ on each piece. Use the
independent residues just proved for primes outside $d'$,
keeping all reports at the other primes fixed. A hit
by a prime in $(Y,Z]$ dividing $d'$ costs
$$
                  O_l(A/Y+A/X^{.8-o(1)})=o(1)
$$
averaged on the initial class, since the denominator
was fixed there. Thus these primes may be removed from
the high range. The coefficient valuation estimates of §3
are tests on the frozen data and reports through $Y$.
They still fail only on $o(1)$ mass in the new model,
by the same total variation comparison with the original
weights, averaging over blocks of starts in B.

At each remaining prime $q$ of $(Y,Z]$ the $l$ selected
residues are distinct since their offsets differ by less
than $q$. Replace the categorical hit by independent
Bernoulli hits of probability $1/q$ per site. The cost
is $O_l(\sum_{q>Y}q^{-2})=o(1)$. Thus the high prime
lists are independent across sites and independent of
the lower reports, including the omitted turns. The
removed high primes have reciprocal mass $o(1)$, so each
list still has at least three members off probability $o(1)$.

## 5. Cancellation in the first prime

Choose $a$ with $k_a\ne0$ and fix all lower reports and
the other high lists. For the one-prime rule the remaining
phase is $c(p_1-1)/2^s$ with $c$ odd, where
$$
                 s=j-v_2(k_a H).
$$
In A we have $s\ge j/2$, and in B $s\ge\Delta/3$
off the exceptional mass of §3, for large scales.
For the two-prime rule the coefficient has the extra
factor $p_2-1$. We can discard the event that any hit
in the selected list has $v_2(q-1)\ge s/2$. In A the
probability is $O(A2^{-s/2})$ by counting integers.
In B it is
$$
               O\big((\ln B)2^{-s/2}+2^{-s/4}\big)=o(1)
$$
by (5), since $\Delta/\sqrt{\ln B}\to\infty$. For the
sum over the first prime below, it suffices to discard
only suffixes with $v_2(p_2-1)\ge s/2$. Absorb the
other $p_2-1$ into the coefficient, reducing the denominator
as needed. In both rules the phase is now
$c'(p_1-1)/Q$ with $c'$ odd and $Q$ a power of two in
$[2^{s/2},2^j]$.

We claim uniformly for $Y<u\le Z$ that
$$
              \sum_{Y<q<u}\frac{e(c'(q-1)/Q)}{q-1}=o(1).       \tag{7}
$$
In A use the [Vaughan estimate in Centers](centers.md#small-denominators-after-removing-the-odd-prime-factors)
for $Y\le v\le Z$,
$$
 \left|\sum_{q\le v}(\ln q)e(c'q/Q)\right|
      \ll (vQ^{-1/2}+v^{4/5}+\sqrt{vQ})(\ln v)^4
      \ll vA^{-8}
$$
since $Q/v\le A^{-24}$, $Q\ge2^{j/4}$ and $\ln v\le A$.
Partial summation against $1/((v-1)\ln v)$ proves (7).
In B the same estimate is $\ll vB^{-4}$ if $Q>B^{24}$,
since $\ln v\le B^2$ and $Q/v\le2^{\sqrt B}/Y_0$.
For $Q\le B^{24}$ use Siegel–Walfisz with counting error
$O(v/(\ln v)^{30})$ in each odd class. The main terms
cancel because $Q\ge4$ and $c'$ is odd. Partial summation
against $1/(v-1)$ gives total error $O(QB^{-29})$.
This proves (7) in both ranges. Removing the excluded
primes from (7) costs $o(1)$ by their reciprocal mass.

To apply (7), the exact ordered list $p_1<\cdots<p_b$
of high hits has probability
$$
       \mathfrak S\prod_{i=1}^b\frac1{p_i-1},\qquad
       \mathfrak S=\prod_{q\ \mathrm{available}}(1-1/q).
$$
For $b\ge3$ fix the suffix from $p_2$ onward. The only
restriction on $p_1$ among the available primes is
$p_1<p_2$. Thus (7) applies with $u=p_2$. The remaining
suffix weights, including the same $\mathfrak S$, sum
to at most one over all lengths and suffixes because
they are probabilities of distinct exact hit lists.
This proves (4) and hence both theorems.

The proof uses the complete turns $A_i-U_i$ only through
their doubling relation. It gives no cancellation for them
without the indicated deletions.
