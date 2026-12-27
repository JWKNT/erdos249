# Two whole addresses from logarithmic to nearly terminal depth

The [two-address deficit](paired-intact-pair-deficit.md) extends
to every prescribed slot outside two windows of length $O(\ln m)$
at the ends of the list. It gives a first harmonic of modulus at
most $1-4.6\cdot10^{-6}$, with all the original rows retained.
For almost all strict pairs and then almost all starts, the other
side of the gap can contribute its entire list. The actual omission
and both references are allowed.

At a fixed start the result is for two addresses, with a valuation
condition at early slots. It applies even after revealing both
cofactors of the largest primes through depth $.944m$. Nearer the
end one has to hide some information. We leave just one prime of
the marked cofactor undisclosed, giving its dyadic interval instead.
This distinction matters even at the first harmonic.

## 1. Statement

Use the [disjoint trial](paired-disjoint.md#1-the-statistic) and
the notation of [the two-address estimate](paired-intact-pair-deficit.md#1-the-trial-and-the-bounds).
In particular
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\quad P=m/10,\quad
 \Pi=\prod_{p\le P}p,\quad h=2p_*\Pi,\quad d_0=2h,\\
 N=\lfloor X^{.8}\rfloor,\qquad
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt{\ln m}/4)}\right\rfloor,\qquad
 \gamma=.1/\ln2,\quad \Lambda=.8+\gamma.
 \end{gathered}
$$
The products are over primes, $p_*\in[m^3,2m^3]$ is a legal
step prime, and $r$ is uniform on $N\le r<2N$. We have
$d_0=X^{\gamma+o(1)}$ and $\Lambda=.9442695\ldots$.
Write $e(u)=\exp(2\pi i u)$ and
$$
 V(y)=\sum_{\substack{d\mid y,\ 1<d<y\\(y/d,\Pi)=1}}\varphi(d)
      =yF_P(y)-\mathbf1_{(y,\Pi)=1}-\varphi(y),\qquad
 F_P(y)=\prod_{p\le P,\ p\mid y}(1-1/p).
$$

Fix $C_0>0$ and $0<\eta\le.0005$. Choose $c_*,c>0$
sufficiently small and $C$ sufficiently large. The depth
parameters are integers with
$$
 C\ln m\le n_0,\qquad
 n_0\le n\le m-n_0/c_*,\qquad Q_0=2^{n_0},\quad
 J=\lfloor c\sqrt{n_0}\rfloor,\quad s=\lfloor.0001n_0\rfloor. \tag{1}
$$
In particular $n_0=\lceil C\ln m\rceil$ covers every integer
from $\lceil C\ln m\rceil$ through $m-C''\ln m$ for a sufficiently
large fixed $C''$. Call a depth late if $n\ge(\Lambda-\eta)m$.
Use the following record $\mathcal R$.

* Give $r\bmod 2^{J+1}$.
* At each prime $p\le 2^J$ give the valuations of at most
  $C_0J$ prescribed integer affine forms in $r$, capped at
  $1+\lfloor\log_p 2^J\rfloor$. A zero gets the cap.

The forms may depend on the trial and start. They are fixed
before seeing the row or the cofactors.

### Two inputs at every start

Take distinct $z_i=z_{*,i}+d_0r\in[X,5X]$, $i=1,2$. Set
$$
 g_i=(z_{*,i},d_0),\quad H_i=d_0/g_i,\quad W_i=z_i/g_i,\quad
 a_i=1-\log_X g_i,\quad p_i=P^+(W_i),\quad b_i=W_i/p_i,
$$
where $P^+$ denotes the largest prime factor. The marked input
has depth $n_1$ satisfying (1) and
$$
                 v_2(\varphi(g_1))\le n_1-n_0/2 .              \tag{2}
$$
There is no depth restriction on the other coefficient. For
$F_i\in\{\varphi,V\}$, any sign $\epsilon_1$ and arbitrary
fixed real $\theta,\alpha$, take
$$
             Z=\epsilon_1 2^{-n_1}F_1(z_1)
                         +\theta F_2(z_2)+\alpha r.
$$
In addition to $\mathcal R$, always disclose $b_2$ in full.
Disclose $b_1$ in full unless $n_1$ is late. At a late
marked input give $b_i/\ell_i$ and the dyadic interval of the prime $\ell_i$
specified in §2. If this prime is absent give a special
symbol. Include the indicator of the event $\mathcal A$
from §2. Denote the combined data by $\mathcal D$. Then
$$
 \boxed{\displaystyle
   \sup_{|f|\le1}\big|\mathbb E_r f(\mathcal D)e(Z)\big|
                          \le 1-4.6\cdot10^{-6}.}              \tag{3}
$$
At every fixed positive linear depth (2) is automatic by
the [uniform bound $v_2(\varphi(g_i))=o(m)$](paired-intact-joint-word.md#1-statement).
For a prescribed odd multiplier in place of $\epsilon_1$,
(3) and the word estimates below also hold for
$n_1\le(.8-\eta)m$.

There is a joint version with
$Z_i=\epsilon_i2^{-n_i}F_i(z_i)+\alpha_i r$, both inputs
satisfying (1)–(2) with their respective indices. Use the
same disclosure rule on **each** cofactor, hiding a prime
at each late input. Write $[Z]_s=\lfloor2^s\{Z\}\rfloor$.
For either the single word $[Z]_s$ or the pair
$([Z_1]_s,[Z_2]_s)$, let $j=1$ or $2$ respectively.
For any list of at most $K$ outcomes based on the disclosed data,
$$
 \Pr(\mathcal A,\ \text{outcome in list})
       \le (9.9/.21)K2^{-js}+O(e^{-\Omega(J)}).                \tag{4}
$$
We have $\Pr(\mathcal A)>.065$. Conditional on this event,
the Shannon entropy given the data is at least $js-O(1)$ bits.
In the pair the odd-multiplier option applies separately at
each depth through $(.8-\eta)m$.

### One side against the opposite list

Take the [strict pairs with multiplicity](paired-gap-correlation.md#3-a-majorant-for-strict-gaps)
and the physical starts $t=3a-3+j$ with $4\mid a$,
$.852X\le a\le.878X$ and $0\le j\le11$. For gap $G$ take any
step prime dividing none of $G+b$ for $|b|\le3m$.
With $x=t+d_0r$ write
$$
 T_n(x)=2^{-n}(V(x+n)-V(x+h+n)),\qquad
                  Z=\pm T_n(x)+B(x+G).
$$
Here $B$ is any prescribed function of the opposite base.
For instance $Z=T_n(x)-T_n(x+G)$ gives one whole slot on
the four remote columns. One can also use the entire opposite
list. As in the two-address estimate one may prescribe
polynomially many functions in $m$, for each scale, step,
slot, sign and reference, before choosing the pair and start.
Their dependence on $t,G,r$ is only through the indicated base.
The constant $C$ can depend on the polynomial degree.

Outside a proportion $O(Q_0^{-c_{\rm ex}})$ of the strict
pairs, and then outside $O(XQ_0^{-c_{\rm ex}})$ starts,
(3) and the single-word estimate (4) hold with only $\mathcal R$
disclosed, for some $c_{\rm ex}>0$. This is simultaneous at
fixed $n_0$ for all legal steps, depths in (1), prescribed
functions, signs and allowed records, also with the two sides
reversed. No valuation condition is required in this statement.

At the ordinary harmonic one may include the full reference,
the genuine omitted turns and all eligible divisors through
$2^J$ at the other remote addresses with their original signs,
counting each term once. For the latter take the opposite turn
to be its whole list or just the prescribed slot. Section 7
details the endpoint additions. The estimate leaves the
recombination with the remaining full slots of the marked
side open.

## 2. A positive measure with one prime set aside at each input

We use the [weighted coverage and sieve construction](paired-intact-pair-deficit.md#2-a-common-event-on-the-physical-rows)
with
$$
 A=.391,\quad E=.799,\quad
 \sigma=\min(10^{-7},\eta/200),\quad a=\sigma/5000.
$$
At a late input put $Y_i=2^{m-n_i}$. Otherwise put $Y_i=X$,
also using $X$ for an input with an unrestricted real coefficient.
We can require $Y_i\ge m^{C_1}$ for any sufficiently large fixed
$C_1$ by (1). All polynomial losses in $m$ below have exponents
independent of $C_1$.

Require $p_i>X^{a_i-A}$ at both sites. These primes are simple
and unique above the threshold since $a_i\ge .855$ eventually.
Put $u_i=\log_X b_i$, $w=(a_1-u_1)(a_2-u_2)$. The cofactors
satisfy $b_i\le5X^A$ and $.21\le w\le1$ on this box for
large $X$. By (5) of the two-address estimate the weighted
probability is at least $.065519-o(1)$.

Require a prime in $(Y_i^a,Y_i^\sigma]$ in $b_i$ and let
$\ell_i$ be the largest such prime. Require it to be simple
and absent from the other cofactor. The no-hit cost is
$<.00021$ per input by the same order-60 even inclusion
and exclusion as there. The reciprocal mass tends to
$\ln5000$, all primes exceed $m^4$, all hits in $W_i$
are in $b_i$, and rounding costs $O(X^{60\sigma}/N)$.
Shared and repeated hits cost $o(1)$ by the square count
and the $O(m)$ possible prime divisors of $z_{*,1}-z_{*,2}$.
Write $b_i=B_i\ell_i$ and $R_i/2<\ell_i\le R_i$ with $R_i$
a power of two.

Impose the following tests on the $B_i$.

* Require $v_2(B_i)$ and $v_2(\varphi(g_iB_i)/\varphi(g_i))$
  at most $C'\ln m$ for sufficiently large fixed $C'$.
  These tests follow on all but $o(1)$ of the selected rows
  from (6) of the two-address estimate.
* Require $(B_1,B_2)\le\exp(m^{2/3})$. The gcd divides
  $z_{*,1}-z_{*,2}$, and the expected log gcd is $O(\ln m)$.
  Indeed bound a common prime-power hit $p^j$ by $1/p^j+1/N$
  on the reduced progression. Sum over $p^j$ dividing the
  difference, splitting the primes at $m^2$.
* Require the [multiplicity bounds (9)](paired-intact-chirp.md#a-multiplicity-estimate-for-theorem-1)
  on each $B_i$ with parameter $\lfloor m^{1/3}\rfloor$ in
  that proof. These cost $o(1)$ since $B_i\mid W_i$ and
  $B_i\le X^{.76}$. Among candidates passing the tests,
  $f_i(B_i)=\varphi(g_i B_i)/\varphi(g_i)$ has at most
  $X^{o(1)}$ preimages per value.

Let $\mathcal A$ be the event just defined. We have
$\mathbb E w\mathbf1_{\mathcal A}>.065$ with fixed slack.

### Sieve and mass

Use all candidate cofactor pairs on the box satisfying these
tests and the prime requirements on the cofactors. Each has a
unique choice of $\ell_i,R_i$. For compatible pairs the
conditions $b_i\mid W_i$ prescribe one class of rows modulo
$M=[b_1,b_2]$, where brackets denote lcm. First use the
coarser class given by $B_i\mid W_i$, and the two affine
forms $W_i/B_i$ there. Their Selberg sieve is that of
[§3 of the two-address estimate](paired-intact-pair-deficit.md#3-a-positive-measure-on-turns)
at level
$$
             L_0^2=X^E/(B_1B_2R_1R_2).
$$
Write $\nu_q$ for the number of roots of the product
modulo a prime $q\le L_0$, excluding inadmissible pairs
with $\nu_q=q$. On squarefree indices through $L_0$
supported on primes with $\nu_q>0$ use multiplicative
$g(q)=\nu_q/q$, $h_1(q)=g(q)/(1-g(q))$ and solve
$$
 \mathcal G=\sum_d h_1(d),\qquad
 \sum_{d:b\mid d}\lambda_d g(d)=\mu(b)h_1(b)/\mathcal G .
$$
The coefficients depend only on $B_i,R_i$. On the finer
class modulo $M$ use
$$
 S=\left(\sum_{\substack{d\mid (W_1/B_1)(W_2/B_2)\\
                        (d,\ell_1\ell_2)=1}}\lambda_d\right)^2 .
$$
This equals one at the true pair on $\mathcal A$, since the
forms then equal $\ell_i p_i$ with $p_i>L_0$ and $\lambda_1=1$.
For $q\ne\ell_1,\ell_2$ the root counts agree with those
for the full cofactors on their class by invertible changes
of variable and rescaling. At the markers both forms on
the coarser class have unit slope, so these primes do not
exclude true pairs.

Use the affine extensions
$\varphi(z_i)=\varphi(g_i b_i)(W_i/b_i-1)$ on the finer class,
exact on $\mathcal A$ at the true cofactors. For $V$ use also
the exact affine part from §1. Place mass $wS$ at the resulting
turn for every candidate pair present at the row. For two
words use the pair of turns. Call this measure $\mu_r$ and
write $\mathcal F_k(r)$ for its Fourier coefficient with
positive sign, with vector $k$ in the two-word case.

The [mass and moment estimates (9)](paired-intact-pair-deficit.md#4-total-mass-and-moments)
still give
$$
        \mathbb E_r\mathcal F_0\le9.9,\qquad
        \mathbb E_r\mathcal F_0^4\le m^{O(1)} .                 \tag{5}
$$
Indeed the level changes in log size by $O(1/\ln X)$ and
$L_0^2 b_1b_2\le X^E$. The complete sieve mean on the
coarse class is $1/\mathcal G$. Omitting square terms
with a marker dividing $[d,e]$ costs
$O(m^{O(1)}(Y_1^{-a}+Y_2^{-a}))$ by the reciprocal sums
$$
   \sum_{u,v\le5X^A}\frac1{[u,v]}\ll m^{O(1)},\qquad
   \sum_{d,e\le X}^{*}\frac{2^{\omega([d,e])}}{[d,e]}
                                               \ll m^{O(1)},   \tag{6}
$$
where the star requires squarefree indices and $\omega$
counts distinct prime factors. These are (16) there, with
the relevant prime required in the second Euler product
for this error. The coefficients cost only powers of $m$.
The remaining terms have unchanged complete densities on
the finer class. Thus the change is negligible after summing
with $1/M$, by taking $C_1$ large. The denominator estimate
(11) there uses the same local factors through $m$ and has
only the two additional possible exceptions above $m$.
The rounding and fourth moment bounds still apply since
the sieved indices divide $W_1W_2$.

## 3. The first two depth ranges

We prove on each block of $N$ consecutive rows with inputs
in $[X,5X]$ that
$$
 \sup_{\xi\in\mathbb R}
   \left|\mathbb E_r\mathcal F_k(r)e(\xi r)\right|
     \le Q_0^{-1/4},\qquad 0<\|k\|_\infty\le Q_0^{.01}.          \tag{7}
$$
In the scalar case $\|k\|_\infty=|k|$. In the vector case
take any nonzero coordinate as the marked input, renumbering
it first. Write $k_1$ for its nonzero frequency in either
case. The estimate allows summing absolute values of the
averages for fixed disclosed cofactor data outside the
row average. The twist is common to all candidates.

Expand $S$ at indices $d,e$ and put $D'=[d,e]$. There are
at most $2^{\omega(D')}$ classes within the progression
$r=r_0+Mj$. In the variable $j$, before restriction
modulo $D'$, the phase has frequency
$$
 L'=\alpha' M+\frac{k_1'}{2^{n_1}}H_1(M/b_1)\varphi(g_1b_1)
                 +\theta'H_2(M/b_2)\varphi(g_2b_2),           \tag{8}
$$
where $k_1'=\pm k_1$ with the optional odd multiplier
included. The coefficients $\alpha',\theta'$ are independent
of the cofactors. The geometric sum on each class is
$O(\min(N/(MD'),1/\|D'L'\|))$, with double bars denoting
distance to an integer here. In this section we may take
absolute values separately for every cofactor pair.

For fixed $B_1,b_2,d,e$, write $\ell=\ell_1$.
Since $M=\ell[B_1,b_2]$, the quantity $D'L'$ is affine
in $\ell$. The intercept is
$$
           -\frac{k_1'D'H_1\varphi(g_1 B_1)}{2^{n_1}}
                            \frac{b_2}{(B_1,b_2)}.            \tag{9}
$$
This removes both the real twist and the second coefficient.
The sieve weights need not be fixed in this argument since
we use their absolute polynomial bounds.

### Through $.0003m$

Use the [early resonance argument](paired-intact-pair-deficit.md#5-small-fourier-coefficients-on-every-block)
with threshold $X^{-.0005}$ on $\|D'L'\|$. Above it the
geometric sum saves $X^{-.0005+o(1)}$ relative to $N/(MD')$
since $MD'\le X^E$. If two primes $\ell,\ell'$ are below
the threshold, cross multiplication puts the product of
their difference and (9) within $2X^{\sigma-.0005}<2^{-n_1}$
of an integer. Thus all exceptional primes lie in one class
modulo the reduced dyadic denominator of (9). This is at
least $Q_0^{.49}m^{-O(1)}$ by (2), the valuation tests,
$v_2(D')\le1$ and $v_2(H_1)\le3$. Dyadic summation bounds
their reciprocal mass by
$m^{O(1)}(Q_0^{-.49}+X^{-a})$. With (6) this proves (7)
for large $C$ and small $c_*$.

### Between $.0003m$ and $(\Lambda-\eta)m$

Set
$$
        T=b_1 b_2 D'\le X^E,\qquad \varepsilon_T=X^\sigma T/N.
$$
When $\|D'L'\|>\varepsilon_T$ the geometric sum saves
$X^{-\sigma}$ relative to $N/(MD')$. For fixed $B_1,b_2,d,e$
with just one possible exceptional prime, its reciprocal
cost is at most $X^{-a}$. Both estimates suffice by (6).

Otherwise take two exceptional primes $\ell,\ell'$ and
write $\Delta_\ell=|\ell-\ell'|$. Cross multiply again,
using $B_1\ell'b_2D'\le X^\sigma T$. With
$$
 \begin{gathered}
 Q=2^{n_1},\qquad C_2=\Delta_\ell |k_1'| H_1\varphi(g_1),\\
 v=D'\frac{b_2}{(B_1,b_2)} f_1(B_1),\qquad 1\le v\le T,
 \end{gathered}
$$
we obtain $\|C_2v/Q\|\le X^{4\sigma}T/N$.
In $U\le T<2U$ each tuple has weight $1/(MD')\le X^{o(1)}/U$
by the gcd test. Pay $O(X^{2\sigma})$ choices for
$\ell,\Delta_\ell$. For each integer $v$ there are only
$X^{o(1)}$ remaining tuples. Factor $v$ into its three
displayed factors. The sieve lcm gives both sieve indices
up to divisor cost. The last factor gives $B_1$ by the
multiplicity bound, then the middle one gives $b_2$ after
choosing the gcd among divisors of $B_1$. Including the
sieve lcm in $v$ avoids a separate power cost.

Put $\varepsilon=2X^{4\sigma}U/N$. The number of integers
$1\le v\le2U$ with $\|C_2v/Q\|\le\varepsilon$, divided
by $U$, has both upper bounds
$$
 \ll \varepsilon+(C_2,Q)/Q+\varepsilon Q/U,\qquad
 \ll \varepsilon+C_2/Q+\varepsilon Q/(C_2U).                  \tag{10}
$$
For the first count modulo $Q'=Q/(C_2,Q)$. The zero residue
costs at most $2U/Q'$ points and the nonzero residues cost
at most $2\varepsilon Q'(2U/Q'+1)$. For the second count
in intervals of radius $\varepsilon Q/C_2$ around multiples
of $Q/C_2$. The interval at zero contains at most
$\varepsilon Q/C_2$ positive integers. There are at most
$4UC_2/Q$ relevant positive centers since $\varepsilon<1/2$.
In particular there is no separate $1/U$ error.

Take $c_*$ small enough that $|k_1|\le X^\sigma$. We have
$(C_2,Q)\le X^{2\sigma+o(1)}$ since $v_2(\varphi(g_1))=o(m)$.
For $n_1\le(.8-\eta)m$ use the first bound in (10), giving
$$
      \ll X^{-.001+4\sigma+o(1)}+
          X^{-.0003+2\sigma+o(1)}+X^{-\eta+4\sigma+o(1)}.
$$
Here the size of any extra odd multiplier is immaterial.
For the remaining range use the second bound with
$X^{\gamma-o(1)}\le C_2\le X^{\gamma+2\sigma+o(1)}$
by Mertens and the ordinary sign. The middle term can now
be replaced by $X^{\gamma-.8+\eta+2\sigma+o(1)}$.
Each bound saves a power even after the $X^{2\sigma}$
choices, dyadic ranges and $X^{o(1)}$ class and coefficient
costs. This proves (7) here as well.

## 4. Late depths

Keep $B_1,R_1,b_2$ fixed. The second cofactor determines
$B_2,R_2,\ell_2$. Write $\ell=\ell_1$ and $Y=Y_1$.
Take $c_*$ sufficiently small that $|k_1|\le Y^\sigma$.
The first totient extension equals
$$
       \varphi(g_1B_1)
       \left(\frac{W_1}{B_1}-\frac{W_1}{B_1\ell}-(\ell-1)\right).
$$
After multiplication by $k_1'/2^{n_1}$ the last term costs
$O(X^{\gamma+A+\sigma-n_1/m+o(1)})$, negligible by (5).
The first term gives a common linear phase up to a constant.
Keep the middle term as a function of both the prime and row.

Expand the sieve as above, with $d,e$ coprime to $\ell_2$.
Before imposing the last prime condition the rows run over
at most $2^{\omega(D')}$ classes modulo
$P_0=[B_1,b_2]D'$. Indeed on the class imposed by $B_1,b_2$
the two sieved forms are independent of $\ell$ and their
root counts at primes dividing $D'$ are unchanged. The
coefficients are independent of $\ell$ except for the
exclusions $\ell\mid B_1 b_2 D'$. The other restrictions
give one subinterval of $(R_1/2,R_1]$, by the band, the
largest-prime choice within the band and $b_1\le5X^A$.

Write a class as $r=r_0+P_0j$. The final condition fixes
$j=c_\ell\bmod\ell$ since $\ell\nmid d_0P_0$, and
$P_0\ell\le X^E$. Up to a common constant factor the
summand has phase $\beta j+T_j/\ell$, where $\beta$
is independent of $\ell$ and
$$
 T_j=\pm k_1 2^{-n_1}\frac{\varphi(g_1B_1)}{B_1}W_1(r)
              =T_0+\nu j.
$$
We have uniformly
$$
 |\nu|\le |k_1|2^{-n_1}d_0P_0\le X^{-.0005+\sigma+o(1)},
 \qquad Y/m^{O(1)}\ll |T_j|\ll Y^{1+\sigma}.                 \tag{11}
$$
The first bound uses $\eta\le.0005$ and the second uses
Mertens and $z_1\asymp X$.

Expand the last class indicator by additive characters.
For nonzero residues $1\le u<\ell$ the frequencies in $j$
are $\beta+u/\ell+\nu/\ell$. All the distinct reduced
fractions $u/\ell$ over all these primes are spaced by
at least $Y^{-2\sigma}$ on the circle, and the perturbations
are $o(Y^{-2\sigma})$. At most one frequency is within
$Y^{-2\sigma}/4$ of an integer. Including its Fourier
weight $1/\ell$ this one costs $O((N/P_0)Y^{-a})$.
The other geometric sums cost $O(Y^{2\sigma})$ each
before weighting, hence $O(Y^{3\sigma})$ in all.
This saves a fixed power relative to $N/P_0\ge X^{.001+o(1)}$.

At the zero residues hold $j$ fixed and sum
$$
                  \sum_\ell w(\ell)e(T_j/\ell)/\ell .
$$
For large $C_1$, (11) gives $|T_j|\ge Y^{1/2}$.
Thus the frequency divided by the dyadic prime scale is
between a fixed positive power and a fixed finite power
of that scale, since $Y^a\le R_1\le2Y^\sigma$.
By the [reciprocal-prime estimate, Lemma 1](carry-density.md#2-an-exponential-sum-over-primes)
and partial summation with the bounded monotone weight
$w(\ell)$ the sum is $O(Y^{-c_2}+mY^{-a})$ for a fixed
$c_2>0$. The second term accounts for the excluded primes.
We may sum this bound in absolute value over $j$.

Summing by (6) on $B_1,b_2,d,e$, including the polynomial
cost of the dyadic endpoints, gives a normalized bound
$Y^{-c_3}$ for some fixed $c_3>0$ after increasing $C_1$.
Here we use the polynomial bounds in (6), since an
$X^{o(1)}$ loss need not suffice at the endpoint. This
proves (7) by reducing $c_*$. We have summed absolute
values outside the averages for fixed $B_1,R_1,b_2$.
In the two-word assertion use the same measure for all
frequencies. When marking either coordinate, summing over
any additional undisclosed cofactor information only costs
the triangle inequality.

## 5. Integrating the records at logarithmic depth

The record expansion in the two-address proof uses a
Cauchy bound with the fourth moment in (5). At
$n_0\asymp\ln m$, a polynomial loss in $m$ could swamp
the record error. We instead prove, for every positive
integer $Q$ and residue $u$, that
$$
 \mathbb E_r\mathcal F_0(r)\mathbf1_{r\equiv u\bmod Q}
    \ll \frac{9^{\omega(Q)}\tau_0(Q)^3}{Q}
                     +X^{-.001+o(1)},                         \tag{12}
$$
where $\tau_0$ is the divisor count.

For fixed compatible cofactors the extra condition gives
density $1/[M,Q]$ if compatible with them. In the complete
mean on this class, outside the primes dividing $Q\ell_1\ell_2$
the sieve statuses are still independent with probabilities
$g(q)$. The progression index change from the coarser class
has slope supported on the indicated primes. At primes of
$Q$ allow any statuses, and at the omitted markers use zero.
To pass to a finite interval, expand the square before rounding.
Each term gives at most $2^{\omega([d,e])}$ classes, each
intersecting the extra condition in at most one class modulo
the joint lcm. Summing the rounding errors using
$L_0^2\le X^E/(b_1b_2)$ gives $X^{-.001+o(1)}$ in (12).

For the complete mean let $I_q$ indicate a forbidden residue
on the sieve support, with the stated zeros at the markers.
The unsquared sieve sum has the expansion
$$
 \sum_d\lambda_d\prod_{q\mid d} I_q
    =\frac1{\mathcal G}\sum_b\mu(b)h_1(b)
                    \prod_{q\mid b}(I_q/g(q)-1)
$$
by expanding and using the defining inversion. After fixing
the exceptional statuses the absolute coefficient at a
remaining index $b$ is bounded by
$3^{\omega(Q)+2}h_1(b)/\mathcal G$. Indeed at each fixed
prime $1+h_1(q)|I_q/g(q)-1|\le3$ since $\nu_q\le2$ and
$\nu_q<q$. The remaining products are orthogonal with
squared norms $1/h_1(b)$. Thus the conditional mean of $S$
is $O(9^{\omega(Q)}/\mathcal G)$.

To sum $(M,Q)/(M\mathcal G)$, use
[(10)–(12) of the mass calculation](paired-intact-pair-deficit.md#4-total-mass-and-moments).
For clarity, put $F=\prod_{q\le m}(1-1/q)$ and call
integers with no prime factor through $m$ rough. Since
$\log_X L_0$ is bounded below, the denominator there gives
$$
  1/\mathcal G\ll (F\ln X)^{-2}\prod_{q\le m}(1-\nu_q/q).
$$
In the reciprocal lcm sum the factors through $m$ together
with this product give the probability weights of the
two exact local valuations of $W_i$. At $q^b\Vert Q$
the maximum valuation has tail at level $j\ge1$ at most
$2/q^j$. The extra gcd factor thus costs at most
$1+2b\le(b+1)^2$. For the rough parts write them as $dx,dy$
with $d$ their gcd. Then $d$ divides the fixed nonzero
difference of inputs. The reciprocal sum over such rough
$d$ is $O(1)$, and each reciprocal sum over rough $x,y$
is $O(F\ln X)$. The extra factor $(dxy,Q_{>m})$, where
$Q_{>m}$ is the rough part, is at most the product of the
three individual gcds. Each costs at most $\tau_0(Q_{>m})$
in the corresponding sum by inserting
$(v,Q_{>m})=\sum_{e\mid v,\ e\mid Q_{>m}}\varphi(e)$
and dividing $v$ by $e$. This proves (12).

Apply the [odd-prime record expansion](paired-intact-slot-rank.md#6-truncating-the-record-at-odd-primes)
to a bounded test of the record, treating the angle,
dyadic disclosure and allowed cofactor data as formal
parameters. Its positive pointwise error bound is common
to all these parameters. After removing forced levels,
a hit at additional depth $k\ge1$ uses at most $O(J)$
classes modulo $p^k$. Thus under (12) its weight is at
most $O(J)\,9(k+1)^3/p^k$ apart from rounding, with the
weights multiplying across distinct primes by CRT.
In a block $2^{v/2}<p\le2^v$ of odd primes the truncated
differences of total depth less than $R$ have error bounded
by the sum at total depth $R$ of products of hit indicators,
with a factor two per participating prime. Its integrated
bound from the main term of (12) is at most a constant times
$$
 (3/2)^{-R}
 \prod_{p\ {\rm in\ block}}
    \left(1+O(J)\sum_{k\ge1}(k+1)^3(3/(2p))^k\right)
                  \le (3/2)^{-R}\exp(O(J)).
$$
Use $R$ a sufficiently large multiple of $J$.
Multiplying one plus the block bounds over the disjoint
blocks and subtracting one gives $e^{-\Omega(J)}$.
The implicit absolute constant in (12) is paid just once,
on the whole expansion. The counting norm and denominators
are $\exp(O(J^2))$ by the cited proof, so the rounding errors
total at most $X^{-.001+o(1)}\exp(O(J^2))$. This proves the
integrated error bound against $\mathcal F_0$. Including the
dyadic classes by Fourier expansion gives total coefficient
norm and denominators at most $Q_0^{.001}$ for small $c$.
The same bounds apply with the supremum of each coefficient
over the formal parameters, since the residue classes and
the norm bounds for their differences are common.

## 6. Transfer, arcs and conditional words

The positive measures at $T_n(x)$ are intrinsic to $x$ on
each class modulo $d_0$. The selection and the sieve depend
only on the cofactors and the translated forms. In particular
(11) is used to estimate a sum and imposes no condition
depending on the first row of its block. Set the measure
to zero on classes failing (2). The [strict-gap transfer](paired-intact-pair-deficit.md#6-transferring-the-positive-measure-across-strict-gaps)
now applies to (5) and (7).

Here are the details affected by the smaller $n_0$.
In the [gap majorant proof of (3)](paired-gap-correlation.md#3-a-majorant-for-strict-gaps)
one can use $T_*=Q_0^{1/16}$ down to a sufficiently large
fixed power of $m$. For $Z=1$ in (5) there, the only
lower size requirement is that $q\ge T_*$ exceed twice a
fixed polynomial in $m$. For $Z>1$ the same block spacing
works, and the exceptional frequency count is $O(T_*^2)$.
Take $c_*$ small for the upper size requirement.
The square mean in (18) of the two-address proof therefore
costs
$$
           m^{O(1)}(T_*^{-1/2}+T_*^2 Q_0^{-1/4})
                                  \le Q_0^{-.02}.
$$
All polynomial costs are absorbed by increasing $C$.
As there, outside the two successive exceptional sets
the row averages of
$\mathcal F_k(r)e(kB(x+G)+\beta r)$ have absolute value
$\le Q_0^{-.004}$ for $0<|k|\le Q_0^{.001}$ and all
rational $\beta$ of denominator $\le Q_0^{.001}$.
Indeed use Markov with the simultaneous frequency count
$Q_0^{.003}m^{O(1)}$ and the polynomial lower bound on
the proportion of strict occurrences, then Markov again.
Classes failing (2) cost $m^{O(1)}Q_0^{-1/4}$ in proportion
by the same start average, since $n\ge n_0$. Translation
gives the reverse orientation.

For an arc $I(\mathcal D)$ of length $\rho$ depending on
the allowed data, the result is
$$
    \mathbb E_r w\mathbf1_{\mathcal A}
                  \mathbf1_{Z\in I(\mathcal D)\bmod1}
                    \le9.9\rho+O(e^{-\Omega(J)}).              \tag{13}
$$
Use only $\mathcal R$ for the strict-gap case. Enlarge by
$Q_0^{-.00025}$ at both ends and convolve with the normalized
Fejér kernel of degree $\lfloor Q_0^{.0005}\rfloor$.
Divide by $1-O(Q_0^{-.00025})$ to majorize the indicator,
as in [the arc proof](paired-intact-pair-deficit.md#7-arcs-entropy-and-the-original-signs).
Integrate against the positive measure, including the
opposite rotation in the strict-gap case. For data including
cofactors, use each candidate's own data and fix the event
indicator to one. The true candidate is present with mass
at least $w$ on $\mathcal A$.

The constant term costs at most $9.9(\rho+O(Q_0^{-.00025}))$.
Apply §5 **once** to the whole centered bounded polynomial.
It preserves zero angular constant term. Its integrated
error is $O(e^{-\Omega(J)})$, and each angular coefficient
inherits the row expansion bounds by integration in the
formal angle. Apply (7) with the absolute sums over disclosed
data in the fixed-start case, or the simultaneous strict-gap
estimates above. The nonconstant terms cost at most
$O(Q_0^{.0005+.001-.004})$. This proves (13).

For (4) use the product kernel in $j$ dimensions with the
same degree per coordinate. The excess volume from enlarging
a union of bins is $O(2^s Q_0^{-.00025})$ by strips at the
grid boundaries. Even for two words the $O(Q_0^{.001})$
frequencies are affordable. Now $w\ge.21$ on the event,
giving (4). Conditional on the data and event, words of
probability $>2^{u-js}$ form a list of size at most
$2^{js-u}$. Integrating (4) over $0\le u\le js$ and
dividing by $\Pr(\mathcal A)$ bounds the expected positive
part of the log likelihood relative to the uniform law
by $O(1)$ bits. This gives the stated entropy.

Finally, for any center chosen from the data, the unweighted
mass at distance greater than $y$ is at least
$.065-2\cdot9.9y-o(1)$ by (13) and $w\le1$. Integrating
against $2\pi\sin(2\pi y)$ through $.065/(2\cdot9.9)$
gives a loss at least
$$
               .065-\frac{9.9}{\pi}\sin(\pi\cdot .065/9.9)
                         -o(1)>4.609\cdot10^{-6}.
$$
Aligning with the conditional means proves (3).

## 7. Reference, low divisors and the true omission

These additions concern (3) at the ordinary harmonic.
The reference is fixed at the physical start. For the remote
terms use the [original signs and omissions](paired-intact-pair-deficit.md#1-the-trial-and-the-bounds).
When $J\ge\tfrac12\ln m$, enlarge the record internally
to depth at least $100\ln m$ by a bounded factor, choosing
$c$ sufficiently small for this from the outset. The
[end estimates](paired-intact-pair-deficit.md#the-other-retained-terms)
apply without change. This also permits all final slots
$j\ge L-J/4$ through the cutoff in this case. Indeed the
needed approximation uses a number of forms linear in the
enlarged depth, and the integrated error was proved in §5.

Now suppose $J<\tfrac12\ln m$, so $2^J<P$ eventually.
Include in the record the first $20J$ slots of all remote
columns. Their low terms with divisor $d\le2^J$ are determined
exactly. Primes between $2^J$ and $P$ have fixed incidences
since they divide $d_0$. The remaining low terms cost
$O(2^{2J}2^{-20J})$. In either size range of $J$ one may
also restore all early slots through
$2\ln m-(\ln m)^{4/5}$ by the same valuation estimate as
in the cited end proof. The affine parts need at most
$r\bmod 2^{\lceil3\ln m\rceil}$, at polynomial cost.

Put $Y_0=X2^{-L}$. At each slot $L+b$, $b\ge1$, record
the prime incidences at its four inputs for
$P<p\le Y_0 2^{-b}$. Only $O(\sqrt{\ln m})$ slots occur.
To predict the remote omission, use the exact product formula
for the totient, freeze the linear prefactor at the first
row and ignore primes above both the recorded cutoff and $P$.
The freezing error is
$O(d_0N2^{-L})=o(1)$. With $Z_b=\max(P,Y_0 2^{-b})$ the
neglected terms through $3m$ cost in mean at most
$$
   O\left(\sum_{b\le3m}Y_0 2^{-b}
      \left(\frac1{Z_b\ln Z_b}+\frac{\ln m}{N}\right)
                              +Y_0/p_*\right)=o(1)
$$
by the [tail argument](paired-disjoint.md#3-why-the-other-lists-can-be-shorter).
The rest is geometrically negligible. For each participating
prime let $v_p$ count its distinct hit classes. The reciprocal
sum (7) of that argument gives $\sum_p v_p/p=O(1)$.
All these primes exceed the initial record range and lie
below $m^2$.

Use one additional block of the record expansion, at a
large **fixed** truncation order $K$. The one-level
telescoping error is bounded, up to an absolute factor, by
$$
      2^K\sum_{|S|=K}\prod_{p\in S}
                       \mathbf1_{\text{some hit at }p}.
$$
The counting norm and denominators cost $m^{O(K)}$.
By (12) the integrated error is at most an absolute constant
times $(144\sum_p v_p/p)^K/K!+o(1)$. Its product with the
initial error costs $o(1)$ by disjointness of the primes
and the calculation in §5. Apply this to the whole bounded
centered polynomial with the additional rotation, choosing
$K$ first so the integrated cost in (13) is below $10^{-10}$.
Then choose $C$ large enough to absorb $m^{O(K)}$ in the
coefficient and denominator budgets. The resulting loss
in the final harmonic estimate is at most
$2\cdot10^{-10}+o(1)$, inside the numerical slack in §6.
The $o(1)$ prediction error is charged on the original rows.

## 8. Why a cofactor must lose information

At $n=\lceil\log_2(d_0N)\rceil=(\Lambda+o(1))m$, consider
a single $2^{-n}V(z_1)$ and give $b_1$ in full. The first
two moments of the hits between $m^4$ and $X^{.1}$ by CRT
and the square count show that the largest prime of $W_1$
exceeds $m^4$ and is simple off $o(1)$ mass. Thus the affine
extension at $b_1$ is exact there. Its slope in $r$ is
$$
       \frac{d_0}{2^n}
          \left(F_P(g_1)-\frac{\varphi(g_1b_1)}{g_1b_1}\right).
$$
The parenthesis is $O(1/\ln m)$, since only prime factors
above $P$ can differ and at most $O(m/\ln m)$ occur.
Hence the variation across the whole row interval is $o(1)$.
Rotating by the negative of the extended value at the first
row, a function only of the given cofactor and trial,
makes the mean tend to one. This shows why the late result
does not allow every prime of the marked cofactor to be
revealed.
