# Marking the same inputs through a fixed fraction of the bit length

In the setting of [Long Marks](paired-intact-long-marks.md)
we can keep a constant times $\sqrt m$ complete marked inputs
through **$.934m$ consecutive starts**, rounding down. At every
start one may use a new nonzero integer vector of coefficients,
with no parity restriction. The common report includes the
positions and cofactors. Each start also sees its own prime hits
for the two true omissions. In the original range of row residue moduli we give the
sharp length cutoff in terms of their powers of two.

If every start sees **all** these hits throughout the block,
the attainable length instead has order $m/\ln m$. We prove
the upper obstruction by recovering the row from the hits.

The cancellation is for the selected inputs at frequency one
in the original odd pairing. It gives lower bounds for both
intact signed gains, allowing zero. The positive comparison
in [Many Cofactors](paired-intact-many-cofactors.md) for
deliberately changed lists also applies.

## 1. Two records and the theorem

Use Many Cofactors §1 at any legal gap $G$ and step
$h=2p_*\Pi$, with its original scan $I$, taper $\bar F$,
bounded weight $\omega$, two references, actual turns $A_i$
and omitted turns $U_i$. In particular
$$
 \begin{gathered}
   m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad P=m/10,\qquad
   \gamma=.1/\ln2,\quad H=2h=X^{\gamma+o(1)},\\
   N=\lfloor X^{.8}\rfloor,\quad N\le r<2N,\qquad
   e(x)=\exp(2\pi\mathrm i x),\quad c(x)=\Re e(x).
 \end{gathered}
$$
The rows are uniform. Partition $I$ into blocks of $W$ consecutive
starts $t=t_0+s$, $0\le s<W$, and at most two partial blocks.
Fix one of the four remote columns $\sigma=uh+vG$,
$u,v\in\{0,1\}$. Let
$$
       B^4\le k\le c_0\sqrt m,\qquad
       w=\lfloor\epsilon m/k\rfloor ,
$$
where $0<\epsilon\le .01$ is sufficiently small for the chosen
length parameters and $c_0>0$ is sufficiently small in terms
of those parameters and $\epsilon$.

The common record in either case gives the list below, the
residue of $r$ modulo $D$ specified before the row, and one
message with $L_{\rm msg}$ possible values. The message can
use the entire row. The two cases differ in the prime hits
seen in addition to this record. Each hit table gives the
divisibility by primes through $m^6$ of the indicated inputs
in **all four** remote columns.

* **Local hits.** Fix $0\le\delta_2\le\delta<.8$ and require
  $D\le X^\delta$, $v_2(D)\le\delta_2 m$.
  Take $W=\lfloor\theta m\rfloor$, where either
  $$
    0<\theta<.8-\delta,\qquad\text{or}\qquad
    \delta<(.8-\gamma)/2,\quad 0<\theta<.8+\gamma-\delta_2 .
  $$
  Give at each $t$ the hits in slots $L+1$ through
  $L+\lceil10B\rceil$ at $t$. This table is available
  only for the decision at that start. Use the slot interval
  for the list given in §3. In the original range $D\le X^{.01}$
  this allows every $\theta<.9342695$, and for odd $D$ in
  that range every $\theta<.9442695$.
* **Shared hits.** Use $D\le X^{.01}$ and
  $m/B^2\le W\le10^{-4}m/B$, rounding both bounds down.
  Give the hits in slots $L+1$ through
  $L+W+\lceil10B\rceil$ at $t_0$ to **every** start.
  Use the slot interval $[.4m,.75m]$ for the list.

Denote the information available at advance $s$ by $\mathcal R_s$.
Choose nonnegative integers $A$ and $v_*\le A$ with
$$
 \begin{gathered}
    A=o(w),\qquad
    \Lambda=\sqrt{\frac{Ww}{(v_*+1)(A+B)}},\qquad
    kB=o(\Lambda),\\
    \ln L_{\rm msg}=o(\Lambda_0),\qquad
    \Lambda_0=
     \begin{cases}
       \min(\Lambda,m/B^4)&\text{for local hits},\\
       \Lambda&\text{for shared hits}.
     \end{cases}
 \end{gathered}                                                    \tag{1}
$$
For example, take $v_*=A$, which allows all nonzero vectors
with entries of absolute value at most $2^A$. For local hits
one may take $A=o(m/(k^{3/2} B))$. At $k\asymp\sqrt m$ one may
take $A=\lfloor m^{1/4}/B^2\rfloor$ for local hits or for
$W\asymp m/B$ with shared hits.

### The list

At $t_0$ on a full block require $k$ increasing positions
$j_1,\ldots,j_k$ in the chosen interval with gaps at least
$v_*+2002\log_2m$, and
$$
 \begin{gathered}
  z_d=t_0+Hr+\sigma+j_d=a_d p_d,\qquad p_d\text{ prime},\\
  2^w\le a_d\le 2^{2w},\qquad
  a_d=u_d b_d,\quad u_d=\prod_{p\le m}p^{v_p(a_d)}\le m^{1000},
    \qquad p_*\nmid a_d,\\
  a_d\text{ has a prime divisor in }(m,m^2],\quad
  q_d\mid a_d,\qquad 2^w<q_d\le2^{5w/4}.
 \end{gathered}
$$
The prime $q_d$ must avoid the exceptions of §2. On success
$E$ choose any such list of pairs $(j_d,a_d)$, fixed throughout
the block. Success is false on partial blocks. All the
positions $j_d-s$ remain between $1$ and $L$.

By [Linear Density §1](paired-intact-linear-density.md),
$\overline{\Pr_r(E)}=1-o(1)$ for **every** block origin.
Indeed the required gap is $o(w)$, the slot interval has fixed
positive proportional length and the excluded primes have
reciprocal sum $o(1)$. The stronger restriction $u_d\le m^2$
there is sufficient. The cancellation proof below is independent
of that supply result.

### Conclusion

At each $s$ choose from $\mathcal R_s$ a nonzero integer vector
$\ell$ with $|\ell_d|\le2^A$ and $v_2(\ell_{d_s})\le v_*$
at the last nonzero index $d_s$. Put
$$
       P_s=\sum_d\ell_d2^{s-j_d}V(z_d)
$$
with the original proper-divisor sum $V$ of Many Cofactors.
Uniformly on **every** full block,
$$
  \boxed{\displaystyle
   \frac1W\sum_{s<W}\sup_{\ell,\,|f|\le1}
       |\mathbb E_r\mathbf1_E f(\mathcal R_s)e(P_s)|=o(1).}      \tag{2}
$$
Both true omitted units $e(U_i)$ may be included as factors
with either choice of conjugation. The conclusions (3) and
(4) of Many Cofactors hold with the new records and vectors.
In particular for
$$
     F_i(t)=\sup_{\ell,\,|f|\le1}
              |\mathbb E_r\mathbf1_E f(\mathcal R_s)e(A_i-P_s)|
$$
on full blocks and zero elsewhere, $F_0=F_1$ and
$$
             [g_i]_\omega\ge \frac{2.29}{2\pi}\bar F_i-o(1)
                      \qquad(i=0,1).                            \tag{3}
$$

## 2. A partition into sets of advances

Exclude from the choice of $q_d$ every prime in the indicated
range dividing any nonzero sum
$$
     \sum_{\nu=1}^t 2^{s_\nu}n_\nu,\quad
     t\le T=\left\lfloor\frac w{40(A+B)}\right\rfloor,
   \quad 0\le s_\nu<W,\quad |n_\nu|\le 2^A B .
$$
There are at most $(4WB2^A)^{T+1}\le2^{w/4}$ sums eventually,
each with $O(W)$ prime factors, giving the claimed negligible
reciprocal sum.

Fix a possible list. The progression, counting and affine
formulas of Many Cofactors §3 apply. In particular the $b_d$
are pairwise coprime and coprime to $H$. Put $M=\prod_d b_d$.
The relevant rows lie in one class modulo $M$, with
$$
         M\le2^{2wk},\qquad
         \sum_{\rm lists}\frac1M\le\exp(O(kB)).
$$
On the whole progression use the affine extension
$$
 \begin{aligned}
  V_d(r)&=z_d\beta_d+\varphi(a_d)-\chi_P(a_d),\\
  \beta_d&=F_P(a_d)-\varphi(a_d)/a_d,\qquad
  F_P(a)=\prod_{p\mid a,\ p\le P}(1-1/p),\quad
  \chi_P(a)=\mathbf1_{(a,\Pi)=1}.
 \end{aligned}
$$
It agrees with $V(z_d)$ on the actual rows. The reduced
denominator of $\beta_d$ divides $a_d$ and is divisible
by $q_d$, since $q_d$ is the largest prime of $a_d$ and
does not divide $\varphi(a_d)$. Also $q_d\nmid a_i$ for
$i\ne d$, since $q_d$ exceeds the slot differences. We have
$0<\beta_d\le1$ and
$$
       v_2(\beta_d)=v_2(F_P(a_d)),\qquad
                 |v_2(\beta_d)|\le1000\log_2m .
$$
Indeed the product of $1-1/p$ over $p\mid a_d$, $p>P$,
is nonempty and has positive 2-adic valuation. Subtracting
it from one gives valuation zero. The numerator and denominator
of $F_P(a_d)$ are at most $m^{1000}$.

Now fix all records, so the vectors $\ell(s)$ are known.
Partition the advances into at most
$$
                C_*\ll\sqrt{W(v_*+1)/T}\ll W/\Lambda             \tag{4}
$$
classes such that for any nonempty subset of a class and
signs $\epsilon_s=\pm1$, the slope $H\alpha$ given by
$$
   n_d=\sum_s\epsilon_s 2^s\ell_d(s),\qquad
   \alpha=\sum_d2^{-j_d}n_d\beta_d
$$
is nonzero. The partition will also work with an additional
odd factor of absolute value $\le B$ on each summand.

Group by $d_s$ and put $t_s=s+v_2(\ell_{d_s}(s))$.
For each group of size $>\sqrt{W(v_*+1)T}$ use at most
$v_*+1$ classes of its own, splitting by the last valuation.
For a signed sum within such a class with last index $d$,
$v_2(n_d)=\min_s t_s\le\min_s s+v_*$. Earlier nonzero
$n_i$ have valuation at least $\min_s s$, so the spacing
gives strictly least valuation at $d$ in $\alpha$.

Use another $\max(v_*+1,\lceil\sqrt{W(v_*+1)/T}\rceil)$
classes shared among all smaller groups. Within each group
order the advances by $t_s$ and assign these classes cyclically.
The multiplicity of any $t_s$ within a group is at most
$v_*+1$. Thus each class has at most $T$ entries per group,
with distinct $t_s$ there. For a signed sum in a class take
the largest $d_s$ occurring, say $d$. Only this group
contributes to $n_d$. The distinct valuations give $n_d\ne0$
and the prime exclusion gives $q_d\nmid n_d$. Its contribution
to $\alpha$ therefore has strictly least $q_d$-valuation.
This proves (4), since $(v_*+1)T\le W$ eventually. Use
deterministic tie breaking and pad by empty classes as needed.

## 3. Geometric sums with local hits

For local hits the progressions after specifying the list,
the residue and at most $J=\lceil m/B^2\rceil$ additional
prime hits have moduli
$$
      Q\mid\operatorname{lcm}(M,D)\prod_{p\in\mathcal P}p,
      \qquad Q\le X^{\delta+2\epsilon+o(1)},\qquad
      v_2(Q)\le \delta_2 m ,
$$
where $\mathcal P$ consists of at most $J$ primes through
$m^6$ coprime to $HMD$. Consider any nonzero slope $H\alpha$
with
$$
        \alpha=\sum_{s,d}c_{s,d}2^{s-j_d}\beta_d,\qquad
        c_{s,d}\in\mathbb Z,\qquad |c_{s,d}|\le m2^A.
$$
The coefficient bound allows repeated times. Write
$R_0=\prod_d a_d\le2^{2wk}$ and $j_*=\max_d j_d$. Then
$Z=2^{j_*}R_0\alpha$ is a nonzero integer.
We arrange that the geometric sum on every such progression,
normalized by its own length, is $O(X^{-\tau})$ for fixed
$\tau>0$. It suffices to have
$(N/Q)\|HQ\alpha\|\gg X^\tau$.

For $\theta<.8-\delta$ take
$0<6\tau<.8-\delta-\theta$, $2\epsilon<\tau$, and
$$
     (\gamma+\delta+\theta+2\tau)m\le j_d
                     \le (\gamma+.8-2\tau)m .
$$
Then $HN|\alpha|\ge HN2^{-j_*}/R_0\ge X^\tau$ and
$HQ|\alpha|\le X^{-2\tau+2\epsilon+o(1)}$ by the lower
slot endpoint. This proves the bound on the whole block.

In the second range choose
$$
    0<8\tau<\min((.8-\gamma)/2-\delta,\,
                        .8+\gamma-\delta_2-\theta),\qquad
                  2\epsilon<\tau .
$$
Set
$$
    j_-=(.8+\gamma-3\tau)m,\quad
    j_+=(.8+\gamma-2\tau)m,\quad
    s_0=\lfloor(.8+\gamma)m/2\rfloor
$$
and require $j_-\le j_d\le j_+$. In both ranges the allowed
slot intervals lie strictly between $W$ and $L$ eventually.

Here we treat $s<s_0$ and $s\ge s_0$ separately, requiring
that the slope use times from only one of these parts.
For the early part again $HN|\alpha|\ge X^\tau$, and
$$
    HQ|\alpha|\le X^{\gamma+\delta+2\epsilon
                       -(.8+\gamma)/2+3\tau+o(1)}=o(1).
$$
In the late part use instead
$$
    |Z|\le2^{W+j_*-j_-+2wk+o(m)} .
$$
Since $v_2(H)=3$, this gives
$$
  v_2(HQ\alpha)\le 3+\delta_2m+\log_2|Z|-j_*
       \le(\delta_2+\theta-.8-\gamma+3\tau+2\epsilon+o(1))m<0 .
$$
Thus $HQ\alpha$ is nonintegral. Its reduced denominator
is at most
$$
             2^{j_*-s_0}R_0
       \le X^{(.8+\gamma)/2-2\tau+2\epsilon+o(1)}
$$
after factoring out $2^{s_0}$. This proves the required
bound by comparison with $N/Q$.

## 4. Cancellation with local hits

### Transfer of low moments

Fix a list, one residue modulo $D$ and one message value.
Take $r$ uniform on the resulting progression, with no
primality, selection or message restrictions. Use the
affine formulas of Many Cofactors §3 and extend decisions
to all hit records with the same vector constraints.
Consider a synthetic experiment with the very same $r$,
but generate the hits independently of $r$. Fixed primes
on the progression give their fixed hits. At every other
prime take a uniform residue independently, using that one
residue across the entire block and all labels at that prime.

Use the tests $X_s=\Re(f_s(\mathcal R_s)e(P_s))$ of
Many Cofactors §4 with $V_d$ in place of $V(z_d)$ and
$|f_s|\le1$. In the split case of §3 work on one part at
a time, setting $X_s=0$ outside it.
For every $n\le m/B^4$, even allowing repeated times, we
claim the normalized averages of products of $n$ tests
agree in the two experiments up to
$\exp(-\omega(m/B^4))$, uniformly. More precisely this
holds for each fixed product.

Expand the real parts with signs. Each term now needs
$O(m/B^3)$ hit labels only. Use the hit expansion of
Many Cofactors §3 in both experiments with
$J=\lceil m/B^2\rceil$. Since $J\ln m=o(m)$ and the mean
hit count in the synthetic law is $O((m/B^3)\ln B)$,
the same factorial bound and CRT rounding give truncation
error $\exp(-\omega(m/B^4))$. In each of the remaining
$X^{o(1)}$ terms the record arguments are fixed and
the exponential is affine in $r$. If its slope vanishes,
the two terms agree up to the CRT rounding error. If the
slope is nonzero, §3 gives savings $O(X^{-\tau})$ both on
the progression with the required hits and on the synthetic
progression without these hits.
The sign expansion has absolute coefficient sum at most one.
This proves the moment transfer. The full-table law itself
need not be approximated in total variation.

### Concentration in the synthetic experiment

Condition on **all** synthetic hits. Now the classes of
§2 and their sets of times are independent of $r$, and
any signed sum of a nonempty subset within a class has
nonzero slope. Let $C_*$ bound their number as there.
For a class with $n_0$ entries write $Z$ for their sum.
If $b\ge1$ is an integer with $2b\le m/B^4$, then
$$
                  \|Z\|_{2b}\ll\sqrt{b n_0}.
$$
For $n_0\le b$ use the trivial bound. Otherwise split
the class into at most a bounded number of
subsets each of size $\le \tau m/4$, retaining the slope
bound. For each subset, (8) of Many Cofactors with either
sign and $0<\lambda<1/2$ costs only
$3^{\tau m/4}X^{-\tau}=o(1)$ beyond the constant term, by
geometric summation. Since $\ln(1+y)\ge y-y^2$ for
$|y|\le1/2$, its sum $Z'$ has tails
$\Pr(|Z'|\ge u)\ll\exp(-c u^2/n_0)$ for $0\le u\le n_0$
(use $\lambda=u/(3n_0)$), zero above. Integrating the
tails and using the triangle inequality gives the estimate.

Thus by Cauchy over the classes,
$$
 \left\|W^{-1}\sum_s X_s\right\|_{2b}
              \ll\sqrt{b C_*/W}\ll\sqrt{b/\Lambda_0}.
$$
This holds uniformly in the full synthetic table.
For any fixed $\eta>0$ take $b=\lfloor c_\eta\Lambda_0\rfloor$
with $c_\eta>0$ sufficiently small. The normalized
$2b$th moment in the original experiment is at most
$(\eta/2)^{2b}+\exp(-\omega(m/B^4))$ by the transfer,
since its expansion averages fixed products. Markov gives
$\exp(-\Omega_\eta(\Lambda_0))$ probability of exceeding
$\eta$ in absolute value. Average residues, union over lists
and messages. These costs are $\exp(o(\Lambda_0))$ by
§2 and (1), since each progression before restricting the
residue has probability $\le2/M$. On the actual selected
rows all affine formulas are valid. Sum over the at most
two parts, rotate the individual tests to give nonnegative
real expectations and send $\eta$ to zero. This proves (2)
including the separate supremum at every advance.

## 5. Cancellation with shared hits

Now fix a possible list, a residue modulo $D$ and a message
as in §4 with the shared hit record. Use again the affine
extensions on the list progression with this residue.
At each possible hit table form the partition in §2.
For each fixed class number take
$$
                \prod_{s<W}(1+\lambda X_s\mathbf1_{s\text{ in class}})
                    \qquad (0<\lambda<1/2).
$$
Its expectation is $1+o(1)$ even though membership can
depend on the full table. We give details to justify the
length $W$.

Subtract one from the product, giving a function bounded
in absolute value by $2^{W+1}$. Apply the hit expansion
of Many Cofactors §3 directly to this function before
expanding the exponentials. Take $J=100W$. Only primes
$P<p\le m^6$ coprime to $HMD$ can give variable hits,
with at most $4(W+\lceil10B\rceil)$ classes per prime.
Their total probability in the independent model is
at most $8W$ eventually, since
$\sum_{P<p\le m^6}1/p=\ln6+o(1)$. Every required CRT
modulus is at most
$$
                  MD(m^6)^J\le X^{.119}
$$
eventually by $W\le10^{-4}m/B$ and $\epsilon\le .01$.
Thus the same factorial moment estimate gives total
truncation error
$$
       \ll 2^W3^J(8W)^J/J!\ll 2^W(.66)^J=o(1).
$$
There are at most $(C m^7)^J\le X^{.102}$ expansion
terms for a suitable absolute $C$, by counting primes,
hit labels and the subset used to evaluate the integrand.

On each of these terms the table is fixed. Expanding the
product minus one now gives at most $3^W=X^{o(1)}$ summands
with coefficients of modulus at most one. Each has nonzero
slope by §2. Using $j_d\in[.4m,.75m]$ and $W=o(m)$,
$$
         2^{-.75m-2wk}\le|\alpha|\le 2^{-.4m+o(m)}
$$
by the common denominator and the triangle inequality.
Thus $HN|\alpha|\ge X^{.17}$ and $HQ|\alpha|=o(1)$
for every modulus $Q\le X^{.119}$. Geometric summation
proves the asserted expectation.

If $\sum_s X_s>\eta W$, $0<\eta<1$, set $\lambda=\eta/3$.
Summing the logarithms over the classes gives at least
$\eta^2 W/5$ by $\ln(1+y)\ge y-y^2$ on $|y|\le1/2$.
One of the products therefore exceeds
$\exp(\eta^2W/(5 C_*))$. Its nonnegativity, the expectation
bound and (4) imply a total exceptional probability at most
$O(C_*\exp(-\Omega_\eta(\Lambda)))$. As in §4 this absorbs
the list and message costs and proves (2).

## 6. Both gains

Each available hit table still gives the two true omitted units
to uniform error $o(1)$ by Many Cofactors §4. Thus (2) admits
the stated factors and is also unchanged for $-P_s$. The
proof of Many Cofactors §5 now gives (3) and its changed-list
comparison (4). Indeed the only length requirements there
are $B=o(W)$, negligible variation of the taper across the
block, and disjointness of the two label lists for advances
at least $10B$ apart. For the last point $W+K<m$ eventually
with $K=\lceil2\sqrt B/\ln2\rceil$, so the same proof by
legality of $p_*$ works. Adding the selected subclass indicator
throughout each block costs just one bit of the common
message.

The proof of (2) also works for each fixed nonzero integer
multiple of $P_s$. This common factor leaves nonvanishing
unchanged and preserves every strict exponent margin.
Thus the approximation by fixed trigonometric polynomials
in Many Density (8) holds, using the available hits for the
omissions. By full supply the argument of
[Many Density (2)](paired-intact-many-density.md) gives
the same alternative with all successful rows. Either both
weighted intact gains exceed $.242$, or the two tapered gains
for $A_i-\mathbf1_E P_s$ exceed $.242$ for every allowed
choice. For strict gaps one can instead take the bounded
weight of [Charge (1)](paired-intact-charge.md) with its
central taper, and replace $2.29$ in (3) by $2.45$ and
$.242$ here by $.2535$. Indeed the refinement in Many
Density §8 then gives
$$
             \frac{2.45(\rho-.064)}{2.45+5}-o(1)>.2535
             \qquad(\rho=\exp(-1/(8\ln2))>.8349).
$$
This does not decide which alternative holds.

## 7. Sharpness of the shared length up to a constant

If $W\ge .033m/B$, the shared hits alone determine the row
with probability $1-o(1)$ in every full block. Consequently
(2) is impossible with a positive mean success probability.

To prove this, let $R=\lfloor .033m/B\rfloor$ and keep
the first $R$ recorded labels of one column for primes
$m<p\le m^2$, and those of all four columns for
$m^2<p\le m^6$. Omit $p=p_*$. At each such prime let
$I_p$ indicate any hit among its retained labels and
let $\nu_p$ be the number of distinct hit classes modulo
$p$. Every hit gives $r\bmod p$ since $p\nmid H$.
For the lower range $\nu_p=R$, and for the upper range
$\nu_p\le4R$. All $4R$ labels are distinct as integers
by legality. Thus
$$
   \sum_{m^2<p\le m^6}(4R-\nu_p)\frac{\ln p}p
       \ll R^2m/m^2=o(m),
$$
as each colliding pair contributes at most the log of the
absolute label difference divided by $m^2$. Here and below
the omitted prime contributes negligibly.

Put $Z=\sum_p I_p\ln p$ over these primes. By the Chinese
remainder theorem, the one- and two-prime probabilities are
$\nu_p/p$ and $\nu_p\nu_q/(pq)$ for $p\ne q$, up to uniform
errors $m^{O(1)}/N$. Thus by Mertens
$$
      \mathbb E_r Z=(17+o(1))RB,\qquad
      \operatorname{Var}_r Z=O(B\,\mathbb E_r Z).
$$
As $17\cdot .033>.8\ln2$, with probability $1-o(1)$ the
hit primes have product greater than $N$. The hits then
determine $r$ exactly in its interval. Take $f$ equal to
the conjugate phase of the first mark on this event and
zero elsewhere. This proves the obstruction.

## 8. Sharpness of the longer local range

Assume $\delta<(.8-\gamma)/2$ and put
$\theta_*=.8+\gamma-\delta_2$. Suppose $W=\lfloor\theta m\rfloor$
with $\theta>\theta_*$ fixed. Allow any choice of the
slot interval keeping the marks at positive slots through
the block. Give the residue
modulo $D=2^{\lfloor\delta_2\log_2 X\rfloor}$.
Choose $\varepsilon>0$ with
$\theta>.8+\gamma-\delta_2+4\varepsilon$ and
$2\varepsilon<\theta$. Take the single vector
$\ell_1=1$, $\ell_d=0$ for $d>1$.
Split successful rows by the recorded first slot.

* If $j_1\ge(.8+\gamma+\varepsilon)m$, then on the
  first $\varepsilon m/2$ advances the affine formula
  $2^{s-j_1}V_1(r)$ varies by $o(1)$ over the entire
  interval of rows for that list. Indeed $HN=X^{.8+\gamma+o(1)}$
  and $|\beta_1|\le1$. Its value at the first row
  of the affine extension is known from the list.
* Otherwise on the last $\varepsilon m$ advances
  $j_1-s\le(\delta_2-2\varepsilon)m$ eventually. If this
  case is possible, then $2^{s-j_1}V_1(r)$ is known
  exactly modulo one from the list and residue. In fact
  for two compatible rows the difference is a dyadic
  rational because the two actual $V$ values are integers.
  By the affine formula its 2-adic valuation is at least
  $s-j_1+v_2(D)+3-1000\log_2m>0$, hence it is an integer.

At the indicated advances take the test function to be the
conjugate of the corresponding predicted phase, and zero
on the other records. Thus the advance mean in (2) is bounded
below by a constant times the
block success probability, up to $o(1)$. This contradicts
that assertion on any sample with nonvanishing average
success probability. The obstruction does not use the
hit tables or any extra messages.

### Endpoint at fixed and varying mark densities

For $k\asymp\sqrt m$ and $w\asymp\sqrt m$ the endpoint
$W/m\to\theta_*$ itself is impossible with positive supply
and the universal test. Indeed assume (2) at this length.
For fixed small $\eta>0$ use the preceding argument first on
the largest $j_d$ then the smallest. Then on all but
$o(1)$ of rows in each block, success implies
$$
              |j_d-(.8+\gamma)m|\le\eta m\quad(1\le d\le k).
$$
Upper violations are detected at the first $\eta m/4$
advances and lower ones at the last $\eta m/4$ for
$D=2^{\lfloor\delta_2\log_2 X\rfloor}$.

At each fixed anchor and slot the row probability of
$z=z_0+Hr=a p$ with $a\le2^{2w}$ and $p$ prime is
$O(w/m)$ uniformly. Put $g=(z_0,H)$ and $d=H/g$. Since
$p$ exceeds every prime factor of $H$, $a=g b$ with
$(b,d)=1$. At each $b$ the possible $r$ lie in one
class modulo $b$, giving a progression with $\asymp N/b$
prime candidates at stride $d$ with reduced initial term.
The upper sieve of Many Cofactors §2 gives
$O((N/b)d/(m\varphi(d)))$ primes. Indeed exclude one class
for each prime $\le X^{.0001}$ not dividing $d$ with
support $X^{.005}$, absorbing the $O(X^{.03})$ rounding
cost since $b=X^{o(1)}$.
Sum using
$$
   \sum_{b\le2^{2w},\ (b,d)=1}\frac1b
       \le\prod_{\substack{l\le2^{2w}\\ l\ \mathrm{prime},\ l\nmid d}}
                   (1-1/l)^{-1}\ll w\,\frac{\varphi(d)}d ,
$$
as all prime factors of $d$ are below $2^{2w}$.
Thus the expected number of eligible slots in the window
of width $2\eta m$ is $O(\eta w)$, and success has
probability $O(\eta w/k)+o(1)$ by Markov. Let $\eta\to0$.

Conversely one can approach the endpoint with
$k=m^{1/2-o(1)}$ and full supply, by slow diagonalization.
Choose fixed $\theta\uparrow\theta_*$ in steps, taking
$\epsilon$ and $c_0$ as in §1 at each step, and
$k=\lfloor c_0\sqrt m\rfloor$. For example take
$A=v_*=\lfloor m^{1/4}/B^2\rfloor$ and no extra message.
Make the changes sufficiently slowly that the errors in
(2) and the supply tend to zero, with $k=m^{1/2-o(1)}$.

## 9. Large residue moduli

There is a second sharp range for local hits. For
$.4<\delta<.8$ and $\delta_2\ge\gamma$, the cutoff is
$\theta=.8-\delta$. More precisely, for $.4<\delta<.8$
there can be no uniform (2) for all allowed residues if
$$
        \theta>\max(.8-\delta,\ .8+\gamma-\delta-\delta_2).
$$
Here the slot interval may be chosen arbitrarily as in §8,
and the same successful selection must pass (2) for every
allowed modulus. It suffices to allow $A=v_*=\lceil1001\log_2m\rceil$.
These parameters obey (1), and the obstruction will use
only one nonzero entry per test.

Put $a=.8+\gamma-\delta$ and $b=\gamma+\delta$.
Take $\tau>0$ small with
$$
       20\tau<\min(b-a,\ \theta+\delta_2-a,\
                                \theta+b-.8-\gamma,\ \theta).
$$
Assume that (2) holds on a sequence of blocks with success
probability bounded below. With $D=2^{\lfloor\delta_2\log_2 X\rfloor}$
the two tests of §8 imply that outside $o(1)$ of all rows
the first marked slot on success satisfies
$$
        (\theta+\delta_2-\tau)m\le j_1\le(.8+\gamma+\tau)m .
$$
Consequently throughout at least $\tau m$ advances on
each such row we have
$$
               (a+5\tau)m\le j_1-s\le(b-3\tau)m.               \tag{5}
$$
Indeed both intervals $[j_1-W+1,j_1]$ and
$[(a+5\tau)m,(b-3\tau)m]$ have length greater than
$2\tau m$, and each right endpoint exceeds the other
left endpoint by more than $2\tau m$.

Put $J=\lfloor(b-\tau)m\rfloor$. Choose an odd $D$ in
$$
             [2^J/H,\,2^J/H+X^\tau].
$$
Then $D=X^{\delta-\tau+o(1)}\le X^\delta$. We may ensure
$(D,b_1)=1$ on all but $o(1)$ of the rows in this block
having success. Indeed average over these odd integers.
All prime factors of $b_1$ exceed $m$. Their number
is $O(w/B)$, so for each fixed marked row the failure
probability is $O((w/B)(1/m+X^{-\tau}))=o(1)$.

Use the vector whose only nonzero entry is $\ell_1=u_1$.
For two rows with the same list and the same residue
modulo this $D$ write their difference as $D n$. Then
$b_1\mid n$ if $(D,b_1)=1$, since $b_1$ is prime to $H$.
Hence $u_1\beta_1n$ is integral. For all advances in (5)
the corresponding marked turns agree modulo one up to
$o(1)$. Indeed their difference is
$$
    u_1\beta_1n\,2^{J-(j_1-s)}
       +u_1\beta_1n(HD-2^J)\,2^{-(j_1-s)} .
$$
The first term is integral. The second has absolute value
at most
$$
    m^{1000}(N/D)H X^\tau 2^{-(a+5\tau)m}
                         \le X^{-3\tau+o(1)} .
$$
Take the conjugate of any one compatible turn on the
records with (5) and $(D,b_1)=1$, and zero otherwise.
The advance mean in (2) is bounded below by a positive
constant, a contradiction. This proof does not use
any prime hits or extra messages.

As in §8 the limiting upper endpoint also precludes positive
supply for $k,w\asymp\sqrt m$. Indeed let $W/m$ tend to
the maximum in the display above. For every fixed small
$\eta>0$, the tests with the power of two force all slots
into $[(a-\eta)m,(.8+\gamma+\eta)m]$ outside $o(1)$ of
the rows, since $W/m+\delta_2\ge a-o(1)$. If any marked
slot is in $[(a+\eta)m,(.8+\gamma-\eta)m]$, use the first
such slot in place of $j_1$. Then (5) holds for at least
$\tau m$ advances with $\tau$ sufficiently small in terms
of $\eta$, since $W/m+b\ge .8+\gamma-o(1)$. The same
odd-modulus argument shows that such rows have probability
$o(1)$. Thus success forces all marks into two intervals
of length $2\eta m$ outside $o(1)$ of rows. The last
sieve bound of §8 and $\eta\to0$ finish the proof.

## 10. Extra residue range on arbitrarily long windows

The second range for local hits in §1, with
$\theta<.8+\gamma-\delta_2$, extends to
$$
             \delta<.4-\gamma/4=.36393\ldots
$$
on arbitrarily large intervals of bit lengths
$[m_0,(1+\kappa)m_0]$, with $\kappa>0$ fixed.
These windows work simultaneously for all admissible trials.
The obstructions of §8 still apply, since their proofs did
not use $\delta<(.8-\gamma)/2$.

Here is a useful fact about the primorial
$P_m'=\prod_{2<p\le m/10}p=2^{(\gamma+o(1))m}$.
Fix $0<a<b$ with $2(b-a)<\gamma$. Call $m$ bad if there
are nonzero integers $u,v$ and an integer $L'\ge0$ with
$$
       |u|\le2^{bm-L'},\qquad |v|\le2^{L'-am},\qquad
                    P'_m\mid 2^{L'}u-v.                       \tag{6}
$$
Then for some fixed $\kappa>0$ infinitely many intervals
$[m_0,(1+\kappa)m_0]$ contain no bad bit length.

Indeed fix $\kappa>0$ with
$2(b(1+2\kappa)-a)<\gamma$. For two bad lengths in
$[m,(1+2\kappa)m]$ index the witnesses by $1,2$ with
$L'_1\ge L'_2$. Since the odd $P'_m$ divides the two
primorials it divides
$$
                 2^{L'_1-L'_2}u_1 v_2-u_2v_1 .
$$
The absolute value of the first term is at most
$2^{(b(1+2\kappa)-a)m}$. The second is at most the
square of this bound, since $am\le L'_i\le b(1+2\kappa)m$.
Thus the expression vanishes for large $m$. Consequently
the rational $2^{L'}u/v$ is identical at all nearby bad
lengths. If every sufficiently late interval of the
asserted size contained a bad length, consecutive bad
lengths would have ratio at most $1+2\kappa$ eventually.
This would make the rational constant throughout the
tail, impossible as its absolute value is at least $2^{am}$.

It suffices to handle $\delta\ge(.8-\gamma)/2$. Take
$\tau>0$ so small that
$$
 a=.8-\delta-6\tau>0,\quad b=\gamma+\delta+6\tau,\qquad
 2(b-a)<\gamma,\qquad 8\tau<.8+\gamma-\delta_2-\theta .
$$
Use $2\epsilon<\tau$ and the endpoints $j_-,j_+$ of
the second range in §3. Partition the advances into a
bounded number of consecutive intervals of length at most
$\tau m$. Apply §4 separately on each interval instead of
the two parts used there. It remains to prove the geometric
sum bound of §3 on each interval, with $m$ outside the bad
set (6).

Write $s'$ for the first advance of the interval and
$L'=j_*-s'$. For each nonzero $\alpha$ under consideration
the integer $Z'=2^{L'}R_0\alpha$ is nonzero with
$$
        |Z'|\le2^{(2\tau+2\epsilon+o(1))m}.
$$
This uses $j_*-j_-\le\tau m$ and the interval length.
As before $HN|\alpha|\ge X^\tau$ by the common denominator,
and $HQ\alpha$ is nonintegral by the valuation bound of §3,
which applies unchanged to sums in any part.

Suppose $(N/Q)\|HQ\alpha\|<X^\tau$. Choose the nearest
integer $n$ to $HQ\alpha$. It is nonzero by the last real
lower bound. Put
$$
        u=n R_0,\qquad
        v=2^{L'}u-HQZ'\ne0 .
$$
We have $P'_m\mid 2^{L'}u-v$ since $P'_m\mid H$, and
$$
 \begin{aligned}
      |u|&\le 2HQ|Z'|2^{-L'}\le 2^{bm-L'},\\
      |v|&< 2^{L'}R_0 X^\tau Q/N\le 2^{L'-am}.
 \end{aligned}
$$
Indeed $Q\le X^{\delta+2\epsilon+o(1)}$, so the first
exponent before subtracting $L'$ is at most
$(\gamma+\delta+2\tau+4\epsilon+o(1))m$, and the second
after subtracting $L'$ is at most
$(\delta-.8+\tau+4\epsilon+o(1))m$. This gives (6), a
contradiction. The bounded number of intervals leaves
the moment and message bounds of §4 unchanged.

## 11. Four nearby approximants

In §10 one can take $\delta\le .379$.
We give the stronger primorial lemma that proves this.

Put $\gamma=.1/\ln2$, $w_0=b-a$, and assume
$$
        \gamma<a<b,\quad 0<2w_0<a,\quad 4w_0<3\gamma .
$$
We require a real $\lambda>1$ satisfying
$$
       a\lambda>\frac{b-\gamma}{\lambda}+w_0,\qquad
                      b\lambda-a<\gamma,
$$

$$
  3w_0-2\gamma<
      (1-1/\lambda)\min(b-\gamma,a-w_0).                       \tag{7}
$$
For $a=.8-\delta$, $b=\gamma+\delta$ these conditions hold
throughout $(.8-\gamma)/2<\delta\le .379$ with
$\lambda=1.079$, using $.1442695<\gamma<.1442696$. At the
lower endpoint only the strict requirement $w_0>0$ needs
a small enlargement. Thus we may take $a,b$ with the small
fixed losses as in §10, retaining $8\tau<.8+\gamma-\delta_2-\theta$
and using (7) in place of $2(b-a)<\gamma$.

Use the notation of (6). We show there are
infinitely many intervals $[m_0,(1+\kappa)m_0]$ without
bad lengths for some fixed $\kappa>0$. Suppose otherwise.
At each sufficiently large integer $m$ one can find
a solution of (6) with exponents $a-o(1),b+o(1)$
and the original $P'_m$. Indeed under the negation, take the
first bad length $n\ge m$. Then $n/m\to1$, $P'_m\mid P'_n$,
giving the assertion. A fixed small enlargement of $b$ alone
suffices, since
$L'-an\le L'-am$. Choose this enlargement preserving all
strict inequalities. We may thus assume every large
integer is bad.

Write each rational arising in (6) uniquely as
$2^k x/y$ with coprime odd $x,y$ and $y>0$. For this rational
let
$$
      d_m=P'_m/\gcd(P'_m,2^k x-y),
       \qquad \alpha_m=\log_2(d_m|x|),\quad
                     \beta_m=\log_2(d_m y).
$$
The rational occurs at $m$ exactly when
$$
           k+\alpha_m\le bm,\qquad k-\beta_m\ge am.             \tag{8}
$$
Indeed $k=L'+v_2(u)-v_2(v)\ge am$ and $d_m$ divides the
odd part of $\gcd(u,v)$. Removing powers of two from $v$
only decreases $k+\alpha_m$ relative to $L'+\log_2|u|$,
and removing them from $u$ only increases $k-\beta_m$
relative to $L'-\log_2|v|$. Conversely set
$L'=k$, $u=d_m x$ and $v=d_m y$.

Take the interval $[e,f]$ given by the earliest and latest
appearance of a rational. Both endpoints are finite since
$am\le k\le bm$ on each appearance. At every integer
$m\in[e,f+1]$ the inequalities (8) hold with additive
$o(m)$ slack. In fact
$$
        0\le \log_2(d_j/d_i)\le \gamma(j-i)+o(j)\qquad(i\le j)
$$
uniformly by the prime number theorem. Apply this to the
first inequality at $e$, using $b>\gamma$, and monotonicity
to the second at $f$, paying $o(m)$ from $f$ to $f+1$.

Since these intervals cover every sufficiently large integer,
there is an infinite chain of distinct rationals with strictly
increasing first appearances $e_i$ and strictly increasing
last appearances $f_i$ such that $e_{i+1}\le f_i+1$.
Take one with largest $f$ among $e\le m_0$ for an initial
large $m_0$, and then at every step maximize $f$ among
$e\le f_i+1$. Each choice is over a finite set by the
height bounds, and the next maximum is strictly larger by
the covering hypothesis.

Compare the two consecutive rationals $i,i+1$ at $m=e_{i+1}$.
Both meet (8) up to $o(m)$. Order them by exponents with
$k_1\le k_2$ and denote their $d_m x,d_m y$ by $u_j,v_j$,
and their $\alpha_m,\beta_m$ by $\alpha_j,\beta_j$.
The nonzero determinant
$$
            2^{k_2-k_1} u_2 v_1-u_1 v_2
$$
is divisible by $P'_m$. Its first term has magnitude at
most $2^{w_0m+o(m)}$, so necessarily
$$
                 \alpha_1+\beta_2\ge\gamma m-o(m).
$$
Put $n=e_{i+2}$. At $m$ the previous rational contributes
$$
 \alpha_m+\beta_m\le b e_i+\gamma(m-e_i)-a m+o(m)
$$
by (8) at $e_i$ and the bound for $d_m/d_{e_i}$. The
current rational contributes
$$
                   \alpha_m+\beta_m\le b m-a n+o(n)
$$
by (8) at $m,n$ and monotonicity of $\beta_m$.
In particular $n=O(m)$. The determinant bound now yields
$$
            a n\le (b-\gamma)e_i+w_0m+o(m).
$$
Hence infinitely often $e_{i+2}/e_{i+1}<\lambda$, since
otherwise $e_{i+1}/e_i\ge\lambda$ as well and (7) fails.

For these indices compare rationals $i,i+1,i+2$ all modulo
$P'_m$. For the first two use the same representatives as
before, and for the last use its representatives at $n$.
These also satisfy the congruence modulo $P'_m$ by nesting.
Order all three by increasing $k$. In each determinant
between neighbors in this order, the first term is at most
$$
               2^{(b\lambda-a)m+o(m)}
$$
since $n<\lambda m$. By (7) we again have
$\alpha_1+\beta_2,\alpha_2+\beta_3\ge\gamma m-o(m)$.
Adding and using the bounds for both earlier rationals,
$$
 \begin{aligned}
 2\gamma m-o(m)
      &\le \sum_{j=1}^3(\alpha_j+\beta_j)\\
      &\le w_0m-(b-\gamma)(m-e_i)+(bm-an)+w_0n+o(m)\\
      &= 3w_0m-(b-\gamma)(m-e_i)-(a-w_0)(n-m)+o(m).
 \end{aligned}
$$
Thus $n<\lambda e_i$ eventually by (7). Indeed if
$n\ge\lambda e_i$ then $n-e_i\ge(1-1/\lambda)m$,
contradicting the last inequality.

Finally compare all four rationals $i-1,i,i+1,i+2$ modulo
$P'_{e_i}$. Use their representatives respectively at
$e_i,e_i,m,n$. Since $n<\lambda e_i$, the same determinant
argument in order of increasing $k$ now gives
$$
 \begin{aligned}
  3\gamma e_i-o(e_i)
      &\le \sum_{j=1}^4(\alpha_j+\beta_j)\\
      &\le w_0 e_i+(be_i-am)+(bm-an)+w_0 n+o(e_i)\\
      &=4w_0 e_i+w_0(m-e_i)-(a-w_0)(n-e_i)+o(e_i)\\
      &\le4w_0 e_i+o(e_i).
 \end{aligned}
$$
The two middle contributions use monotonicity up to
the next first appearance as before. This contradicts
$4w_0<3\gamma$ and proves the claim.
