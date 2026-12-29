# Signed covariance at frequency one with no report

We give a transfer from variance of the original finite reference
to **signed** covariance with the intact remote odd difference.
The comparison includes the option of no conditioning at all.
The omission covariance is negligible. This transfer alone permits
a large covariance even when the gain vanishes.

Use [Odd Covariance §1](paired-intact-odd-covariance.md) at its
original upper cutoff $P=m/10$ with $B=\ln m$, $h=h_+=2q\Pi_+$.
Use the central tapered start $t$, uniform row $N\le r<2N$, and
any uniform family of $\gg m^3/B$ legal step primes $q$ in
$[m^3,2m^3]$. Both references $i=0,1$ are allowed. Write
$$
 \begin{aligned}
 F(t)&=D_{+,\infty}(t),&
 A&=D_{+,L}(t+2rh),&T_i&=D_{+,m}(t+ih),\\
 U&=A-F(t+2rh),&
 U_i^*&=T_i-F(t+ih),&
 \eta_i&=\mathbb E H_{+,i}=\mathbb E\|F(t+2rh)-F(t+ih)\|.
 \end{aligned}
$$
For a report $\mathcal R$ put $Z=e(T_i)$, $M=\mathbb E(Z\mid\mathcal R)$,
$V_{\mathcal R}=\mathbb E(1-|M|^2)$ and
$$
 K_{\mathcal R}(V,W)=\mathbb E(e(V-W)\mid\mathcal R)-
    \mathbb E(e(V)\mid\mathcal R)\overline{\mathbb E(e(W)\mid\mathcal R)}.
$$

**Theorem.** If $\mathcal R$ is any function of $t,q$,
including the empty report, then with $\rho=\exp(-1/(8\ln 2))$,
$$
  \boxed{\begin{aligned}
  \mathbb E\Re K_{\mathcal R}(A,T_i)&\ge
        (\rho-o(1)) V_{\mathcal R}
          -4\pi\eta_i - m^{-1+o(1)},\\
  \mathbb E|K_{\mathcal R}(U,U_i^*)|&\ll (mB)^{-1}.
  \end{aligned}}                                                 \tag{1}
$$
Section 3 gives a translation test for the variance. Sections 4–7
extend the result to terminal prime hits, individual step primes, individual rows and sparse extra disclosures.

## 1. A real Poisson mean to higher precision

For $a(t,q)=\mathbb E_r e(U)$ we have
$$
           \Re a=\rho+o(1)\ \text{uniformly},\qquad
           \mathbb E_q\sup_t|\Im a|\le m^{-1+o(1)}.             \tag{2}
$$
The first statement is [Poisson (1)](paired-poisson.md). To see the second retain the first $K=\lceil10B\rceil$ tail slots and primes $P<\ell\le m^6$, excluding $q$. Use the phase reduction in Poisson (5). With these choices the error in mean chord is at most $m^{-1+o(1)}$, uniformly.

In detail, $Y=X2^{-L}=m^{1+o(1)}$. The excluded step prime costs $O(Y/q)$, the later slots $O(Y2^{-K}(1/(mB)+B/N+1/q))$ and a negligible geometric tail, and the ignored larger primes cost $O(Y(m^{-6}+B/N))$. Linearization costs $O(Y(P^{-2}+B^2/N))$ by the expected sum of products $1/(\ell\ell')$ for distinct simultaneous hits at one input. The bounded coprimality terms cancel in the odd difference. Freezing the size in each column pair gives negligible error $O(YBNh_+/X)$. Thus we have the phase
$$
    \sum_{u,v=0,1}\sum_{j\le K}(-1)^{1+u+v}c_{vj}
       \sum_{\ell}\frac1\ell\,\mathbf1_{\ell\mid t+2rh_++u h_++vG+L+j}
$$
with $c_{vj}=(t+vG)2^{-L-j}F_+(t+vG+L+j)$ independent of $u$.

Replace the row variable by independent uniform residues modulo all these primes, merging coincident hit classes exactly. This costs $O_A(m^{-A})$ for each fixed $A$. Indeed the expected number of hitting primes in the independent model is $O(B)$ by Mertens. Use the bounded-test subset expansion through degree $\lceil B^3\rceil$ in distinct hitting primes as in [Raw Covariance §3](paired-intact-raw-covariance.md). The factorial remainder bound and $\exp(O(B^4))/N$ rounding cost suffice.

At any prime where no $u=0$ label collides with a $u=1$ label, all hit classes for the two $u$'s are matched with opposite phases, hence the local expected unit is real. This includes collisions within one $u$, since both sets of residues are translates with $c_{vj}$ unchanged.

A cross collision requires $\ell\mid 2q\Pi_++v'G+b$ for some $v'=0,\pm1$, $|b|\le K$. Its probability over step primes is $O(BK(1/\ell+m^{-3}))$ by counting integers in progressions and the assumed family size. Ignoring all such primes costs in mean chord, uniformly in $t$ before averaging over $q$,
$$
       \ll BK^2\sum_{P<\ell\le m^6}\frac1\ell
                           \left(\frac1\ell+\frac1{m^3}\right)
                                =m^{-1+o(1)}
$$
after averaging, since each exceptional prime has hit probability $\le4K/\ell$. This proves (2).

## 2. The covariance

Also $\mathbb E|U_i^*|\ll1/(m B)$ by averaging over $t$ in [Disjoint (4)](paired-disjoint.md), using the same argument as Odd Covariance §5 from slot $m+1$, where $X2^{-m}<1$. This immediately bounds the omission covariance. For $Z=e(T_i)$ and $M=\mathbb E(Z\mid\mathcal R)$,
$$
 \mathbb E K_{\mathcal R}(A,T_i)
       =\mathbb E e(A)(\overline Z-\overline M)
       =\mathbb E a(t,q)(1-Z\overline M)
               +O_*(4\pi\mathbb E H_{+,i}+O(1/(mB))),
$$
where $O_*$ denotes an error at most its argument in modulus. Indeed $e(A)$ is $Z e(U)$ up to the complete discrepancy and reference tail, and the report is independent of the row once $t,q$ are given. Since $1-\Re(Z\overline M)\ge0$, (2) bounds the real part below by
$$
       (\rho-o(1))\mathbb E(1-\Re(Z\overline M))
          -4\pi\mathbb E H_{+,i}-m^{-1+o(1)} .
$$
The expectation is exactly $V_\mathcal R$, proving (1).

## 3. Translation test for the reference variance

For any shift $s=s(q)$ let $\epsilon$ bound the total variation
distance between the laws of $(t,q)$ and $(t+s,q)$. Put
$\delta=\Pr(\mathcal R(t+s,q)\ne\mathcal R(t,q))$. Then
$$
   4 V_{\mathcal R}
       \ge \mathbb E|Z(t+s)-Z(t)|^2-4\delta-8\epsilon.           \tag{3}
$$
Indeed discard report changes at cost $4\delta$, subtract the
same conditional mean on both sides and use the squared triangle
inequality. Translation changes the mean squared residual, bounded
by four, by at most $4\epsilon$. Extend conditional means at null
cells by zero. This proof applies to any unit, and the complete
reference may replace $Z$ on the right at cost $O(1/(mB)+\epsilon)$
by §2.

In particular, at $m=10p$ with $p$ prime put $h_-=h/p$ and
$s=2h_-$. The taper gives $\epsilon\ll\sup_q h_-/X$ by
unimodality and its plateau length. If
$\mathbb E|Z(t+s)-Z(t)|^2\gg1/B$ and $\eta_i=o(1/B)$, then
(1) gives signed covariance $\gg1/B$ for **every** report of
$t,q$ with $\delta=o(1/B)$. Examples are no report, $q$ alone,
and $q,t\bmod(\Pi_+/p),\lfloor t/X^{.2}\rfloor$. The last
report changes with probability $O(\sup_q h_-/X^{.2})$.
There is no selection of favorable starts.

## 4. Reporting the terminal hits

Let $\mathcal C$ be any report of $t,q$ containing $q$. Append
to it the complete labeled hit table $\tau$ from §1 over
$P<\ell\le m^6$, $\ell\ne q$, to obtain $\mathcal R$. Then
(1) holds with $V_{\mathcal C}$ on the right. In fact
$$
  \mathbb E|\mathbb E(Z\mid\mathcal R)-\mathbb E(Z\mid\mathcal C)|
                        \ll_D m^{-D}                            \tag{4}
$$
for every fixed $D$. At fixed $t,q$ the law of $\tau$ over rows
is within this total variation error of a law depending only on
$q$, by the mixed differences in §1. In the independent model
$t$ translates all tested residues together at each prime. Test
$Z-\mathbb E(Z\mid\mathcal C)$ against arbitrary bounded functions
of the enlarged report to get (4). Apply the identity in §2.

For $m=10p$ and the last example of §3 there is also
$$
   \mathbb E|K_{\mathcal R}(A,T_i)|
                \ge V_{\mathcal C}-4\pi\eta_i-m^{-1+o(1)} .
$$
Indeed $\mathcal R$ determines the phase model of §1 after
freezing the size factors in the coarse cell and ignoring slots
with a hit at $p$. The latter cost $O(B/p)$ by averaging over
starts. Thus $e(U)$ is known in mean chord up to $m^{-1+o(1)}$.
Replacing $e(A)$ by this reported unit times $Z$ in the
conditional covariance costs $4\pi\eta_i+m^{-1+o(1)}$ in mean
modulus. What remains has modulus $1-|\mathbb E(Z\mid\mathcal R)|^2$,
as required by (4).

## 5. Individual step primes by doubling

Fix **any** legal $q$ and take the same start distribution.
Suppose the report $\mathcal C=\mathcal C(t)$ obeys, for a
permutation $\sigma$ of the report space,
$$
        \Pr(\mathcal C(t+1)\ne\sigma\mathcal C(t))\le\alpha .
$$
This includes keeping any fixed residue of $t$ as well as its
coarse cell, with $\alpha\ll X^{-.2}$ for cells of length $X^{.2}$.
For either $\mathcal R=\mathcal C$ or $\mathcal R=(\mathcal C,\tau)$,
$$
 \mathbb E\Re K_{\mathcal R}(A,T_i)
     \ge (\rho-o(1))V_{\mathcal C}
                  -4\pi\eta_i-O(\alpha+1/(mB)).                 \tag{5}
$$

Here is the extra estimate replacing the imaginary part bound of
§1. With $M_0=\mathbb E(Z\mid\mathcal C)$,
$$
         \mathbb E|1-Z\overline{M_0}|
                 \le 2 V_{\mathcal C}+O(\alpha+1/(mB)).          \tag{6}
$$
Sample $Z,Z'$ independently given $\mathcal C$, and put
$W=Z\overline{Z'}$. Integrality gives
$e(F(t+1))=e(F(t))^2$, so by §2
$\mathbb E|Z(t+1)-Z(t)^2|\ll1/(mB)$. Apply this to both
samples. Since $t+1$ has the same law as $t$ up to $O(1/X)$
in total variation, we get
$$
       \mathbb E|1-W^2|=\mathbb E|1-W|+O(\alpha+1/(mB)).
$$
To justify using conditional copies here, the map from a joint law
of a report and a variable to its law with two independent
conditional copies is Lipschitz in total variation with constant
at most five. Indeed the report marginal costs at most the
original distance, and the conditional law of each copy, averaged
with the first report marginal, costs at most twice that distance
by inserting the second report marginal. Apply this to the shifted
variable with reports $\sigma\mathcal C(t)$ and $\mathcal C(t+1)$,
then compare to the original law. A permutation does not change
the conditioning partition.

Now $|1-W^2|\ge2|1-W|-|1-W|^2$, while
$\mathbb E|1-W|^2=2 V_{\mathcal C}$. Conditional Jensen gives
(6). Thus in §2 the basic uniform $a=\rho+o(1)$ from Poisson
suffices, because the error is multiplied by the left side of
(6). This proves (5), also with the added table by (4).

## 6. Individual remote rows

Keep $q,\mathcal C,\alpha$ as in §5. Set
$J=\lceil\exp(B^3)\rceil$ and assume
$$
     \sup_{|u|\le J}\Pr(\mathcal C(t+2uh)\ne\mathcal C(t))
                  \le\beta .
$$
For example, keeping $t$ modulo any divisor of $2h$ and its
coarse cell costs $\beta\ll Jh/X^{.2}$. For **every** prescribed
$r_0\in[N,2N)$, use only this row for $A,U,\tau$ and the
covariance, retaining the original all-row discrepancy $\eta_i$
on the right. Then
$$
 \boxed{\mathbb E\Re K_{\mathcal R}(A,T_i)
     \ge (\rho-o(1))V_{\mathcal C}
       -(32\pi+o(1))\eta_i-O(\alpha+\beta+1/(mB))}               \tag{7}
$$
for either report in §5. The omission bound in (1) still holds by
§2. The same estimates hold if we give $r$ itself in addition to
the indicated fields and average over any row law independent of
$t$.

First, by overlap as in [Odd Covariance §6](paired-intact-odd-covariance.md),
for $|u|<N$,
$$
  \mathbb E_t\|F(t+2uh)-F(t)\|
             \le\frac{2\eta_i}{1-|u|/N}+O(Nh/X).
$$
Compare the two rows $r,r+u$ to the common reference, average over
their overlap and translate the start back. In particular, some
$r'$ within $N/2$ of $r_0$ has mean discrepancy at most $2\eta_i$,
since the range contains at least half the rows. Comparing $r_0$
to $r'$ gives discrepancy at most $6\eta_i+O(Nh/X)$ for $r_0$.
For $|u|\le J$ we also have
$$
      \mathbb E_t|Z(t+2uh)-Z(t)|
               \le (4\pi+o(1))\eta_i+O(1/(mB))                 \tag{8}
$$
by §2 and $Nh/X=X^{-.2+.1/\ln 2+o(1)}$.

Use $\mathcal C$ first. Replacing $e(A)$ by $Z e(U)$ as in §2
costs at most $24\pi\eta_i+O(1/(mB))$. In the resulting expression
$$
     \mathbb E_t e(U(t,r_0))(1-Z(t)\overline{M_0(t)})
$$
translate $t$ by $2uh$, keeping $Z,M_0$ unshifted at cost
$(4\pi+o(1))\eta_i+O(\beta+1/(mB))$ by (8). Now $U$ is evaluated
at row $r_0+u$. Average over $J$ consecutive $u$ with $|u|\le J$
keeping $r_0+u\in[N,2N)$. Poisson (1) on this short interval
and (6) prove (7) with $28\pi$.

For the appended table, test $Z-M_0$ against an arbitrary
unit-bounded function of $\mathcal C,\tau$ and repeat the same
translation. Leave $Z,M_0,\mathcal C$ unshifted with the same
cost from (8). The translated table is evaluated at $r_0+u$.
Its $u$-average law is still within $o(1/(mB))$ in total variation
of a law independent of $t$. In the mixed differences in §1 take
degree $\lceil B^{3/2}\rceil$, so the factorial remainder is
$\ll (O(B)/B^{3/2})^{B^{3/2}}$, and $J$ absorbs the
$\exp(O(B^{5/2}))$ CRT terms. This makes the averaged test
negligible by conditioning on $\mathcal C$. The additional cost in
(7) is therefore $(4\pi+o(1))\eta_i+O(\beta+1/(mB))$, as in (4).

## 7. Giving every row and arbitrary extra information on selected rows

At $m=10p$ with $p$ prime, use the last report of §3
at fixed $q$, namely $\mathcal C=(t\bmod(\Pi_+/p),\lfloor
t/X^{.2}\rfloor)$. Put $V=V_{\mathcal C}$. Give $\mathcal C$,
the entire row $r$ and the table $\tau$ of §4. In
addition, choose any event $\mathcal L$ with
$$
             \sup_t\Pr_r(\mathcal L\mid t)\le\theta
$$
and give its indicator and, upon occurrence, any further
information desired including the full start $t$. Call this
report $\mathcal R$. The event can depend arbitrarily on all the
phases, and $r$ now has its usual uniform law.

Uniformly for every legal $q$,
$$
 \boxed{\begin{aligned}
 \mathbb E\Re K_{\mathcal R}(A,T_i)
       &\ge (\rho-2\theta-o(1))V-(16\pi+o(1))\eta_i-m^{-1+o(1)},\\
 \mathbb E|K_{\mathcal R}(A,T_i)|
       &\ge (1-2\theta)V-(20\pi+o(1))\eta_i-m^{-1+o(1)} .
 \end{aligned}}                                                 \tag{9}
$$
The omission covariance is $O(1/(mB))$ in mean modulus by §2.

Consequently (7) of [Entry Shift](paired-intact-entry-shift.md)
holds for the enlarged report for $\theta\le .04$, **without**
losing the further $\epsilon/2$ proportion of step primes. In fact
there $V\ge (1-\epsilon)\delta/2-o(\delta)$ by (3) and the
translation estimate on $T_i$, while
$\eta_i\le\epsilon\delta/200$. With $\epsilon\le .1$,
$(\rho-.08)\cdot.45-20\pi\cdot.1/200>.308$.

### Proof

Give successively $\mathcal C$, then
$\mathcal C_1=(\mathcal C,r,\tau)$, then $\mathcal R$,
writing $M_0,M_1,M_2$ for the successive conditional means of
$Z$. By the table argument at the end of §6 averaged over rows,
$$
 d:=\mathbb E|M_1-M_0|\le(4\pi+o(1))\eta_i+O(1/(mB)).
$$
In particular $\mathbb E|M_1-M_0|^2\le2d$.

Consider the cost in variance of the last disclosure. Use two
independent copies $(Z,\mathcal L)$, $(Z',\mathcal L')$ under the
law given $\mathcal C_1$. The residual variance when everything is
given on $\mathcal L$ is the conditional mean
$$
 \frac{\mathbb E(\mathbf1_{\mathcal L^c}\mathbf1_{(\mathcal L')^c}
                 |Z-Z'|^2\mid\mathcal C_1)}
      {2\Pr(\mathcal L^c\mid\mathcal C_1)}
$$
with $0/0=0$. Bound the denominator by two. The loss from the old
variance is therefore at most
$\mathbb E(\mathbf1_{\mathcal L}|Z-Z'|^2\mid\mathcal C_1)$.
Averaging out the second copy and then the first gives
$$
 \begin{aligned}
 \mathbb E|M_2-M_1|^2
    &\le 2\mathbb E\mathbf1_{\mathcal L}(1-\Re Z\overline{M_1})\\
    &\le 2\mathbb E\mathbf1_{\mathcal L}(1-\Re Z\overline{M_0})+2d\\
    &\le 2\theta V+2d .
 \end{aligned}
$$
Here $1-\Re Z\overline{M_0}$ is nonnegative and depends only on
$t$. By orthogonality $\mathbb E|M_2-M_0|^2\le2\theta V+4d$.

Take the $\mathcal C_1$-measurable unit $W$ approximating $e(U)$
from §4, with $\mathbb E|W-e(U)|\le m^{-1+o(1)}$.
Replacing $e(A)$ by $ZW$ costs $4\pi\eta_i+m^{-1+o(1)}$ in
mean conditional covariance modulus. The replacement gives
$W(1-|M_2|^2)$, so the absolute bound follows from
$\mathbb E(1-|M_2|^2)=V-\mathbb E|M_2-M_0|^2$.

For the signed bound use
$$
 \mathbb E W(1-|M_2|^2)
     =\mathbb E W(1-Z\overline{M_0})
         -\mathbb E W Z(\overline{M_2}-\overline{M_0}).
$$
The first term is $\rho V+o(V)+m^{-1+o(1)}$ in the sense
of an additive error bounded by $o(1)V+m^{-1+o(1)}$, by
the row mean in Poisson and (6). In the second term write
$M_2-M_0=(M_2-M_1)+(M_1-M_0)$. The latter difference costs at
most $d$. Since $W$ is $\mathcal C_1$-measurable the former
term equals $\mathbb E W |M_2-M_1|^2$ by iterated conditioning,
at cost $\le2\theta V+2d$. This proves (9).

### Giving the literal list near the square root

We may take $\mathcal L$ to be the presence of **any** literal
summand in the four remote columns through $L$ with index in
$$
       [D,D(1+cB/m)],\qquad D=\sqrt X\exp(-B^4)
$$
for fixed $0<c\le .017$. The full list is then available
without the $t$ disclosure off $\mathcal L$. Indeed, uniformly
in each $t$, the first moment of the number of these hits equals
$4ce^{-\gamma_E}+o(1)<.04$. To verify the extension of
[Literal Rows §§2–3](paired-intact-literal-rows.md)
to this band, only the one-label count is needed. In their
notation at one label $n=t+b+j+2rh$, put
$H=2h$, $A=\prod_{\ell\mid H}\ell^{v_\ell(n)}$,
$g=(n,H)$ and $u=v_q(n)$. As there, $A/g\le\exp(m/\sqrt B)$
outside a negligible tail even counting all hits, and the
number of exact $A$ prescriptions and their inclusion-exclusion
terms is $X^{o(1)}$. Given $A$, the candidate divisors have form
$d=Aq^{e-u}v$ with $0\le e\le u$, $(v,H)=1$. The lower band
endpoint for $v$ is $\ge X^{.5-.1/\ln 2-o(1)}$. Thus the
reciprocal $v$ sum for each $e$ equals
$(ce^{-\gamma_E}+o(1))/m$ by inclusion-exclusion and Mertens,
uniformly. The extra divisibility by $v$ is independent in the
CRT main term, and summing all errors costs $D X^{o(1)}/N$ per
label since a single mark is used. Finally $u$ has bounded mean
and can be positive at at most one slot per column. Summing over
the $4L$ labels proves the assertion.
