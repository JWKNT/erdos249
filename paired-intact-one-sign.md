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
Section 3 gives a translation test for the variance. Section 4
gives an extension to terminal prime hits.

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
