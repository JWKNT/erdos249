# Complete low words at one proper-divisor input

At any positive fixed fraction of the bit length through
one quarter, we may disclose **the entire lower half**
of the row and totient words up to that position.
For every odd numerator including one, the conditional
mean of the actual proper-divisor harmonic at this position
still tends to zero in mean absolute value.
Section 10 gives an adaptive version for scattered
higher bits. Section 11 raises the endpoint to
$.8G+(1-G)(869/3430)$ in the notation below.
We keep the original odd pairing. The
dependence between full inputs remains open.

## 1. Statement

Use [Odd Numerators §1](paired-intact-odd-numerators.md#1-statement),
including either stride. Thus for integer $X$ write
$$
 \begin{gathered}
     m=\lfloor\log_2 X\rfloor+1,\quad N=\lfloor X^{.8}\rfloor,\quad
     P=m/10,\qquad \Pi=\prod_{q\le P}q,\\
     d_0=4p_*\Pi\ \text{or}\ 4\Pi,\qquad h=.1/\ln 2,
                          \qquad d_0=X^{h+o(1)}.
 \end{gathered}
$$
Here $q$ ranges over primes and $p_*$ is a prime between
$m^3$ and $2m^3$. Use any $N$ consecutive rows $r$, with
uniform probability, for which $z=z_*+d_0r\in[X,5X]$
throughout. Define
$$
 \begin{gathered}
   g=(z_*,d_0),\quad G=\log_X g,\quad a=1-G,\quad
           H=d_0/g,\quad W=z/g=x+Hr,\quad x=z_*/g,\\
   \tau=d_0N/X,\quad C=g\prod_{q\le P,\ q\mid g}(1-1/q),
   \quad \chi_P(g)=\mathbf1_{(g,\Pi)=1},\qquad \nu=v_2.
 \end{gathered}
$$
Use the true sum
$$
   V(z)=\sum_{\substack{1<d<z,\ d\mid z\\(z/d,\Pi)=1}}
      \varphi(d)=CW-\varphi(gW)-\chi_P(g).
$$
We have $\nu(C),\nu(\varphi(g))=o(m)$ and $\nu(H)\le3$
by [Twisted Slots §2](paired-intact-twisted-slots.md#2-selection-and-reduction-to-a-power-saving).
Write $e(t)=\exp(2\pi i t)$.

**Theorem.** Fix $0<\zeta<.04$. Take
$$
     \zeta m\le j\le (.25+.55G)m,\qquad 0\le k\le j/2+o(m),
     \quad Q=2^j,\qquad K=2^k,\qquad
     R_k=(r\bmod K,\varphi(z)\bmod K).
$$
This includes the entire low $k$-bit word of $V(z)$ since
$V(z)+\varphi(z)=CW-\chi_P(g)$ is integral affine.
For every $\eta>0$ there is $\sigma=\sigma(\zeta,\eta)>0$
and a common set $\mathcal S$ of rows of mass at least
$1-\eta$, with
$$
 \left|\mathbb E_r \mathbf1_{\mathcal S}\mathbf1_I(r)
      F(R_k)e\left(\frac{lV(z)+b r}{Q}+\theta r\right)\right|
                      \ll_{\zeta,\eta} X^{-\sigma} .           \tag{1}
$$
Here $|F|\le1$ is arbitrary, $l$ odd, $b$ integral with
$\nu(lCH+b)=o(m)$, $I$ a row interval and $\theta$ rational
of denominator $\le X^\sigma$. All little-oh rates may be
prescribed. The bound is uniform in these choices.

With $\mathcal R$ the affine valuation record of
[Odd Numerators §11](paired-intact-odd-numerators.md#11-records-and-adaptive-binary-observations),
on **all** rows we therefore have
$$
  \mathbb E_{\mathcal R,R_k}
     \left|\mathbb E_r\left[
           e\left(\frac{lV(z)+br}Q\right)
                       \mid\mathcal R,R_k\right]\right|=o(1)
$$
by §10. In particular $b=0$ is allowed.

## 2. Selection and three ranges

Fix $0<\lambda<10^{-11}$ sufficiently small for the
tolerance $\eta$. Fix $\delta>0$ sufficiently small
relative to $\lambda,\zeta$. Write $W=cp$ with
$p=P^+(W)$ the largest prime factor, and set
$$
         P_* = .2-G+\tfrac12(.25+.55G)=.325-.725G .
$$
Discard prime divisors of $W$ whose exponent in base
$X$ lies within $10^5\lambda$ of $P_*$ or any of
$.1a,.15a,.2a,.225a$. The cost is $O(\lambda)+o(1)$
by summing $1/p+1/N$ over each band. Use the ranges

* $p<X^{P_*}$, treated in §§3 and 6–9.
* $p>X^{P_*}$ and $c\ge X^{.2-G+10\delta}$, treated in §4.
* $p>X^{P_*}$ and $c<X^{.2-G+10\delta}$, treated in §5.

On the last two ranges require the marks and valuation
bounds of Twisted Slots §2 with $\epsilon=\delta^3$ and
$\gamma=\epsilon^4$, and its small part cap and simplicity
conditions. Omit the other prime band exclusions there.
Thus $c$ has simple primes $q,q_0$ in the respective
intervals $[X^{\epsilon^2},X^\epsilon]$ and
$[X^{\gamma^2},X^{\gamma/3}]$. The cost can be made
arbitrarily small, since $p$ is larger than these marks.
All remaining prime band exclusions here are on divisors of
$c$ or on $p$ itself, so the latter's restrictions at fixed
$c$ use only $O(1)$ intervals.

## 3. Two Fourier coordinates

We first record a weighted Fourier estimate. Here all
weights have absolute value at most one.
For a matrix $e(u x y/2^d)$ on residues modulo $2^d$,
$u$ odd, multiplying entries by any bounded function of
$x\bmod 2^t,y\bmod 2^t$, $t\le d$, gives operator norm
at most
$$
                      2^{(d+(2t-d)_+)/2}.                     \tag{2}
$$
Indeed restrict output to a fixed low class. Input classes
distinct modulo $2^{\min(t,d-t)}$ then have orthogonal
images, by the geometric sum in $x$. Use Cauchy on the
$2^{(2t-d)_+}$ finer classes within each group, square and
sum over output classes. Ordinary Fourier orthogonality on
each separate input class gives (2). This argument works
on a product of coordinates with the product of the bounds,
allowing a joint weight on all low residues.

### Application to two factors

On a product $W=A U$ with $(A,gU)=1$, split the factors
into dyadic ranges $A\asymp A_0$, $U\asymp U_0$ and
cells of unit class modulo $H$ and log width $\tau$.
Each cell has boundedly many compatible partners by
$AU\equiv x\bmod H$ and the physical product window.
The exact product interval separates by cyclic Fourier
expansion in $A$ at cost $O(m)$, with coefficients
depending on $U$ bounded by $O(1/(1+|t|))$ at signed
frequency $t$, as in [Four Factors §6](paired-intact-halasz.md).
A rational row twist of denominator $d$ costs at most
$d^2$ by refining residues modulo $Hd$.

Write $H=2^v H_o$ with $H_o$ odd.
On each compatible cell pair $AU\equiv x\bmod H$.
Up to constant factors, including the odd-denominator phase,
the kernel on $(A,\varphi(A))$ and $(U,\varphi(gU))$
is
$$
 e\left(\frac{\overline{H_o}(l CH+b) A U}{2^v Q}
             - \frac{l\varphi(A)\varphi(gU)}{Q}\right).
$$
Here and below the inverse of $H_o$ is dyadic. Reduce the
first denominator by the factor $2^{\nu(lCH+b)}=X^{o(1)}$.
The low residues of all four arguments modulo $2^{k+3}$
determine $R_k$ on the given product class since $v\le3$.
Thus (2) gives norm $\ll Q X^{o(1)}$, also after lifting
the first coordinate to $2^v Q$, which costs only the
removed factor. Refining the integer coordinate in the
cell collision counts can only decrease them. The
same argument holds interchanging $A,U$ with $g$ then
included on the other side.

Let $E_A,E_U$ count within-cell ordered coincidences
on the labels $(A,\varphi(A))$, $(U,\varphi(gU))$
modulo $Q$ on the respective sides, summed over cells.
They bound the squared Euclidean norms of the pushed
weights summed over cells. Thus by (2) and Cauchy over
compatible cells the squared normalized contribution
before the rational twist is at most
$$
   X^{o(1)}Q^2 E_A E_U/N^2,\qquad N\asymp \tau A_0 U_0/H .
                                                               \tag{3}
$$
We may use $E_A\ll A_0(1+\tau A_0/(HQ))$ by the
integer coordinate alone.

When applied to the ordinary rank cases of §6 below,
we have $\min(A_0,U_0)\gg X^{3\lambda}HQ/\tau$.
There the ordinary rank estimate of
[Odd Numerators §12](paired-intact-odd-numerators.md#12-including-the-smooth-inputs)
gives $E_U\ll X^{-c}\tau U_0^2/(HQ)$ with fixed $c>0$
using a tiny mark in $U$. This saves a power in (3).
Its conditions are precisely the stated length margin
and the selections in §6, with the small exponent there
chosen sufficiently small relative to $\lambda,\zeta$.
Use $a_0/m\le.034\epsilon^2$ in the shifts as in
[Quarter Extension §6](paired-intact-quarter-extension.md#6-returning-to-the-physical-rows)
since $j/m<.33$. All shifts still have length at most
$X^{.19\epsilon^2}$.

## 4. A prime with progression length exceeding the low period

On the middle range allow **any** real $\beta=b/Q+\theta$,
even without the valuation restriction on $b$. Apply
[Twisted Slots §§3–5](paired-intact-twisted-slots.md)
as follows. Suppose we have normalized magnitude
$X^{-o(1)}$ along some sequence. Select dyadic scales
$p\asymp P_1$, $c\asymp A$ retaining this property.
Write
$$
 T=P_1\tau/H\asymp N/A,\qquad
 F_n=lH(Cn-\varphi(gn))/Q+\beta n .
$$
Then $T/K\gg X^{90\delta}$, since
$\log_X P_1\ge P_*+10^5\lambda-o(1)$ and
$.2-G+\log_X K\le P_*+o(1)$.
Also $A\tau/H\gg X^{10\delta}$.

In one cell of $c$ modulo $H$ and log width $\tau$
the progression for $p$ has one fixed unit class
modulo $H$. Write $p=p_0+Hv$. For each $c$ the
extra weight $F(R_k)$ is a bounded function of
$v\bmod K$, because $r=(cp-x)/H$ and the totient
equals $(p-1)\varphi(gc)$.
Cauchy in $p$ and enlargement to all integers on
the progression therefore give (5) of Twisted
Slots with its geometric bound replaced by
$$
           O\big(\min(T,K/\|K(F_c-F_{c'})\|)\big).
$$
Indeed after expansion of the square use each class
of $v\bmod K$ separately on the interval intersection.
Thus the same Cauchy and center selection there give
$AX^{-o(1)}$ cofactors with
$$
      \|K F_c-\xi_{\rm cell}\|\le(KA/N)X^{o(1)} .
$$

Use the prime removal lemma of Twisted Slots §4
on this statement. Its scale $B$ now has tolerance
$(KB/N)X^{o(1)}$, still power small, and its function
is $K F_n$. Its proof applies verbatim, since
$$
               F_{qn}=qF_n+lH\varphi(gn)/Q
$$
for each simple mark at $q$, and the first inequality
in (8) there divides the tolerance by the dyadic mark
size. Thus after removal the tolerance has the same
form at the smaller scale and with an additional common
positive integral multiplier $X^{o(1)}$.

Begin at $B=A$. While $B>X^{.55a-10\delta}$, remove
a prime above $X^\epsilon$ after fixing its dyadic scale.
If any removal is necessary then $p\ll X^{.45a+10\delta}$
by the initial product size. Thus while the inequality
holds there are at least two primes above $X^\epsilon$
in each current cofactor, by the small part cap. Remove
the smaller of two, so each new scale is $\gg\sqrt B$,
in particular $\gg X^{.2-G+2\delta}$.
There are boundedly many removals. Now remove the
reserved $q$ of §2 in all cases. At the resulting
scale $U$ the progression length $L=U\tau/H$ exceeds
$X^\delta$, even if the reserved prime was the only
one removed. The second inequality in (8) there gives
$UL X^{-o(1)}$ pairs $n,n'\asymp U$ of quotients
in common cells with
$$
 \left\|\frac{d l H K(\varphi(gn)-\varphi(gn'))}Q\right\|
     \le \frac{K X^{.55a-10\delta}}N X^{o(1)},\qquad
                    1\le d=X^{o(1)} .
$$
Since $Q X^{.55a-10\delta}/N\ll X^{-10\delta}$ this
is exact divisibility. Thus
$\varphi(gn)/\varphi(g)\equiv\varphi(gn')/\varphi(g)$
modulo a power of two at least $X^{\zeta/3}$,
using $l$ odd, $j-k\ge j/2-o(m)$,
$\nu(\varphi(g))=o(m)$ and $\nu(H)\le3$.
The Short denominators argument of Twisted Slots §5
contradicts this many pairs using the remaining mark
$q_0$ and $L>X^\delta$, taking its test exponent
sufficiently small below $\zeta/3$. This proves (1)
in this range.

## 5. A giant prime

Here $p\gg X^{.8-10\delta}$ and for fixed $c$ its
extra restrictions are intervals. Put
$$
    L_c=l H (Cc-\varphi(gc))+b c,\qquad
    T_c=N/c,\qquad Y_c=X/(gc).
$$
We may assume $\nu(L_c)<\delta m/100$. Indeed
write $c=q n$ using the simple mark $q$ of §2.
Then
$$
           L_{qn}=q L_n + l H\varphi(gn),\qquad
                           \nu(lH\varphi(gn))=o(m).
$$
For fixed $n$ at most one such $q$ has
$\nu(L_{qn})\ge\delta m/100$: any solution forces
$\nu(L_n)=o(m)$ and all solutions lie in one class
modulo $2^{\lfloor \delta m/100\rfloor-o(m)}>X^\epsilon$.
For $c\asymp A$ and $q\asymp R$ there are
$O(A/R)$ such cofactors, each with $O(N/A)$ rows.
Summing this cost over dyads saves a fixed power of
$X$ even before cancellation. This exclusion depends
on $l,b$ and is charged directly, without changing
the common selection.

At fixed $c$, write $p\equiv x/c\bmod H$. The phase
in (1) as a function of $p$ is, up to a constant,
$$
                \frac{L_c p}{H Q}+\frac{\theta c p}H.
$$
The odd-denominator part of the first term is constant
on the progression, leaving
$\overline{H_o}L_c p/(2^v Q)$ for $v=\nu(H)$.
The weight $F(R_k)$ is a bounded function of $p\bmod
2^{k+v}$ on this progression, by the same identity as
in §4. Define all these weights by their indicated
formulas on composite arguments too.

Use the Vaughan decomposition of Twisted Slots §6 with
$U_0=\lfloor X^{.2+\delta}/g\rfloor$. The coefficients
are bounded by powers of $m$, and the prime powers cost
$O(\sqrt{Y_c}m^2)$, saving a power against
$T_c\gg X^{.6-10\delta}$. We estimate the two types,
taking $d=\operatorname{den}(\theta)\le X^\sigma$ for
sufficiently small $\sigma$.

* In Type I for $w\le U_0^2$ joined to the free factor
  $y$ with $p=w y$, first take $w\le U_0$. The interval
  for $y$ in its class modulo $H$ has length in progression
  indices $O(T_c/w)$, with
  $T_c/w\gg X^{.4+2G-11\delta}$. Unless $(w,H)=1$
  there is no term. The phase in the progression index
  has slope $L_c w/Q+\theta c w$, and the weight has
  period dividing $K$ in that index. For
  $\nu(w)\ge \delta m/100$ charge $O(T_c/w)$ times
  powers of $m$, which sums to a power saving.
  Otherwise $Q\nmid L_c w K d$, for $\sigma,\delta$
  small relative to $\zeta$. Split into $Kd$ classes.
  On each the geometric sum has magnitude $O(Q/K)$
  since the remaining nonintegral slope has denominator
  dividing $Q/K$. Thus the cost per $w$ is $O(d Q)$,
  with polynomial logarithm losses by partial summation.
  This saves a fixed power against $T_c/w$.

* Use the same bilinear argument for Type I with $w>U_0$
  and Type II. In either case write $p=uv'$ with factors
  in dyadic ranges $A_1,A_2\gg U_0$, $A_1 A_2\asymp Y_c$,
  so that
  $$
      T_i=\tau A_i/H\gg X^\delta,\qquad
             T_1T_2\gg X^{.4+2G-10\delta}.
  $$
  Indeed in Type I the free variable is at least a constant
  times $Y_c/U_0^2$. Partition each factor by unit class
  modulo $H$ and log width $\tau$ as in §3. There are
  $O(H/\tau)$ compatible cell pairs, and the exact product
  interval separates with $O(m)$ cost as there. The
  reciprocal logarithm separates as in Twisted Slots §6.
  Refine both residue classes modulo $Hd$, at cost
  at most $d^2$, to make the rational twist constant.

  On such a pair use integer coordinates $u,v'$ modulo
  $2^v Q$, with kernel
  $$
       e\left(\frac{\overline{H_o}L_c u v'}{2^v Q}\right)
               f(u\bmod2^{k+v},v'\bmod2^{k+v})
  $$
  for some $|f|\le1$. By (2), after reduction of the
  denominator and lifting back, its norm is at most
  $Q^{1/2} X^{\delta/100+o(1)}$. Each residue has
  $O(1+T_i/Q)$ preimages among the factor's integers
  in its original cell since $\nu(H)=v$. Thus the squared
  bound per pair, divided by $(T_1T_2)^2$, before the
  refinement cost, is at most
  $$
    \ll X^{\delta/50+o(1)}
        \left(\frac{Q}{T_1 T_2}+
                          \frac1{T_1}+\frac1{T_2}+\frac1Q\right).
  $$
  This saves a power even after paying $d^4$ in the
  square. Finally $(H/\tau)T_1T_2\asymp T_c$.

Summing over $c$ costs at most $O(m N)$ before the
power savings. This proves (1).

## 6. Partition below the large prime threshold

Use the scaled exponents of [Quarter Extension](paired-intact-quarter-extension.md)
§6. Thus $X_1=X^a$, $J'=(j/m-.8G)/a\le J=.25$,
$$
         Q=X^{.8G}X_1^{J'+o(1)},\qquad
              HQ/\tau=X_1^{.2+J'+o(1)}.
$$

It remains to treat $p<X^{P_*}$.
Use the color, simplicity, tiny mark and valuation
conditions of Quarter Extension §6, with its small
part through $X^\epsilon$ (choosing a separate
sufficiently small $\epsilon$) capped at $X_1^\lambda$.
These selections work as before since every prime
is below $X^{.325}$. More explicitly take $\epsilon$
sufficiently small relative to $\lambda,\zeta,\eta$.
Require a simple prime factor in $[X^{\epsilon^2},X^\epsilon]$,
simplicity above $X^{\epsilon^2}/2$ and distinct colors for
all primes above $X^\epsilon$. Also impose
$$
    \omega(W),\quad \nu(W),\quad
                          \max_{q\mid W,\ q\text{ prime}}\nu(q-1)
                                     \le(\ln m)^2.
$$
With sufficiently many colors the losses meet the
tolerance by the first and second moments and coloring
argument in Quarter Extension §6. These tests separate
at fixed pattern when the small part stays together,
with coprimality automatic between opposite factors.
All selections are independent of $j,k,l,b,F,I,\theta$.

All exponents in this partition and in §§7–8 are
in base $X_1$. Use sufficiently fine
bins above $X^\epsilon$ so the total lower-endpoint
error on any subproduct is below $\lambda$. Use colors
to break ties. Call primes above exponent $.1$ large,
and others above $X^\epsilon$ medium.

Start a product with the two largest large primes
in bin order, or all large primes if fewer than two.
Append all medium primes in order, then the remaining
large primes in **increasing** bin order. Stop at
the first crossing by lower endpoints of
$$
              \alpha=.45+10\lambda,\qquad
              \beta=.55-10\lambda ,
$$
where $\alpha$ is the target and $\beta$ the maximum
for ordinary rank. Crossing is possible by the small
part cap. If the initial product exceeds $\beta$
in lower-endpoint sum, set this case aside for §9.
This can only happen with two initial large primes.
A medium crossing always has
sum below $\beta$ by the band around $.1$.
In every crossing through $\beta$ apply §3 with
the new margin $\gg X_1^{9\lambda}$ above $HQ/\tau$,
using the shift parameter $a_0/m\le .034\epsilon^2$
of Quarter Extension §6 since $j/m<.33$.

Otherwise let $A$ be the product before the last
appending, and let the remaining large primes be
$p_1,\ldots,p_n$ in increasing bin order with
$p_1$ the prime which would be appended. Thus
$$
      W=A U,\quad U=p_1\cdots p_n b_0,\quad b_0\le X_1^\lambda .
$$
Take dyadic scales $A_0=X_1^z,P_i=X_1^{\pi_i}$
and $U_0$ as in Quarter Extension §6. In §§6–9
the local variable $z$ denotes a size exponent.
We have
$$
 \begin{gathered}
    z\le .45+12\lambda,\quad z+\pi_1\ge.55-11\lambda,\qquad
    1-2\lambda\le z+\sum_i\pi_i\le1+o(1),\\
    .1+99000\lambda\le\pi_1,\quad
    \pi_1-2\lambda\le\pi_i\le z/2+2\lambda ,
 \end{gathered}                                               \tag{4}
$$
using the two initial large primes to bound every
remaining exponent. Thus $n\ge3$, since $n\le2$
would give total exponent below $.91$.

In fact
$$
 z>.4+10000\lambda,\qquad \pi_i<.225-99000\lambda .
                                                               \tag{5}
$$
The upper bound follows at once from (4) and the
band at $.225$. For $n=3$, if $z\le.4+10000\lambda$
then all $\pi_i<.2-99000\lambda$ by the band at $.2$,
contrary to (4). For $n\ge4$ the sum and order imply
$\pi_1\le (1-z)/4+3\lambda$. Combining with the lower
bound on $z+\pi_1$ yields $z\ge.4-20\lambda$. Thus
$\pi_1<.15-99000\lambda$ by the excluded band at $.15$,
proving (5) in this case as well.

If $z>.2+J'+5\lambda$ apply ordinary rank to this $A$,
since $U$ is larger. Otherwise put
$$
                M_*=(z-.4)/2,\qquad z\le.2+J'+5\lambda.
$$
Apply Quarter Extension §7 on the integer and totient
labels using (2) on the refined first coordinate as in
§3. The resulting squared bound before the rational
twist is
$$
       X_1^{o(1)}
           (1+HQ/(\tau A_0))\frac{HQ}{\tau}\frac{E_U}{U_0^2}
                                                               \tag{6}
$$
where $E_U$ counts within-cell pairs on the two labels
as in §3. As in Quarter Extension (13) we may replace
the cell condition by $|\ln(U/U')|\ll \tau$ and equality
of residue modulo $H_o Q$, keeping also
$\varphi(gU)\equiv\varphi(gU')\bmod Q$.
Use all $n$ marks in the positive collision count there.
In particular split by the valuations of $U,\varphi(gU)$
and $b_i=\nu(p_i-1)$, all $o(m)$, before enlarging
the marked factors to integers and keeping the formal
labels. Use the same normalized sums for $i\ge1$,
$$
     Z_i=P_i^{-1}\sum_{p_i}\chi_o(p_i)e(t\ln p_i)
                 \chi_1(p_i)\chi_2((p_i-1)/2^{b_i}),
$$
with $p_i$ in its dyad of prescribed valuation $b_i$ on
$p_i-1$. Here $\chi_o,\chi_1,\chi_2$ range over characters
modulo $H_o,2^{j-\nu(U)},2^{j-\nu(\varphi(gU))}$
respectively, and $Z_0$ is the bounded cofactor sum of
Quarter Extension §7. Thus $E_U/U_0^2$ is bounded by
$$
   X_1^{o(1)}\tau\,\mathbb E_{\chi_o,\chi_1,\chi_2}
       \int_{|t|\le1/\tau}|Z_0Z_1\cdots Z_n|^2\,dt
$$
on each valuation piece, by the same orthogonality and
positive majorant. The
exponent of $B_i=U_0/P_i$ is at most $.45+15\lambda$
by (4). If any
$$
                      |Z_i|\le X_1^{-s_i},\qquad
           s_i=(\pi_i-.1)/2+50\lambda,
$$
the complementary mean square of Quarter Extension §7
gives $X_1^{-2s_i+o(1)}(B_i^{-1}+\tau/(HQ))$ for
that contribution to $E_U/U_0^2$. In (6) this costs
at most
$X_1^{-.1+\pi_i+40\lambda-2s_i+o(1)}$ since
$HQ/\tau\le X_1^{.45+o(1)}$ and
$A_0 B_i=X_1^{1-\pi_i+o(1)}$.

On the remaining dyadic bands let
$|Z_i|\asymp X_1^{-\sigma_i}$,
$0\le\sigma_i\le s_i+o(1)$ and $S=\sum_i\sigma_i$.
At each fixed odd character and real twist it suffices
to bound the number of dyadic character pairs in this
joint band by
$$
        X^{1.6G} X_1^{2L+2S+o(1)},\qquad
                     L\le M_*-10\lambda .                     \tag{7}
$$
Indeed dividing by the group sizes and weighting the
band as in Quarter Extension §7 gives exponent at most
$$
     2L+.2-J'+(.2+J'-z)_++o(1)
                    \le 2L-2M_*+5\lambda+o(1)
$$
in (6). Below we cap both quotient conductors by
$X_1^{J}$, $J=.25$ even if $J'<J$. This uses at
most $X^{1.6G+o(1)}$ cosets. Smaller groups can be
inflated to the desired unit modulus before estimating
a subset of pairs, since all arguments are odd.
All power savings pay for a sufficiently small
fixed exponent in the rational-twist cost as in §3.

## 7. At least four remaining marks

Use $\sigma=\min_i\sigma_i$ and a mark attaining
this minimum. In particular $S\ge4\sigma$ and
$2\sigma\le\pi_1-.1+101\lambda$. Write
$$
  \rho=\pi_1-2\lambda,\qquad D=M_*+2\sigma-20\lambda,
             \qquad \kappa=\max(1.30,(J-D)/\rho).
$$
Then $D>0$ by (5), $.1<\rho<.15$ and $\kappa<2.8$.
Apply Quarter Extension (14) on this mark. We check
$2\sigma\le\rho\Lambda(\kappa)-\lambda$.
For the constant branch
$.3472\rho-2\sigma\ge.1-.6528\rho-103\lambda>.002$.
For $\kappa>1.30$ use
$$
 \Lambda(\kappa)\ge\min(.3472,(25-11\kappa)/30)
$$
and $M_*\ge(.15-\rho)/2-7\lambda$ by (4). Thus
$$
 (25-11\kappa)\rho-60\sigma
        \ge 19.5\rho-1.925-38\sigma-300\lambda
        \ge .5\rho-.025-2300\lambda>.02 .
$$
At $\kappa=1.30$ only the constant bound is needed.
Quarter Extension (2) on cosets as in its §7 gives
(7) with $L=D+2\sigma-S\le M_*-20\lambda$.

## 8. Three remaining marks

The proof uses a completion device from
[Logarithmic probes §10](paired-intact-log-probes.md#10-five-large-primes),
including its mixed fourth moment on a larger domain.
Put
$$
  D_i=2\sigma_i-S,\qquad
  R_i=J-1.25\pi_i+3\sigma_i-S,\qquad
  H_i=D_i+(J-\pi_i)/2 .
$$
For each mark $i$ we have a bound of the form in (7)
with at least one of the following values of $L$.

1. $R_i+6\lambda$.
2. $D_i$ if $\sigma_i<1.25\pi_i-J$.
3. $H_i$ if $\sigma_i\ge\pi_i/6-3\lambda$.

In addition $D_i$ is always available when
$$
         2\sigma_i+5\lambda<
                 \min(\pi_i/3,\pi_i-J/2).                     \tag{8}
$$
We give the count since the upper bound on individual
mark lengths is less restrictive here than in the proof
of Logarithmic probes.

Fix one mark and write $\rho=\pi_i$, $\sigma=\sigma_i$,
$P=X_1^\rho$. For (8) use [Four Factors](paired-intact-halasz.md)
§4 directly on each coset with quotient cap $X_1^J$.
Use local blocks of character pairs with both quotient
conductors dividing $q=2^{\lfloor\rho\log_2 X_1\rfloor}$.
Between blocks the effective exponent is at least
$\rho-o(1)$ and at most $J+o(1)$. Thus (4) there saves
$\min(\rho/3,\rho-J/2)-o(1)$, giving at most
$X_1^{4\sigma+o(1)}$ pairs by (7) there.
This proves the count at $D_i$. If
$\sigma_i\ge1.25\pi_i-J$ then $D_i\le R_i$.

If (8) fails, let
$t=1.5\rho-2\sigma-10\lambda$.
If $t\le\rho+2\lambda$ take quotient cap $q$ only.
The mixed moment of one local block gives (7) with
$L=D_i+J-\rho\le R_i+6\lambda$.
If $t>\rho+2\lambda$ take quotient cap
$L_0=2^{\lfloor t_0\log_2 X_1\rfloor}$,
$t_0=\min(J,t)$. In one coset remove its representative
and extend the odd variable $u=(p_i-1)/2^{b_i}$ from
its interval to all odd residues modulo $L_0$ with
coefficients extended by zero, keeping the normalization
$P^{-1}\sum_u$. Here $L_0>P$ for large $X$.

Between distinct blocks at $q$, the extended inner
products now cost
$$
        \ll X_1^{t_0-1.5\rho+o(1)}\le X_1^{-2\sigma-10\lambda+o(1)}.
$$
Indeed for a quotient of effective conductor $2^e$
the complete correlation on $u\bmod L_0$ saves
$2^{-e/2}$ by the character derivative congruence
as in Logarithmic probes §10. Here $e\ge\log_2 q-o(m)$.
For clarity, translating by multiples of
$2^{e-\lfloor e/2\rfloor+1}$ requires
$A/(1+2^{b_i}u)+B/u\equiv0\bmod 2^{\lfloor e/2\rfloor-1}$
with at least one coefficient odd by the character law.
Clearing denominators gives at most one odd root.

Within each block the mixed fourth moment (8) of
Four Factors costs $X_1^{o(1)} L_0/P$. In fact keep
the two coefficient variables $u,u'$ restricted to the
original interval. For the two test variables $v,v'$
on the full period bound the product of coefficient
magnitudes by the average of their squares. For fixed
$v$ there are $O(2^{b_i}q\ln q)$ choices of $u,u'$
by the same quadratic collision condition
$(u'-u)(u'-v)\equiv0\bmod q/2^{b_i}$, with boundedly
many lifts of each in the short interval. Then $v'$
is determined modulo $q$, so at most $L_0/q$ choices.
Character orthogonality costs $q^2/P^4$ and the sum
of squared test magnitudes is $P$, as required.
The coefficient norm remains bounded after extension.
Thus the large-values argument of Four Factors §4
gives $X_1^{4\sigma+t_0-\rho+o(1)}$ pairs per coset.
Including the coset count gives
$$
      L=D_i+J-t_0+(t_0-\rho)/2 .
$$
If $t_0=t$ this is $R_i+5\lambda$. Otherwise this
is $H_i$, and $2\sigma<\rho-J/2-5\lambda$ since
$t>J>\rho$. Failure of (8) gives
$\sigma\ge\rho/6-3\lambda$. This proves the list.

### Balancing the alternatives

We show that one of the available bounds satisfies (7).
Assume otherwise. By (4),(5),
$$
 \pi_i\le z/2+2\lambda=.2+M_*+2\lambda,\quad
 \pi_i<.225-99000\lambda,\quad
 \sum_i\pi_i\ge1-z-2\lambda.
$$
If item 2 occurs, then
$\sigma_i<1.25M_*+3\lambda$ and
$D_i>M_*-10\lambda$. Hence
$$
      S-\sigma_i<.25M_*+13\lambda,\qquad
                              \sigma_i>M_*-10\lambda .
$$

At least one other mark $j_1$ has $\pi_{j_1}\ge .162$,
since the remaining sum is at least $1-z-2\lambda-\pi_i$.
It satisfies (8) by $M_*\le .025+6\lambda$.
But $D_{j_1}<0$, a contradiction. Thus we can use
items 1 and 3 only, with allowances $6\lambda,0$
respectively.

If all three marks use item 1 then
$$
     \min_i R_i\le J-\tfrac5{12}\sum_i\pi_i
            \le M_*-(z-.4)/12+\lambda .
$$
This suffices by (5). If precisely one mark $i$
uses item 3 then
$$
  S-\sigma_i<\sigma_i+(J-\pi_i)/2-M_*+10\lambda
$$
by the assumed failure at $H_i$. For the other two
the sum of their $R$ values is therefore at most
$$
 \begin{aligned}
     2J-1.25(1-z-\pi_i)+S-3\sigma_i+3\lambda
       &\le -.425+.75z+.75\pi_i-\sigma_i+13\lambda\\
       &\le 2M_*-.025+\pi_i/12+17\lambda
               <2M_*-.006 .
 \end{aligned}
$$
Here we used $z\ge2\pi_i-4\lambda$ and
$\sigma_i\ge \pi_i/6-3\lambda$.
Again this suffices.

If precisely two marks $i,h'$ use item 3, call the
third $k'$. The assumed failure for both implies
$$
      2\sigma_{k'}<.65-z-(\pi_i+\pi_{h'})/2+20\lambda
$$
by adding $H_i,H_{h'}$. Thus
$$
  R_{k'}\le -.35+.25z+\tfrac7{12}(\pi_i+\pi_{h'})
                          +29\lambda
$$
by the lower bounds on $\sigma_i,\sigma_{h'}$ and (4).

Now $\pi_i+\pi_{h'}\le z+4\lambda$ and
$\pi_i+\pi_{h'}\le.45-198000\lambda$, so
$$
   \tfrac7{12}(\pi_i+\pi_{h'})
       \le .25(z+4\lambda)+\tfrac13(.45-198000\lambda).
$$
This gives $R_{k'}<M_*-100\lambda$ as required.
Finally if all three use item 3,
$$
 \sum_i H_i=1.5J-\tfrac12\sum_i\pi_i-S
          \le .375-\tfrac23(1-z)+11\lambda<3M_*-.02
$$
since $z>.4$. Thus (7) always holds, finishing this case.

## 9. When the first two primes cross the upper endpoint

It remains to handle an initial sum above $\beta$.
Take $U=p_1p_2$ to be those two primes and put $A=W/U$,
including all the small factors in $A$. Take dyads
$p_i\asymp P_i=X^{\pi_i}$ in base $X$, ordered so
$P_1\ge P_2$. Write $b=\pi_1+\pi_2$, $A\asymp X^z$.
Then
$$
    b\ge .55(1-G)-11\lambda,\qquad z=1-G-b+o(1),\qquad
    \pi_1\le P_*+o(1),\qquad
    \pi_2\ge .225+.175G-12\lambda .
$$
No small mark is needed in this case. Apply exactly
the collision bound (6) with $\varphi(gA)$ on the
$A$ side and $\varphi(U)$ on the $U$ side. Here
write $J=j/m$, returning to base $X$. Thus the
square before the rational-twist cost is at most
$$
 X^{o(1)}(1+X^{.2-G+J-z})X^{.2-G+J}E_U/X^{2b}.                \tag{9}
$$
The exponent $b$ here is local to §9, unrelated to
the affine coefficient in §1.

For each true $u=p_1,v=p_2$, $u\ne v$, the residues of
a possible partner $u',v'$ modulo $Q$ must satisfy
both $uv\equiv u'v'$ and $u+v\equiv u'+v'$, since
the totient of the product also agrees. Thus $t=u'-u$
satisfies
$t(v-u-t)\equiv0\bmod Q$. For $r=\nu(v-u)$ at least
one of the two factors has valuation at most $r$.
Consequently at most $2^{r+1}$ ordered partner residue
pairs are possible, using the trivial bound when $r\ge j$.
This loss is only $X^{o(1)}$ on average over all input pairs
of integers in the dyads, excluding equality. Indeed
for fixed $v$ the sum of $2^{\nu(v-u)}$ on $u\asymp P_1$
with $u\ne v$ is $O(P_1\ln X)$ by summing over nonzero
differences of size $O(P_1)$.

For a prescribed residue pair, first choose $v'$ of its
given size in the class modulo $Q$, with at most
$O(1+P_2/Q)$ choices. Then $u'$ is restricted to the
given class modulo $Q$ and a single class modulo $H_o$
by the product condition, since $v'$ is a large prime.
The log condition restricts it to an interval of length
$O(\tau P_1)$. Hence
$$
  E_U\ll X^{b+L+o(1)},\qquad
        L=(\pi_2-J)_++(\pi_1-J-.2+G)_+ .
$$
In (9) a power saving follows from
$$
          L<\min(b-.2+G-J,\ .6+G-2J)
$$
with fixed slack. To verify this, the first target
is at least $.1-.1G-11\lambda$ and the second
at least $.1-.1G$. Check $L=0$ directly and consider
the three other linear expressions in its maximum.

* For $\pi_2-J$ the margins are $\pi_1-.2+G$
  and $.6+G-J-\pi_2$, at least $.07$ and $.024$
  respectively by the size bounds.
* For $\pi_1-J-.2+G$ they are $\pi_2$
  and $.8-J-\pi_1$, both above $.2$.
* For $b-2J-.2+G$ they are $J\ge\zeta$ and
  $.8-b\ge .15-o(1)$.

This proves (1) on the remaining patterns. We can choose
a single fixed $\sigma$ sufficiently small for both the
rational denominator and the resulting power savings on
all branches. All dyadic and valuation subdivisions cost
only powers of $m$, and the number of bin and color patterns
is bounded independently of $X$ at fixed parameters.

## 10. Records and adaptive digits

At each prime $q\le Y$ let the record $\mathcal R$
include the full valuations of up to $h_q$ prescribed
integer affine forms of $r$. Include also the row
modulo $D$. Use any such record satisfying
$$
   \ln(2D)+\ln(2Y)+\sum_{q\le Y}h_q\,\frac{\ln q}q=o(m).
$$
The expansion in [Interior Pair §9](paired-intact-interior-pair.md#9-the-record-expansion)
applies to any bounded test of this record with other
arguments left free. Its terms fix candidate records
and restrict the row to progressions of modulus $X^{o(1)}$,
with total absolute weight $X^{o(1)}$ and $o(1)$ error
in row mean absolute value. Expand these progression
indicators in additive characters at absolute cost one
per term. Apply (1), treating $R_k$ as the free argument
of each table. Take the compensating phase at each value
of $(\mathcal R,R_k)$ for the mean in §1. Pay the error
and the omitted mass on bounded tests, then let $\eta$
decrease to zero. This proves that assertion. The choice
of $l,b$ may depend on $\mathcal R$.

### Adaptive observations

Fix $k$ and a lower position $j_0\ge\zeta m$ with
$k\le j_0/2+o(m)$. In addition to $\mathcal R,R_k$, allow
$s=o(m)$ adaptive binary queries
$$
      \mathbf1_{\{\{2^{-j} V(z)-\theta_j\}\in[1/2,1)\}},
      \qquad j_0\le j\le (.25+.55G)m .
$$
Both position and rotation may depend on the supplied data
and previous answers. Require distinct positions on each
path. The joint law of the supplied data and answers differs
by $o(1)$ in total variation from the same data marginal
with independent fair answers.

More generally, at fixed $\mathcal R$ prescribe a menu
of $t$ integer pairs $(l,b)$ with $l$ odd and
$\nu(l CH+b)=o(m)$. At each query replace $V(z)$ by
$l_jV(z)+b_j r$, choosing $(l_j,b_j)$ adaptively from
that menu. Require also that the adjusted positions
$j-\nu(l_jCH+b_j)$ be distinct on each path. Then
the same conclusion holds if $s\ln(2+t m/s)=o(m)$
for $s\ge1$.

To prove this, subtract from a bounded test its average over
independent fair answers at fixed data. Expand the record
on this bounded centered test before splitting paths. At
each candidate record and answer string use the product
of the prescribed gates. Some positions and rotations may
depend on $R_k$. Split by the position set and assignment
of menu pairs to positions, with at most $\binom ms t^s$
possibilities. The product may be formed in sorted order,
regardless of query order at a given $R_k$.

For each pair use the Fourier argument of Odd Numerators
§11 with a coefficient envelope independent of rotations.
Here are details for this uniformity. For the product $f$
of the first gates in sorted order viewed as a function
of one residue modulo $M$, consider
$$
     \sum_{u=0}^{M-1}\sup_{\theta,I,\ 0\le v\le1}
       \left| M^{-1}\sum_{n\in I\cap[0,M)}
                     f(n)e(-(u+v)n/M)\right|.
$$
Here $I$ is an interval and $\theta$ ranges over all
rotations. Appending a gate of period $D'M$ costs a factor
$O(1+\ln D')$. Indeed intersect the testing interval with
the new gate, giving at most two intervals. Write the
new frequency index as $D'u+w$, $0\le w<D'$. The old
index uses offset $(w+v)/D'$. The complete blocks of
length $M$ have normalized geometric bound
$O((1+\min(w,D'-1-w))^{-1})$ uniformly in $v$.
Each boundary block costs only $1/D'$ times the old
envelope. Summing over $u,w$ gives the claimed factor.

The gaps in positions from zero sum to at most $m$
per menu pair. Hence by the arithmetic-geometric mean
inequality the product of envelope costs is at most
$(C'(1+t m/s))^s$ with absolute $C'$. Even after all
position assignments and $2^s$ strings the cost is
$X^{o(1)}$. Each coefficient divided by its envelope
can be kept as a bounded function of $R_k$ in (1).

By the half-period sign change at every gate, the
constant coefficient for each pair is $2^{-s'}$ for its
$s'$ queries, and each nonconstant frequency reduces to
an odd numerator at one of its queried positions. Indeed
the new gate is one half plus a function changing sign
under half-period translation, while all earlier gates
are unchanged there. Thus the total constant term cancels
in the centered test. In any remaining term write $J_0$
for the largest reduced position and $S$ for the set of
reduced positions from nonconstant factors. Its phase is
$(l V(z)+br)/2^{J_0}$ with
$$
            (l,b)=\sum_{j\in S}u_j 2^{J_0-j}(l_j,b_j),
                         \qquad u_j\ \text{odd}.
$$
Distinct positions make $l$ odd. Distinct adjusted
positions give a unique term of least valuation in
$l CH+b$, so $\nu(l CH+b)\le\nu(l_{J_0}CH+b_{J_0})=o(m)$.
Use (1) at $J_0$, with the progression characters from
the record expansion. This pays for all expansions on
the common set. The error and excluded mass are charged
on the original bounded centered test as above, proving
both assertions.

## 11. Matching the Quarter Extension endpoint

All conclusions of §§1,10 hold up to
$$
       j/m\le .8G+aJ_*,\qquad J_*=869/3430=.2533527696\ldots .
$$
We retain $k\le j/2+o(m)$. The new estimate uses three
primes and separates complete periods on the longest one.

### Changes to the partition

Take $\lambda<10^{-12}$ as in §2. In base $X$ set
$P_*=.2-G+(.8G+aJ_*)/2$, so $P_*/a\le.32668$.
Use §2 with a discarded band about this new split, and
bands in base $X_1=X^a$ of radius $10^5\lambda$ about
$1/7$ and $.6-2J_*$. No other bands are needed.
In §4 stop at exponent $(.8-J_*)a-10\delta$.
The argument still works since $.2-G+\log_X K\le P_*+o(1)$,
$Q X_1^{.8-J_*}\ll N$ and any descent bounds the largest
prime exponent by $(.2+J_*)a+10\delta$ in base $X$.
Section 5 works unchanged since $j/m<.334$.

Below the split use §6 with
$$
    J'=(j/m-.8G)/a,\qquad \alpha=.2+J_*+10\lambda,\quad
      \beta=.8-J_*-10\lambda,\quad y=\beta-\alpha .
$$
Take primes of exponent above $.6-2J_*$ in base $X_1$
as large. All other primes above $X^\epsilon$ are medium.
As in §6 use ordinary rank if any subset of these factors
has sum of lower endpoints in $[\alpha,\beta]$.
For $j/m<.334$ the shift choice of §3 still works by
[Quarter Extension §6](paired-intact-quarter-extension.md#6-returning-to-the-physical-rows).
Since medium steps are smaller than $y$, assume at least
two large primes.

If the largest two have lower-endpoint sum above $\beta$,
apply §9. In its base $X$ notation we now have
$b\ge a(\beta-\lambda)$, $\pi_1\le P_*+o(1)$.
Both targets in the test for $L$ exceed $.093a$.
The two margins for $\pi_2-J$ exceed $.019a$, those for
$\pi_1-J-.2+G$ exceed $.21a$ and the last two remain
$J$ and $.8-b$.

Otherwise the two largest and all medium primes have
sum below $\alpha$. If the three largest large primes
have lower-endpoint sum at most $\beta$, all large
triples have actual sum at most $.8-J_*-\lambda$.
Apply the Four marks argument of Quarter Extension §6
and §§7–8 there with fixed cut $J=J_*,\eta=\lambda$.
It uses just this bound on triples, the band at $1/7$
and the selections above. When there are fewer than
three large primes the medium steps already suffice.
Use (2) here for the operator estimate. To see that a
fixed cut works at smaller depths, use ordinary rank
whenever the smaller factor has exponent $z>.2+J'+5\lambda$.
Otherwise
$$
          .2-J'+(.2+J'-z)_+\le .4-z+5\lambda.               \tag{10}
$$
In the small-value estimate there use $J_*$ to bound
$HQ/\tau$. In the large-value estimate the number of
cosets can only decrease. Apply (10) to its final
exponent since its proof gives $L\le(z-.4)/2-10\lambda$.

Suppose instead the three largest have lower-endpoint
sum above $\beta$. Append the smallest remaining large
prime to the two largest and all medium primes. This
crosses $\alpha$, since otherwise the first two have
sum at most $\alpha-y$, making the first three sum at
most $3(\alpha-y)/2<.541$. Without ordinary rank this
crossing exceeds $\beta$. Thus we are in (4) with
$.45,.55,.1$ replaced by $.2+J_*,.8-J_*,.6-2J_*$
respectively, and again $n\ge3$.

For $n\ge5$ use the At least eight large primes case
of Quarter Extension §8 with the four smallest remaining
primes as marks. Indeed $4\pi_1\le\alpha+10\lambda$,
$z>.433$, $\pi_1>.093$, $\pi_i\ge\pi_1-2\lambda$,
and $U/p_i$ has exponent at most $\alpha+5\lambda$
by the crossing and ordering. These are all the size
inputs used there. Take $s_1=J_*-.3+\pi_1/2+50\lambda$
to cover the $10\lambda$ cut margin in the small-value
bound. The displayed margins above $.0002$ there cover
the resulting changes of at most $1000\lambda$.
Again $L=.015$ suffices by (10), using ordinary rank
if $z>.2+J'+5\lambda$.

### Leaving three primes

For $n=3$ or $4$ we can write $W=AU$ with $U=p_1p_2p_3$
consisting of exactly three large primes, all small and
medium factors in $A$. The new dyadic exponents satisfy
$$
 \begin{gathered}
    .4-5\lambda\le z\le\alpha+3\lambda,\quad
    \pi_i>.093,\quad \rho=\pi_3\ge\max_i\pi_i-2\lambda,\\
             z+\sum_i\pi_i=1+o(1),\qquad \rho>.182 .
 \end{gathered}                                               \tag{11}
$$
For $n=3$ move the small part to $A$, giving the lower
bound on $z$ by averaging the largest two of five.

For $n=4$ order the six large lower endpoints as
$r_1\le\cdots\le r_6$. Then $r_5<\alpha/2<.227$.
Start at $r_1+r_2+r_5\le.5+o(1)$ by comparing each
term with its successor two places later for the
first two and one place later for the last.
Replace $r_1,r_2$ by $r_3,r_4$ one at a time, then
insert all medium primes. Each step is below $.134$.
The final sum is at least $3(1-.32668-2\lambda)/5>.403$
by averaging the largest three of the first five and
using every medium prime. Some sum is in $[.4,\beta]$
since $\beta-.4>.146$. Add any remaining medium primes.
Either ordinary rank applies or the sum stays below
$\alpha$ since medium steps are below $y$. Take this
product with the small part for $A$, proving (11).

### Collision estimate

If $z>.2+J'+5\lambda$ in (11), apply ordinary rank
placing the tiny mark in $A$, the smaller factor.
Otherwise use (6), with totient coordinates
$\varphi(gA)$ and $\varphi(U)$ respectively. We need
an estimate on the number $E_U$ of collisions in $U$
at fixed dyads $P_i=X_1^{\pi_i}$ for the three marks.
Let $U_0=P_1P_2P_3$. By (10) it suffices that
$$
       E_U/U_0^2\ll X_1^{-2J'+z-.4-10\lambda} .             \tag{12}
$$

Put $(d,e)=(.002,0)$ if $G\le .08$ and
$(d,e)=(0,.002)$ otherwise. Replace $H_o$ by
an odd divisor $D=X_1^{d+o(1)}$, taking $D=1$ if
$d=0$. In the other case this is possible by greedily
taking primes since $\log_X H_o\ge .064$.
Replace $Q$ by a divisor $Q_0=X_1^{J'+e+o(1)}$, possible
since $Q=X^{.8G}X_1^{J'+o(1)}$, $J'\ge z-.2-5\lambda$.
Discard the log restriction. Keep coincident valuation
patterns $b_i=\nu(p_i-1)=o(m)$ in each pair by Cauchy
at polynomial cost. Enlarge the positive count to
all integers in the three dyadic intervals with these
valuations and coprime to $D$, using the formal
$\prod_i(p_i-1)$ for the totient. By orthogonality
$E_U/U_0^2$ is at most $X_1^{o(1)}$ times the maximum
over these patterns of
$$
  \mathbb E_{\chi,\psi,\omega}|Z_1Z_2Z_3|^2,\qquad
  Z_i=P_i^{-1}\sum_p\chi(p)\psi(p)\omega((p-1)/2^{b_i}) .
$$
Here $\chi,\psi,\omega$ are uniform characters modulo
$D,Q_0,Q_0/2^{\sum b_i}$ respectively. The sums use
integers $P_i\le p<2P_i$ with $\nu(p-1)=b_i$.

Group the dyadic pairs by their larger conductor
$q=2^L=X_1^t$, $0\le t\le J_*+.002+o(1)<.25536$.
Their joint normalization is $X_1^{-2J'-2e+o(1)}$.
At each $\chi,L$, we have
$$
     \sum_{\psi,\omega}|Z_1Z_2|^2
                    \ll X_1^{(t-\pi_1)_++(t-\pi_2)_++o(1)}. \tag{13}
$$
Indeed use Cauchy and extend both groups to modulus $q$
in each fourth moment. At scale $P=P_i$, matching
products and shifted products give matching sums and
products modulo $q$ for two pairs $x,y$ and $x',y'$.
Writing $x'=x+u$, $y'\equiv y-u$, this requires
$u(y-x-u)\equiv0\bmod q$. The number of residue
quadruples is at most $q^2\tau_0(q)$ by summing
$(u,q)$ over $u$ modulo $q$, with $\tau_0$ the divisor
function. For $P\ge q$ lift these residues directly.
For $P<q$, $|u|<P$ and given $x,u$ the count of
choices for $y$ is $O(1+P(u,q)/q)$ with at most
one $y'$ each. Since
$\sum_{0<|u|<P}(u,q)\ll P\tau_0(q)$ this gives
$O(P^2\tau_0(q))$ quadruples. Multiplying by $q^2/P^4$
and taking Cauchy gives (13).

For $t<.02$ the principal odd character contributes
at most $X_1^{-d+o(1)}$ to the unnormalized dyadic
sum averaged over $\chi$, by (13) and $|Z_3|\ll1$.
For a nonprincipal odd character the summand in $Z_3$
is periodic of mean zero in $u=(p-1)/2^{b_3}$ modulo
$2^{\max(1,L)}D$ by CRT, giving
$|Z_3|\ll X_1^{.022-\rho+o(1)}$. This proves (12) on
these bands since $d+2e\ge.002$.

For $t\ge.02$ split $Z_3$ into classes modulo $D$.
By [Four Factors (4)](paired-intact-halasz.md#3-dyadic-correlations)
on each such progression,
$$
     |Z_3|\ll X_1^{o(1)}(X_1^{t/2+d-\rho}+X_1^{-t/3}).
$$
The change of variable in odd $u$ has odd slope $D$,
preserving all dyadic shifts and counts. The effective
conductor exponent is $L+o(m)$ there.
For $\rho\ge t+d$ improve this using complete periods.
The mean of the dyadic product over a full period $q$
in $u$ is $O(X_1^{-t/2+o(1)})$. Indeed set
$k_*=\max(I_1-b_3,I_2)$ as in Four Factors §3 and
split modulo $2^w$, $w=\lceil k_*/2\rceil+1$.
In a full period the resulting progression sum
vanishes unless
$$
     B(u)=A_1/(1+2^{b_3}u)+A_2/u
                   \equiv0\bmod 2^{k_*-w},
$$
by its linear Taylor expansion. Since at least one
$A_i$ is odd, either there are no odd solutions or
both are odd and clearing denominators leaves one
class modulo $2^{k_*-w}$. This proves the mean bound
and also applies to the progression of odd step.
Use Four Factors (4) with length parameter $q$ on the
remaining incomplete period. In all cases
$|Z_3|\ll X_1^{-s+o(1)}$, where
$$
  s=\begin{cases}
   \min(\rho-d-t/2,t/3),& \rho\le t+d,\\
   \min(t/2,t/3+\rho-t-d),& \rho>t+d .
  \end{cases}
$$

We finish by checking
$$
         (t-\pi_1)_++(t-\pi_2)_+-2s\le z-.4-.001 .
$$
If both positive parts vanish this follows from $s>.006$.
If just one is nonzero, say the first, we have
$t-\pi_1-2s\le t/3-\pi_1<-.007$ unless
$s=\rho-d-t/2$. In that case
$\pi_1+2\rho\ge1-z-3\lambda>.546$
exceeds $2t+2d$ by more than $.03$.

If both are nonzero we need $2t+\rho-2s<.599$
with slack. For $s=\rho-d-t/2$ the expression is at
most $3(.25536)+.004-.182<.589$.
For $s=t/2$ it is at most $.25536+.32668<.583$.
In the other cases the maximum at fixed $t,d$ occurs
at $\rho=t+d$, giving at most
$7(.25536)/3+.002<.598$.
This proves (12) by (13), with all bands and valuation
patterns costing $X_1^{o(1)}$.

Thus every branch saves a power. The rational twist
and record consequences follow unchanged by §§3,10
with a sufficiently small fixed exponent.
