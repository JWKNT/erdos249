# A complete slot against arbitrary real row frequencies

At every start we obtain cancellation for the **entire**
proper-divisor sum at one address on a common set of rows of
mass at least $1-\mathcal D(5)+o(1)$, where $\mathcal D$ is
Dickman's function. The frequency of an extra real row
character may be chosen after seeing a short record. The
estimate also holds for the totient at this address.

The two main steps are to remove a prime from the cofactor
to eliminate an arbitrary linear phase, and to deal with very
large primes by localizing a real oscillation in the Mellin
integral. Section 8 gives consequences for the original odd
pairing and for deleting the slot. A bound for the intact
comparison alone is still open.

## 1. Statement

Use the notation of the [disjoint trial](paired-disjoint.md#1-the-statistic).
Let $X$ be an integer, $m=\lfloor\log_2 X\rfloor+1$,
$N=\lfloor X^{.8}\rfloor$, $P=m/10$, and put
$$
   \Pi=\prod_{q\le P}q,\qquad
   d_0=4p_*\Pi\quad\text{or}\quad d_0=4\Pi ,
$$
where $q$ ranges over primes and $p_*$ is a prime in
$[m^3,2m^3]$. These are the strides $2h$ and $2h_0$,
respectively, for $h_0=2\Pi$, $h=p_*h_0$. Take $r$ uniform
on $N$ consecutive rows and $z=z_*+d_0r$ with $X\le z\le5X$.
This includes every physical start and each of the four
remote columns. Write $e(t)=\exp(2\pi i t)$ and
$$
 \begin{gathered}
 V(z)=\sum_{\substack{1<d<z,\ d\mid z\\(z/d,\Pi)=1}}\varphi(d)
       = z F_P(z)-\varphi(z)-\chi_P(z),\\
 F_P(z)=\prod_{q\mid z,\ q\le P}(1-1/q),\qquad
 \chi_P(z)=\mathbf1_{(z,\Pi)=1},\\
 g=(z_*,d_0),\quad H=d_0/g,\quad W=z/g=x+Hr,\quad x=z_*/g,\qquad
 \mathcal P=\{P^+(W)>X^{.2}/g\},
 \end{gathered}
$$
with $P^+$ the largest prime factor. The identity for $V$
is [Disjoint (2)](paired-disjoint.md#2-disjointness-and-exact-cancellation).

Take an integer depth $.04m\le j\le .94m$, $Q=2^j$, a nonzero
integer $l$ with $|l|\le X^{.0001}$, and any interval $I$ of
rows. A record $\mathcal R$ may contain $r\bmod D$ and, for
each prime $q\le Y$, the full valuations at $q$ of up to $h_q$
prescribed integer affine forms of $r$, with $v_q(0)=\infty$.
Assume
$$
             \ln(2D)+\ln(2Y)+\sum_{q\le Y} h_q\,\frac{\ln q}q=o(m).
$$
For each possible record value $R$ allow a different function
$$
         B_R(r)=\sum_\nu c_{R,\nu}e(\beta_{R,\nu}r),\qquad
         \sum_\nu|c_{R,\nu}|\le X^{o(1)},\quad |B_R(r)|\le1
$$
on the full row interval, with arbitrary real frequencies.
The bounds are uniform in $R$.

Then for $T=V$ or $\varphi$ we have uniformly
$$
 \boxed{\displaystyle
 \left|\mathbb E_r\mathbf1_I\mathbf1_{\mathcal P}
              B_{\mathcal R}(r)e(l T(z)/Q)\right|=o(1).}       \tag{1}
$$
Removing $\mathbf1_{\mathcal P}$ gives the upper bound
$\mathcal D((1-\log_X g)/(.2-\log_X g))+o(1)
 \le\mathcal D(5)+o(1)$. In particular
$$
  \mathbb E\sup_{\beta\in\mathbb R}
     \left|\mathbb E_r\left[
       \mathbf1_I e(l T(z)/Q+\beta r)\mid\mathcal R\right]\right|
             \le\mathcal D(5)+o(1).                             \tag{2}
$$
The right side improves to $o(1)$ on inserting
$\mathbf1_{\mathcal P}$ inside the conditional expectation.
For any fixed $\eta>0$ we can replace the subpower bound on
the Fourier coefficient sum by $X^\sigma$ for
some $\sigma=\sigma(\eta)>0$, allowing an extra $\eta$ in
the conclusions.

**Common selection.** For any fixed $\eta>0$, there is a set
$\mathcal S\subset\mathcal P$ depending only on the progression
and $\eta$, of mass at least $1-\mathcal D(5)-\eta$ for large
$X$. On this set we have, for some $\sigma=\sigma(\eta)>0$,
$$
     \left|\mathbb E_r\mathbf1_I\mathbf1_{\mathcal S}
             e(lT(z)/Q+\beta r)\right|\ll_\eta X^{-\sigma}
$$
simultaneously for all $l,j,I,T$ above and all $\beta\in\mathbb R$.
This power saving precedes the record expansion.

## 2. Selection and reduction to a power saving

For the rest of the proof let $h_*$ denote the exponent
$.1/\ln2=.1442695\ldots$. Put
$$
  C=gF_P(g),\qquad \tau=d_0N/X=X^{h_*-.2+o(1)},\qquad
  H/\tau=X/(gN).
$$
The class $x\bmod H$ is a unit. Since $\Pi\mid d_0$,
$F_P(z)=F_P(g)$ and $\chi_P(z)=\chi_P(g)$. Thus $C$ is
integral and $1\le C/\varphi(g)\le2$. The odd part of $H$
is squarefree with primes at most $2m^3$, and $v_2(H)\le3$.
Both $v_2(C)$ and $v_2(\varphi(g))$ are $o(m)$ by
[Slot Rank §2](paired-intact-slot-rank.md#2-factorization-and-typical-powers-of-two).
Write $W=cp$ with $p=P^+(W)$. For simple $p$ on $\mathcal P$,
$p$ is coprime to $g$ at large scales and
$$
          V(gcp)=(Cc-\varphi(gc))p+\varphi(gc)-\chi_P(g).        \tag{3}
$$

Fix $0<\delta<10^{-4}$, and put
$$
   a_*=.2+10\delta,\qquad \epsilon=\delta^3,\qquad\gamma=\epsilon^4 .
$$
On $\mathcal P$ require $p\ge X^{a_*}/g$ and omit
$X^{.4-3\delta}\le p\le X^{.4+2\delta}$. The cost is
$O(\delta)+o(1)$ by summing $1/p+1/N$ over the two discarded
intervals, since $\log_X g\le .145$. Impose these further
conditions on the retained rows.

* The cofactor $c$ contains a prime $q\in[X^{\epsilon^2},X^\epsilon]$
  and a prime $q_0\in[X^{\gamma^2},X^{\gamma/3}]$.
* The full part of $c$ on primes at most $X^\epsilon$ is at
  most $X^{\delta/10}$.
* Every prime factor of $W$ above $X^{\gamma^2}/2$ is simple.

The total additional cost is $o_{\delta\downarrow0}(1)+o_X(1)$
on the full rows. In each marking interval the number of primes
dividing $W$ has mean tending to $\ln(1/\epsilon)$ and
$\ln(1/(3\gamma))$, respectively, and variance at most the
mean plus $o(1)$ by one- and two-prime counts. Rounding costs
$O(X^{2\epsilon}/N)$. The expected log of the small-prime
part of $W$ is at most $(\epsilon+o(1))\ln X$ by summing
$\ln q\,(1/q^i+1/N)$ over $q\le X^\epsilon$, $q^i\le 5X$.
Repeated factors cost the reciprocal-square sum and
$O(\sqrt X/N)$. The large $p$ interferes with neither mark.

Keep $\omega(c)\le (\ln m)^2$ and $\tau_0(q-1)\le\exp((\ln m)^3)$
for every prime $q\mid c$, where $\tau_0$ counts divisors.
These further losses are $o(1)$. Every such prime is at most
$\sqrt{5X}$ because $p$ is largest. Its progression
hit probability is at most $1/q+1/N$. Sum these for the first
condition and for the second use
$$
     \sum_{q\le\sqrt{5X}}\tau_0(q-1)/q\ll m^2
$$
by ordinary divisor summation over integers, charging the
$O(\sqrt X/N)$ rounding separately.

For every $b\mid c$ the integer label
$$
         y(b)=\varphi(gb)/\varphi(g)
               = b\prod_{q\mid b,\ q\nmid g}(1-1/q)
$$
then satisfies $\tau_0(y(b))\le\exp(O((\ln m)^5))$ and
$v_2(y(b))=o(m)$. For the latter, the divisor condition alone
does not suffice. We also require
$v_2(q-1)\le (\ln m)^3$ for every prime divisor $q$ of $c$,
at cost $O(m2^{-\lfloor(\ln m)^3\rfloor}+\sqrt X/N)=o(1)$
by summing over all integers in that class. The power of
two in $c$ itself may be capped at order $(\ln m)^3$,
with vanishing cost by a single progression count (it is
zero if $H$ is even). The divisor bound follows by expanding
the displayed product into prime powers and factors $q-1$,
using $O(m)$ as the exponent bound. Each $y$ has only
$X^{o(1)}$ retained preimages $b$, since each prime of $b$
is either a divisor of $g$ or has predecessor dividing $y$,
and there are at most $(\ln m)^2$ primes with exponents
$O(m)$.

We prove that for some $\sigma>0$ depending only on $\delta$,
$$
    \sup_{1\le |l|\le X^{.0001},\ \beta\in\mathbb R}
    \frac1N\left|\sum_{r\in I,\ \mathrm{retained}}
             e\big(l V(z)/Q+\beta r\big)\right|\ll_\delta X^{-\sigma}.
                                                               \tag{4}
$$
We do this separately for $c\ge X^{a_*}/g$ in §§3–5 and for
$c<X^{a_*}/g$ in §§6–7. If either assertion fails, by taking
$\sigma\downarrow0$ along sufficiently large scales there is a
sequence with $1\le|l|\le X^{.0001}$ and normalized sum of size
$X^{-o(1)}$. We may pass to subsequences. The notation
$X^{-o(1)}$ for lower bounds allows polynomial losses in $m$
and iteration a bounded number of times depending on $\delta$.

## 3. The bilinear range and an elementary inverse lemma

Suppose $c\ge X^{a_*}/g$ and we have such a sequence.
Use dyadic ranges $p\asymp P_1$, $c\asymp A$ and keep a pair with
large contribution. We can also fix one side of the
excluded interval for $p$. Then $g A P_1\asymp X$ and $A\ll X^{.8-10\delta}$. Partition $c$ into cells
by residue modulo $H$ and intervals of width $\tau$ in $\ln c$.
The number of cells is $O(H/\tau)$, each of size $O(K)$, where
$$
      K=A\tau/H\gg X^{10\delta},\qquad T=P_1\tau/H\gg X^{10\delta},
          \quad AT\asymp N,\qquad \eta=1/T .
$$
In one cell $p$ must lie in a fixed unit class modulo $H$ and
a common enclosing interval of length $O(P_1\tau)$, by the product
window and the log width of the cell. For each $c$ its further
restrictions on $p$ are just an interval, including $p>P^+(c)$.
The conditions on $c$ are independent of $p$. Thus after Cauchy
in $p$, enlarging the nonnegative sum of squares to all integers
in its class, the squared unnormalized contribution of a cell is
$$
    \ll T\sum_{c,c'\ \mathrm{in\ cell}}
         \min\!\big(T,1/\|F(c)-F(c')\|\big),
       \qquad F(n)=lH(Cn-\varphi(gn))/Q+\beta n.          \tag{5}
$$
Here take just retained $c$ for which $P^+(c)\le 2P_1$.
The inner sum over $p$ is a geometric sum on an interval
intersection since the progression step for $p$ is $H$.

Take $Z_*=X^{o(1)}$ large enough that pairs at distance greater than
$Z_*\eta$ in (5) give a negligible part of the presumed large
contribution. More precisely if the normalized dyadic contribution
is at least $\Delta=X^{-o(1)}$, one may take $Z_*=m\Delta^{-4}$.
Indeed these pairs give a total unnormalized bound
$O(AT/\sqrt{Z_*})$ by summing over cells after square roots.
Cauchy over cells now forces at least $AKX^{-o(1)}$ close pairs,
by $H/\tau=A/K$. In each cell fix a center $c'$
maximizing the number of close partners and use their union
as a set $S$. Then $|S|\ge AX^{-o(1)}$ and
$$
         \|F(c)-\xi_{\mathrm{cell}(c)}\|
                      \le (A/N) X^{o(1)}                       \tag{6}
$$
for every $c\in S$. The target on each cell can be arbitrary.

Here is the elementary inverse fact we will use. If $L\ge X^{c_2}$
and $\lambda\le X^{-c_2}$ for fixed $c_2>0$, and
$\|u v+w\|\le\lambda$ at $LX^{-o(1)}$ integers $|v|\ll L$,
then some positive $d\le X^{o(1)}$ satisfies
$$
            \|du\|\le (\lambda/L)X^{o(1)},\qquad
            \|dw\|\le \lambda X^{o(1)}.
$$
Take the small positive difference $d=X^{o(1)}$ of two solutions
and put $\theta=\|du\|\le2\lambda$. If nonzero, the total number
of solutions, counting along each progression modulo $d$, is at most
$O((d+L\theta)(1+\lambda/\theta))$. This counts the integer levels
visited and their interval lengths. All terms but
$d\lambda/\theta$ are negligible, proving the bound for $du$.
The result for $dw$ follows from any solution, also when $\theta=0$.

## 4. Removing a prime factor and sharpening the tolerance

More generally let $S$ consist of $BX^{-o(1)}$ or more integers
$n\asymp B$ with
$$
       \|D F(n)-\xi_{\mathrm{cell}(n)}\|\le \eta_B,
       \qquad \eta_B=(B/N)X^{o(1)},\qquad D=X^{o(1)}            \tag{7}
$$
for a positive integer $D$. This includes (6) since $A/N\asymp\eta$.
Here and below $B$ denotes a size parameter. Suppose every element of
$S$ is assigned a simple prime factor $q$ coprime to $g$ in a common
dyadic range $q\asymp R\ge X^{c_0}$ with $c_0>0$ fixed, and
$$
        B'=B/R,\qquad K'=B'\tau/H\ge X^{c_1},
                         \qquad B\ll X^{.8-10\delta}
$$
with $c_1>0$ fixed. Then we have a set $S'$ satisfying (7) at
scale $B'$ with new targets and a new multiplier $X^{o(1)}$.
Its elements are quotients $b=n/q$ from the chosen factorizations.

Indeed for any such factor we have
$$
                 F(q b)=q F(b)+l H\varphi(gb)/Q .
$$
Use the same cell partition on $b$. For fixed $b$-cell and $q$,
the products $b q$ lie in at most two product cells, so split them
accordingly. There are $O(R H/\tau)$ groups. Cauchy on the counts
gives at least
$$
             B^2\tau/(RH)\cdot X^{-o(1)}
                  = B' K' R X^{-o(1)}
$$
triples $(b,b',q)$ where both quotients are in the same cell and
both products are in the same cell of $S$, with the indicated
assignments. There are $O(B'K')$ possible quotient pairs. Hence
at least $B'K' X^{-o(1)}$ such pairs have $R X^{-o(1)}$ common
values of $q$. On each such pair, since $q$ is simple and coprime
to $g$,
$$
 \left\|qD(F(b)-F(b'))+
              DlH(\varphi(gb)-\varphi(gb'))/Q\right\|\le 2\eta_B.
$$
Use the inverse fact and pigeonhole its multiplier over the pairs.
For a common positive integer $D'=X^{o(1)}$ we keep
$B'K'X^{-o(1)}$ pairs with
$$
 \begin{aligned}
   \|D'(F(b)-F(b'))\|&\le (\eta_B/R)X^{o(1)},\\
   \|D'lH(\varphi(gb)-\varphi(gb'))/Q\|&\le\eta_B X^{o(1)}.
 \end{aligned}                                              \tag{8}
$$
The first inequality supplies (7) at the new scale by choosing
a maximizing center $b'$ per cell as in §3.

Start with $B=A$ and, while $B>X^{.6-\delta}$, remove a
simple prime $q>X^\epsilon$ from each remaining element, pigeonholing the
dyadic range. Whenever such a step is necessary,
$p\ll X^{.4+\delta}$ by the initial product size, hence
$p<X^{.4-3\delta}$ by the selection, so $q\le 2P_1\ll X^{.4-3\delta}$.
Consequently each new size parameter is $\gg X^{.2+2\delta}$.
The small-prime part restriction ensures existence of each
such prime, and the iteration is bounded in terms of $\delta$.

At the resulting scale remove **one last** prime
$q\in[X^{\epsilon^2},X^\epsilon]$, which is still present.
Write $U$ for the size parameter after this final removal and
$L=U\tau/H$. Then
$$
      U\ll X^{.6-\delta},\qquad L\gg X^\delta,
$$
including the case of no earlier removals, when
$L\gg X^{10\delta-\epsilon}$. The second pair inequality in (8)
gives at least $ULX^{-o(1)}$ pairs $b,b'\asymp U$ in the
same cell, obeying all the inherited restrictions and
$$
   \|\alpha(y(b)-y(b'))\|\le \lambda,
   \quad \alpha=\frac{D' |l| H\varphi(g)}Q,\quad
   \lambda=(U/N) X^{\epsilon+o(1)},\quad D'=X^{o(1)}.         \tag{9}
$$
Every such $b$ keeps the original small mark $q_0$. The
arbitrary additive frequency $\beta$ has disappeared.

## 5. Counting the remaining pairs

### The three longer denominator ranges

Write $J=\log_X Q$ and $\omega=\log_X|l|\in[0,.0001]$.
Then $\alpha=X^{h_*+\omega-J+o(1)}$. Let $Q_1$ be its reduced
denominator. Since $v_2(D' H\varphi(g))=o(m)$,
$$
    Q\ge Q_1\ge Q X^{-\omega-o(1)}\ge X^{.0399-o(1)}.
$$
First suppose
$$
               .2+\delta/2\le\log_X Q_1\le .6-\delta/2 .
$$
At each fixed $b'$ count ordinary integers $y\ll U$ in (9),
ignoring the cell restriction on $b$.
Full periods and a final partial period give at most
$$
       O((1+U/Q_1)(1+\lambda Q_1))
$$
integers. Divide by $L=U\tau/H$ and use $H/\tau\ll X^{.2}$.
The four costs are bounded by a constant times
$$
        L^{-1}+X^{.2}/Q_1+X^{.2}\lambda
                         +X^{.2}\lambda Q_1/U.
$$
Each saves a fixed power by $U\ll X^{.6-\delta}$, the two
bounds on $\log_X Q_1$ and $\epsilon\ll\delta$. The subpower preimage
bound contradicts the required number of pairs.

Next suppose $\log_X Q_1>.6-\delta/2$, so
$J-\omega>.6-\delta/2-.0001$. If $J-\omega\le.6+h_*-\delta/2$,
repeat this argument
using the small positive real increment $\alpha$ instead.
The integer count is
$O((1+U\alpha)(1+\lambda/\alpha))$ by counting the integer
levels crossed. Equivalently replace $Q_1$ by $1/\alpha$
in the preceding four costs. The same margins apply.

If $J-\omega>.6+h_*-\delta/2$, then $U\alpha\ll X^{-\delta/2+o(1)}$.
Hence (9) implies
$$
       |y(b)/b-y(b')/b'|
           \ll\tau+\lambda/(U\alpha)\ll X^{-.004}
$$
since $J\le.94+o(1)$ and $\epsilon<10^{-5}$.
For fixed $b'$ and each such $b$, set
$$
    T_*=\prod_{q\mid b,\ q\nmid g,\ q\le X^\gamma}q
          \le X^{\delta/10}.
$$
Then $T_*$ is coprime to $H$ and
$y(b)/b=\varphi(T_*)/T_*+O(m X^{-\gamma})$. Write
$T_*=d q_0$ using the reserved simple mark. At fixed $d$
there can be at most one possible $q_0$. Indeed,
$\varphi(d)/d\gg1/m$ by Mertens, so different marks separate
$(\varphi(d)/d)(1-1/q_0)$ by $\gg X^{-2\gamma/3}/m$,
too large for the preceding errors. The divisibility
$d q_0\mid b$ costs $O(L/(d q_0)+1)=O(L/(d q_0))$ possibilities
in the cell of $b'$ since $L\gg X^\delta$. Summing over $d$
gives $O(Lm X^{-\gamma^2})$ possibilities at each $b'$,
contradicting (9) again.

### Short denominators

Finally $\log_X Q_1<.2+\delta/2$ implies $\lambda Q_1=o(1)$.
Thus (9) forces $Q_1\mid y(b)-y(b')$. This power of two exceeds
$X^{.0398}$, so
$y(b)\equiv y(b')\pmod{2^K}$ with $K=\lfloor\kappa m\rfloor$,
where $\kappa>0$ can be arbitrarily small fixed in terms of
$\gamma$.

We detail the use of [Interior Pair §5](paired-intact-interior-pair.md#5-short-denominators-at-jle-m2).
Write $b=q_0 a$ and split by the dyadic size $P_0$ of the
simple reserved prime $q_0$, and by
$r_0=v_2(q_0-1),\ s_0=v_2(y(a))$. By Cauchy on the counts
in each cell and each residue of $y(b)$ it suffices, at polynomial
cost in $m$, to use pairs in the same piece. The exact label
is $(q_0-1)y(a)$, and $K'=K-r_0-s_0\ge K/2$ eventually.
Enlarge to all integer pairs $q_0\asymp P_0$, $a\asymp V=U/P_0$
with the same valuations and prime to $H$, retaining the formal
label. As there, multiplicative character orthogonality and a
positive squared-sinc majorant for $|\ln b-\ln b'|\le\tau$
bound the pair count in one piece by
$$
    \ll \frac{\tau}{\varphi(H)\varphi(2^{K'})}
        \sum_{\chi\bmod H,\ \psi\bmod2^{K'}}
          \int_{|t|\le1/\tau}
           |P_{\chi,\psi}(t) B_{\chi,\psi}(t)|^2\,dt ,
$$
with
$$
 \begin{aligned}
 P_{\chi,\psi}(t)&=\sum_{q_0}\chi(q_0)
          \psi((q_0-1)/2^{r_0})e(t\ln q_0),\\
 B_{\chi,\psi}(t)&=\sum_a\chi(a)\psi(y(a)/2^{s_0})e(t\ln a).
 \end{aligned}
$$
The normalized mean over $\chi$ of the $|B|^2$ integral is
$O(V/\tau+V^2m/H)\ll V^2m/H$, by summing $O(V/|a-a'|)$
over distinct congruent pairs and using $V\tau/H\gg X^\delta/P_0$.

For $\psi$ with conductor below $2^{K'/2}$ use $|P|\ll P_0$,
since their proportion saves a power of $X$. Otherwise let the
conductor be $2^I$. Split the $q_0$ sum by residue modulo
$E=2^{I+r_0}\le 2^K$. Apply
[Activation (10)](paired-intact-activation.md#6-a-character-sum-on-a-short-interval)
to the odd part of $\chi$, with parameter $\theta=\gamma^2$.
Indeed $P_0\ge X^{\gamma^2}/2$, $2\pi/\tau<X^{.061}$, and
the odd part of $H$ is squarefree supported through $2m^3$.
Choose $\kappa$ sufficiently small for (10) and below half its
fixed saving exponent, so summing over residues leaves a power
saving. The principal integrals cancel on pairing each allowed
residue with its translate by $E/2$. This preserves the dyadic
part of $\chi$ since $v_2(H)\le3$, keeps the valuation $r_0$,
and flips the sign of the primitive character modulo $2^I$
on the odd quotient by primitivity. Thus in all cases the
displayed pair count saves a power over $U^2\tau/H=UL$,
as needed.

This exhausts the denominators, proving (4) for $c\ge X^{a_*}/g$.

## 6. The giant-prime range

Now suppose $c<X^{a_*}/g\le X^{.22}/g$, so $p>X^{.78}$ and $p>c,g$.
Assume we have a sequence contradicting (4) in this range
as at the end of §2.

### Inverse statements for the two Vaughan sums

Fix $c$ and set
$$
 K_c=N/c,\qquad Y_c=X/(gc),\qquad
 F_c=l H(Cc-\varphi(gc))/Q+\beta c .
$$
Then the phase as a function of $p$ is $(F_c/H)p$ plus
a constant and $p$ ranges in a single unit class modulo $H$
in an interval of length $O(\tau Y_c)$. Write $U_0=\lfloor X^{.268}/g\rfloor$.
Apply the [Vaughan identity](paired-intact-slot-rank.md#3-a-single-very-large-prime)
$$
 \Lambda=\mu_{\le U_0}*\log-\mu_{\le U_0}*\Lambda_{\le U_0}*1
                +\Lambda_{\le U_0}+\mu_{>U_0}*\Lambda_{>U_0}*1
$$
to the sum with weights $\Lambda(p)/\ln p$. Thus the product
interval stays common in the later Mellin inversion. The third
term misses the interval. In the first two terms (Type I)
fix the product $w\le U_0^2$ before the log or constant
factor. In the last term (Type II) use variables $a,b>U_0$
with coefficients $\mu(a)$ and
$\sum_{d\mid b,\ d>U_0}\Lambda(d)\le \ln b$.
The prime powers cost $O(\sqrt{Y_c}m^2)=o(K_c X^{-.05})$ per
$c$. All coefficients in the Type I and Type II sums are bounded
by powers of $m$, and each sum has absolute bound $K_c X^{o(1)}$
by divisor multiplicity. Thus after dyadic subdivision a
contribution $NX^{-o(1)}$ requires at least $AX^{-o(1)}$
values $c\asymp A$ with an individual sum of size $K_c X^{-o(1)}$.

In Type I this implies, for some positive integer $d=X^{o(1)}$,
$$
                   \|d F_c\|\le X^{o(1)}/K_c.                \tag{10}
$$
Indeed, for initial product $w\asymp R\le U_0^2$, the remaining
variable lies in one progression and partial summation gives
the bound $m^{O(1)}\min(K_c/R,1/\|w F_c\|)$ per product,
including its multiplicity. Hence $R X^{-o(1)}$ products satisfy
$\|w F_c\|\le (R/K_c)X^{o(1)}$. Use §3 since $R/K_c\ll X^{-.044}$.
On a subsequence with $R=X^{o(1)}$ simply take one such $w$ as $d$.

In Type II it implies
$$
              \|d H F_c\|\le H X^{o(1)}/(\tau K_c).           \tag{11}
$$
Write $p=a b$ in the integer convolution with
$a\asymp A_1$, $b\asymp A_2$, $A_i\gg U_0$,
$A_1 A_2\asymp Y_c$. Set $T_i=\tau A_i/H\gg X^{.068}$.
A reciprocal log weight on $a b$ may be separated on each box
at cost $m^{O(1)}$ by the identity
$1/\ln(a b)=\int_0^\infty a^{-s}b^{-s}\,ds$,
normalizing the two weights by the lower endpoints of their
ranges. By Cauchy in $a$, a pair $b,b'$ with a common $a$
has $b-b'=H v$, $|v|\ll T_2$, and the remaining $a$ sum
is bounded by $O(\min(T_1,1/\|H F_c v\|))$. There are
$O(A_2)$ pairs per $v$. Thus a large sum requires
$T_2 X^{-o(1)}$ values of $v$ with
$\|H F_c v\|\le X^{o(1)}/T_1$ by $K_c^2\asymp A_1 A_2 T_1 T_2$.
Use the inverse statement of §3 and
$T_1 T_2\asymp\tau K_c/H$ to get (11).

### Elimination via the small prime

In either case pigeonhole a common $d$ and a dyadic range
$q\asymp R$ of the first simple mark
$X^{\epsilon^2}\le q\le X^\epsilon$ in $c$. Write $c=q n$,
$n\asymp B=A/R$. Since the second mark stays in $n$,
$B\gg X^{\gamma^2}$. For at least $B X^{-o(1)}$ values of $n$
there are $R X^{-o(1)}$ choices of $q$. Use
$$
                F_{q n}=q F_n+l H\varphi(gn)/Q
$$
and apply the inverse fact of §3 directly to the affine function
of $q$, with no cell condition on $n$. Pigeonholing the new
multiplier gives at least $B X^{-o(1)}$ values $n$ satisfying
$$
          \|\alpha y(n)\|\le\lambda,\qquad
          \alpha=d' |l| H^i\varphi(g)/Q,\quad d'=X^{o(1)},
$$
where
$$
   (i,\lambda)=(1,(A/N) X^{o(1)})\quad\text{in Type I},\qquad
   (i,\lambda)=(2,(AH/(\tau N)) X^{o(1)})\quad\text{in Type II}.
$$
Here $y(n)$ has the subpower preimage bound and valuation bound of §2.

In Type I $\lambda\le X^{-.58+o(1)}$, so $J=\log_X Q\le.57$
forces exact divisibility, impossible by $v_2(y(n))=o(m)$
and $v_2(l)\le.0001\log_2 X$ while $j\ge.04m$.
Above $.57$ we have $\alpha B\le X^{h_*+\omega+.22-J+o(1)}=o(1)$
and
$$
      \lambda/(\alpha B)
        \le X^{\epsilon+J-.8-h_*+o(1)}\le X^{-.004}.
$$
But $y(n)\gg B/m$, also impossible.

In Type II $\lambda\le X^{-.38+o(1)}/g^2$, so $J\le.37$
is again impossible. For $.37<J\le.52$ we have
$\alpha=X^{2h_*+\omega-J+o(1)}/g\ll X^{-.08}$,
$\lambda/\alpha=o(1)$. Hence counting integer values
near the successive levels costs
$O((1+\alpha B)(1+\lambda/\alpha))\ll1+B X^{-.08}$,
contradicting the number of $n$ even after preimages.
For $.52<J\le.887$ we have
$\alpha B\le X^{2h_*+\omega+.22-J+o(1)}=o(1)$ and
$$
           \lambda/(\alpha B)\le
               X^{\epsilon+J-.6-2h_*+o(1)}\ll X^{-.001}.
$$
This is impossible as in Type I.

## 7. The remaining real twist on Type II

For $.887<J\le.94+o(1)$, return to (11) on the dense
set of $c$. Since $H^2 C/Q$ and $H^2g/Q$ are both
$O(X^{2h_*-.887+o(1)}/g)$, we have
$$
                \|d H\beta c\|\ll (A/g) X^{2h_*+\omega-.887+o(1)} .
$$
The right side is power small. Apply §3 to $c$ and conclude
$$
           \beta=a_0/(d_1 H)+\theta,
  \quad d_1=X^{o(1)},\qquad |\theta|\le X^{h_*+\omega-.887+o(1)}.       \tag{12}
$$
Here $a_0,d_1$ are integers with $d_1>0$. The same decomposition
applies on the entire box, including every cofactor.

Treat the full Type II sum on the given dyadic box, before
discarding any $c$ by size of its individual sum. The real
phase at $c,a,b$ can now be written as a constant depending only on $c$
and
$$
      \left(\frac{l(Cc-\varphi(gc))}{Qc}+\frac\theta H\right)c a b .
$$
The extra rational weight at $w=ab$ is
$$
     L_c(w)=\mathbf1_{cw\equiv x\bmod H}
                      e\left(a_0(cw-x)/(d_1 H^2)\right).       \tag{13}
$$

Split $a,b$ by $u=(a,d_1),v=(b,d_1)$ respectively, writing
$a=u a', b=v b'$. Discard $uv$ not prime to $H$.
Put $g_0=(uv,d_1)$, $D=d_1/g_0$, $v_0=uv/g_0$.
Then $(a'b',D)=1$ because $D\mid d_1/u,d_1/v$.
The restrictions on $a',b'$ are separate, and the function
$L_c(uv w')$ on units $w'=a'b'$ modulo $D H^2$ has support
on one class modulo $H$. Under $w'\mapsto w'(1+DH t)$,
its multiplier is
$$
       e(a_0 c v_0 w't/H)=e(a_0 x\bar g_0 t/H)
$$
on this support. In particular the restriction to the kernel
of reduction from units modulo $DH^2$ to units modulo $DH$
is the **same character for every $c$** in the Fourier
expansion. More precisely all characters with nonzero
coefficients restrict to this character, by translating
in their coefficient formula. They therefore lie in one
coset $\chi_0\chi$, with $\chi$ ranging over characters
modulo $DH$ and fixed $\chi_0$ modulo $DH^2$ for this
$u,v$. Choose a representative from any nonzero coefficient
if needed. All coefficients have size at most $1/\varphi(H)$
by the support and CRT. Absorb $\chi_0(a')$ and $\chi_0(b')$
in the separate weights before any character mean square.
There are only $X^{o(1)}$ choices of $u,v$.

Use a smooth cutoff $w_*(y)$ for the common interval of
$y=c a b$, with log-coordinate edge width $\tau X^{-.0002}$
and derivatives of order $k$ bounded by $O_k((X^{.0002}/\tau)^k)$
in this coordinate. The error is $O(N X^{-.0002+o(1)})$
by counting rows and divisor multiplicities, before character
expansion. Fix $Z$ at the left endpoint of the full row interval
in $W$, so $Z\asymp X/g$. Define
$$
 \lambda_c=2\pi Z\left(\frac{l(Cc-\varphi(gc))}{Qc}
                               +\frac\theta H\right),
  \qquad
 \widehat w_c(t)=\int w_*(y)\exp(i\lambda_c y/Z)y^{-it}\frac{dy}{y}.
$$

By (12), $|\lambda_c|\le X^{.1131+o(1)}$. We have
$|\widehat w_c|\ll\tau$ and its integral outside
$|t-\lambda_c|\le X^{.058}$ is negligibly small even after
any polynomial cost in $X$. Indeed write $s=\ln(y/Z)=O(\tau)$,
remove the linear modulation, and integrate by parts against
$\exp(-i(t-\lambda_c)s)$. Derivatives of order $k\ge1$ of the
remaining exponential and cutoff cost $O_k(X^{.0577 k})$
since $|\lambda_c|\tau\le X^{.1131+h_*-.2+o(1)}\ll X^{.0577}$ and
$|\lambda_c|\ll X^{2\cdot.0577}$. Thus we may keep only
$|t|\le X^{.115}$ and the stated localization. At each fixed
$t$ there are $O(A X^{-\epsilon^2})$ retained $c$ in this
localization. Write $c=q n$ with the first mark as before,
fix $n\ll A X^{-\epsilon^2}$, and note distinct $q$ separate
the center by
$$
    \gg \frac{Z \varphi(gn)}{Qn}X^{-2\epsilon}
             \gg X^{.06-2\epsilon-o(1)} .
$$
Here the real shift from $\theta$ is common to all the centers.

After Mellin inversion the inner cofactor sum has the form
$$
       \sum_c b_c\,a_{c,\chi}\,c^{it}\widehat w_c(t)
              \ll \tau A X^{-\epsilon^2}/\varphi(H)
$$
on this localization, with $|b_c|\le1$ and $a_{c,\chi}$
the coefficient of $\chi_0\chi$ in (13) for the given $u,v$.
The factor $(uv)^{it}$ is common. The remaining weights at
$a',b'$ are independent of $c$, and after the common
$\chi_0$ has been absorbed their dependence on $\chi,t$ is
only through $\chi(n)n^{it}$ at their respective arguments.
For either of the two long polynomials in the remaining
weights $a',b'$ use the elementary bound, $T=X^{.115}$,
$M=DH$ and $V$ its dyadic scale,
$$
   \sum_{\chi\bmod M}\int_{-T}^T
       \left|\sum_{n\asymp V}\alpha_n\chi(n)n^{it}\right|^2dt
                  \ll (MTV+V^2 m) X^{o(1)}\ll V^2 X^{o(1)} .
$$
Indeed $|\alpha_n|\le X^{o(1)}$ and $V\ge X^{.268-o(1)}/g
\gg MT$. Use ordinary character orthogonality and bound
the integral for distinct congruent inputs by
$O(V/|n-n'|)$. Thus Cauchy in $\chi,t$ now gives
$$
      \ll \frac{\tau A A_1 A_2}{\varphi(H)}
                         X^{-\epsilon^2+o(1)}
         \ll N X^{-\epsilon^2+o(1)} .
$$
The reciprocal logarithm on $ab$ can again be separated as
above without changing these bounds. This contradiction
finishes the giant branch with arbitrary real twist and proves (4).

## 8. Records and consequences for the paired comparison

Apply the [record expansion](paired-intact-interior-pair.md#9-the-record-expansion)
with its size parameter tending to infinity and $o(m)$, but
large enough that the log cost in §1 is little-oh of it.
Its conclusion is an expansion of a bounded record table
into $X^{o(1)}$ bounded terms on residue classes, of total
absolute weight $X^{o(1)}$, with $o(1)$ error in row mean
absolute value. We can use the row $r$ as a free additional
argument of the table. Each term evaluates $B_R(r)$ at a
fixed candidate record value $R$. Give impossible candidates
the zero function. The coefficients are counted absolutely
even before combining these evaluations. Expand each
$B_R$ into its given row frequencies and each progression
indicator into row characters with coefficient sum one.

Apply (4) to the resulting terms on the retained set at fixed
$\delta$. Pay the record expansion error and all the excluded
mass on $\mathcal P$ using the original bound one. Sending
$\delta\downarrow0$ gives (1) for $T=V$. Since
$\varphi(z)=CW-\chi_P(g)-V(z)$, the same argument with
an extra linear twist proves the totient version.

By [Large Factor (1)](paired-intact-large-factor.md#1-statement)
the complementary mass is
$$
  \Pr(\mathcal P^c)=\mathcal D\!\left(
       \frac{1-\log_X g}{.2-\log_X g}\right)+o(1)
       \le\mathcal D(5)+o(1).
$$
This uses the theorem uniformly on a compact interval of
cutoff exponents. Its proof starts from the unit progression
conditions in [Large Factor (3)](paired-intact-large-factor.md#2-counting-prescribed-large-factors).
Both strides in §1 satisfy them with $R=H$, repeated prime
powers dividing 8, and all prime factors at most $2m^3$.
The starting row can be arbitrary since only the resulting
interval for $W$ enters those conditions.

This proves the estimate without $\mathbf1_{\mathcal P}$.
For (2) choose a maximizing frequency and a compensating
unit at each record value. To allow an extra $\eta$, first
fix $\delta$ so the excluded mass on $\mathcal P$ has limsup
less than $\eta/2$. The common selection is
precisely the retained rows of §2 for that choice of $\delta$.
Take the exponent for the coefficient sum in §1 smaller than
half the saving in (4).

### A single whole-slot deletion at frequency one

Return to the two original positions, signs and disjoint
lists, with $N\le r<2N$. For $i=0,1$ put
$$
     A_i=D_L(2r)-D_m(i),\qquad
     U_i=A_i-D_\infty(2r)+D_\infty(i).
$$
These $U_i$ are the true omissions. Let $\Delta=\pm V(z)/Q$
with the sign and argument of any one of the four remote
slots at depth $j$. For every $s\ge0$ fixed, let
$J(s)=\int_0^1 |1+s e(t)|\,dt$. We have
$$
 \begin{aligned}
  |\mathbb E_r e(A_i)|
    +s|\mathbb E_r e(A_i-\Delta) B_{\mathcal R}(r)|
   &\le J(s)+(1+s-J(s))\mathcal D(5)+o(1).
 \end{aligned}                                                \tag{14}
$$
In fact this applies to any common phase replacing $A_i$.
Rotate the two means to the positive axis. Their sum with
the indicated weights is at most the mean of
$|1+s e(-\Delta) B_{\mathcal R}(r)|$, after absorbing a constant
rotation in $B$. On $\mathcal P$ replace $\Delta$ here by a fresh
uniform variable on the circle with $o(1)$ error. To see
this, approximate $|1+s w|$ uniformly on $|w|\le1$ by a
fixed polynomial in $w,\bar w$. For each monomial with
unequal powers the row mean on this set is $o(1)$ by (1),
since fixed products of $B$ and $\bar B$ still satisfy the
hypotheses. The equal powers are unchanged. The uniform
average $J(s|B|)$ is at most $J(s)$ by evenness and convexity.
Pay $1+s$ on $\mathcal P^c$. This proves (14).

Finally the signed difference of the omitted and
intact cosine means satisfies
$$
 \mathbb E_r\Re\big(e(U_i)-e(A_i)\big)
    +\inf_B\mathbb E_r|e(A_i-\Delta)-B_{\mathcal R}(r)|
       \ge \rho-\mathcal D(5)-o(1),\qquad
       \rho=\exp(-1/(8\ln2)).
$$
Here the infimum uses any prescribed uniform subpower
budget in §1. By [Poisson (1)](paired-poisson.md#1-statements)
we have $\mathbb E_r e(U_i)=\rho+o(1)$. Indeed the remote
tail enters with a minus sign, and the reference correction
$D_\infty(i)-D_m(i)$ is $O(1/\ln m)$. For the latter, up to
depth $3m$ use
$V(y)\le y\sum_{q\mid y,\ q>P}1/q\ll y/\ln m$
for $y\le 5X$, counting at most $\ln(5X)/\ln P$ such primes.
Beyond $3m$ use $V(y)\le y$. Apply (1) without the prime
restriction to $e(\Delta)B_{\mathcal R}(r)$ and then the
triangle inequality. The estimate leaves open whether the
deleted list has a good predictor of this kind. Without that
information it gives no positive lower bound on the signed
difference alone.

## 9. Larger harmonics away from dyadic aliases

Fix any $0<\zeta<.04$. All conclusions of §1 hold for the
following larger set of nonzero integers, again with a common
selection. Recall $h_*=.1/\ln2$. Require
$$
       |l|\le X^{.4-h_*-\zeta},\qquad j-v_2(l)\ge\zeta m .
                                                               \tag{15}
$$
In particular this covers **all** harmonics of size
$1\le|l|\le X^{.04-\zeta}$ throughout the depth range.
A restriction at powers of two is needed, since $l=2^j$
would give a constant phase.

Here are the changes in the proof. Take $\delta<\zeta/4$
in §2. Sections 3–4 use no size or valuation bound on $l$.
Write $\omega=\log_X|l|$ as in §5. The reduced denominator
$Q_1$ in that section now satisfies $Q_1\ge X^{\zeta-o(1)}$
by (15). This suffices in the short case on reducing the
choice of $\kappa$ to be less than $\zeta/2$. In the case
$\log_X Q_1>.6-\delta/2$ we have
$$
      J-\omega-h_*>.2+\zeta-\delta/2 .
$$
Thus $1/\alpha=X^{J-\omega-h_*+o(1)}$ still clears the
required lower threshold. The argument for the very largest
$J-\omega$ uses only $J-\omega\le.94+o(1)$. This proves (4)
on the larger set in the bilinear range.

In §6 the inverse and elimination steps through
$\|\alpha y(n)\|\le\lambda$ are unchanged. Let $Q_2$ be the
reduced denominator of this $\alpha$ in either type.
Then $X^{\zeta-o(1)}\le Q_2\le Q$. Counting integers
$y\ll B$ by complete and partial periods, then dividing
by $B$, gives
$$
       \ll B^{-1}+Q_2^{-1}+\lambda+\lambda Q_2/B .
$$
Here $B\gg X^{\gamma^2}$. In Type I use this bound for
$J\le.7$, since
$\lambda Q_2/B\le X^{J-.8+\epsilon+o(1)}$.
In Type II use it for $J\le.59$, since
$\lambda Q_2/B\le X^{J-.6+\epsilon+o(1)}/g$.
All four costs save powers, a contradiction after the
subpower bound on label preimages.

For Type I at $J>.7$,
$\alpha B\le X^{h_*+\omega+.22-J+o(1)}=o(1)$.
Also $\lambda/(\alpha B)\le X^{\epsilon+J-\omega-.8-h_*+o(1)}$
still saves a power, which is impossible. In Type II
for $J>.59$ we have
$\alpha\le X^{2h_*+\omega-.59+o(1)}\ll X^{-.04}$.
As long as $J-\omega\le.52$,
$\lambda/\alpha\le X^{J-\omega-.38-2h_*+o(1)}/g=o(1)$.
Use the real count $O((1+B\alpha)(1+\lambda/\alpha))$
as in §6. For $.52<J-\omega\le.887$ we have
$\alpha B=o(1)$, while
$\lambda/(\alpha B)\le X^{\epsilon+J-\omega-.6-2h_*+o(1)}$
saves a power, again impossible.

Finally $J-\omega>.887$ gives
$|l|H^2g/Q\le X^{2h_*-.887+o(1)}/g$. The argument in §7
then gives $|\theta|\le X^{h_*-.887+o(1)}$ and
$|\lambda_c|\le X^{.113+o(1)}$. The spacing of the real
centers only improves with $|l|$. Everything else in §§7–8
is unchanged. The saving and the admissible coefficient
budget can depend on $\zeta$.
