# A shrinking real window at rough shifted primes

Use the notation of [the scaled ratio problem](scaled-ratios.md).
Fix $m\ge1$, $F=2^m$, and a roughness exponent $0<\lambda<1/4$.
At each odd prime $r$ allow all residues modulo $r$ except
$0,F$. At any fixed finite set of odd primes one may instead
prescribe one allowed residue at each prime. Put $u_2=0$ and set
$$
 \mathcal V(u)=\sum_{j\ge1}2^{-j}
            \prod_{r:\ u_r=-j\bmod r}(1-1/r),\qquad
 V_*=\sup_u\mathcal V(u)
$$
over all such assignments. Products denote limits of successive
finite products. With the five prescribed residues in
[the scaled ratio theorem](scaled-ratios.md), $V_*\ge U$ there:
every remaining prime $r\ge17$ can avoid the first twelve shifts.

**Theorem.** Fix any compact set $\mathcal K\subset(0,V_*)$.
There is a $c>0$ such that, uniformly for $\rho\in\mathcal K$,
$\exp(-c\sqrt{\ln X})\le\Delta=o(1)$ and either sign, there are
$$
                         \gg \frac{X\Delta}{(\ln X)^2}            \tag{1}
$$
primes $p\equiv3\bmod8$ satisfying all the following conditions.
Write $t=Fp$, $a_n=\varphi(n)/2$,
$s_n=\sum_{j\ge1}2^{-j}a_{n+j}$ and $V_t=2s_t/t$. Then
$$
 \begin{gathered}
 t\in[2.46X,2.51X],\qquad
 t\ \text{has all the prescribed residues},\\
 r\mid (p-1)/2\quad\Longrightarrow\quad r>X^\lambda
                                      \qquad(r\text{ prime}),\\
 F\mid a_{t-j}\quad(1\le j\le m),\qquad
                0<\pm(V_t-\rho(1-1/p))\le\Delta.              \tag{2}
 \end{gathered}
$$

Thus for positive coprime $A,B$ with $A$ odd, $B<2A$ and
$\rho=B/(4A-2B)\in\mathcal K$, these primes give
$$
 \begin{aligned}
 A A_m(t)-B A_m(t-1)&\equiv F/2\pmod F,\\
 0<\pm(A s_t-B s_{t-1})&\le (2A-B)X\Delta,
 \qquad A_m(i)=\sum_{j=0}^{m-1}2^j a_{i-j}\pmod F .
 \end{aligned}
$$
Indeed $a_t=(F/2)a_p$ with $a_p$ odd, and
$4(A s_t-B s_{t-1})/((2A-B)t)=V_t-\rho(1-1/p)$ by the tail
recurrence. The [two-position sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives odd current pairing at $\gg X/\ln X$ legal depths per
pair, using a current prime $3\bmod4$ at $t-K$.

The upper endpoint $V_*$ bounds every possible limit of $V_t$
under the prescribed residues and roughness. Indeed for primes
$r\le X^\lambda$ the actual residues are allowed for large $X$.
At all larger primes we can take allowed residues avoiding
the first $\lfloor X^\lambda/2\rfloor$ forward shifts. This
can only increase those terms after replacing each $(t+j)/t$
by one, at total cost $O(1/X)$ for this replacement. The
remaining tail is negligible. No assertion at equality is needed.

## 1. Separate the two prime ranges

Fix an integer $J_0$ such that $2^{-J_0}<(V_*-\max\mathcal K)/4$,
taking $\mathcal K$ nonempty. By Dirichlet's theorem choose
distinct fixed primes $r_j>F+m+J_0$ for $1\le j\le m$, outside
the prescribed set and $1\bmod 2F$. Add the conditions
$t\equiv j\bmod r_j$. They are allowed since $0<j<F$ and
force $F\mid a_{t-j}$ even if $r_j^2\mid t-j$. They cannot
decrease any of the first $J_0$ terms at an assignment near
the supremum. Hence the supremum with the added conditions
still exceeds $\max\mathcal K$. Use the enlarged fixed set
from now on.

Put $L=\ln X$, $x=X/F$ and fix
$$
    2<s<\min(3,1/(2\lambda)),\qquad
    z=X^\lambda+1,\qquad D=z^s .
$$
Choose $0<\epsilon<1/1000$ with $\lambda s+5\epsilon<1/2$.
Set
$$
 T=e^{2c\sqrt L},\qquad J=\lceil12\log_2 T\rceil,\qquad
 Y=T^{12},\qquad \mathcal M=8\prod_{2<r\le Y}r .
$$
All fixed primes are below $Y$ for large $X$. On the unit
group modulo $\mathcal M$ use uniform probability $\mathbb E_*$
for the residue of $p$. Let $I$ be the indicator of $p=3\bmod8$
and all allowed conditions on $t=Fp$ through $Y$, including
the fixed ones. Its mean satisfies
$$
            \omega=\mathbb E_* I\asymp 1/\ln Y                   \tag{3}
$$
by Mertens' theorem applied to the product of $1-1/(r-1)$
at the unrestricted odd primes. Conditional on $I=1$, the
residues $t\bmod r$ are independent and uniform on the allowed
sets. We use this independent law at all primes in the limiting
model and write $V=\mathcal V(u)$ for the result.

Use
$$
 V^{(0)}=\sum_{j=1}^J 2^{-j}
                  \prod_{\substack{r\le Y\\r\mid Fp+j}}(1-1/r).
$$
On actual primes in the interval,
$$
        |V_t-V^{(0)}|\ll X^{-1}+2^{-J}+L/Y=o(\Delta)             \tag{4}
$$
by counting the prime factors of each argument. In the
independent model the expected error between $V$ and its
truncation is $O(2^{-J}+1/Y)$ since any large prime affects
a specified term with probability at most $1/(r-2)$.

Use a fixed smooth nonnegative nonzero weight $\psi$ supported
inside $(2.46,2.51)$ and put
$$
     \mathcal P(G)=x^{-1}\sum_{p\ \mathrm{prime}}(\ln p)
                                    \psi(p/x)G(p).
$$
The records through $Y$ keep the full small residues as in
[the prime transfer estimate](prime-transfer.md#2-a-comparison-by-maximum-fourier-coefficient),
and at each remaining odd prime the hit, if any, among $p=1$
and the $J$ classes $Fp=-j\bmod r$. Coincident classes are
merged and nonunit classes omitted. Keep the residue modulo
eight in place of four, at a constant factor in the cutoff.
For **any** record function $|G|\le1$, the polynomial
construction there, with exponent two, supplies $P_G,B_G$ with
$$
        |G-P_G|\le B_G,\qquad \mathbb E_* B_G\ll e^{-2J},        \tag{5}
$$
both supported on characters of conductor at most
$\exp(O(J\ln Y))\le x^\epsilon$ for small enough $c$.
We can use any fixed additional small primes as full records,
since eventually they are already in the fully recorded range.
By [summability of primitive twists](prime-transfer.md#1-a-summable-estimate-for-primitive-twists),
any polynomial with conductors through $x^{1/100}$ has prime
average bounded by a constant times its maximum absolute
Fourier coefficient. In particular
$$
 |\mathcal P(G)|\ll e^{-2J}
            +\max_\chi|\mathbb E_* G\overline\chi|,             \tag{6}
$$
where even the maximum over **all** characters suffices.

## 2. A uniform twist bound

We claim that for $|\xi|\le T$,
$$
 \max_{\chi\bmod\mathcal M}
      |\mathbb E_* I e(\xi V^{(0)})\overline\chi|
                   \ll\omega(1+|\xi|)^{-4},\qquad
 e(u)=\exp(2\pi i u).                                           \tag{7}
$$
Condition on $I=1$. Assume $t_1=|\xi|$ is sufficiently large.
In this conditional law truncate further at
$J_1=\lceil12\log_2 t_1\rceil$, $Y_1=t_1^{12}$. Even after
twisting, the expected phase error is $O(t_1^{-10})$, by
the independent-model estimate following (4). Take a band
$t_1^\alpha<r\le t_1^{1/2}$ for sufficiently small fixed
$\alpha>0$. Every prime here exceeds $2J_1+F+2$ and the
fixed primes. Thus at each one there are $J_1$ distinct
allowed hits and all remaining allowed residues are blanks.

If the local character at a band prime $r$ is nontrivial,
the sum over blank residues has magnitude at most $J_1+1$.
Indeed the complete unit sum vanishes and we omitted only
$p=1$ and the $J_1$ hits. Each hit has character of modulus
one. Averaging first over all the nontrivially twisted band
primes, grouping by hits and blanks, therefore bounds the
modulus of the conditional expectation by
$$
               \prod_{r}\frac{2J_1+1}{r-2}.
$$
Here the product is only over those twisted band primes.
The reason is that the truncated phase is constant on every
joint record. Thus if there are at least $\lceil20/\alpha\rceil$
such primes we have $O(t_1^{-10})$ already. Otherwise remove
these boundedly many primes from the band.

For the remaining case we detail the
[marked prime calculation](gap-two.md#2-fourier-decay).
By Mertens' theorem we can make the remaining reciprocal sum
exceed $60$. Fix all residues outside the band retained, so
the character is fixed. A specified hit has probability
$1/(r-2)$, and weight $w_r=1/(r-2-J_1)$ relative to a blank.
Put $j_0=\lfloor(\log_2 t_1)/4\rfloor$. For each fixed $l$ the
probability of fewer than $l$ occupied shifts among the first
$j_0$ is
$$
 O_l(j_0^l)\exp(-60(j_0-l))=O_l(t_1^{-10})
$$
by a union bound over the exceptions. The total number of
hits is $O_\alpha(\ln t_1)$ outside probability $O(t_1^{-10})$
by the binomial moment bound for independent indicators of
mean $O_\alpha(\ln t_1)$ in total.

At each of the first $l$ occupied early shifts mark one of
its primes uniformly. Temporarily turn the marked primes into
blanks. Given the selected shifts and the remaining record,
restoring a prime at $j$ contributes
$$
           w_r e(-v_j/r),\qquad v_j=\xi 2^{-j}F_j^{\rm rest},
$$
with $F_j^{\rm rest}$ the Euler product before restoration.
No restored prime affects another shift. The marking weights
are at most one and depend only on the hit counts, independently
of the distinct labels restored. Mertens' product bound gives
$t_1^{3/4}/(C_1\ln t_1)\le |v_j|\le t_1$.

For some $0<\beta<\alpha/2$ each factor sums to $O(t_1^{-\beta})$
over available labels by [the reciprocal prime estimate](carry-density.md#2-an-exponential-sum-over-primes)
and partial summation on dyadic pieces. Indeed at scale $P$ in
this band, $|v_j|/P\gg t_1^{1/4}/\ln t_1$ and
$|v_j|/P\le P^{O_\alpha(1)}$. Deleting the twisted primes and
occupied labels and changing $1/r$ to $w_r$ cost
$O_\alpha(t_1^{-\alpha}\ln t_1)$. Expand distinctness by
inclusion-exclusion. A block of $b\ge2$ equal labels costs
$\sum_r w_r^b\ll_b t_1^{-\alpha(b-1)}\le t_1^{-b\beta}$
up to a constant. For each list of shifts the remaining
record probabilities sum to at most one. Thus the full bound
is $O_l(t_1^{-10}+j_0^l t_1^{-\beta l})$. Taking $\beta l>8$
proves (7) with room to spare.

## 3. Positivity on the full open interval

The limiting random variable $V$ has a bounded continuous density
$g$ by the proof of (7) with trivial twist and no outer cutoff.
We show
$$
                         \min_{\rho\in\mathcal K}g(\rho)>0.       \tag{8}
$$
We use the [crossing argument](doubling.md#4-making-the-density-positive)
with a common multiplier on several early shifts.

Write $F_j$ for the Euler product in the $j$-th term of $V$.
For each fixed $N$, the same decay $O((1+|\xi|)^{-4})$ holds
uniformly after either of the following changes.

* Multiply $F_1,\ldots,F_N$ by a common $b\in[0,1]$.
* Prescribe allowed residues at all primes in at most $N$
  additional intervals with total prime reciprocal sum bounded
  by a fixed constant.

Indeed omit the first $N$ positions from the list eligible for
marking, which still leaves $j_0-O(N)$ early positions. In the
second case retain all the prescribed factors exactly through
shift $J_1$, even those at primes above $Y_1$. They cost at most
a constant factor in the Mertens lower bound on each product
and incur no truncation error. Delete these intervals from the
marking band and decrease $\alpha$ in advance so the remaining
prime reciprocal sum still exceeds $60$. The sum over available
prime labels now splits into at most $N+1$ intervals before
deleting occupied labels, so the reciprocal prime estimate still
applies. This gives uniform bounds on the resulting continuous
densities by Fourier inversion.

Fix $\rho\in\mathcal K$. The event $V>\rho$ has positive
probability. Indeed choose a deterministic assignment and a
finite number of terms whose sum exceeds $\rho$ by a positive
margin, possible by the supremum bound after the extra conditions
in Section 1. Prescribe that assignment through a large fixed
prime cutoff $R$. Ignoring primes above $R$ only increases
those terms, and the conditional expected loss on reinstating
these primes is $O(1/R)$, so the claim follows by Markov's
inequality.

Take $N$ with $2^{-N}<\rho$ and write
$V(b)=V-(1-b)H$ where $H=\sum_{j=1}^N2^{-j}F_j$.
Then $V(0)<\rho$. For each outcome with $V(1)>\rho$ we have
$H>0$ and
$$
 \lim_{\eta\downarrow0}\int_0^1
              \frac{\mathbf1_{|V(b)-\rho|<\eta}}{2\eta}\,db
                =\frac1H .
$$
By Fatou's lemma and bounded convergence on the density side,
the integral over $b$ of the density at $\rho$ is positive.
Hence for some $0<b<1$ the density of $V(b)$ at $\rho$ is
positive.

For each $j\le N$ choose a separate consecutive interval of
primes larger than $R>F+N$ with product of $1-1/r$ just below
$b$, taking the shortest such interval from its starting point.
The intervals can be disjoint and beyond all fixed conditions.
The products tend to $b$ as $R\to\infty$ and the reciprocal
sums remain bounded. In the interval assigned to $j$ impose
$u_r=-j\bmod r$, an allowed value. The conditional laws of
$V$ converge weakly to the law of $V(b)$. For any fixed list
of shifts the new factors eventually affect only their intended
terms, while the old random factors removed have mean cost
$O(1/R)$. The geometric tail is uniformly small. By the uniform
decay above the conditional densities converge at $\rho$ as
well. For some fixed intervals the conditional density there is
therefore positive. The conditioning has positive probability,
so by continuity $g$ dominates this density times that probability
at $\rho$. Compactness gives (8).

## 4. The prime average in the shrinking window

By (6) and (7), for $|\xi|\le T$,
$$
     \omega^{-1}|\mathcal P(I e(\xi V^{(0)}))|
                              \ll(1+|\xi|)^{-4},                 \tag{9}
$$
since $e^{-2J}/\omega\ll T^{-4}$. For every fixed $\xi$,
$$
 \omega^{-1}\mathcal P(I e(\xi V^{(0)}))
             \longrightarrow \Big(\int\psi\Big)\mathbb E e(\xi V).
                                                                    \tag{10}
$$
To see this, first take a fixed observable $H$ of finitely many
residues, $|H|\le1$. For large $X$ it is a record function. Take
$R$ fixed beyond these primes and all fixed conditions. In the
polynomial approximation (5) for $IH$, each coefficient at a
character not factoring through $8\prod_{2<r\le R}r$ has size
$O(\omega/R+e^{-2J})$. Indeed such a character is nontrivial
at some $r>R$, where the conditional mean of its local factor
has modulus $1/(r-2)$ by complete unit orthogonality with $p=1$
removed. The coefficient error from (5) is $O(e^{-2J})$.
Primitive summability thus bounds the total prime contribution
of these characters by $O(\omega/R+e^{-2J})$.
The contribution of $B_{IH}$ is $O(e^{-2J})$ by its mean.
The finitely many remaining nonprincipal characters contribute
$o_R(\omega)$ by the prime number theorem for fixed progressions,
since their coefficients are $O(\omega)$. The principal term
is $\omega(\int\psi)\mathbb E(H\mid I=1)+o(\omega)$, with the
expectation in the uniform model. Letting $R$ tend to infinity
proves this fixed-observable limit.

Now truncate $V^{(0)}$ at any fixed $k$ shifts and fixed prime
cutoff $R$ beyond the prescriptions. In the conditional uniform
model the expected absolute error is $O(2^{-k}+1/R)$.
The same bound, plus $O(e^{-2J}/\omega)$, holds in the normalized
prime average by applying (6) to the nonnegative absolute error
times $I$. This gives (10) by passing through the fixed-observable
limit and then letting $k,R$ tend to infinity.

Choose a smooth nonzero $0\le f\le1$ supported inside
$(1/4,1/2)$ for the plus sign, or $(-1/2,-1/4)$ for the minus
sign. Put
$$
                  G=I f((V^{(0)}-\rho)/\Delta).
$$
With $\widehat f(v)=\int f(u)e(-uv)\,du$, Fourier inversion gives
$$
 \begin{aligned}
 \frac{\mathcal P(G)}{\omega\Delta}
 &=\int_{\mathbb R} \widehat f(\Delta\xi)e(-\xi\rho)
             \frac{\mathcal P(I e(\xi V^{(0)}))}{\omega}\,d\xi\\
 &=\Big(\int f\Big)\Big(\int\psi\Big)g(\rho)+o(1)\gg1.           \tag{11}
 \end{aligned}
$$
Indeed the integral through $T$ has the asserted limit by (9)
and (10), uniformly in $\rho$ by $L^1$ convergence before
multiplication by $e(-\xi\rho)$. The rest costs
$O(\Delta^{-1}(\Delta T)^{-3})=o(1)$ since
$\mathcal P(I)\ll\omega$, $\Delta\ge T^{-1/2}$ and $\widehat f$
decays rapidly. We used (8) for the lower bound. Whenever $G>0$
the desired signed inequality in (2) follows from (4) and
$\rho/p=o(\Delta)$.

## 5. Sieving the remaining primes

For squarefree $d\le D$ supported on primes $Y<r<z$, put
$\mathcal P_d(H)=\mathcal P(H\mathbf1_{p=1\bmod d})$. For
any polynomial $H$ on the unit group modulo $\mathcal M$
supported on conductors at most $x^\epsilon$, with Fourier
coefficients of modulus at most two, we claim
$$
 \sum_d\left|\mathcal P_d(H)-\frac{\mathcal P(H)}{\varphi(d)}\right|
                   \ll L/\sqrt Y+x^{-\sigma}                    \tag{12}
$$
for some fixed $\sigma>0$. We adapt the
[progression sieve estimate](scaled-anchors.md#12-sieve-errors-in-the-progression).
In the character expansion of $p=1\bmod d$ the principal
character gives exactly the main term. Any other character has
conductor $g\mid d$ with $g>Y$. Multiplying it by a character
in $H$ of conductor $a$ gives conductor $q=ag$, since
$(d,\mathcal M)=1$. Each primitive character of conductor $q$
determines these factors uniquely by separating the primes
dividing $\mathcal M$ from the others. For each $d$ there is
at most one lift of each factor to its required modulus. The
sampled primes exceed $D$ and $Y$, so passing to primitive
characters does not change their values. The weight of each
such primitive twist in the sum is therefore at most
$$
        2\sum_{\substack{d\le D\\g\mid d}}\frac1{\varphi(d)}
                          \ll L/\varphi(g)
$$
by $\varphi(uv)\ge\varphi(u)\varphi(v)$ and
$\sum_{n\le D}1/\varphi(n)\ll\ln(2D)$. The latter follows by
expanding $n/\varphi(n)=\sum_{h\mid n}\mu^2(h)/\varphi(h)$.

For $q\le x^{1/100}$ the weight is $O(L/\sqrt Y)$ by
$\varphi(g)\gg\sqrt g$, so primitive summability suffices.
For $x^{1/100}<q\le x^\epsilon D\le x^{1/2-3\epsilon}$ use
dyadic ranges $U<q\le2U$. The weight is
$O(L^2x^\epsilon/U)$ since $g\ge q/x^\epsilon$ and
$g/\varphi(g)\ll\ln(2g)$. By
[Vaughan's mean value inequality, Akbary and Hambrook, Theorem 1.2](https://arxiv.org/pdf/1309.2730#page=2)
and partial summation,
$$
 \sum_{U<q\le2U}\sum_{\chi\bmod q}^{*}|\mathcal P(\chi)|
    \ll L^4(1+x^{-1/2}U^2+x^{-1/3}U^{3/2}+x^{-1/6}U).
$$
The star selects primitive characters. Removing higher prime
powers costs $O(U^2x^{-1/2}L^2)$, already covered. After
multiplication by the weight the four terms save a fixed power
of $x$, since $U\ge x^{1/100}/2$, $U\le x^{1/2-3\epsilon}$
and $0<\epsilon<1/1000$. This proves (12).

Apply (12) to both $P_G$ and $B_G$ in (5), whose coefficients
are bounded by two by (5) and $|G|\le1$. In particular
$\mathcal P(B_G)\ll e^{-2J}$ by primitive summability and
$$
        \sum_d\mathcal P_d(B_G)
                   \ll L e^{-2J}+L/\sqrt Y+x^{-\sigma}.
$$
Thus replacing $P_G$ by $G$ **inside the sieve sum** gives
$$
 \sum_d\left|\mathcal P_d(G)-\frac{\mathcal P(G)}{\varphi(d)}\right|
        \ll L e^{-2J}+L/\sqrt Y+x^{-\sigma}=o(\Delta/L).        \tag{13}
$$

Apply Friedlander and Iwaniec, *Opera de Cribro*, Theorem 11.12,
in the [lower linear sieve formulation of Tao, Theorem 2 and (13)](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)
to the nonnegative prime weights defining $\mathcal P(G)$,
with level $D=z^s$, $s>2$ fixed. The forbidden event is
$r\mid(p-1)/2$. It is empty for $r\le Y$ by $I=1$, including
$r=2$ by $p=3\bmod8$. For the other primes below $z$ it is
$p=1\bmod r$, with sieve density $1/(r-1)$. The dimension-one
upper bounds on local products remain valid when the small
primes are deleted, and
$$
        \prod_{Y<r<z}(1-1/(r-1))\asymp\ln Y/\ln z
$$
by Mertens' theorem. Hence (3), (11) and (13) give surviving
mass $\gg\Delta/L$. Each prime contributes $O(L/x)$, proving
(1) since $F$ is fixed.
