# A large odd denominator and an exact midpoint on the same pair

Use $a_i=\varphi(i)/2$, $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$ and
$$
 C_g(j)=\sum_{r=0}^{g-1}2^r a_{j-r},\qquad
 A_g(j)=C_g(j)\bmod 2^g .
$$
For $i<j$ and $g=j-i$ put
$$
 U(i,j)=\frac{C_g(j)}{2^g-1},\qquad
 Q(i,j)=\frac{2^g-1}{\gcd(2^g-1,C_g(j))}.
$$
Thus $Q$ is the reduced odd denominator of $U$, as in
[the experiment on two exterior windows](forward-windows.md#6-finite-calculation).
Use the same $Q$ for the unordered pair. We prove that a
large $Q$, a short exact split and odd current pairing can
occur on one pair at every large scale.

## 1. Two unconditional bounds

Write $J=[2.4X,2.7X]\cap\mathbb Z$, $L=\ln X$, $B=\ln L$ and
$$
              k=\lfloor2B-20\sqrt{2B\ln B}\rfloor-1.
$$
Take a prime center $p$ with a prime partner $q$. The two
possible choices are $(i,j)=(p-1,q-1)$ or $(p,q)$ in $J$.
We seek
$$
 \begin{gathered}
 A_m(i)-A_m(j)\equiv2^{m-1}\pmod{2^m},\quad
 0<g=|i-j|\le H,\quad |s_i-s_j|\le E,\\
            a_{i-K}-a_{j-K}\text{ odd}
     \quad\text{at }\gg X/L\text{ depths }K\in[X,1.05X].       \tag{1}
 \end{gathered}
$$
As in [the same-offset construction](same-offset.md#5-odd-pairing-and-the-remaining-problem)
these are legal positions with coefficients $+1,-1$.

**Near the square-root bound.** Take $R=\lceil L B\rceil$.
At every sufficiently large $X$, for $\gg X/L$ prime centers
there is a choice satisfying (1) with
$$
 \begin{gathered}
 H=E=\lceil C\sqrt{XR2^k}\rceil,\qquad
 R\le g\le H,\qquad k<m\le\lfloor\log_2 H\rfloor,\\
 Q(i,j)>2^{R/3},\qquad
 |s_i-s_j|/2^m\ll\sqrt X\,L^{1/2-\ln 2+o(1)}=o(\sqrt X).
                                                                   \tag{2}
 \end{gathered}
$$
Here $C$ is a sufficiently large absolute constant. In
particular $Q$ grows faster than every fixed power of $X$.
One may take $R=\lceil L^{1+\gamma}\rceil$ instead for fixed
$0<\gamma<2\ln2-1$, replacing the exponent on $L$ in the
normalized bound by $(1+\gamma)/2-\ln2+o(1)$.

**A bound depending on the actual gap.** For fixed
$\eta,\rho,\sigma>0$ and $\mu,\omega\ge0$ assume
$$
      \rho+2\mu+2\omega+\sigma<\eta,\qquad \eta+\rho\le1 .
$$
Set $H=\lfloor X^\eta\rfloor$, $E=X^{1-\rho}$ and
$R=\lceil X^\sigma\rceil$. At every sufficiently large $X$
all but $o(X/L)$ primes $p\in J$ have a choice of the slot
$i=p-1$ or $i=p$ giving (1) at **at least**
$\lfloor\omega\log_2 X\rfloor+1$ different levels with
$$
 \begin{gathered}
 k+\lfloor\mu\log_2X\rfloor<m\le\lfloor\log_2 H\rfloor,\qquad
 R\le g\le H,\\
 Q(i,j)>2^{(1/2-\delta)g},\qquad
 \operatorname{ord}_{Q(i,j)}(2)=g,\\
                  \delta=4(\log_2 X)/R .                     \tag{3}
 \end{gathered}
$$
Partners may differ between levels. The normalized error is
at most $X^{1-\rho-\mu}/2^k$. A positive proportion of all
integer centers work too with $p,q$ in the positions replaced
by $dp,dq$ for a common multiplier $d$.

## 2. Few bad later partners

Use the [groups from the same-offset proof](same-offset.md#3-counting-centers-and-levels)
with $D=\lfloor\log_2 H\rfloor$ and $b$ the specified lower
bound on $m-1$. Centers $x=dp$ in a group share $d$, an interval
of $H$ consecutive integers, a bin of width $E$ for $s_x$,
and the two labels $A_b(x-1),A_b(x)$. For centers $x<y=dq$
in the group we have
$$
 0<a_y-a_x=\frac{\varphi(d)}2(q-p)\le(y-x)/2<2^D
$$
by coprimality with $d$. Since $H\le E$, tails differ by
at most $E$ in **both** slots by $2s_{x-1}=a_x+s_x$.
The ordered full labels $(A_D(x-1),A_D(x))$ are distinct
across the group since their linear combination with weights
$-2,1$ gives $a_x\bmod2^D$. Every pair therefore splits in
at least one slot by level $D$.

Fix $x$. Consider later partners with $g=y-x\ge r$, where
$r\ge R>D$. Call a denominator small if it fails the desired
strict lower bound at its gap. For now suppose the product
of any two small denominators in the set, including those
at the same gap, is at most $2^r/X^3$.

For a fixed slot $i=x-1$ or $x$, all its small-denominator
partners $j=i+g$ give **the same rational number** $U(i,j)$.
Indeed,
$$
         U(i,j)-s_i=\frac{s_i-s_j}{2^g-1},
$$
so any two differ by at most $4X2^{-r}$. Distinct fractions
would differ by at least $X^3 2^{-r}$. Also
$$
             U(i,j)\equiv-A_D(j)\pmod{2^D}
$$
since $g\ge D$ and the denominator is odd. These partners
therefore give one value of the full label in that slot.

Both denominators for the same gap cannot be small. Indeed,
$$
 U(x,y)-2U(x-1,y-1)=-a_x+\frac{a_y-a_x}{2^g-1}.
$$
Their product is at least $(2^g-1)/(a_y-a_x)>2^r/X^3$.

Call a later partner bad if **no slot simultaneously splits
and has large denominator**. A bad partner splits in exactly
one slot, where its denominator is small. The full label in
the other slot agrees with that of the fixed center. Thus for
each possible splitting slot both full labels are fixed.
Distinctness gives **at most two bad later partners**.

For (2) use a single set with $r=R$ since
$2^{2R/3}\le2^R/X^3$ eventually. For (3) divide the gaps
into bins $r\le g<(1+\delta)r$ starting at $R$. In each bin
the product of two small denominators is at most
$$
         2^{(1-2\delta)(1+\delta)r}\le 2^r/X^4 .
$$
There are $O(1+(\ln H)/\delta)=O(R)$ bins. Counting partners
at gap below $R$ as bad as well, each center has $O(R)$ bad
later partners for (3).

### The exact order for (3)

We can require that the multiplicative order of two modulo
the large denominator in (3) be **exactly the gap**.
The extra exclusions cost only $O(L^2)=o(R)$ later partners
per fixed center. This argument works at any fixed start
$i\in J$.

Consider gaps $R\le g\le H$ with
$Q(i,i+g)>2^{(1/2-\delta)g}$ but with order smaller than $g$.
The order divides $g$ and exceeds $g/3$ since $\delta<1/6$
eventually. Thus $g=2t$ and the order equals $t$. Consequently
$$
 Z_t=(2^t-1)U(i,i+2t)\in\mathbb Z,\qquad
 |Z_t-(2^t-1)s_i|=\frac{|s_i-s_{i+2t}|}{2^t+1}
                                           \le 2X2^{-t}.
$$
Group these $t$ into bins $[u,6u/5)$. Any three points
$(2^t,Z_t)$ in a bin are collinear. The determinant of rows
$(1,2^t,Z_t)$ is divisible by $2^{\min t}$. Subtracting
$(2^t-1)s_i$ from its last column bounds its absolute value
by $O(X2^{\max t-\min t})<2^{\min t}$ since $u\ge R/2$.

Suppose four such indices $t_1<t_2<t_3<t_4$ in a bin have
$t_3-t_2>4\log_2 X$. Write $Z_t=A2^t+B_0$ on the common
line. From the first two points the denominator of $A+B_0$
is at most $2^{t_2}-2^{t_1}$. From the last two,
$$
 \begin{aligned}
 |A-s_i|&\ll X2^{-t_3-t_4},\\
 |A+B_0|&\le |Z_{t_3}-(2^{t_3}-1)s_i|
              +(2^{t_3}-1)|A-s_i|\ll X2^{-t_3}.
 \end{aligned}
$$
Hence $A+B_0=0$. All four $U(i,i+2t)$ then equal $A$.
Its denominator divides both $2^{t_1}-1$ and $2^{t_2}-1$,
so it divides $2^{t_2-t_1}-1$. This is too small for
the assumed lower bound $2^{(1-2\delta)t_1}$.

Applying this to the first two and last two points shows that,
apart from the extremes, all indices in a bin lie in an interval
of length $4\log_2 X$. There are $O(L)$ bins, proving the claim.
Run the argument at both slots and exclude their union.


## 3. Counting levels with a large denominator

Call a pair good in a slot if it has gap at least $R$, splits
in that slot and meets both the denominator and order conditions
in (3) there.
For $w=\lfloor\omega\log_2 X\rfloor+1$ consider the centers
in one group having fewer than $w$ good levels in each slot.

Independently for the two slots and levels $b+1,\ldots,D$
choose one fair random bit. Keep a center under consideration
if its label bit agrees with the choice at **each of its own
good levels** in each slot. Its survival probability is at
least $2^{-2(w-1)}$. No two survivors form a good pair, since
their first differing bit in a good slot would be tested at
both centers. The earliest survivor has only $O(R)$ possible
bad later partners. Taking expectations shows that at most
$O(R2^{2w})$ centers in the group fail the many-level assertion.

For primes $d=1$, after deleting $o(X/L)$ exceptions with
$A_k(p-1)\ne0$, the [group count](same-offset.md#3-counting-centers-and-levels)
with $b=k+\lfloor\mu\log_2X\rfloor$ is
$$
              O\left(\frac{X^2}{HE}2^{2b-k}\right).
$$
Multiplying by $O(R2^{2w})$ costs
$X^{1+\rho+2\mu+2\omega+\sigma-\eta+o(1)}=o(X/L)$.
For integer centers allow $d\le X^\epsilon$ for a sufficiently
small fixed $\epsilon>0$. The same proof uses $2^{2b}$ in the
group count for each $d$. The total loss is still $o(X)$ and
the [prime count over multipliers](same-offset.md#3-counting-centers-and-levels)
supplies $\gg_\epsilon X$ distinct centers. This proves (3).

## 4. Keeping the logarithmic saving in (2)

For (2) use $b=k$. After the same deletion the number of
groups is $O(X/(C^2R))$. In each group let $N$ count prime
centers with no good partner, now using threshold (2).
If $N>0$, all but at most two of these centers are in an
interval of length $R$ starting at the earliest of them,
by Section 2. Thus $N^2$ is bounded by a constant times
$N$ plus the number of pairs of group members at distance
at most $R$.

The [prime pair upper sieve](seven.md#1-prime-endpoints-with-even-current-entries)
bounds the total of these pair counts over the groups by
$$
 \ll \frac X{L^2}\sum_{1\le t\le R}
    \prod_{\ell\mid t,\ \ell>2\text{ prime}}(1-2/\ell)^{-1}
          +R X^{6/100}\ll XR/L^2 .
$$
The mean of the product is bounded by expanding over odd
squarefree divisors and using convergence of
$\prod_{\ell>2}(1+2/(\ell(\ell-2)))$ over primes.
Since $R\ge L$ we obtain $\sum N^2\ll XR/L^2$. Cauchy–Schwarz
gives $\sum N\ll X/(CL)$. Take $C$ sufficiently large to
leave a positive fraction of the primes. This proves (2)
and the stated variant.

## 5. What remains

If $S=\sum_{i\ge1}2^{-i}\varphi(i)$ is rational with odd
denominator part $q_0$, then a pair as in (1) must eventually
have $|s_i-s_j|/2^m\ge1/(2q_0)$. Indeed $q_0s_i$ is eventually
integral, with $q_0s_i\equiv-q_0 A_m(i)\bmod 2^m$.
The upper bound (2) still permits that.

For the [two-window pairs](forward-windows.md#1-a-common-starting-point)
one instead has $|s_i-s_j|<2^k/\ln\ln X$ and agreement through
bit $k$ with the $k$ of that construction. Under rationality
this would force equality of the tails and hence $Q(i,j)=q_0$.
Proving that $Q$ is unbounded for **that** family would suffice.
The proof here gets large denominators and short splits
together by putting both slots into one group. The number of
groups becomes too large at that smaller error tolerance.

## 6. A concrete target using two gaps

Take the close pairs of [Section 1 of the two-window test](forward-windows.md#1-a-common-starting-point),
with common low precision $k$ and absolute error $E=2^k/B$.
It suffices at unbounded scales to find **two different gaps**
$g_1,g_2$ with a pair at each gap satisfying
$$
                     Q(i,j)>2^{g/2}.                          \tag{4}
$$
In fact for $Q>1$ the order of two modulo $Q$ divides $g$.
A proper divisor is at most $g/2$ and would give
$Q\le 2^{g/2}-1$. Thus (4) forces the order to equal $g$.
Different gaps force different denominators. One can weaken
(4) by checking the order directly.

Here is the finite extraction, even for overlapping pairs.
For $(a,b),(c,d)$ with $a<b$, $c<d$ and $a\le c$ write
$J_1=2^{b-a}-1$, $J_2=2^{d-c}-1$ and
$P_i=\sum_{j=3}^i2^{i-j}a_j$. The integer
$$
            \Delta=J_1(P_d-P_c)-2^{c-a}J_2(P_b-P_a)
$$
is nonzero whenever the two denominators differ. Indeed,
$(P_b-P_a)/J_1=P_a+U(a,b)$ and similarly for the second pair.
Multiplication by a power of two preserves these reduced odd
denominators. Replacing $P_i$ by $-s_i$ in $\Delta$ leaves it
unchanged since $P_i+s_i$ doubles at every step. Therefore
$$
             |\Delta|\le E(2^{b-a}+2^{d-a}).
$$
At least one pair splits at a level
$k<m\le1+v_2(\Delta)\le \max(b,d)-a+k+2$, with normalized
error below $1/(2B)$ and odd pairing as in (1).

The power bound (3) proves this exact order unconditionally
on the same pair as the midpoint at a larger error tolerance.
In particular, choose two disjoint gap ranges in (3), for
example $(\sigma,\eta)=(1/10,1/5)$ and $(3/10,2/5)$
with $\rho=1/20$ and $\mu=\omega=0$. Almost every prime
center has suitable partners in both ranges. Their denominators
differ because their orders do.

The [finite calculation](forward-windows.md#6-finite-calculation)
gave (4) on 2,631 of 2,632 right pairs. The uniform one-gap
estimate there bounds the number of close pairs on any single
gap by $O(Xe^{-h/2})$ with $h=\lfloor c\sqrt{\ln X}\rfloor$.
It would thus suffice even to prove (4) for a fraction
$e^{-h/3}$ of the disjoint pairs supplied in its Section 3,
at unbounded scales. No such lower bound is proved here.
