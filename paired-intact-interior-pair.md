# Two complete interior inputs across a strict gap

We obtain independent uniform words from two unmodified
proper-divisor sums on opposite sides of the original odd pairing.
**Both slots may be at any fixed fractions of the bit length.**
The randomness is the original row, and the absolute errors are
inside the start average. The observer can see full prime
powers at scattered addresses and an additional row message.

For the first harmonic we can retain one entire side, both
references and the true omissions. On the other side we
retain one complete input. The proof does not control the
remaining full inputs on that same side.

## 1. Statements

Use [Strict rows §1](paired-intact-strict-rows.md#1-the-trial-and-the-conclusions)
and the strict pairs counted with multiplicity in
[Gap correlation §3](paired-gap-correlation.md#3-a-majorant-for-strict-gaps).
At integer scale $X$ put
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\quad B=\ln m,\quad P=m/10,\quad
 \Pi=\prod_{q\le P} q,\quad h=2p_*\Pi,\quad d=2h,\quad
 N=\lfloor X^{.8}\rfloor,\qquad x=t+dr,\\
 F_P(y)=\prod_{q\le P,\ q\mid y}(1-1/q),\qquad
 \chi_P(y)=\mathbf1_{(y,\Pi)=1},\\
 V(y)=\sum_{\substack{1<a<y,\ a\mid y\\(y/a,\Pi)=1}}\varphi(a)
      =yF_P(y)-\chi_P(y)-\varphi(y).
 \end{gathered}
$$
Here $q$ denotes a prime. The gap is $G$, the legal step prime
is $p_*\in[m^3,2m^3]$ with $p_*\nmid G+i$ for $|i|\le 3m$,
and $t$ is uniform on the consecutive scan of $3a-3+i$ for
$4\mid a$, $.852X\le a\le .878X$, $0\le i\le11$. Use every
row $N\le r<2N$ with uniform weight.

Take any $w$ with $B^{12}=o(w)$ and integers
$$
       \max(B^{20},w)\le j,j'\le m-w,\qquad
       z=x+uh+j,\qquad z'=x+G+u'h+j',\qquad u,u'\in\{0,1\}.
$$
Let $T,T'$ each be $V$ or $\varphi$. Write
$[y]_s=\lfloor2^s\{y\}\rfloor$, $e(y)=\exp(2\pi i y)$.
Fix $s=o(w)$ and let $\mathcal U_s$ be uniform on $s$-bit words.

Give a record $\mathcal R$ of $r$ modulo any $D\le D_0$ and,
at each prime $q\le Y$, the **full valuations** of up to $h_q$
integer affine forms of $r$, with $v_q(0)=\infty$. Require
$$
        \ln(2D_0)+\ln(2Y)+\sum_{q\le Y}h_q\,\frac{\ln q}q=o(w).
                                                               \tag{1}
$$
The forms may vary with the prime and be chosen after the gap,
step and start are known, before seeing the row or any messages.

**Theorem.** Fix the asymptotic budgets and all menus below
before selecting strict pairs. At all but a vanishing fraction
of the pairs the following assertions hold uniformly over
the indicated slots, step primes and observations. The slot
indices and step are fixed outside the start average. The
reports and choices from menus may vary by start.

* With an additional $s$-bit message $M_0(r)$ of the row alone,
$$
 \boxed{\displaystyle
 \mathbb E_{t,\mathcal R,M_0}
 \left\|\mathcal L\big([2^{-j}T(z)]_s,[2^{-j'}T'(z')]_s
                   \mid t,\mathcal R,M_0\big)
                 -\mathcal U_s\otimes\mathcal U_s\right\|_{\rm TV}
                       =o(1).}                                \tag{2}
$$
  The first word alone is uniform in the same sense even
  given a further $s$-bit message $M_*(x+G)$ of the other side.
* For $0<|l|\le\exp(o(w))$ integral and any prescribed row
  and opposite-side factors $|b_0|,|b_1|\le1$,
$$
 \boxed{\displaystyle
    \mathbb E_t\sup_{|a|\le1}
      \left|\mathbb E_r a(\mathcal R)b_0(r)b_1(x+G)
                                  e(l2^{-j}T(z))\right|=o(1).}  \tag{3}
$$
  The functions $M_0,M_*,b_0,b_1$ are chosen from menus of
  size $\exp(o(w))$ independent of start and gap. They may
  depend on the step and slot parameters. Both statements
  also hold with the roles of the sides reversed.

Taking $b_1(x+G)=e(-2^{-j}V(x+G+j))$ and $u=0$, $T=V$, $l=1$
gives cancellation of the signed slot with every divisor
included. More generally write
$$
 Y_k(v)=\sum_{l=1}^k2^{-l}V(v+l),\quad
 D_k=\Delta_h\Delta_G Y_k,\quad \Delta_a f(v)=f(v+a)-f(v),\quad
 L=\left\lfloor\log_2\frac X{m\exp(\sqrt B/4)}\right\rfloor .
$$
For $i=0,1$ the true omission is
$U_i=D_L(x)-D_m(t+ih)-D_\infty(x)+D_\infty(t+ih)$. Put
$$
         Z_i=(-1)^u2^{-j}V(z)+\Delta_hY_L(x+G)-D_m(t+ih).
$$
Then $\mathbb E_t|\mathbb E_r e(Z_i-\ell U_i)|=o(1)$ for
$\ell=0,1$. Indeed the entire opposite side fits in $b_1$,
and the reference rotations are constant at fixed start.
For the omitted turns record the first $\lceil B^2\rceil$
addresses after $L$ in each column through $Y=e^{B^2}$, at
cost $O(B^4)$ in (1). Replace $V(y)$ there by
$y(F_P(y)-F_Y(y))-\chi_P(y)$ and freeze its linear
prefactor at row zero. The total error is
$$
       O\big(2^{-L}(Xm/Y+dN+X2^{-B^2})\big)=o(1)
$$
by summing reciprocal prime factors larger than $Y$ and
bounding the tail as in
[Slot rank §7](paired-intact-slot-rank.md#7-preserving-the-spectral-estimate).
The true omitted mean has real part $\exp(-1/(8\ln 2))+o(1)$
by [Poisson](paired-poisson.md). Restoring the rest of the
marked side could still remove this gain.

## 2. A local Fourier estimate

Choose $B^{12}\le W=o(w)$ so the budgets in (1), $s$,
the menu logarithms and $\ln(2|l|)$ are $o(W)$. Work on the
cyclic group of order $M=16X$ with normalized counting measure.
Fix $0<\epsilon<.001$. We select integers $y\in[2X,3X]$
omitting at most
$$
        \big(O(\epsilon+1/\ln(1/\epsilon))+o_\epsilon(1)\big)X .
$$
For $Q=2^j$ let $f(y)=e(lT(y)/Q)$ on the selection and zero
elsewhere. The selection is independent of the harmonic and of
the twist below. For some $c_\epsilon>0$ we show
$$
        \sup_{\alpha\in\mathbb R}\mathbb E_{t\bmod M}
        \left|\mathbb E_r f(t+dr)e(\alpha r)\right|
                                \ll_\epsilon e^{-c_\epsilon W}. \tag{4}
$$
Section 8 transfers this estimate to strict gaps and arbitrary
prescribed row weights.

### The selection

Write $y=av$. Use two branches according as the largest prime
$P^+(y)$ exceeds $X^{.201}$ or not, setting $P^+(1)=1$.
In the first take $b=P^+(y)$ and require $b\le X^{1-2\epsilon}$.
In the second take the prime factors in decreasing order until
their product $b$ first reaches $X^{.26}$, requiring each to
exceed $X^\epsilon$. Then $b\le X^{.461}$. In both branches
require $b$ squarefree and $P^+(v)<P^-(b)$, where $P^-$ is the
least prime factor.

* At $j\le m/2$ take $a=b$ in the first branch. In the second
  take $a=p b$ with $p$ the largest prime divisor of $y$ in
  $[X^{\epsilon^3},X^{\epsilon^2}]$, requiring existence and
  simplicity. In this second branch impose also
  $v_2(\varphi(a))\le B^5$. Use the marking interval
  $\mathcal P=[e^W,X^{\epsilon^3/100}]$.
* At $j>m/2$ put $Z_1=\sqrt{W(m-j)}$ and
  $Z_2=\sqrt{Z_1(m-j)}$. In **both** branches take $a=p b$,
  reserving the largest prime of $y$ in $(e^{2W},e^{Z_1}]$,
  again present and simple. Take
  $\mathcal P=[e^{2Z_1},e^{Z_2}]$. Here $W=o(Z_1)$,
  $Z_1=o(Z_2)$ and $Z_2=o(m-j)$.

In each case use the three largest primes $p_1>p_2>p_3$ of
$v$ in $\mathcal P$, requiring all three present and simple.
Put $n=v/(p_1p_2p_3)$ and require
$$
                  \omega(n)\le B^2,\qquad
                  \tau(\varphi(n))\le\exp(3B^5),               \tag{5}
$$
where $\omega$ counts distinct prime divisors and $\tau$
counts divisors.

The upper cutoff on the largest prime costs $O(\epsilon X)+o(X)$
by Mertens. Failure of the crossing using primes above
$X^\epsilon$ forces the small-prime part past $X^{.74}$
and costs $O(\epsilon X)$ by the expected logarithm
$\le(\epsilon+o(1))\ln X$ on $y\le3X$, summing reciprocal
prime powers. Repetitions above the least cutoff cost $o(X)$
by reciprocal squares. The prime counts in the reserved and
marking intervals have variance at most their mean plus $o(1)$
by single and double divisibility counts. Their means tend
to infinity by Mertens, except for the first reserved interval
where the mean is $\ln(1/\epsilon)+o_\epsilon(1)$. This gives
the stated losses. The marks in $y$ all remain in $v$.
Conditions (5) hold for all divisors of typical $y$ by the proof of
[Gap correlation (10)](paired-gap-correlation.md#6-removing-the-restriction-on-the-marked-argument).
Also a prime divisor congruent to one modulo $2^{\lfloor B^2\rfloor}$
costs $O(m2^{-\lfloor B^2\rfloor})$ in probability by summing
over integers in that class. Together with $\omega(y)\le B^2$
this gives the needed valuation bound for squarefree $a$.

The representation is unique. The crossing property is tested by
$b/P^-(b)<X^{.26}$ in the second branch. Any reserved prime
is the smallest prime of $a$. At fixed $a$ the restrictions on
$v$ outside its product interval and marking rule are
$P^+(v)<P^-(b)$ and, when applicable, absence of primes from
the reserved interval at least $p$. These restrictions concern
only $n$, since the three marks are below $X^\epsilon$ and
outside the reserved interval.

## 3. Removing the start weight

Dualize (4) against $|w_0(t)|\le1$. Changing variables gives
the normalized sum over $y$ of
$$
    f(y)e(\alpha y/d)w_1(y),\qquad
    w_1(y)=e(-\alpha y/d)\mathbb E_r w_0(y-dr)e(\alpha r).
$$
Use integer lifts of $y$ and periodic $w_0$. Reindexing gives
$|w_1(y+dk)-w_1(y)|\le2|k|/N$.

Separate the two branches by the triangle inequality. In each
dyadic range $A\le a<2A$ put
$$
 U=X/A,\quad \delta=(dN/X)e^{-W},\quad K_0=A\delta/d.
$$
We have $v\asymp U\gg X^\epsilon$, $d=X^{.1/\ln2+o(1)}$,
$K_0\gg X^{.0009}$, and $d/\delta=X^{.2+o(1)}$.
Split $a$ by residue modulo $d$ and intervals of width $\delta$
in $\ln a$. On each cell replace $w_1(av)$ by its value at
one representative $a$ with the same $v$. The error is
$O(e^{-W})$ per input by the shift bound.

Cauchy in $v$ removes this weight. The squared unnormalized
contribution of the cell is bounded by
$$
      O(U)\sum_{a,a'\text{ in cell}}
      \left|\sum_{v\text{ common}} f(av)\overline{f(a'v)}
                                   e(\alpha(a-a')v/d)\right|.
                                                               \tag{6}
$$
There are $O(d/\delta)$ cells and $O(AK_0)$ pairs in all.
It suffices to bound each inner sum by $U e^{-\Omega_\epsilon(W)}$
apart from $O(AK_0 e^{-\Omega_\epsilon(W)})$ pairs. Indeed
Cauchy over cells then bounds the unnormalized sum by
$AU e^{-\Omega_\epsilon(W)}$, absorbing polynomially many ranges
in $m$. The common restrictions in (6) enforce both
representations, including both product intervals.

## 4. Three marked factors and the two counts

Since $(a,v)=1$ and $P^-(a)>P$,
$$
       V(av)=av F_P(v)-\chi_P(v)-\varphi(a)\varphi(v).
$$
Put $D_1=l(\varphi(a)-\varphi(a'))$. At fixed $n$ the phase
in (6) is, up to sign and an affine phase in $v$,
$$
             (D_1/Q)\varphi(n)(p_1-1)(p_2-1)(p_3-1).
$$
This works for either $T$, since the marks exceed $P$.
Use dyadic boxes $n\asymp S$, $p_i\asymp R_i$ with
$S R_1R_2R_3\asymp U$, allowing lower endpoints half the
specified cutoffs. Thus $R_i\ge e^W/2$, and
$$
       S\gg \begin{cases}
           U X^{-3\epsilon^3/100},& j\le m/2,\\
           U e^{-3Z_2},& j>m/2 .
            \end{cases}
$$

Apply the [three-variable inverse estimate](paired-deletion.md#4-three-variables-and-the-constant-term)
as in [Gap correlation (11)](paired-gap-correlation.md#6-removing-the-restriction-on-the-marked-argument).
To specify the reduction, at fixed $n$ the prime conditions
are separate once the order constraints and interval of $v$
are expanded in additive characters of $p_i-p_{i+1}$ and $v$.
These expansions cost $m^{O(1)}$ by the geometric bound on a
cyclic group of order $2^{2m}$. Retain the condition that every
prime of $n$ in $\mathcal P$ is below $p_3$. The three-variable
sum saves a factor $e^{-cW}$ over $R_1R_2R_3$ for small absolute
$c>0$ unless
$$
          \left\|b_0 D_1 y_0/Q\right\|\le4e^{-1.9W},
        \qquad y_0=\varphi(n),\qquad 1\le b_0\le e^{W/10}.       \tag{7}
$$
Here $b_0$ is a local integer. Indeed the inverse argument
applied directly to the real coefficient $D_1\varphi(n)/Q$
gives denominator $\le e^{O(cW)}$ and error
$e^{O(cW)}/(R_1R_2)$, taking $c$ small enough for all three
side lengths. The size of the odd part of $D_1$ is immaterial.

For each $y_0$ there are at most $\exp(O(B^7))$ preimages $n$
obeying (5), since every prime factor $q$ satisfies $q-1\mid y_0$,
and there are at most $B^2$ such factors in $n$ with exponents
$O(m)$. Thus it suffices that for each $b_0$ there be at most
$O(S e^{-W/2})$ **integers** $1\le y_0\le 2S$ in (7).
Summing over $b_0$, preimages and boxes then still saves an
exponential in $W$. We may discard $O(AK_0 e^{-\Omega_\epsilon(W)})$
pairs as in §3.

The following alternatives are useful when $Q$ is long.
Write $\theta=b_0|D_1|/Q$.

* If $0<\theta\le e^{-.8W}$ and $S\theta\ge1$, the integer
  count is $O((1+S\theta)(1+e^{-1.9W}/\theta))\ll S e^{-.8W}$,
  by counting the intervals about successive integer levels.
* If more than $S e^{-W/2}$ solutions occur, two differ by
  $1\le c_0\le4e^{W/2}$, since $S\gg e^W$. Thus
$$
           \|b_0 c_0 D_1/Q\|\le8e^{-1.9W}.                    \tag{8}
$$
  This condition is independent of the marked-factor boxes.

## 5. Short denominators at $j\le m/2$

Suppose $Q\le U X^{-4\epsilon^3/100}$, so $S\gg Q$.
Put $K=\lfloor10W\rfloor$. Off pairs with
$$
                 \varphi(a)\equiv\varphi(a')\pmod{2^K},          \tag{9}
$$
the reduced denominator in (7) is at least $2^{j/2}$,
since $W=o(j)$ and $\ln |l|=o(W)$. Counting full periods
and bounding the remainder by one period proves the desired
integer count. If $a,a'$ are prime then (9) means equality
modulo $2^K$. Together with their equality modulo $d$ and
$(d,2^K)=8$, interval counting bounds these pairs by
$O(A(1+K_0 2^{-K}))$, sufficient.

### Counting (9) on the crossing branch

We adapt [Strict rows §4](paired-intact-strict-rows.md#4-balanced-factors-and-a-collision-bound).
Write $a=pb$ with the reserved prime $p$. Split by its dyadic
scale $P_1$, by $r_0=v_2(p-1)$ and by $s_0=v_2(\varphi(b))$.
Here $r_0+s_0\le B^5$. It suffices to count pairs in the same
piece with a polynomial loss, by Cauchy on the counts in each
cell and each totient residue. Enlarge to all integers $p,b$
in the indicated ranges with the specified valuations and
coprime to $d$. Keep the formal label $(p-1)\varphi(b)$.

Put $K'=K-r_0-s_0$, $B_1=A/P_1\gg X^{.26}$. Apply
multiplicative character orthogonality for $pb\bmod d$ and
the odd part of the label modulo $2^{K'}$. Majorize coincidence
of log intervals by a constant times
$$
 \delta\int_{-1/(2\delta)}^{1/(2\delta)}
           (1-2\delta|t|)e(t\ln(pb/(p'b')))\,dt ,
$$
a nonnegative squared sinc bounded below on the required range.
The count is therefore at most a constant times
$$
 \frac{\delta}{\varphi(d)\varphi(2^{K'})}
     \sum_{\chi\bmod d,\ \psi\bmod 2^{K'}}
        \int_{|t|\le1/\delta}|P_{\chi,\psi}(t)B_{\chi,\psi}(t)|^2\,dt,
$$
where
$$
 \begin{aligned}
 P_{\chi,\psi}(t)&=\sum_p \chi(p)\psi((p-1)/2^{r_0})e(t\ln p),\\
 B_{\chi,\psi}(t)&=\sum_b \chi(b)\psi(\varphi(b)/2^{s_0})e(t\ln b).
 \end{aligned}
$$
For fixed $\psi$ the normalized sum over $\chi$ of the integral
of $|B_{\chi,\psi}|^2$ is
$\ll B_1/\delta+B_1^2m/d\ll B_1^2m/d$.
Indeed the $b$ must agree modulo $d$, and each distinct pair
costs $O(B_1/|b-b'|)$ by integration.

For the $O(2^{-K'/2})$ proportion of $\psi$ with conductor
below $2^{K'/2}$ use $|P_{\chi,\psi}|\ll P_1$. Otherwise
let $2^J$ be its conductor. Split $p$ by residue modulo
$E=2^{r_0+J}=X^{o(1)}$. On each residue apply
[Activation (10)](paired-intact-activation.md#6-a-character-sum-on-a-short-interval)
to the odd part of $\chi$ with $R_0=d/8$ and exponent
$\epsilon^3$ there. Indeed $P_1\ge X^{\epsilon^3}/2$,
$2\pi/\delta<X^{.061}$, and $R_0$ is odd squarefree supported
through $2m^3$. The principal integrals cancel. Pair each residue
with its translate by $E/2$, which preserves the character
modulo eight and changes the primitive character on the odd
quotient $(p-1)/2^{r_0}$ by a sign, by primitivity modulo $2^J$.
The summed errors give $|P_{\chi,\psi}|\ll P_1 X^{-c_\epsilon}$.
Consequently (9) costs at most
$O_\epsilon(A^2\delta e^{-\Omega_\epsilon(W)}/d)$, as required.

## 6. Longer denominators at $j\le m/2$

Now $Q>U X^{-4\epsilon^3/100}$. Since $Q\ll X^{.5}$,
$A\gg X^{.5-4\epsilon^3/100}$, so $a,a'$ must be prime.
Write $k=(a-a')/d$, $|k|\ll K_0$. Then $D_1=l d k$.
Discard $|k|<K_0 e^{-W}$, costing $O(A(1+K_0e^{-W}))$
pairs. On the rest
$$
   \theta S\gg (X\delta/Q)e^{-W} X^{-3\epsilon^3/100}\gg1.
$$
Thus if $A\delta/Q\le e^{-W}$ we are done by the first
alternative in §4, since $\theta\ll e^{W/10}|l| A\delta/Q$.

Otherwise count $k$ in (8), fixing $b_0,c_0$. For $j\le .25m$
we have $A\gg X^{.75-4\epsilon^3/100}$ so $K_0\gg X^{.54}\gg Q$.
The reduced denominator of $b_0 c_0 l d/Q$ is at least
$Q/(8b_0 c_0 |l|)\gg e^{60W}$. Full periods, bounding
a remainder by one period, give $O(K_0e^{-1.9W})$ choices.
For $j>.25m$ the real step $\sigma=b_0 c_0 |l|d/Q$ is
$\ll X^{-.1}$ and $K_0\sigma\ge A\delta/Q>e^{-W}$. Counting
preimages gives
$$
       O((1+K_0\sigma)(1+e^{-1.9W}/\sigma))
                    \ll K_0 e^{-.89W}
$$
choices. Each $k$ admits $O(A)$ pairs and the $b_0,c_0$ cost
$O(e^{.6W})$ choices. This suffices in (6).

## 7. Depths $j>m/2$

The reserved prime now supplies real variation even when
$2^j$ exceeds the length $dN$ of the physical row interval.
Pairs with the same reserved prime cost at most
$O(A(1+K_0 e^{-2W}))$. Indeed at fixed $a$ the other member
must be divisible by $p$ and agree with $a$ modulo $d$, with
$(p,d)=1$. Otherwise write $p,p'$ for the distinct reserved
primes. In both branches
$$
      \varphi(a)/a=1-1/p+O_\epsilon(X^{-\epsilon})
$$
since every prime of $b$ exceeds $X^\epsilon$. As the cell
width $\delta$ and this error are negligible compared with
the least reciprocal gap $e^{-2Z_1}$, we have
$$
       |\varphi(a)-\varphi(a')|\asymp A|1/p'-1/p|,\qquad
       \theta S\gg(X/Q)e^{-2Z_1-3Z_2}\gg1 .
$$
The first alternative in §4 applies if $\theta\le e^{-.8W}$.
This covers the whole crossing branch since $A\ll X^{.462}$
there and $Q\gg X^{.5}$.

In the remaining branch both $b,b'$ are primes.
For $\theta>e^{-.8W}$ the preceding estimates give
$$
           b_0 |l| A |1/p'-1/p|/Q\gg e^{-.8W}.                 \tag{10}
$$
Fix $b_0,c_0,p,p'$ and $k=(a-a')/d$, $|k|\ll K_0$.
The conditions $p\mid a$ and $p'\mid a-dk$ give one class
modulo $pp'$. On that class use the affine expression
$$
     \varphi(a)-\varphi(a')
              =a(1/p'-1/p)+dk(1-1/p')+p'-p ,
$$
extending it formally to all integers of the class for the
upper count. The step in (8) has magnitude
$\sigma=b_0 c_0 |l|\,|p-p'|/Q\ll X^{-.49}$. Put $H=A/(pp')$.
By (10), $H\sigma\gg e^{-.8W}$. Counting on the entire dyadic
interval of $a$ gives
$$
       O((1+H\sigma)(1+e^{-1.9W}/\sigma))
                                 \ll H e^{-1.09W}.
$$
The sum over $p,p'$ costs $O((\ln Z_1)^2)$ in the reciprocal
weights. The $k,b_0,c_0$ cost $O(K_0 e^{.6W})$ choices,
so these pairs meet the required allowance in §3.
This finishes (4).

## 8. Transfer to strict gaps

Let $g$ be a prescribed function bounded by one on the cyclic
group. For a prescribed $|b_0(r)|\le1$ put
$$
     C_G=\mathbb E_{t\bmod M}
          \left|\mathbb E_r b_0(r)f(t+dr)g(t+dr+G)\right|^2 .
$$
The Fourier coefficients in $G$ have total absolute sum at
most one. Indeed expand the square and translate $t$, obtaining
an average of correlations of $f(y)\overline{f(y+D)}$
with $g(y+G)\overline{g(y+D+G)}$ for $D=d(r'-r)$.
Each correlation has this bound by Parseval and Cauchy.
Also every coefficient is bounded by $\mathbb E_G C_G$
since $C_G$ is nonnegative.

For normalized Fourier coefficients let $\mu$ put mass
$|\widehat f(\xi)|^2$ at $d\xi/M$ modulo one. Parseval and (4)
give
$$
        \sup_\alpha\int|\mathbb E_r e((y+\alpha)r)|^2\,d\mu(y)
                           \ll_\epsilon e^{-c_\epsilon W}.
$$
Every interval of length $1/N$ has mass
$O_\epsilon(e^{-c_\epsilon W})$ by the lower bound on the
kernel within $1/(2N)$ of zero. For
$P_0(y)=\mathbb E_r b_0(r)e(ry)$, on a partition into $N$
equal intervals,
$$
       \sum_I\sup_I |P_0|^2
           \le N\int|P_0|^2+2\int |P_0 P_0'|\ll1
$$
by Parseval and Cauchy. Expanding in both $t,G$ now gives
$$
      \mathbb E_G C_G
       \le\sup_\alpha\int |P_0(y+\alpha)|^2\,d\mu(y)
                       \ll_\epsilon e^{-c_\epsilon W}.
$$

Apply the [positive gap majorant](paired-gap-correlation.md#3-a-majorant-for-strict-gaps)
with $T_*=\exp(c_\epsilon W/10)$. Its $O(T_*^2)$ exceptional
frequencies cost $O_\epsilon(m^{O(1)}T_*^2 e^{-c_\epsilon W})$
by the last bound and its total mass. The others cost
$m^{O(1)}T_*^{-1/2}$ by the absolute Fourier sum.
Each strict pair occurrence has mass at least $1/X$ and
there are at least $Xm^{-O(1)}$ of them. Markov therefore
gives $C_G\le e^{-c'_\epsilon W}$ outside an exponentially
small fraction of pairs. This works simultaneously for
$\exp(o(W))$ prescribed choices, also for the reflected gap.
All fixed address offsets can be accounted for by translating
$t$ and the argument of $g$. The physical scans fit the
supports $[2X,3X]$ before the selections.

Thus for the retained support we have an exponential saving
in the start average of absolute row means, even after
taking a maximum over the prescribed menus by summing the
bounds. Both supports can be retained by putting the other
one into $g$. The cost of restoring the unselected inputs
will be charged only at the end.

## 9. The record expansion

Here is a version of the [short-record argument](paired-intact-information.md)
for (1). Any bounded table of the record may be expanded into
$\exp(o(W))$ bounded terms on residue classes of the row of
moduli $\exp(o(W))$, with $o(1)$ error in row mean absolute
value. The error bound holds for any further arguments of
the table, even if those arguments vary with the row.

Remove constant tests and divide out the powers common to
the two coefficients of each form. A remaining positive
threshold at level $v$ requires a single class modulo $q^v$
or is impossible. Fix the row class modulo $D$, and for
$q\le100$ also split by the class modulo $q^{\lceil\sqrt W\rceil}$.
Use capped reduced valuations there. The log cost is $o(W)$
and the probability of any cap event is $o(1)$ before
splitting, by (1) and the single-class bound.

Group the remaining primes by $w_i/2<\ln q\le w_i$,
$w_i=2^{-i}\ln(2Y)$, $i\ge0$. Put
$\mu_i=\sum_{q\text{ in group }i} h_q/q$.
Take $R\to\infty$ with $R\ln(2Y)=o(W)$, and
$R_i=\lceil100(\mu_i+R+i)\rceil$. Then
$\sum_i R_i w_i=o(W)$ by (1).

At each prime telescope the table from the record of
reduced valuations capped at zero through positive levels
$v$ up to the largest attained valuation $l_q$. A difference
at level $v$ is supported on $l_q\ge v$, a union of at most
$h_q$ classes modulo $q^v$, each fixing both capped records.
Extend the bounded table arbitrarily on impossible records.
In each group truncate at total order $R_i$. A bound for
the norm of the error functional on tables in this group is
$$
      E_i=2\cdot3^{R_i}\sum_{\sum v_q=R_i}
                  \prod_{q:v_q>0}\mathbf1_{l_q\ge v_q}
$$
where all orders are nonnegative and in group $i$.
Indeed if $\sum l_q\le R_i$ the expansion is exact. Otherwise
each retained order vector can be extended to one counted
in the display. For a fixed extension all its prefixes cost
at most $\prod_{v_q>0}(1+2v_q)\le3^{R_i}$ in total norm.
This argument covers infinite attained valuations too.

The combined error is at most $\prod_i(1+E_i)-1$ by expanding
the product of the exact evaluations plus their errors.
Under independent uniform prime coordinates each $E_i$ has
expectation at most
$$
       2(3/10)^{R_i}
          \prod_{q\text{ in group }i}
             (1+\sum_{v\ge1}h_q(10/q)^v)
          \le2(3/10)^{R_i}e^{12\mu_i}\ll e^{-R-i}.
$$
For both the retained expansion and error polynomial
the total product of prime powers is $\le\exp(\sum_i R_iw_i)$.
Each such modulus $a$ specifies the order vector. There are
at most $a$ choices of residues and at most $6^{\Omega(a)}$
for the absolute weight per choice, counting difference
terms separately. Here $\Omega$ counts primes with multiplicity.
Thus all term counts and total weights are $\exp(o(W))$.
Rounding by CRT gives error $\exp(o(W))/N$ on the mean
of the error polynomial, so it costs $o(1)$ on the rows.
This bound uses only the actual initial class of the row.
Summing the retained terms over initial classes still costs
$\exp(o(W))$. This proves the expansion.

In (3) apply the expansion to $a(\mathcal R)$. All resulting
class indicators can be included in the row menu of §8,
since even the list of all allowed moduli and residues has
size $\exp(o(W))$. This yields (3) on the selected support.

## 10. The two conditional words

Dualize (2) by a bounded table of the words, record, messages
and start, subtracting its average on independent uniform
words with the other arguments unchanged. Use both selected
supports. For the first-word assertion with the extra message,
use just the first support and the one-word table.

View the bounded table as a step function in the turns.
Smooth in each variable by the positive Fejér kernel of
order $H=\lceil m^4 2^{10s}\rceil=\exp(o(W))$, preserving
the constant Fourier coefficient and boundedness.
Outside $m^{-1}2^{-3s}$ of word boundaries the error is
$O(m2^{3s}/H)=o(1)$ by the kernel tail. The mass of the
boundary neighborhoods is $o(1)$ on the retained inputs,
before conditioning. Indeed for each marginal keep only its
own selected support and majorize the neighborhoods by twice
the Fejér convolution of their doubles. Its constant term
costs $O(m^{-1}2^{-2s})$ and its $O(H)$ other harmonics
cost $\exp(-c_\epsilon W+o(W))$ by (4) with zero twist,
translating the scan as necessary.

Subtract the unchanged constant coefficient and apply §9
to the bounded smoothed table with turns and messages as
free arguments. This pays the $o(1)$ sieve error once.
Now expand the Fourier polynomials in the retained terms
and split by message values. The total coefficient bounds
and term counts are $\exp(o(W))$. Row message indicators
and the residue classes fit in $b_0$. If the first frequency
is nonzero, use §8 with the other phase, selection or message
in $g$. When only the second frequency is nonzero, interchange
the sides. This occurs only in the two-word test without the
opposite-side message. Start-dependent coefficients cause
no loss beyond the term bounds, since §8 estimates absolute
row means. This proves the desired comparison on the selections.

Finally the excluded mass in either (2) or (3) is
$O(\epsilon+1/\ln(1/\epsilon))+o_\epsilon(1)$ by averaging
over the consecutive starts at each row, uniformly in the
fixed discrete parameters. Charge it on the original bounded
tests. Let $\epsilon$ decrease to zero sufficiently slowly by
diagonalization over scales. This proves both assertions.
