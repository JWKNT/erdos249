# Local counts for several normalized tails at random offsets

This note proves the analytic estimate used to exclude a finite list
of possible digit strings. It concerns
$$
        V_n=\frac1n\sum_{u\ge1}2^{-u}\varphi(n+u)=\frac{2s_n}{n}.
$$
For a fixed integer $q\ge1$ and a residue $a\bmod q$, let $g_{q,a}$
be the continuous density of
$$
 Z=\sum_{u\ge1}2^{-u}\prod_{p:\,U_p=-u\bmod p}(1-1/p)
$$
with $U_p=a\bmod p$ at primes $p\mid q$ and independent uniform
residues at all other primes. The
[Fourier decay proof](carry-density.md#3-rapid-decay-in-the-independent-residue-model)
applies since its random prime band eventually avoids every prime
of $q$. In particular $g_{q,a}$ is smooth and supported on $[0,1]$.

## 1. The two estimates

Fix $0<\eta<1$, a nonnegative integer $r$ and positive fixed constants
$C,\gamma$. Put
$$
   k=\lfloor c\sqrt{\ln X}\rfloor,\qquad
   \rho=2^{-20k},\qquad H=2^{21k}.
$$
Take $c>0$ sufficiently small in terms of $\eta,r,C$.
Sample $n$ uniformly on an interval of length $\asymp X^\eta$
in $[2X,2.9X]$ in a fixed residue $a\bmod q$.
All moduli here are fixed as $X\to\infty$.
For $1\le i\le r$, independently of $n$ and mutually independently, choose

* $m_i$ uniformly on an integer interval of length $\asymp k$,
* $h_i$ uniformly in one residue class on an integer interval of
  length $\asymp k$, with
  $h_i\equiv b_i+m_0-a\bmod q_i$ for a fixed $q_i\mid q$.

Here $b_i$ are arbitrary integers in $[2X,2.9X]$ and $m_0$
is deterministic, with $m_0,m_i=O(\ln X)$. Assume that
$D_0=0$, $D_i=h_i+m_i-m_0$ are in $[0,Ck]$ and pairwise
separated by at least $\gamma k$ for all choices. In particular
$$
             n+D_i\equiv b_i+m_i\bmod q_i .
$$

**Lower bound.** For fixed $v$ with $g_{q,a}(v)>0$ let $E$ be
the event
$$
 |V_n-v|<\rho/4,\qquad
 |V_{n+D_i}-V_{b_i+m_i}|<\rho/4\quad(1\le i\le r).
$$
Then
$$
                       \Pr(E)\gg\rho^{r+1}.                    \tag{1}
$$
The average includes all the offsets. The $b_i$ may coincide.

**Upper bound with an extra observation.** Independently add one
more offset $D_*$ in the same range, also separated from all the
others by $\gamma k$. Require $D_*$ to be a fixed translate of a uniform
integer on an interval of length $\asymp k$, optionally restricted
to a fixed progression. Let $\mathcal I$ be any collection of at
most $O(1/\rho)$ intervals of length $\rho$, chosen after the offset
parameters and before sampling $n$. If
$\mathbb E(\rho|\mathcal I|)=o(1)$, then
$$
       \Pr\left(E,\ V_{n+D_*}\in\bigcup_{I\in\mathcal I} I\right)
                        =o(\rho^{r+1}).                         \tag{2}
$$
All implicit constants can depend on the fixed moduli, the interval
length constants and $\gamma$. The choice of $c$ works independently
of these. The proof also gives (2) with arbitrary centers in $E$
depending on the offset parameters.

## 2. An averaged Fourier bound

Use either list of offsets and write $R$ for its length, including
zero. Put $A=4R+8$, $T=2^{(24+\lceil C\rceil)k}$,
$J=\lceil(A+4)\log_2 T\rceil$ and $Y=T^{A+4}$. In the independent
model for $n$ conditioned on $a\bmod q$ define
$$
    f_j=\prod_{p\le Y:\, U_p=-j\bmod p}(1-1/p),\qquad
    Z_D=\sum_{j=D+1}^J 2^{D-j}f_j.
$$
By [the record comparison (10)](carry-density.md#4-transferring-the-truncated-model-to-consecutive-integers)
the joint record up to shift $J$ and prime $Y$ has total variation
error at most
$$
 O(T^{-A-1})+O(X^{-\eta}\exp(C_A'(\ln T)^2))=o(\rho^R)
$$
for a sufficiently small $c$. For actual residues the difference
between $Z_D$ and $V_{n+D}$ is uniformly
$O(J/X+2^{Ck-J}+(\ln X)/Y)=o(\rho)$ by bounding the number of
prime divisors of each integer by $O(\ln X)$. Consequently it
suffices for (1) to prove the lower bound in the model with radii
$\rho/8$, and for (2) to prove the upper bound with all radii
enlarged to $\rho$. The targets $V_{b_i+m_i}$ are left unchanged.

Write $e(x)=\exp(2\pi i x)$. For $t$ dyadic and $t\le H$, and real
frequencies with $t\le\max_j|\xi_j|<2t$, we claim
$$
 \mathbb E_{\rm offsets}
 \left|\mathbb E_U e\left(\sum_j\xi_j Z_{D_j}\right)\right|
                   \ll t^{-A}.                                \tag{3}
$$
Only the inner expectation is over the model for $n$.
For $t$ above a sufficiently large fixed threshold truncate each
coordinate to $J_t=\lceil(A+2)\log_2 t\rceil$ shifts and primes
through $t^{A+2}$. All prime factors of $q$ are below that cutoff.
The expected change per coordinate is
$O(2^{-J_t}+\sum_{p>t^{A+2}}p^{-2})=O(t^{-A-2})$, costing
$O_R(t^{-A-1})$ in the phase.

## 3. Primes shared by two offsets

Choose $\alpha>0$ small and fixed, to be specified below.
In the band $t^\alpha<p\le t^{1/2}$ delete primes dividing any
**nonzero** difference $D_i-D_j+u-v$ with $i\ne j$ and
$1\le u,v\le J_t$. The probability of deleting primes with
reciprocal sum greater than $t^{-\alpha/2}$ is $O(t^{-A-1})$.

To see this, take a fixed integer $b$ with $\alpha b/2>A+3$.
If $k<t^b$, the reciprocal loss is deterministically
$O_{R,b}((\ln t)^3t^{-\alpha})$ since each nonzero difference
has size $O(k+J_t)$. Otherwise consider one pair of offsets.
One of them has an independent uniform interval variable of length
$\asymp k$, possibly on a fixed progression. Condition on all
other variables. For any $b$ distinct primes of the band their
product is $\le t^{b/2}\le k$. The chance that every prime
divides a difference for this pair is
$$
                  \ll (2J_t)^b/\prod_{\nu=1}^b p_\nu
$$
by the Chinese remainder theorem, allowing any of the $2J_t-1$
shift differences for each prime. The primes are large enough
to avoid the fixed progression moduli. The expected sum of
$1/\prod_\nu p_\nu$ over such ordered distinct tuples is thus
$O_b((J_t t^{-\alpha})^b)$. If this pair loses reciprocal mass
at least $t^{-\alpha/2}/R^2$, the tuple sum is
$\gg_{R,b}t^{-\alpha b/2}$ for $t$ large. At each choice the
mass already used is at most $bt^{-\alpha}$. Summing the resulting
probability bound over the pairs proves the claim.

## 4. Decay on the remaining band

Condition on any choice of offsets losing reciprocal mass at
most $t^{-\alpha/2}$. Merge coincident physical shifts in the
truncated combination. Each remaining band prime hits at most one
of the $J'\le R J_t$ distinct shifts since $t^\alpha>4R J_t$ for
large $t$. Order the offsets increasingly. Choose a block $i$
with $|\xi_i|\ge t$ and a fixed $0<\lambda\le1/4$ small enough
that its first $J_1=\lfloor\lambda\log_2 t\rfloor$ shifts
precede the next block, using $\log_2 t\le21k$ and the minimum
spacing. Their coefficients are
$$
  2^{-u}\left(\xi_i+
      \sum_{j<i:\ D_j+J_t\ge D_i+u}2^{D_j-D_i}\xi_j\right),
                   \qquad 1\le u\le J_1.
$$
Their absolute values lie between $t^{3/4}/2$ and $2t$ for
large $k$.

Use the [marked-prime proof](carry-density.md#3-rapid-decay-in-the-independent-residue-model).
Choose $\alpha$ small enough that the remaining band reciprocal
sum exceeds $(A+5)\ln 2/\lambda$ for all sufficiently large $t$,
by Mertens' theorem and the deletion bound. For any fixed $l_0$,
the probability of fewer than $l_0$ distinct chosen shifts
with a hit is at most
$$
 O_{l_0}(J_1^{l_0})
         \exp(-(J_1-l_0)(A+5)\ln 2/\lambda)\ll t^{-A-1}.
$$
Also the total number of hitting primes exceeds $C_R\ln t$
with probability $O(t^{-A-1})$ by the factorial moment bound
there, for a sufficiently large constant.

On the remaining event mark one prime uniformly at each of the
first $l_0$ occupied chosen shifts. Erase them to no-hit states.
For each residual record and choice of marked shifts, putting
them back at distinct available primes has relative weight
$\prod_p(p-J')^{-1}$ apart from the marking probabilities,
which are fixed. The phase factors have the form $e(-v/p)$
where
$$
          t^{3/4}/(C_R\ln t)\le |v|\le2t,
$$
since $v$ is the coefficient times the remaining product at
that shift, bounded below using Mertens' product estimate.
By [the single-prime bound (9)](carry-density.md#3-rapid-decay-in-the-independent-residue-model)
and its proof,
$$
       \left|\sum_{p\text{ available}}
             (p-J')^{-1}e(-v/p)\right|\ll_R t^{-\delta}
$$
for some fixed $0<\delta<\alpha/2$. Replacing $1/p$ by
$1/(p-J')$ costs $O_R(J_t t^{-\alpha})$, excluding the
occupied primes costs $O_R((\ln t)t^{-\alpha})$, and all the
deleted primes together cost $O(t^{-\alpha/2})$.

Expanding distinctness of the $l_0$ assigned primes by
inclusion-exclusion, each singleton contributes this saving,
and a block of $j\ge2$ repeated labels costs
$O_{l_0}(t^{-\alpha(j-1)})$. Thus the sum over reinsertions
is $O_{l_0,R}(t^{-\delta l_0})$ relative to each residual
record. Sum the record probabilities and the $O(J_1^{l_0})$
choices of marked shifts, with $\delta l_0>A+2$. This gives
$O_R(t^{-A-1})$ in total, including the exceptional events.
This proves (3).

## 5. The limiting law including the targets

With the first list of offsets, put
$$
    W=(Z_0,\ (Z_{D_i}-V_{b_i+m_i})_{1\le i\le r}).
$$
Averaged over all choices, $W$ converges in distribution to an
independent vector. Its first entry has density $g_{q,a}$.
Entry $i$ after the first is the difference of two independent
draws from $g_{q_i,u}$ conditional on a common uniform residue
$u\bmod q_i$. In particular its density at zero is
$$
          q_i^{-1}\sum_{u\bmod q_i}\int_{\mathbb R} g_{q_i,u}(z)^2\,dz>0.
$$

To verify the convergence, first keep a fixed finite list of primes
and shifts. Given the residues for $n$, each $b_i+m_i$ tends to
uniform residues on this list, independently for different $i$.
At primes dividing $q_i$, the shifted model residues $U_p+D_i$
agree with these targets. At all other primes in the list, the
independent random progression for $h_i$ makes $U_p+D_i$ uniform
and independent of the targets and of the other coordinates in
the limit. This follows by counting in the fixed modulus, uniformly
in the locations of all the intervals. It proves the assertion on
the finite lists, including independence from $Z_0$ in the limit.

The discarded shifts have geometrically small total weight. At
fixed shifts the discarded primes above $y$ cost $O(1/y)$ in
mean in the model once $y>q$. In the actual targets the
[short interval estimate (3)](short-tail-windows.md#1-uniform-comparison-with-independent-residues)
gives mean cost
$$
             O(1/y+(1+\ln\ln\ln X)/k)
$$
uniformly in $b_i$. Replacing the linear numerators by $b_i+m_i$
in the normalized targets costs $O(1/X)$. This proves the weak
convergence by taking both finite cutoffs to infinity.

## 6. Passing to shrinking boxes

Work modulo $4$ so that small neighborhoods of the target
$(v,0,\ldots,0)$ have no unwanted translates on the support.
For (1) use a nonnegative smooth bump $\psi\le1$ supported in
$(-1/8,1/8)$ with positive integral. Periodize $\psi(x/\rho)$
with period $4$. Its coefficient at frequency $l/4$, $l\in\mathbb Z$,
is $(\rho/4)\widehat\psi(\rho l/4)$ with the Fourier transform
using $e(-xt)$. Multiply the translates for the $R$ coordinates.
After division by $\rho^R$, frequencies with $\max|l_j|>H$
cost $o(1)$ even by absolute summation, since $\rho H=2^k$
and the transform decays faster than any power. For the rest,
(3) bounds the contribution of a dyadic shell by $O(t^{R-A})$,
as the target phases have absolute value one and are independent
of the model residues. Thus fixed-frequency convergence from
Section 5 passes through the sum. By Fourier inversion the limit
is the limiting density at $(v,0,\ldots,0)$ times
$(\int\psi)^R$, strictly positive. This proves (1).

For (2) use smooth majorants equal to at least one on $[-1,1]$
in the scaled variable. Sum the upper bounds for the extra
coordinate over the intervals before averaging the offsets.
Now $R=r+2$. After division by $\rho^{R-1}$ there is an extra
factor bounded by $O(\rho|\mathcal I|)$ in the absolute bound
for each frequency. It is uniformly bounded and tends to zero
in mean. The same summable shell bound applies, while every
fixed frequency contributes $o(1)$. This proves (2) in the
model. The record comparison in Section 2 applies to the
whole union at once and completes the proof.
