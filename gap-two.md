# Exact one-bit pairs separated by two

Let $a_n=\varphi(n)/2$ and $s_n=\sum_{j\ge1}2^{-j}a_{n+j}$.
Use prime endpoints $p\equiv3\bmod4$ with $p\equiv2\bmod101$.
Then $a_p$ is odd and $a_{p-2}$ is even since $101\mid p-2$.
These give an exact midpoint modulo two with coefficients $+1,-1$.

**Theorem.** There is a constant $c>0$ such that for every
sufficiently large $X$ and
$$
                \exp(-c\sqrt{\ln X})\le\delta=o(1)
$$
there are $\gg\delta X/\ln X$ such primes in $[2.45X,2.65X]$
with
$$
                         |s_p-s_{p-2}|\le X\delta .             \tag{1}
$$
One can prescribe either strict sign of the difference. For each
pair the prime number theorem in the same class modulo 404 gives $\gg X/\ln X$ depths $K\in[X,1.05X]$ with $p-K$ prime
$3\bmod4$ and $101\mid p-2-K$. Thus $a_{p-2-K}$ is even and the current
pairing is odd as well.

The gap of two is the first possible fixed gap for these unit
coefficients when the **later** endpoint is prime. At gap one,
$s_p-s_{p-1}=(s_p-a_p)/2$ and $s_p\le3p/8+O(1)$ using
$\varphi(p+1)\le(p+1)/2$ in the first term. Thus the difference
has magnitude $\gg X$.

For the [irrationality test](one-bit-unit.md), a bound tending
to zero in absolute units would suffice. Here the saving is
relative to $X$. Section 4 below isolates a signed integral estimate
that would give a vanishing absolute bound.

## 1. The local law at a prime

The recurrence for the tails gives
$$
     W_p=\frac{8(s_p-s_{p-2})}{p}
           =3\frac{2s_p}{p}-2\frac{\varphi(p-1)}p-\frac{p-1}p.  \tag{2}
$$
Take independent uniform **nonzero** residues $U_r$ at the primes
$r$, except that $U_{101}=2$. Define
$$
  F_j=\prod_{r:\ U_r=-j\bmod r}(1-1/r),\quad
  Z=\sum_{j\ge1}2^{-j}F_j,\quad F=F_{-1},\quad W=3Z-2F-1.
$$
The fixed class modulo four already gives the only nonzero
residue modulo two. Every fixed product is positive almost surely
by convergence of $\sum_r1/(r(r-1))$.

Use [the prime average](prime-transfer.md) with $w$ supported
inside $(2.45,2.65)$, restrict to the two stated classes, and
divide by its restricted mass, which tends to
$\int w/\varphi(404)>0$. Denote the resulting expectation by
$\mathbb E_X$. Then $W_p$ converges in distribution to $W$.
For finitely many primes and shifts this follows from the
prime number theorem in fixed reduced progressions. Shifts beyond
$J$ cost $O(2^{-J}(1+J/X))$. Replacing linear numerators by $p$
in the Euler products costs $O(1/X)$ after weighting. For
$101<Y\le X^{1/100}$, removing primes above $Y$ at any shift
$-1,1,\ldots,J$, $J=O(\ln X)$, costs on average
$$
                  O(1/Y+(\ln X)X^{-1/100}).                    \tag{3}
$$
Indeed up to $X^{1/100}$ use the
[progression bound](prime-transfer.md#2-a-comparison-by-maximum-fourier-coefficient)
and sum $O(1/(r(r-1)))$. A zero residue at $r$ cannot occur for
the sampled prime. Above this range use $O(\ln X)$ distinct prime
factors per integer. In the limiting model the cost is $O(1/Y)$.
This proves the convergence by fixed truncation.

## 2. Fourier decay

Write $e(x)=\exp(2\pi i x)$. We prove for some $c_1>0$
$$
   |\mathbb E_X e(t W_p)|\ll(1+|t|)^{-4}\quad
          (|t|\le\exp(c_1\sqrt{\ln X})).                        \tag{4}
$$
For the model we will also use the following uniform version.
For $0\le b\le1$ put $W(b)=3Z-2bF-1$. We may condition on
$U_r=1$ at all primes in one interval above 101 whose reciprocal
sum is at most any fixed $C_0$. Then
$$
         |\mathbb E e(tW(b))|\ll_{C_0}(1+|t|)^{-4}              \tag{5}
$$
at all real frequencies. An empty interval is allowed.

Take $t$ positive and sufficiently large. Put
$J=\lceil12\log_2 t\rceil$, $Y=t^{12}$. Truncate $Z$ at $J$
and all random Euler products at $Y$, retaining any conditioned
factors exactly, including those larger than $Y$ in (5).
By (3) and its model analogue, the expected phase error is
$O(t^{-9})$ in the required ranges. The truncated phase for (4)
times the class indicator is a function of the records in
[the prime transfer proposition](prime-transfer.md#2-a-comparison-by-maximum-fourier-coefficient).
Use that proposition with $A=2$. Taking $c_1$ sufficiently small
ensures $Q_0\le X^{1/100}$. Thus it suffices to prove the model
bound even after multiplying by any character of conductor $f$
with $\ln f=O((\ln t)^2)$, including the trivial character in (5).

Here are details of the changes to the
[marked prime calculation](carry-density.md#3-rapid-decay-in-the-independent-residue-model).
In $t^\alpha<r\le t^{1/2}$ omit the conditioning interval and
all primes dividing $f$. The latter have reciprocal sum
$O(t^{-\alpha}(\ln t)^2)$. Take $\alpha>0$ sufficiently small,
depending on $C_0$, so the remaining reciprocal sum exceeds
$60$ by Mertens' theorem. Fix all random residues outside the
remaining band. This fixes the character and the class indicator.
Each band prime is larger than $2J+2$ and can hit just one of
the $J+1$ shifts $-1,1,\ldots,J$, each with probability $1/(r-1)$.
A specified hit has weight
$$
                            w_r=1/(r-J-2)
$$
relative to the no-hit state.

Let $J_1=\lfloor(\log_2 t)/4\rfloor$. For any fixed positive
integer $l$, the probability of fewer than $l$ occupied shifts
among $1,\ldots,J_1$ is at most
$O_l(J_1^l)\exp(-60(J_1-l))=O_l(t^{-10})$ by a union bound.
The total number of hits is $O_\alpha(\ln t)$ outside probability
$O(t^{-10})$, by the factorial moment estimate (8) in the same
calculation. Mark one prime uniformly at each of the first $l$
occupied early shifts and temporarily change these to no hits.
In the sum over ways of reinstating the distinct prime labels,
each restored label at $j$ supplies the factor
$$
        w_r e(-v_j/r),\qquad v_j=3t\,2^{-j}F_j^{\rm rest}.
$$
Here $F_j^{\rm rest}$ omits the marked label. It is independent
of all the restored labels. In particular the negative shift
does not change on restoration because no marked prime can hit
it. The marking probabilities depend only on the remaining hit
counts and are at most one. The product estimate of Mertens and
the bounded reciprocal sum of the forced primes give
$t^{3/4}/(C\ln t)\le v_j\le 3t$.

For some $0<\beta<\alpha/2$ the sum of each factor over the
available labels is $O(t^{-\beta})$ by
[the reciprocal prime sum estimate](carry-density.md#2-an-exponential-sum-over-primes)
and partial summation. Indeed the conditioning removes at most
one interval from the band. Removing primes of the conductor
and the $O_\alpha(\ln t)$ occupied labels costs
$O(t^{-\alpha}(\ln t)^2)$, and replacing $1/r$ by $w_r$
costs $O(Jt^{-\alpha})$. To require distinct restored labels
expand the distinctness indicator by inclusion-exclusion.
A singleton gives the stated saving and a block of $k\ge2$
equal labels costs $\sum_r w_r^k\ll_k t^{-\alpha(k-1)}
\le t^{-k\beta}$ up to a constant. Thus each list of marked
shifts costs $O_l(t^{-\beta l})$ after summing the remaining
record probabilities, whose sum is at most one.
Choose $l$ with $\beta l>10$ and sum over $O_l(J_1^l)$ lists.
This proves the required bounds (4) and (5).

## 3. Strict positivity at zero

Decay alone would allow a zero of the density at the target.
We first vary the coefficient of just the negative shift.
By (5) each $W(b)$ has a continuous density $g_b$ uniformly
bounded and equicontinuous in $b$. We have
$$
                      \Pr(0<3Z-1<2F)>0.                        \tag{6}
$$
For example prescribe $U_r=-1$ at all primes through a large
fixed cutoff except 101, with $U_{101}=2$. Retaining only those
primes gives $F=1/2$. The terms at $j=2,3,4$ alone give
$Z\ge1/4+1/16+1/24>1/3$. In the other direction, using
$F_1\le1/2$, $F_2=1$, $F_3=1/2$, $F_4=2/3$,
$F_5\le1/2$ and bounding later factors by one gives
$Z\le 2/3-1/64$. These margins are fixed. The expected
decrement from higher primes is arbitrarily small as the
cutoff grows, proving (6) by Markov's inequality.

Average $\Pr(|W(b)|<a)/(2a)$ over $b\in[0,1]$ and let
$a\downarrow0$. The density bound permits dominated convergence.
For each outcome in (6) the integral over $b$ tends to
$1/(2F)>0$. Thus Fatou's lemma gives $\int_0^1 g_b(0)\,db>0$.
Fix $0<b_*<1$ with $g_{b_*}(0)>0$.

Now for $R\to\infty$ take the consecutive primes starting just
above $R$ until the product of $(1-1/r)$ first falls below $b_*$.
The product tends to $b_*$ and the reciprocal sum stays bounded.
For the original model $W=W(1)$, condition on $U_r=1$ throughout
this finite interval. This event has positive probability at each
$R$. The resulting laws converge weakly to $W(b_*)$.
Indeed at every fixed positive shift the forced primes eventually
do not hit, and the old factors removed from both positive and
negative shifts have expected cost $O(1/R)$. At the negative
shift the new factors multiply to the desired number.
The remaining positive shifts have geometrically small aggregate
weight after any large fixed cutoff. By (5) Fourier inversion
now gives convergence of the conditional densities at zero.
For some fixed interval the conditional density there is positive.
The unconditional density $g_1$ dominates this continuous density
times the positive probability of the conditioning event, first
almost everywhere and then everywhere. Hence $g_1(0)>0$.

## 4. Shrinking the interval

Let $\psi$ be a nonnegative nonzero smooth function supported in
$(0,1)$ or $(-1,0)$ according to the desired sign. With
$\widehat\psi(t)=\int\psi(u)e(-tu)\,du$, Fourier inversion gives
$$
  \delta^{-1}\mathbb E_X\psi(W_p/\delta)
      =\int_{\mathbb R}\widehat\psi(\delta t)
                           \mathbb E_X e(tW_p)\,dt
      \longrightarrow g_1(0)\int\psi .                         \tag{7}
$$
Indeed up to $T=\exp(c_1\sqrt{\ln X})$ use (4) and fixed-frequency
convergence. Above $T$ the absolute contribution is
$O(\delta^{-1}(\delta T)^{-3})=o(1)$ for
$\delta\ge T^{-1/2}$. This proves (7) with $c=c_1/2$. Since
each sampled prime has probability $O((\ln X)/X)$, (2) gives
the stated count in (1).

For irrationality it would suffice to use $\delta=o(1/X)$
along an unbounded sequence and prove that the **real part** of
$$
          \int_{|t|>T}\widehat\psi(\delta t)\mathbb E_X e(tW_p)\,dt
$$
stays above $-g_1(0)\int\psi$ by a fixed positive margin.
The portion up to $T$ still converges as before, so this would
force some prime with $0<|s_p-s_{p-2}|=o(1)$. For rational $S$
with odd denominator part $q$ the integer $q(s_p-s_{p-2})$
is odd for every such large prime.

This remaining problem needs control of a signed integral. In
particular extending the uniform fourth-power envelope (4)
through frequency $X$ is impossible. For any $U>0$,
$$
 \int_{-U}^U(1-|t|/U)|\mathbb E_X e(t W_p)|^2\,dt
                   \gg U(\ln X)/X
$$
by the nonnegative Fourier transform of the triangle and the
diagonal terms, since the measure uses $O(X/\ln X)$ points.
At $U=X$ this diverges, whereas the proposed envelope would
bound the integral by a constant.
