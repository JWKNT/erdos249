# What one middle totient must do on the forced trials

The [three retained bands](paired-band.md) give a four on the original pair. Avoiding a forbidden output on the full series would require the remaining bits to supply almost exactly half a turn. Here we show that at almost every interior offset, **one actual totient alone** supplies a contribution equidistributed on the circle, even on the thin set of starts where we arranged that four. Thus if there are no hits, deleting that entry from the remaining bits must change a sum concentrated at a half-integer into one that is very nearly uniform.

A [version using only proper divisors](#6-removing-the-contribution-from-small-primes-and-all-prime-cofactors) drops every prime cofactor. The estimate below gives a sufficient test on the sum after deletion. It uses only the bits between the bands. A bias in that shorter sum gives a quantitative lower bound on the number of original hits, at the same scale and gap. We have not proved the required bias.

## 1. What to measure

Use the parameters and the construction of [the paired theorem](paired-band.md#1-result-for-the-actual-two-positions) with
$$
 X=2^{m-1},\quad h=\lfloor m^{1/5}\rfloor,\quad
 k=8h,\quad r=h,\quad j=\lfloor\sqrt m\rfloor,\quad
 \lambda=8h/\sqrt m .
$$
Use any one allowed $g$ and put $G=3g$. Fix the word of high-slot changes chosen there for target $1/2$. Let $\mathcal S$ consist of **all** starts in the selected interval and progression satisfying the prime exclusions for that word. For the strict gap all observations use the original two signed positions with odd pairing at the earlier depth. The same proof works for every gap allowed by the paired theorem.

Write $b(a)=\varphi(a)-\varphi_*(a)$. This is the integer made up of just the omitted bits. Take
$$
 D_n=t_n-t_n^*,\quad d=\lceil m^{.95}\rceil,\quad
 d\le l\le m-d,\qquad l-G\le-3\quad\text{or}\quad l-G\ge d.
$$
Thus only $O(d)=o(m)$ offsets in $[1,m]$ are unavailable, even when the windows overlap. Delete the argument $z=3n+l$ in **both** windows. With $b_z(a)=\mathbf1_{a\ne z}b(a)$ measure
$$
 V_l(n)=\sum_{i=8h-2}^{m-6h} 2^{-i-3}
               \big(b_z(3n+G+i)-b_z(3n+i)\big)\pmod 1.          \tag{1}
$$
There is an explicit coefficient
$$
 \beta=\begin{cases}
       -2^{-l-3}, & l-G\le-3,\\
       2^{-(l-G)-3}(1-2^{-G}), & l-G\ge d .
       \end{cases}
$$
Then
$$
               D_n\equiv V_l(n)+\beta\varphi(z)+O(2^{-2h})
                       \pmod 1.                               \tag{2}
$$
Indeed $2^{8h}\mid b(a)$, so terms before the range of (1) are integral. Later terms cost $O(2^{-2h})$ since $b(a)<2^{m-8h}$ and is zero outside the block. At $z$, each active weight is at an offset in $[d,m-d]$. Thus the retained high bits vanish modulo one after weighting, and the retained low and central bands cost $O(2^{j+h-d})$. The upper occurrence at offset at most $-3$ contributes an integer.

Write $e(x)=\exp(2\pi i x)$. We specify below a set $\mathcal G_l\subset\mathcal S$ with $|\mathcal G_l|=(1-o(1))|\mathcal S|$. It is chosen by the presence of prime divisors of $z$ in three intervals. Let $E$ be the proportion of $n\in\mathcal S$ with **some** forbidden output $3,4,5$ at one of the [five weights](five-weights.md) during $n,\ldots,n+h+2$.

**Theorem.** For every allowed $l$ and every nonzero integer $|v|\le2^{h/2}$,
$$
 \left|\frac1{|\mathcal S|}\sum_{n\in\mathcal G_l}
          W(n)e(v\beta\varphi(z))\right|\le 2^{-2h},           \tag{3}
$$
$$
 \left|\frac1{|\mathcal S|}\sum_{n\in\mathcal G_l}
          W(n)e(v V_l(n))\right|\le 2E+O(2^{-h/2}).           \tag{4}
$$
One may take $W=1$, any real polynomial phase $W(n)=e(P(n))$ of fixed degree, or the more general weights in Section 2. Formula (3) is unconditional. For (4), off the hitting starts the [forced cancellation](paired-band.md#1-result-for-the-actual-two-positions) gives $\|D_n-1/2\|<2^{-h}$. Apply (2) and (3) with $-v$, losing at most two per hitting start. The bounds on the whole $\mathcal S$ instead have an additional $o(1)$ error.

Consequently a bias $\epsilon$ in (4) exceeding the error by a factor of two gives at least $\epsilon|\mathcal S|/(4(h+3))$ distinct times with forbidden outputs. If $S$ is rational, $E$ eventually vanishes. For $W=1$, (3) then gives a sharp contrast with the intact $D_n$ via (4). The interval discrepancy of $V_l$ on $\mathcal G_l$ is $O(h2^{-h/2})$ by the Erdős–Turán inequality, whereas $D_n$ occupies an arc of length $2^{1-h}$. This contrast is necessary for simultaneous avoidance.

## 2. The sample and its three prime factors

Choose three disjoint prime intervals
$$
 \begin{aligned}
 \mathcal P&=(2^{m^{.82}},2^{m^{.84}}],\\
 \mathcal Q&=(2^{m^{.85}},2^{m^{.87}}],\\
 \mathcal R&=(2^{m^{.88}},2^{m^{.90}}].
 \end{aligned}
$$
Require $z$ to have a prime divisor in each interval, and the largest prime divisor in each to occur just once. This defines $\mathcal G_l$. Write
$$
                         z=s p q u
$$
for these three respective largest primes $p,q,u$ and the remaining factor $s$. In (3) and (4) we allow
$$
 W(n)=A(p,u,s)B(q,u,s)e(P(n))F(n\bmod M)
$$
where $A,B,F$ are arbitrary complex functions of modulus at most one, $P$ is any real polynomial of fixed bounded degree and $1\le M\le2^{m^{.70}}$. Thus the allowed information includes the residue at every small prime through $m^{.69}$ jointly, by taking their product.

We record quantitative facts on the restrictions on $n$. In the construction of $\mathcal S$ the interval of $n$ has length at least $X2^{-O(h)}$, the imposed progression has modulus $\le2^{O(m^{.70})}$ and all its prime factors are below $2^{O(\sqrt m)}$. Indeed the middle constraints cost $O(h\sqrt m)$ bits, the other conditions $O(h^2+h\ln m)$, and the prime choices in [Section 2 there](paired-band.md#2-the-two-sets-of-congruences) have the indicated sizes. Each prime not used in that progression but included in the sieve excludes at most $2H$ residues, where $H=k+h+6$, and is between $40H$ and $y=2^{O(h)}$. The passage from $3n-3$ to $n$ is invertible at these primes. In particular
$$
                         |\mathcal S|\ge X2^{-O(m^{.70})}.      \tag{5}
$$

Here are details also allowing the restrictions inside exponential sums. Let $R(n)$ count the primes witnessing an excluded residue. Replace $\mathbf1_{R(n)=0}$ on the progression by
$$
                  \sum_{i=0}^b(-1)^i\binom{R(n)}i,\qquad
                  b=\lceil C h\ln m\rceil .
$$
Its pointwise error is at most $\binom{R(n)}{b+1}$. In the independent residue model the total mean $\sigma$ of $R$ is $O(h\ln m)$ by Mertens' estimate. The probability $P_0$ of zero hits is at least $\exp(-2\sigma)$. The error in mean is at most $\sigma^{b+1}/(b+1)!\le 2^{-10h}P_0$ for sufficiently large fixed $C$. In the actual count each expanded prescription costs at most one additional error by the Chinese remainder theorem. There are at most $(1+2Hy)^{b+2}=2^{O(h^2\ln m)}$ prescriptions including the error bound. Thus with $Z$ the count before sieving, the actual absolute error summed over the progression is at most
$$
                  2^{-10h}Z P_0+2^{O(h^2\ln m)}.
$$
The same comparison with the independent main term proves (5) and $|\mathcal S|=(1+O(2^{-9h}))ZP_0$.

We can simultaneously require divisibility of $3n+l$ by one or two distinct primes from the three displayed intervals. These conditions are at fresh primes. The same calculation gives relative frequency $(1+O(2^{-8h}))/D$ on $\mathcal S$, where $D$ is their product. This works also for the square of one prime, since always $D\le2^{2m^{.90}}$. In each interval the reciprocal prime sum is $\asymp\ln m$. Hence the count of prime divisors has mean $\asymp\ln m$ and variance $O(\ln m)$, by expanding the second moment. Chebyshev's inequality and the sum over prime squares give
$$
                  |\mathcal S\setminus\mathcal G_l|
                           \ll |\mathcal S|/\ln m .             \tag{6}
$$

## 3. Reduction to a polynomial sum

The last expansion also works with any summand of modulus at most one. The combined progression indicators have additive Fourier coefficient sums in absolute value at most one **per prescription**, including the main progression. The factor $F$ costs at most $M$ by discrete Fourier expansion. The condition that $z$ belong to the required interval and $z\equiv l\bmod3$ costs $O(m)$ more. Indeed use a cyclic group of order $2^{2m}$ for the interval and sum the geometric bound on the Fourier coefficients. This works on $1\le z<2^{2m}$, with the congruence handled separately. All the new linear phases can be absorbed into a polynomial in $z$ using $n=(z-l)/3$ on the required class.

Split $s,p,q,u$ into dyadic boxes with respective lower endpoints $S_0,P_0',Q_0,U_0$. We need only boxes with $S_0P_0'Q_0U_0\asymp X$, since these contain all contributing integers, and all products in them lie below $2^{2m}$. We can restrict the interval expansion just described to these boxes. At fixed $s$, the conditions on $p,q,u$ are separate. Each is prime in its assigned band, larger than every prime factor of $s$ in that band. Thus the indicators may be included in $A,B$. No multiplicity factor is required because the original choice was unique.

Put $R_*=m^{.74}$. By (5) and the losses $2^{O(m^{.70})}$ above, it suffices in each box to bound the absolute sum by $O(X2^{-R_*})$ for weights $A B$ and the phase
$$
        v\beta\varphi(s)(p-1)(q-1)(u-1) + P_*(spqu),             \tag{7}
$$
where $P_*$ is an arbitrary real polynomial of the same fixed degree bound, increased to at least one. The variables $p,q,u$ can now range over full intervals of integers with zero weights at unwanted points. Extend the phase as (7) also at zero-weight points. This step uses multiplicativity at the actual sites.

## 4. Three variables and the constant term

Fix $s$. Suppose the absolute mean over the three integer intervals of the weighted exponential in (7) exceeds $\delta=2^{-R_*}$. Write $\gamma=v\beta\varphi(s)$, and $\alpha$ for the linear coefficient of $P_*$. Let $\Delta=2^{O_D(R_*)}$ denote a quantity which may increase from line to line, where $D$ bounds the degree. All three side lengths exceed any such $\Delta$ for large $m$.

At least a $\delta/2$ fraction of the $u$ slices have absolute mean over $p,q$ greater than $\delta/2$. On each such slice the [mixed coefficient estimate (7)](chen-exterior-twists.md#4-polynomial-twists) implies that for some integer $1\le a_u\le\Delta$,
$$
              \|a_u((\alpha s+\gamma)u-\gamma)\|
                              \le\Delta/(P_0'Q_0).             \tag{8}
$$
For clarity, the estimate applies with different side lengths. In its proof the one-variable inverse estimate in $p$ gives precision $\Delta(P_0')^{-a}$ for coefficient $a$. The interpolation in $q/Q_0$ then supplies a further $Q_0^{-b}$ for coefficient $b$. This controls all mixed coefficients in coordinates translated to start at one. Taking the mixed derivative at $p=q=0$ multiplies the errors by at most $O_D((P_0')^{a-1}Q_0^{b-1})$, so the same common denominator gives (8). Only the linear term of $P_*$ contributes to that derivative.

By pigeonholing $a_u$ we have (8) with one $a$ at $\ge U_0/\Delta$ different $u$. For two of them with positive difference $w\le\Delta$ this gives
$$
           wa(\alpha s+\gamma)=b+\epsilon,\qquad
             b\in\mathbb Z,\quad |\epsilon|\le\Delta/(P_0'Q_0).
$$
We cannot just multiply this error by the largest $u$. Instead on the same dense set we have
$$
                       \|u\epsilon-wa\gamma\|\le\Delta/(P_0'Q_0).
$$
Here $U_0$ may be much larger than $P_0'Q_0$. Put $\rho=\Delta/(P_0'Q_0)$ large enough to bound both errors. If $\epsilon\ne0$ the number of solutions is
$$
       O((1+U_0|\epsilon|)(1+\rho/|\epsilon|)).
$$
This follows by counting the integers in range, then the length per integer. Since $|\epsilon|\le\rho$ and $\rho$ beats every fixed inverse power of $\Delta$, the count forces $|\epsilon|\le\Delta\rho/U_0$ after enlarging $\Delta$. This also holds for $\epsilon=0$. Substituting back yields
$$
       \|a'\beta\varphi(s)\|\le\Delta/(P_0'Q_0)
                  \quad\text{for some }1\le a'\le\Delta,       \tag{9}
$$
taking $a'=wa|v|$. Crucially the additive twist has disappeared. This is why we used a third prime.

## 5. Counting the exceptions in (9)

In our boxes
$$
      S_0\ge 2^{m-O(m^{.90})},\qquad
       2^{-m+d-4}\le|\beta|\le2^{-d},\qquad P_0'Q_0\ge 2^{m^{.82}}
$$
for large $m$. Use the [elementary inverse totient bound (2)](middle-entropy.md#1-an-elementary-estimate-for-the-inverse-of-the-totient) at size $2S_0$ and parameter $m^{.77}$. Apart from $O(S_0\exp(-m^{.77}))$ exceptional $s$, each integer value $\varphi(s)$ occurs at most $2^{O(m^{.77}\ln m)}$ times. This estimate counts multiplicities after the exceptions are removed.

For each fixed $a'$ of (9) put $b'=a'|\beta|$ and $\rho=\Delta/(P_0'Q_0)$. Counting ordinary integers $1\le y\le 2S_0$ with $\|b'y\|\le\rho$ costs at most
$$
    O((1+S_0 b')(1+\rho/b'))\ll S_0(b'+\rho).
$$
Indeed $S_0 b'\to\infty$. Both $b'$ and $\rho$ are at most $2^{-.5m^{.82}}$. Summing over $a'$ and multiplying by the multiplicity bound leaves $O(S_0 2^{-2R_*})$ exceptional $s$ including the discarded ones. Use the trivial bound there and the slice argument on all other $s$. This proves the box bound, hence (3) and (4).

This proof gives cancellation for a genuine site without assuming any independence between different shifted totients. It is precisely cancellation against the **rest of the actual arithmetic sum** in (1) that we cannot infer from (3). For example a weight chosen to cancel $e(v\beta\varphi(z))$ directly need not have the separated form of Section 2.

## 6. Removing the contribution from small primes and all prime cofactors

There is a further simplification of the remaining arithmetic in (1). Set $Y=m^{.70}$. For each argument $a$ of (1) other than $z$ write $a=d_a r_a$ with $d_a$ composed of all the prime powers of $a$ at primes $\le Y$. Use
$$
       L(a)=\varphi(d_a)
              \sum_{\substack{f\mid r_a\\1<f<r_a}}\varphi(f).
$$
In particular **every prime cofactor contributes zero**. All queried divisors $f$ here are $\le 4X/Y$ and have no prime factor through $Y$. Form $V_l^{\rm div}$ by replacing $b_z(a)$ in (1) by $L(a)$, still putting zero at $z$ and still using the two unit signs. Then (4) holds also for $V_l^{\rm div}$. This version needs no high or low digit extraction at the full arguments.

In fact, for both versions, $P(n)$ and all the separated weights in Section 2 can be chosen separately for each **complete record** of the $v_p(a)$ at these remaining arguments for all $p\le Y$. The normalization is by the whole sample size in (4). In particular one can align the individual complex sums on the different records by arbitrary constant phases. Thus the bound applies to the sum of their moduli, without a claim about the relative error on a single very rare record.

To prove this extra uniformity, fix a prime $p\le Y$. Choose an argument attaining the largest exponent $t$, breaking ties by the first occurrence in a fixed ordering. Knowing this argument modulo $p^{t+1}$ determines every valuation in the record at $p$ by adding the known differences of offsets. Its own residue is one of at most $p$ multiples of $p^t$. There are $O(m)$ choices of argument and $O(m)$ choices of $t$. The data for this prime select one residue class of $n$ if consistent, since the congruence has the form $3n+c\equiv b\bmod p^{t+1}$. This is still one class modulo the reduced modulus for $p=3$. Inconsistent choices, including violations of the tie rule, are discarded. The combined partition therefore has at most
$$
                 \prod_{p\le Y} O(m^2 p)=2^{O(m^{.70})}
$$
cells by the prime number theorem. Each is one residue class, of arbitrary modulus. Its indicator costs one in absolute Fourier coefficient sum, so Section 3 absorbs the loss before applying Section 4.

It remains to verify the change to $L$. Arguments $a$ with $r_a=1$ can be discarded at negligible cost. There are at most $(2m+1)^{\pi(Y)}=2^{o(m)}$ such integers below $4X$, by enumeration of the exponents. There are $O(m)$ possible slots, each injective in $n$, so by (5) the discarded proportion is $2^{-m+o(m)}$.

At every remaining argument the elementary identity $\sum_{f\mid r_a}\varphi(f)=r_a$ gives
$$
              \varphi(a)=\varphi(d_a)(a/d_a-1)-L(a).
$$
The first term is affine in $n$ once the record is fixed. In passing from $\varphi(a)$ to $b(a)$, the total weighted low and central bands in (1) contribute $O(2^{-h})$ modulo one by [the congruences at both starts](paired-band.md#2-the-two-sets-of-congruences). Indeed at each start the terms are integral before their respective cutoffs. Dropping any terms preserves this statement and can only reduce the sum of absolute tail bounds. The high bands in (1) contribute a **fixed** value modulo one. At offsets $\le m-k-3$ they vanish modulo one. The later offsets in (1) are among the high slots with fixed floors from [the chosen word](paired-band.md#3-the-shared-high-slots). The argument applies separately at each start even when the two windows share an argument.

It follows that $V_l(n)+V_l^{\rm div}(n)$ is an affine function of $n$ depending on the record, up to $O(2^{-h})$ modulo one. This changes a harmonic through $2^{h/2}$ by $O(2^{-h/2})$ after absorbing that affine twist. Apply (4) at $-v$. In particular any persistent bias of the proper-divisor sum on the stated sample, even after choosing the twist separately for each record, would force forbidden outputs at unbounded scales on the original two positions.

## 7. Checking the bookkeeping

The [overlap verifier](experiments/paired_overlap.py) enumerates 2,624 finite signed deletions, including cases where a single deleted argument occurs at two different offsets. It also checks the proper-divisor identity through the two full windows with small primes through eleven, and 21 complete grids of shared high-slot changes. Some gaps were chosen just to exercise the overlap cases. These checks concern the exact arithmetic identities, without any inference about the asymptotic distribution.
