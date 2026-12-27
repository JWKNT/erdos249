# Every prescribed sign word at a fixed start by varying the auxiliary prime

Keep the original lengths, gap, pairing, signs and last remote row of [the auxiliary-prime argument](paired-intact-steps-primes.md). Sample the legal primes in any fixed proportional interval $[c m^3,d m^3]$, $1\le c<d\le2$. Put $B=\ln m$, $b=\sqrt B$, $R=2N-1$, $l=2\Pi p_*$ and
$$
            W_l(t)=D_L^t(2R)-D_\infty^t(2R),\qquad
            \Lambda=1/(8\ln2).
$$

**Theorem.** Let $t$ be any prescribed start. Choose integer offsets $0=k_1<\cdots<k_s=K$ with all the indicated starts in the scan. Allow $s,K$ to grow subject to
$$
                         K\le b/6000.                    \tag{1}
$$
For any real rotations $y_j$ and signs $\sigma_j\in\{-1,1\}$, simultaneously for all $1\le j\le s$ the conditions
$$
      \sigma_j\sin(2\pi(y_j+W_l(t+k_j)))>\frac{2^{-s}}{16}       \tag{2}
$$
hold on a proportion at least $10^{-5}\,2^{-s}$ of the legal auxiliary primes for large $m$. At each time one may independently replace $W_l$ by either true omitted last row $U_{R,i}$. For $2^s=o(B)$, in particular for every fixed word, the conditions can be required **simultaneously** for $W_l$ and both $U_{R,i}$ with the same signs and rotations. The simultaneous conclusion also holds throughout the length range (1) at all but $O(m^{-1+o(1)})$ of the starts in any interval of at least $m^2$ consecutive starts. The rotations can vary with all the given data except the sampled prime. In particular all words on consecutive starts are allowed through length $\lfloor\sqrt{\ln m}/6000\rfloor+1$.

Section 9 transfers the prescribed signs to strict comparisons of the full means in the nonzero one-point case. Section 10 gives a single positive-density subset of primes at the specified start on which the signs are asymptotically uniform. Neither assertion rules out exact agreement of the actual and omitted phases.

The numerical saving in the proof is small. In a pair of active labels we replace the classical Brun–Titchmarsh coefficient 6 by
$$
                     \frac{72}{13}=5.5384615\ldots
                         <8\ln2=5.5451774\ldots.              \tag{3}
$$
The bound holds after summing over the pairs, uniformly in their reduced residues. This permits retaining just rows with **exactly one** active label, even at an arbitrarily prescribed phase.

The proof in §§1–3 adapts the modular-fraction setup of [Brice Pouly, §§2, 9–10](https://hexagonmath.org/pdf/2612.06898v1#page=3). His preprint proposes a stronger coefficient $36/7$ for almost all moduli at exponent $2/3$. We give the full weaker estimate needed here using an elementary sixth moment and [Iwaniec's published linear sieve, Theorem 1](https://matwbn.icm.edu.pl/ksiazki/aa/aa37/aa37127.pdf#page=2). No moment estimate or prime-distribution theorem from the preprint is assumed.

## 1. An elementary sixth moment

In this section $x$ is a large parameter and all lengths are at most a fixed power of $x$. For $1\le H\le V$, $Q\ge2$, and complex weights $|a_{n,h}|\le1$ independent of $q,z$, order the pairs
$$
                  1\le n\le V,\qquad 0<|h|\le H
$$
in any fixed order common to the moduli. For each prefix $J$ let
$$
       S_{q,z}(J)=\sum_{\substack{(n,h)\in J\\(n,q)=1}}
                            a_{n,h}\, e(zh\overline n/q)
$$
where $\overline n$ denotes the inverse modulo $q$. Then
$$
   \sum_{Q<q\le2Q}\ \sum_{z\bmod q}\ \max_J |S_{q,z}(J)|^6
          \le x^{o(1)}\big(Q^2(HV)^3+Q(HV)^6\big).              \tag{4}
$$

First count exact equalities of two three-term sums of fractions $h/n$ in the list. Suppose first all six fractions are reduced. Write $D=\operatorname{lcm}(n_1,\ldots,n_6)$. Every prime power exactly dividing $D$ must divide at least two denominators. Indeed after multiplying the equality by $D$, one uniquely maximal prime exponent would leave exactly one term nonzero modulo that prime. Thus $D^2\mid\prod_i n_i$, so $D\le V^3$. For given $D$ there are at most $\tau(D)^6$ possible denominator lists.

Given the list and the first $i-1$ numerators, the next signed numerator is in at most one class modulo
$$
        d_i=\frac{n_i}{(n_i,\operatorname{lcm}(n_{i+1},\ldots,n_6))},
        \qquad\prod_i d_i=D ,
$$
with empty least common multiple one. Indeed the partial sum through $i$ times the least common multiple of all later denominators must be integral. This gives the congruence, and the product telescopes. Write $\rho=\ln H/\ln V$ for $V>1$. Since $1\le d_i\le V$, the number of choices is at most
$$
             1+2H/d_i\le3H d_i^{-\rho}.
$$
Consequently the number of exact equalities is at most
$$
       x^{o(1)} H^6\sum_{D\le V^3}D^{-\rho}
                     \le x^{o(1)}(HV)^3 .
$$
This includes $\rho=1$ by a logarithmic loss, and $V=1$ is trivial.

For general fractions, the sixth root of the number of exact equalities is the $L^6$ norm of $\sum_{n,h} e(t h/n)$ averaged over a period common to all denominators. Group the fractions by $g=(n,h)$, reduce each group and apply Minkowski's inequality. The norm is at most $x^{o(1)}\sum_{g\le H}(HV)^{1/2}/g$, giving the same count.

For a fixed block of pairs expand the sixth moment and use orthogonality in $z$. Exact equalities contribute at most $O(Q^2)$ per tuple. For a nonzero rational difference, a contributing $q$ divides the nonzero numerator after clearing denominators, an integer of polynomial size in $x$. Hence these tuples contribute at most $Qx^{o(1)}$ each by the divisor bound. This proves (4) without the maximum. For the maximum, pad the ordered list with zeros to a power of two. Every prefix is a union of $O(\ln x)$ disjoint dyadic blocks, so Hölder reduces the maximum to a sum of sixth powers over all blocks with a logarithmic loss. At each fixed scale a tuple can occur in at most one block. The identical counting bounds thus suffice, proving (4).

## 2. Summing the bilinear remainder over the moduli

Take $x=m^3$ and $Q=x^{2/3+o(1)}$. Set
$$
       M=x^{1/6-\sigma},\qquad N_1=x^{7/36-\sigma},\qquad
       \eta=\sigma/100
$$
for any sufficiently small fixed $\sigma>0$. Here $N_1$ denotes a sieve length. For the interval $I=(cx,dx]$ and any reduced $a\bmod q$, write
$$
    r_q(j;a)=\#\{u\in I:u\equiv a\bmod q,\ j\mid u\}
                -\mathbf1_{(j,q)=1}\frac{|I|}{qj}.
$$
For any common coefficient sequences $|\alpha_v|,|\beta_n|\le1$,
$$
   \sum_{q\sim Q}\max_{a\bmod q}^*
      \left|\sum_{v<M}\sum_{n<N_1}\alpha_v\beta_n r_q(vn;a)\right|
                         \ll_\sigma x^{1-\eta/2}.               \tag{5}
$$
Here $q\sim Q$ denotes $Q<q\le2Q$ and the star restricts to reduced classes.

Convolve $\mathbf1_{(c,d]}$ with a nonnegative smooth kernel of mass one supported on $[-x^{-\eta},x^{-\eta}]$, obtained from one fixed function by dilation. Denote the result by $F$. Replacing the count by weight $F(u/x)$ leaves the main term unchanged. The error in (5) from both endpoint strips is at most
$$
      x^{o(1)}\sum_{q\sim Q}(1+x^{1-\eta}/q)
        \ll x^{o(1)}(Q+x^{1-\eta}).
$$
Indeed each integer in a strip costs at most its ordered three-factor divisor count. This estimate is uniform in the choice of class.

If $(vn,q)>1$ the remainder is zero. Otherwise Poisson summation in $u/(vn)$ gives for the smoothed remainder
$$
        \frac{x}{qvn}\sum_{h\ne0}
                   \widehat F\left(\frac{hx}{qvn}\right)
                      e(ah\overline v\overline n/q),            \tag{6}
$$
where $\widehat F(\xi)=\int F(t)e(-t\xi)\,dt$. Divide the variables $v,n$ into dyadic blocks $U\le v<2U$, $V\le n<2V$, retaining their original bounds. Put
$$
              H=10 x^{2\eta} Q U V/x .
$$
All terms $|h|>H$ cost $O_A(x^{-A})$ even after summing all variables, for any fixed $A$, by rapid decay of the transform of the rescaled kernel. If $H<1$ no terms remain. Otherwise $H\le2V$ and $(2HV)^3\le Q$ for large $x$, since
$$
    H/V\ll x^{2\eta-1/6-\sigma+o(1)},\qquad
    (HV)^3/Q\ll x^{6\eta-9\sigma+o(1)} .
$$

Order the pairs $(n,h)$ by increasing $h/n$ and take weights $a_{n,h}=\beta_n V/n$ on this block and zero elsewhere. As $h/n$ runs from $-H/V$ to $H/V$, the transform factor in (6) has supremum plus total variation $O(x^{2\eta})$. Indeed $\widehat F'$ is bounded absolutely and its argument covers an interval of length $O(x^{2\eta})$. Partial summation bounds the inner double sum by $O(x^{2\eta})$ times the maximal prefix from (4) with the length $2V$ and $z=a\overline v\bmod q$. This argument keeps the ordering and weights independent of $q,v,a$.

Choose a maximizing class at each modulus. For fixed $q$ the points $a\overline v\bmod q$ for the eligible $v$ are distinct, since $M<q$. Apply Hölder over $q,v$, followed by (4). This block of (5) costs at most
$$
   x^{2\eta+o(1)}\,\frac{x}{QUV}
      (QU)^{5/6}\big(Q^2(HV)^3\big)^{1/6}
     \ll x^{1+3\eta+o(1)}
                 \left(\frac{U^2 Q^4}{x^3}\right)^{1/6}
     \le x^{1+3\eta-\sigma/3+o(1)} .
$$
This absorbs the logarithmically many blocks. Including the endpoint strips proves (5).

## 3. The resulting coefficient for two active hits

Apply [Iwaniec, *A new form of the error term in the linear sieve*, Theorem 1, (7)–(9)](https://matwbn.icm.edu.pl/ksiazki/aa/aa37/aa37127.pdf#page=2) to the sequence of integers of $I$ in the reduced class, with reference mass $|I|/q$ and all sieving primes. Take
$$
             D=MN_1,\qquad z=\sqrt D,\qquad
             \omega(j)=\mathbf1_{(j,q)=1}.
$$
The multiplicative local density is $\omega(j)/j$. The dimension-one product condition follows by Mertens with the usual $O(1/\ln w)$ relative error from $w$ onwards. Omitting any primes can only decrease the inverse product. The second condition on prime powers follows from $\sum_{p\ge w}1/(p(p-1))\ll1/w$. Both hold uniformly.

For fixed sieve tolerance $\epsilon>0$ the theorem bounds the prime count by
$$
  \pi(I;q,a)\le\frac{|I|}{q}
    \prod_{p<z}\left(1-\frac{\omega(p)}p\right)
        \{e^\gamma+O(\epsilon)+o_\epsilon(1)\}
       +\sum_j\left|\sum_{v<M,n<N_1}
                          \alpha_{v,j}\beta_{n,j}r_q(vn;a)\right|,
$$
where $\gamma$ is Euler's constant. Indeed $F_{\rm lin}(2)=e^\gamma$ and all primes being counted exceed $z$. The outer sum has boundedly many terms depending on the tolerance. The coefficients are bounded by one and common to the moduli and classes, as specified after (9) of that theorem. Use the version with separate conditions $v,n\mid\prod_{p<z}p$, absorbed in the respective coefficients. For terms at a prime dividing $q$ the remainder already vanishes. Thus (5) applies.

For our moduli $q=p p'$ with $p,p'>m/10$ distinct active primes, both factors exceed $z$. The product is $(1+o(1))e^{-\gamma}/\ln z$. Given any $\xi>0$, choose first $\sigma$ and then $\epsilon$ sufficiently small, so that $2/(13/36-2\sigma)$ with the indicated sieve loss is below $72/13+\xi$. We obtain for all these moduli
$$
       \pi(I;q,a)\le
         (72/13+\xi)\frac{|I|}{\varphi(q)\ln x}+E_q,\qquad
              \sum_{q\sim Q}E_q\ll_\xi x^{1-\eta/2},           \tag{7}
$$
with $E_q\ge0$ independent of $a$.

The dyadic ranges occupied by products of active primes satisfy $Q=x^{2/3+O(1/\sqrt B)}$, so all the power savings hold uniformly. Each $q$ has only one such unordered factorization and $O(B)$ corresponding ordered site pairs. A pair of eligible labels at different primes imposes a reduced class by CRT. After summation and division by the number of primes in $I$, the total effect of the $E_q$ is $O_\xi(x^{-\eta/3})$, even when the ordered pairs are restricted arbitrarily. In particular, if $\mathcal D$ is any set of ordered hit pairs at distinct primes, then
$$
  \sum_{(i,j)\in\mathcal D}
           \Pr(i,j\text{ both hit})
     \le (72/13+2\xi)\sum_{(i,j)\in\mathcal D}
                  \frac1{(p_i-1)(p_j-1)}
                   +O_\xi(x^{-\eta/3}).                        \tag{8}
$$
We sample all primes in $I$ here. In the application only pairs with a candidate first label are needed. At equal primes the corresponding distinct labels cannot both hit, as shown next.

## 4. A larger active triangle and interior labels

Use $P=m/10$, $g=2\Pi$, $Y=X2^{-L}$ and $\alpha=1/4$, so $m e^{\alpha b}\le Y<2m e^{\alpha b}$. Fix
$$
                \tau=.00012,\qquad \delta=.005 .
$$
We start with all primes $p_*$ in $I$, reserving the legality deletion to the end. Use the sites of the omission at $t$,
$$
   n_{v,z,j}=C_{z,j}+(2R+v)g p_*,\qquad
   C_{z,j}=t+zG+L+1+j,\qquad v,z\in\{0,1\},\ j\ge0 .
$$
Through $3m$ slots, the arguments are between $X$ and $4X$. At each site absorb all prime factors above $P$ dividing both the intercept and the slope into the fixed small-prime product $F_{v,z,j}'$. Then $1/B\ll F_{v,z,j}'\le1$ by Mertens and the count of distinct prime factors. In the [exact divisor formula](paired-disjoint.md#2-disjointness-and-exact-cancellation) this leaves a term
$$
        n_{v,z,j}(F_P(n_{v,z,j})-F_{v,z,j}')-\chi_P(n_{v,z,j})
$$
and the term $n_{v,z,j} F_{v,z,j}'(1-\prod_{q}(1-1/q))$, the product over the remaining prime factors above $P$. The fixed part of the first term is absorbed into a rotation at each shifted time. Freezing the linear factor in both terms at $t+zG$ costs in total $O(Y(Nl+m)/X)=X^{-c_0+o(1)}$ for some absolute $c_0>0$, uniformly for $l=g p_*$. We may use $3m$ sites at the base time and only their corresponding suffixes at the later times. The geometric tails cost $O(Y2^{K-3m})$.

Call the remaining prime hit at a site **active** when
$$
                      P<q\le Z_j=P e^{(\alpha+\tau)b}2^{-j}.     \tag{9}
$$
A possible active hit is one reduced class of $p_*$ modulo $q$. Indeed a prime dividing only the slope cannot hit and one dividing only the intercept would require $q=p_*$, impossible in (9). Let $\mathcal A$ be the list of all possible such labels, including coincidences between different sites at a prime. Their total model mass with weight $1/(q-1)$ satisfies
$$
            \sum_{\ell\in\mathcal A}\frac1{q_\ell-1}
                    \le \Lambda_++o(1),\qquad
            \Lambda_+=\frac{2(\alpha+\tau)^2}{\ln2}.
                                                                   \tag{10}
$$
This follows as in [the prime count for the omitted law](paired-poisson.md#4-the-poisson-exponent-and-cancellation), summing $B^{-1}\max(0,(\alpha+\tau)b-j\ln2)$ over $j$ and multiplying by four.

We restrict **only the candidate for the single hit** as follows. Take sites $j\ge K$ and primes
$$
          P e^{\delta b}<p\le P e^{(\alpha-\delta)b}2^{-j}.    \tag{11}
$$
Discard a candidate site if it has a zero determinant with any distinct site through $j\le\lceil 2b\rceil$. The determinant after removing $g$ is
$$
          C_{z,j}(2R+v')-C_{z',j'}(2R+v).
$$
For $v=v'$ it cannot vanish because $G$ exceeds the whole slot range. For $v\ne v'$ vanishing implies $2R+v\mid C_{z,j}$ by coprimality. There is at most one such $j$ per corner. We also discard every candidate prime dividing any nonzero determinant, slope or intercept among the indicated sites. There are $O(B)$ such integers of logarithm $O(m)$, so the mass lost to these primes is $O(B^{O(1)}e^{-\delta b})$ by (11). A retained prime cannot hit at any other site through $\lceil2b\rceil$ when it hits its candidate site. In particular distinct active hits at the same prime are impossible if one is a candidate. **No loss in probability is taken for the other labels.** Those labels are all still competitors in (10).

The model mass of (11) after the deletions is
$$
             \lambda_*=\frac{2}{\ln2}
                  \left(\alpha-2\delta-\frac{K\ln2}b\right)^2
                       +o(1)>.16.                               \tag{12}
$$
Here the $O(1)$ whole-site deletions cost $O(1/b)$ in model mass. Their removal is made before testing the phase. The contribution of a candidate hit by itself to $W_l(t)$ has frozen angle
$$
       \theta_{\ell}=\frac{A_{v,z,j}}{p},\qquad
       A_{v,z,j}=-(-1)^{v+z}Y2^{-1-j}
                           \frac{t+zG}{X} F_{v,z,j}' .
$$
Its contribution at $t+k_i$ is exactly $2^{k_i}\theta_{\ell}$ after the same freezing since $j\ge K$.

## 5. The geometric target and its model mass

Write $s_i$ for the rotation $y_i$ plus the frozen fixed terms at time $t+k_i$. Let $E$ be the set of angles $u$ such that $s_i+2^{k_i}u$ is in the half-circle centered at $\sigma_i/4$, trimmed at each end by
$$
                          e_i=\frac{2^{i-s}}{32s}+\frac{2^{-s}}{32}.
$$
The intersection before trimming has measure $2^{-s}$. Indeed for any integrable function $f$ and a half-circle $J$,
$$
            \int_J f(2^d x)\,dx=\tfrac12\int_{\mathbb T}f
                         \qquad(d\ge1),
$$
by the full periods in $J$. Apply successively at the increasing offsets. Similarly the loss at the $i$th trim, retaining the earlier untrimmed constraints, is at most $2^{-(i-1)}2e_i$. Consequently
$$
                         |E|\ge\tfrac34 2^{-s}.                 \tag{13}
$$
The set has $O(s\,2^K)$ intervals. The choice of the widths allows a common initial error to double. In fact
$$
                     2^{-k_i}e_i\ge\frac{2^{-K}}{32s}
$$
since $K-k_i\ge s-i$.

For the candidate labels, let $\mu$ denote the model measure of the event $\theta_\ell\in E$. We have uniformly
$$
                   \mu=\lambda_*|E|+o(2^{-s}).                \tag{14}
$$
To verify this, keep the whole-site deletions and temporarily restore all the prime deletions in (11). The resulting mass error from those primes, or from replacing $1/(p-1)$ by $1/p$, is $o(2^{-s})$ by (1). For each remaining site replace the prime measure of $A_{v,z,j}/p\in E$ with its integral against $dx/(x\ln x)$ on the interval in (11). There are at most $O(s\,2^K(1+Y/P))=\exp(O(b))$ component intervals in the prime variable at this site. The [prime-counting error used for the omitted exponent](paired-poisson.md#4-the-poisson-exponent-and-cancellation) and partial summation therefore give a total error $\exp(-\Omega(B^{.55}))$ even after all the slots.

In the integral put $u=|A_{v,z,j}|/x$. The lower endpoint is $\gg e^{\delta b}/B$, and the weight $1/(u\ln(|A_{v,z,j}|/u))$ decreases and is $O(e^{-\delta b})$ there. The periodic function $\mathbf1_E(\pm u)-|E|$ has a bounded primitive independently of the number of intervals. Thus the error from replacing the indicator by its mean in this integral is $O(e^{-\delta b})$ per site. The same prime approximation with the whole circle recovers the total model mass. All errors are $o(2^{-s})$ after summation, proving (14).

## 6. One hit and no competitors

Let $H$ be the number of hits at candidate labels with $\theta_\ell\in E$. Let $J$ count all hits in $\mathcal A$. Then
$$
                        \mathbb E H=\mu+O(x^{-c_1})               \tag{15}
$$
for some fixed $c_1>0$. For this precision use [Akbary and Hambrook, Corollary 1.4](https://arxiv.org/pdf/1309.2730#page=3) at the two endpoints, with upper modulus bound $x^{.4}$ and lower least-prime-factor cutoff $x^{.3}$. These cover the candidate prime moduli. The sum of the errors against the exact prime count divided by $\varphi(p)$ is $O(x^{.9}(\ln x)^{9/2})$, using the theorem with upper endpoint $2x$. There are only $O(b)$ candidate labels per modulus and $\asymp x/\ln x$ primes in $I$. This proves (15), including for the shrinking targets in (13).

Pointwise the indicator of $H=J=1$ is at least $H-H(J-1)$. The expectation of the second term is the sum over ordered pairs of distinct hits with the first in the target. Equal primes make zero contribution by the candidate deletions. For distinct primes apply (8), choosing $\xi$ so that $72/13+2\xi<5.539$. Equations (10), (14) and (15) now give
$$
   \Pr(H=J=1)\ge \mu(1-5.539\Lambda_+-o(1))
                    \qquad\text{with}\quad
                   1-5.539\Lambda_+>.00015 .                   \tag{16}
$$
All power-saving errors are $o(\mu)$ since $\mu\gg 2^{-s}=x^{-o(1)}$.

## 7. The weak tail on the selected rows

At $H=J=1$, after removing the selected term, the product formula bounds the absolute residual error at the base time by twice the nonnegative sum
$$
        Z=Y\sum_{v,z}\sum_{j=0}^{3m}2^{-j}
              \sum_{\substack{q>\max(P,Z_j)\\
                     q\mid n_{v,z,j}\ \mathrm{variable}}}\frac1q .
$$
The bound at each later time is $2^{k_i+1}Z$, since only earlier slots are lost. These estimates include nonlinear products of a weak hit with the selected prime. We claim
$$
         \Pr\left(H=J=1,\ Z>\frac{2^{-K}}{10^4s}\right)=o(\mu).
                                                                   \tag{17}
$$
First restrict $Z$ to primes $q\le m e^b$. For $q$ distinct from the target prime $p$, each ordered pair of hits has probability $O(1/(pq))$ by [interval Brun–Titchmarsh](adjacent-shifted.md) at the reduced class modulo $pq=m^{2+o(1)}$. A variable prime failing to give a reduced class here does not hit at all. Multiplying by the corresponding target indicators and summing, the mean cost on $H=J=1$ from these distinct primes is
$$
       \ll \mu\,Y\sum_{j\ge0}
                      \frac{2^{-j}}{B\max(P,Z_j)}
             \ll \mu\, e^{-\tau b}(1+b)/B .                    \tag{18}
$$
The first estimate follows from the reciprocal-square bound for primes. In the second, each of the $O(b)$ slots with $Z_j\ge P$ costs $O(e^{-\tau b}/B)$ before multiplying by $\mu$, and the rest is geometric. The same prime $q=p$ cannot occur at any other site through $\lceil 2b\rceil$ by §4. Past that point its total contribution is $O(Y2^{-2b}/P)$ pointwise.

Above $m e^b$ one can take the unconditional mean. Through $m^2$ the one-prime hit probability is $O(1/q)$ by Brun–Titchmarsh, and above $m^2$ it is $O(B/q+B/m^3)$ by counting all integers in the progression and dividing by the number of primes. As in [the single-time estimate](paired-intact-steps-primes.md#1-the-variable-prime-and-its-active-divisors), the mean cost of this entire range is
$$
           \ll Y\left(\frac1{m e^b B}+\frac B{m^2}+\frac{B^2}{m^3}\right)
                         =o(\mu\,2^{-K}/s).
$$
The bound in (18) is also $o(\mu\,2^{-K}/s)$ because $\ln2/6000<\tau$. Markov's inequality proves (17).

The frozen contributions and discarded geometric tails have errors $o(2^{-K}/s)$ at every time. We give the corresponding reference estimate next.

## 8. The reference contribution and simultaneous words

The difference between a true omitted last row and $W_l$ is the reference tail $D_\infty^{t+k_j}(i)-D_m^{t+k_j}(i)$. For fixed $i=0,1$ its four columns have slopes $(i+u)g$ with $u=0,1$. Only $i=u=0$ has zero slope. For reference zero write $D_G(t+k_j)$ for the signed contribution of its two zero-slope sites summed over the tail, as a function of the start and gap. It is independent of $p_*$. For reference one use zero in place of $D_G$.

The remaining reference terms have mean absolute value $O(1/(mB))$ over the primes $p_*$, uniformly for each time. Indeed each nonzero slope has all its prime divisors through $P$, so there are no fixed hits above $P$. The elementary positive bound
$$
              V(n)\le n\sum_{\substack{q>P\\q\mid n}}1/q
$$
and the same unconditional single-hit estimates as in §7 give
$$
       \ll X2^{-m}\big(1/(P B)+B/m^2+B^2/m^3+2^{-3m}\big)
          \ll1/(mB).
$$
By Markov and a union bound over both references and the $s$ times, the variable terms all have absolute value below $2^{-s}/10^4$ except on $O(s2^s/(mB))=o(2^{-s})$ of the primes. When testing just one observable at a time, add the appropriate fixed contribution to the arbitrary rotation $s_j$ in §5. This allows any fixed selection of one observable per time with the length in (1).

For simultaneous tests with the same sign and rotation at each time it suffices that
$$
                         |D_G(t+k_j)|\le 2^{-s}/10^4
                          \qquad(1\le j\le s).                 \tag{19}
$$
Indeed the same target in §5 then works for all three observables. The [uniform reference tail bound](paired-disjoint.md#2-disjointness-and-exact-cancellation) applies separately to each site, giving $D_G=O(1/B)$, so (19) holds when $2^s=o(B)$, or even when $2^s\le c_2 B$ for sufficiently small absolute $c_2>0$.

For any fixed gap and interval of $H_0\ge m^2$ consecutive starts, averaging a zero-slope site over the starts gives
$$
           \mathbb E_t |D_G(t+k)|\ll
                   \frac1{mB}+\frac B{H_0}
                       \ll\frac1{mB}.
$$
This uses the same positive bound on $V$ and hit probabilities at most $1/q+1/H_0$, with $\sum_{q\le4X}1/q=O(B)$. Apply Markov with threshold $2^{-\lfloor b/6000\rfloor-1}/10^4$ and sum over all $0\le k\le b/6000$. The exceptional proportion is $O(m^{-1+o(1)})$. This single set of good starts satisfies (19) for **every** word and all choices of offsets in (1).

On the retained target event of §§5–7 each tested angle differs from its prescribed central model by at most $e_j/2$ after all these error estimates, since $2^{k_j-K}/s\le32e_j$ and $2^{-s}\le32e_j$. Thus its signed sine is at least $\sin(\pi e_j)\ge 2e_j>2^{-s}/16$. Equations (12)–(17) leave at least a proportion
$$
         \big(.16\cdot\tfrac34\cdot .00015-o(1)\big)2^{-s}
                         >10^{-5}2^{-s}.
$$
The deletion of the $O(m^2/B)$ illegal primes by the original product test costs $O(1/m)=o(2^{-s})$ of the sample, absorbed by the displayed slack. This proves the theorem.

## 9. Consequence for the actual strict comparisons

Use the [common-scalar hypotheses and interval of starts](paired-intact-steps-primes.md) with nonzero lift and **fixed** $\delta>0$, and require all the prescribed times to lie in that interval. For every choice of the $s$ orientations of the gap $C_i^o-C_i$ there is a proportion at least $10^{-5}2^{-s}$ of the allowed auxiliary primes on which all the corresponding strict orders hold for reference zero, with magnitudes
$$
             N|C_i^o(t+k_j)-C_i(t+k_j)|
                       > 2^{-s}|x_{R,i}(t+k_j)|/4.
$$
Indeed choose the requested sine signs times the fixed sign of the lift and use the [last-row expansion](paired-intact-point.md#3-comparison-of-the-means). Its error divided by the absolute last-row lift is exponentially small in $h$, and $2\pi/16>1/4$. With zero odd-reference obstruction the same conclusion holds instead at either reference independently assigned to each time. It holds simultaneously at both references with identical orientations in the simultaneous ranges of §8. No comparison here excludes the zero-lift case.

In this nonzero case, on any prescribed fixed number of successive starts in the indicated interval, every pattern of strict reversals occurs, with the same auxiliary prime throughout the pattern and a positive lower proportion for each pattern.

## 10. One fixed subset of primes for all words

There is a stronger form which also gives a direct proof of the theorem. Use
$$
                    w=e^{-\tau b},\qquad K_0=\lfloor b/6000\rfloor .
$$
At every prescribed $t$ one can choose a **single subset** of at least a proportion $2\cdot10^{-5}$ of the legal primes in the fixed interval, independently of the offsets, rotations and signs. For a uniform prime in this subset there is a coupling with $u$ uniform on $\mathbb T$ such that, simultaneously for every $0\le k\le K_0$ in the scan,
$$
 \begin{aligned}
       W_l(t+k)&=a_k+2^k u+O(2^k w)\pmod1,\\
       U_{R,1}(t+k)&=a_k+2^k u+O(2^k w)\pmod1,\\
       U_{R,0}(t+k)&=a_k+D_G(t+k)+2^k u+O(2^k w)\pmod1 ,
 \end{aligned}                                                       \tag{20}
$$
where $a_k$ consists of the frozen fixed terms of §4. All errors are bounded pointwise in the coupling. The same subset works for every test below at this $t$.

For the proof take $K=K_0$ in (11) and partition $\mathbb T$ into $M_0=\lceil 1/w\rceil$ equal half-open intervals. In place of the sign target $E$ use any one interval. The argument of (14) gives $\mu=(\lambda_*+o(1))/M_0$ uniformly in the interval, because the explicitly bounded errors $B^{O(1)}e^{-\delta b}+\exp(-\Omega(B^{.55}))$ are $o(w)$. By (16) at least a proportion $(.16\cdot.00015-o(1))/M_0$ has just the selected hit and no other active hit. In (17) we can now discard the rows with $Z>w$ at cost $o(1/M_0)$ since (18) is $O(\mu w/b)$. Both the very large primes and the later appearances of the selected prime still obey the needed bounds. By §8 the rows with a variable reference error larger than $w$ anywhere in the range cost $O((K_0+1)/(wmB))=o(1/M_0)$. The legality deletion has the same negligible order.

These samples for the different intervals are disjoint. From each retain exactly
$$
               \left\lfloor 2.1\cdot10^{-5}
                   \frac{\#\{\text{legal primes in }I\}}{M_0}\right\rfloor
$$
primes. The union has the stated proportion. Given its sampled prime, take $u$ uniform on the corresponding interval. It is uniform on the whole circle unconditionally and differs from the selected angle by at most $w$. The single-hit formula and the errors above prove (20).

### Consequences for the signs

On this same subset, at any fixed selection of $s$ offsets, with an arbitrary choice of a single observable and rotation per time, the probability of **each** strict sine-sign word is
$$
                 2^{-s}\big(1+O(s\,2^{K_0}w)\big)
                        =(1+o(1))2^{-s} .                         \tag{21}
$$
To verify this, absorb the fixed terms in each rotation. The ideal signs on $u$ have exactly the uniform law by §5. Enlarge and shrink each ideal half-circle at its endpoints by $O(2^{k_j} w)$. A discrepancy for a prescribed word is charged at the first index $j$ of disagreement of the sign tests with the ideal ones, with the earlier ideal constraints holding in either direction. Thus the loss or gain at this index is at most $O(2^{-(j-1)}2^{k_j}w)$ by the same full-period argument. Since $k_j\le K_0-s+j$, this proves (21), including the possibility of an exact zero at the actual angle. For the sine margin in (2) use the trimmings of §5 directly in (20) and the original lower measure $3\cdot 2^{-s}/4$.

At every prescribed start the **joint law** of the three sign words with identical rotations, even for all $K_0+1$ times, has total variation distance
$$
                          O(K_0/B+2^{K_0}w)=o(1)
$$
from three identical copies of a uniform word. Indeed each ideal marginal is uniform on the circle and $D_G=O(1/B)$, so a union bound on the endpoint neighborhoods suffices. For a relative estimate as in (21) for simultaneous agreement on a specified word one must allow the additional relative error $O(2^s/B)$ from $D_G$, or use the small exceptional set of starts in §8, now with the threshold $w$. This distinction matters for the longest words.

In the nonzero-lift situation of §9 the same sign conclusions hold for the actual strict orders at the references covered there, with the common sign of the lift absorbed into the desired signs. Indeed the last-row expansion changes a sign only within an exponentially small neighborhood of a sine zero, absorbed in the endpoint argument.

### Removing the fixed rotations at most starts

On any interval of at least $m^2$ starts, for a fixed gap, (20) holds with $a_k$ and $D_G$ both removed on all but $O(1/b)$ of the starts. The estimate for $D_G$ follows from §8. For $a_k$ only the fixed primes dividing $2R+v$ can matter, since the $\chi_P$ terms cancel across $v$. The reciprocal sum of these primes above $P$ is $O(1/B)$ by the bound on their number. At slots through $\lceil2b\rceil$ the chance that any such prime also divides an intercept is $O(b/B)$, including the rounding since there are $O(m/B)$ primes and at least $m^2$ starts. For the remaining fixed terms beyond these slots, also average over starts. For each such prime, a site hit also costs $1/p+O(1/H_0)$ on that interval. Thus the mean bound at time $k$ is
$$
      \ll 2^k Y2^{-2b}\left(\frac1{PB}+\frac1{H_0 B}\right)
                       \ll 2^k e^{(\alpha-2\ln2)b}/B .
$$
Markov with threshold $2^k w$ and a union bound give a loss $o(1/b)$, as required.

### Other constants

For the coupling, one can take any fixed
$$
              0<\tau<\frac{\sqrt{13\ln2}}{12}-\frac14
                             =.0001515283\ldots
$$
by choosing the coefficient in (8) sufficiently close to $72/13$ and reducing the positive proportion in the statement. The condition is exactly $(72/13)\,2(\alpha+\tau)^2/\ln2<1$. This permits $K_0=\lfloor\kappa b\rfloor$ for any $\kappa<\tau/\ln2$ in the word results, hence any $\kappa<.00021860$. In all these ranges $\delta=.005$ still suffices.
