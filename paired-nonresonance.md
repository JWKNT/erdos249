# How much of the proper-divisor sum survives a sieve

The [deletion test](paired-deletion.md#6-removing-the-contribution-from-small-primes-and-all-prime-cofactors) removes all prime cofactors. One possible way to get a bias would be to select a rare class on which few of the remaining terms matter. We give two limitations on this approach.

* On all but an exponentially small fraction of starts, $m-o(m)$ distinct remaining arguments have composite cofactors and individual phases separated from integers at every tested frequency.
* Even after selection by all the small-prime data and a further congruence, the mean **sum of distances to integers** over these arguments is $(1/4+o(1))m$. We may subtract a separate polynomial phase at each argument.

This controls the individual terms. Their signed sum could still have substantial bias. The proof uses no independence between phases at different arguments.

## 1. The terms and the selections

Use $X=2^{m-1}$, $h=\lfloor m^{1/5}\rfloor$, $d=\lceil m^{.95}\rceil$, $G=3g$ and the sample $\mathcal S$ of the [paired deletion theorem](paired-deletion.md#1-what-to-measure). Fix an allowed deletion $\ell$. We consider just the arguments $z_i=3n+i$ in the lower window at indices
$$
 \mathcal I=\{d\le i\le m-d : i\ne\ell,\quad
                  i-G\le-3\ \text{or}\ i-G\ge d\}.
$$
Thus $|\mathcal I|=m-O(m^{.95})$. Count a shared argument only once. Its combined coefficient, also covering a lower argument with no upper contribution, is
$$
 \beta_i=\begin{cases}
    -2^{-i-3},&i-G\le-3,\\
     2^{-(i-G)-3}(1-2^{-G}),&i-G\ge d .
 \end{cases}
$$
For $a=D_a R_a$ let $D_a$ be the full part supported on primes through $Y=m^{.70}$. The proper-divisor contribution is
$$
 L(a)=\varphi(D_a)\sum_{f\mid R_a,\ 1<f<R_a}\varphi(f).
$$

Take the complete record of valuations at primes $\le Y$ of the remaining arguments of both windows in [formula (1)](paired-deletion.md#1-what-to-measure). For each record we may also choose a modulus $M\le2^{m^{.70}}$ and record $n\bmod M$. Call the resulting classes cells. For each $i$ and nonzero integer $|v|\le 2^{h/2}$ fix any real polynomial $P_{i,v}$ of bounded degree, separately in each cell. Write
$$
    x_{i,v}(n)=v\beta_i L(z_i)-P_{i,v}(n),\qquad
    \|x\|=\operatorname{dist}(x,\mathbb Z).
$$

**Pointwise conclusion.** For each such choice, except on at most $2^{-4h}|\mathcal S|$ starts in $\mathcal S$, all but $O(m^{.98})$ indices in $\mathcal I$ have $R_{z_i}$ divisible by three distinct primes and satisfy
$$
               \min_{1\le |v|\le2^{h/2}}\|x_{i,v}(n)\|\ge2^{-5h}.       \tag{1}
$$
On any subset of relative size at least $2^{-h}$ the exceptional proportion is therefore at most $2^{-3h}$. Each polynomial must be shared throughout its cell.

**Mean conclusion.** Choose arbitrary weights $0\le W\le1$ constant on cells. Optionally multiply by the indicator of the original set $\mathcal G_\ell$ of the [three-prime sample](paired-deletion.md#2-the-sample-and-its-three-prime-factors). Require the resulting weight to have mass at least $2^{-h}|\mathcal S|$ on $\mathcal S$ and denote the normalized weighted mean there by $\mathbb E_W$. Uniformly for each tested $v$,
$$
       \mathbb E_W\sum_{i\in\mathcal I}\|x_{i,v}(n)\|
                         =\frac{|\mathcal I|}4+O(m^{.98}).       \tag{2}
$$
For every $0\le t\le1/2$ we also have
$$
       \mathbb E_W\#\{i\in\mathcal I : \|x_{i,v}(n)\|\le t\}
                         =2t|\mathcal I|+O(m^{.98}).            \tag{3}
$$
For example at $t=m^{-1}$, all but $O(m^{-.01})$ of this weighted sample have at most $O(m^{.99})$ such indices, by Markov's inequality. Formula (2) rules out a vanishing mean sum of absolute distances on these selections. The support of the more general separated weights depending on the large factors of $3n+\ell$ in the deletion test can also be used in (1) if it meets the size threshold. We do not claim (2) or (3) for those weights.

## 2. Many arguments with three usable prime factors

For this proof use three fresh prime intervals
$$
     (2^{m^a},2^{m^b}],\qquad
         (a,b)=(.71,.737),\ (.737,.764),\ (.764,.79).
$$
Write $\mathcal H_i$ for the starts in $\mathcal S$ at which $z_i$ has a prime divisor in each interval and its largest prime in each occurs simply. We claim
$$
  \#\{i\in\mathcal I:n\notin\mathcal H_i\}=O(m^{.98})           \tag{4}
$$
except on a proportion $O(2^{-10h})$ of $\mathcal S$. This estimate at many slots is why we moved all three intervals below exponent $.8$.

Use the [description of the sample](paired-deletion.md#2-the-sample-and-its-three-prime-factors). Its underlying progression has $Z\ge X2^{-O(m^{.70})}$ candidates. The original sieve uses primes through $2^{O(h)}$, with sum of excluded probabilities $O(h\ln m)$ and survival product $P_0\ge\exp(-O(h\ln m))$. Each excluded probability is below $1/2$ and $|\mathcal S|\sim ZP_0$. All primes of the progression are at most $2^{O(\sqrt m)}$.

Fix one fresh interval and any $s=\lceil m^{.205}\rceil$ different indices. At a fresh prime $p$, missing all $s$ arguments forbids $s$ distinct residues, since every difference is nonzero of size at most $m$ and $p>m$. The conditional probability on $\mathcal S$ of missing this interval on all $s$ indices is at most
$$
 (1+o(1))\prod_p(1-s/p)
             \le m^{-(b-a+o(1))s}.                              \tag{5}
$$
The product is over the fresh interval and the bound uses Mertens' estimate. To see the relative comparison, apply upper Bonferroni to the combined exclusions through the next even integer above $C s\ln m$. The total independent mean $\sigma$ of the excluded hits is $O(s\ln m)$. The next factorial moment is at most $\sigma^{t+1}/(t+1)!$ at cutoff $t$, negligible against the full survival product $\ge e^{-2\sigma}$ for sufficiently large fixed $C$. At most
$$
        2^{O(s(\ln m)(m^{.79}+\ln m))}=2^{o(m)}
$$
residue prescriptions are expanded, each costing at most one count error by CRT. This error is negligible against the expected count. Dividing by $|\mathcal S|$ gives (5).

If $B_n$ counts arguments missing this interval, (5) bounds $\mathbb E_{\mathcal S}\binom{B_n}s$ by $\binom ms m^{-(.026+o(1))s}$. Divide by $\binom{\lceil m^{.98}\rceil}s$ to bound the probability of at least $\lceil m^{.98}\rceil$ missing arguments by $m^{-(.006+o(1))s}$. This is $o(2^{-10h})$. For repeated primes we may drop the original sieve. The total exceptional proportion is at most
$$
   O\left(\frac m{P_0}
          \left(2^{-m^{.71}}+2^{m^{.79}}/Z\right)\right),
$$
by summing $1/p^2+1/Z$ on the progression. Taking all three intervals proves (4).

## 3. One argument at a time

For each $i$ and $v$, and any cell weight $0\le W_0\le1$, the following estimate holds on $\mathcal H_i$ **before** requiring $\mathcal G_\ell$. For every circle interval $J$,
$$
 \left|\sum_{n\in\mathcal H_i} W_0(n)
       \left(\mathbf1_{x_{i,v}(n)\bmod1\in J}-|J|\right)\right|
            \ll 2^{-6h}|\mathcal S| .                           \tag{6}
$$

Here are the details of the changes to [Sections 3–5 of the deletion proof](paired-deletion.md#3-reduction-to-a-polynomial-sum). The cells in Section 1 can be refined into $2^{O(m^{.70})}$ progressions by the [maximal valuation argument](paired-deletion.md#6-removing-the-contribution-from-small-primes-and-all-prime-cofactors). The additional modulus multiplies the count by at most $2^{m^{.70}}$. On $\mathcal H_i$ we have $R_{z_i}>1$, so
$$
 L(z_i)=\varphi(D_{z_i})(z_i/D_{z_i}-1)-\varphi(z_i).
$$
The first term is affine in $n$ on each cell. This is an exact identity. There is no error from rounding or deleting bands.

For each positive harmonic $a\le2^{6h}$ apply the three-prime argument to $-av\beta_i\varphi(z_i)$ and the combined polynomial phase on each cell. Take the original sieve cutoff with sufficiently large constant to give absolute error at most $2^{-16h}|\mathcal S|$ over the original progression. This replacement is made once against the piecewise defined summand of modulus at most one, before summing the expanded estimates on cells. The sieve expansion and all the progression indicators and interval restrictions cost $2^{O(m^{.70})}$ in total absolute Fourier coefficient sum as there.

In the dyadic boxes take $R_*=m^{.702}$, with inverse-totient parameter $m^{.705}$. The three side lengths exceed $2^{m^{.71}-1}$. The coefficient inversion in [Section 4](paired-deletion.md#4-three-variables-and-the-constant-term) still gives
$$
         \|a'\beta_i\varphi(s_0)\|\le 2^{O(R_*)}/(P Q)
                \qquad(1\le a'\le2^{O(R_*)})
$$
if the box slice at remaining factor $s_0$ has absolute mean above $2^{-R_*}$. Here $P,Q$ are the first two prime side lengths. The multiplier $|av|\le2^{6.5h}$ is absorbed into $a'$. The size of $s_0$ is at least $2^{m-O(m^{.79})}$ and $2^{-m+d-4}\le|\beta_i|\le2^{-d}$. Thus the same [integer count](paired-deletion.md#5-counting-the-exceptions-in-9) saves at least $.5m^{.71}$ bits before the inverse-totient multiplicity $2^{O(m^{.705}\ln m)}$ and the sum over $a'$. The excluded inverse-totient fraction $O(\exp(-m^{.705}))$ is also $o(2^{-2R_*})$. In particular the box bound $O(X2^{-R_*})$ absorbs the Fourier losses and the normalization from $|\mathcal S|\ge X2^{-O(m^{.70})}$. This leaves a normalized harmonic bound $O(2^{-15h})$. The Erdős–Turán inequality through $2^{6h}$ now gives (6).

Take $W_0=1$, and in (6) count distances below $2^{-5h}$. A union bound over $O(m2^{h/2})$ choices of $i,v$ costs $O(m2^{-4.5h})=o(2^{-4h})$ of the starts. Using (4) proves (1).

## 4. Conditioning the mean

First suppose the weights are constant on cells. Sum (6) with $J$ the arc of distance at most $t$ from zero. By (4), omitting or restoring all starts outside each $\mathcal H_i$ costs in total
$$
 O\left(m^{.98}\sum_{n\in\mathcal S}W_0(n)+m2^{-10h}|\mathcal S|\right).
$$
After normalization this gives (3).

To allow the additional indicator of $\mathcal G_\ell$, we show that discarding its complement costs $O(m^{-.02})$ of the weighted mass before that restriction. Intersect these refined cells with the original progression. Those with joint modulus above $X^{.1}$ contribute at most $2^{O(m^{.70})}O(X^{.9})$ candidates even without the sieve, negligible for the asserted mass. For the other cells drop any already fixed exclusions, discarding a cell if it violates one of them. This leaves at least $X^{.9-o(1)}$ candidates before the remaining exclusions. All primes of the joint modulus are below $2^{m^{.82}}$, since the valuation record uses primes through $m^{.70}$ and the extra modulus is at most $2^{m^{.70}}$.

In each such cell repeat (5) for one slot $3n+\ell$ and each of the three original intervals with exponents $(.82,.84),(.85,.87),(.88,.90)$. For precision, use separate Bonferroni cutoffs $C h\ln m$ on the original exclusions and $C\ln m$ on the fresh primes of the given interval, rounded up to even integers. The product of the two upper polynomials majorizes the joint survival indicator and has independent expectation $(1+o(1))$ times the joint product. The expansion costs $2^{O(h^2\ln m+m^{.90}\ln m)}=2^{o(m)}$ prescriptions. The denominator count with only the original exclusions follows by the same sieve with both upper and lower cutoffs. Mertens' estimate therefore bounds the conditional absence probability by $O(m^{-.02})$ in each interval. Prime squares there are negligible even by direct counting as in Section 2. This proves the weighted cost assertion. Restoring the normalization changes (3) by at most $O(m^{.98})$. Integrating (3) over $0\le t\le1/2$ gives (2).

The conclusion rules out making most of these residuals individually negligible by the stated sieves. It leaves open both a bias from collective cancellation and the more general dependence on the large factors of the deleted argument.
