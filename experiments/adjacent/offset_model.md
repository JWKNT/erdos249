# Why does offset −1 give more pairs?

In the [scan at three offsets](affine_matches.md), the prime centers
$p=2q-1$ with $q$ prime gave 641, 316 and 111 candidate pairs at
offsets $-1,0,1$. The counts are **before** the depth and odd-pairing
checks. A simple model reproduces much of the disparity. It combines
the actual frequencies of the first differing bits with independent
random real tails. The model uses no measured real tail values.

| Scales | Offset | Observed | Model | Monte Carlo SE | Uniform labels |
|---|---:|---:|---:|---:|---:|
| $2^{24}$ | $-1$ | 285 | 281.91 | 0.04 | 119.59 |
| $2^{24}$ | $0$ | 148 | 140.45 | 0.06 | 140.73 |
| $2^{24}$ | $1$ | 46 | 50.98 | 0.05 | 51.08 |
| $2^{14}$ through $2^{24}$ | $-1$ | 641 | 625.11 | 0.08 | 277.45 |
| $2^{14}$ through $2^{24}$ | $0$ | 316 | 326.37 | 0.14 | 326.52 |
| $2^{14}$ through $2^{24}$ | $1$ | 111 | 118.72 | 0.12 | 118.85 |

Offset $-1$ benefits mainly from **more pairs agreeing at the low
bits**. They split later and receive a larger real tolerance. At
$2^{24}$ just 13,485,522 pairs split at bit two there, versus
31,679,460 at offset zero. At bit four the counts reverse to
19,120,506 versus 7,917,653. Using uniform labels with the known
evenness would miss most of this effect. For offsets zero and one
the uniform baseline already works fairly well. At zero both the
even labels and the higher real collision density help.

This is a heuristic check on the same data that prompted the question.
It does not establish a law for actual prime pairs. Even infinitude
of this particular family is open. The Monte Carlo errors in the
table measure numerical integration alone.

## 1. The real variables

Let $Y=2^d$, $a_n=\varphi(n)/2$ and
$s_i=\sum_{h\ge1}2^{-h}a_{i+h}$. Write $f(n)=\varphi(n)/n$.
For a center $p$, we have
$$
     a_p=(p-1)/2,\qquad a_{p+1}=(p-1)/4,
     \qquad 2s_{p+1}/p=\sum_{h\ge1}2^{-h}f(p+1+h)+O(1/p).
$$
Set $U=p/Y$. Using $2s_{i-1}=s_i+a_i$ twice gives the following
multipliers for $s_{p+a}/Y$, with an additive $O(1/Y)$ in each
coordinate if $Z$ denotes the true sum on the right above.
$$
       U B_a(Z),\qquad
       B_{-1}(z)=\frac{5+2z}{16},\quad
       B_0(z)=\frac{1+2z}{8},\quad
       B_1(z)=\frac z2.                                       \tag{1}
$$

In the model take $U$ uniform on $[2.4,2.7]$. Independently draw
one residue for $p$ at each odd prime $\ell$, uniformly excluding
$0,-1$ because $p$ and $(p+1)/2$ are prime. Equivalently the
first positive $h$ with $\ell\mid p+1+h$ is uniform in
$1,\ldots,\ell-2$. Apply the factor $1-1/\ell$ at this hit
and **every** repeat at spacing $\ell$. At two apply the factor
$1/2$ at even $h$. Let $F_h$ be the resulting product at $h$
and $Z=\sum_{h\ge1}2^{-h}F_h$. Use independent draws for different
centers. This assumes independence from the observed backward
labels as well. These assumptions, the continuum approximation to
$p/Y$ and dropping the small terms in (1) can all matter at the
resolution of the scan.

For $x=B_a(Z)$ the conditional density is uniform on
$[2.4x,2.7x]$. Write $g_a$ for the mixed density. Taking independent
$x,y$ with this same multiplier law gives
$$
 I_a=\int g_a(v)^2\,dv
    =\mathbb E\frac{(2.7\min(x,y)-2.4\max(x,y))_+}{0.09xy}.    \tag{2}
$$
In offset order the simulated values are $7.91907,9.31945,6.36676$,
with estimated standard errors $0.00098,0.00405,0.00645$.
The physical variation in $p/Y$ is included throughout. In
particular, although the slope of $B_{-1}$ is smallest, its
larger constant term spreads the real values as $U$ varies.

## 2. Combining the density with the first differing bit

The [program](offset_model.cpp) computes the $d$-bit labels
$$
               A_d(i)=\sum_{v=0}^{d-1}2^v a_{i-v}\pmod{2^d}
$$
on the same centers as the scan. For each offset it counts
unordered pairs equal at $m-1$ bits minus those equal at $m$
bits. Call the difference $C_m$. A pair still tied at $d$
does not contribute. For $m\le d$ use the tolerance
$$
        t_m=\min(\lfloor\sqrt Y\rfloor,2^{m-4})/Y .
$$
The first-order estimate in the column named `linear` is
$2I_a\sum_m t_m C_m$. Indeed for two independent draws $V,V'$
with density $g_a$ one has
$\Pr(|V-V'|\le t)=2t(I_a+o(1))$ as $t\downarrow0$, by continuity
of translation in $L^2$. The density bounds below imply $g_a\in L^2$.

The column `predicted` uses the **finite interval probability**
$\sum_m C_m\Pr(|V-V'|\le t_m)$, integrating the two physical
coordinates exactly for each draw of $x,y$. To see the formula,
sort the multipliers so $x\le y$. The density of the difference
of the two uniforms, larger multiplier minus smaller, is a
trapezoid with knots
$$
 d_0=2.4y-2.7x,\quad d_1=2.4(y-x),\quad
 d_2=2.7(y-x),\quad d_3=2.7y-2.4x .
$$
For $H_t(z)=\int_{-t}^t(v-z)_+\,dv$ the conditional probability is
$$
        \frac{H_t(d_0)-H_t(d_1)-H_t(d_2)+H_t(d_3)}{0.09xy}.
$$
This accounts for both real inequalities in the scan. The scan
also uses a conservative 80-term rounding allowance.

The `uniform` column replaces $C_m$ by
$\binom N2 2^{b-m}\mathbf1_{m>b}$ for $N$ centers. Use $b=1$
at $-1,0$ and $b=0$ at $1$. Indeed $p\equiv1\bmod12$, so
$4\mid\varphi(p-1)$ and $a_p$ is even. This baseline treats
each bit above the forced low zeros as independent and fair.

## 3. Error scales in the model

The implementation takes 300,000 independent pairs of model
draws, with 26 shifts and primes below 7,000. It reuses the
same draws across all thresholds, offsets and scales.
The `mc_se` and `l2_mc_se` columns use the sample standard
deviation of the per-draw estimate divided by the square root
of the number of draws. For the pooled predictions the scales
are summed **before** estimating that standard deviation.

Here is a bound for the effect of the two cutoffs within the
model. For $F_1$ in the infinite model,
$$
  \mathbb E F_1^{-2}
   =\prod_{\ell>2}
    \left(1+\frac{(1-1/\ell)^{-2}-1}{\ell-2}\right)<3.5 .
$$
The product through 29 is below $3.046$ and the remaining
logarithm is at most $\sum_{n>29}4/n^2\le4/29$.
In particular $Z$ and its truncation $Z_0$ are at least $F_1/2$.
We have
$$
 \mathbb E|Z-Z_0|<1.55\cdot10^{-5},\qquad
 \mathbb E\big[F_1^{-2}|Z-Z_0|\big]<3.5\cdot1.55\cdot10^{-5}.
$$
Indeed the tail in $h$ costs $2^{-26}$. At each omitted prime,
a hit costs at most $1/\ell$ and has probability at most
$1/(\ell-2)$. Under weighting by $F_1^{-2}/\mathbb E F_1^{-2}$
this probability increases by at most a factor $(1-1/7000)^{-2}$.
The sieve checks that
$$
   \sum_{7000<\ell\le10^6}
          \left\lceil\frac{10^{15}}{\ell(\ell-2)}\right\rceil
                 =14\,432\,026\,292
$$
over primes. Above $10^6$ the sum of $1/(\ell(\ell-2))$ is
at most $1/(10^6-1)$ by comparison with all integers.

For $x=B_a(Z)$ and $x_0=B_a(Z_0)$ the three bounds for
$\mathbb E|1/x-1/x_0|$ are $1.55\cdot10^{-5}$ times
$1.28,16,8\cdot3.5$, respectively, by (1). Also
$\mathbb E(1/x),\mathbb E(1/x_0)\le8$. For an interval
translation $|v|\le1/128$, its overlap density is the positive
part of the minimum of
$$
  0.3/x,\quad 0.3/y,\quad 2.7/x-2.4/y+v/(xy),\quad
                     2.7/y-2.4/x-v/(xy)
$$
divided by $0.09$. Vary one reciprocal at a time and use
independence. The change in the expected density is at most
$2(2.7+8/128)\mathbb E|1/x-1/x_0|/0.09$.
Thus the cutoff errors are below $0.0013,0.016,0.027$
respectively in (2) and in every finite probability divided
by $2t_m$. Multiplication by the actual $\sum_m2t_m C_m$ gives
a cutoff error below $0.6$ in each pooled predicted count.

**Variation of the synthetic count.** A different source of
variation is how many edges would appear if every center were
assigned one random real value. The `sd_bound_est` column estimates
an upper bound on that standard deviation, using the simulated
mean. In a row let $D=\sum_{m:C_m>0}2t_m M_m$ where $M_m$ is the
largest class size at $m$ bits. Every vertex has at most $M_m$
partners first splitting at $m$, since they have a prescribed
opposite label. The density has supremum at most
$\mathbb E(1/x)/0.3$, bounded in offset order by $K=11,27,25$
using the bounds on $F_1$ above. For expected count $\mu$
the variance is at most $\mu(1+2KD)$. Indeed disjoint edges
are independent in this model. Given the two values on a
successful edge, the sum of the probabilities for other edges
sharing one endpoint is at most $2KD$. Sum this bound over
the successful-edge indicators to bound the ordered covariance
terms. For pooled rows use independent synthetic centers across
scales and add the variance bounds. None of these estimates
bounds the error from assuming independence for actual primes.

## 4. Reproduction

Run from this directory with C++17.

```sh
clang++ -O3 -std=c++17 offset_model.cpp -o /tmp/offset_model
/tmp/offset_model > /tmp/offset_model.tsv
cmp /tmp/offset_model.tsv offset_model.tsv
```

The program uses `std::mt19937_64` with seed 249, rejection
sampling for each uniform residue and a check of the next
engine output after the last draw. It reads the center and
edge counts from [the original scan](affine_matches.tsv)
only after simulation, checking every center count. In the
[output](offset_model.tsv), `first_by_m` lists $C_1,\ldots,C_d$
in order and `tied` counts pairs still equal at $d$.
The pooled row sums these within-scale counts, with no
comparisons between different scales.
