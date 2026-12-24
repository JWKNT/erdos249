# Detecting irrationality with just the three forbidden outputs

The [Möbius digit](mobius-digit.md) predicted a specific residue modulo eight. Here the test only checks for **3, 4 or 5**. No Möbius answers are supplied. We use five weights on the totient term, keeping the same Möbius correction for all five. There is a small finite proof that five is optimal for a local implication with arbitrary correction digits in $[-2,2]$.

## 1. Test on the same two positions

Use the [same scales, gaps and positions](mobius-digit.md#1-the-two-positions). In particular
$$
  Q_X=\operatorname{lcm}(1,\dots,\lfloor\sqrt{\ln\ln X}\rfloor),
  \quad Q_X\mid g,\qquad 1\le g\le .025 X,\qquad
  n\in I_X=[\lceil .85X\rceil,\lfloor .88X\rfloor]\cap\mathbb Z .
$$
For an original strict return take $3g=i-j$. Keep the positions $+(i-1-K)$ and $-(j-1-K)$ with odd pairing at $K$. The scan changes depth to $K+3n+2-j$. The strict drop and recovery concern the earlier depths. The weight below changes the arithmetic function read on both sides. The two signs remain $+1,-1$.

For each
$$
                   u\in\{-8,-2,1,2,3\}
$$
use $c^{(u)}(a)=u\varphi(a)-\mathbf1_{3\mid a}\mu(a/3)$. Read
$$
    \sum_{\ell=-2}^{J}2^{-\ell}
       \big(c^{(u)}(3(n+g)+\ell)-c^{(u)}(3n+\ell)\big),
      \qquad J=\lceil\log_2 X\rceil+11 .
$$
Round to the nearest integer modulo eight, breaking ties upward. A hit means some reading gives $3,4,5$ (any one of the three). The [divisor calculation](mobius-digit.md#4-a-calculation-with-short-windows) only needs the two lists through $Y=\lfloor\sqrt{3X}\rfloor+1$. Use the original $c$ and add $(u-1)\varphi$.

**Claim.** If $S=\sum_{a\ge1}\varphi(a)2^{-a}$ is rational then no sufficiently late gap gives a hit. If $S$ is irrational then at unbounded integer scales **every** allowed gap gives a hit somewhere in its scan. The latter remains true on the scales $\lfloor1.004^k\rfloor$.

## 2. The local implication

Write $M=\sum_{a\ge1}\mu(a)8^{-a}$, $q_g=8^g-1$ and work modulo one with
$$
           t_n=8^{n-1}q_g S,\qquad y_n=-8^{n-1}q_g M .
$$
Both coordinates multiply by eight at the next step. We have $\|y_n\|\le2/7$ by summing the geometric series with digit differences of modulus at most two. Here $\|\cdot\|$ is distance to the nearest integer.

Before rounding, the reading differs from $8(ut_n+y_n)$ modulo eight by less than $1/32$. Earlier terms are multiples of eight. The two totient tails are nonnegative, so their weighted difference costs at most $8(3(n+g)+J+2)2^{-J}$, and the correction costs at most $2\cdot 2^{-J}$ by summing all later slots. Under rationality $t_n$ eventually vanishes modulo one, since the order of eight modulo the odd denominator part eventually divides $Q_X$. Thus the reading is within $16/7+1/32<5/2$ of a multiple of eight.

Conversely, if none of the five outputs is forbidden then
$$
                        \|ut_n+y_n\|\le81/256
                       \quad\text{for each }u.                    \tag{1}
$$
This uses $(5/2+1/32)/8=81/256$.

**Finite lemma.** Suppose (1) holds at three consecutive times $n,n+1,n+2$ with both coordinates multiplying by eight, and $\|y_j\|\le2/7$ at those times and at $n+3$. Then
$$
                              \|2t_n\|\le28/1024 .                \tag{2}
$$

Here is the full finite enumeration rule, implemented with integers in [the verifier](experiments/five_weights.py). Partition the torus into half-open cells of side $1/D$ with $D=512$. Use zero-based indices $i,j$ and cell centers $(x,y)=((2i+1)/(2D),(2j+1)/(2D))$. Keep a set $A$ of cells passing
$$
 \begin{aligned}
    \|y\|&\le2/7+1/(2D), & \|8y\|&\le2/7+8/(2D),\\
    \|ux+y\|&\le81/256+(|u|+1)/(2D) &&\text{for all five }u .
 \end{aligned}
$$
These inequalities enlarge every constraint by the maximum possible change from the center. Start with $V_1=A$. To form $V_{r+1}$ keep those $(i,j)\in A$ for which some $(a,b)\in V_r$ satisfies
$$
       (\lfloor a/8\rfloor,\lfloor b/8\rfloor)
                     =(i\bmod(D/8),j\bmod(D/8)).
$$
Indeed the forward image of a cell is exactly the corresponding eight-by-eight block. Thus no possible initial point is lost. Enumerating gives

| Consecutive times | Cells | Maximum of $2D\|2x\|+2$ |
|---:|---:|---:|
| 1 | 10402 | 416 |
| 2 | 1392 | 208 |
| 3 | 496 | 28 |

The extra two in the last column allows for the distance from the center. This proves (2).

## 3. Passing between scales

In a scan without hits let $a,b$ be its first and last indices. By (2) the nearest integers to $2t_n$ for $a\le n\le b-2$ multiply exactly by eight, using the unwrapped real values of $t_n$. Indeed $9\cdot28/1024<1$. This gives a rational approximant
$$
       \left|S-\frac{p}{2\cdot8^{a-1}q_g}\right|
             \le\frac{28/1024}{2\cdot8^{b-3}q_g}.
$$
If every late scale has a gap without hits, use primes on the notation for the next such scale in the chosen sequence of scales. The difference of these approximants times $2\cdot8^{a'-1}q_g q_{g'}$ is integral and at most
$$
           (28/1024)(8^{a'-b+2}q_{g'}+8^{a'-b'+2}q_g)=o(1)
$$
in absolute value, since $b-a'\ge .026X$ and $g,g'\le .0252X$ eventually for either scale sequence. The approximants eventually agree, proving rationality.

## 4. Why four weights cannot give this local lemma

Even with the **genuine Möbius correction** from the first strict example, any fixed four integer weights can fail to give (2) for a freely chosen initial totient phase. The choice of the phase and the start may depend on the four weights. The correction is fixed throughout, including all later digits.

Take $X=2^{16}$ and $g=120$ from the pair $168767,168407$ at $K=65583$. Put $k=\mu(n)-\mu(n+g)$ and $h=\mu(n+1)-\mu(n+1+g)$. The following starts all lie in the first 128 trials of this scan.

| $n$ | $k$ | $h$ |
|---:|---:|---:|
|55708|0|0|
|55723|2|0|
|55717|0|−2|
|55719|1|0|
|55746|1|2|
|55726|2|−2|
|55713|1|−2|

Use $t_n=i/16$ for $1\le i\le15$ with $i\ne8$, so $\|2t_n\|\ge1/8>1/9$. For each row and each such $i$ collect the residues $u\bmod16$ satisfying
$$
             \|r(4iu+8k+h)/64\|\le1/4 \qquad(r=1,8).
$$
The verifier calculates the table by a Möbius sieve and removes every four-subset of each collected list from the $\binom{16}{4}=1820$ possibilities. None remain. Repeated residues are covered by extending to a four-subset.

Indeed $y_n=k/8+h/64+y_{n+2}/64$ modulo one, taking the centered representative of $y_{n+2}$. At the first two times the omitted correction costs at most $(2/7)/64$ and $(2/7)/8$ respectively. Hence $\|ut_j+y_j\|\le1/4+(2/7)/8=2/7$ at both times. Thereafter $t_j=0$ modulo one and the same bound holds forever. Even allowing errors of $1/32$ in every reading, $16/7+1/32<5/2$ prevents all three forbidden outputs.

This proves optimality for a uniform forward implication with a free initial phase, even with an unlimited number of later readings at these starts. It does not exhibit such a phase for the actual $S$, prove that these correction patterns recur at unbounded scales, or exclude a test using earlier readings or a different weight choice at each start.

## 5. Finite checks

Run `python3 -B experiments/five_weights.py` from the repository root. On the first 128 times of each of the seven [strict examples](mobius-digit.md#6-integer-checks), the counts of times giving a hit are as follows. The last column counts the union.

| $\log_2 X$ | $g$ | $-8$ | $-2$ | $1$ | $2$ | $3$ | Any |
|---:|---:|---:|---:|---:|---:|---:|---:|
|16|120|49|51|49|51|50|113|
|17|2420|47|51|45|35|51|118|
|18|6208|49|47|46|53|43|111|
|19|4140|55|56|46|48|51|112|
|20|4020|43|44|51|49|43|114|
|21|5336|47|46|48|53|51|119|
|22|1228|51|36|44|38|47|108|

The 795 hits out of 896 trials give no proof that hits occur at unbounded scales.
