# The last feasible consecutive odd weights at a prime endpoint

Let $a_i=\varphi(i)/2$, $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$ and
$A_m(i)=\sum_{j=0}^{m-1}2^j a_{i-j}\bmod2^m$. For an odd
integer $w\ge3$ write
$$
                 D_w(i)=w s_i-(w-2)s_{i-1}.
$$
At $i=p$ prime, the consecutive odd weights permitting
$D_w(p)=o(p)$ along a sequence are **exactly**
$$
                         (3,-1),\ (5,-3),\ (7,-5).
$$
All three also work with the exact midpoint and odd current
pairing. They can work on a long list of doublings of the same
prime. The conclusion concerns the error divided by the endpoint.
We do not prove a vanishing error divided by the modulus, as in
the [finite gap-one tests](experiments/adjacent/odd_weights/README.md).

**Theorem.** Fix $0\le h\le8192$ and a list of odd integers
$w_0,\ldots,w_h$ such that
$$
 w_0\in\{3,5,7\},\qquad w_k\in\{3,5,7,9\}\quad(1\le k\le h),
 \qquad w_1\ge w_0\quad\text{if }h\ge1 .
$$
In particular every $w_k$ can be seven. Prescribe an arbitrary
sign at each level. There is a $c>0$ such that for all sufficiently
large $X$, with $d=\lfloor c\sqrt{\ln X}\rfloor$ and **any**
$1\le m\le d$, at least $X^{0.99}$ primes $p\in[2.45X,2.65X]$
have the following properties simultaneously. Put $i_k=2^k p$
and $m_k=m+\max(0,k-1)$. Then
$$
 \begin{aligned}
   w_k A_{m_k}(i_k)-(w_k-2)A_{m_k}(i_k-1)
                       &\equiv 2^{m_k-1}\pmod {2^{m_k}},\\
             0<|D_{w_k}(i_k)|&\le i_k2^{-d},
 \end{aligned}                                                  \tag{1}
$$
and each $D_{w_k}$ has the required sign. The prime-only claim
and the first doubling have proofs without computation.

At each level there are $\gg 2^kX/\ln(2^kX)$ legal depths
$K\in[2^kX,1.05\cdot 2^kX]$ giving odd current pairing. As in
[the doubling construction](doubling.md), take $i_k-K$ prime
$11\bmod20$. Its half-totient is odd and its predecessor's
is even since the predecessor is divisible by five. The two
weights are odd, and $m_k<K$ for large $X$. Depths may differ
between levels.

## 1. The obstruction at nine

The recurrence $2s_{i-1}=s_i+a_i$ gives
$$
 \frac{4D_w(i)}{(w+2)i}=\frac{2s_i}{i}
                -\frac{w-2}{w+2}\frac{\varphi(i)}i .           \tag{2}
$$
For $p>3$ prime,
$$
        \frac{2s_p}{p}\le \frac23-\frac1{12}+O(1/p)
                         =\frac7{12}+O(1/p).
$$
Indeed the even arguments $p+j$ for odd $j$ cost a factor $1/2$,
giving $(1/2)(2/3)+1/3=2/3$ as an upper bound before the prime
three. Either $p+1$ or $p+2$ is divisible by three, and in either
case the loss is at least $1/12$. Replacing $(p+j)/p$ by one
in the weighted series costs at most $2/p$.
Since $(w-2)/(w+2)\ge7/11>7/12$ for $w\ge9$, (2) is then
bounded away from zero. Reversing the two weights cannot work
either since $s_{p-1}-s_p\gg p$.

## 2. Including the prime in the joint law

We detail the changes to [successive doublings](doubling.md).
Include the level $k=0$ in its construction with $b=1$. Put
$D_*=d+h+1$. As in [the auxiliary prime step](doubling.md#1-forcing-the-labels),
choose distinct primes $r_{k,j}$ for $0\le k\le h$,
$1\le j\le D_*$, with
$r_{k,j}\equiv1\bmod 2^{D_*+1}$. Use the size and character
bounds there with $h+1$ coordinates. Impose
$$
  p\equiv1+2^m\bmod 2^{d+1},\qquad
  2^k p\equiv j\bmod r_{k,j}.
$$
The new level uses the same reduced classes with coefficient one.
The modulus is still at most $X^{1/400}$ for small enough $c$.
These conditions give $A_{D_*}(i_k-1)=0$ and
$a_{i_k}=2^{\max(0,k-1)}a_p$ with $v_2(a_p)=m-1$.
This proves the first line of (1).

Take independent uniform nonzero residues $U_r\bmod r$ at the
primes and put
$$
 F_{k,j}=\prod_{r:\,2^k U_r=-j\bmod r}(1-1/r),\qquad
 Z_k=\sum_{j\ge1}2^{-j}F_{k,j}.
$$
By [conditional convergence](doubling.md#2-the-vector-of-tails)
the vector $(2s_{i_k}/i_k)_{k=0}^h$ with the same smooth prime
weights converges in law to $(Z_k)_{k=0}^h$. The convergence
argument at fixed primes uses identical nonzero residue laws
for the new coordinate. The factor at two is deterministic.

For clarity, the only change to the
[uniform characteristic function argument](doubling.md#3-a-joint-density-with-uniform-bounds)
is the inheritance of a factor from level zero. At odd $j$
and $u\ge1$ the product $F_{k+u,2^uj}$ equals $F_{k,j}/2$
for $k\ge1$ and $F_{0,j}$ for $k=0$. In the latter case
$p+j$ was already even. A marked odd shift in a coordinate
of largest frequency $t$ still has no earlier occurrence.
The total coefficient from higher levels is at most the
fraction $\sum_{u\ge1}2^{-(2^u-1)}<2/3$ of its leading
coefficient. Thus the lower bound $t^{3/4}/(C\ln t)$ on the
marked frequency remains valid with a changed constant.
All record sizes and truncation bounds there apply with $h+1$
coordinates. In particular we have the integrable uniform decay
through frequencies $2^{2d}$ and the model version at all
frequencies, including fixed multipliers on finitely many
ratios $j/2^k$ and conditioning on the prime intervals used below.

## 3. Simultaneous positivity

Put
$$
 \rho_0=\frac{w_0-2}{w_0+2},\qquad
 \rho_k=\frac{w_k-2}{2(w_k+2)}\quad(k\ge1).
$$
We prove positive joint density at $\rho$. Split the sums
into groups by the first level where the ratio $j/2^k$
occurs. At level zero all terms are new. At each later level
the new terms are exactly the odd shifts.

With positive probability the following two strict inequalities
hold before we insert any multipliers.
$$
   \sum_{j=1}^{12}2^{-j}F_{0,j}>5/9,\qquad
   \sum_{\substack{j\le12\\ j\ {\rm odd}}}2^{-j}F_{k,j}>1/3
                             \quad(1\le k\le h).               \tag{3}
$$
Indeed fix $U_r=1$ through $Y_0=8192\cdot12+1$. Before including
larger primes, at level zero the first seven terms sum to
$\sum_{j=1}^7 2^{-j}\varphi(1+j)/(1+j)=0.55688\ldots>5/9$.
At level one the first and third terms alone give $1/3+1/10$.
For higher levels use the
[8192-level certificate](doubling.md#a-certificate-for-8192-levels-with-no-odd-factor).
The full sums up to shift 12 with downward rounding exceed
$1/2+1/256$ since the recursively subtracted earlier decreases
are positive. The even shifts contribute at most $1/6$ at each
positive level. At primes beyond $Y_0$ through a sufficiently
large fixed cutoff choose residues avoiding all these shifts.
There are at most $12+6h$ ratios since every even shift at a
positive level already occurs at the preceding level.
The expected remaining
loss per product tends to zero by summing $1/(r(r-1))$.
This proves (3).

Take a large fixed $J_0\ge12$ and for each set of new ratios
through shift $J_0$ insert a common multiplier $z_k\in[0,1]$,
also at every higher occurrence of each ratio. At level zero,
$z_0=0$ leaves at most $2^{-J_0}$ and $z_0=1$ gives more than
$\rho_0$. Choose the unique interior value giving $\rho_0$.
Proceed recursively. At level one the inherited contribution is
$$
     \sum_{j\ge1}2^{-2j} F'_{1,2j}<\rho_0/2\le\rho_1 ,
$$
where primes denote products with the chosen multipliers.
The strict gap is uniform for large $J_0$. Indeed by (3) the first
term of the level-zero sum accounts for at most
$(1/4)/(5/9)=9/20$ of the scaled first 12 terms. Later terms
have inherited weight at most one quarter of their original
weight, so the inherited sum is at most
$(9/40+11/80)\rho_0$.

At levels $k\ge2$ the inherited contribution is at most
$\rho_{k-1}/4$. Indeed $F'_{k,2j}=F'_{k-1,j}/2$ for odd $j$
and equals $F'_{k-1,j}$ for even $j$. The weight ratio is
$2^{-j}$, giving the bound in both cases. As
$1/10\le\rho_k\le7/22$ for $k\ge1$, this leaves a uniform gap.
Thus at every positive level taking $z_k=0$ gives less than
$\rho_k$ even after the unscaled new shifts above $J_0$, whereas
$z_k=1$ gives more by (3). This proves interior solvability.

The map in the multipliers is triangular with strictly positive
diagonal. Averaging over their cube and applying the
[positive density argument](doubling.md#4-making-the-density-positive)
gives some fixed interior multipliers with positive density at
$\rho$. In detail the preimage of a small cube about $\rho$,
divided in volume by that cube's volume, tends on (3) to the
reciprocal determinant. Fatou's lemma gives a positive lower
bound after averaging, and the uniform density bounds allow
the limit on the density side. Realize each multiplier by a
separate interval of large primes for each ratio, prescribing
$U_r=-j/2^k\bmod r$ there. Their total reciprocal sum stays
bounded and the conditional densities converge as in the
linked argument. Positivity follows for the unmodified law.

Finally use the [shrinking box argument](doubling.md#5-shrinking-the-box)
in dimension $h+1$, on the prescribed sides of $\rho_k$ and
between distances $2^{-d}/16$ and $2^{-d}/8$.
The count is $\gg 2^{-(h+1)d}X/(X^{1/400}\ln X)\ge X^{0.99}$.
In (2) the target changes by just $\rho_k/p$ because of the
prime factor $p$. This is $o(2^{-d})$, so the signs and real
bounds in (1) follow.
