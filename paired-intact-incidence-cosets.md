# A lower Fourier exponent after arbitrary deletions of whole cosets

Use the notation and factorizations of
[Incidence §1](paired-intact-incidence.md), allowing
$$
          \exp(m e^{-V_0 T})\le n\le N .
$$
Here $d=3$ gives the frequency-one result on the original odd pairing
at every pair of consecutive starts. Fix $0<\delta\le1$.

## 1. Result

Choose any subgroup $H$ of the cyclic frequency grid with
$$
              h_0=|H|,\qquad W=N/h_0\ge n.
$$
From each actual list $g_i$ delete the Fourier coefficients on
an arbitrary union of at most $M$ cosets of $H$, where
$$
                    \ln M\le (2\delta/d)Q+o(Q).
$$
The deletions can differ even between the identical factors.
Write $g_i^-$ for the list after deletion and sort the remaining
magnitudes as usual. Then
$$
 \boxed{\displaystyle
   \max_{1\le i\le d,\ 1\le r\le n}
      \left(\tfrac12\ln R_r(g_i^-)-(1-\delta)q\ln r\right)
                   \ge(\delta/d-o(1))Q.}                         \tag{1}
$$
This retains the exponent of Incidence. Here $H$ consists of
the multiples of $W$. The $g_i^-$ need not have modulus one.
We understand $\ln0=-\infty$.

With $H=\{0\}$, $\delta=1$ and $M=\lfloor\exp(2Q/d)\rfloor$,
delete the largest $M$ magnitudes of each list. In particular
$$
 \max_i \sum_{l>M}\min(l-M,n)c_l(g_i)^2
                    \ge\exp((2/d-o(1))Q).
$$
For any one modulus $W\mid N$, $W\ge n$, (1) also permits
deleting up to $M$ entire residue classes modulo $W$
of each list. No departure from the true omission is proved here.

## 2. Separating the targets on the quotient

Fix $0<\eta<1/2$ and write
$$
       n'=\lfloor n^{1-\eta}\rfloor,\quad
       q'=\frac{u+T^{-1}\ln(m/\ln n')}{T},\quad Q'=q'\ln n'.
$$
Use the targets of Incidence §2 with $n'$ in place of $n$.
Thus $q'\ge q$ and $Q'=(1-\eta+o(1))Q$, with an immaterial
enlargement of $V_0$. Delete also the primes dividing $h_0$,
which costs $O(m)$ primes out of $\asymp Y_0/B$ with
$Y_0=YB^{10}$. For each target $\xi$ of denominator $D$
use its image $\xi^*=h_0\xi\bmod1$. This retains its reduced
denominator and gives no repetitions.

Delete both endpoints of all distinct pairs of images at distance
at most $10m^2/W$. This removes $o(1)$ of the targets. Indeed
the number removed is at most
$$
       O\left(\frac{m^2}W\left(\sum_D D\right)^2\right).
$$
As in [Range §1](paired-intact-incidence-range.md),
the difference grid count applies after this multiplication
and $\sum_D D\le n'\exp(-18Q'+o(Q'))$. The original target
count is $\exp(\ln n'-20Q'+o(Q'))$ and $W\ge n$.
The surviving original targets are also separated by
$10m^2/N$.

Thus the smoothed tests $T_f(\xi)$ of Incidence §2 are
available with the same estimates. In particular the summed
model-to-row transfer cost for the product $w$ is
$N^{-1+o(1)}\sum_D D=o(1)$ by $n'\le N^{1-\eta}$.
Write $k$ for the number of primes in each target.
Each smoothed model coefficient has modulus at least
$\exp(-k\ln Y_0-o(Q'))$.

## 3. The product after the cut

If any $\tfrac12\ln R_n(g_i^-)>2Q'$ then (1) follows
since $q\ln n=Q$ and $2(1-\eta)>1$. Otherwise let
$F_i$ be the top $n'$ Fourier terms of $g_i^-$ and put
$G_i=g_i-g_i^-$, the sum on the deleted cosets.
We have
$$
 \|g_i^--F_i\|_2\le (n')^{-1/2}\exp(2Q'),\quad
 \|F_i\|_A\le\exp(2Q'+o(Q')),\qquad
 \|G_i\|_\infty\le\sqrt M .
$$
The first two follow as in Incidence §3. For the last
let $\Pi_x$ be the Fourier projection to $x+H$,
$x\bmod W$. At each row $b$ the values $\Pi_x g_i(b)$
are the normalized $W$-point Fourier coefficients of
$(g_i(b+jh_0))_{j\bmod W}$ with cyclic row indices.
Thus their squared moduli sum to one, and even the sum of
their moduli over all the deleted cosets is at most $\sqrt M$.
In particular $\sqrt M\le\exp(2Q')$ at large scales.

Replace each $g_i$ in $w$ by $G_i+F_i$. Telescoping costs
at most $(n')^{-1/2}\exp(6Q'+o(Q'))$ in row $L^2$.
As in Incidence §3 the absolute error summed over
the surviving tests is $o(1)$. On expanding the product,
one fixed choice of the factors $G_i$ on a set $J$
and $F_i$ on its complement $I$ therefore satisfies
$$
 \left|T_{\prod_{i\in J}G_i\prod_{i\in I}F_i}(\xi)\right|
                           \ge \exp(-k\ln Y_0-o(Q'))             \tag{2}
$$
on $\exp(\ln n'-20Q'+o(Q'))$ targets.

## 4. Coset weights

First suppose $J$ is nonempty, so $|I|\le2$. Expand
the factors in (2) by cosets, writing $C_i$ for a deleted
coset index at $i\in J$ and $x_i$ for a remaining
coset index modulo $W$ at $i\in I$. Restrict the terms to
$$
     \left\|\frac{\sum_{i\in I} x_i+\sum_{i\in J} C_i}{W}
                         -\xi^*\right\|\le m^2/W.               \tag{3}
$$
Indeed a term violating this has all its Fourier modes
farther than $m^2/N$ from $\xi$. The sum of the absolute
errors at a target is at most $(C/m)^m N^{d/2}$ by the
smoothing bound in Incidence §2 and the trivial Fourier
absolute sum for each factor. Conversely each tuple in
(3) determines at most one target by the quotient separation.
Thus $I\ne\varnothing$, as otherwise at most
$M^d=\exp(O(Q'))$ targets could survive.

For each tuple use the unsigned weight
$$
       U_{\mathbf x,\mathbf C}
          =\mathbb E_b\prod_{i\in I}|\Pi_{x_i}F_i(b)|
                           \prod_{i\in J}|\Pi_{C_i}g_i(b)|.
$$
It dominates the corresponding absolute test by the bound
$0\le\psi\le1$ on the smoothing weight. Write
$t_i(x)=\|\Pi_x F_i\|_2$ for $i\in I$. Then
$$
       \sum_{\mathbf C}U_{\mathbf x,\mathbf C}
                \le M^{|J|/2}\prod_{i\in I}t_i(x_i).           \tag{4}
$$
Use the pointwise absolute sum in §3 on the inside
factors, then Cauchy on at most two outside factors.

If $J=\varnothing$, instead take $W=N$, $\xi^*=\xi$
in (3) using the original separation. Expand as in
Incidence §3, with $t_i(x)=|\widehat F_i(x)|$ and
$U_{\mathbf x}=\prod_i t_i(x_i)$. Equations (3) and
(4) still apply with this convention.

In both cases, on sorting $(t_i(x))_x$ in decreasing
order as $(t^*_{i,l})_l$ and padding with zeros,
$$
       \sum_l\min(l,r)(t^*_{i,l})^2\le R_r(g_i^-).              \tag{5}
$$
Indeed passing from $F_i$ to block norms merges the
squared magnitudes in each coset. This can only raise
each initial partial sum after sorting and keeps the total
fixed, hence lowers the weighted sum. The initial truncation
to $F_i$ could only decrease the weighted sum as well.

## 5. Entropy and ranks

Choose $\xi$ uniformly from the targets in (2).
Conditional on $\xi$ choose $(\mathbf X,\mathbf C)$
from the tuples in (3) with probabilities proportional to
$U_{\mathbf x,\mathbf C}$. As in Incidence (4) this gives
$$
     H(D)=Q'+o(Q'),\qquad
     H(\mathbf X,\mathbf C)+\mathbb E\ln U_{\mathbf X,\mathbf C}
                       \ge Q'-o(Q').
$$
Indeed no more than $\exp(k\ln Y_0+O(k))$ targets
belong to one denominator, and the tuple determines the
target. By (4) and Jensen conditional on $\mathbf X$,
$$
 H(\mathbf X)+\sum_{i\in I}\mathbb E\ln t_i(X_i)
                  +\frac{|J|}2\ln M\ \ge Q'-o(Q').            \tag{6}
$$
Put $H_i=H(X_i)$ and $\mathcal I=\sum_{i\in I}H_i-H(\mathbf X)$.
Then $\mathcal I=O(Q')$ since
$$
         H_i+\mathbb E\ln t_i(X_i)
              \le\ln\sum_x t_i(x)
              \le\ln\|F_i\|_A\le2Q'+o(Q').
$$
Also $H(\mathbf C)\le |J|\ln M=O(Q')$. Thus each $X_i$
has mutual information $O(Q')$ with all other entries
of the tuple taken together. It has support size at most $n'$.

### Recovering numerators on the quotient

We show
$$
                H(D\mid X_i)\le q'(\ln n'-H_i)+o(Q').          \tag{7}
$$
Here $D$ is the denominator of the sampled target $\xi^*$.
Use the reverse recovery of
[Full Incidence §3](paired-intact-incidence-full.md)
with $W$ in place of $N$. We include the details for
the coset tags and the entropy estimate without
restricting to dyadic intervals.

Fix $i\in I$, put $Z=X_i$ and let $\mathbf Y^0$ consist of
all the other entries of $(\mathbf X,\mathbf C)$.
Write $\mathcal D_0$ for the prime set of $D_0=D$
and $S_0=\mathcal D_0$. At each of
$a=\lceil B^{1/4}\rceil$ rounds put
$A_l=\mathcal D_0\setminus S_{l-1}$.
Draw $\mathbf Y^l$ independently of the past given
$(Z,A_l)$ from the conditional law of $\mathbf Y^0$
given these two variables, using the actual rule for $A_l$.
Thus $(Z,A_l,\mathbf Y^l)$ has the same law as
$(Z,A_l,\mathbf Y^0)$. Let $\mathcal D_l$ be the target
prime set of $(Z,\mathbf Y^l)$ and $D_l$ its product.
Then $A_l\subseteq\mathcal D_l$ so that
$$
       B_l=\mathcal D_0\setminus\mathcal D_l
                                    \subseteq S_{l-1}.
$$
Remove from $S_{l-1}$ the smallest
$\min(|B_l|,\lfloor\eta k/2\rfloor)$ primes of $B_l$,
calling this removed set $U_l$ and the result $S_l$.

Reveal all $\mathbf Y^l,\mathcal D_l$, including those at
zero, and all $A_l$. The information cost about $Z$
is $O(a Q')=o(\ln n')$ by Range §2. Indeed each set costs
$O(Q')$, and for the previous data $P_l$ through $A_l$,
$$
 I(Z:\mathbf Y^l\mid P_l)
         \le I(Z,P_l:\mathbf Y^l)
          = I(Z,A_l:\mathbf Y^0)=O(Q')
$$
by the conditional choice and the preceding information
bound for $\mathbf Y^0$.

The numerator $u_0$ of the anchor target $u_0/D_0$
is recovered from its residues on $S_a$ with these data.
In fact subtract (3) at the anchor and at $l$ and
multiply by $D_l$. This gives for a known $\theta_l$
$$
          \|D_l u_0/D_0-\theta_l\|\le 2m^2 D_l/W.
$$
At step $l$ in reverse order we know the residues on
$S_l$, hence on $B_l\setminus U_l$. The reduced denominator
of $D_l/D_0$ is the product over $B_l$. The possibilities
as the residues on $U_l$ vary thus form a translated grid
of denominator $\prod_{p\in U_l}p$. At most one survives since
$$
          D_l\prod_{p\in U_l}p\le(n')^{1+\eta/2}< W/(4m^2),
$$
using $W\ge n$ and $\ln m=o(\ln n')$.
This recovers the missing residues and proves the claim.
The full numerator leaves $O(m^2)$ possibilities for $Z$
by (3). Consequently
$$
 H_i\le\mathbb E|S_a|\ln(2Y_0)+o(\ln n'),
 \qquad \mathbb E|A_l|\le k-H_i/B+o(k).
$$

For some deterministic round $l$ we have
$\mathbb E|B_l|\le (3/\eta)\mathbb E|U_l|\le3k/(\eta a)=o(k)$
by summing the removals. Conditional on $Z,A_l$, the sets
$\mathcal D_l$ and $\mathcal D_0$ are independent.
Hence $H(\mathcal D_0\mid Z,A_l)=o(Q')$ by also revealing
$\mathcal D_l$ and encoding the intersection in $k$ bits
and the difference by the subset entropy bound in Incidence §4.
That same bound gives
$$
        H(A_l)\le (k-H_i/B)(u+T^{-1}\ln(m/\ln n'))T+o(Q')
                   =q'(\ln n'-H_i)+o(Q'),
$$
proving (7).

### Conclusion

By conditional subadditivity and (7),
$$
   \mathcal I\ge\sum_{i\in I} I(X_i:D)-H(D)
              \ge q'\sum_{i\in I}H_i-Q'-o(Q').
$$
Write $P=q'\sum_{i\in I}H_i$ and let $A$ be the maximum
in (1). For each $i\in I$ let $R$ denote the rank of
$t_i(X_i)$, breaking ties arbitrarily. Then by (5)
$$
  \ln t_i(X_i)
        \le A+O(1)-(1-(1-\delta)q')\ln R .
$$
Indeed $R^2 t_i(X_i)^2\le 2 R_R(g_i^-)$ and $q\le q'$.
Since $H_i=H(R)\le\mathbb E\ln R+\ln(1+\ln n')$
by comparison with harmonic weights, (6) gives
$$
        |I|A+(1-\delta)P+\tfrac{|J|}2\ln M
               \ge Q'+\mathcal I-o(Q')
               \ge\max(Q',P)-o(Q').
$$
It follows that
$$
       |I| A\ge \delta Q'-\tfrac{|J|}2\ln M-o(Q')
             \ge (|I|\delta/d-\eta\delta-o(1))Q.
$$
Let $\eta$ tend to zero. This proves (1).
