# Independent rotations of the four crossed readings

Use [Crossed Steps §1](paired-intact-crossed-steps.md#1-four-readings-near-the-same-prime-product),
with its original odd pairing, the prescribed common step prime,
and the four full units $F_i(j)$ in the order given there.
For either choice of finite cutoffs and every fixed degree $D$,
$$
 \boxed{\displaystyle
 \frac14\sum_{i=1}^4 \sup_{\deg P_i\le D}
       |\langle F_i(j)e(P_i(j))\rangle|
         \le .82053+o(1).}                                       \tag{1}
$$
The polynomials have real coefficients and can be chosen
independently after observing all the data. Errors tend to zero
in probability over $d$, uniformly in the prescribed parameters.
Since the four remote omission means tend to $\rho=.83498887\ldots$,
with probability tending to one some individual remote reading has
a signed gap above $.01445$ against its unrotated omission under
**every** such rotation of the actual unit.

Section 2 also allows arbitrary rotations carrying little information
about the crossed product. Section 4 gives a necessary information
bound for the original signed comparisons to have no gain.
We do not rule out such dependence on the varying references.

## 1. A cost at three consecutive starts

Write $s=(-1,1,1,-1)$ and
$U_j=e(u_j)=\mathcal Q(F)=\prod_i F_i(j)^{s_i}$.
Crossed Steps (2) and §6 give
$$
 \langle U_j^l\rangle=o(1)\quad(0\ne l\in\mathbb Z),\qquad
 \langle|F_i(j-1)-F_i(j)^2|\rangle=o(1).
$$
Here decreasing $j$ advances the physical start. Fixed shifts
change bounded averages by $o(1)$ since $J$ is a bounded union
of intervals with $|J|\to\infty$.

On the circle use $\ell(x)=1-\cos(2\pi x)$ and set
$$
 \begin{aligned}
 g_{a,b}(x)&=(5\ell(x)+3\ell(2x-a)+2\ell(4x-2a-b))/10,\\
 h_{\alpha,\beta}(y)&=
       \min_{\sum_{i=1}^4 x_i=y\bmod1}\sum_{i=1}^4g_{\alpha_i,\beta_i}(x_i).
 \end{aligned}
$$
The function $h$ is continuous by compact minimization over
three free coordinates and is $19\pi/5$-Lipschitz in $y$ by varying
just the fourth coordinate. Section 3 proves
$$
     \int_{\mathbb T} h_{\alpha,\beta}(y)\,dy>.717898
                      \quad\text{for all }\alpha,\beta\in\mathbb T^4.       \tag{2}
$$

For any rotations $P_i(j)$ write $F_i(j)=e(f_{ij})$ and set
$$
 \begin{aligned}
   x_{ij}&=s_i(f_{ij}+P_i(j)),\quad
   \alpha_{ij}=s_i(2P_i(j)-P_i(j-1)),\quad
   \beta_{ij}=\alpha_{i,j-1}.
 \end{aligned}
$$
Then $4x_{ij}-2\alpha_{ij}-\beta_{ij}=s_i(4f_{ij}+P_i(j-2))$,
and similarly for one advance. Thus the sum of the four mean
deficits $1-\Re\langle F_i e(P_i)\rangle$ equals
$\langle\sum_i g_{\alpha_{ij},\beta_{ij}}(x_{ij})\rangle+o(1)$
and is at least
$$
       \langle h_{\alpha(j),\beta(j)}
                 (u_j+\sum_i s_iP_i(j))\rangle-o(1).             \tag{3}
$$

## 2. What information the rotations need

Fix $K\ge1$ and sample $j$ uniformly in $J$ after fixing the
data. Let $V_j=\lfloor2^K\{u_j\}\rfloor$. For an arbitrary
finite record $\mathcal R_j$ define $\delta$ to be the expected
maximum error, in turns modulo one, when reconstructing all
$P_i(j-r)$ for $0\le r\le K+1$ by specified functions of
$\mathcal R_j$. Extend the tables arbitrarily outside $J$.
With information in nats,
$$
 \frac14\sum_i\Re\langle F_i e(P_i)\rangle
 \le .82053+2\pi\delta+
       \frac{19\pi}{20}\left(
          \sqrt{\frac{I_j(V_j;\mathcal R_j)}{2K}}+\frac1K\right)
       +o(1).                                                      \tag{4}
$$
Errors are uniform over rotations and records at fixed $K$.

To see this, average the three-start costs in §1 over shifts
$j-r$, $0\le r<K$. **Before minimizing**, use the reconstructed
rotations in all three arguments of each cost. This costs at
most $2\pi\delta$ per reading since each argument uses a single
rotation with coefficient $\pm1$. Thus (3) applies with the
reconstructed shifts and mismatches for each $r$. In the first
argument replace $u_{j-r}$ by $2^r u_j$ at negligible cost by
fixed-time doubling.

Couple $u_j$ to $u'$ uniform independent of $\mathcal R_j$.
Given the record, generate the first $K$ binary digits of $u_j$
sequentially in their conditional distribution, using fresh
independent uniform numbers at each step. Compare the same
uniform numbers to $1/2$ for the digits of $u'$, and complete
the tails with their correct distributions. By the entropy
chain rule, Pinsker's inequality for each bit and Cauchy, the
expected proportion of different digits is at most
$$
 \sqrt{\frac{K\ln2-H_j(V_j\mid\mathcal R_j)}{2K}}
   =\sqrt{\frac{I_j(V_j;\mathcal R_j)}{2K}}+o(1),
$$
since $u_j$ tends to Haar measure at fixed $K$.
The mean over $r<K$ of $\|2^r(u_j-u')\|$ is at most the actual
proportion of different digits plus $1/K$. In the sum over $r$
each digit has total weight at most one and the uncontrolled
tails together have weight at most one. Apply the Lipschitz
bound and then (2) conditionally on the record. This proves (4).

For degree-$D$ polynomials, record the coefficients of
$P_i(j-r)$ as a polynomial in $r$, reducing each modulo one
and rounding the coefficient of $r^l$ to a mesh of spacing
$(K+1)^{-l-2}$. Thus $\delta=O_D(K^{-2})$ and the record has
entropy $O_D(\ln(2K))$. Send $K\to\infty$ after the limit in
scale, allowing free constant terms to align the means. This
proves (1). The argument also allows different polynomials on
successive intervals of lengths tending uniformly to infinity.
The fraction of words crossing a boundary vanishes for fixed $K$.

## 3. Integer certificate for (2)

Use the local grid sizes $L=8,N=96$ and
$\mathbb T_n=n^{-1}\mathbb Z/\mathbb Z$. Let $H_*$ be the
minimum over $\alpha,\beta\in\mathbb T_L^4$ of the mean over
$y\in\mathbb T_N$ of the constrained minimum in §1 restricted
to $x_i\in\mathbb T_N$. We claim
$$
  \int h_{\alpha,\beta}\ge H_*-
        2\pi^2\left(\frac{89}{490L^2}+\frac{49}{10N^2}\right).
                                                                  \tag{5}
$$
First round each pair $a,b$ of parameters independently to its
neighboring $L$-grid points on real lifts with unbiased probabilities.
The errors $\varepsilon,\eta$ have variance at most $1/(4L^2)$.
For a fixed $y$ use a minimizing tuple and change each argument
$x$ to $x+v$ with $v=(22\varepsilon+8\eta)/49$ from its own pair.
The expected increase per site is at most $2\pi^2/10$ times
$$
 \mathbb E[5v^2+3(2v-\varepsilon)^2+2(4v-2\varepsilon-\eta)^2]
 \le\frac{13-(22^2+8^2)/49}{4L^2}
 =\frac{89}{196L^2}
$$
by Taylor's formula and $\ell''\le4\pi^2$. This bounds the
expected new minimum at the shifted sum. Integrating in $y$
preserves the uniform law for every fixed rounding.

Next take grid parameters and real lifts of a minimizing tuple
for $y$. Set $S_i=\sum_{a\le i}x_a$, $S_0=0$. For uniform
$w\in[0,1)$ use
$$
    x_i'=\frac{\lfloor NS_i+w\rfloor-\lfloor NS_{i-1}+w\rfloor}{N}.
$$
Each rounds to its adjacent grid points without bias, with
variance at most $1/(4N^2)$. The sum is $\lfloor Ny+w\rfloor/N$
modulo one, uniform on the grid after averaging over $y,w$.
Taylor's bound now has factor $(5+4\cdot3+16\cdot2)/10=49/10$.
Integrating the resulting inequality for minima proves (5).

Run the [NumPy verifier](experiments/paired_intact_crossed_rotations.py)
with

    python3 -B experiments/paired_intact_crossed_rotations.py

At scale $S=10^6$ tabulate
$$
 D_j=\left\lfloor S\left(1-\sum_{r=0}^{12}
      \frac{(-1)^r z_j^{2r}}{(2r)!}\right)\right\rfloor,\qquad
 z_j=2\cdot3.14159\,\min(j,N-j)/N.
$$
Then $D_j\le S\ell(j/N)$ by $3.14159<\pi$, monotonicity of cosine
on $[0,\pi]$ and the alternating Taylor tail. For $0\le a,b<L$
index the pair $(a/L,b/L)$ by $i=aL+b$. Form
$$
  C_{i,x}=5D_x+3D_{2x-aN/L}+2D_{4x-(2a+b)N/L},\qquad
  T_{ij}(y)=\min_x(C_{i,x}+C_{j,y-x}),
$$
using phase subscripts modulo $N$. The verifier gives
$$
  10NSH_*\ \ge\ \min_{i,j,k,l}\sum_y\min_z
               (T_{ij}(z)+T_{kl}(y-z))=753088070
$$
with the last minimum attained at $(0,0,8,56)$.
Sorting the four indices and choosing one representative under
simultaneous negation of all parameters preserve the objective
by permutations and reflection of the phase variables. Each
cost before summing over $y$ is at most $80S$, within signed
32 bits, and the sum uses 64 bits. Now (5) and $\pi<22/7$
give the lower bound $.71789808$, proving (2).

## 4. An information test for the actual signed comparisons

For each of the four remote readings choose a fixed legal row
$r_i$ and reference index $a_i\in\{0,1\}$. They may be chosen
separately after observing $d$, but are held fixed over $J$.
Use its original physical reference unit
$$
    T_i(j)=e(D_{s,m_s}(y+(a_i-2r_i)h_s)),
$$
at the pair $(s,y)$ for reading $i$. Put
$Q_j=\mathcal Q(T)=e(t_j)$ and $B_j=\lfloor2^K\{t_j\}\rfloor$.
Then, for $V_j$ as in §2, we have
$$
 .4\left(1-(21/20)^2\sum_i(1-\Re\langle F_i\overline{T_i}\rangle)\right)
       \le \frac{I_j(V_j;B_j)}{K} -\ln(.952)+O(1/K)+o(1).          \tag{6}
$$
Here the signed gain for reading $i$ means the contribution of
the chosen row, averaged over $j\in J$, to the
[original comparison](paired-intact-routes.md#1-result-at-the-original-cutoffs).
It equals $\rho-\Re\langle F_i\overline{T_i}\rangle+o(1)$ by
the uniform reference omission estimate and Crossed Steps (1).
In particular if the mean of these four gains is $\le o(1)$ then
$$
       I_j(V_j;B_j)/(K\ln2)\ \ge\ .0861-O(1/K)-o(1).
$$
Indeed
$1-4(21/20)^2(1-\rho)>.27230$. We do not prove
that the information falls below this threshold.

To prove (6), the translated reference units also obey mean
doubling at every fixed shift, uniformly in the choices, by the
reference proof of Crossed Steps §6. Apply its §7 pair inequality
with coefficient $21/20$ twice to $F_i\overline{T_i}$.
This gives
$$
       \Re\langle U_j\overline{Q_j}\rangle
         \ge 1-(21/20)^2\sum_i(1-\Re\langle F_i\overline{T_i}\rangle)
                  -o(1).
$$
For $c(y)=\cos(2\pi y)$ and $P(y)=.4\sum_{s<K}c(2^s y)$
we claim
$$
           \int_{\mathbb T} \exp(P(y))\,dy\ll (.952)^{-K}.
$$
Use $(Lf)(y)=\tfrac12\sum_{2x=y}\exp(.4c(x))f(x)$.
For $f(y)=1+.048c(y)$, setting $r=\cos(\pi y)$ gives
$$
   (Lf)(y)=\cosh(.4r)+.048r\sinh(.4r)
       \le \frac{1+.048(2r^2-1)}{.952}=\frac{f(y)}{.952}.
$$
The left side is convex in $r^2$ by its positive power series,
so check the two endpoints. At $r^2=1$ use
$.952(\cosh(.4)+.048\sinh(.4))<1.04796$ by Taylor bounds.
Positivity, the lower bound on $f$ and integration of $L^K1$
prove the claim.

Since $P$ varies by at most $.8\pi$ on any $2^{-K}$ interval,
$$
       2^{-K}\sum_{v=0}^{2^K-1}\exp(P(2^{-K}(v-b)))\ll(.952)^{-K}
$$
uniformly in $b$. Relative entropy against the law proportional
to these weights, conditionally on $B_j=b$, gives
$$
 \begin{aligned}
 I_j(V_j;B_j)
    &\ge\mathbb E_j P(2^{-K}(V_j-B_j))+K\ln(.952)-O(1)-o(1)\\
    &=.4K\Re\langle U_j\overline{Q_j}\rangle
                          +K\ln(.952)-O(1)-o(1).
 \end{aligned}
$$
The first line uses $H_j(V_j)=K\ln2+o(1)$. The second uses the
same variation bound for the two discarded tails and fixed-time
doubling on both sides. This proves (6).

One may arrange that the information test involves only **two**
physical references. Choose $a_3=0,a_4=1$ and $r_4=r_3+(p+1)/2$,
with $r_3$ in the minus-scale row interval except for its last
$(p+1)/2$ rows. Then $T_3=T_4$ exactly since $h_+=p h_-$.
If also $r_1=r_2=r$ and $a_1=a_2=a$, then
$$
 Q_j=e\!\left(\Delta_{h_-}D_{+,m_+}
                 (qd-j+(a-2r)h_+)\right).
$$
Thus (6) in this case tests the information in a single
translated difference of the plus-scale reference.

More generally (6) holds with the rows and reference indices
drawn jointly from any distribution independent of $j$ after
fixing the data. Use joint averages throughout (6), including
in the information $I(V_j;B_j)$, **without conditioning on the
draw**. Indeed average the pair inequality over the draw and
apply the same entropy estimate to the joint experiment.
The marginal of $V_j$ is unchanged and the doubling errors are
uniform. In the cancellation above take $r$ uniform over all
plus rows and $r_3$ uniform on its allowed interval. Both
minus row marginals differ from uniform by $O(p/N_-)=o(1)$
in total variation, with $N_-=\lfloor X_-^{.8}\rfloor$.
Thus the test applies to the mean of the four contributions
averaged over the full individual row ranges, while $B_j$
uses only the displayed difference at an undisclosed
uniform plus row.
