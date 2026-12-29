# An intact weighted gain of 1.5354 using twenty intervals

Use [Routes §§1–3](paired-intact-routes.md), including the full
row interval, all original gaps and steps, both references, the
taper and the error convention $\mathcal E$. Then the bound in
Routes (1) holds with **$1.5354$** and $.577<\omega<2.835$.
This includes both normalizations and the same unbounded-scale
conclusion for the central plateau.

Here $g_i$ is the true omitted cosine minus the actual cosine,
and $H_i$ is the row mean of the circular distance between
their arguments in turns. In particular the estimate is
$$
 \boxed{\displaystyle
   \sum_{t\in I}\lambda(t)\omega(t)g_i(t)
     \ge 1.5354\sum_{t\in I}\lambda(t)H_i(t)
                     -O\big(T e^{-R_0/(C_0T)}\big),\qquad i=0,1 .}
$$
The common weight on starts is computed from the finite lists
at the two references and their neighbors. All rows retain equal
weight. Exact agreement, with both discrepancies zero, is
still possible.

The row intervals only control the proof. In the signed transfer
we choose the endpoint weight according to the interval of the
extra row. The path argument supplies different estimates for
each interval using only edges in the original row range.

## 1. Quantities on intervals of rows

Use $M=20$, $I_j=[1+j/M,1+(j+1)/M)$ with midpoints
$m_j=1+(2j+1)/(2M)$, $0\le j<M$. For $A,B\in\{C,R,D\}$ put
$$
 E_{ABj}=\frac{M}{\pi_A\pi_B}\left\langle
          \mathbf1_{r/N\in I_j} A(s) B(u)n(s,u)\right\rangle,
 \qquad u=s+(2r-i)h .
$$
Thus $M P_1=\sum_{A,B,j}\pi_A\pi_B E_{ABj}$ exactly, regardless
of divisibility of $N$ by $M$.

Use $\omega$ in Routes (2), with $k_*=1.066$,
$c_e=(1.462-k_*)/\rho$, $c=1.782514231846$,
$a=1-(1-\pi_C)c$, and $b=a+c$.
Use the [rational allocation](experiments/paired_intact_bins.csv)
and its [verifier](experiments/paired_intact_bins.py).

The first three lines of the allocation give $c$, then the $M$ values
$x_{Cj}$, then the $M$ values $x_{Rj}$, all in units of $10^{-12}$.
The latter are nonnegative with $\sum_{B,j}x_{Bj}=M$.
Put $\beta_{Bj}=x_{Bj}/\pi_B$, all below two, and
$$
 F_j=\beta_{Cj}C+\beta_{Rj}R,\qquad
 F_{1j}=(k_* F_j+c_e Q)/1.462.
$$
We claim
$$
 M M_i\ge 3.39464
       \sum_{A\in\{C,R,D\},\, B\in\{C,R\},\,j}
           v_{ABj}\pi_A\pi_B E_{ABj}+\mathcal E,\qquad
 \begin{cases}
 v_{CBj}=a,\\
 v_{RBj}=b,\\
 v_{DBj}=b-k_*\beta_{Bj}.
 \end{cases}                                                     \tag{1}
$$

As in Routes §3 let $\delta'=(2r'-i)h$ be independent of
$\delta=(2r-i)h$ and $v=u+\delta'$. In the transfer insert
$$
                  S_0(u)F_j(v)+(1-S_0(u))F_{1j}(v)
                    \qquad \text{if }r'/N\in I_j .
$$
The inserted factor has mean $1+O(\eta)+o(1)$ in $r'$ at each
$u$, using (3) of Routes on each of the $M$ pieces and the **total**
mass constraint. Indeed the mean of the $F_j$ branch is
$M^{-1}\sum_{B,j}\pi_B\beta_{Bj}+O(\eta)+o(1)$, and the second
branch uses $k_*+c_e\rho=1.462$.

In discarding the term with $1-\overline{z(s)}z(v)$ condition
on $s$ and $\delta+\delta'$ and split by the bin of $r'$.
On each resulting segment of at least $\epsilon N$ possibilities
the corresponding factors at $v$ are fixed and the same progression
averages from Routes §3 apply. On shorter nonempty segments, $r$
lies within $\epsilon N+2$ of one end of its full interval **and**
$r'$ lies within $\epsilon N+2$ of one end of its bin, for fixed
$\epsilon<1/(3M)$. Indeed the intersection of the two reflected
row intervals cannot be short unless it uses one endpoint of each.
Use $l(s,v)\le l(s,u)+l(u,v)$ as in Routes, first using the
restriction on $r'$ and for the second summand translating to $u$
then using the restriction on $r$. This gives
$O(M(\epsilon+1/N))P_1$ plus boundary cost.

In the remaining term all factors still vary by $O(1/J)$ on an
ordinary advance since $r'$ does not change. Apply the angular
estimate and chord comparison exactly as in Routes §3, allowing
a fixed rescaling of any product weight exceeding three.
Translate to $u$ and average $\Omega(u-\delta)$ at fixed $u,r'$.
Relabeling the retained edge as $(s,u)$, with $j$ now the bin of
$r$, the total angular cost is
$$
   \left\langle D(s)
         [k_* F_j(u)+c_e(1-S_0(s))Q(u)]d(s,u)\right\rangle
                              +\mathcal E .
$$
The $c_e$ term is paid by $\Omega(s)$. The remaining coefficients
are positive by the verifier. Apply Weighted (5) to the products
of marks on each bin with the same unaltered row normalization.
The certified lower bound $1/k_n>3.39464$ in Weighted §8 gives (1).

## 2. A path at prescribed lengths

Consider an odd number $l\ge3$ of edges with signs
$\sigma_e\in\{+1,-1\}$, bin indices $j_e$, and consecutive
vertex marks $A_0,\ldots,A_l$. The oriented label $U_e$ is
$A_{e-1}A_e j_e$ on a positive edge and $A_e A_{e-1}j_e$ on
a negative edge (the increasing orientation). Whenever
$$
                        \sum_{e=1}^l\sigma_e m_{j_e}=m_j
$$
we have
$$
                  E_{A_0 A_l j}\le\sum_{e=1}^l E_{U_e}
                                       +\mathcal E .             \tag{2}
$$
We only use $l=3,5,7,9$.

Here is the coupling in [Routes §4](paired-intact-routes.md#4-reversing-two-weights-on-the-actual-displacement-interval)
for this situation. Normalize displacements by $2Nh$ and take
$y$ uniform on $I_j$. Require each edge length to be uniform on
its own bin shrunken about its center by a common factor
$1-\nu$, with $0<\nu\le .01$. Choose plane vectors of lengths
$(1-\nu)/(2M)$ whose sum with the prescribed signs is $(1/(2M),0)$.
This is possible by the polygon inequality since $l\ge3$.
Add to each midpoint the dot product of its vector with the
first two coordinates of the same uniform point on the unit
sphere in dimension three. Each increment is uniform on its
own interval and the signed sum is uniform on $I_j$ by the
midpoint identity. Condition on the first sphere coordinate
$2M(y-m_j)$, using uniform longitude. Perturb every internal
vertex independently with a continuous density supported on
$[-\nu/(8M),\nu/(8M)]$. Each marginal length now has density
at most $M/(1-\nu)$, supported a positive distance inside
the required bin. The conditional internal position density
$f(y,x_1,\ldots,x_{l-1})$ is continuous up to both endpoints
of the target interval and supported in a fixed box, by the
same latitude parametrization as in Routes.

For the actual row $r$ take $y=r/N$ and internal vertices
$v_e\equiv s+ieh\pmod{2h}$ at coordinates $x_e=(v_e-s)/(2Nh)$,
with mass $N^{1-l}f(y,x_1,\ldots,x_{l-1})$. The final vertex
is $u$ with coordinate $y-i/(2N)$. Odd path length gives
the required parity there. On either orientation the increasing
edge is an allowed displacement $(2r'-i)h$ with $r'/N$ in
its specified bin for sufficiently large $N$.

Insert the internal vertex factors $A_e(v_e)/\pi_{A_e}$ in
the path masses. For fixed $s,r$ their weighted sum tends
uniformly to one, with the same arbitrarily small error as
in Routes, by rectangular approximation and (3) there. Bound
the endpoint distance by the sum of the edge distances and
move the taper to each increasing edge's lower endpoint.
For a fixed edge the other $l-1$ free positions have total
mass $O_\nu(1)$, so this costs $\mathcal E$. The remaining
free vertex factors can again be averaged by rectangular
approximation. The constraint $r/N\in I_j$ gives two bounding
planes with at least one original endpoint free, so the
boundary boxes lose $O_\nu(\zeta+1/N)$ for mesh width $\zeta$
uniformly in the fixed edge row. As in Routes the change
of position coordinates has determinant of absolute value
one. The remaining multiplier is the edge's marginal density
in the continuous coupling. More precisely the original factor
$M$ in $E_{A_0 A_l j}$ supplies the uniform target density
$M\mathbf1_{I_j}$, so the bound $M\mathbf1_{I_{j_e}}/(1-\nu)$
on the edge density costs at most $E_{U_e}/(1-\nu)$.
This proves (2), taking $\nu$ small first since every $E_{U_e}$
is $O(P_1)$, then the mesh and the parameters of Routes as
there. The argument keeps the errors relative to $P_1$.

## 3. Rational allocations

In the allocation each subsequent line gives an old edge, the
signs, a concatenation of new increasing edges and a coefficient
in units of $10^{-12}$. Each edge has three characters. The first
two are the marks and the last encodes $j=0,\ldots,19$ by letters
a through t. The checks verify every chain and signed midpoint
identity in (2). They add the indicated multiple of right side
minus left side in (2) to $M P_1$. For instance a negative edge
$RC$ is traversed from $C$ to $R$, and charged to $E_{RCj}$.

The initial coefficients are bounded above by products of the
upper mass bounds. The rational enclosures use
$\ln2=2\operatorname{arctanh}(1/3)$ through power 49 with tail
less than $3^{-50}$ and alternating exponential bounds through
degrees 17 and 18. After all additions every coefficient ending
at $D$ is nonpositive and may be discarded. This includes small
overpayments for the last decimal places. The other coefficients
are dominated by the corresponding coefficients in (1), divided
by $1.53541$. This uses exact rational arithmetic and
requires no optimization. Run
`python3 -B experiments/paired_intact_bins.py` to check
the 147 paths and all bounds.

Thus $M_i\ge1.53541 P_1+\mathcal E$.
The normalization and endpoint arguments of Routes §5 apply
with strictly positive slack as claimed.
