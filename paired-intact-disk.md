# Explicit disks on one path for both references

In [the negative projection theorem, §7](paired-intact-negative.md#7-both-reference-directions-on-one-short-path),
the disk can have radius **$.00014$** with one possible mask
exception over all gaps and steps. At a fixed gap the radius
can be **$.04$** if the exception may depend on the gap.

Use the masks, legal gaps, steps, scan, and original $N$ rows
of that theorem. Write $M(z)$ for the complex length-$L$ remote
mean and $R_i(z)$ for the length-$m$ reference unit at $z$. Thus
$C_i(z)=\Re(M(z)\overline{R_i(z)})$. For $r,g>0$ put
$$
             P_i^{r,g}(z)=
             \frac{M(z)\overline{R_i(z)}}{r|M(z)|+g/N}.
$$

**Theorem.** There are a fixed positive integer $b$ and an
absolute $a>0$ with the following properties for sufficiently
small fixed $c>0$ in $J=\lfloor c\sqrt m\rfloor$ and all
sufficiently large scales.

| Test | $r$ | $g$ | Deletable fraction $\alpha$ | Scope of the exception |
|---|---:|---:|---:|---|
| I | .00014 | .00014 | .00001 | All gaps and steps |
| II | .0015 | .000001 | .00004 | All gaps and steps |
| III | .04 | .04 | .000005 | All steps at a fixed gap |

Apart from at most one mask at the scale, each of I and II
works at every gap and step $h$. Test III works at every step
with at most one exceptional mask for each fixed gap.
A test works if at least $aX$ starts $t$ give paths contained
in the scan such that for **both** $i=0,1$ and every
$E\subseteq\{0,\ldots,2b-1\}$ of size at most $2b\alpha$,
$$
   \operatorname{conv}\{P_i^{r,g}(t+vh):0\le v<2b,\ v\notin E\}
                           \supseteq \{w:|w|\le1\}.            \tag{1}
$$
For I and III this says the hull in the original normalization
$M(z)\overline{R_i(z)}/(|M(z)|+1/N)$ contains the disk of
radius $r$ about zero, even after the indicated deletions.
The path sets can differ between tests. The possible exception
for I and II can be taken common with the
[4.16% result](paired-intact-negative.md#a-positive-fraction-on-the-same-path).
The uncut trial could still be exceptional.

For example, on each successful path of II, for every unit
$\kappa$ and each $i$, more than a fraction $.00004$ of its
starts $z$ satisfy
$$
        \Re(\kappa M(z)\overline{R_i(z)})
                      \le -.0015|M(z)|-.000001/N .             \tag{2}
$$
Otherwise delete all these positions and project the remaining
hull in direction $\kappa$. Replacing $\kappa$ by $-\kappa$
gives the corresponding positive bound. Each start belongs
to at most $2b$ paths, so each sign occurs at $\gg X$ distinct
starts for each fixed direction and reference. The starts giving
the two negative comparisons can differ.

## 1. A bound needed on each array

Use [§§1–4 of the negative projection proof](paired-intact-negative.md).
Take two different failing masks in a contrary sequence where the
proportion of successful paths tends to zero. For I and II each
mask may fail either test, with its own gap and step. For III
the two gaps must agree. Pass to a subsequence fixing the types
of failure and the equality pattern of the steps.

Here is the grid and the part of the limiting law we use.
Write $h^{(1)},\ldots,h^{(p)}$ for the distinct steps,
$p\in\{1,2\}$. For large fixed $D,b$ the offsets are
$$
 x=\sum_{q=1}^p(2N j_q+v_q)h^{(q)},\qquad
     0\le j_q<D,\qquad 0\le v_q\le2b+1 .
$$
For each mask use two arrays, one at the ordinary base and one
translated by the other gap. For III use only the unshifted
array of each mask. Write $n=[D(2b+2)]^p$ for the size of an
array and $n_0=(2bD)^p$ for the size of its central grid
$1\le v_q\le2b$. The ordinary base is sampled uniformly in
$[2.557X,2.558X]$.

At each position use the complete unit edge $U$, the finite
unit edge $A$, the omission $W=A/U$, and the unnormalized
remote sum $B=NM$. Use the stationary limit under ordinary
advances, with $B$ compactified as $B/(1+|B|)$. In this limit
$A,U,W$ square at each advance. Condition on all the raw
omission units $O$ being different from one. This event has
fixed positive probability in the limit. On a single array
$W$ has product Haar law, hence entropy rate $n$ in bits per
ordinary advance.

The complete edges on the four arrays determine a vector of
$n_0$ low-band units with conditional rate $n_0$ given all $O$.
This is the commutation identity and conditional Haar law of
[§§2 and 6 there](paired-intact-negative.md#6-contradiction).
In the two-array case, with common gap $G$, use the units
at the central positions with turns
$$
               \Delta_{h_1}\Delta_{h_2}\Delta_G(Y_1-Y_2),
$$
where $Y_s$ are the raw complete turns for the two masks and
$h_s$ their steps. These are determined by taking the other
step difference of each complete edge. The same conditional
Haar proof applies since the least active column in a nonzero
Fourier test is unique and isolated by more than $20J$ slots.

Thus the sum of the array bounds on $h(U\mid W)$ must be
at least $n_0$ by subadditivity, since the full omission
vector $O$ determines each $W$. Here entropy rates use the binary digits of
angles in turns, and conditioning on a vector means conditioning
on its whole trajectory. In a single array we have
$$
                   h(U\mid W)=h(A,U)-n.                       \tag{3}
$$
Indeed $W$ and $U$ recover $A$ and conversely $A,U$ recover
$W$. Products and quotients of a fixed number of units known
to $T$ bits cost only $O(1)$ further bits at that precision.
Apply the rate chain rule and use $h(W)=n$.

Fix one array, suppress the other step's indices and write
$j,v$ for the coordinates in its own direction. For each
$j<D-2$ the positions $0\le v<2b$ form a path, consisting
of two parity lines of length $b$. The line count and total
number of path positions are
$$
          R=2(D-2)[D(2b+2)]^{p-1},\qquad m_0=bR.
$$
Sliding within each line gives
$$
              B_{j,v+2}-B_{j,v}=A_{j+2,v}-A_{j+1,v}.          \tag{4}
$$
A line at infinity has a common direction. At every ordinary
time on every path there exist $i\in\{0,1\}$, a unit
$\kappa$, and at most $2b\alpha$ deleted positions such that
on the remaining positions
$$
         \Re(\kappa B_{j,v}\overline{U_{j,v+i}})
                              \ge-r|B_{j,v}|-g .              \tag{5}
$$
At infinity use the unit direction and omit $g$. Indeed a
failure of (1) gives a separating direction. Divide the
inequality by $1+|B|$ before replacing its reference by the
complete unit at cost $o(1)$. The resulting condition is
closed by compactness. The contrary assumption gives it
almost surely at all the finitely many paths and countably
many times, hence also after conditioning. The choices may
vary with the path and time. The reference choice on a path
is common to both parities.

## 2. Inverse histories in moving arcs

Take $1<\lambda<2$ and write
$$
 F_k=\max(1,\lambda^{-1}+\lambda^{-k}),\qquad
 K=\min\{k\ge1:F_k=1\},\qquad \Delta_j=F_j-F_{j+1}.
$$
For a uniform angle $u$ in turns impose arbitrary arc tests
on $2^t u$ for $0\le t<T$. Use index $k_t=1$ for a time
with no constraint. An arc of length strictly below
$1/2+2^{-k_t}$ may use index $2\le k_t\le K$. The probability
of passing is at most
$$
                  2^K(\lambda/2)^T\prod_{t<T}F_{k_t}.          \tag{6}
$$

Fix the terminal angle $2^T u$ and let $N_t$ count the
admissible histories from $t$ to that endpoint. At $k_t=1$
use $N_t\le2N_{t+1}$. Otherwise at most one of the two inverse
roots passes unless the next angle lies in a single arc of
length $<2^{1-k_t}$. Indeed the two-root locus for an arc of
length $1/2+\epsilon$ has length $2\epsilon$. Given the angle
at $t+k_t$, that shorter arc contains at most one of its
$2^{k_t-1}$ preimages at $t+1$. Consequently
$$
                    N_t\le N_{t+1}+N_{t+k_t}
                       \qquad(t+k_t\le T).
$$
Allow both roots at the last $K$ times. Backward induction
gives $N_0\le 2^K\lambda^T\prod_{t<T}F_{k_t}$ since
$F_{k_t}\ge\lambda^{-1}+\lambda^{-k_t}$ and $F_j\ge1$.
Each history has probability $2^{-T}$, proving (6).

Use slightly enlarged $r'>r$, $g'>g$ in (5), as specified
in §5 below. For finite $x=|B|>0$ with $r'+g'/x<1$ the
allowed arc has length $1/2+\arcsin(r'+g'/x)/\pi$.
At $x=0$ or $r'+g'/x\ge1$ allow everything. At infinity
use $g'/x=0$. Choose the largest permissible index $k(x)$,
using one if necessary. Then
$$
 F_{k(x)}=1+\sum_{j=1}^{K-1}\Delta_j\mathbf1_{x\le\eta_j},
 \qquad
 \eta_j=\frac{g'}{\sin(\pi/2^{j+1})-r'} .                     \tag{7}
$$
Indeed $k(x)\le j$ exactly when the arc fails the strict
cutoff for index $j+1$. Our choices have $0<\eta_j<1$.

## 3. The cost of small sums

Write $e(u)=\exp(2\pi\mathrm i u)$. Let $a$ be uniform in
turns, $c_t$ arbitrary complex numbers and $x_t=|c_t-e(2^t a)|$.
A disk of radius $0<\eta<1$ cuts out at most an arc of
length $\arcsin(\eta)/\pi$ in turns on the unit circle.
Set
$$
 H=\sum_{j=1}^{K-1}\Delta_j\frac{\arcsin\eta_j}{\pi},
                 \qquad Q=F_1-1 .
$$
For any $\gamma>1$ with
$$
                  \frac{H}{\gamma-1}
                    +\frac{Q}{2\gamma-1}<1,                  \tag{8}
$$
we have uniformly in $T$ and the $c_t$
$$
             \mathbb E_a\prod_{t<T}F_{k(x_t)}
                                \ll \gamma^T .                \tag{9}
$$

Expand (7) and mark the times where a nonconstant term was
selected. If the next mark is $s$ steps later, condition on
the angle there. Among its $2^s$ uniformly distributed preimages
the fraction in any arc is at most its length plus $2^{-s}$.
The weighted sum at the current mark is therefore at most
$H+2^{-s}Q$. Integrate out the earliest mark successively.
The last mark costs at most $H$ by uniformity. For a nonempty
set of marks with gaps $s_1,\ldots,s_l$ this bounds its
contribution by
$$
                        H\prod_{i=1}^l(H+2^{-s_i}Q).
$$
After multiplying by $\gamma^{-T}$, the initial and final
unmarked runs each give a bounded geometric sum. Each gap
summed over its possible lengths costs at most
$\sum_{s\ge1}\gamma^{-s}(H+2^{-s}Q)$, the left side of (8).
Summing over $l$ and including the empty set proves (9).

## 4. Counting joint words on one array

At each ordinary time record the reference choice and direction
for each path, the base sum for each parity line, and the
deletions. Apart from the deletions, $O(\log_2(b+2))$ bits per
line suffice to pass to the enlarged tests. To see this, inside
a disk of radius $Cb$ record the base sum on a square grid of
fixed sufficiently small mesh. Record $\kappa$ to similarly
small error. Outside this disk, including at infinity, record
just the direction of the base and treat the line as infinite.
The offsets from the base have modulus at most $2b$ by (4).
Thus a sufficiently large absolute $C$ makes both the directional
change and $g/|B|$ along such a line arbitrarily small.

Consider a joint $T$-bit cell for all $A,U$ meeting the original
tests. With these data the whole cell satisfies the enlarged
tests except possibly at the last $L_b$ times, where $L_b$ is
fixed independently of $T$. Indeed changing entries within a
cell costs at most $2\pi 2^{t-T}$ per unit at time $t$, hence
$O(b2^{t-T})$ in each finite sum reconstructed from (4).
The finite inequality divided by $1+|B|$ is uniformly Lipschitz
in the sum, direction and unit, and enlargement gains at least
$\min(r'-r,g'-g)$ in that normalization. The infinite-direction
test gains $r'-r$. These positive margins allow the indicated
fixed grids and then a sufficiently large $L_b$.

Fix a list of the recorded data. For measuring volumes of
cells give $A,U$ independent product Haar measure at time zero.
This requires no independence of the actual $A,U$. First integrate
$U$ by (6), with $A$ fixed. At each time the assignment
$v\mapsto v+i$ on a path tests distinct coordinates. Thus the
product of the factors in (6) for the $m_0$ positions before
deletions is exactly the product of (7) over the corresponding
sliding sums. This remains true as $i$ changes in time because
(6) separates the factors by time. Each of the $n-m_0$ positions
outside the test gets $(\lambda/2)F_1=1$. At a deleted site
replace its factor $F_{k(x)}$ by $F_1$, increasing the product
by at most $2$ per deletion.

Now integrate $A$ in increasing order of the tested layer $j$.
For a finite line, the reconstructed sum at $v\ge2$ at time
$t$ has the form
$$
                c_t-e(2^t a),\qquad e(a)=A_{j+1,v-2}(0).
$$
Besides the recorded data, $c_t$ only uses layer $j+2$ and
earlier positions of the same parity in layer $j+1$. Integrate
the positions in decreasing order within each line, applying
(9) to the fresh coordinate at each position. The two parities
are disjoint and the remaining higher layers' factors do not
use layer $j+1$. Infinite lines give factor one in (7). Each
initial position $v=0,1$ costs at most $F_1^T$.
Thus the joint volume for the recorded data is at most
$$
           O_{b,D}(1)(\lambda\gamma/2)^{T m_0}
                      F_1^{TR}\,2^{\alpha T m_0}.
$$
Dropping the final $L_b$ times changes only the constant.

Put $H_2(y)=-y\log_2 y-(1-y)\log_2(1-y)$. The deletion choices
cost at most $2bH_2(\alpha)$ bits per path and time by the
binomial bound. The total number of data lists is at most
$2^{T m_0H_2(\alpha)+O(TR\log_2(b+2))}$. Every cell has volume
$2^{-2nT}$. Multiplying the volume bound by the number of lists
and dividing by this cell volume bounds the number of possible
joint words. Use (3) and let $T\to\infty$ to obtain
$$
 h(U\mid W)\le n-m_0+
    m_0\big(\log_2(\lambda\gamma)+H_2(\alpha)+\alpha\big)
                          +O(R\log_2(b+2)).                  \tag{10}
$$

## 5. Numerical choices and the common exception

Use the following rational parameters and strict upper bounds.

| Test | $r'$ | $g'$ | $\lambda$ | $\gamma$ | $K$ | Upper bound on $H$ | Upper bound on (8) |
|---|---:|---:|---:|---:|---:|---:|---:|
| I | .000141 | .000141 | 1.173 | 1.01365 | 12 | .004070 | .985 |
| II | .00151 | .0000011 | 1.185 | 1.003 | 11 | .000420 | .825 |
| III | .04001 | .04001 | 1.33 | 1.0632 | 5 | .034865 | .999 |

For $q=4$ arrays in I and II and $q=2$ in III, the margins
are as follows.

| Test | Upper bound on $H_2(\alpha)+\alpha$ | Lower bound on $1/q-\log_2(\lambda\gamma)$ |
|---|---:|---:|
| I | .000191 | .000237 |
| II | .000683 | .000791 |
| III | .000101 | .000160 |

In every case the coefficient of $m_0$ in parentheses in (10)
is strictly below $1/q$. As $b,D$ grow, $m_0/n$ and $n_0/n$
tend to one, and $R\log_2(b+2)/n$ tends to zero. Choose $b,D$
large enough that the sum of the $q$ bounds in (10) is strictly
below $n_0$, then fix $c$ sufficiently small for this grid.
This contradicts the conditional Haar rate in §1.

For a common exception with the 4.16% result, also allow each
of the two masks in the four-array contradiction to fail that
result. Choose the same $b,D$ sufficiently large for all three
bounds. In the contrary sequence let the radius of the 4.16%
test tend to zero, keeping the parameters for I and II fixed.
On the two arrays of a mask failing that test use the rate
bound of [the sign count](paired-intact-negative.md#a-positive-fraction-on-the-same-path),
at most $.24959n+o(n)$ as the fixed grid sizes grow. On the
arrays of any mask failing I or II use (10). Each bound holds
in the same conditioned law, and the four rates still sum to
less than $n_0$. This rules out two distinct failing masks for
the combined assertions. Taking the path proportion and the
4.16% test radius to zero in the negation gives common positive
constants by contradiction. Test III uses the separate
two-array argument at a fixed gap.

## 6. Reproducing the numerical bounds

Run the [exact verifier](experiments/paired_intact_disk.py)
with Python 3 from the repository root.

    python3 experiments/paired_intact_disk.py

The upper bounds on $\arcsin(\eta_j)/\pi$ in millionths,
listed in increasing $j$, are

| Test | Upper bounds |
|---|---|
| I | 64, 118, 231, 459, 918, 1840, 3700, 7488, 15340, 32276, 72318 |
| II | 1, 1, 2, 4, 8, 16, 33, 76, 226, 14610 |
| III | 19103, 37251, 83062, 242277 |

For each entry $u$ check
$$
      (\sin(\pi/2^{j+1})-r')\sin(\pi u/10^6)>g'.
$$
The verifier uses $\pi>3.14159265$ and the sine polynomial
through degree 11 as a lower bound on $[0,\pi/4]$. The bound
on $\pi$ follows from the alternating series for
$4(\arctan(1/2)+\arctan(1/3))$. Substitution gives the bounds
on $H$ and (8). For logarithms reduce to $1\le x\le2$, then
use $y=(x-1)/(x+1)$ and sum $2\sum_{j\text{ odd}} y^j/j$
through degree 39. The remaining positive terms sum to at most
$2y^{41}/(41(1-y^2))$. All comparisons use rational arithmetic.
