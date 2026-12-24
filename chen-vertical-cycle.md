# Four odd links at every division by three

The [four-link construction](chen-four-cycle.md) and the
[prime-power descent](chen-vertical.md) can be made simultaneous.
Every vertex of the physical cycle is carried to the next scale
by a common map $z\mapsto 3z+c$. The differences of the centers
on every link scale by exactly three. The integer calculated
around the cycle can now be tested against the multiplicative
law of the increments on the links.

## 1. Statement

Use $L=\ln X$, $B=\ln L$, $a_i=\varphi(i)/2$ and
$$
 P_2=0,\qquad P_i=2P_{i-1}+a_i,\qquad
 T_i=\sum_{k\ge0}2^{-k-1}a_{i+k}.
$$
Fix the parameters of [the descent](chen-vertical.md#1-an-array-of-visible-drops).
For any $1\le A\le\tau B^2/\ln B$ write
$$
 q_i=3^{A-i},\qquad X_i=X/q_i\qquad(0\le i\le A).
$$
At every sufficiently large integer scale $X$ we can construct
two physical positions $u_i,v_i$ and at least $X^\rho$ other
positions $p_{i,k}$ at **each** row $i$, for an absolute
$\rho>0$. Here and below the constants in the factor ranges
are fixed. All these positions are in $[1.46X_i,1.48X_i]$.
Each row has the following properties.

* Each $p_{i,k}$ is a prime $3\bmod 4$, and $a_{u_i},a_{v_i}$
  are even. Each path $u_i,p_{i,k},v_i$ uses two comparisons
  with unit signs and odd pairing. Two different paths, one
  traversed backwards, give a four-link cycle.
* For fixed $i<A$ one integer $c_i$ takes **all** the positions
  to row $i+1$ by $z\mapsto 3z+c_i$, preserving their labels.
  For each link there is one original pair $n>v$ with
  $2a_n+a_{n+1}=2a_v+a_{v+1}$ and $a_n\ne a_v$.
  The centers over the two positions of this link at row $i$
  are $(n+1)/q_i,(v+1)/q_i$, with the larger center over the
  larger position. The depths can depend on the link.
* Row $A$ is the middle step of the exact two-position return.
  One step earlier, on those same positions, its centers are
  $n,v$. The levels are $m,r,m+2$ with $r<m$. At every
  $i<A$ there is a visible drop to $r+\mathbf1_{i>0}$
  followed by $\gg B$ one-bit increases. The original
  centers of all links are disjoint. These assertions concern
  each link at its own depth.
* Write $\Delta_i$ for the oriented difference of the two
  half-totients at the centers on a link in row $i$. Then
  $$
        \Delta_i=\lambda_i\Delta_{i-1},\qquad
        \lambda_1=2,\quad \lambda_i=3\quad(2\le i\le A).       \tag{1}
  $$
  The signs can be chosen consistently around the whole cycle.

Section 3 defines an integer $C_i$ for a cycle at each row.
One nonzero value of
$$
                        C_i-\lambda_i C_{i-1}                  \tag{2}
$$
at unbounded scales would prove irrationality of
$S=\sum_{n\ge1}2^{-n}\varphi(n)$. Conversely irrationality
forces exponentially large values on the runs of scales
in Section 4. This is a criterion. We do not know whether
the integers in (2) are nonzero at unbounded scales.

## 2. Keeping the same four links

Let $W=X^{1-o(1)}$ with $W=o(X)$ be an interval length at
least twice the length in
[the localized descent](chen-vertical.md#6-locating-the-top-pair).
Use two original matchings with $n+1,v+1$ in the respective
intervals
$$
            [a,a+W],\qquad [a+16W,a+17W]                      \tag{3}
$$
where $a=2.5X+O(W)$ is an integer. One can use a subinterval
of the guaranteed length in each. Call these the early and
late matchings. Use the
[extra residue and rounding tags](chen-vertical-pair.md#2-simultaneous-rounding-and-a-test-on-a-single-row)
on both. In particular every gap divided by $3^A$ is a
multiple of $\lfloor\sqrt B\rfloor!$. We can prescribe any
$cB/\ln B$ rows for rounding, for sufficiently small fixed $c$.
The same binning works for row $A$ using $T_{n+1}$, whether
or not we also use $T_n$. Here we only need the distance to
an even integer, allowing zero.

Both matchings supply at least $X^{1/2+\delta}$ different
gaps for some fixed $\delta>0$. Indeed apply the
[fixed-gap bound](chen-gap-fiber.md#2-fixing-just-one-of-the-two-smaller-primes).
The only repeated prime in its two multipliers $c,u$ on
either side is three in $u$, with exponent **exactly** $A$.
The linear formulas (2)–(4) there use only the coprimalities
with the remaining primes. The use of squarefreeness to recover
$c,u$ from $\varphi(c)u/(c\varphi(u))$ is still valid after
recovering their prime supports, since the sole repeated exponent
is known. Absorb $3^A=X^{o(1)}$ into the bound for $u$ by
slightly increasing the first small exponent within the stated
hierarchy. This gives the claimed count by the $X^{1-o(1)}$
size of each disjoint matching, decreasing $\delta$ if necessary.

Choose disjoint sets of early gaps $h$ and late gaps $g$, both
of size $\gg X^{1/2+\delta}$, retaining one pair per gap.
This is possible by choosing half the smaller size on the first
side, then excluding those choices on the second side.
For each $(h,g)$ and independently at each $i$ choose a prime
$p_i\equiv3\bmod4$ in $[1.465X_i,1.475X_i]$ so that
$$
             u_i=p_i+g/q_i,\qquad v_i=p_i+h/q_i
$$
both have even half-totient. There are $\gg X_i/L$ choices by
the [translated-prime sieve](pair-split.md#4-obtaining-the-odd-pairing)
and the union bound over two nonzero shifts. All positions are
in the required interval since $g,h\le W$.

Send each such choice to the record
$$
                      (g-h,u_0,\ldots,u_A).
$$
This also determines every $v_i$. There are
$O(X)\prod_i O(X_i)$ possible records and
$\gg X^{1+2\delta}\prod_i(c'X_i/L)$ inputs for some $c'>0$.
Since $(A+1)\ln L=o(\ln X)$, one record has at least
$X^{2\delta-o(1)}$ preimages. In a fixed record the value
of $g$ determines $h$ and all the primes. Distinct preimages
therefore have distinct $g$, distinct $h$ and different primes
at **every** row. Their original matched pairs are disjoint.
Also $u_{i+1}-3u_i=v_{i+1}-3v_i=p_{i+1,k}-3p_{i,k}$ for every
preimage $k$, proving the common affine rule.

Put the larger center over the larger position. This determines
the depths $K$ by center = position $+K+1$. They lie between
$1.01X_i$ and $1.05X_i$ eventually, so the positions are legal
throughout the span of the depths with room for $O(B)$ extra
steps. The visibility and (1) now follow from the descent.

## 3. Computing two integers

Orient the cycle $u_i,p_{i,k},v_i,p_{i,k'},u_i$. Suppress the
row subscript temporarily and denote the depth on a link
$e=(x,y)$ by $K_e$. Write
$$
 U_e(t)=T_{y+t+1}-T_{x+t+1},\qquad
 d_e(t)=a_{y+t+1}-a_{x+t+1},\qquad K^+=\max_e K_e .
$$
Let $J_e$ be the nearest integer to $U_e(K_e)$ computed
with $\lceil2\log_2 X\rceil$ terms per tail, resolving ties
toward the smaller integer. We have
$|\epsilon_e|=|U_e(K_e)-J_e|\le 1/2+O(1/X)<1$.
Use the [cycle integer](chen-four-cycle.md#3-the-defect-and-the-approximation)
$$
 C_i=\sum_e\left(2^{K^+-K_e}J_e-
            \sum_{t=K_e}^{K^+-1}2^{K^+-1-t}d_e(t)\right)
       =-\sum_e2^{K^+-K_e}\epsilon_e.                          \tag{4}
$$
Indeed $U_e(t+1)=2U_e(t)-d_e(t)$ and the four $U_e(K^+)$
sum to zero. Thus the integer on the left uses a finite
calculation. All the depths between the two extremes are legal.

If $S$ is rational, all $U_e(K_e)$ are integers eventually,
simultaneously in every row. This follows from
$P_{j-1}+T_j=2^{j-2}(S-3/4)$ and the factorial divisor of
all the gaps, as in [the individual test](chen-vertical-pair.md#2-simultaneous-rounding-and-a-test-on-a-single-row).
The smallest center is $X^{1-o(1)}$, so the dyadic part is
harmless uniformly. The truncations then give the exact integers
and $C_i=0$ throughout. In particular (2) vanishes.

Let $W_i=W/q_i$. The two early depths differ by at most $W_i$
since their larger centers are over $v_i$. The two late ones
likewise use $u_i$, with $|u_i-v_i|\le W_i$. By (3) the late
depths exceed both early depths by at least $14W_i$, and the
full span is at most $18W_i$. Therefore
$$
             |C_i|\le4\cdot 2^{18W_i},\qquad
             |C_{i-1}|\le4\cdot 2^{6W_i}\quad(i\ge1).          \tag{5}
$$
The different lengths in (5) make a comparison between the
two rows informative even without assuming either integer zero.

## 4. A common range for the comparisons

Fix $c_0>0$ from the localized descent. For integers $Y$ large put
$$
 H=H_Y=2\left\lceil Y\exp(-c_0\ln Y/\ln\ln Y)\right\rceil,
                  \qquad b=\lceil2.5Y\rceil .
$$
Allow **any** $j\ge0$ and height $A$ with
$$
 X=3^jY,\quad j+1\le A\le\tau(\ln\ln X)^2/\ln\ln\ln X.
$$
Use (3) with $W=3^jH$, $a=3^j b$. This gives the required
interval length since $\ln X/\ln\ln X$ is increasing. Take
$i=A-j$. Thus $X_i=Y$, $W_i=H$ and $i\ge1$. At $j=0$ this
tests the uppermost division. We can also test any prescribed
lower division by increasing $j$.

**Claim.** If $S$ is irrational, at unbounded $Y$ and every
integer scale in $[Y,Y+H_Y]$ with its own parameters,
every permitted choice of $j,A$ and every cycle above has
$$
                    |C_i-\lambda_i C_{i-1}|>2^{8H}.            \tag{6}
$$
In particular for any two of the $X^\rho$ paths the test
works at that row. The claim concerns rows aligned to the
same size $Y$. It does not assert all rows of one array pass
(6) together.

Suppose (6) fails. By (5), $|C_i|\le 2^{8H+1}$ eventually.
In (4) divide by $2^{K^+-K_E}$ where $K_E$ is the maximum
of the two early depths. The two late terms after division
have sum of absolute values at most $2^{1-14H}$. Hence
$$
           \left|\sum_{e\ {\rm early}}2^{K_E-K_e}\epsilon_e\right|
                      \le 2^{1-6H}+2^{1-14H}\le2^{-5H}.
$$
At depth $K_E$ the early terms telescope through $v_i$.
Their three centers lie in $[b,b+2H]$. The identity for
$P_{j-1}+T_j$ and the integrality of all the $J_e$ therefore
give
$$
 \|m_Y2^{b-2}(S-3/4)\|\le 2^{-5H},\qquad
 m_Y=\left|2^{p_{i,k}+K_E+1-b}-2^{p_{i,k'}+K_E+1-b}\right|
                            \in[1,2^{2H}]\cap\mathbb Z .
$$
Here $\|\cdot\|$ is distance to the nearest integer.

If every sufficiently late run contained some failure, consecutive
failing scales $Y<Y'$ would satisfy $Y'\le Y+1+H_{Y+1}$.
Then $H'=H_{Y'}\sim H$, by the bounded derivative of
$z-c_0 z/\ln z$ at large $z$, and $0\le b'-b\le 2.6H$.
The approximants given by the nearest integers have denominators
$m_Y2^{b-2}$ and $m_{Y'}2^{b'-2}$. Multiplying the sum of
their errors by $m_Ym_{Y'}2^{b'-2}$ gives at most
$$
                2^{2H'+2.6H-5H}+2^{2H-5H'}=o(1).
$$
Distinct approximants would have separation at least the
reciprocal of that multiplier. They must therefore agree
eventually, giving one rational limit $S-3/4$. This proves
the claim and the criterion.

## 5. A cycle on three rows

At $X=402653184$ take $A=2$ and the following four original
pairs, listed around the cycle starting at $p_{i,k}$.
The last column gives the levels at the original return.

| Link | $n$ | $v$ | $n-v$ | Levels |
|:---|---:|---:|---:|:---|
| Early | 949576409 | 947269097 | 2307312 | 4, 2, 6 |
| Early | 946301363 | 945952091 | 349272 | 4, 3, 6 |
| Late | 1107570797 | 1106996993 | 573804 | 5, 2, 7 |
| Late | 1106837711 | 1104305867 | 2531844 | 6, 4, 8 |

The two differences of gaps both equal $1958040$. We used a
wider search region than in the asymptotic construction. These
examples check the exact arithmetic and legality, independently
of the asymptotic sieve and its rounding tags.

| Row | $p_{i,k}$ | $v_i$ | $p_{i,k'}$ | $u_i$ |
|---:|---:|---:|---:|---:|
| 0 | 65453659 | 65710027 | 65671219 | 65734975 |
| 1 | 196360639 | 197129743 | 197013319 | 197204587 |
| 2 | 589081663 | 591388975 | 591039703 | 591613507 |

The [integer check](experiments/adjacent/returns/vertical_cycle.py)
gives
$$
 \begin{aligned}
    C_1-2C_0&\equiv 9510736330975349236\equiv244\pmod{256},\\
    C_2-3C_1&\equiv14162756474037116497\equiv 81\pmod{256}.
 \end{aligned}
$$
The long integers are the residues modulo $2^{64}$. The script
computes them both by the finite sums in (4) and by the equivalent
sum of shifted prefix differences plus roundings. Terms shifted
by 64 or more bits vanish in either calculation. Bounds on the
tails certify the chosen roundings even at the shorter precision
in Section 3. Run
`python3 -B experiments/adjacent/returns/vertical_cycle.py`.
