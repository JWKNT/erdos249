# Predicting omitted prime blocks along short paths

Let $S=\sum_{n\ge1}2^{-n}\varphi(n)$,
$a_n=\varphi(n)/2$, $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$ and
$$
 C_h(p)=\sum_{j=0}^{h-1}2^{h-1-j}a_{p+j}
       =2^h s_{p-1}-s_{p+h-1}.
$$
One repeated left label predicts a difference by rounding.
Two exterior labels give predictions by addition and subtraction
alone, with a common small set of reference blocks.

For large integers $X$ put
$$
 L=\ln\ln X,\quad F=L\ln L,\quad H=\lfloor Xe^{-F/4}\rfloor,
 \quad R=\lceil4\ln X/F\rceil .
$$
Choose $1\le h\le\lceil\log_2 X\rceil$ or $2H\le h\le X$.
Use $N\gg H/\ln X$ primes $p\in[X,X+H)$, reading at most
$\log_2 X+O(\ln L)$ half-totients immediately before and as
many immediately after $[p,p+h)$. For short blocks all these
windows are disjoint. For long blocks no observation uses the
common interior $[X+H,X+h)$.

**Consequence of rationality.** From the prime list and these
exterior data compute integers $K_p$ and select at most
$X\exp(-(5/12-o(1))F)=o(N)$ reference blocks. For every other
$p$ the construction specifies at most $2R-1$ distinct reference
primes $p_1,\ldots,p_l$ with $l$ odd. Write $D(p)=C_h(p)-K_p$.
If $S$ is rational then eventually all the following integer
identities hold simultaneously
$$
             D(p)=D(p_1)-D(p_2)+\cdots+D(p_l).                 \tag{1}
$$
Even modulo two they are independent equations in the block
variables, since each has its own nonreference variable.
An odd integer $d$ with $\ln d=(1/3+o(1))F$ divides every $K_p$.
For $h=1$ this gives
$$
             p\equiv p_1-p_2+\cdots+p_l\pmod d.                \tag{2}
$$

If $S$ is irrational, at unbounded scales **every** prediction
(1) fails for any allowed long length. This is an equivalence
for the integer tests. We do not establish failure at short
lengths or a converse for the congruences (2).

## 1. The exterior labels

Take the odd part $M$ of the
[common divisor on short blocks](prime-collisions.md#1-a-common-divisor-on-a-short-block)
at scale $X$. Then $\ln M=(1+o(1))F$. Multiply its prime factors
with multiplicity in increasing order until their product $m$
first reaches $M^{2/3}$. Put $d=M/m$, $J=\lfloor\log_2 m\rfloor$.
The factors are at most $L$, so $\ln m=(2/3+o(1))F$ and $J=o(L^2)$.

At any $i$ with $M\mid a_{i+v}$ for $1\le v\le J$, use
$$
 E_i=m^{-1}\sum_{v=1}^J\lfloor m/2^v\rfloor a_{i+v},
 \qquad U_i=s_i-E_i=m^{-1}\sum_{v=0}^J b_v s_{i+v}              \tag{3}
$$
where $b_v$ are the binary digits of $m$. The last equality
follows by iteration of $s_i=2s_{i-1}-a_i$. Thus $d\mid E_i$
and $0<U_i\ll X(J+1)/m$ for the indices here.

For each prime use $i=p-1-J$ and $j=p+h-1$, requiring the
divisibility condition at both. Take
$$
 P_p=2^J E_i-\sum_{v=1}^J2^{J-v}a_{i+v},
 \qquad K_p=2^h P_p-E_j .
$$
These use only exterior terms. Then $d\mid K_p$ and
$$
                D(p)=2^{h+J}U_i-U_j.                           \tag{4}
$$
For $r=\lceil\log_2(XL^4/m)\rceil$, $s=\lceil\log_2(XL)\rceil$
take the labels
$$
 \begin{aligned}
 A(p)&=E_i+\sum_{v=0}^{r-1}2^v a_{i-v}\pmod{2^r},\\
 B(p)&=\lfloor L V_p\rfloor,\qquad
 V_p=\sum_{v=1}^s 2^{-v}a_{j+v}-E_j .
 \end{aligned}
$$
They need $J+r$ entries on the left and $s$ on the right.
Since $U_j-V_p=2^{-s}s_{j+s}=O(1/L)$, (3) gives in total
$O(XL^4/m)$ possible labels.

Under rationality let $q$ be the odd denominator part of $S$.
Then $qU_i,qU_j$ are integers and $qA(p)\equiv-qU_i\pmod{2^r}$
by the [tail identity](pair-split.md#2-when-the-equality-persists).
Equal $A$ implies equal $U_i$ since $qX(J+1)/m=o(2^r)$.
Equal $B$ implies equal $U_j$ since $1/L=o(1/q)$.

Two primes with the same left label already give the prediction
$$
 C_h(p)-C_h(p')=K_p-K_{p'}+\operatorname{round}(V_{p'}-V_p).   \tag{5}
$$
Indeed $U_{j'}-U_j$ is then an integer by (4), and
$V_{p'}-V_p$ approximates it within $O(1/L)$. There are only
$o(N)$ left labels, so pairing within each class covers all but
$o(N)$ starts. Formula (1) removes the rounding step.

## 2. Enough prime starts

The [prime number theorem on this scale](short-split.md#2-many-low-precision-pairs)
gives $\sim H/\ln X$ primes in the interval. In the short case
first select primes separated by $10\ln X$. This retains
$\gg H/\ln X$ primes by the
[two-form sieve and independent set argument](omitted-blocks.md#3-a-prediction-modulo-many-odd-primes)
since $\ln H\sim\ln X$. Now $J+r+h+s<10\ln X$ for large $X$,
so the screening and label computations for these primes read
none of the omitted entries.

The screen discards $o(H/\ln X)$ primes even counting the whole
interval. In the [prime-center estimate](prime-collisions.md#2-a-lower-tail-bound-with-a-prime-center-allowed)
replace the sampling length by $H$, keeping the cutoffs based
on $X$. The rounding error $O(X^{1/2})$ is still $o(He^{-10L})$.
At a nonzero shift of size up to $2X$ omit from the extra
divisibility weights the primes dividing the shift, keeping
the primality sieve unchanged. These weights for the odd
modulus are at most one, supported above $\exp(L^2)$, so each
moment loses at most $O(\ln X\exp(-L^2))$. This gives the same
bound for each prime factor and shift, sufficient after summing
over both screens. The remaining list has the stated size $N$.

## 3. Reference edges

Make a bipartite multigraph whose vertices are the left and
right labels, with one edge per retained prime joining its
two labels. Process edges in increasing order of prime. Keep
an edge as a reference unless its endpoints are already joined
by a path of length at most $2R-1$ using only references. When
there is such a path choose a shortest one, starting at the
left. Its length is odd. Under rationality (4) expresses every
edge value as a fixed potential on the left minus one on the
right. The alternating sum along the path therefore gives (1).
For $h=1$ reduce modulo $d$ and use $2a_p=p-1$ to get (2).

The reference graph is simple and has no cycle of length at
most $2R$, by considering the last edge of a cycle. On $V$
vertices such a graph has at most $V(1+V^{1/R})$ edges. In
fact if it has $e>0$ edges, repeatedly delete vertices of degree
less than $e/V$ until a nonempty subgraph of minimum degree
at least $e/V$ remains. If $e/V>2$, nonbacktracking paths of
length $R$ from one vertex have distinct endpoints and number
at least $(e/V-1)^R$. This proves the bound in all cases.
Here $V\ll XL^4/m$ and $V^{1/R}\le\exp((1/4+o(1))F)$,
giving the claimed reference count.

## 4. Separation for long blocks

For irrational $S$, at unbounded integer scales
$$
       \min_{1\le u<2^H}\|u2^{X-2}S\|\ge 1/(16\cdot2^H)
$$
with distance to the nearest integer. This is the
[consecutive denominator argument](adjacent-criterion.md#2-simultaneous-success-on-an-interval)
since $H$ increases by zero or one eventually.

Write $\Delta$ for the signed combination in (1) moved to
one side, or the difference for (5). Then
$u=|\Delta 2^{p-X}|$ lies between $1$ and $2^H-1$ since
the primes are distinct. From $s_{p-1}\equiv2^{p-2}S\pmod1$
and $P_p\in\mathbb Z$ we get
$$
  |2^{h+J}\Delta U_i|=2^h|\Delta(s_{p-1}-P_p)|
                 \ge 2^{h-H}/16 .
$$
For $h\ge2H$ this exceeds $|\Delta U_j|+2=O(RX+2)$.
By (4) the identity (1) fails. So does (5), whose rounding
and truncation change the two-term right difference by less
than two. This holds simultaneously for every selected test.
