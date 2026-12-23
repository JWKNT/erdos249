# Three congruences for the three-block second moment

Put $\theta=0.4736$ and
$$
 w_*(\rho)=
 \frac{4+(2\rho-1)(1-\rho)/\rho}
      {10-3\rho-(2\rho-1)(4-3/\rho)}.
$$
In the [three-column theorem](three.md)
and in the three-block row of the
[averaging theorem for four columns](large-sieve.md)
one may take
$$
 0<c<\sqrt{2\theta\,w_*(1-\theta)}=0.6711763498\ldots,
 \qquad m=\lfloor c\sqrt{\log_2 X}\rfloor .                    \tag{1}
$$
All endpoint and depth counts in those cases are preserved,
including uniformity in the prescribed integer pairing of the
three-column theorem. The four-block row has different slopes
and is outside this argument.

The proof estimates a second moment on average over the prime
assignments held fixed in its inner sum. Two nearby frequencies
give three small integer variables, the frequency difference
after clearing denominators and the two Fourier indices. We
detect three simultaneous congruences in these variables.
The dual sum admits a divisor estimate in one coordinate
and an ordinary large sieve in the other two.

## 1. The label problem and the prime assignments

Write $a_n=\varphi(n)/2$ for $n\ge3$, and
$$
 A_m(e)=\sum_{j=0}^{m-1}2^j a_{e-j}\pmod{2^m}.
$$
Consider either of the following lists of offsets $d_i$.

* Use $(0,a-b,2a)$ with $.045X\le a\le .055X$,
  $b=2t_0+1$, $|t_0|\le X/100$. This is the shape in
  [the three-column proof, Section 1](three.md#1-the-prime-identity-and-the-number-of-shapes).
* Use $(0,a,a+g,2a+g-2)$ with $.04X\le a\le .08X$
  and $g$ a bounded positive even gap as in
  [the bounded-pair proof](triples.md).
  Both middle offsets belong to one block.

We will prove that for all but $o(X)$ integer shapes $a$ in the
specified interval, there are at least
$$
           X\,2^{-3m^2/2-O_c(m\log m)}
$$
distinct first endpoints $e\in[1.45X,1.55X]+[0,O_c(\log m)]$
such that $A_m(e)=2^{m-1}$ and all the other labels $A_m(e+d_i)$
are zero. All estimates are uniform in $b$ or $g$ as above.

Choose $\lambda=1/\alpha$ sufficiently close to $\theta$ from
below and put $\rho=1-\lambda$, $w=\alpha c^2/2$. By (1) and
continuity we may take
$$
          0.5264<\rho<0.527,\qquad 0<w<w_*(\rho)<0.476 .
$$
Following [the CRT construction](large-sieve.md#1-the-shapes-and-the-crt),
take $J=\lceil C_0\log_2 m\rceil$ with $C_0$ a sufficiently
large fixed constant, $B_0=2^{m-J+1}$, $D_0=2B_0$.
Seek an anchor $E\equiv B_0\pmod{D_0}$. At each offset $d_i$
request
$$
    2^{m+1-\max(0,-h)}\mid\varphi(E+d_i+h)
          \quad(-m+1\le h\le J,\ d_i+h\ne0).
$$
Merge coincident requests by taking their maximum. For large $X$
only the middle pair in the second list can overlap. There are
three blocks in both cases, consisting of positions of slope
$0,1,2$ respectively as functions of $a$. The requests within
each block, relative to its first offset, are independent of $a$.
The sum of requested bit counts in each block is
$m^2/2+O_c(m\log m)$, since the merged middle pair adds at
most $O_g(m)$ bits to one block.

For a request of $l$ bits set
$q=2^{\lceil8\log_2m\rceil+l+1}$. Use an auxiliary prime
$$
  p\equiv 1+q/2\pmod q,\qquad
  q^\alpha/(\ln(q^\alpha))^2<p\le q^\alpha .
$$
By [the power-of-two case of Harman's bound](../../harman.md#1-the-prime-input-including-powers-of-two)
there are $\gg_\alpha q^{\alpha-1}/\ln q$ such primes.
Partition the pool for each $q$ into disjoint lists, one for each
request with that $q$, and trim each list to
$\lfloor q^{\alpha-1}/m^4\rfloor$ primes. This is possible since
there are $O_c(m)$ requests and $\ln q=O_c(m)$. All lists grow
since $q\ge m^8$ and $\alpha>2$. Different $q$ already give
disjoint pools by the exact valuation of $p-1$.

Call a single list a slot. In every slot choose a prime
independently and uniformly. For any subset of slots let its
exponent be the sum of $\alpha\log_X q$ over them. A subset of
exponent $x$ gives a product $X^{x+o(1)}$ and has
$X^{\rho x+o(1)}$ possible assignments. The errors are uniform
since $m\ln m=o(\ln X)$. Every product identifies its primes
and their slots uniquely. Subsets can be selected to any exponent
within the available range up to $o(1)$, since individual slot
exponents are $o(1)$. Summing over all subsets costs
$2^{O_c(m)}=X^{o(1)}$.

Let $Q_0=P,Q_1=AB,Q_2=C$ denote the three block products, each
of size $X^{w+o(1)}$. The subdivision of $Q_1$ is specified below.
For each slot impose $E+d_i+h\equiv0\pmod p$, which gives
the requested divisibility by the prime-power formula. Together
with the condition modulo $D_0$ these specify a single class
$$
 E\equiv T_0+R a\pmod Q,\qquad Q=D_0 PABC,
$$
where $R\equiv0\pmod{D_0P}$, $R\equiv-1\pmod{AB}$ and
$R\equiv-2\pmod C$. The intercept $T_0$ may vary with the
assignment and the target. It enters the second moment only
through phases of absolute value one.

## 2. The second moment

Put $v=3w-1$, $v_+=\max(v,0)$. Choose $0<u<w$ with
$v_+<\rho(w+u)$ as detailed below. Split $Q_1$ into fixed
subsets of slots with $B=X^{u+o(1)}$, $A=X^{w-u+o(1)}$.
Freeze $A,C$ and leave $P,B$ free. The counts of frozen and
free assignments are respectively
$$
    N_f=X^{\rho(2w-u)+o(1)},\qquad M=X^{\rho(w+u)+o(1)} .
$$
For a full assignment $\omega$ and a smooth function
$0\le\psi\le1$ supported in $(1.45,1.55)$ of positive integral,
put
$$
  G_\omega(a)=\frac QX
   \sum_{E\equiv T_0+Ra\bmod Q}\psi(E/X)
   =\sum_{j\in\mathbb Z}\widehat\psi(jX/Q)
          \mathrm e(jT_0/Q)\mathrm e(jRa/Q),
$$
where $\mathrm e(x)=\exp(2\pi i x)$ and the Fourier transform
uses the negative sign. The identity is the Fourier series of a
periodized smooth function. We show that for some fixed $\delta>0$
$$
 \frac1{N_f}\sum_{A,C}\sum_{a\text{ in the interval}}
   \left|\frac1M\sum_{P,B}G_\omega(a)-\widehat\psi(0)\right|^2
                      \ll X^{1-\delta}.                       \tag{2}
$$

Take $H=\lceil X^{v_++\epsilon}\rceil$ for a sufficiently
small fixed $\epsilon>0$. Since $Q=X^{3w+o(1)}$, rapid decay
allows truncation at $|j|\le H$ with error $O(X^{-100})$.
The nonconstant terms have bounded coefficients and frequencies
$$
 \xi=jR/Q=\frac{z_0}{ABC}\pmod1,\qquad
 D_0Pz_0\equiv-j\pmod{AB},\quad D_0Pz_0\equiv-2j\pmod C .
                                                               \tag{3}
$$
Majorize the shape interval by a smooth nonnegative compactly
supported function of $a/X$ equal to one there. After expanding
the square, the weighted sum over $a$ for a pair of frequencies
is $O(X)$ and is $O(X^{-100})$ if
$\|\xi-\xi'\|>X^{-1+\epsilon}$ by Poisson summation and rapid
decay. Here $\|\cdot\|$ is distance to the nearest integer. It
suffices to show that the number of ordered pairs
$$
 (A,C,P,B,P',B',j,j'),\qquad 0<|j|,|j'|\le H,
                \quad \|\xi-\xi'\|\le X^{-1+\epsilon}
$$
is $O(N_fM^2 X^{-\delta})$.

**Equal frequencies.** At fixed $A,C$ put
$g_1=(|j|,ABC)$, $j_1=j/g_1$, $g_2=(|j_1|,P)$.
In dyadic ranges $g_1\asymp G_1,g_2\asymp G_2$ there are
at most $X^{o(1)}MH/(G_1G_2)$ terms, since for each assignment
$g_1,g_2$ are divisors of $ABC,P$ respectively and
$g_1g_2\mid j$. The reduced denominator of (3) is $n=ABC/g_1$
by squarefreeness. Its primes identify their slots, so equal
frequencies give the same partition into the two slopes. Reducing
(3) at each surviving prime after cancelling $g_1$ shows that
$n\mid j_1 P'-j_1'P$ for equal frequencies. But the absolute
value of this determinant is $O(H X^{w+o(1)}/G_1)$, smaller
than $n=X^{2w+o(1)}/G_1$ since $v_+<w$. Thus $j_1/P$ is a
fixed rational number. Given $g_2$ it fixes $j_1,P$, and given
$g_1$ the product $g_1 n$ fixes the remaining slots. Each
frequency therefore has multiplicity $O(G_1G_2)$ in this
range. By Cauchy–Schwarz over the dyadic ranges, all equal
pairs cost at most $X^{o(1)}N_f M H$, as required.

**Small $w$.** For $w\le0.432$ choose $u$ just below
$\min(w,1-2w)$ so that $2w+u<1$ and $v_+<\rho(w+u)$.
Indeed for $1/3<w\le0.432$ we have
$3w-1<\rho(1-w)$, and for $w\le1/3$ the second inequality
is immediate. The least common multiple of the two displayed
denominators in (3) divides $ACBB'\le X^{2w+u+o(1)}$.
For sufficiently small $\epsilon$ there are no unequal near
pairs. This proves (2) in this range.

## 3. Parameters and divisibilities for unequal near pairs

Assume $0.432<w<w_*(\rho)<0.476$. Write $d=5w-2$ and choose
$s$ just below $\min(0.100,s_*)$, where $s_*=w+v-v/\rho$.
Set $u=v-s$ and choose $r$ just below $(\rho d+s)/(2-2\rho)$.
The inequalities we need are
$$
 \begin{gathered}
  0<d<v<w,\qquad 0<u<w,\qquad 0<s<r,\qquad r+s<w,\qquad
           v<\rho(w+u),\\
  (2\rho-1)r<(1-\rho)s,\qquad (2-2\rho)r<\rho d+s,\\
  d-\rho(1-w)<(1-\rho)(r-s).                                  \tag{4}
 \end{gathered}
$$
Indeed $s_*>0.090$ and we may take $0.090<s<0.100$,
$0.18<r<0.32$. At the limiting choice of $r$ the last
inequality reads $(10-3\rho)w-4<(2\rho-1)s$.
For $w\le0.472$ the left side is negative. For $w>0.472$
we have $s_*<0.100$, and the inequality at $s=s_*$
is exactly $w<w_*(\rho)$. Thus the parameters can be chosen
with fixed slack in all inequalities. Select a fixed subset of
the slots in $C$ giving a product $T=X^{r+o(1)}$.

For a pair with unequal near frequencies, fix the subset of
common slots $S=(B,B')$ of exponent $\sigma$, at cost $X^{o(1)}$.
Put $B=SV,B'=SV'$. Then $(V,V')=1$ and
$V,V'=X^{u-\sigma+o(1)}$. Let
$$
           s'=s+\sigma,\qquad D=d-s'.
$$
Clearing denominators in (3) gives an integer
$$
    h\equiv z_0V'-z_0'V\pmod{ASVV'C},\qquad
    0<|h|\le X^{D+\epsilon+o(1)}
$$
since $2w+u-\sigma-1=D$. By (3) we have
$$
 \begin{aligned}
   V&\mid D_0 hP+jV', & V'&\mid D_0 hP'-j'V,\\
   AS&\mid R_1=D_0 h PP'+jP'V'-j'PV,\\
   C&\mid R_2=D_0 h PP'+2(jP'V'-j'PV).
 \end{aligned}                                                \tag{5}
$$
We can assume $D\ge-2\epsilon$. Also $|h|<V,C$ by $d<v$.
Both $R_1,R_2$ are nonzero. Indeed $R_2$ is congruent to
$-D_0 h PP'$ modulo $V$. If $R_1=0$, then $R_2=-D_0 h PP'$,
so $C\mid h$, impossible. Here $D_0$ is a power of two and
$PP'$ is coprime to $VC$. Thus $AS,C/T$ can be recovered from
the other variables up to $X^{o(1)}$ choices by the divisor
bound for nonzero integers of size $X^{O(1)}$.

## 4. Dualizing the three conditions

Average over $P,P',V,V',T$, using independent uniform assignments
in the indicated slot sets. Give pairs with $(V,V')>1$ weight
zero, without changing the normalization. We claim that the average
number of $(h,j,j')$ in the above box satisfying the two
divisibilities in the first line of (5) and $T\mid R_2$ is at most
$$
     X^{D+2v-2(u-\sigma)-r+O(\epsilon)+o(1)}
            =X^{d+s'-r+O(\epsilon)+o(1)}.                       \tag{6}
$$

We may now include zeros in the box. Majorize its coordinates by
fixed multiples of $(\sin(\pi x/L)/(\pi x/L))^2$, of scales
$L=X^{D+3\epsilon},X^{v+3\epsilon},X^{v+3\epsilon}$ respectively.
The discrete Fourier sums have size $O(L)$ and vanish outside
distance $1/L$ from integers, by the Fourier series of the
periodized triangle $\sum_{k\in\mathbb Z}L(1-L|x-k|)_+$.
Detect the three conditions by additive characters with parameters
$x/V,y/V',f/T$ respectively. The scale factors divided by $VV'T$
give the bound in (6) times the average number of dual triples
$(x,y,f)$ modulo $(V,V',T)$ whose three coefficients
$$
 \begin{aligned}
 L_0&=D_0(Px/V+P'y/V'+PP'f/T),\\
 L_1&=V'(x/V+2P'f/T),\\
 L_2&=-V(y/V'+2Pf/T)
 \end{aligned}
$$
lie within the respective inverse scales of an integer. We prove
that this average is at most $X^{O(\epsilon)+o(1)}$.

When $f=0$ the last two conditions force $x=y=0$ since $V,V'$
are coprime and smaller than $X^{v+3\epsilon}$. Otherwise reduce
$f/T$ to $f_0/Z$ and fix the slots of $Z\mid T$, at cost
$X^{o(1)}$. Write $Z=X^{z+o(1)}$, $z\le r+o(1)$, and $t=z-s'$.
Multiply the signed distances to the nearest integers of
$L_0,L_1,L_2$ by $VV'Z,VZ,V'Z$ respectively to obtain integers
$b_0,b_1,b_2$. All three are units modulo $Z>1$. They satisfy
$$
 \begin{aligned}
 |b_0|&\le X^{w+t-3\epsilon+o(1)},&
 |b_1|,|b_2|&\le X^{t-3\epsilon+o(1)},\\
 V&\mid b_0-D_0P b_1,& V'&\mid b_0+D_0P'b_2,\\
 2b_0&\equiv D_0P b_1\equiv-D_0P'b_2\pmod Z .
 \end{aligned}                                                \tag{7}
$$
Here $2(u-\sigma)+z-D=w+t$ because $2v-d=w$.
The bounds imply $t\ge0$. The data $b_i$ determine the dual
triple. Indeed $b_1$ modulo $Z$ gives $f_0$, then $b_1$
modulo $V$ gives $x$, and $b_2$ modulo $V'$ gives $y$.

For fixed $P,P',Z,b_1,b_2$ satisfying
$$
                    Z\mid P b_1+P'b_2,                       \tag{8}
$$
average over $V,V'$ the number of possible $b_0$. Both expressions
on the second line of (7) are nonzero, since they are $-b_0$
modulo $Z$. Put $\beta=\max(0,D/2)$. Split
$V=V_0V_1,V'=V'_0V'_1$ using slots of exponent $\beta+o(1)$
for the products with subscript one. This is possible since
$D=d-s'<v-s'=u-\sigma$. Fix $V_0,V'_0$, necessarily coprime.
The integer $b_0$ lies in a specified class modulo $ZV_0V'_0$,
so the number of choices is at most
$$
   1+O(X^{w+t-z-2(u-\sigma)+2\beta+o(1)})
                  =1+O(X^{-D+2\beta+o(1)})=X^{O(\epsilon)+o(1)} .
$$
Now $V_1,V'_1$ are recovered up to $X^{o(1)}$ choices by divisors.
Averaging saves a factor $X^{-2\rho\beta+o(1)}$, so the bound
for this step is $X^{-\rho D+O(\epsilon)+o(1)}$. The unused slots
of $T/Z$ have no effect.

## 5. The remaining two coordinates

It remains to bound the average over $P,P',Z$ of the number
of pairs in (8) with $|b_i|\le X^t$. We allow all integers including
zero and prove an upper bound $X^{\max(0,\rho D)+o(1)}$.
By additive orthogonality, independence, and symmetry of the
interval, the exact average is
$$
   \mathbb E_Z\frac1Z\sum_{j\bmod Z}
      \left|\mathbb E_P\sum_{|b|\le X^t} \mathrm e(jPb/Z)\right|^2,
       \qquad \mathrm e(x)=\exp(2\pi i x).                             \tag{9}
$$
Set
$$
   E_*=(2-2\rho)z-(1+\rho)s'+\rho(z+s'-w)_+ .
$$
Since $r+s<w$, the positive part is at most $\sigma+o(1)$.
By (4) we have
$$
 E_*-\rho D\le(2-2\rho)r-\rho d-s-(1-\rho)\sigma+o(1)<0 .
$$
We bound (9) by $X^{\max(0,E_*)+o(1)}$.

The term $j=0$ costs $O(X^{2t-z+o(1)})$, which suffices since
$(2\rho-1)z\le(1-\rho)s'$ by (4). Group other fractions $j/Z$
by their reduced denominator $Y\mid Z$, fixing its subset of slots
at cost $X^{o(1)}$. Write $Y=X^{y+o(1)}$. Replace $1/Z$
by its uniform upper bound $X^{-z+o(1)}$ and average just over $Y$.
If $y<t/2$, the sum over $b$ is $O(Y)$ by the geometric series
since $P$ is invertible modulo $Y>1$. The exponent is then at most
$3y-z+o(1)\le z/2-3s'/2+o(1)\le E_*+o(1)$, using $z\ge s'$
and $\rho<0.53$.

For $y\ge t/2$ choose slots giving a product $P_1$ of exponent
$a_*+o(1)$, where $a_*=\min(w,2y-t)$, and write $P=P_0P_1$.
Apply Jensen to move the average over $P_0$ outside the square.
Multiplication by $P_0$ permutes the units modulo $Y$, so the
bound needed is for
$$
 \frac{X^{-z+o(1)}}{\#\{Y\}}
 \sum_Y\sum_{j\bmod Y}^{*}
       \left|\mathbb E_{P_1}\sum_{|b|\le X^t} \mathrm e(jP_1 b/Y)\right|^2.
$$
The $b=0$ term by itself costs $X^{y-z+o(1)}$. Separate it
by the squared triangle inequality. For the remaining terms group
by $n=P_1 b$, with $0<|n|\le X^{2y+o(1)}$. Each $n$ has
$X^{o(1)}$ representations by divisor counting. Hence the squared
coefficient norm is at most $X^{t-\rho a_*+o(1)}$. The fractions
are distinct with spacing at least $X^{-2y-o(1)}$. The ordinary
large sieve costs $X^{2y+o(1)}$. Indeed the Gram matrix of the
exponential rows indexed by these fractions has entries at most
the smaller of $X^{2y+o(1)}$ and the reciprocal of the distance
between the two frequencies. The absolute row sums are at most
$X^{2y+o(1)}$ by the harmonic sum and spacing, bounding the
squared operator norm. As $\#\{Y\}=X^{\rho y+o(1)}$, the resulting exponent
up to $o(1)$ is
$$
 \begin{aligned}
  -z-\rho y+2y+t-\rho a_*
    &=-z+(2-3\rho)y+(1+\rho)t+\rho(2y-t-w)_+\\
    &\le (2-2\rho)z-(1+\rho)s'+\rho(z+s'-w)_+=E_*
 \end{aligned}
$$
by $y\le z$ and $2-3\rho>0$. This proves the required bound
for (9). Together with Section 4 and $D\ge-2\epsilon$ it gives
(6).

## 6. Completing the count and recovering the labels

The assignments for $P,P',V,V',T$ cost
$2\rho(w+u-\sigma)+\rho r$ in the exponent. Apply (6) and then
recover $AS,C/T$ as in Section 3. Normalizing by $N_f M^2$
leaves exponent
$$
 \begin{aligned}
 &2\rho(w+u-\sigma)+\rho r+d+s'-r-\rho(2w-u)-2\rho(w+u)\\
 &\qquad = d-\rho(1-w)-(1-\rho)(r-s)+(1-2\rho)\sigma
 \end{aligned}
$$
up to $O(\epsilon)+o(1)$. This is negative with fixed slack
for small $\epsilon$ by (4). Thus the averaged second moment
has the polynomial saving asserted in (2).

Jensen's inequality now gives (2) with the average over all
assignments inside the square. We must still control a possible
excess valuation at the anchor. Write $E=B_0 n$, where $n$ is odd.
For each assignment $n$ is in a unit class modulo $P$, since
each anchor shift has $0<|h|<p$ for its assigned prime, and
$B_0$ is invertible modulo $P$. Apply the
[uniform valuation estimate, equation (9)](../../crt-density.md#3-uniform-control-of-the-other-prime-factors)
with $Y=X/B_0$, parameter $K=m$, and modulus $P$.
This modulus is odd and squarefree, its greatest prime factor
is $2^{O_c(m)}=P^{o(1)}$, $\log P\asymp m^2$, and
$\log Y/\log P\to1/w>2$. Hence for $C_0$ sufficiently large
only $o(X/(B_0P))$ of the $n$ in this class up to $3Y$ have
$v_2(\varphi(n))>J$. The estimate is uniform for a fixed
compact interval about $1/w$ inside $(82/55,\infty)$, and
the limiting ratio is independent of the fixed choice of $C_0$.

For each such exceptional $E$ the other two blocks specify
$a$ in one class modulo $ABC$, as $2$ is invertible modulo $C$.
Since $ABC=X^{2w+o(1)}<X$, this costs $O(X/(ABC))$ shapes.
The total normalized weight lost from $G_\omega$, summed over
shapes, is thus
$$
       O(Q/X)\cdot o(X/(B_0P))\cdot O(X/(ABC))=o(X)
$$
uniformly in the assignment. Averaging, applying (2) and
discarding exceptional anchors, all but $o(X)$ shapes retain
average normalized weight bounded below by a fixed positive
constant. For each such shape the count of assignment and anchor
pairs is at least a constant times
$$
 \frac{N_f M X}{\max Q}
   \ge \frac{X}{D_0}\prod_{\rm slots}\frac1{2m^4q}
   \ge X\,2^{-3m^2/2-O_c(m\log m)} .
$$
For fixed $a,E$ each assigned prime divides its prescribed
positive integer of size $O(X)$. The multiplicity is at most
$(O(\log X))^{O_c(m)}$, absorbed in the error.

Finally $v_2(\varphi(E))=m-J+v_2(\varphi(n))\in[m-J,m]$
by oddness. Set $j_0=m-v_2(\varphi(E))$ and $e=E+j_0$.
In the label at $e+d_i$ a term indexed by $0\le j<m$
corresponds to shift $h=j_0-j$, with $j\ge\max(0,-h)$.
Every requested term is therefore zero modulo $2^m$ after
multiplication by $2^j$ and division by two. The omitted term
at $E$ occurs only in the first label, contributing
$2^{j_0}\varphi(E)/2\equiv 2^{m-1}\pmod{2^m}$. At most $J+1$
anchors give any one $e$, proving the label count in Section 1.

Intersecting the surviving shapes with the $\gg X$ good shapes
in the respective prime arguments cited there gives
$X^2\,2^{-3m^2/2-O_c(m\log m)}$ distinct endpoint lists.
Each such list admits $\gg X/(\ln X)^3$ depths in the
three-column case, or $\gg X/(\ln X)^{k+2}$ for the fixed
tuple size $k$ of the bounded-pair proof. Their interval checks
allow the shift $0\le e-E\le J$. At each depth $K$ the label
of a column $e+d_i-K$ is its contribution to $W_K$ modulo
$2^m$ since $K\ge m$. The first label equals its own negative
and all other labels vanish, so the signed contributions sum to
the midpoint with either sign at the first column. The prime
identities give the same $F_0$ as before.

## 7. Other multipliers and shifts

The same precision holds for the [classified multipliers](multipliers.md).
After splitting into the indicated residue classes, write the two
fixed positive distinct slopes as $l,g$ in place of $1,2$. All
assigned primes eventually exceed $l,g$ and $|g-l|$. These changes
affect only the following calculations.

* Insert $l,g$ as the multipliers on the right in (3). In the
  equal-frequency count they cancel at each surviving prime.
* In (5) multiply $j,j'$ by $l$ in the first two divisibilities.
  Give the difference $jP'V'-j'PV$ multipliers $l,g$ in $R_1,R_2$.
  Then $lR_2-gR_1=(l-g)D_0hPP'$. Since $V\mid R_1$ and $C\mid R_2$,
  the inequalities $0<|h|<V,C$ still rule out zero for both.
* In Section 4 the last two coefficients become
  $V'(lx/V+gP'f/T)$ and $-V(ly/V'+gPf/T)$. In (7) replace $b_0$
  by $lb_0$ in the divisibilities by $V,V'$ and $2b_0$ by $gb_0$
  modulo $Z$. The two expressions used for divisor recovery are
  $(l-g)b_0$ modulo $Z$, so neither vanishes. The congruence (8)
  is unchanged, as are the exponent bounds.
* At a fixed anchor, the slopes remain units modulo their assigned
  primes, so there is still just one shape class modulo $ABC$.

Finally the [prescription of shift profiles](profiles.md) uses only
that the number of exceptional shapes is $o(X)$, so it too holds
throughout (1).
