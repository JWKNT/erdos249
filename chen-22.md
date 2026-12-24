# At most 22 individually strict pairs per row

We make the support bound explicit in the
[absolute error dichotomy](chen-tiny.md#1-statement). A short integer
direction preserves an exact increment equation and leaves enough
points along a line to count the real tails. The number 22 comes
from the length of the progressions in the multiplicative construction.

A [second moment estimate](chen-12.md) improves the bound to 12.

## 1. Result and counting target

Put $L=\ln X$, $a_i=\varphi(i)/2$, $P_2=0$ and
$P_i=2P_{i-1}+a_i$ for $i\ge3$. Define four linear functions on rows by
$$
 A([i])=a_i,\qquad W([i])=2a_i+a_{i+1},\qquad
 P([i])=P_{i-1},\qquad T([i])=\sum_{j\ge0}2^{-1-j}a_{i+j}.
$$
At every sufficiently large integer $X$ there is a matching of
disjoint edges $e=[n]-[v]$ in $[2.4X,2.7X]$. Each edge satisfies
the individual conclusions of the
[two-position theorem](two-unit-return.md#1-result), including
$W=0$, visible levels $m,r,m+2$ with $m>r$, and nonzero endpoint
errors. For some absolute $c_0>0$ set $D_0=c_0\sqrt L$. Sums $z$
of **eleven distinct edges** give at least
$$
     X e^{D_0} L^{-O(1)} \quad\text{different labels}\quad
       \left(A(z),\lfloor e^{D_0}T(z)/X\rfloor\right).          \tag{1}
$$
This holds even after deleting any $O(\sqrt L)$ sites.

Consequently the [tiny-error construction](chen-tiny.md) works with
**at most 22 edges, or 44 sites, per row**. For an absolute $c>0$
we can take $H=\lfloor c\sqrt L\rfloor$ disjoint rows. Every
nonempty signed subset has $W=0$, $A\ne0$, $4|T|\le 2^{-3H}$
and odd pairing at suitable depths. Either every such subset
has a strict drop greater than $H$ or every such subset has
visible endpoints. In the first alternative visibility remains
unresolved. In the second, strictness remains unresolved.

Indeed (1) replaces the count in Section 2 there. Choose
$20H\ln 2\le D_0$. One tail bin supplies $X L^{-O(1)}$ distinct
increments. The bit and bin comparisons in Section 3 there then
give a class of size $\gg 2^{4H}L^{-O(1)}\gg 2^{2H}$, enough for
the same subtraction argument with eleven edges on each side.
The parity argument applies to the entire list of at most $44H$
sites. Visibility of even one resulting row at unbounded scales
would settle irrationality.

## 2. A quantitative restriction on the smaller factor

Refine the [polylogarithmic multiplier sieve](chen-uniform.md)
for $[2.4X,2.7X]$ and coprime multipliers $c,d\le L^{O(1)}$
of opposite parity. Keep $n=cp$ with $p$ prime and $n+1=dw$.
We may insist that $w$ is prime or $w=\ell q$ with primes
$$
              X^{.09}<\ell\le X^{.47715},\qquad \ell<q,          \tag{2}
$$
and still have $\gg X/(cdL^2)$ centers. The gap from $1/2$
matters since $22(1-2\cdot .47715)>1$.

Use the notation $x,J,V$ of the linked proof with scale $2X$,
so $x=\lfloor 2X/(cd)\rfloor$ and $V(z)$ is the local product
in its equation (2). Change the small prime cutoff to $z=x^{1/11}$,
retaining $y=x^{1/3-\epsilon}$ and level $x^{1/2-\epsilon}$.
We still have $zy^3>W(2x)$ in the linear-form notation of that
proof for sufficiently small fixed $\epsilon>0$. The switched
triple calculation, including $x^{.29}\le m,n\le x^{.71}$ for
the two factors there, works unchanged with this cutoff.

From the Chen lower weight subtract one further term, the count
with complementary form $w=p_1p_2$, both primes $\ge x^{.4771}$
and $p_1\le p_2$, while $P(t)$ is prime. Use the same switching
upper sieve at $x^{1/6}$ as for the triple terms. In detail,
weight $w$ by the number of these representations and take
$m=p_1,n=p_2$ in the
[bilinear distribution proof](chen-uniform.md#2-two-distribution-estimates).
Cut boxes at the fixed lower bound. For extra boxes touching
$m=n$, sum first on $m\ll\sqrt{cx}$. At each modulus
$r\le x^{1/2-\epsilon/2}$ and unit class of $mn$, the factor
$n$ lies in one class modulo $r$ if possible, in a range of
length $O(m(\ln x)^{-J_0})$. Thus the cost over moduli is
$$
 O\left(cx(\ln x)^{1-J_0}+\sqrt{cx}\,x^{1/2-\epsilon/2}\right)
$$
including coprime main terms, sufficient for large $J_0$. In
the interior boxes both factors are prime so the character
estimates there apply directly. The same prime reciprocal
calculation gives the extra switched integral
$$
 \delta_3=\int_{.4771}^{1/2}\frac{da}{a(1-a)}
                =\ln(.5229/.4771).
$$
The boundary $p_1\asymp\sqrt{cx}$ contributes $o(1)$ to the
integral by the prime reciprocal bound. Thus surviving semiprimes
have $\ell<x^{.4771}\le X^{.47715}$ for large $X$ and $z>X^{.09}$.

Use the linear sieve functions of
[Matomäki–Shao, Lemma A.1](https://arxiv.org/pdf/1512.03213#page=30)
and write $f_*(s)=sf(s)/(2e^\gamma)$, $F_*(s)=sF(s)/(2e^\gamma)$.
Normalize the lower bound in the
[Chen calculation](chen-uniform.md#3-sieve-and-numerical-margin)
by $|J|V(z)e^\gamma/(11\ln x)$. Sending $\epsilon$ and the
sieve tolerance to zero gives the margin
$$
 4f_*(11/2)
 -\int_{1/11}^{1/3}\frac{F_*(11(1/2-a))}{a(1/2-a)}\,da
 -2\int_{1/11}^{1/3}\frac{\ln(2-3a)}{a(1-a)}\,da
 -4\delta_3>0.002 .                                            \tag{3}
$$
Each full switched integral costs 4 in this normalization since
$F_*(3)=1$ and $V(x^{1/6})/V(z)\to6/11$. The first triple
integral has coefficient $1/2$ in the subtraction and the
second tends to zero. The middle prime sum uses a smaller upper
cutoff when the sieve parameter falls below two as in the linked
calculation.

The [integer check](experiments/adjacent/returns/chen_margin.py)
scales by $10^{12}$. It bounds the first term from below by
6173277292396 and the costs from above by 4708497420187,
1095522528430 and 366656514696. It uses $f_*=0$ up to two,
$F_*=1$ up to three. Thereafter their respective derivatives are
$F_*(s-1)/(s-1)$ and $f_*(s-1)/(s-1)$. Both functions are
nondecreasing, so bounding numerator and denominator by opposite
endpoints on each mesh interval gives rigorous enclosures. The
integrals use $u=11a$, mesh $1/60000$, and the series
$\ln z=2\sum_{j\ge0}w^{2j+1}/(2j+1)$ with $w=(z-1)/(z+1)$,
bounding the tail by a geometric series. All rounding is outward.
The resulting lower bound is $0.002600829083$. Continuity permits
fixed positive sieve parameters and proves (2).

## 3. Many edges in one collection of progressions

Run the [two-position proof](two-unit-return.md#2-many-prime-and-almost-prime-blocks)
with (2). The multipliers $c\in\mathcal C,d\in2\mathcal C$
satisfy $(c,d)=1$ and $\varphi(c)=\varphi(d)=F$. We have
$Y_0=L^5$, $|\mathcal C|=N=Y_0^{5/7+o(1)}$, $F=Y_0^{1+o(1)}$.
Keep the more numerous of the prime and semiprime types before
pairing. In the prime type write $\ell=1,q=w$. The same proof
gives a matching with $X L^{-34/7+o(1)}$ or more edges.
Discard pairs with identical multipliers on both sides.
In the prime type these are diagonal. In the semiprime type
their count by the
[equal-multiplier bound](chen-collision.md#7-two-active-slots-with-the-same-multipliers)
and its equation (6) at $k=0$ is
$$
      \ll X N^2 L^{1+o(1)}/(Y_0^3 L^4)=o(XL^{-5}).
$$

Use primes on symbols for the second side. Put
$H_1=2d\ell+c\varphi(\ell)$, $H_2=2d'\ell'+c'\varphi(\ell')$,
$g=(H_1,H_2)$. The [fixed determinant](chen-collision.md#4-a-fixed-determinant)
gives $g\le L^{O(1)}$. Fix $c,d,c',d',g$ by pigeonholing and
put $\ell,\ell'$ in fixed dyadic ranges of lower endpoints
$U,U'$ respectively, taking $U=U'=1$ in the prime type.
This leaves a matching $\mathcal E$ of size $X L^{-O(1)}$.
We may delete $O(\sqrt L)$ additional sites at this point.

Set $Y=UU'$. Call a choice of $\ell,\ell'$ a line. Use only
choices supporting an edge of $\mathcal E$. By the
[progression equations](chen-collision.md#3-four-distinct-forms-and-the-step-of-the-progression)
both sites and the rescaled increment $D(e)=2A(e)/F=p-p'$
are integral affine functions of a line parameter $z$. Take
the origin at a retained point. Write
$$
 D(e)=D_*+bz,\quad b=E/g,\quad
 E=a\ell\varphi(\ell')-a'\ell'\varphi(\ell),\qquad
 a=dc',\quad a'=d'c .
$$
We have $a\ne a'$ by reducedness of the different ratios $d/c,d'/c'$.
In the semiprime case $E=(a-a')\ell\ell'-a\ell+a'\ell'$.
Thus uniformly, also at $\ell=\ell'=1$,
$$
 Y L^{-O(1)}\le |b|\le Y L^{O(1)},\quad
 |z|\le V=(X/Y)L^{C_1},\qquad Y\le X^{.9543}.                   \tag{4}
$$
Here $C_1$ is sufficiently large since $D(e)=O(X)$. Both
site slopes are $\le Y L^{O(1)}$ by the steps $cd\ell H_2/g$
and $c'd'\ell'H_1/g$. In the semiprime case $U,U'\gg X^{.09}$.

## 4. Counting the integer equation without sieving

Keep the lines of the preceding section but allow the full parameter
range $|z|\le 2V$ on each, without primality, matching or site
restrictions. Count with multiplicity in the line and parameter. We
claim that the number of ordered 22-tuples satisfying
$$
       \sum_{i=1}^{22}\sigma_i (D_{*,i}+b_i z_i)=0,
       \qquad \sigma_1=\cdots=\sigma_{11}=1,\qquad
              \sigma_{12}=\cdots=\sigma_{22}=-1
$$
is at most $X^{21}L^{O(1)}$. In this count $D_*+bz$ is just the
integral affine expression, even at parameters outside the sample.

We may fix the polylogarithmic data $c,d,c',d',g$, as well as
the dyadic ranges, at cost $L^{O(1)}$ per coordinate. Recall
$Y=UU'\le X^{.9543}$, $V=(X/Y)L^{C_1}$ and
$$
       b=E/g,\qquad E=a\ell\varphi(\ell')-a'\ell'\varphi(\ell),
       \qquad a=dc',\quad a'=d'c,\quad
       Y L^{-O(1)}\le |b|\le Y L^{O(1)}.
$$
The inactive case $\ell=\ell'=1$ with $Y=1$ is immediate if it
occurs in any coordinate. There are only $L^{O(1)}$ choices of
that line and, with all other coordinates fixed, at most one value
of its parameter. Indeed the total number of choices in each other
coordinate is $O(Y V)L^{O(1)}=XL^{O(1)}$.

In the active case both $U,U'\gg X^{.09}$. Put $h=a-a'$. We
have $h\ne0$ since otherwise $E=a(\ell'-\ell)$ contradicts the
lower bound on $|b|$. We use two multiplicity bounds.

* A given $b$ occurs $X^{o(1)}$ times at most. In fact
  $$
        (h\ell+a')(h\ell'-a)=hE-aa'
  $$
  is nonzero since both primes exceed the coefficients in absolute
  value. Use the divisor bound.
* For $q\le X^{.0456}$ any one class of $b$ modulo $q$ occurs at
  most $Y L^{O(1)}\tau(q)/q$ times. Prescribing that class prescribes
  the product above modulo $q$. There are at most $q\tau(q)$
  solutions of $xy\equiv t\pmod q$ for any $t$, by grouping $x$
  according to $(x,q)$. Each solution lifts to at most $(h,q)^2$
  pairs of classes of $\ell,\ell'$. Count integers in these classes
  using $q<\min(U,U')$.

The same two bounds would hold if only one slot were active, since
$E$ would then be a linear polynomial with nonzero coefficient of
size $L^{O(1)}$ in the active prime, by the lower bound on $|b|$.

Write $e(u)=\exp(2\pi i u)$ and $\|u\|$ for distance to the integers.
For the fixed data in one coordinate define
$$
  f(\alpha)=\frac{1}{YV}
       \sum_{\rm lines}\sum_{|z|\le 2V} e(\alpha(D_*+bz)).
$$
By geometric summation,
$$
  |f(\alpha)|\ll\frac1Y\sum_{\rm lines}
             \min\left(1,\frac1{V\|\alpha b\|}\right).
$$
Take a reduced Dirichlet approximation
$\alpha=u/q+\theta$, $q\le X^{.9544}$,
$|\theta|\le 2/(qX^{.9544})$. For every $b$ here,
$|\theta b|=o(1/q)$. For $q\ge X^{.0456}$, use the first
multiplicity bound and group the $b$ in intervals of $q$ consecutive
integers. Each interval contributes at most $O(1+q\ln(2q)/V)$
before the multiplicity. Consequently
$$
  |f(\alpha)|\le X^{o(1)}
       (q^{-1}+Y^{-1}+V^{-1}+q/(YV))\le X^{-.0456+o(1)} .
$$
Here $V\ge X^{.0457}$ and $Y\gg X^{.09}$. The 22nd power saves
more than $X^{-1}$ since $22\cdot .0456=1.0032$.

For $q<X^{.0456}$ use the second multiplicity bound. The nonzero
classes of $ub$ modulo $q$ contribute $\ll L^{O(1)}\tau(q)/V$
in total, by harmonic summation. The zero class contributes
$$
         \ll L^{O(1)}\frac{\tau(q)}q
                   \min\left(1,\frac1{X|\theta|}\right)
$$
by $V|b|\ge XL^{-O(1)}$. The 22nd power of the first bound is
$O(X^{-1})$ uniformly. For the second, the integral of the 22nd
power of the minimum over the real line is $O(1/X)$, and
$\sum_q q(\tau(q)/q)^{22}<\infty$. Summing these bounds over
the appropriate arcs gives
$$
             \int_0^1 |f(\alpha)|^{22}\,d\alpha\ll L^{O(1)}/X.
$$
Orthogonality and Hölder over the 22 coordinates prove the claim.

## 5. Slicing the integer equation and imposing a real window

For $D_0=c_0\sqrt L$ with $c_0>0$ sufficiently small, we claim
that the number of ordered tuples of 22 distinct edges from
$\mathcal E$ satisfying
$$
    \sum_i\sigma_iD(e_i)=0,\qquad
    \left|\sum_i\sigma_i T(e_i)\right|\le Xe^{-D_0}
$$
is at most $X^{21}L^{O(1)}e^{-D_0}$. We use that $\mathcal E$ is
a matching, so all 44 sites are distinct.

### A short integer direction

Fix all 22 lines. Write $V_i,Y_i$ for their respective bounds
and set $\eta=.0001$. For $0\le j_i\le V_i X^{-\eta}$ integral
the number of vectors is at least $X^{22(.0457-\eta)}$.
The integer $\sum_i\sigma_i b_i j_i$ takes $O(X^{1-\eta}L^{O(1)})$
values, by the step bounds. Subtracting two vectors gives
a nonzero integer direction $\mathbf d$ with
$$
      \sum_i\sigma_i b_i d_i=0,\qquad |d_i|\le V_i X^{-\eta}.
$$
Partition the integer solutions by cosets of $\mathbb Z\mathbf d$.
In each coset meeting the original box $|z_i|\le V_i$ the
parameters in that box give a finite interval of consecutive
integers along the direction. Partition the interval into blocks
of $M=\lfloor X^{\eta/2}\rfloor$ points, extending the last block
in the same direction to full length. This extension stays inside
$|z_i|\le 2V_i$ and preserves the integer equation. For the fixed
lines the resulting blocks are disjoint. Thus **their total
length**, summed also over the lines, is $\ll X^{21}L^{O(1)}$
by Section 4.

Use only blocks containing at least one tuple of distinct sample
edges. At that tuple all sites are distinct and in $[2.4X,2.7X]$.
The displacement of either site in coordinate $i$ throughout
the block is
$$
            \ll M |d_i| Y_i L^{O(1)}
            \ll X^{1-\eta/2}L^{O(1)}=o(X)
$$
by the site slope bounds. Hence all sites take values in $[2X,3X]$,
and as affine forms of the block parameter they are pairwise
distinct. Some sites move since $\mathbf d\ne0$ and the original
site slopes are nonzero. The constant sites contribute a fixed
translation. On the extended points we use the actual real tails
at the affine sites, with no primality tests and no requirement
that their weights $W$ still agree.

### A window for several affine forms

We give the uniform real estimate needed on such a block. Let
$N_i(t)$, $1\le i\le l\le44$, be the moving forms and
$\epsilon_i\in\{1,-1\}$ their signs. For any real $v$, there are
$$
   \ll M L^{O(1)} e^{-D_0}
$$
parameters in the block with
$|\sum_i\epsilon_i T([N_i(t)])/X-v|\le e^{-D_0}$.
We detail the extension of
[the real window on a line](chen-edges.md#2-a-real-window-on-a-prime-line)
to several forms. The purpose of the largest slope below is to
allow exact coincidences of rational roots.

Set $J=\lceil 10D_0\rceil$, $Z=e^{5D_0}$ and split the block into
$\lceil e^{3D_0}\rceil$ pieces of nearly equal size. Freeze
prefactors at a representative $t_*$ of each piece. For the
convention $T([n])=\sum_{j\ge0}2^{-j-1}a_{n+j}$, form the record
variable
$$
 R=\sum_i\epsilon_i\sum_{0\le j<J}2^{-j-2}
        \frac{N_i(t_*)+j}{X}
        \prod_{p\le Z,\ p\mid N_i(t)+j}(1-1/p).
$$
It differs from the normalized signed tail by
$O(2^{-J}+L/Z+e^{-3D_0})=o(e^{-D_0})$, using the Euler product
and the range of each affine form. In the independent model
one uses uniform independent residues of $t$ at the primes
through $Z$. Record the divisibilities of all $lJ$ slots, with
identical zeros modulo a prime recorded deterministically.

The [band comparison](chen-edges.md#21-comparison-including-the-small-prime-tests)
bounds the probability of any such record event on a piece
by its model probability plus $O(e^{-3D_0})$. Indeed above
$100J$ each prime has at most $44J$ nonempty residue classes.
On the bands $(Z^{2^{-i-1}},Z^{2^{-i}}]$ cut at $100J$, the
expected number of nonempty primes per band is $O(D_0)$.
Use the factorial moment bound on overflow and the even
Bonferroni upper bounds on the remaining no-hit requirements
through degree the least even integer above $C D_0$ per band.
For $C$ large their model errors are at most $e^{-5D_0}$
per band, relative for the no-hit requirements since their
probability is at least $e^{-O(D_0)}$. Record all residues
through $100J$. The number of expanded tests is
$\exp(O(D_0^2))$ as in the cited proof. Each specifies a single
residue class by CRT, so the total rounding error in probability
is $O(\exp(O(D_0^2)+3D_0)/M)=o(e^{-3D_0})$ for $c_0$ sufficiently
small in terms of $\eta$.

We claim that in the independent model, uniformly for
$L^{C_0}\le w=|u|\le e^{D_0}$ with $C_0$ a sufficiently large
absolute constant,
$$
                         |\mathbb E e(uR)|\ll w^{-2}.
$$
First truncate to $j<\lceil 8\ln w\rceil$, changing the phase
by $O(w^{-3})$. Orient the parameter so a form of largest
absolute slope has positive slope $N$. Among forms of slope
$N$ take the largest intercept $a_0$, using a local origin
in the block. For each strictly smaller absolute slope $m$
choose one prime divisor of $N/(N,m)$. Keep the early slots
$$
          Nt+a_0+j,\qquad 0\le j\le (\log_2 w)/4,
$$
for which $a_0+j$ avoids all these primes. There are
$\gg\ln w$ such slots by inclusion-exclusion, since at most
43 primes are used. No such slot shares its rational root
with a slot on a smaller slope in absolute value, since
coincidence requires $N/(N,m)\mid a_0+j$. Opposite signs of
slopes cannot share a root since the forms are positive on
the block. For slope $N$ itself, a shared slot has shift $j+h$
with $h>0$ the difference of the two intercepts. The positive
$h$ are distinct, so $\sum_h 2^{-h}\le1-2^{-43}$. These
shared slots are identical integer forms, including their
frozen prefactors. Grouping their contributions with the
chosen slot retains at least $2^{-43}$ of its coefficient
in absolute value, regardless of signs.

Use primes in $(w^\alpha,w^{1/2}]$ for a small fixed $\alpha>0$,
excluding primes dividing any slope or nonzero determinant
of the retained forms through $\lceil8\ln w\rceil$ shifts.
The excluded reciprocal mass is
$O((\ln w)^2 L/w^\alpha)\ll w^{-\alpha/3}$ once $C_0>10/\alpha$,
because all affine coefficients are polynomially bounded.
Each available prime gives probability $1/p$ to each distinct
rational root. There are $b_*=O(\ln w)$ roots. The reciprocal
mass is $\ln(1/(2\alpha))+o(1)$. Choose $\alpha$ small enough
that the probability of hitting fewer than any fixed number
$s$ of the chosen early roots is $O_s(w^{-4})$. This follows
by taking the union over $O_s((\ln w)^s)$ possible sets of
allowed hits and multiplying the avoidance probabilities for
the other $\gg\ln w$ roots. By the factorial moment bound
the number of occupied primes is $O_\alpha(\ln w)$ outside
probability $O(w^{-4})$.

We can now use the
[marked-prime calculation](chen-edges.md#22-fourier-decay-at-every-relevant-scale)
without any conditioning on prime forms. Mark uniformly one
hit prime at each of the first $s$ hit early roots and delete
these marks. On restoring their prime labels at distinct
unoccupied available primes, the probability ratio is a product
of $1/(p-b_*)$, apart from the marking factors determined by
the hit counts. The phase changes by a product of factors
$e(v_*/p)$, one for each root, with
$$
                      w^{3/4}/(C D_0)\le |v_*|\le Cw.
$$
Indeed the root groups are disjoint and their Euler products
are at least $\prod_{p\le Z}(1-1/p)\gg1/D_0$ even in the model.
This and the grouped coefficient bound give the lower estimate.

At dyadic scale $P$ in the band,
$P^{1/4}\le |v_*|/P\le P^{O(1/\alpha)}$ for large $X$, since
$w\ge L^{C_0}$. By
[the reciprocal prime estimate](carry-density.md#2-an-exponential-sum-over-primes)
and partial summation each restoration sum is $O(w^{-\xi})$
for some $0<\xi<\alpha/3$. Removing the excluded and occupied
primes and replacing $1/p$ by $1/(p-b_*)$ costs
$O(w^{-\alpha/3}+(\ln w)w^{-\alpha})$. Enforcing distinctness
of the restored labels by inclusion-exclusion preserves the
product bound, since a block of $j\ge2$ coincident labels costs
$O_j(w^{-\alpha(j-1)})$ absolutely. The marking factors are
at most one and stay fixed on restoration. For each list of
roots the probabilities of the records after deletion sum to
at most one. Taking $s\xi>4$ thus absorbs the
$O_s((\ln w)^s)$ lists and proves the claimed decay.

Finally a fixed multiple of the squared sinc function at
$e^{D_0}(R-v)/5$ majorizes $|R-v|\le2e^{-D_0}$ and has Fourier
transform $O(e^{-D_0})$ supported on $|u|\le e^{D_0}$. Integrate
the decay bound, using one below $L^{C_0}$. The resulting
probability is $\ll e^{-D_0}L^{O(1)}$. Transferring and summing
over pieces proves the block estimate. Summing the block lengths
from the first part of this section proves the claimed tuple bound.

## 6. Removing overlaps

Compare two ordered selections of eleven distinct edges each.
For disjoint selections a collision of the labels in (1) gives
the integer equation and real window of Section 5, at a cost of
at most $X^{21}e^{-D_0}L^{O(1)}$ tuples. Two or more common
edges leave at most $O(X^{20})$ tuples. Exactly one common
edge leaves 21 slots, and equality of increments determines one
unshared $D$ after fixing the other 20 slots. Each $D$ occurs
at most $O(Y)$ times since $b\ne0$ on each line. Hence the
cost is $O(X^{20}Y)=O(X^{20.9543})$, negligible. Cauchy–Schwarz
on the $X^{11}L^{-O(1)}$ ordered selections proves (1).
