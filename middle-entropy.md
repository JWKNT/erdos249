# Entropy of middle bits in actual tails and local weighted sums

Use $X=2^m$ and sample $n$ uniformly from $X\le n<2X$.
Set $a_n=\varphi(n)/2$ for $n\ge3$, and let
$$
 t_n=\sum_{j\ge1}2^{-j}a_{n+j},\qquad
 W_n=\sum_{j=1}^D2^{D-j}a_{n+j}
$$
with any fixed integer $1\le D\le X$ at this scale. Write $H$ for
Shannon entropy in bits. A word $[x]_I$ records the bits of $\lfloor x\rfloor$
in positions $I\subseteq\{0,\ldots,m-1\}$, starting at the units bit.
Let $w=|I|$ and let $b$ count the runs of consecutive positions in $I$.
All logarithms below are natural unless marked otherwise.

Take any positive integer $q$, put $v=v_2(q)$, and choose either $Z_n=qt_n$ or
$Z_n=qW_n$. In the latter case require $I\subseteq[0,D-1]$.
All constants with a $v$ subscript are uniform for $v$ bounded,
in particular for all odd $q$, even when $q$ varies with $m$.
Put $L=\log m$ and $E_m=L^2\log L$ for large $m$. Then
$$
 \begin{aligned}
 H([Z_{n-1}]_I,[Z_n]_I)&\ge w-b\log_2 3-O_v(E_m),\\
 H([Z_n]_I)&\ge \tfrac12(w-b\log_2 3)-O_v(E_m).
 \end{aligned} \tag{1}
$$
In particular **every** consecutive block of $w\gg E_m$ positions
has at least $w/2-O_v(E_m)$ bits of entropy. The result for
$\lfloor T_n\rfloor$ in the notation of [the Fourier argument](carry-density.md)
takes $q=2$ and $Z_n=2t_n$. The block may be centered at any
middle binary position. No rationality assumption is used.

The pair estimate gives $(1-o(1))m$ bits, matching the input entropy,
for any union of intervals with $w=m-o(m)$. A quantitative version
below controls the mass of arbitrary sets of words. Neither assertion
gives uniformity for a single word of the tail or a single bit.

## 1. An elementary estimate for the inverse of the totient

Write $\Omega(k)$ for the number of prime factors with multiplicity.
We show that for $L\le u\le m$, apart from $O(X e^{-u})$ exceptional
integers $3\le h\le3X$, each value of $\varphi(h)$ occurs at most
$$
 2^{C B(u)}\quad\text{times},\qquad
 B(u)=\frac{u L\log(2u)}{1+\log(u/L)} \tag{2}
$$
among the remaining integers. Constants are absolute.

First, $\sum_{p\le3X}1/p\le L+O(1)$ by
[the elementary product estimate (5)](carry-density.md#2-an-exponential-sum-over-primes).
Consequently
$$
 \sum_{h\le3X}\frac{(3/2)^{\Omega(h)}}{h}
 \le\prod_{p\le3X}(1-3/(2p))^{-1}\ll m^{3/2}
$$
by taking logarithms, since $\sum_p p^{-2}<\infty$. Put
$\rho=(1+\log(u/L))/(2L)\in(0,1)$, $z=(3/2)^\rho$.
By Hölder's inequality
$$
 \sum_{p\le3X}\frac{z^{\Omega(p-1)}}p
 \le \left(\sum_{p\le3X}\frac1p\right)^{1-\rho}
     \left(\sum_{p\le3X}\frac{(3/2)^{\Omega(p-1)}}p\right)^\rho
 \ll L m^{3\rho/2}\ll u .
$$
For the second factor bound the sum by the preceding estimate.
The last inequality uses $m^{3\rho/2}=e^{3/4}(u/L)^{3/4}$.

Let $Y(h)=\sum_{p\mid h}\Omega(p-1)$. Expanding
$\prod_{p\mid h}(1+(z^{\Omega(p-1)}-1))$ and counting multiples,
with nonnegative coefficients throughout, gives
$$
 \sum_{h\le3X} z^{Y(h)}
 \le 3X\prod_{p\le3X}\left(1+\frac{z^{\Omega(p-1)}-1}{p}\right)
 \le 3X\exp(O(u)).
$$
Thus $Y(h)\ll u/\rho$ outside $O(Xe^{-u})$ integers. Also
$\Omega(h)\ll u$ outside another such exceptional set by the
reciprocal sum for $(3/2)^{\Omega(h)}$ and $u\ge L$.
Here and below the implicit thresholds in these exceptional-set
bounds are chosen sufficiently large. The prime-power formula gives
$\Omega(\varphi(h))\le Y(h)+\Omega(h)\ll u/\rho$
on the remaining set.

Fix $y=\varphi(h)$ there, and list the distinct prime factors
$p_1<\cdots<p_s$ of $h$. Then
$$
 y=d_0\prod_{i=1}^s d_i,\qquad
 d_i=p_i-1\quad(i\ge1),\qquad d_0=h/\prod_{i=1}^s p_i .
$$
Given this ordered factorization, $h=d_0\prod_{i=1}^s(d_i+1)$ is determined.
For fixed $s\ll u$, assigning the $\Omega(y)$ labelled prime factors
of $y$ to $s+1$ slots gives at most $(s+1)^{\Omega(y)}$ possibilities,
allowing empty slots. Summing over $s$ proves (2).

## 2. Transferring the estimate to adjacent tails

The identities
$$
 2qt_{n-1}-qt_n=q a_n,\qquad
 qW_n-2qW_{n-1}=q a_{n+D}-2^D q a_n \tag{3}
$$
show why it suffices to count preimages of one totient. Write
$h=n$ in the first case and $h=n+D$ in the second. For any pair
of prescribed words $[Z_{n-1}]_I,[Z_n]_I$, there are at most $3^b$
possibilities for $[q a_h]_I$. Indeed for a run starting at position
$j$ divide (3) by $2^j$ and take floors. The unknown term from
the two fractional parts is one of $-1,0,1$ for $2x-y$ and one of
$-2,-1,0$ for $y-2x$. Reduce modulo two to the power of the run length.
The term involving $2^D$ disappears in the weighted case. For a run
starting at zero the error actually has just two possibilities for
the tail and is zero for the weighted sum.

Each $w$-bit word of $q a_h$ allows at most $2^{m-w}$ residues
of $q a_h$ modulo $2^m$. Each residue has at most $2^v$ preimages
under multiplication by $q$ modulo $2^m$. Since $a_h<2X$, this
leaves at most $2^{m-w+v+1}$ values of $a_h$, each determining
$\varphi(h)$.
Consequently, for **any** set $\mathcal P$ of pairs of words,
$$
 \Pr\big(([Z_{n-1}]_I,[Z_n]_I)\in\mathcal P\big)
 \ll_v e^{-u}+3^b |\mathcal P|\,2^{C B(u)-w}
 \qquad(L\le u\le m). \tag{4}
$$
The exceptional points in this bound do not depend on the words.
Outside them each pair accounts for at most the second term with
$|\mathcal P|=1$. This holds uniformly in $D$.

For any dictionary $\mathcal A$ of single words the event that both
words belong to it has probability at least
$2\Pr([Z_n]_I\in\mathcal A)-1-1/X$ by shifting the interval once.
Thus
$$
 \Pr([Z_n]_I\in\mathcal A)
 \le \tfrac12+O_v\left(e^{-u}+3^b|\mathcal A|^2 2^{C B(u)-w}\right).
 \tag{5}
$$
For example let $w\ge m^\epsilon$ with fixed $0<\epsilon<1$,
$b=o(w)$ and $|\mathcal A|\le 2^{(1/2-\epsilon)w}$.
Taking $u=c_\epsilon w/L$ for a sufficiently small fixed
$c_\epsilon>0$ gives an error $O_v(\exp(-c'_\epsilon w/L))$,
since $\log u\asymp_\epsilon L$. The same upper bound on the error
applies to the probability in (4) for this Cartesian square.
In particular any set of words covering a majority by a fixed margin
needs at least $2^{w/2-o(w)}$ words when $E_m=o(w)$ and $b=o(w)$,
by taking $u=3L$.

To prove (1), condition on being outside the exceptional set at
$u=3L$. The maximum conditional probability of a pair is at most
$O_v(3^b 2^{C B(3L)-w})$. Its negative binary logarithm bounds
the conditional entropy below. Removing the conditioning loses
at most $O(m e^{-3L})$ in the lower bound, by concavity of entropy.
Since $B(3L)=O(E_m)$, this proves the pair estimate. Subadditivity
proves the individual estimate, as shifting the interval by one
changes the entropy by $O(m/X)$ at most. For the latter statement
couple the two uniform samplings to agree except with probability
$1/X$, and condition on that event.

## 3. Most starting positions of a word

Most starting positions permit a smaller additive error
when the window is short. More precisely, for each $1\le w\le m$, among
the windows $I=[j,j+w)$ in $[0,m)$, all but
$O_v(w E_m/\tau)$ satisfy
$$
 H([Z_n]_I)\ge\tfrac12(w-\log_2 3-\tau)-O(m/X) \tag{6}
$$
for any $\tau>0$. In the weighted case consider only windows inside
$[0,D)$. To see this, apply (2) at $u=3L$ to $q a_h$ itself,
without any subtraction. Its $m$ bottom bits have entropy at least
$m-O_v(E_m)$, since each residue of $q a_h$ allows at most $2^{v+1}$ values of $a_h$.
By subadditivity, the sum of the deficiencies
$w-H([q a_h]_I)$ over disjoint windows is $O_v(E_m)$.
Partition all windows by starting position modulo $w$ into $w$
such collections. At every window with deficiency at most $\tau$,
the at most three possibilities in (3) give (6).

## 4. Sampling on a union of intervals

One may also sample $n$ uniformly from a union of $J$ disjoint
integer intervals inside $[X,2X)$ containing $M=\lambda X$ points
in total. Then (4) holds after dividing the right side by $\lambda$.
In this sampling,
$$
 2 H([Z_n]_I)\ge
 w-b\log_2 3+\log_2\lambda
 -O_v\big(B(u)+m e^{-u}/\lambda + m J/M\big). \tag{7}
$$
Indeed the same maximum probability bound outside the exceptional
set loses a factor $1/\lambda$ before conditioning. If the exceptional
proportion exceeds $1/2$, the bound is trivial after adjusting the
constant in the error. Otherwise conditioning costs at most a factor
two more, and removing the conditioning costs $O(m e^{-u}/\lambda)$
in entropy. For the individual estimate the two samplings shifted by
one can be coupled with disagreement probability $p\le J/M$. This
costs at most $p w$ plus the entropy of the disagreement indicator
by the entropy chain rule, hence $O(m J/M)$ since $1/M\le J/M$
and $\log M=O(m)$. In particular the original estimates in (1)
still hold for a single interval of length at least $X/m^A$ with
any fixed $A$, using $u=(A+3)L$ and allowing constants to depend
on $A$.

## 5. What the estimates do not distinguish

The same estimates hold on replacing $qt_n$ by
$qt_n+c2^n$ with any fixed real $c$, even one chosen separately
at each scale. Indeed (3) is unchanged. For negative values the
bottom bits of the floor are read by taking its least nonnegative
residue modulo $2^m$. In particular, if
$S=\sum_{h\ge1}2^{-h}\varphi(h)$, taking $c=-q S/2$ makes the
quantity integral for every $n\ge4$, since
$t_n\equiv2^{n-1}S\bmod1$. Thus the entropy bounds are compatible
with removing the fractional part in this way.

For the [local test](experiments/local.md), $D$ is constant
on the integers in $(X,2X]$ and larger than $m$. Changing one
endpoint in our sampling has the same negligible entropy cost as
above. These estimates control the lower $m$ bit positions of the
weighted sums, where a hypothetical rational denominator would
still allow substantial variation. In particular the relation
$qW_n\equiv-qt_{n+D}\bmod 2^D$ for that odd denominator part $q$ is compatible
with all these bounds. They do not control the fractional part of
$t_n$ or prove irrationality.
