# Forty-one signed columns with pairing one

**Update.** [Averaging the four primes](average.md) gives a positive
proportion of depths for each prescribed residue when $0<\alpha<0.04099949$.

Use the [notation and translation argument](README.md) for 42 columns.
For fixed
$$
     0<\alpha<\frac5{12(1+14/\theta)}=0.0136340\ldots,
                 \qquad \theta=0.4736,
$$
take $m=\lfloor\alpha\log_2 X\rfloor$ and $M=2^m$.
For every sufficiently large $X$ and every residue $t\bmod M$,
there are
$$
                     \gg_\alpha X/(M^{15}(\ln X)^4)
$$
depths $K\in[X,1.01X]$ admitting **41 distinct columns** with
signs $\pm1$ in $[K+3,2K+2]$ and
$$
                 F_0=1,\qquad W_K\equiv t\pmod M.
$$
As before we may restrict to a proportional subinterval where
$m=\lfloor\alpha\log_2 K\rfloor$ is constant and use that precision.
The cost of saving one column is one additional endpoint constraint.

## 1. Two triangles

For a prime $q\equiv2\bmod 9$ put $p=2q$, $U=(p-1)/3$.
Then $U$ is odd, $U+1$ even, neither divisible by three. Define
$$
 Y(q)=2[p-1]+3[p]-[p+2]-4[2U]+[2U+2].
$$
It has norm 11. The terms at $p-1=3U$ and $2U$ cancel in
$F_0$ by $\varphi(3U)=2\varphi(2U)$. The terms at
$p+2=3(U+1)$ and $2(U+1)$ cancel by equality of their totients.
Thus $F_0(Y(q))=3a_q$. For the other form write $b(n)=a_{K+n}$.
Since $W_K(n)-2W_K(n-1)\equiv b(n)\pmod M$ when $m\le K$,
$$
 W_K(Y(q))\equiv-b(p)-2b(p+1)-b(p+2)+2b(2U+1)+b(2U+2).
                                                               \tag{1}
$$
Use two such vectors at primes $q,r$.

## 2. A cost-19 identity

Take a prime $s\equiv1013\bmod21600$ and set
$$
 P=33s,\qquad A=3(P-1)/4,\qquad B=(9P+3)/16,\qquad C=(9P+19)/10 .
$$
Then $P\equiv21\bmod32$, $P\equiv3\bmod27$,
$P\equiv4\bmod25$, and all displayed positions are integers. Let
$$
 Z(s)=-2[P-1]-5[P]+3[P+1]+2[A]-[A+1]+2[B]-[B+1]+[C]-2[C-1].
$$
Its first form is $-5a_P=-100a_s$, using $\varphi(33)=20$.
Here are all the other cancellations.

* $P-1=4u$, $A=3u$ with $u$ odd and $3\nmid u$, so their
  totients are equal.
* $A+1=4v$, $B=3v$ with $v=(3P+1)/16$ even and $3\nmid v$,
  giving $\varphi(A+1)=2\varphi(B)$.
* $B+1=5w$, $C=8w$ with $w=(9P+19)/80$ odd and $5\nmid w$,
  giving equal totients.
* $P+1=10z$, $C-1=9z$ with $z=(P+1)/10$ coprime to 30,
  giving $3\varphi(P+1)=2\varphi(C-1)$.

The second form is
$$
 W_K(Z(s))\equiv b(P)+3b(P+1)-b(A+1)-b(B+1)+b(C).           \tag{2}
$$

## 3. The prime equation and legal positions

Use
$$
 s=1013+21600v,\qquad q=29+90u,\qquad
 r=33736+720000v-q .
$$
Then $q,r\equiv2\bmod9$, $3(q+r)=100s-92$, and hence
$$
              F_0(Y(q)+Y(r)+Z(s))=3a_q+3a_r-100a_s=1.
$$
Take $.935X\le q\le .936X$ and $.965X\le r\le .966X$.
The integer variables range over a convex region of area
$\gg X^2$, with fixed coefficient bounds. There are
$\gg X^2/(\ln X)^3$ prime triples by
[Green and Tao, Corollary 1.7 and (1.8)](https://arxiv.org/pdf/math/0606088#page=10).
In fact the prime forms have pairwise independent gradients
over $\mathbb Q$. At 2, 3 and 5 they are all nonzero identically
modulo the given prime. At every prime $\ell\ge7$ they exclude
at most three lines, and pairwise independence modulo $\ell$
gives local factor $1+O(1/\ell^2)$.

For large $X$, $1.881X\le P<1.884X$. The eight clusters around
$2q,4q/3,2r,4r/3,P,A,B,C$ are disjoint with
proportional gaps, all in $[1.05X,1.95X]$ even after bounded shifts.
Hence the 19 formal positions are legal and distinct throughout
$K\in[X,1.01X]$, and the 15 positions in (1)–(2) are also distinct.

## 4. Prescribing the residue and removing repetitions

Apply the filter in [Section 3 of the 42-column proof](README.md#3-a-pool-with-small-multiplicities).
Each original position determines the associated prime, so the
number of retained triples is still $\gg X^2/(\ln X)^3$.

For each such triple make $K+P$ the varying prime in the
[translation proposition](../pair_translation/modular.md).
Use the other fourteen arguments of $b$ in (1)–(2) minus $P$
as the nonzero offsets. This gives $b(P)\equiv t\bmod M$
and the other entries zero, at $\gg X/(M^{15}\ln X)$ depths
per triple. Thus there are $\gg X^3/(M^{15}(\ln X)^4)$ choices
of a triple and a depth giving the desired residue.

Keep one copy of $[C]$ and pair off the other $11+11+18$
signed copies. Use two pairs between the first two groups and
nine from each of them to the third. Fix the matching by roles.
Each pair determines two of the primes and hence all three.
By the [disjoint-pair argument](README.md#4-prescribing-the-residue-and-removing-repetitions)
at most $X^{2+o(1)}M$ choices have a poor pair. This is negligible
because $16\alpha<1$. For every surviving choice we can replace
the 20 pairs with fresh disjoint pairs preserving both labels,
avoiding all 19 original positions. With the one retained copy
this gives 41 distinct columns. Each depth accounts for $O(X^2)$
triples, proving the count.

The [finite checks](check.py) include this second construction
before the replacements.
