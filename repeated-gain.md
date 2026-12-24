# A second gain for differences between many centers

Use the notation of [both sides](both-sides.md), including
$$
 a_n=\varphi(n)/2,\quad s_n=\sum_{j\ge1}2^{-j}a_{n+j},\quad
 D_n=s_n-s_{n-1},\quad P_n=\sum_{i=3}^n2^{n-i}a_i.
$$
At one center, $P_n$ and $P_{n+1}$ first differ at bit $m+G$.
Here we make two centers differ at the **same higher bit** in
both slots $n$ and $n+1$. Subtracting those two differences
gives another exact gain of $G$ bits.

## 1. Statement

Fix $\eta>0$, $A\ge1$, the parity of the centers and any
$x_0,x_1\in[-1/8,1/8]$, possibly depending on $X$. For sufficiently
small $c=c(\eta,A)>0$ put $L=\ln X$, $G=\lfloor c\sqrt L\rfloor$.
At every sufficiently large scale $X$ we have disjoint sets
$$
                    \mathcal A_1,\ldots,\mathcal A_{G+1}
                    \subset [X,8kX],
        \qquad |\mathcal A_j|\ge X^{1-\eta},
$$
where $k$ is an absolute constant. Every center in their union
satisfies [the two real and binary estimates (1)](both-sides.md#1-result)
at a common $G\le m\le CG$ with $C$ absolute. The union has
diameter at most $Xe^{-AG}$. There are $G$ common levels
$$
            m+G<M_1<M_2<\cdots<M_G\ll_A G.
$$

Take **any** $n\in\mathcal A_j$, $n'\in\mathcal A_l$, $j<l$,
and write $g=|n'-n|$, $\Delta P_i=P_{n'+i}-P_{n+i}$, and
similarly $\Delta s_i,\Delta a_i$. Then
$$
 \begin{aligned}
 v_2(\Delta P_{-1})&\ge M_j+G,\\
 v_2(\Delta P_0)=v_2(\Delta P_1)
   =v_2(\Delta a_0)=v_2(\Delta a_1)&=M_j-1,\\
 v_2(\Delta P_1-\Delta P_0)
   =v_2(\Delta a_0+\Delta a_1)&=M_j+G-1,                       \tag{1}\\
 \max_{i=-1,0,1}|\Delta s_i|&\le Xe^{-AG}.
 \end{aligned}
$$
Also $\Delta a_1\ne0$ and $\Delta a_0/\Delta a_1
=1-2x_0+x_1+O(e^{-3G})$.
For each $i=0,1$, write $a<b$ for the endpoints $n+i,n'+i$
in increasing order. The reduced denominator $Q$ of
$(P_b-2^g P_a)/(2^g-1)$ satisfies
$$
           Q>2^{(1/2-e^{-G})g},\qquad\operatorname{ord}_Q 2=g. \tag{2}
$$
Thus both translated pairs have full order on the same gap.
Each set contains at least $e^{G/3}$ members in one common
shorter interval of length $\exp(O_A(G^2))$.

There is a common-depth assertion for the edges between
$\mathcal A_{G+1}$ and the other $G$ sets, separately for either
slot $i=0,1$. At each of $\gg X/L$ depths one can restrict each
set to at least $X^{1-\eta}$ members so that **every** such edge
gives odd current pairing for the selected slot and for the
four-column difference at $M_j+G$. The sets may depend on the
depth. No assertion of odd pairing on all three sides of a
triangle is intended.

This comparison of the real tails is on the scale of $X$. The
upper bound divided by $2^{M_j}$ still grows, so no vanishing
normalized error follows.

## 2. Equalizing the two slopes

Use the [construction through its individual real adjustments](both-sides.md#4-tuning-the-ratios-and-preserving-the-gain).
Denote the temporarily adjusted multipliers by $d_s'$ and put
$E=k+1$. For either parity,
$$
                   v_2(h_s)=v_2(d_s')=:e_s\le k .
$$
Multiply $d_s'$ by one more private large prime in the class
$$
      \frac{(h_s-2^E)/2^{e_s}}{d_s'/2^{e_s}}
                    \pmod {2^{E+G+1-e_s}}.
$$
This is an odd class. Use distinct primes in a common dyadic
interval above all current multipliers, offsets and $e^{4G}$,
with logarithms $O_k(G)$, avoiding the remaining exceptional
conductor reserve. They exist by the same
[prime-power progression estimate](both-sides.md#2-approximating-a-real-product-with-a-bounded-cost-in-bits),
taking the modulus below the tenth root of the interval length.
Their changes to the real products are $O_k(e^{-4G})$, within
the existing errors. Use $d_s'$ for the enlarged multipliers.

We now have $h_s-d_s'\equiv2^E\bmod 2^{E+G+1}$, hence
$v_2(h_s/d_s'-1)=E-e_s$. Apply
[the final balancing step](extra-bits.md#4-equalizing-the-factors-at-the-individual-indices)
with the common $V=O_k(G)$ large enough that its last primes
$r_s$ satisfy $v_2(r_s-1)\ge E+G+1$, as well as all its other
bounds including $m_{ij}\ge G$. The new bounds are possible
since $\ln d_s'=O_k(G)$. In particular
$$
           h_s-d_s\equiv2^E\pmod {2^{E+G+1}},
              \qquad d_s=d_s'r_s.                              \tag{3}
$$
In the final progression $t=t_0+Wv$ use **exactly**
$$
                 v_2(W)=E+G+1,\qquad t_0\equiv0\bmod 2^{E+G+1}.
                                                                    \tag{4}
$$
Indeed the retained class of $t$ at two is zero modulo $2^{k+1}$,
and the $d_s$ require no higher exponent than $k$ for divisibility.
All further moduli in the construction are odd. The required
extra lift at two holds, so each form $(t+h_s)/d_s$ is odd.
For the balancing congruence the term $t/d_s'$ has valuation
at least $E-e_s+G+1$. This is precisely the precision required
to replace the last factor
$h_s/d_s'+t/d_s'-r_s$, after division by $2^{E-e_s}$,
by $(h_s/d_s'-1)/2^{E-e_s}$ modulo $2^{G+1}$. Thus
$$
      C_s(t)=\varphi(d_s)((t+h_s)/d_s-1)
               \equiv 2^V\bmod 2^{V+G+1}
$$
for all $t$ in this class. The residue $1\le t_0\le W$ obtained
after combining the odd conditions still satisfies (4).

Fix one candidate pair $s<s'$ for the moment, let
$g_0=h_{s'}-h_s$, $n=(t+h_s)/g_0$, and $m=m_{ss'}$.
For simultaneous large prime hits the consecutive half-totients
at $n,n+1$ are given by affine functions
$$
   a_{n+i}=A_i(v)=A_i(0)+B_i v\qquad(i=0,1).
$$
Here $A_i$ is obtained by using the formula in
[the multiplier calculation](extra-bits.md#5-the-extra-bits-for-every-possible-prime-pair)
with $C_s(t)$ or $C_{s'}(t)$, regardless of primality at the
formal parameter zero. In particular the valuation and ratio
computations apply there too, giving
$$
   v_2(A_i(0))=m-1,\qquad
   A_0(0)/A_1(0)\equiv -1+2^G\bmod 2^{G+1}.
$$
For the vertex $u=s$ or $s'$ corresponding to $i$,
$$
       B_i=A_i(0)\frac W{t_0+h_u-d_u}.
$$
By (3)–(4) the denominator is $2^E$ times a unit congruent
to one modulo $2^{G+1}$. Consequently
$$
     v_2(B_0)=v_2(B_1)=m+G,\qquad
     B_0/B_1\equiv-1+2^G\bmod 2^{G+1}.                         \tag{5}
$$
In the reals $B_i=(W/(2g_0)) f(d_u/g_0)>0$ by direct
differentiation. In particular $B_0/B_1=1-2x_0+x_1+O(e^{-3G})$
by the real multiplier adjustment before its final affine factor.

## 3. Length of the forced preceding block

Put $r=\binom k2$, $\alpha=A+1$, and choose
$$
 J=\lceil (10+2\alpha+6r)G\rceil,\qquad
 M=\max_{s<s'} m_{ss'}+2G+J.
$$
Here $J$ counts extra binary levels, distinct from the forward
truncation length in the [prime sample](both-sides.md#5-selecting-the-prime-hits).
Follow that proof with the longer preceding block $M$.
Specifically at every candidate pair force $2^M\mid a_{n-l}$
for $1\le l\le M$ by separate large primes
$1\bmod 2^{M+1}$ as in
[the large prime construction](gain-scale.md#4-the-large-prime-factors-and-maynards-theorem).
Take them in an interval $(e^{C'G},2e^{C'G}]$ with $C'=C'(k,A)$
large enough also to exceed the sizes required there, keeping
the conductor exclusions. The reserved edge primes ensure the
backward offsets are not vertices. Thus the prime candidates
remain units at all the new primes.

The number of new factors is $O_{k,A}(G)$, each with logarithm
$O_{k,A}(G)$, and their total reciprocal square-root cost is
$o(1)$. The extra private primes in Section 2 have the same
negligible cost. The old local products at fixed primes have not
changed. Hence the margins for the joint density persist.
The core logarithmic cost is still $O_k(G)$ and
$\ln W=O_{k,A}(G^2)$ for the full modulus. For the conductor
condition the core still avoids the residual exceptional reserve
and the backward primes avoid all the marked conductors.
All estimates in the prime sample therefore apply on decreasing
$c$ so that $W\le X^{\min(.001,\eta/4)}$ and the local frequency
parameter is admissible. As in that proof take
$x=\lceil 3k U X/W\rceil$, where $U\le g_0\le3kU$ for every
pair and $\ln U=O_k(G)$. By pigeonholing the successful pair,
there is one pair and a set $\mathcal V$ of its successful
parameters $x\le v<2x$ with
$$
       |\mathcal V|\gg e^{-3rG}x/L^k,\qquad
             X\le n(v)\le8kX,\qquad
             2^M\mid P_{n(v)-1}.                             \tag{6}
$$
The centers satisfy the real and valuation assertions of
[both sides](both-sides.md#1-result), with common $m$.
We work exclusively with this pair from now on.

Write $d_0=W/g_0$, so $n(v')-n(v)=d_0(v'-v)$.
We have $d_0x\ll_k X$. Also $20\mid d_0$ by the extra lifts
at two and five, and $d_0\ge\exp(c'G^2)$ for some $c'>0$
by the product of the backward primes, none of which divides
the gap $g_0$.

For two parameters with distinct residues modulo $2^J$ put
$j_0=v_2(v'-v)<J$ and $m'=m+G+1+j_0$. Then $m'+G\le M$.
By (5), the two $\Delta a_i$ have valuation $m'-1$ and
their sum has valuation $m'+G-1$. Since
$$
 \Delta P_0=2\Delta P_{-1}+\Delta a_0,\qquad
 \Delta P_1-\Delta P_0=2\Delta P_{-1}+\Delta a_0+\Delta a_1,
$$
(6) proves the valuation assertions of (1) at $m'$.
For both slots $i=0,1$, the label $P_{n+i}\bmod2^{m+G+J}$
is constant on each residue class of $v\bmod2^J$, by the
same formulas, and distinct between different classes.

## 4. A single bin with many binary branches

Partition the parameter interval into intervals of at most
$\lceil x e^{-\alpha G}\rceil$ integers, and bin $s_{n(v)}$ in
intervals of width $X e^{-\alpha G}$. There are
$O_k(e^{2\alpha G})$ cells. In one cell all center gaps and
the three tail differences are $O_k(X e^{-\alpha G})$, hence
at most $X e^{-AG}$. Indeed the center gaps use $d_0x\ll_k X$.
The half-totient differences in the two slots are at most half
the center gap by the real slopes of Section 2, so
$2s_{n-1}=s_n+a_n$ and $s_{n+1}=2s_n-a_{n+1}$ suffice.

In each cell discard all residue classes modulo $2^J$ containing
fewer than
$$
             N=\left\lfloor \frac{x}{2^J}
                        e^{-(3r+2\alpha+1)G}\right\rfloor
$$
of the successful parameters. The total loss
$O_k(x e^{-(3r+1)G})$ is $o(|\mathcal V|)$ by (6).
Moreover $N\ge X^{1-\eta/2}$ for large $X$.

Further partition each parameter interval into intervals of
length at most $2^J$. The refined cells, still binned by the same
tail, number $O_k(x e^{\alpha G}/2^J)$ since
$2^J=o(x e^{-\alpha G})$. Some refined cell contains
$$
          \gg 2^J e^{-(3r+\alpha)G} L^{-k}                     \tag{7}
$$
successful parameters remaining. They have distinct residues.
Use each as a representative of its residue in the original
cell. In each such residue keep $N$ members of that original
cell, including the representative.

Read the $J$ bits of the representatives' residues from the low
end. By the [binary tree bound](power-pairs.md#2-counting-labels-that-have-few-opportunities)
with $T_0=\lceil e^{3G}\rceil$, at most
$2T_0(J+1)2^{G+1}$ leaves have fewer than $G+1$ levels with
at least $T_0$ leaves in the opposite branch. This is smaller
than (7) by the choice of $J$. Fix a leaf having $G+1$ such
levels, with bit indices $0\le u_1<\cdots<u_{G+1}<J$ counting
from zero. For each level let $\mathcal B_l$ consist of $T_0$
residues from the opposite branch at $u_l$.

These pools are disjoint. If $v$ is from a residue in
$\mathcal B_j$ and $v'$ from one in $\mathcal B_l$, $j<l$,
then $v_2(v'-v)=u_j$ since $v'$ follows the fixed leaf through
that bit. Thus all cross-pool pairs satisfy (1) with
$M_j=m+G+1+u_j$. Only the order conditions remain.

## 5. Keeping every edge between the sets

For any fixed center in the original cell, mark a residue if
**any** of its retained centers fails (2) against the fixed
center at either slot. Ignore the fixed center's own residue.
At most
$$
                              O_k(L e^G)                      \tag{8}
$$
residues are marked.

Indeed apply [the fixed endpoint estimate](full-order-errors.md#2-a-fixed-endpoint-on-either-side)
on each side, with $\delta=e^{-G}$, label precision $m+G+J$
and minimum spacing $\lceil100 e^G\log_2(10kX)\rceil$.
The center spacing $d_0$ exceeds this.
The proof there only uses the tail bound $O_k(X)$, precision
smaller than the spacing, $\delta$ sufficiently small, and
$\delta$ times the spacing at least $16\log_2(10kX)$.
In particular the small-denominator product in a distance bin
$[a,(1+\delta)a]$ is at most $2^a/(10kX)^{16}$, and in the
half-order case the separations after halving exceed
$4\log_2(10kX)$. Thus each slot has at most five different
failing labels per distance bin. There are $O_k(L e^G)$ bins,
and either label determines the residue by Section 3. This
proves (8).

In every pool independently choose a uniform subset of
$S=\lceil e^{G/2}\rceil$ residues. Retain all their $N$ members
for now. Conditional on a particular residue being chosen,
a member of it has probability
$$
                  \ll_k G S L e^G/T_0
$$
of marking **any** selected residue from another pool, by (8).
Delete each such member. The expected total number deleted is
$\ll_k (G+1)SN\cdot G S L e^G/T_0=o(SN)$.
The expected number of deleted representatives is
$\ll_k (G+1)S\cdot G S L e^G/T_0=o(1)$.
Here any power of $L$ is $e^{o(G)}$.
Hence there is a choice keeping every representative and at
least $SN/2$ members in each pool. Take these sets for
$\mathcal A_j$. Every cross-set edge satisfies (2).
All representatives lie in a common interval of length
$\le d_0 2^J=\exp(O_{k,A}(G^2))$ in the center variable,
giving the shorter-interval assertion.

## 6. Odd pairing

Fix one slot $i=0$ or $1$. For an anchor $n$ in the last set
require $q=n+i-K$ prime $11\bmod 20$ with
$0.38n\le K\le0.40n$. There are $\gg_k X/L$ choices per
anchor. The diameter bound makes all positions in all
sets legal for this depth. Since there are $O_k(X)$ possible
depths, $\gg_k X/L$ depths have at least $X^{1-\eta}$ such
anchors by incidence counting, using $N\ge X^{1-\eta/2}$.

We may additionally require at least half the members of each
other set to have $a_{n'+i-K}$ even. Indeed, the
[two-position estimate](halfway.md#2-two-positions-within-42k-of-the-target)
gives at most $O_k(X(\ln L)^2/L^2)$ exceptional depths per
fixed anchor and partner. This uses the nonzero shift $n'-n$
and includes the prime-power exceptions.
By averaging over the partners, at most twice that bound fails
the half-set requirement in any one set. Summing over $G$
sets costs $o(X/L)$ per anchor, so the same incidence count
applies after imposing all these requirements.

At any of the resulting depths keep the qualifying anchors
and even partners. The other slot has even current
half-totient at **all** these centers. Indeed $20\mid d_0$,
so its current index is always $12\bmod20$ when $i=0$ and
$10\bmod20$ when $i=1$. These large indices have even
half-totient by divisibility by four or ten, respectively.
Thus the selected translated pair and the four-column
difference both have odd pairing. Since all precisions are
$O_A(G)<K$, the actual depth-$K$ columns agree with the
prefixes at every claimed bit.
