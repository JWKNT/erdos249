# Interpolation of interior differences on the original odd pair

A multiplicative determinant can handle many **local** shifts.
The large gap and the translations in the
[disjoint lists](paired-disjoint.md#1-the-statistic) are too large
to include in its entries. We pass them through the determinant as
difference operators and apply a separate Boolean cube to the
resulting single totient. This gives exact interpolation on a
growing set of arbitrary offsets, including offsets near opposite
ends of the lists.

[Section 7](#7-exact-cancellation-on-intact-weighted-blocks) gives
exact cancellation of **all** slots on intact lists of length
$(2-\epsilon)m$ in a growing number of independently prescribed
blocks, with ternary signs on disjoint trials and current sum one.
The remaining geometric tail is too large for an irrationality proof.

For the phase, the estimate rules out prediction with a power saving
in mean square by the omitted phase after **any** nontrivial deletion
with few boundaries. The exceptional mask is precisely the intact one,
up to its integral first term. The proof gives no separation for that
mask.

## 1. Statements

Keep the original strict pair and its odd pairing, the gap $G$,
$h=3H$, the lengths $L,m$, and the interval $I$ of consecutive
$t=3n-3+j$ from the [alternating sums](paired-alternating.md#1-statement).
Fix $N\le r<2N$ and $i\in\{0,1\}$, and write
$$
 R=(2r-i)h,\qquad \Delta_s f(x)=f(x+s)-f(x),\qquad
 P_b(t)=\tfrac12\Delta_G\Delta_h\Delta_R V(t+ih+b).
$$
At every input in use,
$$
 P_b(t)=-\Delta_G\Delta_h\Delta_R a(t+ih+b)\in\mathbb Z,
 \qquad a(x)=\varphi(x)/2,                                    \tag{1}
$$
since $V+\varphi$ is affine on each progression modulo $h$.
Thus both the full totient and the proper-divisor versions have the
same assertions with a sign change. For $k=L,m,\infty$,
$$
 A_k(t)=D_k(2r)-D_k(i)=\sum_{b=1}^k 2^{1-b}P_b(t),
 \qquad U(t)=A_L(t)-A_\infty(t).
$$

Let $J$ be any $d\ge1$ distinct offsets in $[0,2m]$. Assume
$$
 W=(d+1)^2\ln m=o\big(\ln(X/G)\big).                           \tag{2}
$$
In particular one may take $d\le\sqrt m/\ln m$ for the strict
pairs in Section 6. Fix any nonnegative integer $k_0$. Allow $p(t)$
to be a real polynomial of degree at most $k_0$ separately on each
residue class of any one modulus $1\le D\le X^{.9}$.

**Inverse estimate.** Write $v_t=(P_b(t))_{b\in J}$ and
$\xi\in[-1/2,1/2]^d$. Uniformly in all these choices, for any
fixed $\eta>0$,
$$
 E=\sum_{t\in I}\|\xi\cdot v_t+p(t)\|^2\le X^{1-\eta}
    \quad\Longrightarrow\quad
       |\xi|\le X^{-3/2+o(1)}\sqrt E.                           \tag{3}
$$
Here $\|\cdot\|$ is distance to the nearest integer and $|\xi|$
is the Euclidean norm. In particular, for every nonzero
$\xi\in 2^{-m}\mathbb Z^d$ in this cube the left sum is at least
$X^{1-o(1)}$.

**Exact interpolation.** Every $z\in\mathbb Z^d$ of norm at most
$X^{7/4}/2$ has a representation
$$
                z=\sum_{t\in I} y_t v_t,\qquad
                      y_t\in\{-1,0,1\}.                       \tag{4}
$$
The signs combine trials, preserving the two physical positions in each
trial. This concerns the listed offsets alone.

**Deleting intervals.** Let $w_1,\ldots,w_L\in\{0,1\}$ with at
most $d-1$ changes and at least one zero among $w_2,\ldots,w_L$.
Then
$$
 \sum_{t\in I}\left\|\sum_{b=1}^L w_b 2^{1-b} P_b(t)
                         -U(t)+p(t)\right\|^2
                              \ge X^{1-o(1)}.                   \tag{5}
$$
The same holds for any integer mask with at most $d-1$ changes and
any integer coefficient $\lambda$ in place of $-1$ on $U$, provided
at least one coefficient in (6) below is nonintegral. The mask may
keep or remove intervals of any length. In particular, even after
any allowed rotation, the modulus
of the mean first harmonic in (5) is at most $1-X^{-o(1)}$, by
allowing a further constant rotation and using
$1-\cos(2\pi x)\ge8\|x\|^2$. This is a weak loss from one.
The [different estimate for most deletions](paired-interior.md)
gives much stronger cancellation in a shorter range of offsets.

Indeed take the value at $t+1$ minus twice the value at $t$.
Modulo one the result is $p(t+1)-2p(t)$ plus
$$
     \sum_{b=2}^L 2^{2-b}(w_{b-1}-w_b)P_b(t)
            +2^{1-L}(w_L+\lambda)P_{L+1}(t).                  \tag{6}
$$
This uses $P_b(t+1)=P_{b+1}(t)$ and the integral starting term
for $A_\infty$. For the binary mask with $\lambda=-1$ the last
coefficient detects $w_L=0$. Otherwise the last transition from
zero to one after an omitted $b\ge2$ has nonintegral coefficient.
Apply (3) with the final point removed from $I$, which has no effect
on the proof, and bound the differentiated energy by ten times the
original. In the intact case all coefficients in (6) are integral.

## 2. Passing differences through the determinant

We prove an estimate for general differences. Use a fixed positive
number $a_0$ of positive shifts $s_1,\ldots,s_{a_0}$, allowing
repetition, with
$$
       W=o(\ln(X/\max s_j)),\qquad
       \mathcal D=\prod_j\Delta_{s_j}.
$$
Let $I_0$ be an interval with endpoints and length comparable to
$X$, inside a fixed compact positive range after division by $X$.
Write $f(t)=\sum_{b\in J}\xi_b a(t+b)$, and
$E_0=\sum_{t\in I_0}|\mathcal D f(t)|_*^2$, where $|\cdot|_*$
is either absolute value or distance to an integer.
For (3) use shifts $G,h,R$ and $k_0+1$ copies of $D$.
The extra differences annihilate $p$ and by the triangle inequality
give $E_0\ll_{k_0} E$ on the interval $I+ih$ shortened by
$(k_0+1)D$ at the right. Here $R\ll X^{.8+.1/\ln2+o(1)}$.

We give the details of the [multiplicative determinant](multiplicative-minors.md)
needed with the additional shifts. Put $A=m^4$, choose a prime
$3A<p_0<6A$, and adjoin $l_0=-1$ to $J$ to form $J'$. Put
$$
 b_l=p_0 A-l,\qquad k_{jl}=b_l+j,\qquad
 B=\prod_{j\in J,l\in J'}k_{jl},\quad Q=\operatorname{rad}(B).
$$
The letter $b_l$ here denotes an auxiliary translation.
Use a formal monomial $[u]=\prod_{q\mid Q} z_q^{v_q(u)}$ for
positive integers supported on the primes of $Q$. Form the matrix
$(F(k_{jl})[k_{jl}])_{j,l}$ with $F(x)=\varphi(x)/x$.
Its signed maximal minors multiplied by $B$, indexed by the
deleted column $l$, are $\sum_u c_{lu}[u]$. Each $u$ divides $B$,
$c_{lu}$ are integers and $\sum |c_{lu}|\le (d+1)! B$.
The repeated-row determinant gives for every $j\in J,v\ge1$
$$
           \sum_{l,u:\ u k_{jl}=v} c_{lu} F(k_{jl})=0.           \tag{7}
$$
Only the diagonal entries contain $p_0$, to the first power.
Thus only the diagonal product $u_*=(p_0 A)^d$ deleting $l_0$
has $v_{p_0}(u)=d$ and
$c_*=\pm B\prod_j F(k_{jj})\ne0$.

Fix the coordinate $i_0\in J$ to isolate. Define
$$
 g=b_{l_0}+i_0,\qquad T=2(B/u_*)(Q/p_0),\qquad S=T p_0 .
$$
Here $p_0\nmid gT$ and all prime divisors of $g$ divide $T$.
Take $x$ in the reduced class
$$
                 p_0 x\equiv1\pmod T,\qquad x\equiv1\pmod{p_0}.
$$
For each term set
$$
 n=2(Q/p_0)g(p_0 x-1)/T,\qquad
 M_{lu}(x)=(B/u)n+b_l,\qquad e_{lu}=Qu .
$$
In particular $M_*+i_0=g p_0 x$. At every prime of $Q$ except
$p_0$ we have $M_{lu}+j\equiv k_{jl}$ modulo that prime.
At $p_0$ this is true for every nondistinguished term.
At the distinguished term $p_0$ divides exactly $M_*+i_0$ among
the arguments, since the shifts differ by less than $p_0$ and
$p_0\nmid k_{j,l_0}$ for all $j$.

Consequently $F(k_{jl})a(QBn+Qu k_{jl})$ equals
$\varphi(e_{lu})a(M_{lu}+j)$, multiplied just at $(*,i_0)$ by
$p_0/(p_0-1)$. Multiplying by $c_{lu}$ and using (7) gives
$$
 \sum_{l,u} c_{lu}\varphi(e_{lu}) f(M_{lu}(x))
         =-C_{i_0}\xi_{i_0} a(x),\qquad
 C_{i_0}=c_*\varphi(Qu_*)\varphi(g).                            \tag{8}
$$
This holds for **every** sufficiently large $x$ in the class,
including composites, since $(x,gp_0)=1$. All the $C_{i_0}$ divide
a common nonzero integer of magnitude $\exp(O(W))$ with prime
factors at most $m^{10}$, using the product of the $\varphi(g)$
over the coordinates just once. The same bounds hold for $S$.

Apply $\prod_j\Delta_{S s_j}$ in $x$ to (8). The shifts preserve
the class, and
$$
 M_{lu}(x+Ss)-M_{lu}(x)=L_{lu}s,\qquad
 L_{lu}=(B/u)\,2(Q/p_0)g p_0^2\in[1,\exp(O(W))].
$$
On each term use
$\Delta_{L_{lu}s}=\sum_{v=0}^{L_{lu}-1}\tau_{vs}\Delta_s$,
with $\tau_z$ translation by $z$. Thus we express
$C_{i_0}\xi_{i_0}\prod_j\Delta_{Ss_j}a(x)$ as an integral
combination of values of $\mathcal D f$ of total absolute
coefficient sum $\exp(O(W))$. All arguments are injective
affine maps of $x$ separately for each term. Take $x$ in the
interval $I_1$ where $g p_0 x$ lies in the middle third of $I_0$.
Indeed
$$
 M_{lu}(x)=(u_*/u)g(p_0x-1)+b_l,\qquad u_*/u=1+o(1),
$$
uniformly, and the additional translations cost at most
$\exp(O(W))\max s_j=o(X)$ by hypothesis. Thus all arguments
are in $I_0$. This is where the gap restriction enters.

## 3. Isolating a prime after the differences

Expand $\prod_j\Delta_{Ss_j}a(x)=\sum_{v=0}^{k-1} d_v a(x+j_v)$
with distinct shifts and nonzero integer coefficients. The shifts
are multiples of $S$, with $j_0=0, |d_0|=1$ and $k\le2^{a_0}$.
They are $o(X/(g p_0))$ uniformly. We adapt the
[Boolean cube](cube.md#2-isolating-a-coordinate-by-the-cube)
to keep $x$ in its one class modulo $S$.

Let $P$ be $S$ times the product of all primes through $2^k+k+1$,
and choose a prime $q$ in $[Y,2Y]$, $Y=\exp(CW)$ with a sufficiently
large fixed $C$, so $P=o(Y)$. Avoid the prime divisors of $P$
and all nonzero differences of the $j_v$. This excludes $O(m)$
primes. For each binary vector $z\in\{0,1\}^k$ define
$$
 e_z=q+P\sum_v 2^v z_v,\qquad D_*=\prod_z e_z,\quad m_z=D_*/e_z.
$$
These multipliers are pairwise coprime and all their prime factors
exceed $k+1$. Choose $0\le B_*<D_*$ by CRT so that
$y_z=B_*-P\sum_v 2^v z_v j_v$ is divisible by $e_z$ at every vertex.
For an integer $u$ put $x_z=m_z u+y_z/e_z$. All $x_z$ agree
modulo $S$, since $e_z\equiv q$ and $y_z\equiv B_*$ there.
The common slope is a unit, so one congruence on $u$ gives the
required class at all vertices.

At vertex zero write $g_*=(m_0,B_*/q)$ and
$x_0=g_*(r_*u+c)$ with $(r_*,c)=1$. Require
$r_*u+c\equiv q\bmod q^2$. At each prime $p\mid m_0$ let $z$
be the unique vertex with $p\mid e_z$. Impose
$p\nmid x_z+j_v$ for all $v$ and $p\nmid r_*u+c$.
These forbid at most $k+1$ classes since $p\nmid m_z$.
All conditions are compatible. Consequently
$\ell=(r_*u+c)/q$ runs through a reduced class modulo
$$
             M=r_* S q\operatorname{rad}(m_0).
$$
Indeed $x_0$ is a unit at the primes of $S$, while $r_*\mid m_0$
and $\ell\equiv1\bmod q$. Restrict $m_0 u$ to the middle third
of $I_1$. Then all $x_z$ lie in $I_1$ for large $X$ because
$m_z/m_0=1+o(1)$ and
$|y_z/e_z|\le D_*+O(P\max j_v/q)=o(X/(g p_0))$.
The interval of $\ell$ has length and endpoints comparable to
$X/(g p_0 g_* q)$.

For each $v$, the product $e_z(x_z+j_v)$ is unchanged on toggling
bit $v$. The alternating sum over all vertices thus vanishes
when that product is the argument of $a$. Multiplicativity
replaces $a(e_z(x_z+j_v))$ by $\varphi(e_z)a(x_z+j_v)$
except for $(z,v)=(0,0)$, where the excess is
$a(x_0)=\varphi(g_*)(q-1)a(\ell)$. We conclude from Section 2
and the triangle inequality followed by Cauchy–Schwarz that
$$
 \sum_{\ell}\left|C_{i_0} C_* \xi_{i_0} a(\ell)\right|_*^2
          \le \exp(O(W)) E_0,\qquad C_*=\varphi(g_*)(q-1).    \tag{9}
$$
We may restrict to primes $\ell$ in the indicated interval and
class. There are $X^{1-o(1)}$ of them by
[the prime estimate (11)](cube.md#61-size-of-the-cube-and-the-prime-progressions),
also on any further reduced class of modulus $X^{o(1)}$ divisible
by $M$. To spell out the range, the proof of (11) there works for
any $V=X^{o(1)}$ bounding the modulus, the ratio of $X$ to the
interval length and the ratio of $X$ to the right endpoint. In
[Thorner–Zaman, Theorem 1.1 and (1.2)](https://arxiv.org/pdf/2108.10878v2#page=1),
the main term $\lambda h'/\varphi(q')$ for length $h'$ and
modulus $q'$ is $X^{1-o(1)}$ even with an exceptional zero, by
$1-\beta_1\gg(q')^{-1/2}$. The denominator in the relative error
exponent is $o(\ln X)$. Here $W=o(\ln X)$, so this applies.
All translations in the two
constructions are injective separately in $\ell$. The parameters
$C_*,M$ can be fixed identically for every $i_0$, as neither the
input class modulo $S$ nor the shifts $j_v$ depend on $i_0$.

## 4. Recovering the frequencies

In absolute value (9) already gives
$|\xi|\le X^{-3/2+o(1)}\sqrt {E_0}$. Now use distances to the
nearest integer and suppose $E_0\le X^{1-\eta}$ for fixed
$0<\eta<1$, decreasing $\eta$ if necessary to absorb constants.
For $\alpha=C_{i_0} C_*\xi_{i_0}$, at least $X^{1-o(1)}$
distinct integers $s=(\ell-1)/2\ll X$ have
$\|\alpha s\|\le\delta=X^{-\eta/3}$. Two differ by
$h_0\le X^{o(1)}$. Write $h_0\alpha\equiv\beta\bmod1$
with $|\beta|\le2\delta$. If $\beta\ne0$, every such $s$
satisfies $\|\beta s\|\le h_0\delta$, giving at most
$O((X|\beta|+1)(1+h_0\delta/|\beta|))$ possibilities.
Thus $|\beta|\le X^{-1-\eta/3+o(1)}$ in every case. We have
reduced fractions
$$
             \xi_j=u_j/v_j+O(X^{-1-\eta/3+o(1)}),
                  \qquad v_j\le X^{o(1)}.                     \tag{10}
$$

In (9) at $i_0=j$, take any unit residue $b\bmod 2v_j M$
refining the prescribed class modulo $M$. It must have
$2v_j\mid C_j C_* u_j (b-1)$, since otherwise (10) gives distance
at least $1/(2v_j)$ at $X^{1-o(1)}$ primes. For any prime $p\mid v_j$
choose the lift with $v_p(b-1)\le v_p(M)$, possible by CRT because
$2\mid M$. Hence $v_j\mid C_j C_* M$, and
$V_0=\operatorname{lcm}_j v_j\le X^{o(1)}$ by the common bounds
in Sections 2 and 3.

We check that each prime divisor of $V_0$ is at most $m^{20}$.
For a putative larger prime $p$, repeat Section 3 choosing $q$ so that
no $e_z$ is divisible by $p$ or by a prime $\ell\equiv1\bmod p$.
Since $e_z\le3Y$, each vertex excludes at most
$$
          O\left(1+Y(1+\ln(3Y))/p\right)
$$
integers $q$, by summing $1+Y/\ell$ over all
$\ell=1+ap\le3Y$, $a\ge1$, and including multiples of $p$.
This is $o(Y/\ln Y)$ because $\ln Y=O(m)$.
The prime number theorem allows the choice. Now $p$ divides
neither $M$ nor $C_*$, and Section 2 already excludes it from
$C_j$. The same residue argument with the fractions (10) gives
a contradiction.

If $V_0>1$, choose $p\mid V_0$ and take the least $j\in J$
with $p\nmid V_0 u_j/v_j$. In the integral linear combination
$\mathcal D\sum_b (V_0 u_b/v_b)a(t+b)$ the coefficient of
$a(t+j)$ is a unit modulo $p$ by positivity of the shifts.
There are $O(d)$ other arguments $t+j'$ after collection.
For each, take a distinct prime $q_{j'}\equiv1\bmod2p$
avoiding $j'-j$, with size $m^{O(1)}$. For instance use
[Linnik's theorem as in the cube proof](cube.md#3-removing-rational-frequencies)
on all unit refinements modulo an auxiliary prime between $m^{24}$
and $2m^{24}$, discarding the $O(md)$ prime factors of all the
differences. Prescribe a prime $t+j\equiv-1\bmod2p$ and
$t+j\equiv j-j'\bmod q_{j'}$ for each other shift.
This is a reduced class of modulus $\exp(O(d\ln m))=X^{o(1)}$.
The prime estimate gives $X^{1-o(1)}$ such $t\in I_0$.
Then $a(t+j)\equiv-1\bmod p$, while all other terms vanish
modulo $p$. The rational part in (10) gives a phase of distance
at least $1/V_0$ and the approximation error is $X^{-\eta/3+o(1)}$,
a contradiction.

Thus every $v_j=1$, and (10) has all $u_j=0$ by the fundamental
domain. There is no rounding in $E_0$. The absolute-value bound
from (9) proves (3).

## 5. Ternary interpolation

Here we take $p(t)=0$. The absolute-value estimate in Section 4
with just $G,h,R$ gives $\lambda_{\min}(\sum_t v_t v_t^{\mathsf T})
\ge X^{3-o(1)}$. For completeness, choose signs $\epsilon_t$
making $|\sum_t \epsilon_t v_t|\ll \sqrt d\,X^{3/2}$ by the
second moment. Put $w_t=\epsilon_t v_t$, $F=\sum_t w_t w_t^{\mathsf T}$,
and take independent Bernoulli variables of means
$$
       p_t=\tfrac12+w_t^{\mathsf T}F^{-1}
                      \left(z-\tfrac12\sum_s w_s\right).
$$
Then $p_t=1/2+O(X^{-1/4+o(1)})$ and the weighted sum has mean
$z$. Fourier inversion expresses the probability of that exact
integer value as the integral of
$\prod_t\mathbb E e((B_t-p_t)\xi\cdot w_t)$ over the unit cube,
where $B_t$ are the Bernoulli variables and $e(y)=\exp(2\pi i y)$.
Its modulus is at most $\exp(-cE)$ for an absolute $c>0$.
Above $E=d(\ln X)^2$ its integral is negligible compared with
$(2X^{-2})^d$. At lower energy (3) gives
$\max_t|\xi\cdot w_t|\le X^{-1/2+o(1)}$, so the logarithm of the
product is
$$
 -2\pi^2\sum_t p_t(1-p_t)(\xi\cdot w_t)^2+O(X^{-1/2+o(1)}).
$$
The real part of the integrand is positive there and at least
$1/2$ on $[-X^{-2},X^{-2}]^d$, by the trivial entry size bound.
This proves positive probability and gives (4).

## 6. Short strict gaps from the repeated-gap construction

Here are the parameter changes to the
[repeated-gap proof](chen-repeated.md#3-supply-and-collisions).
We use its local notation $B=\ln\ln X$, $S_0=\sqrt{B\ln B}$.
Set $u=w=1$, $\gamma=\alpha=\beta=.05$. Append the residue
of the center modulo
$$
             Q'=3Q_X\,2^{\lceil1.08\log_2 m\rceil}
                        =\exp((1.08+o(1))B)
$$
to the matching key, where $m$ still denotes the bit length.
Increase $\nu$ to have
$\zeta(2)\nu^2>2+u+w+(\alpha+\beta)\ln2+1.08$,
and then choose the constant $c$ of that proof. This increases
the key count by at most $Q'$ and still leaves $M/N\to\infty$
with its enlarged key bound. All upper collision counts can
ignore the new constraint. Relative to the new off-diagonal
lower bound, the first deletion costs at most
$$
      \exp((1.08+(\gamma+\alpha+\beta-2)\ln2+o(1))B)=o(1),
$$
and the second costs at most
$\exp((1.08+(\alpha+\beta)\ln2-4+o(1))B)=o(1)$.
Visibility and odd pairing are unchanged. This gives strict
pairs with $Q'\mid G$ and $G\ll X\exp(-3c\ln X/S_0)$ at every
sufficiently large scale. These have the disjoint-list gap
requirements and satisfy (2) for the stated example of $d$.

## 7. Exact cancellation on intact weighted blocks

There is an application to **every term of an intact list**.
Fix $0<\theta\le1$ and $0<\epsilon<\theta/2$.
For any partition
$$
     0=b_0<b_1<\cdots<b_s=M\le(1+\theta-\epsilon)m,
        \qquad s+2\le d,
$$
put $l_j=b_j-b_{j-1}$ and define the integer coordinates
$$
 W_0(t)=P_0(t),\qquad
 W_j(t)=\sum_{b=b_{j-1}+1}^{b_j}2^{b_j-b}P_b(t)
                       \quad(1\le j\le s).
$$
For every integral target $z$ with
$$
       |(z_0,2^{-l_1}z_1,\ldots,2^{-l_s}z_s)|\le X^{1+\theta-\epsilon}
$$
there is a ternary $y$ on $I$, supported on at most $X^\theta$
starts, with
$$
                 \sum_t y_t W_j(t)=z_j\quad(0\le j\le s).       \tag{11}
$$
All eight input intervals through slot $M$ for each selected
start can be taken disjoint across **all** selected starts.
In particular we may prescribe $z_0=1$ and cancel every other
coordinate exactly. Taking $\theta=1$ permits $M$ approaching
$2m$ from below by any fixed proportional margin.

First interpolate unweighted endpoints with sparse signs. The
adjacent-start identity then costs height three and overlapping
inputs. To recover disjointness, replace each copy by a short
signed sum **in the weighted integer coordinates**.

### 7.1. Positions available for replacement

Write $W(t)$ for the column of $W_j(t)$. Join starts whose input
intervals intersect, using the eight translates
$t+uh+vG+[0,2m]$ with $u=i,i+1,2r,2r+1$ and $v=0,1$.
These are disjoint within each start by the original exclusion
on $p_*$. The graph has maximum degree $O(m)$ by counting possible
differences of starts. Color it greedily with
$O(m)$ colors. Put
$$
        L_0=\lfloor X^{\theta-\epsilon/3}\rfloor,\qquad
        k=\lceil 200d/\epsilon\rceil .
$$
Within a color call a vertex $t$ good if, after excluding any
$L_0$ or fewer other vertices, $W(t)$ is a signed sum of at most
$2k-1$ vectors at distinct other vertices of that color, avoiding
the exclusions. There are at most $X^{1-\epsilon/4}$ bad vertices
altogether for sufficiently large $X$.

Indeed the number $V_0$ of possible sums of $k$ distinct columns
is at most $X^{4d}$, since every entry is $O(X2^M)\ll X^3$ and
$k=X^{o(1)}$. By the
[replacement lemma](sparse-interpolation.md#1-a-replacement-lemma)
each color has at most $(2L_0+1)k V_0^{1/k}$ bad vertices.
For clarity, point from each bad vertex to one blocking set.
Every induced subgraph has average undirected degree at most
$2L_0$, so the bad vertices can be partitioned into $2L_0+1$
classes with no such conflicts. All $k$-sums within a class are
distinct since a collision would give a replacement after
cancelling common terms. The claimed count follows from
$\binom nk\ge(n/k)^k$ for $n\ge k$ and the choice of $k$.

### 7.2. Sparse endpoint interpolation

Let $I'$ consist of the $t\in I$ for which $t,t+1$ are both in
$I$ and good. Use the unweighted vector $v_t$ on the $s+2$
offsets $0,1,b_1+1,\ldots,b_s+1$. These lie in $[0,2m]$.
For any integral vector $z'$ with
$|z'|\le X^{1+\theta-\epsilon+o(1)}$, there are ternary coefficients
$u_t$ on $I'$, supported on at most $X^{\theta-\epsilon/2}$ points,
such that
$$
                      \sum_{t\in I'}u_t v_t=z'.                 \tag{12}
$$

In fact let $E$ be the unweighted energy of (3) with $p=0$,
and $E_1$ its restriction to $I'$. Then $E_1\ge E/2$ uniformly.
For $E\ge X^{1-\epsilon/8}$ the discarded points have negligible
total cost by their number. Otherwise (3) gives
$\max_t|\xi\cdot v_t|^2\le X^{-1+o(1)} E$, again sufficient.
Also $F=\sum_{t\in I'}v_t v_t^{\mathsf T}$ has least eigenvalue
at least $X^{3-o(1)}$ by the absolute-value estimate, since the
discarded terms have total operator norm $O(d X^{3-\epsilon/4})$.

Set $\rho=X^{-1+\theta-2\epsilon/3}$ and
$\mu_t=v_t^{\mathsf T} F^{-1} z'$, so
$|\mu_t|\le X^{-1+\theta-\epsilon+o(1)}=o(\rho)$.
Choose independent $u_t$ with probabilities $(\rho\pm\mu_t)/2$
at $\pm1$ and $1-\rho$ at zero. The mean of the sum is $z'$.
In Fourier inversion the centered integrand has modulus
$\le\exp(-c\rho E_1)$ by comparing the atoms at zero and one
in the squared modulus. On $\rho E>m^6$ this is negligible.
Otherwise (3) gives
$\max_t|\xi\cdot v_t|\le X^{-\theta/2+\epsilon/3+o(1)}$.
There is no wrapping, and the sum of Taylor errors in the
logarithm is
$$
 O\left(\rho\sum_{t\in I'}|\xi\cdot v_t|^3\right)
       \ll m^6 X^{-\theta/2+\epsilon/3+o(1)}=o(1),
$$
since the centered third absolute moments are $O(\rho)$.
Thus the real part is positive on this region and at least
$1/2$ on $[-X^{-2},X^{-2}]^{s+2}$. The exact target probability
is at least $\exp(-O(dm))$. In contrast the probability that
the support exceeds $X^{\theta-\epsilon/2}$ is at most
$\exp(-c X^{\theta-\epsilon/2})$ by applying Markov's inequality
to two raised to the support size. This proves (12).

### 7.3. Lifting the block targets

Choose $c_0$ of the same parity as $z_0$ nearest to
$\sum_{j=1}^s 2^{-b_j} z_j$, so the distance is at most one.
Set $c_j=2^{l_j}c_{j-1}-z_j$ successively. For $0\le j\le s$,
$$
 |c_j|=2^{b_j}\left|c_0-\sum_{a=1}^j2^{-b_a}z_a\right|
       \le 2^M+\sum_{a>j}2^{-l_a}|z_a|
       \le X^{1+\theta-\epsilon+o(1)}.
$$
Use (12) for $z'=((z_0+c_0)/2,c_0,c_1,\ldots,c_s)$.
The endpoint identities
$$
 \begin{aligned}
   2W_0(t)-W_0(t+1)&=2P_0(t)-P_1(t),\\
   2W_j(t)-W_j(t+1)&=2^{l_j}P_{b_{j-1}+1}(t)-P_{b_j+1}(t)
                                       \quad(1\le j\le s)
 \end{aligned}
$$
now give $\sum_{t\in I'}u_t(2W(t)-W(t+1))=z$.

This is a signed sum of at most $3X^{\theta-\epsilon/2}$ copies,
all at good vertices. Replace each copy in turn by its defining
signed sum, excluding the other original vertices and the closed
graph neighborhoods of all previously used replacements. If the
current vertex itself is in an exclusion simply omit it from that
exclusion since the replacement never uses the vertex itself.
The number of exclusions is
$O(m k X^{\theta-\epsilon/2})<L_0$. Inside each replacement
the chosen vertices belong to one color, hence have disjoint
intervals. The excluded neighborhoods ensure the same across
replacements. The total number of final terms is at most
$3(2k-1)X^{\theta-\epsilon/2}\le X^\theta$. This proves (11).

### 7.4. The tail and the odd current sum

For $z=(1,0,\ldots,0)$ take $c_0=1$. We have constructed
disjoint ternary starts satisfying
$$
 \sum_t y_t P_0(t)=1,\qquad
 \sum_t y_t\sum_{b=1}^M 2^{M-b}P_b(t)
        =\sum_{j=1}^s 2^{M-b_j}z_j=0.                          \tag{13}
$$
Define $B(t)=\sum_{b\ge1}2^{-b}P_b(t)$. By (1), with $x=t+ih$,
$$
  P_0(t)+B(t)
       \equiv -2^{x-1}(2^G-1)(2^h-1)(2^R-1) S\pmod 2,
  \qquad S=\sum_{n\ge1}2^{-n}\varphi(n).
$$
Indeed the dropped prefixes are even integers after normalization
by $2^{x-1}$ at $x$ and similarly at each translate. The last
dropped coefficient $\varphi(x-1)$ is even and earlier terms
have an extra factor of two. If $S$ is rational, the order of two
modulo the odd part of its denominator eventually divides $Q_X$
and hence $G$. The other denominator factors are absorbed by
$2^{x-1}$ with a factor of two to spare. Thus $P_0(t)+B(t)$
would be an even integer at all these starts. Under rationality
(13) therefore forces the residual
$$
               \sum_t y_t\sum_{b>M}2^{-b}P_b(t)
$$
to be an odd integer. The bound from the support and term sizes is
$O(X^{1+\theta-\epsilon/2+o(1)}2^{-M})$, which does not give a
vanishing error even at $M=\lfloor(1+\theta-\epsilon)m\rfloor$.

There is a concrete obstruction for this construction. Before the
replacements the signed combination of $B(t)$ is exactly one,
since $2B(t)-B(t+1)=P_1(t)$ and $\sum_t u_tP_1(t)=c_0=1$.
We can preserve the residual through slot $2m$ in every replacement
by including the additional integer coordinate
$$
                     \sum_{M<b\le2m}2^{2m-b}P_b(t)
$$
in Section 7.1 alone. There are still at most $d$ coordinates
and each is $O(X^3)$, so the entire argument applies. The
contributions beyond $2m$ before and after replacement cost at most
$O(X^{\theta-1-\epsilon/2+o(1)})$ by the two support bounds.
Consequently even the disjoint ternary witnesses can have residual
$1+o(1)$ unconditionally, and these particular witnesses would
have residual exactly one under rationality. Exact cancellation
through (13) does not settle the intact phase.
