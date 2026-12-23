# A four-pair correction with zero current pairing

Write $a_n=\varphi(n)/2$, let $[n]$ denote column $n$, and put
$G(n)=[n+1]-2[n]$. For $M=2^m$, $m\le K$,
$$
 F_0(G(n))=a_{n+1}-2a_n,\qquad W_K(G(n))\equiv a_{K+n+1}\pmod M.
$$
We give an integer combination of four such pairs with $F_0=0$
and a weighted residue linear in one variable with **odd** slope.
The parameters also give a dense set of differences at almost
every depth in a fixed progression.

## 1. The identity

Set
$$
 L=167567400=2^3\cdot3^3\cdot5^2\cdot7\cdot11\cdot13\cdot31,
 \quad K=397+Lk,\quad t=281132670+Lu.
$$
Use the left endpoints
$$
 (n_1,n_2,n_3,n_4)=\left(\frac t{130},\frac{t+6}{124},
                             \frac t{105},\frac{t+6}{99}\right)
$$
and set $Y(u)=G(n_1)-G(n_2)-G(n_3)+G(n_4)$.
If $K\in[X,1.01X]$ and $132X\le t\le197X$, all eight positions
are in $[K+3,2K+2]$ at large $X$.

Each row in the table gives a pair of arguments equal to the
displayed multipliers times $g$. The last column is the **common**
ratio of their totients to $\varphi(g)$ under the given restrictions.

| Arguments | Multipliers | $g$ | Conditions | Ratio |
|---|---|---|---|---:|
| $n_1,n_3$ | $21,26$ | $102979+61380u$ | $(g,2\cdot3\cdot7\cdot13)=1$ | 12 |
| $n_2,n_4$ | $99,124$ | $22901+13650u$ | $(g,2\cdot3\cdot11\cdot31)=1$ | 60 |
| $n_1+1,n_2+1$ | $62,65$ | $34880+20790u$ | $10\mid g$, $(g,13\cdot31)=1$ | 60 |
| $n_3+1,n_4+1$ | $33,35$ | $81135+48360u$ | $15\mid g$, $(g,7\cdot11)=1$ | 30 |

Indeed these follow directly from the prime-power formula.
The conditions at $2,3,5$ hold identically. Those at each
$q\in\{7,11,13,31\}$ forbid at most two classes of $u$.
The equalities cancel both the left and right endpoints, giving
$F_0(Y(u))=0$.

Now require primality of the four forms
$P_i(k,u)=(K+n_i+1)/c_i$. Their integer coefficients are as follows.

| $i$ | $c_i$ | Constant | $k$ coefficient | $u$ coefficient |
|---|---:|---:|---:|---:|
| 1 | 1 | 2162957 | 167567400 | 1288980 |
| 2 | 1 | 2267597 | 167567400 | 1351350 |
| 3 | 4 | 669463 | 41891850 | 398970 |
| 4 | 2 | 1420061 | 83783700 | 846300 |

Call $u$ good for $k$ if it meets the cofactor conditions and
these four primality tests. The prime forms are odd. Hence
$$
  W_K(Y(u))\equiv\frac{P_1-P_2-2P_3+P_4+1}2
               =-11752-7005u\pmod M.                         \tag{1}
$$
In particular the coefficient of $k$ vanishes.

## 2. Almost all differences

For $K=397+Lk\in[X,1.01X]$ let $0\le d\le D=\lfloor49X/L\rfloor$
and restrict the initial parameter to the interval $I$ given by
$140X\le281132670+Lu\le141X$. Then $u,u+d$ both have legal
positions. Write $R(k,d)$ for the number of $u\in I$ such that
both are good for $k$. For every fixed $\epsilon>0$,
$$
         R(k,d)\ge X/(\ln X)^9                            \tag{2}
$$
for all but $o(X^2)$ pairs $(k,d)$. In particular, for all but
$o(X)$ admissible $k$, at least $(1-\epsilon)(D+1)$ values of $d$
satisfy (2). This tolerates excluding any $o(X/(\ln X)^9)$
physical positions at each depth. For fixed $k,d$ each of
the sixteen positions is injective in $u$.

For fixed $k,d$ there is an allowed $u$ modulo every prime $q$,
where the prime tests are replaced by nonvanishing modulo $q$.
At $2,3,5$ this is immediate since all four constants are coprime
to $L$ and both linear coefficients are divisible by $2,3,5$.
For $q=7,11,13,31$ at most one prime form varies modulo $q$
and the others never vanish. Including the cofactor conditions,
at most six classes are excluded for $u,u+d$ together.
At every other prime $q\ge17$, all coefficients of $u$ are units
and at most eight classes are excluded.

For the first moment use the eight forms
$P_i(k,u),P_i(k,u+d)$, and for the second add
$P_i(k,v),P_i(k,v+d)$ with $v$ independent in $I$.
All gradients in $(k,d,u,v)$ are pairwise nonproportional.
Indeed after normalizing their $k$ coefficients, the nonzero
$u$ or $v$ coefficient is one of $1/130,1/124,1/105,1/99$,
and the $d$ coefficient distinguishes the two translates.
Thus we can use the finite-complexity prime asymptotic of
[Green and Tao, Main Theorem and (1.8)](https://arxiv.org/pdf/math/0606088),
with [Möbius orthogonality](https://arxiv.org/abs/0807.1736)
and the [Green–Tao–Ziegler inverse theorem](https://arxiv.org/abs/1009.3998).
All boxes have fixed positive relative widths, the forms are
comparable to $X$ and the congruence moduli below are fixed
when applying the theorem.

In detail, take a sufficiently large fixed $z$, put
$B=\prod_{q\le z}q$ and condition on any one class of
$(k,d)\bmod B$. Let $A>0$ count the permitted classes of
$u\bmod B$, by the local checks. For the two moments the number
of allowed choices for $u$, or for $(u,v)$, modulo $B$ is $A$ or
$A^2$. The small-prime factors in the two asymptotics are
$(B/\varphi(B))^8$ and its square. At $q>z$ the local factors
in each system are $1+O(q^{-2})$ by pairwise independence
modulo $q$, taking $z$ above the finitely many primes dividing
the chosen nonzero minors. Substitution of fixed classes modulo
$B$ preserves these factors at every $q>z$. Therefore with
$$
   H=\frac{|I|A}{B(\ln X)^8}\left(\frac B{\varphi(B)}\right)^8,
$$
the conditional moments are
$$
  \mathbb E R^j=H^j(1+O(1/z)+o_z(1)),\qquad j=1,2.
$$
The conditional fraction with $R<H/2$ is $O(1/z)+o_z(1)$ by
the second moment about $H$. For fixed $z$, $H/2>X/(\ln X)^9$
eventually in every class. Average over classes and let $z$
tend to infinity to obtain (2).

## 3. Residue span

Take $\epsilon=.01$. For every retained $k$ the differences
of two successful $d$ cover all integers $|r|\le 2.5\cdot10^{-7} X$.
Indeed at least $D+1-|r|-2\epsilon(D+1)\gg X$ representations
survive. For $M$ any power of two at most $5\cdot10^{-7} X$,
every residue is $-7005r\bmod M$ in this range, by invertibility
and the centered representative. This includes
$m=\lfloor\log_2 K\rfloor-21$.
For $r=d_1-d_2$, use (1) on
$$
       Y(u_1+d_1)-Y(u_1)-Y(u_2+d_2)+Y(u_2).
$$
This has pairing zero and absolute coefficient sum at most 48
before any replacements. If disjoint positions are wanted, omit
$d=0$ and the $O(1)$ values of $u$ giving coincident positions
between two copies at a fixed nonzero $d$. Indeed equal slopes
then differ by at least $\min_i \partial n_i/\partial u>1$,
and different slopes give at most one collision per pair.
The second pair can avoid every position in the first.
