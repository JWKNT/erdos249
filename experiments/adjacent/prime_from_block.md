# A finite failure of the rounding rule

This is a direct numerical check of the logic behind
[recovering a prime beyond the blocks](../../prime-from-block.md).
We found this example by searching equal-totient pairs at small
gaps. We use a measured tail bound in place of the asymptotic
progression argument. The rounding constant below uses a unit
Euler factor, so the rule does not take the unknown prime or
the factorization of the later term as input.

Take
$$
 n=1{,}434{,}062,\quad d=14,\quad A=14,\quad M=1,
 \quad K=524{,}294 .
$$
The centers $n,n+d$ have totient 614,592. At $e=n-1$ and
$f=n+d-1$ the prefix levels $1+v_2(P)$ are 2 and 4.
The current positions $e-K,f-K$ are 909,767 and 909,781,
with totients 909,766 and 907,200. Thus the signed pair has
odd pairing and splits at levels 2 and 3 on the consecutive
depths, with both differences doubling exactly.

The integer immediately beyond the two blocks is
$$
             n+d+A+1=1{,}434{,}091=31\cdot46{,}261 .
$$
Neither block contains a multiple of 31. Write
$$
 V=\sum_{i=0}^A 2^{-i-1}(a_{n+i}-a_{n+d+i}),\qquad
 R=\frac{s_{n+A}-s_{n+d+A}}{2^{A+M+1}}.
$$
Then $(s_e-s_f)/2^M=V/2^M+R$ exactly. If this is an integer,
the fractional part $u=\{-V/2^M\}$ equals $\{R\}$.

Use $b=13$ bits, writing $u_b=2^{-b}\lfloor 2^b u\rfloor$.
Take the left endpoint $Z=1{,}434{,}064$ of the length-16 bin
containing $n+d$ and define
$$
                 C=\frac{(Z+A+1)(1-2^{-d})}{8\cdot 2^{A+M}} .
$$
There are two incompatible calculations.

* **From the later tails**, summing 64 terms of each puts $R$
  near $0.175222701$. The absolute error bound is
  $(n+d+A+66)/2^{66+A+M}$. Even after allowing an extra
  $2^{-13}$ downwards for truncation, if $u=\{R\}$ we get
  $31.2188<C/u_b<31.2406$. This would recover 31 by rounding.
* **From the earlier blocks**, the exact fractional part is
  $u=u_b=2115/8192$. It gives $C/u_b\approx21.1878$.

Thus $(s_e-s_f)/2^M$ is not integral. To state the precise
implication for the series, if $S$ had reduced denominator $2^a q$
with $q$ odd, $a\le e-M-1=1{,}434{,}059$ and $q\mid 2^{14}-1$,
then $s_{e-M}-s_{f-M}$ would be integral. Both $P_e$ and $P_f$
are divisible by $2^M$, so the prefix recurrence would make
$(s_e-s_f)/2^M$ integral as well. The check therefore excludes
just this restricted family of denominators. It does not give
a recurrence result as the gap and period grow.

Run the [exact checker](check_prime_from_block.py) from the repository
root with `python3 -B experiments/adjacent/check_prime_from_block.py`.
It uses trial division and rational arithmetic. The rounded
decimals above are only for display.
