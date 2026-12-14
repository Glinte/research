# Linear error through a chain of triple readings at even widths

On inverse ticks let \(S_i=[x_i>0]\), let \(P_i\) be the mass
strictly before i, and use the [triple readings](rank-triple-stream.md)
\[
 R_i=P_i+S_i,\qquad T_i=S_{i-1}S_iS_{i+1},\qquad
 V_i=\Delta R_i=T_i-D_i,\qquad D_i=(1-S_i)(x_{i-1}-2)_+ .
\]
For \(j=i+1\) write \(g_i=R_j-R_i=(x_i-1)_++S_j\).
Use \(\delta\) for the difference between two copies and
\(\|\cdot\|_1\) for the sum of absolute values over K ticks.
The copies can start anywhere in their cycles.

**Theorem.** Take \(1\le a<b<n\). On even packed laps starting
at the same time parity, or in the same initial
[alternating sector](paired-layers.md), suppose only
\(T_{a+1},\ldots,T_b\) agree throughout the interval. Then
\[
 \boxed{\displaystyle
 \|\delta V_b\|_1+\sum_{i=a}^{b-1}|\delta g_i(K)|
 \le \|\delta V_a\|_1+\sum_{i=a}^{b-1}|\delta g_i(0)| .}         \tag{1}
\]
Thus identical initial gaps give nonexpansion for arbitrary
left inputs. With the initial gaps completely unspecified the
extra cost is at most \(2n\), since the gaps are nonnegative
and telescope to \(R_b-R_a\le n\) in each copy. In particular
for equal left inputs the number of differing output ticks
is at most \(2n\), independently of K and the number of cuts.
This avoids compounding the one-step three-error bound.

Even with opposite starting parities the bound
\[
                 \|\delta V_b\|_1\le\|\delta V_a\|_1+2n           \tag{2}
\]
holds if \(T_a\) also agrees. The unrestricted odd-width
question remains open.

## A split into two monotone parts

At a single step put \(g=g_i,v=V_i,u=T_j,w=V_j\). Always
\(g'=g+w-v\). If i is a left member of its pair, then
\(w=u\) because a positive i has positive j. Likewise \(w=u\)
whenever \(u=1\). In those cases with common u the output
agrees and \(|\delta g'|\le |\delta g|+|\delta v|\).

It remains that i is a right member and \(u=0\).
Here \(v\ge0\), since empty i forces its predecessor empty.
In this case
\[
             g'=\min(1,g-v),\qquad -w=(g-v-1)_+.                \tag{3}
\]
If j is empty, then \(v=0\), and the formula follows from
\(D_j=(g-1)_+\). If j is present, it is a
positive left member, so its right neighbor is present.
Thus \(u=0\) forces empty i, giving \(g=1,v=w=0\).

Both functions of \(g-v\) in (3) are nondecreasing and sum to
their argument. Thus
\[
         |\delta g'|+|\delta w|\le |\delta g|+|\delta v|.
\]
Sum over time and the chain to get (1).

## Opposite phases

Now each tick has one copy with i right and one with i left.
If \(T_i=1\) the right-member copy has j a positive left
member, hence \(T_j=1\). In particular \(T_i\le T_j\)
for the common inputs.

Before the first tick with \((T_i,T_j)=(0,1)\), conservation
gives \(g'=g+D_i-D_j\) in each copy. On such a tick both
have \(g\ge1\), i positive, and \(g'=g+1\ge2\).
While \(T_j=1\) both gaps stay at least two. A first
subsequent zero of \(T_j\) has \(T_i=0\) and i positive
in both copies. In the copy with i right, (3) forces
\(D_j>0\), hence empty j. But j was present at the preceding
triple and survived it. This is impossible.

Consequently in each copy
\[
                 \sum_t D_j(t)\le g_i(0)+\sum_t D_i(t).
\]
At each cut the two D words have disjoint support, since
a positive D requires that cut to be a left member. Their
sum in the two copies therefore gives the absolute difference
of the signed words. Summing over the cuts proves (2).

## Strip ambiguity with an approximate boundary

Consider a strip \([b,r)\), \(a<b<r\le n\). At even packed
widths fix the words \(T_{a+1},\ldots,T_b,T_r\) on K ticks,
with \(T_n=0\). Take a family of starts of one parity whose
left data satisfy, for every two members,
\[
                \|\delta V_a\|_1+
                    \sum_{i=a}^{b-1}|\delta g_i(0)|\le e .
\]
No bound on the number of different left data is needed.
The family permits at most
\[
 \operatorname{poly}(n)\binom{n+r-b}{r-b}
          2^{\min(e,K)}\binom{K+e}{e}                         \tag{4}
\]
different strip histories, for integer \(e\ge0\).

Indeed compare each start with one fixed member. By (1)
through the preceding cuts we have \(\|\delta V_{b-1}\|_1\le e\),
also immediate if \(a=b-1\). Record **only** the discrepancy
at \(b-1\). Given that word and the initial state at the last
step, the [single transfer](rank-triple-stream.md#the-state)
gives \(V_b\) exactly. The absolute values at \(b-1\)
cost at most \(\binom{K+e}{e}\) by stars and bars, with
at most \(\min(e,K)\) signs. The remaining replay uses
the [two-cut prediction](rank-triple-predict.md) with initial
masses and supports, the initial strip row and one right
support bit, as in the [strip calculation](rank-triple-stream.md).

Thus for \(K=O(n)\), \(r-b=o(n)\) and \(e=o(n)\) the
ambiguity is subexponential, allowing a chain of linear width.
One can split by starting parity at cost two. For example,
replacing the left reading by an approximation with total
absolute error at most h contributes at most \(2h\) to e
by the triangle inequality. The estimate charges this error
just once. It leaves the growth of the observed triple
histories open.

The [tests](test_rank_triple_chain.py) check the split and
chain inequalities, including opposite phases and long
windows crossing the packed root.

    python3 -m pytest -q test_rank_triple_chain.py test_rank_triple_stream.py
