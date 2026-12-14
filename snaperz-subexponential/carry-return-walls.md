# Assembling an ordinary sweep from all narrower walls

The two [Dyck orders](terminal-recursion-growth.md) at a fixed mass
admit a change of coordinates. Once the lexical order is fixed, the
other data are independent permutations within each height, plus the
waits. For the physical system those permutations are exactly the
ordinary [wall entries](wall-stacks.md) at the respective widths.
In either direction the change takes linear work. It also factors both
mass-growth permutations into rotations and first returns.

## The lexical tree and the walls

Use indices modulo \(N\) for the leaves \(y_i\) of the stopped tree,
and use the notation \(s_i,g_i,f,h_i,m,d_i\) of the one-particle
construction. The [even native](terminal-recursion-dyck.md) version
uses the same conventions with \(g_i=0,\ d_i=2\ell_i\). Put
\[
                        M(i)=m(i-1).
\]
Thus the lexical pair of \(D_i\) is \(U_{i-1}\), which in turn has
temporal mate \(D_{M(i)}\). In particular \(h_{M(i)}=h_i\).

Make a second rooted plane tree, now on the **indices** themselves.
Its preorder is \(0,\ldots,N-1\). Reading the lexical word
\(\prod_i D_i U^{s_i}\), push a child at each \(D_i\) and pop at
each \(U\). The first \(D\) gives the root, with height one. Call a
vertex a tip if \(s_i>0\). Write \(a_i\) for its number of children
and \(c(i)\) for its last child when \(a_i>0\).

In contracted stopped codes \(a_i\) counts the trailing zero symbols
of \(y_i\). Indeed the opening \(D_i\) enters a right subtree of the
stopped tree at its lexically first leaf. To get there from that
right child, descend left as often as possible. Each such left edge
gives one further right subtree directly inside this open, and those
subtrees are exactly its children in the plane tree. Thus a tip has
no trailing zero symbols. In the ordinary construction the trailing
raw zeros on the contracted right edge itself are the \(g_i\)
singleton stays. In the native construction a zero symbol is two
raw zeros.

With the wall at site \(h_i\), starting from \(y_i\) through that
site, the next entry from terminal zero to terminal one is
\(y_{M(i)}\). Its elapsed time is
\[
              g_i+b a_i+d_{M(i)},\qquad
 b=1\ \text{in the ordinary case},\quad b=2\ \text{in the native case}.
\]
In fact while the terminal stays positive the wall implements the
stopped sweep, clearing all the indicated trailing zeros. The next
motion is \(U_{i-1}\) up the right edge. Its temporal excursion stays
strictly below \(h_i\) until the closing \(D_{M(i)}\). That part
therefore agrees with the full sweep by zero padding. This proves
both the time and the wall interpretation.

## Inverting the matching

For each height let \(R\) be first return by \(M\) to the nontips
there. Extend \(R\) by the identity on tips. The last-child edges
form disjoint chains ending at tips. Close each chain into a cycle
by sending its tip to its first vertex, obtaining a permutation
\(C\). In particular \(C(i)=c(i)\) at a nontip.

The ordinary leaf successor, with products applied rightmost first,
is
\[
                         f=M C R^{-1}.                    \tag{1}
\]
Start all \(d_j\) at two. For every nontip \(i\), in order of
increasing height, replace
\[
  d_{M(c(i))}=2+\sum_{j=M(i),\,M^2(i),\,\ldots,\,R(i)}(d_j+g_j).
                                                               \tag{2}
\]
Here the sum includes the final nontip even if it is \(i\).

To see this, a tip \(i\) finishes its run of closes at
\(U_{C(i)-1}\). The following letter is a \(D\), necessarily its
immediate temporal mate. This gives (1) at tips and the unchanged
durations of two. At a nontip \(i\) the opening \(U_{c(i)-1}\)
is followed by \(U_{i-1}\), since the former just popped the last
child. The inner excursion closes at \(D_{M(i)}\). At every tip
\(j\) reached in this way, the next \(g_j\) stays are followed by
\(U_{j-1}\), opening another excursion at that same inner height.
The first nontip reached is \(R(i)\). After its waits the next
letter must be \(D_{M(c(i))}\), closing the outer excursion. This
proves \(f(R(i))=M(c(i))\) and (2).

Conversely, fix **any** primitive lexical Dyck word and **any**
permutation at each height. Formula (1) gives a permutation.
Every nontip successor goes up one height and every tip successor
goes to height \(h_i-s_i+1\), so the runs followed in this order
fit together. The same excursion argument now proves by increasing
height that the temporal mates are exactly the specified ones.
In this combinatorial inverse, arbitrary nonnegative waits after
\(D\) are allowed. The physical waits satisfy extra restrictions.

The intervals in (2) partition the cycles of \(M\) containing at
least one nontip. The remaining cycles consist entirely of tips.
They are in bijection with ordinary laps, with the highest entries
of each lap forming just such a cycle. Indeed at the maximum height
every \(D\) must lead to a left move after its waits. Conversely,
on a cycle of tips the successive matched excursions concatenate
without ever exceeding that height. Its full period is
\(\sum (g_j+d_j)\) over the tip cycle. Equations (1) and (2)
take linear work by processing each interval once.

This independence also limits growth arguments based on row
preservation alone. With the lexical tree and waits fixed, choose
one transitive permutation at each height. Every height below the
maximum has a nontip, so the resulting ordinary lap is a single
cycle through **all** \(N\) indices. Any smaller guarantee for the
packed cycle must use more of the physical matching.

## Rotations in mass growth

Let \(T=C^{-1}L\) with \(L(i)=i+1\) cyclically. The cycles of
\(T\) are a fixed last vertex and, for each nontip \(i\), the
list beginning with \(i\) and continuing with the last preorder
descendant of each of its children **except the last**, in order.
Indeed moving one preorder step enters the next child, and
\(C^{-1}\) takes a nonlast child to its last descendant or the
last child back to its parent. The cycle at \(i\) has length
\(a_i\).

Write \(S_X\) for flipping a copy bit at all indices in \(X\).
Let \(A\) be the tips, and \(O\) the indices with odd \(g_i\).
The one-particle [head permutation](terminal-recursion-heads.md)
is
\[
              \operatorname{diag}(f,M)\,S_A\,
              \operatorname{diag}(1,T)\,S_O.                \tag{3}
\]
Indeed \(S_O\) selects the exit. For exit zero, just after \(D_i\)
one sees \(U_{i-1}\) at a tip and \(D_{f(i)}\) otherwise. For
exit one, just after \(U_i\) one sees \(U_{T(i)-1}\) if \(T(i)\)
is a nontip, since the pop was at a last child. Otherwise \(T(i)\)
is the tip at whose run this pop was final, and the next letter
is \(D_{f(T(i))}\). The destinations of \(D_j,U_{j-1}\) are
\((j,0),(M(j),1)\), giving (3).

Let \(F\) be the first return of \(f\) to tips, fixing all
nontips. With zero waits the permutation induced by (3) on copy one
is exactly the [native two-particle](terminal-recursion-dyck.md)
permutation
\[
                             G=M F T.                     \tag{4}
\]
The copy-zero segment skips the consecutive \(D\)'s up to the next
tip. The wall permutation then takes the temporal mate there.

There is a second identity for the native growth. Use a plus sign
for data at mass two higher. On inducing \(F^+T^+\) on the final
comb leaves \(L_{i,0}\), the result in lower indices is
\[
                              G T=M F T^2.                \tag{5}
\]
For each lower nontip \(i\), the corresponding cycle of \(T^+\)
is its \(T\) cycle with each \(j\) replaced by \(L_{j,0}\), and
\(E_i\) inserted immediately before \(L_{i,0}\). Each lower tip
gives a fixed \(E_i\). This follows from the preorder description
above, since the first child of a nontip's \(E_i\) is now \(S_i\)
and its last descendant is \(L_{i,0}\). The final vertex remains
fixed. The other cycles are
\((S_i,L_{i,\ell_i-1},\ldots,L_{i,1})\), omitting the \(L\)'s
when \(\ell_i=1\).

The upper tips are the \(L\)'s. Their \(F^+\) decrements a positive
index and sends \(L_{i,0}\) to \(L_{G(i),\ell_{G(i)}-1}\).
Thus starting at \(L_{i,0}\), skipping a possible \(E\), the
product enters the comb of \(j=G(T(i))\) at its first \(L\).
With \(S_j\) assigned index \(\ell_j\), an index at least two
goes down by two, and index one goes to \(\ell_j\). From
\(\ell_j-1\) these steps always reach zero. This proves (5).

The [implementation](carry_return_walls.py) constructs these
permutations without scanning the temporal Dyck word. Run
`python3 -m unittest test_carry_return_walls` for
synthetic independent permutations, physical wall returns
through mass ten, ordinary heads through twelve and native
growth through sixteen. The full arrays remain exponential.
