# Growing a native return by two orders of the same Dyck steps

The entire even native stopped basin can be grown from two integer
arrays. One gives a plane binary tree, the other a permutation of
its leaves. Pairing Dyck steps in tree order and in time order
gives both arrays at the next even mass, without sweeping or
decoding any row.

There is also a smaller count. At even mass \(r\), put \(N\)
equal to the number of leaves. The construction below gives integers
\(s_i,h_i,\ell_i\) and a permutation \(G\) on those \(N\)
indices. If \(C\) is the cycle of the last index, then the packed
statistics **two particles higher** are
\[
  p_{r+2}=2\sum_{i\in C}(\ell_i+1+s_i),\qquad
  V_{r+2}=\sum_{i\in C:\ h_i=r-1}\ell_i.
\]
Here \(V\) counts positive terminal visits. One can equivalently
obtain the section by a [two-particle
cut](cut-time-releases.md). The tree description supplies its
weights and permutation by a pair of matchings. The full arrays
still grow exponentially.

## A full binary tree with a loop at its root

Use [native sectors](native-arch.md) and the [stopped root
basin](peak-gap-stopped.md) at even mass and width \(r\ge2\).
Write \(b(x)\) for the zero-based last occupied site. Its ordinary
motion under \(A\) is always one step left \(U\) or right \(D\).
The states just after \(D\) are exactly those with last pile one,
and the ones just after \(U\) have last pile at least two. Write
\(X,Y\) for these two sets. They have equal sizes by zero drift on
each lap.

Use [stopped codes](peak-gap-code.md) with the alphabet compressed
to \(1\) for a one bit and \(0\) for **two** zero bits. Precisely
the codes of cost less than \(r\) in this alphabet, without leading
zeros, give the native part of the basin. Reading the code forward
from the packed root generates a tree in which \(X\) are leaves,
\(Y\) are internal nodes, and the zero child of the root is itself.

To prove this, take the following parent map in the basin. A next
\(U\) gives \(A\), deleting symbol one by a single stopped step
\(P\). A next \(D\) gives \(P^2\), deleting symbol zero. Indeed
the first suppression replaces the pair \((a,1)\) at the right of
the ordinary output by \((a+1,0)\), with \(a\) odd. All earlier
completed pairs are good. The next carry from their sweep is
even. It either leaves the new final pile even with a zero left
neighbor or increases it by one with an odd left neighbor. Thus
the second step also stays at that site and the result belongs
to \(Y\). At site zero the root is fixed by \(P\).

Both types of parent steps are injective on their respective
sources, by uniqueness of the prescribed code predecessor. They
are onto \(Y\) by the equal cardinalities. Every node reaches the
root by basin convergence. Conversely each compressed code of
cost less than \(r\) is present by induction on its length. Its
parent has no greater cost. Neither symbol can extend a leaf
within that cost bound, since the earlier prefix at a final
singleton ends positive. At an internal node both children
exist by surjectivity. This proves the tree description.

## The two arrays and matchings

Index leaves \(y_i\) in lexicographic order, \(0\le i<N\).
Write \(v_i\) for their compressed codes.

* \(s_i\) is the number of trailing ones of \(v_i\).
* \(f(i)\) is the next leaf under ordinary sweeps.

From \(y_i\) the ordinary motion is \(U^{s_i}D\) to \(y_{f(i)}\).
Each one deletes a last symbol. The next zero, implicit at the
root, means a right move on the ordinary lap. The lexical Dyck word
\[
                \prod_{i=0}^{N-1} D_i U^{s_i}
\]
has \(D\) opening and \(U\) closing. Its height immediately after
\(D_i\) equals \(h_i=b(y_i)\), the number of ones of \(v_i\).

More explicitly let \(z_i\) be the internal node reached by trimming
the final ones and then deleting the preceding zero from \(v_i\).
At the all-one last leaf this means the root. The other \(z_i\)
are the internal nodes between leaves \(i,i+1\) in order, because
the trimmed code before deleting zero is the left child and
\(y_i\) its rightmost descendant. Thus the right child of \(z_i\)
opens just before leaf \(i+1\), with indices cyclic at the root.
It closes when the final leaf in its subtree climbs back over
that right edge. These are precisely the opens and closes of
the lexical word. Label the \(U\) matched to \(D_{i+1}\) by
\(i\). This \(U\) is an actual step from the right child to
\(z_i\). This also proves the height assertion.

Now put the **same labelled letters** in time order by following
\(f\) on each cycle, retaining the run after every \(D_i\).
In this order \(U\) opens and \(D\) closes. Start immediately
after a highest \(D\) on each cycle. Match each \(U\) to the
return to its initial site. Denote the closing label for \(U_i\)
by \(m(i)\), and the half-length of the matched interval ending
at \(D_i\), including both letters, by \(\ell_i\). In particular
the backward excursion from \(y_i\) reaches its height again in
exactly \(2\ell_i\) steps. All of these data are computable by
two stack scans in \(O(N)\) word operations.

## The new leaves form combs

At mass \(r+2\) all old nodes \(x\) persist as \(\iota(x)\),
adding two to their final pile without changing their code.
The children extending beyond each old leaf \(y_i\) form a
comb. In lexical order its new leaves are
\[
  E_i=v_i0,\qquad S_i=v_i1 0^{\ell_i},\qquad
  L_{i,a}=v_i1 0^a1\quad(a=\ell_i-1,\ldots,0).
\]
Their new trailing-one counts are
\[
           0,\ 0,\ \underbrace{1,\ldots,1}_{\ell_i-1},\ s_i+2.
\]
The new leaf count is \(2N+\sum_i\ell_i\).

Indeed the prefix before the singleton at \(y_i\) has mass
\(r-1\) and ends positive. Two zero bits each charge one there,
so \(E_i\) is a new leaf. Let \(h=h_i\). Symbol one gives a
prefix of mass \(r\) and width \(h+1\), equal to \(I y_i\)
truncated through site \(h\), where \(I=A^{-1}\). The active
site has just moved left under inversion. During the backward
excursion its position stays strictly below \(h\) for times
\(1,\ldots,2\ell_i-1\). Hence the zero-bit predecessor acts
there by ordinary inverse sweeps, with no charge. The prefixes
at \(v_i1 0^a\), \(0\le a<\ell_i\), are
\(I^{2a+1}y_i\) through site \(h\). Appending one gives a leaf.
The last double zero reaches a positive pile at \(h\) on its
first inverse step and charges one on the second, giving leaf
\(S_i\). These exhaust the two children of every new internal
node.

## The new time order

Write \(\sigma\) for the next letter in lower time order and set
\[
             d(D_j)=E_j,\qquad d(U_j)=S_{m(j)}.
\]
In each comb the consecutive list \(S_i,L_{i,\ell_i-1},\ldots,
L_{i,0}\) is followed in that order. The two remaining successors
are
\[
        E_i\longmapsto d(\sigma(D_i)),\qquad
        L_{i,0}\longmapsto d(\sigma(U_i)).
\]

Here is a direct proof. At \(S_i\) one stopped step leaves
\(I^{2\ell_i}y_i\) through site \(h_i\), then a pile of two.
The ordinary step instead leaves the same prefix followed by two
ones, precisely \(L_{i,\ell_i-1}\). From each \(L_{i,a}\) one
\(U\) reaches the corresponding spine node \(v_i1 0^a\).
When \(a>0\), the next ordinary step moves right. The earlier
prefix takes one more forward step from \(I^{2a+1}y_i\), still
strictly below \(h_i\), so the pile of two splits to give
\(L_{i,a-1}\). At \(a=0\) two consecutive \(U\)'s from
\(L_{i,0}\) reach \(\iota(y_i)\).

For either remaining successor consider a new-mass row \(w\)
with \(P^2 w=\iota(z)\) obtained by deleting a zero symbol. Put
\(j=b(z)\). Then
\[
               A^2 w=(z_{0:j+1},1,1,0,\ldots)
\]
using half-open slice notation. The first ordinary step spills
one to the right of the stopped pile. On the second step the
stopped pile would finish with at least three, so the actual
pile has at least two before spilling. It sends a unit to the
first singleton, which then sends one more unit to the next site.
In particular \(P(Aw)\) has prefix \(z\) through \(j\) followed
by a pile of two.

If \(z\) next takes a \(D\) to leaf \(y_k\), then
\(P^2(Aw)=\iota(y_k)\), so \(Aw=E_k\). If it next takes a
\(U\) whose excursion returns to leaf \(y_k\), then
\(z=I^{2\ell_k}y_k\) and \(Aw=S_k\) by the stopped step at
\(S_k\) above. This proves the destination rule. For \(E_i\)
take \(w=E_i\), giving \(z=y_i\), the state after \(D_i\).
For \(L_{i,0}\), first reach \(\iota(y_i)\) and trim the
\(s_i\) ones by ordinary steps. At that point \(w\) gives
\(z=z_i\), the state after \(U_i\). These are exactly the
two asserted successors.

## Inducing on the final leaf of each comb

Starting immediately after \(U_i\) in lower time order, skip
all \(D\)'s up to the next \(U_j\). Define \(G(i)=m(j)\).
This is a permutation since successive \(U\)'s permute their
labels and \(m\) is a bijection. The upper leaf return induced
on \(L_{i,0}\) is exactly \(G\). Its route visits one \(E\)
leaf per skipped \(D\), then the entire consecutive list
beginning at \(S_{G(i)}\).

The skipped count is \(h_{G(i)}-h_i+s_i\) since \(z_i\) has
height \(h_i-s_i\) and the next excursion closes at its starting
height. Over a cycle its sum is \(\sum s_i\). Each comb list
visited contributes \(\ell_i+1\) leaves, of which exactly
\(\ell_i\) have positive terminal at mass \(r+2\) if
\(h_i=r-1\) and none otherwise. No \(E\) has that terminal.
Every lap has twice as many sweeps as leaves by zero drift.
Finally \(L_{N-1,0}\) has the all-one code at the new mass
and lies on the packed lap. This proves the two counts.

The [implementation](terminal_recursion_dyck.py) starts at mass
two with arrays \((1),(0)\). Each array length grows at least
threefold, so reaching a target count at mass \(r+2\) takes
\(O(N)\) word operations and space, with \(O(r)\)-bit indices.
Run `python3 -m unittest test_terminal_recursion_dyck` for direct
tree and time-order checks through mass ten and packed checks
through mass twenty.
