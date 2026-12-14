# A whole band of ranks survives changes of timing

In one collision mask, take consecutive h-tick blocks as the
rows of a binary matrix, omitting partial blocks. The grid
can have any origin. Before computing rank we allow insertions,
deletions and substitutions in **each row**, keeping the final
length h. The edits can differ from row to row.

Suppose two neighboring collision masks together have
exponential factor ratio but individual masks have subexponential
ratios. Then on **a contiguous interval of linearly many edges**
the individual matrices have exponential rank, over every field,
even after exponentially many edits per row. This holds for
**linearly many consecutive dyadic scales** on the same edges.
The grid, edits and field can change at each scale and edge.

## Statement for the counter

Use the inverse packed lap of width n starting at the root and
ending before its first return p. Write \(M_i\) for the bit that
sites \(i-1,i\) are both occupied, and use exterior zeros. Let
\(E_i=g(M_i)\) and \(D=\max_j g(M_j,M_{j+1})\), where g counts
distinct length-k factors divided by k, maximized over k without
wrapping, with minimum one.

**Theorem.** Fix \(0<\epsilon\le1\). If \(D\ge2^{\epsilon n}\)
and n is sufficiently large, there are a constant \(c>0\)
depending only on \(\epsilon\), a power of two H and at least
cn consecutive internal edges with the following property.
Put \(R=\lfloor2^{cn}\rfloor\). On **each** of these edges
either \(E_i\ge R\), or for **every** integer block length
\[
            h=H a/b,\qquad 1\le a,b\le R,\quad a,b\in\mathbb Z,
\]
the matrix described above has rank at least R even with R
edits per row. We have \(R\le H\le p/R\). The conclusion still
holds if an additional R entire rows may be discarded, and the
edited symbols can be arbitrary field elements.

Thus the following would suffice for the
[two-mask counter](rank-local-pairs.md) to take subexponential
bit work from n alone. For every fixed \(\eta>0\), for all
large n, in **every** interval of at least \(\eta n\) internal
edges and **every** band of at least \(\eta n\) consecutive
dyadic lengths between 1 and p, find just one edge and length
with both
\[
 E_i<2^{\eta n},\qquad
 \text{rank after the allowed changes}<2^{\eta n}.
\]
It suffices to allow \(\lfloor2^{\eta n}\rfloor\) edits per row
and as many discarded rows. Indeed take \(\eta<c/2\) in the
theorem and use the lengths H through \(H2^{\lfloor cn\rfloor}\).
The grid and the changes are only for bounding the cost. The
counter needs none of them supplied. This sufficient condition
is open.

## Choosing the scale

Use the [shared windows proof](rank-spread-code.md#finding-many-slots-in-each-window)
at a length k witnessing the hypothesis. Round its initial bin
size \(Q(k+n+1)\) **up to a power of two**. This changes the
initial count of marked bins by at most a factor two in the
lower bound \(k2^{\epsilon n}/(Q(k+n+1))\), still above
\(2^{7\epsilon n/8}\) for large n. All subsequent estimates
apply unchanged. In its notation
\[
 Q=2^{\lfloor\epsilon n/128\rfloor},\quad
 G=Q^{\epsilon/16},\quad A\le G^{1/2},\quad H=QL,\quad
 W=2L+n+1\le 3L .
\]
In particular H is dyadic. We have at least
\(V\ge Q^4/(6n A)\ge Q^{7/2}\) disjoint intervals
\([t,t+H)\), with **t a multiple of H**. Hence \(p/H\ge V\).

For a common contiguous interval of \(\lfloor\beta n\rfloor\)
internal edges, choose at each edge the reading \(M_i\) or
\(N_i(t)=M_i(-t\bmod p)\) given by that proof. Each interval
has at least \(G/(3A)\) marked slots with starts \(s=t+qL\),
\(0\le q<Q\). At each such start the length-W word in the chosen
reading is absent at every slot of every other interval, even
allowing displacements of the other start by up to Q in either
direction. This last assertion concerns all slots of the other
interval, including unmarked ones.

Choose c small enough that for large n we have
\(cn\le\lfloor\beta n\rfloor\) and \(R\le G^{1/8}\).
In particular \(G/(3A)\ge G^{1/2}/3\) grows faster than
\(R^2\), and \(Q\ll L\) in the sense that \(Q/L\to0\).

## Finding intact middle words at fixed columns

Fix one chosen edge, field, admissible h and grid. Denote the
chosen reading by X. For the reverse reading, reverse the rows
and columns of the grid, carrying along the edits. Indeed
\(N_i[1,p)\) reverses \(M_i[1,p)\). Ignore any block meeting
position zero, so that only full blocks in this range are used
in either direction. A possible extra partial block at either
end is harmless. Work with this grid in X coordinates.

At most \(R+2\) blocks meet an H-interval since \(H/h\le R\).
Conversely an h-block meets at most \(R+2\) intervals. Discard
intervals meeting the omitted end portions or any discarded
block, losing \(O((R+2)^2)\) intervals. Group what remains by
t modulo h. There are at most a such residues since \(aH=bh\).
Keep the largest group, of size at least \(V/(2R)\). Every
slot index q now has a fixed column inside its grid block.

For a marked slot starting at s require the padded interval
\[
                    [s-W-Q,s+2W+Q)
\]
to lie inside the H-interval and inside one block. Also require
that the edit alignment leave that padded interval intact,
excluding even insertion sites at its endpoints. There are
\(O(R+2)\) boundaries and at most \(R(R+2)\) edit locations
to avoid. Each forbids only a constant number of slots since
their starts are L apart and \(W\le3L\). Thus every retained
interval still has a usable marked slot. Choose one in each
interval and fix a common q by pigeonholing. This leaves at
least \(V/(2RQ)\) intervals.

In the edited block, read the length-\(3W\) row fragment at
the **original** columns of \([s-W,s+2W)\). It equals an
unedited fragment of X starting at \(s-W+\delta\), where
\(|\delta|\le R\), by the padding and the edit budget. The
middle W-word at \(s+\delta\) could differ from the marked
word. Group by \(\delta\), losing
at most \(2R+1\), and move the common column range by
\(-\delta\). The rows now read the original unshifted
\(X[s-W,s+2W)\). The marked-slot property gives different
middles for all of them.

## The rank bound

The resulting matrix is a restriction of the edited matrix.
Its rows have at least
\[
                     V/(2RQ(2R+1))
\]
different middles. The factor ratio of X is at most \(E_i+1\)
since a cyclic shift of a reversal adds at most one seam.
By the [middle-word lemma](rank-block-span.md), if both
\(E_i<R\) and the edited matrix has rank less than R, this
count is \(O(R^3)\). That contradicts \(V\ge Q^{7/2}\) and
\(R\le Q^{1/128}\). All choices made after fixing H and the
edge interval were arbitrary, as required.

## Finite certificates

The [finite check](rank_block_rigidity.py) gives lower bounds
on rank over GF(2) at **every grid origin** on a supplied lap.
These measurements also hold in characteristic zero and in
characteristic two, allowing arbitrary edited field elements.
They do not require individual factor bounds.

Take d selected rows and allow e edits on each. In a common
column interval omit e columns on each side and split the
interior into \(de+1\) disjoint consecutive equal chunks,
dropping any remainder. For each chunk, read all d unedited
rows restricted to that chunk at all offsets \(-e,\ldots,e\).
Require the \(d(2e+1)\) resulting vectors to be independent
over GF(2). This also gives an odd integer minor.

At most de chunks can be affected by edits. Charge a substitution
or insertion to its output column, and a deletion to the gap in
the output, charging only if the gap is strictly inside a chunk.
On a surviving chunk each edited row equals one of its listed
shifts, since the total displacement is at most e. Hence the d
edited rows remain independent. Discarding f whole grid rows
still leaves rank at least \(d-f\).

For even h select d interior blocks from the grid with origin
zero, omitting the first and last full blocks. Choose the block
containing the midpoint of each of d equal subdivisions of this
interior, breaking ties to the right. Check the first halves
as one common interval and the second halves as another. For
any new origin in \([0,h/2]\), all second halves fit at common
columns in distinct full grid blocks. For origins in
\((h/2,h)\) use the first halves instead. The omission at each
end ensures complete grid blocks in both cases.

At width 31 with \(p=115318\) and two edits per row the
[tests](test_rank_block_rigidity.py) certify the following
simultaneous bounds before discarding rows.

| Edges | Block lengths | Rank at least |
|---|---|---:|
| 9 through 13 | 2048, 4096, 8192 | 8 |
| 1 through 14 | 4096, 8192 | 6 |

The check constructs the entire lap. An unsuccessful check
gives no upper bound, and the measurements give no growth rate.

    uv run --frozen pytest -q test_rank_block_rigidity.py
