# An ordinary XOR test without adjacent comparisons

Write \(S_i=[x_i>0]\), \(M_i=S_{i-1}S_i\) on inverse ticks
of the packed lap. Let E denote cyclic factor score, the
maximum number of distinct length-k factors divided by k.
Put
\[
  Q=\max\big(\{1\}\cup
     \{E(M_i\oplus M_j):1\le i<j<n,\ 2\le j-i\le14\}\big).
\]

**Theorem.** At both parities
\[
           \max_{1\le i<n-1} E(M_i,M_{i+1})
                            \le\operatorname{poly}(Q).
\]
Thus \(\log Q=o(n)\) suffices for deterministic subexponential
counting from n alone by the [two-mask theorem](rank-local-pairs.md).
The tests are separate, ordinary, unshifted binary comparisons.
No reflections or adjacent pairs need to be tested. The growth
of Q and the sufficiency of a small **average** over ordinary
comparisons alone remain open.

## Removing a simultaneous complement

On six consecutive internal masks suppose each tick is given
up to a simultaneous complement. One extra preceding tick of
the same data and one final bit resolving the last tick suffice
to recover the whole six-mask word. This is a local statement
about inverse dynamics, valid also on other Catalan cycles.

Number the six edges locally from 1 through 6, so that
\(M_i=S_{i-1}S_i\). Use a minus for the preceding tick and a
prime for the next. Two facts will be useful.

* If \(M_i=1\) then \(M_i'=M_{i+1}\) for \(i<6\), since a
  hit continues exactly when the next site is occupied.
* If \(x_i\ge2,\ S_{i-1}=0\) then \(M_{i+1}^-=1\) or
  \(M_{i-1}^-=1\). Indeed if i was occupied it needed its
  right neighbor to stay above one. Otherwise the pile was
  born from a positive left neighbor that dropped, forcing
  the earlier hit at \(i-1\).

Compare two copies on three successive ticks. Suppose the
middle readings are complements and the last readings agree.
By the first fact their common next mask satisfies
\[
                      M_i'=[M_i=M_{i+1}],\qquad 1\le i\le5.
\]
No mask row contains 101 since the two hits force the middle
hit. Thus the middle row contains neither 101 nor 010, using
the other copy. A transition at a pair \(i,i+1\) for
\(2\le i\le4\) would therefore give 101 on the next row.
Consequently \(M_2,\ldots,M_5\) are constant. Work in the
copy where all four vanish, so \(M_2'=M_3'=M_4'=1\).

Here \(M_3^-=M_4^-=M_5^-=0\), and \(M_2^-=1\) is possible
only if \(M_1=1\). Indeed if the preceding readings agree,
a preceding hit at any of the first five edges forces
agreement now on that edge. If they are complements, the
first fact in the two copies gives
\(M_{i+1}^-=M_i\) for \(1\le i\le5\).

If \(S_3=0\), then \(S_4=1\) since site 4 is positive on the
next row. Hence \(S_5=0,\ M_6=0\), giving \(M_5'=1\).
Filling site 5 needs \(x_4\ge2\), impossible by the second
fact. If \(S_3=1\), then \(S_2=S_4=0\) and filling 4 needs
\(x_3\ge2\). The second fact forces \(M_2^-=1\), so
\(M_1=1\). But then site 1 drops since 2 is vacant, contrary
to \(M_2'=1\).

This rules out disagreement followed by agreement. Working
back from the supplied last bit proves the claim. Five masks
do allow such a three-tick ambiguity in local dynamics, as
checked below.

## Reading an individual mask from XOR scores

We use two score bounds. If the scores of X, Y and their
XOR are at most Q, the [first disagreement lemma](rank-block-breaks.md#counting-first-disagreements)
bounds \(E(X,Y)\) by a polynomial in Q. The
[neighborhood lemma](rank-mask-bidirectional.md#a-bound-using-neighborhoods-in-a-graph)
bounds a target score polynomially in the edge scores on a
fixed graph if every vertex plus its neighbors recovers the
target up to constant ambiguity with constant margins.

Take \(n\ge30\) and fix an internal edge h. On one side of h
there are at least fourteen further internal edges. On this
side choose the two blocks at distances
\[
                     2,\ldots,7\qquad\text{and}\qquad9,\ldots,14.
\]
Use the twelve words \(X_i=M_h\oplus M_i\) as vertices of
a complete bipartite graph between these blocks.
Each edge has joint score polynomial in Q, since
\(X_i\oplus X_j=M_i\oplus M_j\) is also a tested comparison.

At any vertex, the six neighbors give a full block of six
masks, complemented together precisely on the ticks when
\(M_h=1\). The previous result recovers \(M_h\) up to
two possibilities with a one-tick margin. Hence
\(E(M_h)\le\operatorname{poly}(Q)\).

Finally apply the first disagreement lemma to each pair of
masks at distances two through six. Their separate scores
and their XOR scores are now bounded. The
[missing-mask interpolation theorem](rank-mask-interpolation.md)
gives the claimed bound on adjacent pairs. The finitely many
smaller widths cost an absolute constant.

## Checks

The [local test](test_rank_mask_orientation.py) enumerates
all three-tick readings on six consecutive edges. Initial
piles may be truncated at three since values at least three
give the same supports over two inverse updates. Indeed after
one step all new values truncated at two agree, sufficient
for the next supports. Outside cells can be padded by zeros.
The test obtains 1,114 different readings and no offending
pair. On five edges there are 448 readings and one unordered
pair violating the three-tick assertion. It also checks the
geometry of both choices of blocks.

    python3 -m pytest -q test_rank_mask_orientation.py test_rank_mask_interpolation.py
