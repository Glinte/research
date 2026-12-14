# Distinct middle words force independent rows

Let W be a finite binary word. Write E for the maximum of one
and the number of distinct length-d substrings divided by d, over
all positive d, without wrapping. Take any list of starts t for
which the rows
\[
                        W[t-m,t+2m)
\]
fit, with m positive. Let R be the number of **distinct**
middle words \(W[t,t+m)\).

**Lemma.** If the row rank over any field is r, then
\[
                   R\le (4E+1)\lceil E\rceil(r+1).
\]
In fact the rows with distinct middles can be partitioned into
at most \((4E+1)\lceil E\rceil\) groups. After removing the zero
row each group is independent **over every field**, using the
same partition. It suffices to use the ratio at length \(4m\)
and at lengths d with \(1\le d<m/E\), in the sense that any
\(E\ge1\) satisfying just those factor bounds works.

For [collision histories](rank-local-pairs.md) this converts
many different observations into a rank lower bound without
requiring those observations to occur at fixed spacings. The
margins will also allow small changes of timing.

## Templates

Take one representative row per middle word. Cover all length-3m
words of W by templates of length at most \(4m\), as in the
[offset argument](rank-offsets.md#a-linear-number-of-templates-at-one-scale).
Choose the earliest still uncovered word, save its start, and
keep the interval of length \(4m\) from that start, clipped
at the end. Count as covered the length-3m words inside starting
at offsets in \([0,m)\), wherever else they occur. Saved starts
are at least m apart. Each except
possibly the first gives m new length-\(4m\) words starting
between m and one position before it. Each such extended word
is a first occurrence since it contains the new word at a fixed
offset. The start ranges are disjoint, giving at most \(4E+1\)
templates.

Fix a template T, using the coverage rule with offsets in
\([0,m)\). Number T starting at \(-m\). The representative
rows have the form \(T[u-m,u+2m)\) with \(0\le u<m\).
Their middle words all lie in \(I=T[0,2m)\).
Write p for the least period of I.

## Two ways a dependence would force a shorter period

For \(p\ge m\), split the offsets u into \(\lceil E\rceil\)
bins of equal real width on \([0,m)\). Drop a zero row if
present. Suppose there is a nontrivial linear relation among
the rows in a bin. Let a and \(a+d\) be the least and greatest
offsets with nonzero coefficient. Then \(0<d<m/E\) since
distinct middle words require distinct offsets. Reading the
relation at column \(i-a\) in coordinates \([-m,2m)\) gives
\[
                    \sum_{j=0}^d c_j I[i+j]=0
                 \qquad(0\le i<2m-d),\quad c_0 c_d\ne0 .
\]
Thus a d-word determines both the next and the previous bit
where present. Among the first m starts in I two d-words
coincide since there are at most \(Ed<m\). Propagating the
equality to both ends of I gives a period smaller than m.

For \(p<m\), consider the infinite periodic extension of I.
Its least period is p since any smaller period restricts to I.
Different middle words give different residues of u modulo p.
Split the residues in \([0,p)\) into \(\lceil E\rceil\)
equal bins. The **middle columns alone** in one bin are
independent after omitting a possible all-zero middle. Indeed
a dependence with at least two terms gives a recurrence of
span \(0<d<p/E\) on the extension. Use the residues as shifts
and observe that the m columns include a whole period, so the
relation holds at all positions. There are fewer than p
different d-words since all phases occur inside I. Equal
d-words at distinct phases again give a smaller period.
If the middle is all zero then I is all zero by \(m>p\),
so this group has at most one representative and a nonzero
full row is independent on its own.

This proves the lemma. For example, taking t at successive
multiples of m gives at most \(2+(4E+1)\lceil E\rceil(3s+1)\)
different full m-blocks when the matrix of those blocks has
rank s. Indeed the three consecutive blocks in a row have
combined rank at most \(3s\), and at most two boundary blocks
are missed. The same bound holds on a grid with any origin.
