# Independent choices inside one packed orbit

Let M be the number of productive vertices in the
[chronological graph](rank-gap-leaves.md) of the packed lap,
and let p be its ordinary period. A separation between the two
growth rates forces a very particular pattern on that **same
lap**. It involves repeated long intervals, with the entire
history of a prefix fixed and several adjacent groups on its
right varying independently.

**Theorem.** Suppose \(M=2^{o(n)}\) and on a subsequence
\(p\ge 2^{\epsilon n}\) for some fixed \(\epsilon>0\). Fix
any integers \(h\ge1,\ m\ge2\). At every sufficiently large
width on this subsequence there are ranks
\[
             a_0<a_1<\cdots<a_h\le n
\]
and \(m^h\) disjoint intervals of L outputs each, where
\(L\ge\sqrt p\), with the following properties.

* The first \(a_0\) positions have exactly the same history on
  every interval. Their rows are all distinct within an interval.
* Each group \(a_{i-1}+1,\ldots,a_i\) has m different histories.
  All combinations occur, once each in the chosen intervals.
  Their positions are in the original coordinates.
* All the cuts \(a_0,\ldots,a_h\) stay free throughout each
  interval, ignoring a missing exterior. Each group evolves in
  isolation. A **single** period \(Q\le p^{1/32}\) works for
  every one of the \(hm\) group histories.
* The starting times are a constant plus the sum of h offsets,
  each depending only on the choice at that group. The first
  group can even have exponentially many choices if the common
  period is required for just m of its choices. Each additional
  choice individually still has period at most \(p^{1/32}\).

In particular, subexponential M together with the exclusion of
even one fixed size of this product would suffice for
subexponential counting by ordinary sweeps. For example, when
\(h=m=2\) it would suffice to exclude a square of four long
windows, with two independently varying right groups. One can
also restrict to windows selected by the graph as defined below.
The [phase choices across inputs](rank-gap-branch.md) do not
supply such a product within one trajectory.

A quantitative form is useful. If the graph has no such product
with h groups and m choices per group, then
\[
     \log_2 p \le C_h
          \big((mn)^h\log_2(2m(M+1))\big)^{1/(h+1)}.          \tag{1}
\]
Here absence refers to the basic m choices, with no requirement
of additional choices. The two unresolved issues are growth of M
and ruling out the products at some fixed size.

## Copies at offsets

Write \(w(x)\) for the width of a vertex x and \(l_x\) for the
number of cut-one leaves below it. Use the direction from a child
to its parent. The \(N(x,z)\) paths from x up to z correspond
to copies of x in the ordered leaf expansion of z. Each gives a
different start offset d in that expansion, since occurrences
of x cannot be nested and the child intervals partition their
parent interval. For concatenated paths the offsets add.

Recall the [leaf interval decomposition](rank-gap-tapes.md).
Through all \(l_x\) leaves the first \(w(x)\) positions are fixed
by x, and its exterior cut stays free. These prefix rows are
distinct in the interval. This is immediate at a leaf. Otherwise
the prefix ending at the **cut** of x evolves in isolation up to
a closing advance to a new maximum. Repetition would prevent that
first hit. The same distinctness applies to z.

On a copy of x inside z consider just ranks
\(w(x)+1,\ldots,w(z)\), called the strip of this path. Its row
at any common offset in the x interval distinguishes all the
paths. Indeed the full prefixes through \(w(z)\) are distinct
at the corresponding leaves of z, and agree through \(w(x)\).
Both exteriors of the strip remain free. At each edge of the
path the newly included ranks are precisely the right pieces
of the parent on its leaf interval. Thus the strip is a list of
independently evolving pieces over these \(l_x\) ticks.

Each normalized piece of r particles has an isolated period
bounded by \(\operatorname{Cat}(r)\le4^r\). Take the least common
multiple over the pieces of the path. This gives a period of
the positions on the copy, bounded by
\[
                         4^{w(z)-w(x)}.                       \tag{2}
\]
If the bound is at most \(l_x\), all the pieces have made a
joint revolution on the interval. Even the step across the
period seam is free at each separating cut because the independent
outputs return to the free initial configuration. Equivalently,
at the seam the left side stays strictly below the contact
threshold. Thus the strip itself repeats on its isolated orbit.
The same reasoning applies whenever the actual common multiple
fits. For shorter intervals we need only the periodic extension
given by the individual pieces.

## Finding a chain with many paths at each step

All logarithms in the proof have base two. Put
\[
      S=\log p,\qquad g=\log(2(M+1)),\quad
      s_0=S/4,\quad W_0=n,\qquad
      W_i=\frac{s_{i-1}}{16m},\quad
      s_i=\frac{s_{i-1}^2}{512m W_{i-1}} .
\]
We may assume \(s_h\ge 8(g+\log m)\), since otherwise (1)
already holds. Indeed \(s_i/W_i=s_{i-1}/(32W_{i-1})\),
so \(s_h=c_h S^{h+1}/(mn)^h\) for a positive constant depending
only on h. We use \(S\le2n\), so the s decrease and all the
chosen \(W_i\) are at least two.

Two path counting operations will be used.

1. With at least \(2^s\) paths from a fixed start to a fixed end,
   take the first vertex y on each path having at least \(2^{s/2}\)
   paths from the start. Fix the edge entering y, losing at most
   \(2g\) bits since there are at most \((M+1)^2\) choices.
   Before this edge each fixed tail from y can have fewer than
   \(2^{s/2}\) initial paths. Hence we can choose y with at least
   \(2^{s/2-2g}\) paths remaining above it. This works also
   with a formal start linked to every leaf and formal end
   above all sinks.
2. On a path family of width difference at most \(W_{i-1}\),
   split the integer ranks into B consecutive bins of at most
   \(\lfloor W_i\rfloor\) ranks each. Include both endpoint
   ranks. One can take \(B\le 4W_{i-1}/W_i\). Specify the
   first and last vertex in each visited bin, using empty
   markers for the other bins. At most \(2g B\) bits suffice.
   All intervening edges between bins are now fixed. If the
   family had at least \(2^t\) paths then **one** bin contains
   endpoints with at least \(2^{t/B-2g}\) paths between them.
   This follows by multiplication of the within-bin counts.

Start with all p paths. The first operation gives a vertex
with at least \(\sqrt p\) leaves and at least \(2^{S/2-2g}\)
continuations. Fix a sink at a further cost at most g. The
resulting pair has at least \(2^{s_0}\) paths. Pinning the sink
also removes the formal end.

Use operation 2 to find a pair \(x_0,x'\) of width difference
at most \(W_1\) and with at least \(2^{s_1}\) paths. The lower
endpoint has \(l_{x_0}\ge\sqrt p\). In general, given a pair
of width difference at most \(W_i\) and at least \(2^{s_i}\)
paths, first apply operation 1. In the remaining upper part
apply operation 2 with the next bin size \(W_{i+1}\). The
logarithm of the path count in the chosen bin is at least
\[
          \frac{s_i/2-2g}{4W_i/W_{i+1}}-2g
                    \ \ge\ s_{i+1}.
\]
This follows from \(s_i\ge8g\) and \(s_{i+1}\ge8g\). The
first bin selection has still more paths available. Retain the
whole lower segment up to the **start** of the chosen bin's
pair, so it has at least \(2^{s_i/2}\) choices. Drop the
unused tail above the chosen pair.

Continue until h segments have been obtained, taking the last
pair as the entire last segment. Thus for \(1\le i\le h\),
\[
 \log N(x_{i-1},x_i)\ge s_i/2,\qquad
          w(x_h)-w(x_{i-1})\le W_i .                          \tag{3}
\]
All combinations of paths on these successive segments are
valid by the unique backwards lift of the [root graph](rank-gap-root.md).
Taking \(a_i=w(x_i)\) gives the promised ranks.

## Aligning the choices in time

A choice on a lower segment changes the phase at which all
higher groups are seen. This is why a plain product of path
counts does not immediately give a product of rows.

Select paths starting with the highest segment and working
down. When reaching segment i take the least common multiple
of the periods of all already selected strips. By (2) and (3)
its logarithm is at most
\[
       2m(w(x_h)-w(x_i))\le 2mW_{i+1}=s_i/8
\]
if \(i<h\), and is zero for the top segment. Restrict segment
i to one residue class of its start offsets modulo this common
multiple. At least \(2^{3s_i/8}\) paths remain, so we can take
m of them. At the bottom we can retain the whole class before
choosing the m for the common period test.

In one occurrence of \(x_h\), start each interval at the sum
of its selected offsets relative to the first leaf. Its length
is \(L=l_{x_0}\). The history of group i is its chosen strip
shifted by the sum of the **lower** offsets. This shift is
fixed modulo the strip's period. Thus no other choice affects
its history. To check distinctness of the m histories, hold
the lower choices fixed and use distinctness of strips at
that common offset. All exteriors are free by nesting. The
common period across the chosen strips is at most
\(4^{m W_1}=2^{S/32}\). The extra bottom choices have the
same individual bound from (2). This proves the theorem.
