# A path on positive lifts one width lower

Use the [terminal-run](peak-gap-terminal.md) first returns and
the [marker contraction](terminal-recursion.md). This gives a
smaller path carrying all the canonical statistics. At even widths
every retained edge of color one disappears. The remaining smaller
first returns still require work.

## Splitting a vertex

Fix \(j,s\ge0\). On two copies \(c=1,2\) of \(V_{j+1,s}\) take
the internal involution \(F_c=R_{j+1,s,c}E_{j+1,s}\) with the weight
of its indicated threshold return. Cross to the opposite copy by
the zero-cost involution \(E_{j+1,s}\). Identifying the two ends of
each crossing with the end in copy one gives precisely the two
terminal-run involutions
\[
  J_1=R_{j+1,s,1}E_{j+1,s},\qquad J_2=E_{j+1,s}R_{j+1,s,2}.
\]
At \(s=0,n=j+3\) a unit of internal weight counts one sweep, and
in copy one also counts one terminal visit. The packed run starts
with the fixed edge of \(F_2\) at the all-one word of width \(j+1\),
weight \(2n-3\).

Retain just the vertices \((L_s(v),c)\) and write them as \((v,c)\)
for \(v\in V_{j,s}\). The two incident edges there are as follows,
using \(E=E_{j,s}\).

* An internal edge keeps its copy, has one plus the indicated lower
  cost and sends \(v\) to
  \[
   \begin{array}{ll}
     R_{j,s,2} E v & (c=1),\\
     T_{j,s} E v   & (c=2),\qquad
     T_{j,s}=\operatorname{Ret}_{V_{j,s}}
              (R_{j,s+1,1}R_{j,s+1,2}).
   \end{array}
  \]
  Indeed \(E_{j+1,s}L_s(v)\) is the bit-one predecessor of \(E v\).
  Apply the two threshold rules.
* The other edge starts with a crossing. Let
  \(w=M_s(v),\ \ell=m_s(v)\), the marker chain up to the first
  drop on \(L_s(v)\). This edge sends \(v\) to \(E w\), changing
  copy just when \(\ell\) is odd. Its duration is \(\ell-1\)
  with \(\lfloor(\ell-1+[c=2])/2\rfloor\) units in copy one.

For the second rule, crossing from a word \(x\) reaches a retained
vertex precisely if \(x\) takes a bit-one step. This again uses
the bit-one predecessor identity in both directions. Otherwise
either internal edge after crossing takes the marker step in one
tick. Thus the whole route has \(\ell\) crossings, with \(\ell-1\)
intervening internal edges of unit weight beginning in the other
copy. The last crossing lands at \(L_s(E w)\). Both rules give
involutions by retracing the indicated paths. The contracted edge
may cost zero if the very first step drops.

## Reading a full lap

Start with the specified packed loop. Follow alternating contracted
and internal edges up to and including the opposite loop, counting
loops once and other edges twice. A contracted loop necessarily
has even \(\ell\). Its route is palindromic because each successive
edge away from the starting vertex is determined by the previous
edge type. Its center is the fixed internal edge after \(\ell/2\)
crossings, a unit run in the starting copy for even \(\ell/2\)
and the other copy otherwise. The duration \(\ell-1\) already
counts the whole doubled route about this center. The number of
terminal runs of either kind is half the total number of expanded
internal edges with the same multiplicities.

For example, at \(n=34\) there are 3492 positive runs but only
103 retained vertices on this path. This counts vertices on the
path itself. It gives no comparable bound on the cost of computing
their edges.

## The even case

Use zero-based sites, aligned sector \(S_0\) and staggered sector
\(S_1\) from the [pair test](defect-front.md). At even \(n\ge4\),
the canonical path stays in copy two with \(L_0(v)\in S_0\) of
width \(m=n-2\). The all-one word satisfies this condition.

At \(s=0\), \(M_0\) is the threshold-one return, so \(\ell\) is
the time between successive positive terminals in the ordinary
width-\(m\) lap from \(L_0(v)\). It is even because \(S_1\) has
terminal zero. The end word \(L_0(E w)\) is the contact reflection
of that next positive-terminal row. This reflection preserves
each sector by the [rank test](cut-time-pair-path.md#physical-boundaries).

For an internal edge in copy two, \(u=E_{m,0}L_0(v)\in S_1\)
since the erasure reflection is the contact reflection after one
sweep. Thus \((u,2,0)\in S_1\) at width \(n\), using the new good
pair \((0,2)\) and the remaining unpaired zero. When the last
particle first reaches the terminal, the state is
\((R_{m,0,2}u,1,1)\). It belongs to \(S_0\), and so does its
prefix \(F_2L_0(v)\). This proves the claimed invariant.
In particular the visit count on each contracted edge is just
\(\ell/2\), and all internal edges in the reduced graph count no
visits.

The [implementation](terminal_recursion_path.py) returns the same
period, visit count, run count and opposite run as the original
two-threshold path. Run
`python3 -m unittest test_terminal_recursion_path`
for edge comparisons through \(j+s=6\) and canonical comparisons
through \(n=32\).
