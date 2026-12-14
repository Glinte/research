# Requiring a change in amount and last site at the same tick

Use inverse packed time. On a positive transfer across cut l
record its amount F and the last site \(l+d\) of the entering
path. Count a previous transfers and d further transfers along
this path. Choose \(l<r\), and put \(e=\min(l+d,r-1)\).
For a radius b call the transfer eligible if \(a,d\ge b\).

A **conflict** between two intervals at a relative tick requires
eligible transfers in both, with
\[
                        F\ne F',\qquad e\ne e'.                 \tag{1}
\]
In particular at least one path stops strictly before \(r-1\).
The [width 49 example](rank-mask-centered.md#where-the-incoming-paths-stop)
shows the distinction between two separate inequalities and
their conjunction at one tick. We use both the
[endpoint replay](rank-mask-endings.md#replay-without-the-amounts)
and the [passage argument](rank-mask-passages.md).

## A necessary family on each strip

Assume sublinear mean log score of ordinary mask pairs at
distinct internal edges, but \(D=\max_h E(M_h,M_{h+1})\)
at least \(2^{\epsilon n}\) on a subsequence, for fixed
\(\epsilon>0\). There is \(c>0\) depending only on \(\epsilon\).
At these widths take an interval of at least cn left cuts l.
For every fixed b, all but \(o(n)\) cuts l of this interval
have the following property for some \(r>l+b\). Write
\(s=\lceil 2^{cn}\rceil\).

* There are at least s disjoint windows of equal length with
  identical observations of the masks
  \([l-b-3,l+b+1]\cup\{r\}\) and identical supports on
  \([l-b-1,l+b]\) away from the outermost ticks.
* Every two windows have a conflict at a common relative tick
  at least \(2n+3\) ticks from either end.
* Each window has at least s disjoint interior subintervals.
  For each subinterval there is a group of at least s of the
  windows, including this one, such that **every pair in the
  group** has a conflict inside this subinterval. The groups
  can change between subintervals. In particular every retained
  window has exponentially many different conflict positions
  against the rest of the family.

There is an extra distance condition. At every eligible tick
use either the tagged amount \((0,F)\) or the tagged last site
\((1,e)\), at will. Use a single blank symbol elsewhere.
Specify up to s such recordings per cut pair in advance, with
arbitrary choices at each occurrence, even using the rest of
the lap. The windows can be selected so that the words in any
two different windows, even using different recordings, have
edit distance at least s. Use unit insertions, deletions and
substitutions. This includes taking only amounts or only ending
sites on eligible ticks. The conflict conclusion does not assert
that each pair has s simultaneous conflicts.

The right cut can be taken within any sufficiently small
fixed fraction of n to the right of l, reducing c accordingly.
On an [open strip](rank-mask-open.md) in the rigid regime
there are no conflicts while all entering paths cross the strip.
Large edit distance of the amounts by itself cannot force (1).

## Why a conflict is necessary

Take an interval inside the common observations, with the
stated margins, and two windows agreeing on the initial row
of \([l,r)\) there. If there is no conflict on the interval,
all their masks on \([l,r]\) agree throughout the interval.

In fact the common supports determine whether an entry occurs
and is eligible. If it is ineligible, the short backward or
forward search in the endpoint replay gives the same size or
the same truncated last site in both copies. Otherwise the
absence of (1) means at least one of the two representations
agrees. Choose a common one for this tick. The tagged word so
chosen, the common observations and the initial row suffice
to replay all the masks in both copies. This argument allows
a different choice for every pair of windows.

## Many groups of compatible initial rows

Use the constants and construction in the
[common strip argument](rank-mask-passages.md#a-common-strip-in-many-windows).
Decrease \(\epsilon\) there as needed and write
\(Q=2^{\lfloor\epsilon n/128\rfloor},\,G=Q^{\epsilon/16}\).
Use the larger left mask bands here, still of fixed size. This
changes neither the cross-pair selection nor the alignment
argument. For one of two candidate cuts l, there are at least
\[
              2^{\epsilon n/2} Q^{-2} 2^{-o(n)}
\]
disjoint aligned windows with the common observations above,
including final support bits. The widths satisfy
\(\binom{n+r-l}{r-l}\le Q\). The observed time interval is
\([-4L,(Q+4)L)\) with \(L\ge Q(k+n+1)\), and each window has
at least G marked slots among
\[
                 [jL,(j+2)L),\qquad 0\le j<Q .
\]
A mark means the slot contains a first occurrence of a k-word
of the target masks \((M_h,M_{h+1})\), with \(l\le h<r\).
Thus the target words on the same slot number in any two
windows marked there must differ. The later mark would
otherwise occur in the earlier window. The same holds for
the whole interval \([0,(Q+1)L)\) in every pair of windows.

Fix the initial row at time zero relative to each window,
losing a factor of at most Q. By the replay argument every
remaining pair has a conflict. For a fixed slot number j,
a specified tagged word on that slot can occur in windows
marked there in at most Q ways, counting windows that use
**any** of the specified recordings. Indeed the starting row
of the slot has at most Q possibilities. At fixed row that
tagged word determines the target throughout the slot.

As in the [edit argument](rank-mask-passages.md#distance-on-the-remaining-current),
draw arrows from each window to every other window having
a marked slot whose word in some recording occurs in some
recording at a source slot displaced by at most Q ticks.
The outdegree is at most \(sQ(2Q+1)Q^2\), by choice of source
recording, source slot, displacement, destination slot and
destination row. Keep an independent set losing at most
one plus twice this factor. For sufficiently small c this
still leaves at least \(Q^{20}\) windows. Choosing at least
\(G/4\) marked slots spaced by four gives the claimed edit
distance, since fewer than s edits would copy one such slot
intact within the forbidden displacement.

Finally form groups by slot number j and the strip row at
its start, using just windows marked there. There are at most
\(Q^2\) groups. Repeatedly delete all windows in any nonempty
group with fewer than s remaining members. Each such group
can be used for deletion only once, so fewer than \(sQ^2\)
windows are lost. Each surviving window now belongs to a
group of size at least s at every one of its marked slots.
Within each group the replay argument forces a conflict for
each pair on that slot. Again select slots spaced by four.
This proves the claims for one of the candidate cuts. Any
positive fraction of failures would allow both candidates to
be taken from them, as in the passage proof.
