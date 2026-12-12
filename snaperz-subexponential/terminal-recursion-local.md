# Individual translations with an address-dependent margin

The [whole-period translation](terminal-recursion-translation.md)
uses the largest stopped clock of an entire suffix mass. A single
leaf query only needs the clocks of a few specific addresses and
their ancestors. This permits arithmetic translations even when
the stay interval is too short to fit a full suffix period.

Write \(T(x)\) for the original stopped clock of a leaf and set
\[
  B(x)=\max_{y\text{ a prefix of }x} T(y)
\]
using prefixes of its recursive name in the [one-particle
tree](terminal-recursion-growth.md). Include the leaf itself.
Fix a lower leaf \(p\) with \(g_p\) stays. For a suffix leaf
\(x\), abbreviate \([s,x]=(p,s+1,x)\) and call \((s,x)\)
admissible here if \(B(x)\le s\le g_p\).

**Local lifting.** For each admissible pair the physical state at
\([s,x]\) is the old prefix at time \(s-T(x)\) followed by
\(x\), with zero padding as usual. The initial stay count and
the height increment are exactly those of \(x\). To see this,
repeat the proof for the uniform margin. At a child numbered one
the backward excursion of its parent must fit. Its required
margin \(T(y)+d_y\) is the clock of the child itself. At zero
and at a number at least two the child rule either appends a
zero bit or uses only the available parent stays. Thus the
ancestral maximum suffices at every step.

If ordinary suffix states \(x,y\) are both leaves and \(y\) is
reached after \(a\ge0\) ticks, put
\[
                     t=s+a+T(y)-T(x).
\]
Whenever both endpoint pairs are admissible, those same ticks
carry \([s,x]\) to \([t,y]\). Indeed the whole physical interval
lies in the independent portion of the old stays. Its terminal
site motions are identical up to the fixed offset \(h_p\). By
the [stopped-clock inequality](peak-gap-stopped.md#3-two-nonnegative-clocks-and-their-exact-refinement)
one has \(t\ge s\).

## Ordinary and head successors

For the ordinary leaf successor use \(a=1+g_x+s_x\).
The inverse uses the same formula solved for \(s\). The
trajectory encounters no extra leaves, since a suffix of mass
at least two at its own site zero would have a pile of at least
two there.

For a head \(x=(i,b)\) use the ordinary duration to the next
head in the smaller system. This too gives the first such
successor in the full system. The number of leaves to the
next head is determined by \(g_i\) and \(b\). The initial
margin includes the prefix \(i\), so the lifted \(g_i\) is
exact. These formulas work without requiring that the margins
of all intermediate suffix leaves fit.

## Match labels

Suppose \(U_x\) has its slot at \((j,e)\) in the suffix
and closes at \(D_y\). Recall that slots are counted from one
after the stays. Put \(w=1\) if \(x\) is the last leaf and
zero otherwise. The match in the larger system is
\[
 m([s,x])=[t,y],\qquad
 t=s+g_x+s_x+d_y+T(y)-T(x),
\]
provided the following three pairs are admissible,
\[
                    (s,x),\quad(s+w,j),\quad(t,y).
\]

In fact the opening label \(U_{[s,x]}\) occurs at slot \(e\)
of \([s+w,j]\). Use the [lexical
rule](terminal-recursion-heads.md#slots-and-head-peaks)
recursively. Before the anchor is reached all the needed parent
stay counts agree by local lifting. A wrap occurs exactly when
the suffix has all last children. Then the next slot is in the
next child of \(p\), available because \(s+1\le g_p\).
This proves the location formula.

The internal row just after \(U_x\) has clock
\(T(j)-g_j-e\). From the other side of the lexical pairing
the same clock is \(T(x)-g_x-s_x-1+w\), trimming the final
contracted right edges and deleting a zero edge. At the root
the loop does not delete a bit, hence the correction \(w\).
The interval from \(j\) to \(y\) lasts
\(g_j+e-1+d_y\) sweeps. Substitution in the two-endpoint
formula gives the claimed \(t\), in particular \(t\ge s+w\).
The inverse match uses the same equation backwards, and the
lifted excursion has duration \(d_y\).

## Cost and checks

The [implementation](terminal_recursion_local.py) tries these
translations on shorter names, checking suffix validity recursively.
One can bound the attempted suffix masses independently of the
whole-cycle table. In particular no array of all leaves at a
trial mass is needed. A failure falls back to the [sparse head
rules](terminal-recursion-heads.md). There are at most linearly
many translation trials per key, plus the same disjoint peak
searches as before. Thus the previous conditional work bound
applies including the new validity and clock keys.

For instance, on a fresh count of width 28 with a whole-period
table through mass nine, the eleven cached head operations take
161517 distinct keys without the individual translations. With
them they take 36708 keys and there are 2674 additional suffix
summaries. These figures measure cache keys, which can still
outnumber the period of 7520. They give no asymptotic guarantee.

Run `python3 -m unittest test_terminal_recursion_local` for direct
all-leaf and inverse checks through mass eleven plus packed
statistics through width thirty.
