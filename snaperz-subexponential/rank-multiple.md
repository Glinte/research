# Marking only runs with multiple discharges

At even widths there is a different sufficient condition for
the [visible counter](rank-visible.md). Instead of a mark
about the previous birth pile, flag the current run if it
discharges at least twice. This suffices for **both** the
predictions and the last-discharge check. Only the binary
gap check remains.

## What to measure

Use inverse time on the packed lap with the root first and
the return excluded. At site \(1\le j<n\) write
\(S_i=[x_i>0]\), using zero outside the row, and put
\[
  S=S_j,\quad U=S_{j+1},\quad A=S_{j-1}S,\quad C=SU .
\]
An episode is a positive run of S. Use these episode fields.

| Field | Meaning |
|---|---|
| z | Empty ticks before the episode, cyclically |
| a | Initial ticks without a left collision |
| b | Final ticks with a left collision |
| h | Pile at birth |
| m | Length \(a+b\) |
| Q | Nonsingleton indicator \([m>1]\) |
| I | At least two discharges, counting all episode ticks with U absent |
| u | U at birth |

On A flag the first one of each run with \(I=1\). Call
\(E_I\) the largest factor ratio of these individual
histories. As usual the ratio is at least one and takes
the maximum over positive lengths k of the number of
distinct nonwrapping k-words divided by k.

**Theorem.** From n alone the [counter](rank_visible.py)
takes deterministic \(\operatorname{poly}(n,E_I,L_G)\)
bit work for the period, midpoint bit and physical pulse
count, where \(L_G\) is the scale of just the
[gap test](rank-visible.md#the-bound) on visible episodes.
In particular one can take the ceiling of the joint factor
ratio of the two gap bits. We have no general subexponential
growth bound for either parameter.

The key step is recovering all the episode lengths in order,
including **where to put the ones** that C misses. We use
[successive additions](additive-layers.md) on three readings
of the stretches between flagged episodes. The first
addition determines whether one extra nonsingleton is
present. Its contribution to the second equation depends
on that answer.

## Three readings

Call grammars of size polynomial in \(n,E_I\) small. The
[phrase bound](local-history.md#4-bounding-the-number-of-phrases)
gives small grammars for each flagged A, hence also for C
alone, with the terminal exterior handled by zeros. Use the
[even-width rules](rank-single-even.md#what-c-alone-gives).

* Episodes correspond in order to A runs of lengths b.
  Selection \(a>0\) is equivalent to b even. Also
  \(Q=[b>1]\). The nonsingleton intervals are located by
  C alone with parity. It sees m, u and I there. On a
  singleton \(I=u=0\).
* Reflection reverses episode order, fixes a and I, swaps
  b and h and reverses the empty stretches. Hence the
  forward and reflected readings of the flagged A runs
  give respectively
  \[
               (R_i,b_i,I_i),\qquad (J_i,h_i,I_i),
        \quad R_i=z_i+a_i,\quad J_i=a_i+z_{i+1}.
  \]
  Here and below the reflected list is returned to the
  original episode order. Both know selection.
* A flagged episode is selected, since left support persists
  once present and a discharge then ends the episode.
  On **any** unflagged episode all ticks before the drop
  have U present. Thus \(u=Q\) and its drop sends \(a+h-1\).
  The next birth bit is \([h>1]\), because \(a>0\) implies
  h even and hence at least two. This uses persistence of
  U across empty ticks.

If there are no flagged episodes then the visible marks
are already known from A. Every selected episode has
\(u=1\). There is no last-discharge constraint at this
site. Otherwise make one record from a flagged episode
numbered 0 locally, exclusively, up through the next
flagged episode numbered l, inclusively. Thus
\(1,\ldots,l-1\) are unflagged. Use cyclic records,
including the case of one flag per lap.

The three separately small words now have one letter per
record.

1. The forward word gives \(b_0,(R_t,b_t)_{1\le t\le l}\).
2. The reflected word gives \((J_{t-1},h_{t-1})_{1\le t\le l}\)
   and the final selection flag.
3. C gives \(m_0\) and the ordered list of \(m_t\) for Q
   positions in the record. It also gives \(u_l\) and
   the time distances between successive Q endpoints from
   episode 0 through episode l.

As in the [visible proof](rank-visible.md#recovering-the-history-of-the-site)
one may name entire lists. Each join of a grammar completes
at most one list across its seam. Keep partial ends and
handle the cyclic join once. Neighboring records can be
adjoined with polynomial cost. Equations on vectors of
possibly very long lists are for a grammar **size** bound
only. A letter map can use the entire named list, and
any finite vector dimension is allowed in the theorem.
No counter has to expand the list.

## The possibly missing position

The forward word knows all Q positions. The reflected
word knows every Q position **except possibly the first
episode** in a record. In fact for \(2\le t<l\) the
preceding unflagged episode sets
\(Q_t=u_t=[h_{t-1}>1]\). Episode l is certainly Q, as
is episode 1 when selected. Let D be this guaranteed list
of Q positions, omitting episode 1 whenever it is ordinary.
Both A readings know D and l. If C reports r nonsingletons,
then
\[
                  \alpha=r-|D|\in\{0,1\}
\]
tells whether a nonsingleton ordinary episode 1 must be
prepended to D. In particular **numbering the Q slots
from the right** gives identical slot numbers on D in
all readings, regardless of \(\alpha\).

## Three equations

Use the [layer theorem](additive-layers.md) on the three
record words. Include common fields on two readings as
extra vector coordinates with opposite signs. The output
contains each separate term of each equation.

**First layer.** Use
\[
       \left(b_l-b_0+\sum_{t=1}^l R_t\right)
          -\sum_{t=1}^l J_{t-1} -(m_l-m_0)=0.              \tag{1}
\]
Indeed \(R_t-J_{t-1}=a_t-a_{t-1}\). Keep l and D on the
two A readings. Keep r and the list of distances between
successive Q endpoints on the forward and C readings.
The latter distances are sums of \(R_t+b_t\) between
endpoints. Thus the joint output knows all Q positions.
Accumulating \(m_l-m_0\) from a true initial length gives
\(m_l\) at each record. This total has polynomially many
distinct values since C determines each flagged length
as a letter.

**Second layer.** Use vector coordinates for Q positions,
numbered from the right and padded by zeros. For each
\(t\in D\) use the terms
\[
     \left(b_t-b_l-\sum_{v=t+1}^l R_v\right)
         +\sum_{v=t+1}^l J_{v-1} -(m_t-m_l)=0.               \tag{2}
\]
This is the same telescoping identity, starting inside
the record. Use the C term on **all** its r slots. On
the possible additional leftmost slot the forward term
is just \(b_1\) and the reflected term is zero. This
slot then sums to \(m_l\), since \(a_1=0\). Hence the
right side for the entire vector is zero except for
\(m_l\) in slot r when \(\alpha=1\), a function of
layer one. The reflected input uses zero beyond D in
both cases.

The C terms and \(m_l\) now give every nonsingleton length.
Put one at the other positions, including any missed
first episode. We know the full list of m, with \(m_0\)
also given by (1).

**Third layer.** Use one coordinate per episode with
the following two inputs and zero from C.
\[
          (R_t+b_t-b_{t-1})-J_{t-1}=m_t-m_{t-1},
                          \qquad 1\le t\le l.               \tag{3}
\]
The right side is now known. This attaches **all**
\(J_{t-1}\) to the previous result. Zero padding at the
right suffices here.

For successive Q positions i and j, including the initial
position 0, subtract \(m_{i+1}+\cdots+m_j\) from the
distance between their endpoints. This leaves
\(\sum_{t=i+1}^j z_t\). For \(i+2\le t\le j\) the
preceding episode is a singleton so \(z_t=J_{t-1}\).
Subtraction gives the remaining \(z_{i+1}\). Thus every z
is known and so is \(a_{t-1}=J_{t-1}-z_t\), then b from m.
Adjoin the next record for the last a. We have proved
that the record word of all \(z,a,b,I\) lists has a small
grammar.


## Recovering the visible mark

In the last conclusion whole lists are **names**. There
is no assumption yet that an arbitrary such name can be
expanded into a small joint grammar of its entries.

Apply the same size result in the reflected direction.
Indeed the readings exist there by the same hypotheses,
and the record boundaries are still the I episodes.
Reverse their order and use a neighboring record for the
endpoint changes. Thus a second small word gives the
lists \(z,a,h,I\) on our records. This uses the reversal
of the empty stretches, with the preceding z becoming
a following z.

Use the [three-reading lemma](rank-local-pairs.md#a-lemma-on-three-compressed-readings)
with the following fields.

* The first record word supplies the pair of fields
  consisting of \((l,D,z,a)\) and the ordered list of
  nonsingleton m values in the record. These two fields
  reconstruct the whole first record. Indeed the count r
  and D supply the missing positions, then \(b=m-a\).
* The reflected record word supplies the first field
  and all h values.
* C supplies the second field and \(u_l\).

The visible mark on the final flagged episode is
\[
             [l>1]\,[a_{l-1}=0]\,u_l .
\]
When \(l=1\) the preceding episode is flagged and hence
selected. Otherwise the preceding unflagged episode gives
\(u_l=[h_{l-1}>1]\). Thus either auxiliary word together
with the first two fields determines the mark. The lemma
attaches it to the full first record with a polynomial
factor bound. All unflagged selected episodes have
\(u=1\), so their marks require just the preceding run
parity.

Finally expand **only the original flagged A pieces**
with this one extra bit at the final run. Each record
determines the original A substring from the end of the
preceding flagged run through the end of the current
flagged run. Use the original grammar slice for one
occurrence of that substring and modify the one mark.
There are polynomially many record names. Unflagged
marks can be filled by a finite scan. Rotate at the root.
This proves \(E_v\le\operatorname{poly}(n,E_I)\).

The same expansion keeps I together with the visible
marks. The [visible birth rule](rank-visible.md#why-the-mark-gives-the-birth-information)
recovers the bit \([h>1]\) on each A run. Select just
\(b>1\) or \(h>1\) and read \((b,I)\) there. This word
has a small grammar. Its full factor ratio therefore
suffices for the [last-discharge fallback](rank-visible.md#two-fallbacks-for-the-last-discharge).
The gap test remains as claimed.

The [independent decoder](rank-multiple-check.py) evaluates
the three sets of inputs separately on short packed laps,
including records crossing the root. All even widths
through 36 agree with the scalar orbit. At width 36 there
were 45,463 records, including 34,180 consecutive pairs
of flags. In 10,327 records the first episode was ordinary.
It contributed an extra Q slot 1,114 times and was absent
from C the other 9,213 times.

    python3 rank-multiple-check.py

