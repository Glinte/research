# A short period for hidden discharges on a strip of unit gaps

In the [last product check](rank-product-alignment.md#counting-the-packed-period)
a site with positive right support at both ends of an
episode can hide whether it discharges once or several
times. Under the conditions below the entire hidden word
has a period at most quadratic in the width, even with
varying lengths, arriving piles and first collision times.

## Two thresholds

Use an inverse Catalan trajectory of width n and site
\(1\le j<n\). Take a stretch of consecutive occupied
episodes, each preceded by a single empty tick between
it and the previous episode. Require this also at the
start, so the first empty tick follows a drop. Suppose
right support u at birth and T just after the drop are
one on every episode. Thus these are also consecutive
[visible episodes](rank-flux-tokens.md#results).

Write h for the initial pile, a for the number of ticks
before the first left collision, b for the remaining ticks,
\(m=a+b,\ m^*=a+h\). A discharge is a tick during the
episode with its right neighbor empty. Its amount is the
pile minus one. The final discharge is called the drop.
Let I be the bit saying there was more than one discharge.

**Theorem.** Fix \(r=1\) or \(r=2\). Assume

* On a sole discharge, both m and \(m^*\) are at least
  \(r+2\).
* Every multiple has exactly two discharges. The first
  is preceded by r right collisions, and the final amount
  is r. The pair \((b,h)\) is either \((2,2)\) or has
  both entries at least three.

Then the I word has an ordinary period at most
\((n-j)(n-j+1)\), with no trimming. If only one of the
two types of pair occurs, a period at most \(n-j+1\)
suffices.

This includes the following two classes of packed stretches.

* At any width suppose \(m,m^*\ge5\), with \(m=5\)
  exactly when \(m^*=5\), and \(a\le3\) on multiples.
  Use \(r=1\).
* At even packed width suppose \(m,m^*\ge7\), with
  \(m=7\) exactly when \(m^*=7\), and \(a\le5\) on
  multiples. Use \(r=2\).

Indeed if there are s discharges with right collision
counts \(\gamma_i\) since birth or the previous discharge
and final amount q, then on a multiple the
[amount formula](rank-visible.md#amounts) is
\[
                   a=\sum_{i<s}(1+\gamma_i)+q.
\]
Every \(\gamma_i\) and q is positive since \(u=T=1\)
and a nonfinal discharge always sends a positive amount
on these episodes. At even packed width \(\gamma_1\) and
q are even by the [alternating sectors](rank-gap-return.md#a-transition-determined-by-the-common-key).
Thus in either class \(a=2r+1\) and the minimum is forced.
The comparison with the lower endpoints for m and \(m^*\)
is exactly the comparison of b and h with two.

## Following a threshold to the right

We need a variant of the [column delay](rank-column-delay.md#the-delay-theorem).
Let site i have N successive runs separated by single
empty ticks with \(a\le1,\ m\ge r+1,\ m^*\ge2\). There is a
delay D, \(0\le D\le n-i-1\), such that
\[
              [m^*_t=r+1]=[m_{t+D}=r+1]
                        \qquad(0\le t<N-D).                 \tag{1}
\]

Here are the details for both thresholds. At a positive
pile x, if the left and right supports are L and U,
the next pile is \(1-L+xU\). An empty right neighbor
receives \(x-1\). When the run starts with U positive,
its only discharge is the drop, sending \(m^*-1>0\).
When it starts with U zero the first tick must have
\(a=1\) to continue, and the drop sends zero. Hence the
same initial U applies to the whole list.

If U starts positive, move one site right. Omit the
first run. Each remaining run has the same length,
starts one tick earlier and has \(a'=1\), since the
only tick with left absence is the preceding empty
tick. Its birth pile is the previous value of \(m^*-1\).
Thus the m list keeps its indices, and the \(m^*\) list
shifts one place forward. Repeat until only one run
remains or U starts absent. Let d count these moves.
All passed sites have a neighbor on the right. When
\(r=2\), so does the stopping site since a run of
length three or more with \(a\le1\) needs a right
collision. A terminal run of length two can occur with
\(h=1,a=1\). Hence for \(r=1\) use
\(d\le n-i-1\), allowing the terminal site. For \(r=2\)
one has \(d\le n-i-2\).

At a stop with U absent we have \(a=1\). For \(r=1\),
the run has length two exactly when \(h=1\), since at
the next tick the left support is one and U is
\([h>1]\). This gives \(D=d\). For \(r=2\), every run
has \(h\ge2\). One site farther right it produces a run
of length \(m-2\), with initial mass \(h-1\) and a zero
initial absence. The next right support at its birth
is \([m>3]\), and following its drop is \([h>2]\).
The bit persists until the next such birth. Therefore
\(D=d+1\) works. If only one run remains, one may take
\(D=d+1\) with a vacuous conclusion provided another
site exists. For a terminal stop at \(r=1\) use \(D=d\)
as above.

## Encoding the discharges at the successor

At \(i=j+1\) there is one run for each discharge at j.
More precisely, end a run just before each discharge
and group these runs according to the episodes at j.
An isolated empty tick separates the runs, since each
discharge sends a positive amount. At a multiple the
first discharge is before the first left collision, so
the first amount is \(h+r-1\). Following this reset,
the final string of right collisions has length
\(b+r-1\), comprising r gains followed by \(b-1\)
ticks with both neighbors present.

Write w for the previous episode's final amount, which
is positive even at the first episode because u is one.
The successor data for each group are

| Group | Successor m | Successor a | Successor \(m^*\) |
|---|---:|---:|---:|
| Sole | m | 1 | \(w+1\) |
| Multiple, first | \(r+1\) | 1 | \(w+1\) |
| Multiple, second | \(b+r-1\) | 0 | \(h+r-1\) |

Indeed the first run in a group starts on the preceding
empty tick of j. A second run starts with its left
neighbor already occupied.

Encode the central episodes by the following two binary
words of the same length N, one letter per successor run.

| Central episode | F | G |
|---|---|---|
| Sole | 1 | 1 |
| Multiple with \(b=h=2\) | 00 | 00 |
| Multiple with \(b,h\ge3\) | 01 | 10 |

F has a zero where the successor m equals \(r+1\).
G has a zero where the **next** successor \(m^*\)
equals \(r+1\), except at the last letter where there
is no requirement. Indeed \(w=r\) after a multiple
and \(w\ge r+1\) after a sole. This use of the next
entry avoids any condition on the amount supplied
before the stretch except positivity.

Thus (1) with \(P=D+1\) gives
\[
                 F_{t+P}=G_t\quad(0\le t<N-P),
                      \qquad 1\le P\le n-j.                \tag{2}
\]

## A delayed swap has quadratic period

We prove a word lemma for **any** sequence of groups
in the preceding table satisfying (2). Number positions
from zero and let \(x_1,\ldots,x_v\) be the positions
of ones in F. The corresponding positions in G are
\(y_i=x_i-e_i\), where \(e_i=1\) for the group 01 and
zero for a sole. Let \(c_i\) count 00 groups immediately
before this group, using \(x_0=-1\). Then
\[
                      x_i-x_{i-1}=1+2c_i+e_i.
\]
Let \(c_{v+1}\) count trailing 00 groups.

If \(N\le P\) the claim is immediate. Otherwise let H
be the number of F ones in the first P letters. By (2)
it also counts G ones in the final P letters and
\[
              x_{i+H}=x_i+P-e_i\qquad (1\le i\le v-H).
\]
If H is zero then either there are no ones or all
\(e_i=1\). In either case all central episodes are
multiples. When \(H=v>0\), \(N-P\le y_1\le x_1<P\),
so even the full length is below \(2P\).

Now \(1\le H<v\). By taking differences and reading
first the parity, then the remaining even part, we get
\[
        e_{i+H}=e_{i-1},\qquad c_{i+H}=c_i
                          \quad(2\le i\le v-H).
\]
Thus the e list has period \(H+1\). The c list excluding
both endpoints has period H. Extend both periodically
in both directions. The missing endpoint counts can be
covered by the periodic extension. At the beginning,
\[
   1+2c_{H+1}+e_{H+1}=x_{H+1}-x_H
           \ge x_1+1-e_1=1+2c_1,
\]
so \(c_{H+1}\ge c_1\). At the end,
\[
   1+2c_{v+1-H}+e_{v-H}=y_{v+1-H}-y_{v-H}
           \ge N-x_v=1+2c_{v+1},
\]
so \(c_{v+1-H}\ge c_{v+1}\).

The original central I word is therefore a factor of the
periodic expansion that emits \(c_i\) ones then the bit
\(e_i\) at each index i. One period of \(H(H+1)\)
indices has length
\[
          (H+1)\left(H+\sum_{i=2}^{H+1}c_i\right)
                    \le (H+1)P\le(P+1)P.
\]
For the inequality sum the x differences from 2 to
\(H+1\), whose total is \(P-e_1\).

If 00 groups are absent, all c values vanish and \(H+1\)
is enough, including the case \(H=v\). If 01 groups are
absent, e is constant and H indices give length at most
P for \(H<v\). For \(H=v\), the central word has at
most H soles and \((N-H)/2\) multiples. More directly,
the first and last ones in F equal those in G and lie
in \([N-P,P)\). Their span including both ones is at
least H. This gives \(N+H\le 2P\), hence length at most
P. This proves the theorem.

## Sharpness of the word argument

In the word lemma the quadratic order is necessary. For
an integer \(H\ge1\) take the periodic lists
\[
           c_i=[H\mid i],\qquad e_i=[H+1\mid i].
\]
Emit \(c_i\) groups of 00 then the group 01 if \(e_i=1\)
and a sole otherwise. On the infinite list summing H gaps
gives \(x_{i+H}-x_i=H+3-e_i\). Thus (2) holds with
\(P=H+3\), including on any finite sequence of these
whole groups. In \(H(H+1)\) indices the I word has
\((H+1)^2\) letters and \(2H+1\) ones. These two counts
are coprime. A shorter period of the infinite word
would force a nontrivial common divisor by taking the
greatest common divisor of the two periods. Two copies
of the displayed period already preclude every shorter
period by comparing cyclic shifts on the first copy.
This gives no claim of realizability by packed rows.

## What this rules out for counting

Consider the [delay test](rank-visible-splice.md#which-physical-delays-matter)
for \((a,I)\), using any width. On intervals of the kind
proved here a test window with \(k\ge8(n-j)(n-j+1)\)
cannot have both required least periods on its central
part, since the I period is too short. Thus long windows
meeting those period requirements must escape the stated
hypotheses, even if m itself has long repetitions.
This conclusion applies to the least-period requirement.
The [alignment scale](rank-product-alignment.md#a-sufficient-scale)
can still be large for periodic I if different phases
are linked.

## Checks

The [checker](rank-schedule-period.py) tests (2) and the
resulting period on 30,518 group and delay choices through
nine groups with \(P<N\). It also checks two periods of
the sharpness examples up to \(H=100\).

On literal packed laps it finds maximal eligible stretches,
compares F and G with successor data and follows the runs
through the stopping site, including single-run cases.
The last column counts stretches with both sole and
multiple discharges.

| Widths | r | Stretches | Central episodes | Multiples | Mixed |
|---|---:|---:|---:|---:|---:|
| 2 through 31 | 1 | 8,633 | 27,511 | 283 | 23 |
| 2 through 31 | 2 | 2,594 | 3,583 | 10 | 0 |
| 35, 36, 42, 50 | 1 | 74,272 | 290,379 | 258 | 39 |
| 35, 36, 42, 50 | 2 | 25,889 | 30,212 | 840 | 47 |

    python3 rank-schedule-period.py
    python3 rank-schedule-period.py 35 36 42 50 --depth 0
