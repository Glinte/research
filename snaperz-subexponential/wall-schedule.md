# A mass-labelled forest determines every packed site history

The [empty run formulation](empty-forest.md) removes the masses.
An ordered forest suffices to decode the lap, and the compressed
counting theorem needs just one bit per node.

The [through-mass schedules](wall-interior.md#indexing-the-physical-head-pulls)
give a tree of pulls rooted at each active pull of the last site.
Include **all** the children, even those with no head descendant.
Keep only the cut, through mass and ordered children at each
node. This recovers the full physical lap, including all
occupancies, from the ordered forest alone.

**Counting theorem.** Identify equal trees and give each
distinct tree type a symbol. Use straight-line grammars for
the lists of child symbols of each type and for the list of
root symbols. If G is their total size including type declarations,
the exact period and pulse count are computable **from n alone**
in \(\operatorname{poly}(n,G)\) bit operations. The proof gives
small grammars for the individual columns, so the deterministic
[local history counter](local-history.md) supplies discovery.
The [physical program](wall_schedule.py) also implements a
direct counter with a different bound and a literal test decoder.

An equivalent sufficient condition for subexponential work
in this theorem has two parts. Take B to be the
[branching number](wall-interior.md#schedule-languages-and-two-branching-criteria)
of the chosen tree of **positive** states, those with at least
one descendant at the head. Let Z be the total number of other
types plus the grammar size for the maximal contiguous blocks
of these other types in the lists above. Empty blocks cost
nothing. It suffices that
\[
                 B=o(n),\qquad 1+Z=\exp(o(n)).
\]
Neither growth estimate has been proved. A bound on B alone
controls the number of positive states but does not yet control
discovery.

Indeed the positive types are precisely the V distinct positive
states \((h,M,i)\) of the schedule automaton. Each state gives
a fixed tree by the cut rule. Conversely a positive tree
contains a head schedule determining the state by unique lifting.
There are at most \(nV\) positive occurrences in all the type
rules. A specified child state can have at most one parent per
target mass and occurs only once there by the induced walk
description. The root list contains each positive top state
once. Thus \(G=O(nV+Z)\) with shared rules, and V is
subexponential exactly when \(B=o(n)\). In reverse, from the
child and root grammars one can isolate the blocks between
positive symbols by cutting at these \(O(nV)\) positions.
This costs polynomial overhead in n and G.

## Physical order

Number sites from zero. At an active pull on cut h the effective
site \(h-1\) is one and takes a positive pile from h.
Let M be the mass through h, including this pile a.
Each node's children are the pulls at \(h-1\) strictly between
this pull and the next at h. Order them by time. Root the
forest at cut \(n-1\). At each cut use the p ticks beginning
at phase \(-h\) relative to the packed root. The first pull
has prefix \(U_h\) of mass h and pile \(n-h\). Here \(U_h\)
decodes h ones in the [marker code](peak-gap-code.md).
Its first child is the corresponding first pull one cut lower,
so no lists are split by the chosen phases.

Recall the [cut rule](wall-cut.md). Between pulls on a fixed
cut, site h clears, remains empty until offset D, then receives
b transfers from the left on consecutive ticks starting
at D, followed by g idle ticks before the next pull.
The physical pile on h can interact with the tail. The
quantity b is the pile that **would** arrive at the next pull
on the isolated prefix through h. The arrival time is
\[
                       L=D-1+b+g.
\]
The next prefix strictly before h has mass \(M-b\), whether
or not the tail changed the arriving pile.

### Compute the two clocks from tree shape and masses

The children all have mass M, except for a possible **last**
child of smaller mass r. Call that child reduced. Let k be
the number of children of mass M. Then
\[
 \begin{split}
 g&=D_{\rm reduced}-1 \quad\text{if present, otherwise }0,\\
 D&=2+\sum_{j=1}^k D_j+\sum_{j=1}^{k-1}g_j.
 \end{split}                                                \tag{1}
\]
At the head \(D=2,g=0\). For any node with a reduced child
\(b=M-r\).

Here are the timings from the
[child rule](wall-interior.md#indexing-the-physical-head-pulls).

* With k positive the first child occurs at offset one.
  Until the kth child's reentry every intervening lower
  run has a singleton and sends nothing above it. In
  particular \(b_j=1\) for \(j<k\). The kth child reenters
  at offset \(1+\sum_{j<k}(D_j+g_j)+D_k\). The first spill
  is one tick later. With k zero the first spill is at offset
  two directly.
* After b consecutive spills either the next upper pull
  occurs, or there is a lower pull with a positive upper
  site. In the latter case the reduced child occurs at
  \(D-1+b\), and its first reentry pulls the upper pile.
  This adds \(D_{\rm reduced}-1\) ticks before that pull.

This proves (1). Even an exponentially long list needs
only sums on its grammar and inspection of its last two
symbols. All physical durations have \(O(n)\) bits.

### Recover the piles with one register per cut

In postorder keep \(P_h\), the mass strictly before the next
pull at h, meaning on sites \(0,\ldots,h-1\) at that pull.
Initialize \(P_h=h\) and put \(P_0=0\). On entering a node
read \(a=M-P_h\). After all its children update
\[
 P_h\ \gets\
 \begin{cases}
 r &\text{with a reduced child},\\
 P_{h-1}+1 &\text{otherwise}.
 \end{cases}                                                \tag{2}
\]
Read \(b=M-P_h\) after updating. Site \(h-1\) just before
the **next** pull is zero in the first case, one otherwise.
Store one flag for this, initialized from the last cell of
\(U_h\).

For the first case the next upper pull is exactly at the
activation from a zero on \(h-1\). No further upper transfer
occurs after the reduced child, so the preceding mass is r.
Otherwise the site is already a singleton and the lower
feeding steps have finished. The sites strictly before it
now have the mass they will have at the next lower pull,
since there are no intervening lower transfers. This is
the current \(P_{h-1}\), including when the node has no
children. At h one the new value is always one. This proves
the register rule.

### Emit the column at site \(h-1\)

Each node emits L letters, beginning at its pull and excluding
the next. At h one this is \(1,M,M-1,\ldots,2\). For larger h
write the initial zero or one from the preceding flag.
The first child's incoming pile c is its mass minus the
initial \(P_{h-1}\) before processing any children. Every
further child pulls a singleton. Indeed intervening lower
runs either keep a singleton or pass every extra unit up.

* If \(k=0\), use \(c=1\) when there is no child. Write b
  more letters
  \[
       1+a-\max(0,t-q),\qquad 0\le t<b,\qquad
       q=b+c-a-1.
  \]
  The pull leaves \(1+a\). During the b spills to h there
  may still be a first stretch of q lower feeds, followed
  by decreases. The balance needed to finish at c gives q.
* If \(k>0\), for each of the k children write its incoming
  pile, then \(D_j-1\) zeros, then \(g_j\) ones for \(j<k\)
  or b ones for the kth. These are precisely the lower
  empty and singleton stretches.
* If present append the reduced child's incoming pile and
  \(D_{\rm reduced}-2\) zeros. The next upper pull occurs
  just before lower reentry.

For the terminal site use each top node's word
\(1\,0^{D-1}1^{b+g-1}\). Rotate each completed column by its
initial cut offset to start at the packed root.

## Why the grammars stay small

Fix a cut h and consider the list of **all** nodes at that
cut. It has a grammar of size polynomial in G by expanding
only to that depth. One occurrence emits its column block
using just the old flag, the old \(P_h,P_{h-1}\) and the
new \(P_h\). Given those values the block has a polynomial
grammar by the preceding rules. Repeated letters use binary
doubling. The internal list of full children uses a letter
substitution except at its two ends.

Each node acts on \(P_0,\ldots,P_h\) by a sequence of
updates (2). The actions of its child lists compose on their
grammars. The summary of each register is a constant or one
incoming register plus an offset. Tracking a whole vector of
values as context would be expensive. Instead give each
register its own index at the start of **each grammar rule**.
On an update to j copy the current index of \(j-1\), even
when the numerical value is reset to a constant. These dummy
indices suffice because the only actual dependency at a
nonconstant output is the indicated source.

Indices stay nondecreasing across registers, hence each
register's index is nonincreasing through time. For the three
observations \(P_h,P_{h-1},P_h'\) above, split a rule into
blocks on which the three source indices are fixed. There
are at most \(3h+1\) blocks. For each block keep its output
for at most \((n+1)^3\) choices of the **rule input** values
at these indices and both incoming flags. Invalid cases can
be omitted. The flag is reset on each emitted node.

For a concatenation rule retain the left child's index
triples and map the right child's triples through the left
child's final index array. Join equal adjacent triples.
For each resulting block the three input values determine
the needed left output blocks directly, and the needed right
input values by the left action's constants and offsets.
Concatenating their output blocks therefore costs polynomial
work. This proves the claimed grammar bound independently
for every site. By the local history theorem these grammars
need not be supplied to count from n.

## A direct physical counter

The program's `Schedule.count(n)` makes one memoized query
per distinct physical pull prefix through its pile. Let T
count those prefixes. From a pull sweep once and continue
until the next upper pull. At any lower pull recursively
find the lower entry and next lower pull, and their times.

* If the upper terminal is already positive, the answer
  occurs one tick before lower entry. Invert that entry
  once to obtain the earlier cells.
* If the upper terminal is empty, test one sweep from the
  lower entry. A terminal below two means a singleton run
  throughout, so jump to the next lower pull. Otherwise
  jump to the lower entry and resume ordinary sweeps.

The singleton test follows from the
[stack entry rule](wall-stacks.md#the-recursion). Outside
these lower calls only the first sweep and a run of at most n
transfers are needed. The unskipped lower calls for a given
parent have distinct prefixes. A repeat with the upper site
empty would exclude its return, and at most one final lower
call has the upper site positive and smaller through mass.
Thus the bit cost including lookups is polynomial in n and T.
Every query occurs on the physical lap by the cut rule, and
the child lists partition the pulls one cut lower, so none
are missed. The top loop accumulates both period and visits.

The method `forest(n)` merges the mass-labelled trees after
the physical search. The function `replay` checks the formulas
literally. Here the last column counts consecutive symbol runs
in the child lists, one list per type, and the root list.

| n | Period | Physical T | Positive V | Other types | List runs |
|---:|---:|---:|---:|---:|---:|
| 16 | 466 | 393 | 115 | 73 | 299 |
| 22 | 940 | 1,150 | 142 | 87 | 474 |
| 26 | 4,692 | 5,277 | 210 | 173 | 1,030 |
| 30 | 4,702 | 7,180 | 209 | 190 | 1,953 |
| 34 | 8,920 | 19,519 | 288 | 453 | 1,956 |

Run `python3 -m unittest test_wall_interior` to compare
the physical queries, the clocks and the reconstructed columns
with complete packed laps through width 24.

## Longer laps

The [reverse sweep census](wall_schedule_measure.cpp) also
measures the forest directly. In the
[aligned windows](wall-interior.md#measuring-without-constructing-wall-addresses)
retain all child symbols. At each pull intern its through
mass and complete reversed child list, comparing exact keys.
The low bit of each identifier indicates whether the tree
has a head descendant. Store repeated symbols with their
multiplicities. This takes one ordinary lap and \(n-1\)
extra sweeps.

The last column counts runs of identical zero-delay symbols
in the child lists, including the root list and using each
type's rule once. Each such run takes \(O(n)\) binary grammar
rules by doubling. Thus it gives an upper bound on Z up to
a polynomial factor. It may exceed the best grammar size.

| n | Period | Positive V | Other types | List symbols | List runs | Zero runs |
|---:|---:|---:|---:|---:|---:|---:|
| 35 | 201,661 | 3,685 | 34,132 | 132,800 | 74,672 | 70,610 |
| 43 | 2,232,314 | 58,801 | 706,323 | 2,445,702 | 1,467,508 | 1,404,305 |
| 47 | 21,589,350 | 550,939 | 5,834,808 | 23,119,003 | 13,161,194 | 12,569,148 |
| 50 | 439,822 | 10,882 | 88,767 | 538,265 | 279,014 | 267,354 |
| 69 | 1,125,011 | 23,012 | 255,603 | 1,396,598 | 861,411 | 837,115 |

    g++ -O3 -std=c++17 wall_schedule_measure.cpp -o /tmp/wall-schedules
    /tmp/wall-schedules --forest 35 43 47 50 69

The unit tests compare every output column to a separately
constructed forest through width 22 and at 26, 30 and 34.
