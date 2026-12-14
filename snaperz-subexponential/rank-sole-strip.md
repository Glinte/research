# Sole-discharge marks can separate from plain masks

Consider the [even-width marked masks](rank-positive.md). At
a receiving site put \(A=LS,\ C=SU\) for the left and right
collisions. In an episode of S, a counts ticks before the first
A hit and b counts the remaining ticks. Mark that first hit
on C when \(a>0\) and there is **only one discharge**, meaning
only one C zero in the episode. Write B for this mark bit,
zero everywhere else.

For every positive k there are eleven consecutive columns
of an open cyclic strip with the following properties.

* Every plain mask and every cut surplus has a concatenation
  grammar of size \(O(k)\). This holds even for A carrying
  its own marks at the first hit when \(a>0\) and the birth
  has U positive.
* At the center B itself has a grammar of size \(O(k)\),
  yet the factor ratio of \((C,B)\) is \(\Omega(2^k)\).
* Even **one bit from each side per visible episode** can
  have this separation. Pair the parity of b with the bit
  saying that the first discharge is on the third tick.
  Their joint factor ratio is \(\Omega(2^k)\).
* In a second family B alone has factor ratio \(\Omega(2^k)\),
  still with the first property's small grammars.

All joins satisfy the inverse dynamics and alternating sectors.
All twelve cuts attain zero surplus and satisfy packed rank
reflection with a common clock. The strip has open boundaries
and fails one more extension to the left. The comparison for
packed laps is still open.

## Five pieces

Shorten the [94-tick construction](rank-column-left.md) to
90 ticks and vary the first episode. Take ticks 0 through
89, with the center a right member on odd ticks. The four
episodes are each preceded by 13 empty ticks. Write h for
the birth pile and v for the a initial U bits. On the final
b ticks U is \(1^{b-1}0\).

| First episode type | a | \(h=b\) | v | Sole mark on C |
|---|---:|---:|---|---|
| \(P_0\) | 0 | 9 | empty | none |
| \(P_1\) | 5 | 4 | 11111 | tick 18 |
| \(Q_0\) | 7 | 2 | 1101111 | none |
| \(Q_1\) | 7 | 2 | 1111011 | none |
| R | 5 | 4 | 11011 | none |

| Following episode | a | h | b | v |
|---|---:|---:|---:|---|
| Second | 5 | 10 | 2 | 11110 |
| Third | 5 | 2 | 2 | 01110 |
| Fourth | 5 | 2 | 10 | 01111 |

Across each empty stretch U equals its value at the next
birth, and L is one just on the two ends of the stretch.
On occupied ticks L equals A. Start the incoming surplus
at 10, subtract h at each birth and add one at each A hit.
Run the pile from h by \(x'=1-L+xU\).

All center episodes are visible, with the same four lengths
\(9,7,7,15\) in each piece. The first one starts on tick 13.
Both P types have identical C. Their A runs have different
parity and only \(P_1\) has a mark. Both Q types have
identical A. They differ on C by moving a discharge between
ticks 15 and 17. R has the same A as \(P_1\) and its early
discharge removes the sole mark. The three following episodes
always have multiple discharges.

## Simple parts and a difficult pair

Let \(p=2^k+1,\ q=p+2,\ N=pq\). Index N groups from
\(-(N-1)/2\) through \((N-1)/2\). In group i put
\[
             Q_c\ P_m\ Q_{1-c},
       \qquad m=[p\mid i],\qquad c=[q\mid i].
\]
The three pieces together last 270 ticks.

Cuts up to and including the one immediately left of the
center depend only on m. Cuts to its right depend only on
c. This holds for the mask and surplus at each cut, and
for the A marks in the first property above, as checked
below. The central sole mark B depends only on m. Each
separate word is periodic with one exceptional group in
each period. Binary doubling and a rotation cost
\(O(\log N)=O(k)\) grammar rules. Restricting A marks to
consecutive selected episodes is a finite scan using the
preceding run parity.

The marked C group determines m from the middle piece's
mark and c from the first piece's early discharge. So does
the list of twelve pairs of b parity and third-tick discharge
bits. Indeed the four episode boundaries per piece are fixed,
and the two Q types differ on that third-tick test. This
test is readable from C, which locates nonsingletons by its
[left-tick runs](rank-single-even.md#what-c-alone-gives).

Every q consecutive groups reveal both starting residues,
since they contain a multiple of each modulus. As p and q
are coprime, the \(N-q+1\) nonwrapping starts on group
boundaries give distinct factors of length \(270q\) on the
tick clock and \(12q\) on the episode clock. Dividing by
these lengths proves both lower bounds.

### The mark itself can be difficult

Instead use one piece per index i. Take R at multiples of
q, \(P_0\) at the remaining multiples of p, and \(P_1\)
elsewhere. The right cuts have the period-q description.
The left cuts have the period-p description with just one
exception at the common multiple zero. The same grammar
bounds apply by splitting there.

The mark at tick 18 is absent exactly on the union of the
two sets of multiples. From any \(2q\) consecutive pieces
one can recover both residues. Among absence positions,
the true class modulo p occurs at least twice. All other
classes occur at most once since the multiples of q in
the window have distinct residues modulo p. Exchanging
p and q works too, since the window length is at most pq.
This gives \(N-2q+1\) different length-\(180q\) factors
of B alone at the aligned starts.

## Checking the surrounding columns

The [checker](rank-sole-strip.py) uses six predecessor steps
and four successor steps. For a predecessor y put \(h+1\)
just before each birth of the current column. On empty
stretches of length greater than one put one on the first
tick. All other empty ticks have y zero. On the occupied
ticks numbered from zero set \(y=L(1+\min(H,t))\), where
H is the next birth amount for a following unit gap and
zero for longer gaps. Obtain the preceding support from
the update when y is positive. When y is zero use one if
y is positive at either adjacent tick. This is the
[predecessor rule](rank-positive-strip.md#the-surrounding-columns)
including unit gaps after an initial left absence.

For successors use the [right support table](rank-column-left.md#going-right)
with every listed tick from 20 onward moved four ticks
earlier. For a Q or R piece with extra discharge on tick
t insert one more zero at \(t-r\) on row r of the table.
Run each new column from an empty tick using its known
left pile and right support.

The checker compares all 25 ordered joins and verifies
the inverse equations, supports, cut surpluses and parity
using the [original local tests](rank-column-left-check.py).
It verifies concatenation of the marks and episode lists.
All tests for one such record span at most 90 ticks. On
the left of the center changing the position of an early
discharge at fixed a has no effect. On the right changing
the P type has no effect. The center's own A mark depends
only on a. The maximum surpluses in cut order are
\[
               16,15,14,13,12,11,10,17,28,39,40,41 .
\]

### Reflection

Use the middle P piece at index zero as the origin piece
for the first construction and R at index zero for the
second. Negating the piece index preserves P and R types
and swaps the two Q types. For a cut r relative to the
center let \(D_r\) be the surplus above the absolute cut
index. For each tick t of one piece the checker verifies
\[
   D_r(t)\ge d
   \quad\Longleftrightarrow\quad
   D_r^{\rm mirror}(24-t+r+d)\ge d,\qquad 1\le d\le41 .
\]
Negative arguments reach the preceding piece. All choices
of that piece are tested. The surplus bounds cover the
remaining d. In packed coordinates take even central
index J, \(n-J=50\), and time zero 37 ticks into the
origin piece. At global tick T and rank \(J+r+d\) the
displayed reflected tick is \(J+r+d-n-T\), the
[packed particle rule](support-mirror.md#what-one-edge-sees).
The support emissions also agree at both exterior edges.

For the discharge reflection keep the preceding and
following empty lengths on first and last discharges
respectively, together with gain count, preceding C run
length and amount sent. Reverse and swap the two empty
lengths and the last two fields within each record. At
each site every piece's list has the same suffix F.
The reflection is F followed by the mirror piece's list
with F removed. In site order these lengths are
\[
                      10,4,13,10,10,4,7,4,4,4,2 .
\]
The lists concatenate on all joins, so the complete lists
match up to rotation.

Finally, site \(-6\) in every piece has pile two on tick
39, one on ticks 40 through 47, zero at 48 and eight at
49. The positive left neighbor required at 40 could have
pile at most one by zero incoming surplus. At its right
tick this forces its own left neighbor to be present,
persisting through the overlap. Thus the pile stays one
and cannot send eight at 48. This rules out a further
left extension with the present data.

The checker also counts both families' indicated factors
for \(1\le k\le5\).

    python3 rank-sole-strip.py
