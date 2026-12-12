# First returns with three bounded coordinates

Take the shifted [kernel dynamics](peak-gap-wide.md)
\(F=LS\) at residual width \(s\ge4\), with
\(d\ge1,\ q\ge0,\ N=d+q\). Assume \(s\) is **even** or
\(d\le3\). Keep the same threshold
\(T=(s-1)^2+N+\max(N-1,d+s-2)+s+5\). Set
\[
 H=(2s^2+5)T,\qquad
 \lambda=\operatorname{lcm}(d+1,N+d+1).
\]
Use the nested sections
\[
 C_2=\{\#(y_i<T)\ge2\},\qquad
 C_3=C_2\cap\{\#(y_i<H)\ge3\}.
\]

The factor \(d+1\) can be dropped from the least common
multiple if \(d=1\), and \(N+d+1\) if \(q<3\), since the
corresponding transfer routes are then absent.

**Theorem.** For fixed \(s\) as above, the first positive
return to \(C_3\) from a member of \(C_3\) is computable
in polynomial work in \(N\) and \(\log(M+2)\), where
\(M\) is the residual mass. It includes the number of
updates, ordinary duration, terminal counts, and sum of
terminal masses at full gaps. From any point of
\(C_2\setminus C_3\), the same algorithm finds the first
arrival to \(C_3\) or the primitive closed lap missing it.
At \(d=1,\ q\le2\) no residue data are required, so the
work is polynomial in \(s\) and \(\log(M+2)\) jointly.

At ordinary width \(k=K+s\) and mass \(m=K+M\) use any
certified kernel \(K\). The root is in \(C_3\), and at
most
\[
 \binom{s}{2}(s-2)\,T^2H\binom{M+s-4}{s-4}
\]
queries suffice for its primitive lap. Choose the three
bounded slots and their values, then the remaining
composition of fixed mass at most \(M\). Thus at fixed
even \(k\ge20\) with \(K=16\), primitive counting takes
\(O_k(m^{k-20}\operatorname{polylog}(m+2))\) bit operations.
This extends the [width-four argument](peak-gap-four-count.md)
to arbitrarily many unbounded slots. The bound still grows
exponentially or faster when \(m=k\) grows.

## One core step with two small entries

A point in \(C_2\setminus C_3\) has exactly two entries
below \(T\), called small, with all others at least \(H\).
Record the two small positions and values, and the residues
of every other coordinate modulo \(\lambda\). This is
a mode. At fixed total there are at most
\[
 D=\binom{s}{2}T^2\lambda^{s-3}
\]
modes, since one residue is determined.

For each mode its first \(C_2\) return satisfies one of
the following conclusions.

* Arrival in \(C_3\) is guaranteed.
* Two output positions and small values are fixed. The
  remaining outputs are a permutation of the large inputs
  plus constants, up to and including an output that might
  itself lie in \(C_3\). All weights are affine functions
  of the large inputs at fixed total.

Here and below, the constants and coefficients may depend
on the mode. First take one \(F\) step. It uses a fixed
permutation and shifts of absolute value below \(T\).
The old large inputs remain above \(T\). If the two small
inputs stay small this proves the second conclusion, even
without residues.

Otherwise one small label remains, by invariance of the
all-large rotation region. The other old small label \(z\)
now has value in \([T,2T)\). Take a complete symbolic lap
from the [transfer theorem](peak-gap-modes.md). This
restores the labels in at most \(2s^2\) steps. Even at
intermediate phases the old large labels remain above \(T\)
throughout this first lap because of the choice of \(H\).
Any early exit within the lap therefore comes from \(z\)
and is determined by the two small inputs.

If no exit yet occurs, zero net displacement is impossible.
It would put the point just reached from \(C_2\) on a
closed orbit outside \(C_2\), contradicting invertibility.
At even width the simultaneous transfer in the table has
zero net shift. This also holds at odd width for \(d\le3\),
since \(2\le t\le d-1\) then forces \(t=2,\ d=3\).
Thus the lap transfers an amount
\(\delta\in\{d+1,N+d+1\}\) between just two labels. Only
the donor can subsequently make a new crossing below \(T\).
If this is \(z\), the remaining length and exit phase are
fixed, with every other label transported by a fixed shift
and permutation.

Suppose the donor is an old large input \(u\). Write
\(u+c\) for its minimum value along the first exterior
lap, including the displacement in the initial \(F\)
step. The number of complete exterior laps before the
first failed lap is
\[
 1+\left\lfloor\frac{u+c-T}{\delta}\right\rfloor .
\]
This is affine in \(u\) on the mode, since
\(\delta\mid\lambda\). The donor's remainder and exit phase
are fixed. The receiver gains \(u\) plus a constant. If
the receiver is another old large input, \(z\) experiences
zero net shifts on complete laps and is below
\((2s^2+2)T<H\) at exit. This guarantees \(C_3\).
If the receiver is \(z\), it has replaced the donor,
so the remaining output labels are again a permutation
of the original large inputs plus constants.

The complete transfer laps have duration determined by
the mode and total alone, by the transfer theorem. Every
other fixed-length part has affine duration by the
first-coordinate clock. The terminal-one counts are fixed
on each explicit symbol and on the initial update. The
terminal maximum cannot occur, since at least two large
labels are present. Indeed throughout the explicit
injections and powers the lower bound \(T\) before an
update leaves each such label above \(s\). If the head is
one of them, include the unused head mass until saturation
as in the [terminal test](peak-gap-observe.md). The
terminal has then reset to zero, with the other large
label in an earlier slot. The exterior points never
contribute a full gap. The initial point contributes its
unshifted terminal mass exactly when all middle entries
vanish, decided by the mode. These facts give affine
weights for the whole return.

## Cyclic order

In fact every permutation of the \(s-2\) large labels
above is a rotation of their ordered list. An ordinary
sweep does not interchange two large labels, since the
only pull has a singleton left input. A reflection
\(D(a,v)=J^a(0,Dv)\) reverses the order of large labels.
Induct on the reversed suffix. If the head is large its
residual is placed last after saturation. Otherwise all
the tracked labels came from the suffix. The displacement
bound leaves these labels above one at every comparison.

Consequently \(F\) reverses the tracked labels twice,
with the possible exception of the head of the second
reflection's input word, which stays first. The resulting
order is cyclic. During an exterior route apply this
argument to all \(s-1\) nonsmall labels, through and
including the exit step. The [single-pair transfers](peak-gap-modes.md)
act between adjacent labels in this cyclic order. They
transfer between \(A,E\) or between \(A,B_2\) with
\(B_1\) small. Starting at a different phase preserves
this adjacency. In the case where \(z\) replaces an old
large donor, removing \(z\) at the start or the donor at
the end gives the same cyclic order after this substitution.

## Iterating the modes

While outside \(C_3\), the next mode is prescribed by the
current one, except that a large coordinate can fall below
\(H\) and end the passage. The [implementation](peak_gap_three.py)
records each encountered mode and its row and cumulative
weights. It checks for a return to the initial row, and
for triples of visits to a common mode, at indices
\(i,i+l,i+2l\), with
\[
 y_{i+2l}-y_{i+l}=y_{i+l}-y_i=v.
\]
Here indices count \(C_2\) returns. On a consecutive
stretch of single-update returns one may also make the
triple test ignoring residues, by the direct case above.

Within \(D\) steps either the passage ends or a mode has
repeated. Its loop acts by a shifted rotation of the
large labels. Repeating \(s-2\) times gives a translation.
Therefore \(O(Ds)\) steps suffice
to close the cycle, reach \(C_3\), or find a triple.
A triple with \(v=0\) would already have caused a return
to the starting row by invertibility.

For a detected triple with \(v\ne0\), the loop permutation
fixes \(v\) since it carries one copy of this displacement
to the next. At each intermediate phase, the same statement
holds with the corresponding permuted displacement. Thus
each coordinate at each phase, and each weight, advances
in an arithmetic progression for as long as all source
rows stay in the indicated modes. The residues are constant
along these progressions for a full-mode triple. The
direct case needs no residues. This reasoning applies
through the first arrival to \(C_3\), since only the
source of each step is required to remain in its mode.

For every phase of the first loop and every decreasing
coordinate with successive values \(a>b\), form
\(1+\lfloor(a-H)/(a-b)\rfloor\). There is a decreasing
coordinate by conservation of mass. Take the minimum
over these guards. This is the exact number of complete
loops before a source would be in \(C_3\). Sum their
weights by arithmetic progressions from the two observed
traversals. The resulting endpoint is either in \(C_3\)
or reaches it in less than one more traversal.
All numbers have polynomial bit length jointly in the inputs,
for example by the total number of compositions and the
per-update weight bounds. The table searches, loop sums
and [first \(C_2\) queries](peak-gap-wide.md) give the
claimed complexity.

Run `python -m unittest peak_gap_three_test`. The comparisons
cover direct translations at widths six and eight,
nested skips at width four, closed cycles, ordinary
wall counts and operands with more than 90 digits.
