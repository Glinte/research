# The first decrease of the last prime

Start inverse sweeps at a terminal state u || 11, with u Catalan of
width d. Run [reverse erasure](reverse-erasure.md) M on u. Emit 1
and discard a terminal singleton if present. Otherwise emit 0 and
take one inverse sweep I, allowing zeros forever at empty. Stop at
the **first excess of zeros over ones**. The output is D0 with D
a Dyck word, using 1 for an upstep. Let m be its semilength and z
the remaining prefix. In particular m≤d.

Form v by reversing D, complementing each bit, reading the result
as an occupancy word, then applying the [tail triangle](frontier-retention.md)
K. Thus with U the inverse triangle,

    W(c) = concatenation of 1^a 0 for entries a of c,
    D = reverse(complement(W(U v))),
    K(a,y) = (a,I K y),       U(a,y) = (a,U A y).

All maps take empty to empty. Write P(v) for the prime enclosing
v, and B(z)=I(z || 1). The **first decrease in length of the last
prime** happens at tick m+2. Its exact endpoint is

    I^(m+2)(u || 11) = B(z) || P(v).                          (1)

The last prime immediately before that tick has length m+2.
There is no intermediate terminal visit. If q is the first
positive inverse terminal time and a is the head of v, or zero
at empty, then

    q ≥ 3m+2−a.                                               (2)

The [implementation](terminal_release.py) reads at most 2d+1
erasure bits. It also advances directly from any nonempty inner
word to the next decrease. This gives an exact terminal return
and packed counter, with an unbounded number of decreases still
to account for. Below we characterize exactly which v occur and
obtain exponential bounds in both directions. The lower bound
allows arbitrary erodible sources. It makes no claim about how
many of them occur on any one packed lap.

## An update by prepending the arrival counts

Use [last-prime coordinates](prime-slices.md) x || P(y). When
y is nonempty, first compute w=I y. If w starts with one, release
one cell, giving B(x) || P(w[1:]). Otherwise remove all j trailing
ones from x, giving x', and use I(x') || P(1^j || w). These are
the [inverse cut transfers](tail-clock.md). A release is exactly
a decrease in length of the last prime. Between releases the left
word therefore executes M up to and including one zero per tick.

When |y|≥2 write it in [head and run coordinates](reflection-order.md)
using J(t)=A(t+e_first),

    y = (a,J^b(0,K T)),        U y = (a,R(b,T)),               (3)

with R(b,T)=U A J^b(0,K T) the [rotation map's collision](frontier-rotation.md).
The number b is the initial positive run length after the first
cell. Each J extends that run by one until the final position,
since the injection passes all positive entries. Equivalently
undo J by taking I and subtracting one at the head, until the
tail starts with zero. This preserves the suffix capacity bounds.
The remainder after that zero has deficit a+b−2 and satisfies
the same bounds. K and U preserve those bounds in both directions.
Thus (a,b) || T ranges exactly over Catalan words of this width.

When b=0 there is an immediate release and U of the new inner word
is (a−1) || T. Indeed I y = (1,a−1,I K T). For b>0 update the
three fields by

    (a+1, b−1, T)                          if j=0,
    (1, b+j−1, 0^(j−1) || a || T)          if j>0.            (4)

The first case follows by undoing one J. In the second case the
new tail must be

    1^(j−1) || (a+1) || J^(b−1)(0,K T).

Starting instead with (0,K(0^(j−1) || a || T)), the first j−1
injections give 1^(j−1) || (0,a,I K T). In fact each successive
leading zero consumes one injection, undoing one I farther right.
The next injection gives 1^(j−1) || (a+1,0,K T). The remaining
b−1 injections give the required tail.

Consequently stop on the first excess b of zeros in M on x,
reading nothing when b=0. Let e_0,...,e_k be the zero run lengths
before, between and after its k ones, including zero lengths.
Add a to e_0 and subtract one from e_k, doing both at the same
entry for k=0. Then

    U(new inner word) = (e_k,...,e_0) || T.                  (5)

Indeed each incoming group of j ones stores the previous head
and j−1 zeros in reverse order. A later zero with no arrivals
increments the head. Every nonrelease tick costs one zero and
changes b by j−1. At zero remaining b take the release tick,
subtracting one from the last head. The left output is B of the
remaining left word. For y=(1) just release immediately and leave
an empty inner word.

## Starting with two terminal ones

Suppose D starts with k ones. If m=0 use k=0. The whole source
then has k+2 trailing ones. Tick one produces P(1^(k+1)) at the
right and performs the first k ones and one zero of M on u.
For k=0 this prime releases on the next tick, giving (1).

Otherwise the fields (3) are (1,k,0^(k−1)). The rest of D0
is exactly the word required in (5), since the excess of ones
after the first tick is k−1. The m+1 zeros in D0 give m+1
growth or stationary ticks. There are m+2 cells in the last
prime by then because m cells have been removed from u.
For D=1 0^f_1 ... 1 0^f_m, the first k−1 values f_i are zero.
The head one restores the zero used at birth, and the final
subtraction removes the last zero in D0. Formula (5) gives
U v=(f_m,...,f_1), proving (1).

The [inverse potential](tail-clock.md) 2|v|−a decreases by one
each tick, plus an increase of 2j+h whenever j>0 singletons
are attached to the current nonempty inner word of head h.
Thus (2) holds with equality exactly when no attachment follows
the first release. If D is not a single mountain and ends in
a maximal block 1^s 0^a, there are exactly s successive releases
starting at this one. Indeed U v starts with a followed by
s−1 zeros then a positive entry. K preserves this zero run and
each immediate release removes one of the zeros. For a mountain
v is the packed root of width m, and the m remaining ticks all
release.

The operations in (1) or (5) take O(n²) coordinate work at total
width n. Even with many consecutive releases, the gaps terminate
by finiteness of the ordinary permutation and first-return
induction. The [counter](terminal_release.py) starts at all ones,
adds their durations and uses the parity of the number of gaps
for n≥2. It still costs O(n² p) coordinate work in the worst case.

## Exactly which inner words occur?

For fixed m, the possible v in (1), over **all** d, are precisely
those with the reversal of D0 in the [finite deletion language](mass-kernel-carrier.md)
L. This is because M on u reads exactly the forward erasure bits
of E u, for the [involution](reverse-erasure.md) E=D_particle A^d.
Conversely any witness of D0 stops at that exact prefix by the
Dyck condition. The language constructor gives an erodible witness
of width at most 2m+1. Apply E and append 11, preserving erodibility.
Thus whenever a v occurs, it also occurs on an erodible source
of total width at most 2m+3. There are O(1.73^(2m)) such v and
a witness, or a proof of impossibility, costs
O(2.4^m poly(m+1)) bit work.

In the [even sectors](paired-erasure-clocks.md) the source is
aligned and E u is staggered, allowing empty. The bits then occur
in equal pairs. Thus m is even, D is a doubled Dyck word, and
U v consists of pairs (2c,0) for successive entries c of a
Catalan word of width m/2. Test the paired language J on D00,
compressed to pairs and reversed. The exact same argument now
gives O(1.73^m) possibilities, erodible total width at most
2m+4 and work O(2.41^(m/2) poly(m+1)).

| m in ordinary units, or m/2 in pairs | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Ordinary count | 1 | 1 | 2 | 5 | 13 | 34 | 88 | 220 |
| Paired count | 1 | 1 | 2 | 4 | 10 | 23 | | |

For example v=(1,3,0,0) never occurs. The erasure requirement
can also be read as a restriction on the [pile schedule](mass-kernel-carrier.md#carrying-a-pile-to-the-last-site)
of D_particle v. The stall counts before its advances are
U D_particle D_particle v=U v, so the reversed test word is
a zero followed by that schedule.

For fixed d, the pair (v,z) uniquely determines u, since M with
the specified bits is injective even on the empty word with zero
padding. Thus the number of sources giving m is at most the count
of v times the Catalan number C_(d−m). For even sectors use
binom(3j,j)/(2j+1) at j=(d−m)/2, the size of one [sector](paired-layers.md).
Indeed one further zero after D0 determines an aligned residual
by the paired rule. Dividing by the respective total source counts
and using the factorial estimates gives uniform bounds

    Pr(m=k) = O((k+1)^(3/2) (1.73²/4)^k)          ordinary,
    Pr(m=k) = O((k+1)^(3/2) (1.73/sqrt(27/4))^k)  even sectors.

Here (d+1)/(d−k+1)≤k+1. These estimates concern uniform sources,
not the distribution at terminal visits of the packed root.

## Many releases reaching the entire width

Call m=d full. Equivalently M on u completes all deletions before
its zeros ever outnumber its ones. For n=d+2≥18 on the
[sixteen-site section](section-prefix-recognizer.md), either the
release is full or m≤d−16. Indeed the prefix marker for M cannot
stop at a positive width below sixteen just after emitting zero.
At its first deletion at width sixteen the actual ordinary state
starts with sixteen ones, as in the [reverse jump](reverse-erasure.md).
It discards the entire prefix before the next zero. For a full
release, membership in this section is equivalent to at least
sixteen ones in the final run of ones of D. Necessity follows
from the same argument. Conversely, just before these last pops
the actual trajectory has the required all-one prefix.

There are at least 2^floor((j−1)/2) distinct full inner words
on erodible sources for every j≥1, with d=j in the ordinary
construction and d=2j in the paired one. Here is an explicit
indexing by subsets of 1,...,floor((j−1)/2).

Run M backwards from empty, using units of e=1 or e=2 identical
bits respectively. A one appends a singleton and a zero applies
A subject to the result ending in zero or being empty. For successive
gaps g between selected indices, starting at index zero, do the
following on the current prefix w.

* Let b be the terminal bit of A^e w, using zero at empty.
* Append 2g−b units of ones, then process one unit of zeros.

For e=1 the b and the appended ones make an even number of ones
entering the tail sweep. For e=2 the prefix stays aligned. The
first sweep of the prefix ends in zero and the appended cells
become repeated (2,0). Sweeping k copies after the bit b gives a
terminal zero exactly for k congruent to b modulo two, since each
copy toggles the incoming bit. This proves legality in both cases.

There is room to append at least one final unit of ones to reach
j units in all. Pad the beginning of the backward word with zeros
at empty to read j units of zeros and one further bit zero. This
is the reversal of D0. Indeed every suffix of the part after the
padding has at least as many ones as zeros, since each internal
unit of zeros is followed by a positive run of ones. For pairs
one may pad with another zero and use D00. The lengths of the
runs before each internal zero unit recover g by rounding up
half their length in units. Thus all records are distinct. All
constructions preserve erodibility. For sufficiently large j,
forcing the first selected index to be 8 (4 for pairs) and all
earlier indices unselected also gives the sixteen-site section,
at the cost of a constant factor.

Run `python3 -m unittest test_terminal_release`. The checks include
direct decreases on every Catalan word through width nine where
the step applies, all gaps through width ten, packed counts through
width 21, the language counts in the table and both indexed families.
