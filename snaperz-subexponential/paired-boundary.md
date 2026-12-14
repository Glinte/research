# Position-dependent conservation laws see only insulated prefixes

On the [paired tape](paired-layers.md) give each bond window of
length at most r an arbitrary table in an abelian group. The tables
may depend on **absolute position**, phase and width. Sum their
values, with a possible constant per phase. Assume conservation
across a row in either phase on every 2-Dyck tape with m marks.

**Theorem.** For \(m\ge100(r+2)\) such a sum is constant on all
tapes where each mark j, numbered from zero, at some time attains
site \(3j\). This includes the packed orbit. More generally the
sum depends only on the first \(44(r+2)\) bits and phase. A
different value from the packed one requires three permanently
vacant sites in that prefix insulating an earlier component.

The local tables need only be conserved on this one width. The
conclusion applies to the contact condition because attaining
\(3j\) means that ordinary rank \(2j+1\) reaches its maximum
\(2j\), by the paired decoding and retiming. On the packed lap the
ordinary all-ones phase supplies every such rank, at possibly
different times on the paired tape.

There really are boundary charges. At \(m\ge4\), membership of the
first nine bits in the set

    110010000    101100000

is invariant under both rows. One row fixes each word and the
other exchanges them. The third mark never reaches site six, so
the bond across sites eight and nine remains disabled. Involutivity
then gives conservation of the indicator on all inputs. This is
why the position-dependent version has a different conclusion from
the [periodic-table theorem](paired-autonomy.md). Its hypothesis
also requires conservation. Arbitrary position weights with a
nonlinear update could encode a whole tape as a single integer.

## A local test without translating the window

Use \(L=r+2\). Remove each table's value at the zero window,
absorbing it into the phase constant. Write Q and Q' for the
two sums before and after the row, extending their formulas to
finite strings. Suppose four test strings \(w_{ab}\) lie in
\([s,s+2L)\) with \(24L\le s\le3m-24L\). It suffices that their
masses be \(A_a+B_b\) for integers in \([0,2L]\). Their mixed
difference of Q equals that of Q' on their images.

Indeed, put \(H=\lceil(s+4L)/3\rceil\). Use H packed marks
starting at zero, then packed groups of \(2L-A_a\) and
\(2L-B_b\) marks starting at \(H+2L\) and \(H+6L\). Put
\(m-H-4L\) packed marks at \(s+4L\). These choices work because
\(H+10L\le s\) and \(H+4L\le m\). Every mark from rank H up to
the last group lies at or before \(3H\), and the last group starts
at or before \(3H\) too. Thus each completed tape is legal.
Between groups and around the test there are at least \(2L\)
empty sites, leaving at least \(2L-2\) after one row. No table
meets two groups. The mixed differences cancel the extra groups
separately since each depends on at most one choice. Conservation
gives the claimed identity on the isolated tests at their actual
positions.

## Removing the interior

Expand each table by inclusion and exclusion as a sum of coefficients
times products of sets of bits. This works over any abelian group
since a product is either zero or one. A coefficient on a set U is
the mixed difference over U with every other bit zero.

For \(s=r,r-1,\ldots,1\), put \(b_s=24L+16(r-s)\). In each
phase every nonzero coefficient wholly in
\([b_s,3m-b_s)\) spans at most s bonds of that phase. Initially
this follows from the window assumption. For the induction, on words
zero outside this interval the sum is already of range s. Use
[the three endpoint tests](paired-autonomy.md#removing-a-bond-from-the-range)
at any s-bond window meeting the two extreme bits of a proposed
coefficient wholly in the next, smaller interval. The tests vary
disjoint input parts, so the mass condition above holds. They use
the same physical sites on both sides, without any translation
of a table. They show that every mixed difference of the two end
bonds vanishes. Taking further differences of the intervening bits
kills the proposed coefficient.

Here is the margin check for this induction. Completing the two
extreme bits to whole bonds adds at most one site on each side.
Each test uses at most \(s+2\) input bonds. Relative to the
queried window the test and its image extend by at most four sites
on each side, including the preceding control bond, the possible
extra last bond and the change of tiling. The chain of applications
is at most three deep, from step 3 through step 2 to step 1. Thus
the margin of 16 sites suffices throughout, even for the uses of
the result on the opposite phase.

Now use [the unary tests](paired-autonomy.md#the-two-staggerings-force-equal-weights)
at every interior index, staying 16 sites inside the last interval.
The final two-singleton test uses two empty strings, whose placement
on opposite diagonals gives masses of the form \(A_a+B_b\).
Thus only a common single-bit weight remains there in each phase.
Subtract this weight times the total mass, absorbing its value on
legal tapes into the phase constant. Any remaining coefficient
reaches outside that interior and spans at most \(2r\) sites in
the original formula. Since \(b_1+16+2r\le44L\), the charge on
legal tapes now has the form

\[
          c_p+F_p(\text{first B bits})+G_p(\text{last B bits}),
          \qquad B=44L.
\]

Normalize F at the all-one prefix and G at the all-zero suffix
to zero. A row at the packed tape shows the phase constants are
equal. Both boundary terms are separately conserved. Indeed, any
legal first \(B+2\) bits and legal last \(B+2\) bits can be combined
by packing the remaining marks just after the prefix. There is
room since \(2(B+2)<m\). The first new mark is placed at the
earliest possible site, and the suffix ranks have not changed.
These two contexts suffice for the two output windows. Fixing
either context to its packed value isolates the other.

## A suffix charge is constant

Suppose G depends only on sites a and later in both phases. Take a
legal suffix beginning with one, with k marks including this one.
Then \(a\le3(m-k)\). During the row with bond \((a-1,a)\)
compare the following inputs.

* Keep that one. Put a mark at \(a-3\) and zeros at \(a-2,a-1\).
* Clear that one. Put a mark at \(a-1\) and zeros at \(a-3,a-2\).

Fill the rest of the prefix with packed marks. In the first case
the mark at \(a-3\) has rank \(m-k-1\) and in the second the
mark at \(a-1\) has rank \(m-k\), so both inputs are legal.
Both outputs have zero at a and agree everywhere later. In
particular, the crossing bond is occupied in both inputs, giving
the same control to the next bond. Conservation makes G independent
of the bit at a. Applying this same row as an inverse gives the
conclusion in the other phase. Repeat through the end of the tape.

## Filling the left prefix

Fix the first B sites and supply one at site B before every row.
This is a legal evolution of the prefix since it can always be
completed by packing all remaining marks just after it. Only one
site to its right can affect it. Thus the value of F is unchanged
throughout this computation, including when a new one is supplied.

The number of marks in the prefix never decreases. In its eventual
periodic part assume some vacancy remains. Let h be the rightmost
site ever vacant there. At a row pairing h with \(h+1\), if h
is vacant the two sites just before h must be vacant as well.
Otherwise the vacancy moves to \(h+1\), or the prefix gains a
mark at its boundary. Such a row occurs, since a vacancy after a
row with \(h-1\) is present before the next row with \(h+1\).
A vacancy before a row with \(h-1\) also comes from a preceding
row with \(h+1\), which could not have moved a vacancy in from
the right.

The empty pair \(h-2,h-1\) stays empty across this row. Next,
the pair \(h-1,h\) stays empty too. Iteration and periodicity show
that \(h-2,h-1,h\) are vacant throughout. Site zero is always
occupied, so these sites lie inside the prefix.

The trajectory through h is insulated in both time directions.
The bond from h to \(h+1\) is disabled and the same row inverts
itself. Consequently the entire periodic trajectory through h
extends backwards through every earlier prefix step and forwards
on the original, unclamped tape, independently of all choices on
the right. If k marks lie through h, then \(h+1\le3k\) by the
next mark in a legal completion. Mark \(k-1\) stays at or before
\(h-3\le3k-4\), short of its maximum.

This proves the claim. In particular any contact-complete prefix
reaches the all-one word under this boundary condition. The
argument supplies a test in at most \(2^{B+1}\) steps by counting
prefixes and phases. It gives no corresponding bound on the time
to fill a prefix with the true right-hand dynamics.
