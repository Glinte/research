# Counting even laps with separate target and control histories

Take \(n=2m\) and the [paired tape](paired-layers.md). Read one
phased packed lap of \(p=p_n\) rows. The site words X contain a
single bit per site per row, sampled **before** the row. At each
bond read two more signals, separately, on the \(p/2\) rows when
it is scheduled. Put \(x,y\) for the left and right input bits,
\(x',y'\) for the outputs and C for the occupancy indicator of
the preceding scheduled bond. The two signals are
\[
           T=x-y',\qquad U=C\mathbin{\mathrm{XOR}}[x\ne y].
\]
The sign of T distinguishes 10 from 01 on disabled bonds.
Elsewhere T is zero. At an enabled bond U records equality.
At a disabled one it records inequality. Use zeros outside the
tape.

Let D be the largest individual factor ratio on X, T and U,
taking the maximum of one and all counts of distinct length-k
substrings divided by k, without wrapping. There is **no joint
word** in this definition. Separate binary concatenation
grammars of size at most g for these words give \(D\le g\)
by the rule seam bound. If a binary observation is desired,
encode T by two bits per letter using 00 for zero and the
disabled pair itself otherwise. This changes its factor ratio
by at most a constant factor in either direction.

**Theorem.** From n alone the [counter](paired_signal.py)
computes p, the midpoint indicator and the physical pulse count
in deterministic \(\operatorname{poly}(n,D)\) bit work. It also
gives individual site histories for the [paired erasure
queries](paired-exits.md#removing-a-site). A bound on just X
would be preferable. The growth of D on packed laps and the
need for the two extra signals remain open.

## Why these three families suffice

The [additive theorem](additive-history.md) gives a polynomial
bound on the joint grammar size for three independently
compressed integer words satisfying \(A+B=C\). We use it twice.

1. For each scheduled bond keep the target record E of
   \(x,y,x',y'\). The left pair \(x,x'\) costs only one X
   grammar since these are consecutive positions of one site
   sampled in pairs. Supply the final packed state as needed.
   The same holds for \(y,y'\). Conservation gives
   \(x-y'=x'-y\), hence
   \[
                   (x+2x')-(y'+2y)=3T.
   \]
   The first two terms independently encode the two endpoint
   histories. The additive theorem bounds the grammar of E.

2. Let \(J=[x\ne x']\) and \(Q=|T|-J\), both read from E.
   Thus Q is zero at equal bits, minus one at a swap and
   plus one at an unequal pair left in place. Keep a second
   record F containing C and Q. We have
   \[
                              C+Q=U.
   \]
   The grammar of C comes from the previous bond's E. Applying
   the additive theorem again bounds the grammar of F. The
   counter never needs the joint history of E and F.

Here and below taking adjacent pairs on a specified parity
can be done by keeping the two starting parities at each
grammar rule and passing a pending bit across its seam.
The [factor to grammar bound](local-history.md#4-bounding-the-number-of-phrases)
has polynomial dependence on the factor ratio and on
\(\log(2+p)=O(n)\). Therefore E and F each have grammars
of size polynomial in \(n,D\). Conversely E and F separately
bound T and U by projection. A site's X is read at the two
ends of the ticks when that site is the left endpoint of
a scheduled bond, giving a binary pair per letter of E,
with at most two boundary corrections. Thus the new criterion
is equivalent up to polynomials to bounding the two separate
records actually used by the counter.

## Checking copies

Use sites 0 through \(3m-1\). Include crossing bonds starting
at \(-1\) and \(3m-1\) to avoid special cases for unpaired
bits. On the left there is no control. On the right both
inputs are zero by the paired position bound. Give E and F
a blank at every unscheduled row. Alternating these blanks
with the records costs only a constant grammar factor.

There is one more predictor B. It records the current phase
and the mass before and after each row in the first m sites.
The signed change is the left endpoint change in E at bond
\(m-1\), or zero on its blank rows. Starting from m, integrate
that change using a state in \(\{0,\ldots,m\}\) and the phase.
One grammar rule per original rule and entering state suffices.
B therefore obeys the same polynomial bound.

Use one [online predictor](local-history.md#3-finding-the-sources-without-the-words-in-advance)
per history. For a common candidate length each predictor
copies an earlier interval of its own verified history. The
source offsets need not agree. Compare the first proposed
row to a literal update. This also aligns the phases since
blanks alternate with nonblanks. Test the following by
compressed equality, retaining the prefix before the first
failure.

* On every bond the Q in F must be the one read from E, and
  the C in F must equal the preceding bond's nonemptiness in E.
  For the first two bonds missing controls are always zero.
* Each right output becomes the left input of the next bond
  one row later. Each left output becomes the right input of
  the preceding bond. Compare only through the available rows.
* The prefix totals in B must join from row to row, and their
  changes must match E at the central cut. The latter uses
  the same change word of B at the two proposed offsets,
  since B and E already agreed at each source.

Every individual E record preserves the two input bits up
to exchange. When they differ, the sign of Q specifies whether
the exchange happened. Every F record with nonzero Q has
the correct C for that choice. Equality at the interfaces
therefore certifies all predicted rows by induction. At the
first failed comparison at least one predicted record is
wrong. Compute the true record literally. This is precisely
the situation in the predictor's polynomial work bound.

Stop before storing any output with prefix total m and the
original phase. That output is the packed root since there
are only m marks. A successful copy cannot skip such a
return since no source in B contains one. Read the tape at
row \(q=p/2\) from the histories and use
\(\epsilon=[q\text{ odd}]\operatorname{bit}_{3m-3}\).
The [pulse formula](counting-results.md) finishes the count.

## A restriction on when T can vary

A gap at a bond is an interval of consecutive scheduled rows
without a swap on that bond. These rows are spaced two tape
updates apart. There are two possibilities.

* Every letter is 01 with the control off. In this case
  \(T=-1\) throughout.
* Every letter has \(y\le x\), so \(T=x-y\). On each stretch
  with \(x=1\) the control is constant. If enabled then
  \(y=1\) throughout. Otherwise \(T=1-y\) on this stretch.

Indeed a stationary 01 requires the preceding bond to be 00.
In the intervening row x is paired with zero and y has a
00 control, so they both persist to the next scheduled row.
The same reasoning backwards applies since every row is an
involution. Now suppose x remains one on successive scheduled
rows, and the first has control zero. Its preceding bond
ends in 00. In the intervening row the right member of those
zeros is paired with x. They cannot exchange since x remains
one. Hence that intervening bond must itself have a 00 control
and this preserves the earlier zero as well. This gives
control zero on the next scheduled row. Reversibility gives
the converse, proving constancy.

For example, in the second case the two site bits cannot
fluctuate independently with arbitrary relative shifts. On
a no-swap gap suppose both x and y repeat with respective
periods a and b. If the gap has length at least
\(\operatorname{lcm}(a,b)\), each residue class modulo
\(\gcd(a,b)\) has **either** x identically one **or** y
identically zero, by the Chinese remainder theorem and
\(y\le x\). With coprime periods one entire endpoint is
constant. The result leaves noncoprime periods and finite
shorter gaps open.

## What the preceding bond determines on its own

The preceding E record alone determines
\[
                           P=(1-C)x
\]
on the full scheduled clock, with a single initial bit if
the clock starts inside a zero run of C. Thus it knows the
entire **left input on every disabled row**, even if the
right input changes many times. This is stronger than knowing
which rows are disabled.

Write \(u,v\) for the bits of the preceding bond and use primes
for their outputs. On consecutive disabled rows x is constant.
Indeed v ends the first row and starts the second at zero,
so no intervening exchange between v and x can occur.
At the transition from an enabled row to a disabled one, x
on the latter equals \(v'\) on the former. If \(v'=1\)
the mark must have moved into x since v is now zero. If
\(v'=0\) then \(u'=1\), so the intervening bond of v and x
is enabled. It must have read zero at x in order to leave
zero at v. This proves the rule. The state machine copies
the entry bit to the end of the run and outputs zero when
C is one. The two leftmost bonds with no preceding bond
are always disabled and have constant left bits.

For example any long run of \(C=0\) with entry bit zero
has constant T and U, by the gap restriction. With entry bit
one, both masks reduce to \(1-y\) on the run. The issue
remaining even in the latter case is the alignment of the
right input word to the runs selected by the left history.

## Checks

The [tests](test_paired_signal.py) compare the counts and
reconstructed tapes to literal sweeps, perturb source offsets
and verify a repeated input spanning over \(2^{31}\) laps
by grammar doubling. The last test uses an explicit closing
row only for the copy verifier. Production histories omit it.

    from paired_signal import Paired
    table = Paired()
    print(table.packed(22))
    print(table.work)

In separate runs the numbers of stored literal and copied
rows, both excluding the final return, were as follows.

| n | Period | Literal | Copied | Longest copy |
|---:|---:|---:|---:|---:|
| 22 | 940 | 504 | 435 | 146 |
| 24 | 942 | 515 | 426 | 146 |
| 26 | 4692 | 1353 | 3338 | 160 |

The Python code is a reference implementation. The grammar
searches can cost substantially more than literal replay at
these sizes.
