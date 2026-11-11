# All cycles with occupancies bounded by three

For the ordinary left-to-right sweep A on Catalan states, there is an
all-width classification of the cycles on which every occupancy is at
most three. Their possible primitive periods are exactly

\[
\boxed{1,2,3,5,6,15.}
\]

Each such state splits uniquely into explicitly described, independent
blocks of period three, followed by one of nineteen possible tail states
of width at most five. The blocks can be arbitrarily wide. This gives
linear coordinate work to recognize the class and to advance any of its
states through an arbitrarily long supplied time, including the exact
terminal-one count. No orbit construction is required.

This is a structural detour authorized by the user's latest direction.
It does not compute the general canonical period p_n: for n>3 the
canonical root itself has an occupancy larger than three. A transient
interval with small occupancies does not put a state in this class.

The period-three generating function and the small erodible tail cycles
were already obtained in [short-cycle counting](short-cycle-counting.md)
and [erodible short cycles](erodible-short-cycles.md). The new result is
the converse: a uniform occupancy cap of three forces precisely this
normal form, regardless of the unknown temporal period or spatial width.
The proof below does not enumerate temporal periods.

Implementation: [bounded_three.py](bounded_three.py).
Checks: [test_bounded_three.py](test_bounded_three.py).

## 1. Definitions and normal form

A Catalan state x of width n is a nonnegative integer word with total
mass n and prefix surpluses

\[
H_i=\sum_{j=1}^i(x_j-1)\ge0.
\]

Use one-based spatial coordinates in this note. Each sweep applies the
following gate successively to adjacent cells:

\[
g(a,b)=
\begin{cases}
(0,b)&a=0,\\
(1+b,0)&a=1,\\
(a-1,b+1)&a\ge2.
\end{cases}
\]

The sweep is a permutation on this finite domain. The bound in this note
is imposed at sweep boundaries. An intermediate incoming value of four
is allowed; banning it would incorrectly exclude valid cycles.

Call a balanced Catalan block *silent* if its last cell is always zero
on its ordinary cycle. Its outgoing boundary gate is then always inert,
so it evolves independently of any appended Catalan suffix.

For every width k>=4 define three blocks B_(k,s), with s modulo three.
Their phases satisfy A B_(k,s)=B_(k,s+1). At k=4 they are

\[
2200\longrightarrow1210\longrightarrow3010\longrightarrow2200.
\]

For k>=5, put r=k-5. Their first three coordinates, in phases 0,1,2,
are respectively 220, 122, 301. Append r passing columns. Passing
column j, with j=0,...,r-1, has value

\[
(1,0,2)_{s-j\bmod3}
\]

in phase s. Append a stopping column with value
\((1,0,1)_{s-r\bmod3}\), then a final zero. For example, phase zero
at widths 5 through 10 is

    22010, 220110, 2201200, 22012010, 220120110, 2201201200.

The following table specifies the tail cycles by one representative;
the tail may be at any phase of its listed cycle. Include the formal
empty tail.

| Width | Representative | Primitive period | Terminal-one visits per period |
| ---: | --- | ---: | ---: |
| 0 | empty | 1 | 0 |
| 1 | 1 | 1 | 1 |
| 2 | 20 | 2 | 1 |
| 3 | 300 | 5 | 2 |
| 4 | 1120 | 5 | 4 |
| 5 | 11201 | 5 | 3 |

**Theorem.** A Catalan state's entire orbit has occupancies at most three
if and only if it is a concatenation

\[
B_{k_1,s_1}\,\Vert\cdots\Vert B_{k_m,s_m}\,\Vert v
\]

of these silent blocks and one of these tail states. The decomposition
is unique, including every phase. Its primitive period is the least
common multiple of the nonempty factors' primitive periods.

## 2. Only two possible leading signals

Assume first that n>=3 and that the complete cycle stays bounded by
three. The first cell is positive. Whenever it is at least two, the
first gate decreases it by one, so the cycle reaches a state with head
one. At such a state the second cell is positive by the Catalan
condition and at most two, because the next head is one plus that cell.

If the leading triple is (1,2,c) with c>0, its next triple is (3,0,r)
with r>=1. The following triple is (2,r+1,0). The cap forces r<=2;
if r=2, the next state's second cell is three while its head is one,
forcing head four one sweep later. Therefore r=1 and the cycle reaches
(2,2,0).

If instead the triple is (1,1,c), Catalan positivity gives c>=1. Its
next triple is (2,0,r), r>=1, followed by (1,r+1,0). The next head
again forces r=1. Thus this case reaches (1,2,0), as does the case
(1,2,c) with c=0.

At a section with leading triple 220, let b be the fourth coordinate.
Direct gate calculation and the bound just proved give

\[
220\ \longrightarrow\ 12(1+b)\ \longrightarrow\ 301
\ \longrightarrow\ 220,\qquad b\in\{0,1\}.                 \tag{1}
\]

For completeness, b=2 makes the middle third coordinate three; it
then becomes two, producing the excluded r=2. Larger b immediately
violates the cap. If b=0 at any such section, the prefix 2200 follows
the explicit silent cycle above forever. Periodicity makes this true
at all preceding section visits too. Otherwise b=1 at every visit.

In the second case, take 210 as section. The leading triples are

\[
210\ \longrightarrow\ 11(1+b)\ \longrightarrow\ 201
\ \longrightarrow\ 120\ \longrightarrow\ 300
\ \longrightarrow\ 210,\qquad b\in\{0,1\}.                 \tag{2}
\]

The same exclusion of r=2 gives b<=1. For n=3 use b=0; this is
equivalent to appending a fictitious terminal zero. For n>=4 the first
three cells at 210 have surplus zero, so Catalan positivity forces
b=1. Thus (2) has a fixed five-sweep signal. The two leading regimes
cannot leave themselves while preserving the cap. Since the original
orbit is a cycle, there is no additional transient leading regime.

These calculations also recover the existing prefix color: on the
first regime chi=1 and on the second chi=0. The proof does not need
to assume conservation of that color separately.

## 3. A three-sweep signal either passes or stops

Consider the b=1 alternative of (1). The surplus after the first three
cells is (1,2,1) in phases 0,1,2. Signed outgoing mass flux is the old
prefix surplus minus the next prefix surplus, hence (-1,+1,0).

More generally suppose a prefix has this same signal with phase p:
its surpluses at p,p+1,p+2 are (1,2,1) and its outgoing flux is
(-1,+1,0). A negative flux of minus one means its last active gate
pulls one unit from the next cell. Consequently that next cell has
value one at phase p and value zero at phase p+1.

Let d be the following cell's value at phase p+1. At that sweep the
next cell receives one unit, then applies its own gate, giving value
1+d at phase p+2. At the following sweep it must return to value one,
as required by the next negative pulse. If d>=1 its gate decreases
it to d, forcing d=1. Thus there are exactly two possibilities:

* **Passing:** d=1, with temporal column (1,0,2). Its outgoing flux
  is (0,-1,+1), the same pulse delayed by one phase. The new prefix
  surplus is (1,1,2), which has the required (1,2,1) shape in that
  shifted phase.
* **Stopping:** d=0, with temporal column (1,0,1). The following
  cell is zero after the pull. Through the remaining sweep and the
  next negative pulse, no gate sends mass to that following cell.
  It therefore remains zero, and the same zero case repeats on the
  next lap and forever afterward. On a finite cycle it was always
  zero. The current prefix surplus is constantly one; appending
  that zero makes it constantly zero.

In particular a column cannot switch between passing and stopping
on different laps: stopping is permanent, and periodicity excludes
a first switch. A missing following cell can be treated as zero for
the update calculation, but cannot finish a balanced word while the
prefix surplus is still one.

Repeated passing leaves surplus one or two. It cannot continue to
the end of a finite balanced Catalan state. It must therefore stop
and append its permanent zero. This gives exactly B_(k,s), including
the separate k=4 alternative. Its boundary is silent, and its balanced
suffix is an independent Catalan cycle still bounded by three.
Apply the same argument recursively to that suffix.

This proves, in particular, that arbitrary width of a silent block
does not require a growing temporal period: one pulse moves through
as many spatial columns as necessary, with its phase changing modulo
three.

## 4. The five-sweep regime has at most five cells

It remains to classify (2). At n=3 it is the listed width-three tail.
For n>=4, phases 0 through 4 have first-three-cell surplus
(0,1,0,0,0), and flux to cell four (-1,+1,0,0,0).

Cell four starts at one and becomes zero in phase one. If it is
terminal, its full temporal column is (1,0,1,1,1), giving the
width-four tail.

If n>=5, write d for cell five in phase one. At that phase the
surplus after four cells is zero, so d>=1. The next fourth-cell
occupancy is 1+d<=3, hence d is one or two.

If d=2, the fourth cell's next three values are 3,2,1. At phase
four the surplus after that cell is zero, so cell five is positive.
The next pull would make cell four at least two, contradicting its
required section value one. Thus d=1. Cell four then has values
2,1 in phases two and three. At phase three, surplus zero forces
a positive cell five. Its pull makes cell four at least two in
phase four; returning to one forces it to be exactly two.

We have now fixed the entire fourth-cell temporal column and flux:

\[
x_4=(1,0,2,1,2),\qquad f_4=(0,-1,+1,-1,+1).
\]

The negative pulses force cell five to equal one in phases one and
three. Those pulls leave it zero in phases two and four. If cell
five is terminal, its column is (1,1,0,1,0), giving exactly the
width-five tail.

If a sixth cell exists, inspect phase two. Cell five is zero and
receives one unit. To produce its required value one in phase three,
it must pull a sixth-cell value of zero. But the surplus after four
cells in phase two is one; adding the zero fifth cell makes the
surplus zero. The Catalan condition requires the sixth cell to be
positive, a contradiction. Hence no sixth cell exists in this regime.

The cases n=0,1,2 give the empty tail, the fixed singleton, and the
two-cycle directly. This completes necessity. Conversely, direct
substitution verifies every block and tail, and the silent boundaries
make every concatenation valid.

## 5. Uniqueness, recognition and long powers

In a silent primitive block the surplus after coordinate three and
before its final zero is always positive. Thus its endpoint is the
first balanced prefix of length at least three. Its initial head
2,1,3 identifies its phase 0,1,2. A possible balanced one-cell prefix
in phase one is not silent and is skipped.

The silent and tail regimes can be distinguished from the first triple
using the already known color

\[
\chi(a,b,c)=
\begin{cases}
[b\ge2\text{ and }c>0]&a=1,\\
[a\ge3\text{ and }c>0]&b=0\text{ and }a\ne1,\\
[b\ge2]&\text{otherwise}.
\end{cases}
\]

It is one on silent-block starts and zero on the listed nontrivial
tails. Recognition therefore repeatedly locates that first balanced
prefix, verifies its explicit block formula, and removes it. The
remaining word must be one of the nineteen explicit tail states.
Every coordinate is inspected only a constant number of times, so
the construction uses O(n) coordinate operations and no sweeps.

To advance by an integer t, add t modulo three to each silent-block
phase and t modulo the tail period to its phase. The modular reductions
of t are performed once, rather than separately on every block.
Reconstructing the endpoint takes O(n) coordinate operations plus
O(log(|t|+2)) bit work for reduction by the constant periods.

For t>=0, the terminal count

\[
V(x,t)=\sum_{j=0}^{t-1}(A^jx)_{n}
\]

depends only on the tail. If it is empty, V=0. Otherwise divide t
by its period, multiply complete laps by the visit count in the table,
and inspect at most four residual bits. This supplies endpoint,
elapsed time t, and terminal parity V mod two without traversing
the interval. For the formal empty state define V=0.

Every silent block has primitive period three, so a nonempty silent
prefix has period three as well. The tail has period one, two, or
five. Their least common multiples give exactly 1,2,3,5,6,15; all
occur. Period thirty does not occur because there is only one tail.

## 6. Rational enumeration

There are three primitive silent blocks of every width at least four.
Their generating function is 3z^4/(1-z), so arbitrary sequences of
them have generating function

\[
Q(z)=\frac{1-z}{1-z-3z^4}.
\]

The tail states have polynomial

\[
E(z)=1+z+2z^2+5z^3+5z^4+5z^5.
\]

Consequently the number s_n of bounded-three states is given by

\[
\boxed{\sum_{n\ge0}s_nz^n
=\frac{1+z^2+3z^3-5z^6}{1-z-3z^4}.}
\]

With D=1-z-3z^4, the generating functions for **nonempty cycles**
separated by primitive period are:

| Primitive period | Cycle-count generating function |
| ---: | --- |
| 1 | z |
| 2 | z^2 |
| 3 | z^4(1+z)/D |
| 5 | z^3+z^4+z^5 |
| 6 | z^6/D |
| 15 | z^7(1+z+z^2)/D |

These divide each relevant state count by its primitive period.
The formal empty state is counted separately. The coefficients of
Q satisfy q_0=1, q_1=q_2=q_3=0 and q_n=q_(n-1)+3q_(n-4) for n>=4.
Binary powering modulo X^4-X^3-3 evaluates each coefficient in
O(log(n+1)) fixed-degree integer arithmetic operations. Integers have
O(n) bits, so this is not a logarithmic bit-complexity claim.

There is also a direct language-theoretic consequence. The complete
class is a regular language over {0,1,2,3}: each primitive-block family
has a fixed prefix, a repeating three-phase spatial pattern, and one
of three endings; concatenate arbitrarily many such blocks and one
finite tail. This explains why a rational series is available here.
The normal-form uniqueness additionally makes the series product
count states without counting multiple descriptions of the same state.

## 7. Independent audit

The [saved audit](results/bounded-three-cycles.json), generated by
[bounded_three_audit.py](bounded_three_audit.py), checks every one of
the 1,033,411 Catalan states at widths one through thirteen. A separate
in-place simulator determines their complete cycles. Recognition agrees
with the actual whole-cycle cap on every state; primitive periods,
reconstruction, long powers and terminal counts agree on all 1,482
accepted states. Enumeration costs 1,033,411 sweeps and 11,994,318 gate
evaluations; those are validation costs, not hidden constructor work.

| Width | All Catalan states | Bounded-three states | Period-3 cycles | Period-6 cycles | Period-15 cycles |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 1,430 | 51 | 5 | 1 | 2 |
| 9 | 4,862 | 84 | 11 | 1 | 3 |
| 10 | 16,796 | 120 | 17 | 4 | 3 |
| 11 | 58,786 | 201 | 23 | 7 | 6 |
| 12 | 208,012 | 354 | 38 | 10 | 12 |
| 13 | 742,900 | 606 | 71 | 13 | 21 |

A separate 42-vertex local graph check allows an arbitrary fourth
occupancy in {0,1,2,3}. Its only recurrent leading-triple components
are exactly the two regimes used in the proof. This check does not
assume a temporal period or inspect complete Snaperz orbits.

At width 10,000, a supplied mixed-block state is advanced through
10^1000+1,234,567 sweeps with no literal sweeps in the constructor.
An independent fifteen-sweep replay verifies its endpoint and exact
terminal count. The same width's state count has 7,295 bits. The fast
count uses 118 fixed-degree polynomial products, and is independently
checked against 9,997 recurrence additions and constant products.
Seven unit tests also check every primitive block through width 500,
invalid inputs, transient escapes, and composition of long powers.

The saved source hashes cover the implementation and checking code.
Preliminary small catalogues and unit tests are additional research
work, outside the audit's explicitly recorded fresh-work counters.

## 8. Limits and follow-up

The cap must hold around the entire cycle. For example, (3,1,0,1,1,0)
has fifteen successive states with occupancies at most three before
escaping that cap. The exact recognizer rejects it immediately.
No uniform constant escape horizon is being assumed.

This theorem gives a nonliteral constructor on a precisely characterized
domain. It does not cover the hard canonical waiting input or supply
an algorithm for p_n. The [cap-four follow-up](bounded-four-waves.md)
now constructs a silent wave of every width n>=5 with primitive period
3n-8 and a closed endpoint formula. Independent products connect to
permutation orders and give superpolynomial periods while retaining
efficient exact powering. Thus a cap of four already permits unbounded
periods. The rest of that domain and the general canonical counter
remain unclassified.
