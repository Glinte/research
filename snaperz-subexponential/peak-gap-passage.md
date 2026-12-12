# Recursing on strict rises after a release

Here is a recursive arc solver for [arbitrary releases](peak-gap-release.md).
It also yields a counter for arbitrary widths. At an even native row one
can skip two ranks together, a direct forward alternative to the
[reflection matching](cut-time-threshold.md). No restriction on the
sector or height of the non-native arc inputs is needed. The number of
distinct calls remains an open counting problem.

For a nonempty Catalan row y of width j, let r=p_j(y) be the last
occupied site. Define L_s(y) of width j+s by placing one additional
particle on each of the s sites immediately after r and padding with
zeros. We allow s=1 always, and s=2 if y is in either alternating even
sector. Call those rows native. In the latter case the last occupied
site is a right pair site or the unpaired head, so adding a pair of
ones there preserves the native condition.

The query E_s(y) asks for the first strictly positive time t at which
the last particle of L_s(y) has reached r+s+1. If this happens, the
row then has the form L_s(w). Return (t,w). The algorithm also detects
infinite waits.

## Recursion

Use D for rightward motion, U for leftward and F for a genuine stay.
An arc of y starts at an isolated F or U of its last particle and
ends when that particle first returns to the starting site.

**Arc.** An F arc is one sweep. For a U arc, take the initial run of b
U steps and the following D. There is no intervening stay since U
leaves the last two particles together. For b=1 this is the answer.
Otherwise use s=2 on native inputs and s=1 elsewhere, taking a second
D in the paired case. The current row is L_s(x). Call E_s successively
on x, then the returned row, and so on for b-s queries. Reapply L_s
to the final answer and add the b+s individual steps to the total
elapsed time. Indeed these b-s successive levels must be crossed by
unit speed and periodicity. The first s=1 D gives the lift form by
the rank gate. The paired step is justified below.

**Passage E_s(y).** If the isolated last particle of y takes D, the
answer is (1,A y). Otherwise compute the arc of y recursively, with
length ell and endpoint v. Starting at v take the initial a isolated
U steps, then s successive stopped sweeps P. Let z be this final
lower row. The elapsed time in the lifted system is ell+a+s, and
its state is L_s(z) with last site r+s-a. No strict rightward passage
occurred yet. Now call E_s successively a+1 times, starting at z,
adding these clocks and returning the final lower row.

For s=1 the passage rule follows directly from the
[release computation](peak-gap-release.md). Starting with a lifted
particle one site ahead permits the same computation from any y, even
in the middle of the initial D run. That extra particle is still
until the last tick of the arc, then falls once and follows the
further a falls. The P step ends the join.

## The paired case

At the last proper even cut in a native row of width j+2, every
release is L_2(y). In fact r is the unpaired head or the right site
of a good pair. The two remaining particles have positive head on
the following left pair site. Its occupancy is odd and its paired
site is positive odd too, so both occupancies must be one. The
lower y lies in a native sector.

In a lift, an isolated lower D advances the pair together, keeping
the lift form. Otherwise there is a lower U arc of even length ell
since the lower last particle never stays, by the
[native pair rule](native-arch.md). At its last step the right pair
is 20 in occupancy coordinates followed by zeros. Hence the deposit
has e=2. After a further U steps in the lower trajectory, the two
removals are consecutive suppressed D steps. Indeed the native rule
allows no genuine F at an even rank, and the number of stays between
moves must be even. A move requires one parity of time plus position,
which switches on a stay. This rules out a U between the two removals.
The final particle advances on both, giving the lifted endpoint used
above.

Consequently from one release to the next the final particle has
the motion word

    D^d (UD)^(ell/2-1) U^(a+2) DD,

where d counts the initial advances. This argument uses only the local
native condition. A native trajectory with two consecutive final U
steps has a nonconstant penultimate position since the final gap is
always zero or one. Thus it has a release at the last proper even cut.
The motion word shows that every maximal U run of length at least two
is followed by two D steps leading to a lift. This proves the remaining
claim about the arc recursion. At width two there are no such runs.

## Work and use

Within a finite passage each same-width query takes strictly less
time. Within an arc every passage query has strictly smaller lower
width. A repeated pending passage key (y,s) therefore certifies an
infinite wait. There are finitely many keys through each width,
so memoization and this test also settle infinite queries. All arcs
are finite by ordinary periodicity. The [implementation](peak_gap_passage.py)
uses an explicit stack and a common table of completed passages.

For a packed root at width n=m+k use the arc solver at the rank-m
release section. The remaining long operation is an ordinary power
on a parked right word. Split that word at its deficit zeros and
store binary powers with terminal counts only on requested Catalan
factors. For B releases, D distinct passage entries and Q distinct
power entries the total work is

    (B + D + Q) poly(n)

including all preprocessing. Each new passage takes polynomial
local work and makes O(n) queries. Clocks have O(n) bits by finiteness
of the corresponding ordinary systems. The arc table has at most B
entries, D <= 2 sum_(j<m) C_j and Q <= O(n) sum_(j<=k) C_j, writing
C_j for the Catalan numbers. At a middle cut the resulting bound
is (B+2^n) poly(n). The actual tables can be much smaller.

For example, the following count at odd width 35 needs 37734
releases, 3672 arcs, 952 passage entries and 21719 power entries.
The period is 201661 with 56320 terminal visits and 201627 pulses.
At width 34 and cut 16 the period 8920 uses 19 releases, one arc,
120 passage entries and 2005 power entries.

    from peak_gap_passage import Table
    table = Table()
    print(table.count(35, 20))
    print(len(table.arcs), len(table.passages), len(table.powers))

Run `python -m unittest peak_gap_passage_test` to check all
one-particle queries through j=8, all paired queries through j=10,
including infinite waits, every arc through width nine, all proper
cuts of packed roots through width 21, and an independent factor
power above 10^110.
