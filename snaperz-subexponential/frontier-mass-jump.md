# A uniform jump of one total mass on every width and shell

Let x be any nonempty nonnegative ordinary word of width n and mass M.
For **either direction** and any binary time 0<=t<=M, one can compute
the exact endpoint and the number of pre-step terminal ones in

    2^O(n log(n+1)) poly(log(M+2))

bit work, with space polynomial in n and log(M+2). All input-dependent
tests are charged. The same bound per block of M steps applies over a
longer horizon when M>0. The zero-mass word is fixed.

The key is a uniform sparsity result. Delete the largest prefix whose
autonomous cycle always ends in zero. In the remaining word, all but
a width-bounded number of the first M inverse ticks start with **every
entry positive**. In the forward direction there are correspondingly
few ticks with head equal to one. The algorithm evaluates a whole
positive interval by an endpoint addition and subtraction.

This is polynomial in binary mass at each fixed width, for all states
including those outside the [rotation chamber](rotation-chamber.md).
It does not bound the number of such jumps in a full cycle. On the
canonical diagonal M=n even the available jump length is only n, and
literal evaluation there can be cheaper.

## 1. Removing one independent factor

Write I for the inverse of A. A word is silent when its terminal
coordinate is always zero in its ordinary cycle. Set

    Q(j)=j(j-1)/2,     W(j)=j!+Q(j),
    S(j)=sum_(i=1..j) W(i),     S(0)=0.

For an arbitrary word of width j, by time W(j) either an inverse
terminal hit has occurred or a silent return has occurred. Here a
hit means any positive terminal entry, allowing time zero.

Indeed, if an entry exceeds its distance to the terminal, the
[large-pile bound](frontier-birth.md#3-a-bound-by-the-number-of-cells-alone)
forces a hit within Q(j) steps. To recall the argument, mark that
entry. A zero immediately to its right moves the marker right with
one unit lost. A positive entry there holds the marker in place
without decreasing its value. While waiting, the positive run to
its right shortens by one per tick unless the target is hit.
Summing the possible waits and moves gives Q(j). If there is no
overlarge entry yet, the word belongs to the staircase

    0 <= x_i <= j-1-i,     0<=i<j,

which has j! elements. It can stay there without repetition for
at most j! ticks. Repetition means a cycle through the starting
word, since I is a permutation on each finite shell.

A silent prefix s evolves independently of any completion u in both
directions. Inverse sweeps see zero at the cut and forward sweeps
leave zero there before the boundary gate. Thus presence or absence
of a silent prefix of each specified length is an orbit invariant.
Take the longest one, allowing the empty prefix. Its mass is at most
Q(n) and its period at most n! by the same staircase. The residual
u contains no nonempty silent prefix, since a further such prefix
would extend s.

Test prefixes in decreasing length until finding s. A prefix outside
its staircase can be ruled out immediately. Otherwise iterate I
until a terminal hit or a return. The prefix tests and evaluation of
s at time t modulo its period use at most 2 S(n) sweeps in total.
If s=x there are no terminal ones to count.

## 2. A driven prefix becomes entirely positive

On words of width j consider the map

    L(v)=I(v + [v_last>0] e_last),

and fix the empty word. If v has no nonempty silent prefix, within
S(j) ticks every entry is positive and this remains true thereafter.

Until the terminal is positive this is just I, so it takes at most
W(j) ticks. Positivity of that entry is then permanent. At width
greater than one the preceding prefix evolves by L in its own
right. Indeed, the inverse gate sees a positive right entry after
the input. It passes one unit to the preceding cell exactly when
that cell is positive. The prefix at the first hit has no silent
prefix by invariance under the initial ordinary steps. Induction
and S(j)=W(j)+S(j-1) prove the claim. This is the driven rule from
the [clock latch](forced-clock-latch.md) with an explicit uniform
bound for all unrestricted masses in the absence of a silent prefix.

## 3. Bounding the exceptional ticks

For u from Section 1 let m be its mass. Suppose its width l>=2.
Over the first t<=M inverse ticks call a pre-step word mixed if it
has a zero. The number of mixed ticks is at most

    B(n)=n S(n-1) + 3 Q(n).                                    (1)

There are at most n+Q(n) runs of entirely positive ticks.

If every pile is at most its distance to the terminal then m<=Q(l),
so M<=Q(n) by adding the bound for s. Otherwise choose the leftmost
pile larger than its distance to the terminal. Write

    u = v || h || z,      r=|z|,     R=mass(z),     h>=r+1.

The prefix v has mass at most the sum of its staircase bounds.
Together s and v have mass at most Q(n), by bounding each of their
entries by its distance to the full terminal. Thus

    M <= h+R+Q(n).                                              (2)

Mark h. It remains positive through its r moves to the terminal.
The right residual performs the [drain](frontier-retention.md) with
R holds and r advances. During a hold the residual z has positive
head and becomes I(z)-e_0. The marker gains one and passes one to
its left exactly if the preceding entry is positive. Thus the word
strictly to its left evolves by L. During an advance the residual
has zero head, is shortened by one cell, and the marker moves right
with one unit lost. In particular its arrival time is R+r.

Consider a block of b consecutive holds before an advance, at
residual width d>=1. With c holds remaining, the current residual
is J^c(0 || w), where J(x)=A(x+e_0) and 0 || w is the residual
immediately before that advance. This follows by undoing holds.
The first d-1 injections bring a zero one position to the right
each time, leaving a positive prefix. All further injections
increase the terminal coordinate. Therefore the residual is
entirely positive exactly for c>=d. It fails this test on at most
d-1 holds. The left word becomes entirely positive within S(n-1)
holds by Section 2, starting from a prefix of the actual orbit.
Thus the entirely positive ticks in this block form one interval,
possibly empty, and there are at most S(n-1)+d-1 mixed holds.

After reaching the terminal the marker has at least h-r units.
For the next h-r ticks it is positive before each step, and the
left prefix again evolves by L. There are at most S(n-1) mixed
ticks here, again followed by at most one entirely positive run.
By (2) at most Q(n) further ticks are needed.

Summing the r hold blocks, r individual advances, terminal phase
and final remainder gives (1), since

    sum_(d=1..r) d <= Q(n),           r+1 <= n.

The positive-run count follows at the same time. All arguments
apply to a truncated final interval when t is smaller.

## 4. Both directions and the observable

At width l>=2 a positive word under I takes a unit from the last
entry and adds it to the first, leaving the interior fixed. Jump
d=min(remaining time, last value) such steps at once. There is one
pre-step terminal one exactly when the last value is exhausted.
The mixed steps cost one literal sweep each.

For A, apply (1) to the [retiming involution](family-reversal.md)
D u. This word also has no nonempty silent prefix. To see the
invariance under D, if a word starts with a silent prefix w, the
rank formula for D samples all particles of w entirely within that
prefix. Its new prefix is D w, which stays silent since the sampled
positions never reach its terminal and D I=A D. Applying the same
argument to D u and using involutivity proves the assertion.

If y is entirely positive then the head of D y is at least l,
by the creation identity D(a || v)=J^a(0 || D v). Thus the number
of forward ticks on u starting at head one is at most B(n). There
is no head zero, which would itself be a silent prefix. During an
interval with head at least two the head loses one per sweep and
the remaining l-1 cells take J. Within at most l-2 steps every
interior cell is positive. Once that holds, transfer

    d=min(remaining time, head-1)

units directly from the head to the terminal. With initial terminal
b, the visit count is [0<=1-b<d]. The number of such direct transfers
is at most B(n)+1 and at most n(B(n)+1) literal sweeps are needed.

Width one is fixed in both directions. All registers for occupancies
and elapsed times have O(log(M+2)) bits. The prefix period and work
counters require at most O(n log(n+1)) additional bits. Each literal
sweep takes O(n) coordinate operations. The stated resource bound
follows without storing a table of visited states.

## Replay

The [implementation](frontier_mass_jump.py) tests the prefix and
jumps in the requested direction directly. It does not construct
a retiming word. Run `python -m unittest test_frontier_mass_jump`
for both directions at every time through the mass on small boxes,
sparse and dense controls, a silent width-thirteen factor, and
round trips at masses exceeding 10^200.
