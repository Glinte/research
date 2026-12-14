# A circuit observed by the last particle

Consider the left query of the [arbitrary-rank counter](terminal-growth.md).
The input is a Catalan row x of width n with ranks k and k+1 at
adjacent sites q−1 and q. Isolate the first k particles as z,
padding with zeros to width k. Write

    L = first positive t with the last particle of A^t z at or beyond q−1,
    Z = A^L z.

For **specified rows x**, deciding whether L exceeds a binary bound
is PSPACE-complete. Computing Z is PSPACE-hard **even when L is
given**. In each reduction, simultaneously,

* k = n−1, with a stationary singleton to the right,
* for any fixed ε > 0 we can require k−q+1 ≤ n^ε,
* every internal rank cut in z meets in every 2T consecutive outputs
  strictly inside the gap, for a known T = O(n). A meeting means
  separation at most one.

There is also a family with **polynomial-time jumps from the input
row alone**. One width n = Θ(b) supports 2^b different L, up to
2^Θ(n). This family uses the unstretched spacing.

These are results on the subroutine. The direct scanner inputs are
**excluded from the packed orbit** by the
[three-cell color](query-costs-and-barriers.md#1-a-permanent-cut-from-the-three-cell-invariant).
The initial scanner section has two positive code entries and
therefore color one. Ordinary evolution preserves it and adjoining
the singleton leaves the first three sites unchanged. The packed
start has color zero. The reductions give no unconditional
exponential lower bound.

The color test by itself is insufficient. A variant below has
color zero and exactly one permanently free rank cut on the left.

[Compiler](terminal_front.py) · [Tests](terminal_front_test.py)

## An observable circuit bit

Take a reversible circuit on w bits with NOT, CNOT and Toffoli
gates. Choose a list of wires and a set of distinct target patterns
on them, including the initial projection. At each application
boundary store the predicate of membership in the set on wire zero.
The function `observe` interleaves the old wires at odd addresses
with workspace at even addresses. Before and after the original
circuit, toggle the flag for each pattern. Each toggle first flips
the negative literals, forms prefix ANDs on clean workspace,
toggles by the final bit and uncomputes. The first toggles clear
the old flag and the last install the new one. With a single target
equal to the entire initial state the distance d to the next true
flag is exactly the original circuit period.

Use the [rare marker](rank-gap-depth.md#a-rare-marker) with this
circuit in place of its increment. For completeness, the first
ordinary B exchange goes before the initial ordinary A exchanges,
followed immediately by the two flips enclosing the marker.
The exchange order within each lane and all nonlinear addresses
are unchanged. At pass s the flips see the entering bits

    A[−s], B[1−s]        (modulo the pass count H).

The marker activates exactly on two ones. The
[stream layout](frontier-six.md#2-a-layout-avoiding-the-exceptional-input)
supports A only at positions 0 through 3. At pass zero A[0] is one
and B[1] is the flag. For positions 1 through 3 the respective
B addresses 2 through 4 are permanently zero. Thus each true
boundary gives one active marker and there are no other activations.
The [finite register certificate](rank_gap_depth.py) applies to all
bit values at every instruction.

Let S and C be the tape length and mass, and initially use spacing
a = 541. The [scanner timing](local-history-seams.md#2-timing-the-last-occupied-site)
gives

    i = (a+1)(S−1),  k = i+S−1+C+10,  q = i+13,
    T = (4+3a)S+C,   K = H T.

The width and mass k give a Catalan row via the
[section decoding](local-history-seams.md#1-a-scanner-with-a-marker-and-r-instructions).
A tape pass takes T ordinary sweeps, a circuit application K.
The sweep price of every instruction is independent of its bit.
Let f be the cost of the first ordinary B exchange and the first
flip together, plus q. From the start of a marked application the
last site ever reached, q−1, has a single particle precisely at

    f + 111h + v,        0 ≤ h < 15,   0 ≤ v < 48.

The span from first through last hit is σ = 1601 sweeps. Start z at
the **last** hit in the initial application. This takes only f+σ
sweeps after decoding. The next **first** hit gives

    L = dK−σ.

Take x to be the first q sites of z followed by a one and k−q zeros.
This is Catalan of mass and width n = k+1. Its rank-k query has
exactly this z. The right singleton stays still until the endpoint
where the [contact formula](terminal-growth.md#one-gap-between-contacts)
applies. Even the full resumed row determines Z by keeping its first
q−1 sites, restoring the singleton at q−1 and padding to k.

During the open gap, any 2T consecutive outputs use all sites
through i+10 by [coverage before the rare hit](rank-gap-depth.md#coverage-before-the-rare-hit).
This uses the fixed flip and the scan header in each pass. The
only possible additional occupied site is i+11. A cut free for
the entire interval would have a stationary right particle with
the site immediately before it empty throughout, a contradiction.

## Moving the threshold close to the end

Put D = lcm(1,...,500)/3 and use spacing a = 541+e with e any
nonnegative multiple of D. The width increases by e(S−1) and the
pass duration by 3eS. The new span is σ = 1601+3e. All other
formulas above continue to apply with the new a and prices.

Indeed each letter gets an extra 3e ordinary sweeps after its
injections by the [variable-spacing rule](frontier-unary.md#2-a-finite-ordinary-implementation).
For a zero letter the isolated register has period at most 500.
For each positive letter of each port on each input, and likewise
for the flips and marker, `spacing_certificate` checks that the
row just after the last injection repeats within 500 sweeps.
The original 1626 post-injection sweeps therefore contain a
whole cycle. The extra steps preserve the output and register and
cannot introduce new sites. For an active marker this calculation
also checks a return in 111 steps. Its first hit is after the
injections. Within the first 111 post-injection sweeps it starts at
step 7 and lasts 48 steps, so the enlarged trace adds exactly
3e/111 more such runs. This proves the span formula. The original
coverage samples still occur and T ≤ 4k.

The threshold depth k−q+1 = S+C−3 is unchanged. For example take
e equal to D times the original width raised to an integer power
greater than 1/ε. The new width is polynomial in the old width
for each fixed ε. This realizes the depth bound while retaining
the frequent internal meetings.

## Two reductions

The [polynomial-space construction](frontier-complexity.md#4-encode-the-output-in-the-primitive-period)
produces a reversible circuit with primitive period

    2·3^m + 1 + R,

where R is a polynomial-space computation's output on an m-bit
configuration. Mark its entire initial state. For a one-bit output
compare L to K(2·3^m+1)−σ. The reduction is polynomial time,
including literal expansion of the row. Conversely the ordinary
sweep permutes fewer than 4^k weak compositions on k sites, so
iteration with a binary counter uses polynomial space.

For the endpoint use the same [circuit](frontier_space.py) but
mark the main clock at 0 and 3^m regardless of all other wires.
It first reaches 3^m after exactly 3^m applications. The register Y
then contains the output, before any output-dependent pause.
Consequently the reduction can supply L = K·3^m−σ itself.
From Z rewind f ordinary sweeps to the start of that application,
[encode the section](frontier_rotation.py) and read the instruction
bits. Each is distinguished by its pair of tape letters 1+x, 2−x.
The B stream contains the marked circuit's data and hence Y. This
recovers even polynomial-length outputs with one endpoint query.

For a color-zero version prepend the six cells (1,1,1,2,1,0) to x
and add six to k and q. Directly its following six ordinary rows are

    203010, 140010, 500010, 410010, 311010, 211200,

then it returns. Its final zero separates it permanently, and
the other five sites are all visited each period. Thus the
threshold depth and L are unchanged, and deleting the first six
sites of the new endpoint recovers Z. The only internal cut
that misses an entire 2T window in the open gap is the cut at six.
This proves the same two hardness statements with that single
exception to the meeting condition. The permanently free cut
itself rules out this variant on a packed lap.

## A whole interval of lengths without replay

Use the [modulus counter](period-spectrum.md) with b bits, modulus
M from 1 through 2^b, and clean value zero. Mark only value zero.
All moduli now use **one circuit**, with the modulus in its input.
The marking passes use one linear scan of the value bits for
negative literals and another for prefix ANDs, then reverse both
after the toggle. The intermediate AND for each new bit is stored
at its adjacent even address. Thus gate count and total address
movement stay O(b), including the jump back to wire zero.
The counter itself already has both bounds, so H, S, C and k are
Θ(b) at spacing 541. The first return distance is M. In particular

    L = MK−1601,        Z = A^(−1601) z.

The endpoint identity holds because the clean circuit and hence the
whole scanner return after MK ticks. The singleton then needs just
the endpoint formula. No intermediate sweep in the long gap needs
to be visited.

The family can be recognized without b or M. Try b from 1 through
n and discard mismatched sizes. Rewind z by f+1601, check the
section and recover the bits as in the endpoint reduction. Read the
modulus field, interpreting all zeros as 2^b. Recompile that input
and compare the complete x before accepting. All steps are polynomial
in the literal width. To compute any intermediate power, advance the
clean counter arithmetically modulo M for the whole applications
since the original section, rebuild the section with the correct
flag, and sweep the residual fewer than K ticks.

The implementation computes the timing, tape in compressed runs
and circuit tests. The literal recognition argument is theoretical.
The scanner constants make even the smallest literal row enormous.
For instance `counter_gap(100, 1 << 100)` uses k = 90114313219506994
and performs the length calculation without allocating the row.
