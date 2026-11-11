# Nine-cell first-core returns with competing exit coordinates

For H(a,b,c,d,e)=(1,1,1,1,a,b,c,d,e), a>=1 and b,c,d,e>=0,
the exact first arrival at the two-small-coordinate core, or a complete
primitive cycle avoiding it, is computable in polynomial bit time in
the binary mass M=a+b+c+d+e+4. Every positive first return from the core
to itself has the same guarantee, with an O(M^2) clock.

Implementation: [nine_prefix_four_controller.py](nine_prefix_four_controller.py).
This is a first-return construction, not a complete nine-cell counter.

## 1. Interior, core and finite controller

The closed rotation chamber is

    I={a>=11,b>=17,c>=17,d>=17,e>=2}.

Its exact H return is

    (a,b,c,d,e) -> (b-6,c,d,e+15,a-9),
    clock a+7, terminal-one count 1.

Thus (a,b-6,c-6,d-6,e+9) rotates. The primitive H period is one or
five, and its ordinary clock is the corresponding sum of the head plus
seven. The complement E of I among positive-headed suffixes is invariant.
Set

    K={x in E: at least two coordinates are below 17}.

Every E source outside K has one coordinate below its corresponding
interior threshold, and four coordinates at least seventeen. There are
10+17+17+17+2=63 position/value modes. Each source is an unbounded box.
Four exact head-one returns certify one affine H rule on that entire box,
its clock, its terminal count, and the absence of an earlier H visit.
There are 252 symbolic pre-states for these rules and four for I.

The mode map is a permutation. Tracking the permutation of the four free
coordinates gives at most 63*24 lifted modes. The complete finite table
has purely cyclic lifted routes of lengths at most twenty. Thirty-five
source modes have zero drift, sixteen transfer along one coordinate pair,
and twelve transfer simultaneously along two pairs. All nonzero drifts
preserve mass and the fixed defect. Their lap clocks have equal
coefficients on all four free coordinates, hence are constant at fixed
mass and mode, and along repeated translations.

## 2. Exact stopping with several competing bounds

The [eight-cell guarded-lap argument](eight-prefix-four-controller.md)
applies with several decreasing coordinates. For a lifted route, let
g_i be the maximum of 17-offset over all intermediate expressions
x_i+offset for a free coordinate. This includes the lap endpoint.

If an initial x_i<g_i, no whole lap is safe. Otherwise the largest number
of complete safe laps is

    r = min_{Delta_i<0} (1+floor((x_i-g_i)/(-Delta_i))).

Every intermediate endpoint of those r laps remains outside K, including
the last lap endpoint. The next lap reaches K within twenty H returns.
The clock is r times the fixed lap clock; other observations scale in
the same way. The final partial lap is replayed exactly. With zero drift,
at most one lifted lap finds either K or the first actual point return.

For the representative mode (a,2,c,d,e), the twelve-H route has

    Delta=(4,0,-4,4,-4),
    guards=(26,0,36,35,24),
    clock=3(a+c+d+e)+77,
    terminal-one count=18.

When all guards hold, its safe lap count is

    1+min(floor((c-36)/4), floor((e-24)/4)).

This competition is new relative to the eight-cell one-pair controller.
At fixed mass, K has two free dimensions after fixing its two small
coordinates. The previous interval-isometry theorem consequently does
not apply directly.

For a source in K, take one H return, then the exact first arrival above.
The continuation cannot enter an invariant interior or a closed cycle
disjoint from K, because the H map is a permutation. This proves a
positive first K return for every source, with additive exact observations.
The finite construction and arithmetic use polynomial bit work in log M.

## 3. Verification and scope

The [audit](results/nine-prefix-four-controller.json) checks 5103 ordinary
passages over all modes, with 5014 first-core exits and 89 complete
cycles. It also checks 63 binary native rules, 75 independently replayed
binary passages covering both possible decreasing-coordinate competitors,
five bulk/core cases and four positive core returns. Ordinary reference
work is 265690 sweeps / 2125520 gates. Five focused tests pass.

The binary passage controls hold a selected decreasing coordinate small
so that every H return can be replayed independently. They are not full
ordinary replays of enormous clocks. The unbounded symbolic certificates
and guarded-lap proof establish the arbitrary-mass claim.

For the canonical nine-cell H source, suffix mass is five, below the
core threshold. Thus this controller by itself performs no canonical
acceleration. The remaining task is an exact reduction of the induced
two-dimensional core map; larger controller tables alone do not supply
that reduction or a growing-width complexity bound.

The [subsequent subtraction passage](nine-prefix-four-subtraction.md)
certifies one unbounded first-core family through a two-pair route,
including its exact clocks and terminal parity. In explicit source and
target coordinates, its endpoint is a modular Fibonacci matrix up to
common sign. Closure under subsequent section transitions remains open.

```sh
python nine_prefix_four_audit.py
python -m unittest test_nine_prefix_four -q
```
