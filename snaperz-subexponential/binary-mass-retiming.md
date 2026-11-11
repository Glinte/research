# Retiming in polynomial work for binary-encoded mass

The particle-diagonal definition of D on a width-N, mass-M word uses
M-1 inverse sweeps. Its cost is not polynomial in log M. The already
proved creation identity and injection saturation give a different exact
constructor with at most

    N(N-1)(2N-1)/6

local gates, independent of M. All intermediate occupancies have
O(log(M+1)) bits. On Catalan inputs M=N the bound improves to O(N^2).
This evaluates the same involution D; it is not an ordinary long-power
algorithm and does not provide a subexponential canonical counter.

Implementation: [binary_mass_retiming.py](binary_mass_retiming.py).
The existing half-lap counter accepts `retiming_method='creation'` to
use it, while retaining the original diagonal constructor by default
for comparison.

## 1. Bound the number of explicit injections

Let J=A L, where L adds one head unit. On a nonempty word, J leaves
each coordinate in the initial positive run unchanged and passes the
added unit to the first zero. If that zero has a successor b, the local
pair (1,b) becomes (b+1,0). Thus the initial positive run increases by
at least one until all but possibly the final coordinate are positive.
If there is no earlier zero, J simply increments the final coordinate.

Consequently, for any width-N word z and k>=0, set r=min(k,N-1). Then

    J^k z = J^r z + (k-r)e_(N-1).                       (1)

This is the injection shortcut already used by the exchange map, now
applied throughout the recursive construction. It holds for arbitrary
nonnegative occupancies and for width one. The k-r injections are
replaced by one integer addition, not an uncharged loop.

## 2. Evaluate the creation recursion from right to left

The [all-mass creation theorem](family-reversal.md) proves

    D(0,z)=(0,Dz),       D L=J D,
    D(a,z)=J^a(0,Dz).                                   (2)

Start with the empty suffix and process the original coordinates from
right to left. At each coordinate a, prepend zero to the already retimed
suffix and apply (1) with k=a. This is exactly (2). The implementation
uses an iterative loop, so its stack depth does not grow with width.
Zero and unit total mass have the identity map and are handled directly.

For M>1, the exact number of local gates executed on x is

    G(x)=sum_(i=0)^(N-1) (N-i-1) min(x_i,N-i-1).        (3)

In particular,

    G(x) <= sum_(r=0)^(N-1) r^2,
    G(x) <= (N-1)M.                                    (4)

The extra copying and validation work is polynomial in N as well.
Every partial result has mass equal to a suffix mass of x, so no value
exceeds M. With ordinary integer arithmetic, a coarse uniform bit bound
is O(N^3 log(M+2)), including the O(N^2) coordinate work outside gates.
For M=N this becomes O(N^2 log(N+2)). A large phase in A^sD still costs
literal |s| ordinary sweeps; this result accelerates D, not that power.

The recursive map and the particle-diagonal map therefore agree on
every nonnegative word, including binary masses far beyond feasible
particle enumeration. Involutivity, reversal and the creation identities
are inherited from the proved equality, not inferred from large-number
tests.

## 3. Use in the complete canonical counter

The family reversor remains C_d(a,z)=(a,A^d D(z)). Selecting the creation
constructor changes only the evaluation of D(z). The half-lap stopping
criterion, elapsed clock, short midpoint rewind and pulse formula are
unchanged. Its total local-gate count now includes the creation gates
explicitly, as well as family steps, tail powers and midpoint readout.
The existing default diagonal ledger is retained.

Six dedicated tests check every nonnegative word through width five and
mass ten, injection saturation independently by literal iteration,
complete Catalan domains through width eight, huge binary-mass identities,
and complete canonical outputs at selected widths through 35. The
ordinary family-step count has not decreased; any measured improvement
here is an evaluation saving, not an asymptotic period bound.

The [combined audit](binary_mass_reflection_audit.py), saved in
[results/binary-mass-reflections.json](results/binary-mass-reflections.json),
compares both definitions on all 100947 words through width six and mass
sixteen. The new constructor uses 2305165 local gates there, versus
5941464 inverse gates for the particle diagonal; coordinate and arithmetic
work are recorded separately. Large binary controls through width 128
check involutivity and creation/reversal identities. The 128-cell control
has 1007-bit total mass and takes 460615 local gates for one retiming.

Complete canonical controls recompute the period and terminal parity by
1769303 independent ordinary sweeps across the selected widths. Both
half-lap implementations agree on every endpoint, clock, midpoint and
pulse count. Selected full-counter gate totals are:

| Width | Diagonal retiming | Creation retiming |
| --- | ---: | ---: |
| 35 | 1976700 | 1957357 |
| 50 | 8144840 | 7978672 |
| 69 | 34042570 | 32800022 |

These are local-gate totals, not wall-clock speedup claims. All ten
source hashes in the new audit verify. The original family-reversal
audit records the earlier source revision and diagonal algorithm.

```sh
python -m unittest test_binary_mass_retiming -q
python binary_mass_reflection_audit.py
```
