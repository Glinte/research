# Queue inputs obstruct direct ARRIVAL encodings in counts and times

The separately working agent's report, supplied by the user, contains the
terminal-section parity theorem already incorporated in the
[membership counting work](canonical-membership-counting.md), an independent
physical-payload proof of it, a newer ARRIVAL runtime, and queue witnesses.
This note incorporates the queue obstruction and strengthens the
arrival-time claim. It does not count the shared parity theorem twice.

**Result.** No fixed, halting abelian network can represent all these
queues by adding a fixed nonnegative token vector for each incoming bit
and reading deletions as nonnegative absorbed-token counts. There is no
size bound on the excluded networks. On canonical initial states, one
extra input can suppress all n eventual departures. Thus even a monotone
approximation to that count must incur additive error at least n/2 on
one of the two inputs.

There is a separate all-width obstruction to using ordinary arrival
times as monotone completion-time coordinates. From the same canonical
root, two terminating single-input queues finish in the reverse order
to their arrivals, with an exact two-tick difference. A third arrival
time makes the whole queue survive forever.

These are interface obstructions. Scheduled whole-computation reductions
with a different input/output contract, complementary or signed encodings,
input-dependent internal initialization, and other readouts remain open.
Adding a fixed controller while retaining the stated additive input and
absorbing-count output does not escape the theorem: its fixed memory and
clock tokens are already included.

## 1. The additive-input obstruction

Fix initial queue z and, for finite-horizon output, a horizon H. Consider
a fixed finite abelian routing network, fixed internal memory, and any
fixed background tokens. Encode the binary arrival word by

    input(b) = background + sum_t b_t v_t,     v_t >= 0.

Read the desired output as a sum of designated absorbing counts, or more
generally by a fixed coordinatewise nondecreasing decoder. The compared
encoded inputs must halt. The graph may depend on z and H, but neither
the graph nor its initial internal memory depends on b.

Its output is nondecreasing under b<=b'. To prove this, execute a legal
terminating routing for input(b) first from input(b'), leaving the extra
tokens unused. It is still legal and makes the same absorptions. Finish
routing the extra tokens. Absorbed tokens cannot be removed, and the
abelian property makes the final output independent of this order.
This is the same general argument as the earlier
[unary gate obstruction](round41.md#4-a-broader-obstruction-to-a-halting-chip-based-gate-compiler),
now applied to the exact driven-queue interface. The routing property is
also established in Holroyd et al.,
[Chip-Firing and Rotor-Routing on Directed Graphs](https://lionellevine.github.io/sand.pdf),
Section 3.

Snaperz processes a tick by prepending the incoming one, taking A, and
removing the final coordinate when it is one. For z=(1), H=1,

    no arrival:    G(1)=empty,          one departure;
    one arrival:  G(1,1)=(2,0),        zero departures.

Both inputs are erodible. This already contradicts the proposed count
interface for any number of auxiliary switches or clock tokens.

The H here is the represented Snaperz horizon. The network's readout is
its completed absorbing output. Counts taken after an externally imposed
number of rotor microsteps do not have this abelian-order argument and
are not claimed excluded by it.

## 2. A full-width shield from one extra input

For n>=3 start at the canonical phase

    z_n=A_n R_n=(n-1,1,0^(n-2)).

Without input it erases completely and emits n units. Prepending a unit
at its first tick instead gives

    y_n=(1,n-1,1,0^(n-2)).                                (1)

Its first-three-cell color is chi(y_n)=1, so it is not erodible. More
strongly, its only nonempty balanced prefixes have lengths 1 and n+1.
The length-one prefix (1) is not shielded. The proved characterization
of the [erasure core](eroding-prefix-invariant.md#3-the-all-width-invariant)
as the longest shielded balanced prefix therefore forces

    c(y_n)=n+1.

Thus its entire ordinary cycle has terminal zero: **no units ever leave**.
This strengthens the supplied lower bound of four surviving cells.

At n=3 the literal cycle is

    1210 -> 3010 -> 2200 -> 1210.

The no-input queue 210 emits at ticks 1,3,4. The extra-input queue emits
zero forever. For every n>=3 the corresponding eventual outputs are n
and zero. A monotone real-valued prediction f must satisfy f(0)<=f(1).
If both errors are at most delta, then n-delta<=f(0)<=f(1)<=delta, so
delta>=n/2. No finite-factor multiplicative approximation respecting
zero output can fit both. This concerns the monotone output interface,
not unrestricted predictors or a canonical-only period formula.

## 3. Arrival time is nonmonotone even when both queues terminate

Let Q_n(a) be the completion tick, after the sole arrival at tick a,
of the queue initially R_n. Let h_n=H(1^n), its finite unforced erasure
time. For every n>=2,

    Q_n(1) = n+1+h_n,
    Q_n(n) = n-1+h_n.                                    (2)

**Proof.** Arrival at tick one gives `(1,n,0^(n-1))`. Its first swept
state is R_(n+1), with no deletion, so completion takes
`1+H(R_(n+1))`. The established root-cone identity gives
`H(R_(n+1))=n+h_n`.

Without that early arrival, the root's first n-1 erasure ticks leave
`1^(n-1)` and emit exactly one unit. Arrival at tick n then makes `1^n`.
Its erasure takes h_n ticks, starting with tick n, so the absolute
completion time is n-1+h_n. Both queues eventually emit all n+1 units.
This proves (2), including n=2.

Consequently delaying the input from tick 1 to tick n makes completion
**two ticks earlier**, with both completion times finite. Raw completion
time is not coordinatewise nondecreasing in the arrival times.

For n>=3, arrival at tick two produces exactly (1) after one unforced
root sweep. Section 2 gives

    Q_n(2)=infinity,     eventual departures at a=1,2,n are n+1,0,n+1.

Thus the extended completion-time function, and the eventual departure
count as a function of the sole arrival time, are neither nondecreasing
nor nonincreasing on this same canonical initial queue. At n=3 the
completion times for arrivals 1,2,3 are exactly 7,infinity,5.

The supplied finite-to-infinite delay example alone was compatible with
a nondecreasing completion-time function; (2) supplies the missing
reverse comparison without relying on infinity. No general reduction
from different coordinates or a different order is excluded.

## 4. Consequence for the fixed-point route

The [new ARRIVAL algorithm](arrival-budget-update.md) applies to its
specified routing model and unit-increment guessing maps. Counts and
ordinary completion times of these raw Snaperz queues fail the necessary
monotonicity, before any issue of graph size or running time arises.
Changing from one of these two raw interfaces to the other does not
supply that hypothesis. An alternative encoding needs its own invariant,
monotonicity proof, and exact period/section-parity readout.

The proofs here concern all incoming streams for a fixed initial queue.
They do not exclude a network designed only for the particular stream
that a canonical parent actually generates. Such a restriction needs a
constructive characterization and cannot assume its hard clock labels.

## 5. Reproducible checks and work accounting

Run `python queue_arrival_audit.py`. The saved
[audit](results/queue-arrival-obstruction.json) includes source digests
and the following independent checks:

- Whole-core certificates for root widths 3 through 256, checking the
  actual first root sweep and balanced-prefix contacts. A separate
  erasure classifier confirms the core through width 16, using 2921
  literal sweeps and 38870 gates, retaining 2922 states.
- Both terminating arrival experiments and the independent all-ones
  erasure for widths 2 through 36, 50, and 69. All 37 comparisons satisfy
  (2). Together with the small witnesses, the 115 queue runs use
  1385037 ticks and 70750682 local gates. No work cap was reached except
  the deliberately one-tick finite-horizon example.
- An independent one-lap control at width 69 reproduces the supplied
  `p=1125011`, `v=791548`, `epsilon=0`, `T=1124943`. It uses 1125011
  sweeps and 76500748 gates; this work is separate from the queue runs.

The large core certificates use the proved invariant and balanced-prefix
characterization, not prolonged simulation without a departure. The
all-width conclusions come from Sections 1--3. These finite runs supply
implementation checks and no asymptotic acceleration claim.
