# Fixed gate orders retime the same local histories

The proposed shortcut was to change coordinates by rescheduling the
gates, then find a smaller prefix with a long independent evolution.
The earlier gate-order theorem gives a cheap root-preserving conjugacy,
but does not describe how that conjugacy changes individual contact
times or the terminal observable.

The exact answer is a time shift at each gate. A fixed order cannot
delay the first interaction across cut k by more than k-1 sweeps.
On the hard width-42 input, optimizing over **every fixed order** and
every cut with at most forty left cells gives first contact at most
260, versus 245 in the ordinary order. The retained 71,209-sweep wait
has not been reduced to a smaller independent problem.

There is also useful positive bookkeeping: the terminal trace has one
explicit shift. Full cycles keep their terminal count, and open blocks
have an endpoint correction computable with at most n-2 inverse sweeps.
Thus rescheduling preserves endpoint, elapsed time, and terminal parity
without assuming that its instantaneous last bit is the physical bit.

## 1. A height profile for an arbitrary order

There are n-1 gates g_0,...,g_(n-2). Let T_sigma apply each gate once
in the order sigma. The ordinary sweep A uses increasing indices.
Set

    h_0=0,
    h_i=h_(i-1)+[g_i occurs before g_(i-1) in sigma].     (1)

Then 0<=h_i<=i, and every height increment is zero or one. Gates at
nonadjacent indices commute. Consequently their irrelevant ordering
does not enter (1).

For each level ell=1,...,H, H=h_(n-2), let b_ell be the first index
with h_i>=ell. Define Phi_h by executing, in that order of levels,

    g_(n-2)^(-1), g_(n-3)^(-1), ..., g_(b_ell)^(-1).     (2)

Its inverse executes the opposite words in the opposite level order.
Both are explicit bijections. Each uses exactly sum_i h_i local gates,
at most (n-1)(n-2)/2, and fixes R_n because b_ell>=1 and the root's
entire tail is zero.

This is a layered form of the existing order conjugacy. No new
period-equivalence claim is attributed to (2) alone.

## 2. The stronger prefix and gate-history identities

Let S_k(x) be the mass in the first k coordinates, with S_0=0 and
S_n equal to total mass. For any nonnegative word x of width n,

    S_k(Phi_h x)=S_k(A^(-h_(k-1)) x),  1<=k<n.          (3)

The total mass is unchanged. Thus adjacent differences in these
staggered prefix masses reconstruct Phi_h x.

One way to prove (3) is to regard (2) as undoing ordinary gate events.
At level ell it removes event 1-ell at precisely the suffix of gates
whose heights are at least ell, proceeding right to left. The right
neighbor's event at that level has already been removed. The left
neighbor has undergone exactly ell-1 removals at this point: the
increments in (1) are at most one. These are precisely the neighboring
event counts needed to undo the indicated ordinary event. Nonadjacent
events commute. After all levels, gate i has event count -h_i.
Only gate k-1 changes S_k, giving (3).

Now start the scheduled system at y=Phi_h x. Number ordinary forward
sweeps so that x is the state at time zero; negative times use A^-1.
Write E_i(t) for the ordered pair consisting of the input and output
of gate i during ordinary sweep t. Then

    scheduled gate-i event at sweep t = E_i(t-h_i).      (4)

To see the timing, just before scheduled gate i at tick t, its left
neighbor has supplied ordinary event t-h_i, regardless of which of
the two occurs first in sigma. Its right neighbor has supplied ordinary
event t-h_i-1. These are exactly the ordinary gate-i dependencies.
At the two endpoints use the unchanged zero/total prefix masses.
The equality of both inputs makes the output equal too. Induction
through the schedule proves (4) and the updated snapshot (3).

In particular,

    T_sigma Phi_h = Phi_h A.                            (5)

The full local input/output histories are retained, not merely the
period or endpoint. On a closed orbit, the histogram of any function
of one gate's input and output is independent of the order, after this
coordinate change. The simultaneous whole-state histories need not be
equal.

## 3. Exact optimization of independent cuts

At a spatial cut after k cells, the boundary is gate i=k-1. Let

    kappa_i(x)=min {t>=1 : E_i(t) is not the identity}.   (6)

This is exactly the first sweep when the full evolution differs from
the independent product obtained by omitting that gate. Until then all
boundary calls are identities. At the first nonidentity call, prefix
mass changes by a nonzero amount; the other gates cannot undo that
difference because they lie inside the two factors. This argument
applies to any fixed order and to unbalanced factors as well.

For a chosen height h=h_i, (4) gives

    kappa_i^sigma(Phi_h x)
      = h + min {s>=1-h : E_i(s) is not the identity}.   (7)

If the newly exposed past events 1-h,...,0 are all inactive, this is
kappa_i(x)+h. Otherwise the first contact is at most h. Hence, for
every order and every state for which (6) is finite,

    kappa_i^sigma(Phi_h x) <= kappa_i(x)+i.              (8)

The bound allows choosing sigma after inspecting x. It is not limited
to a preset family of schedules.

There is an exact all-order optimizer, not just the upper bound. For
each cut i, test its i+1 possible integer heights. Read the past events
once, by undoing at most n-2 ordinary sweeps. As h increases by one,
the past window acquires only one older event; maintaining its earliest
active event evaluates (7) in constant many integer operations per h.
Every h in 0,...,i is attainable: reverse gates 0,...,h and leave the
later gates in increasing order. Their height at gate i is h.

For a set of cuts with ordinary first contacts at most K, construction
uses K forward sweeps, at most n-2 inverse sweeps, O(n^2) height tests,
and O(n^2) conjugation gates for a maximizing witness. No gate orders,
canonical periods, or long terminal waits are supplied. Discovery is
still proportional to K; this is not a nonliteral contact-clock oracle.

## 4. Application to the actual width-42 wait

Start from the existing SOURCE_42. Restrict to cuts 1,...,40 so that
the original 41-cell first-event computation is not retained as the
left factor. A fresh ordinary run discovers every required contact
within 245 sweeps. Thirty-nine inverse sweeps provide the necessary
past events. The optimizer checks 820 cut/height candidates, representing
all fixed orders for this local objective.

The exact maximum first contact is **260**, attained at cut sixteen
with height fifteen. One witness order is

    15,14,...,1,0,16,17,...,40.

It permits 259 independent sweeps. Its coordinate change uses 495 gates.
The discovery ledger is:

| Work | Count |
| --- | ---: |
| Forward source sweeps | 245 |
| Forward source gates | 10,045 |
| Inverse source sweeps | 39 |
| Inverse source gates | 1,599 |
| Cut/height candidates | 820 |
| Past-event tests | 780 |
| Witness conjugation gates | 495 |

The source evolution costs 11,644 gates, plus 495 for the witness.
Independent validation replays the winning full and product evolutions
through their first divergence and separately checks the transported
259-sweep block. Those validation costs are recorded separately.
The 71,209 terminal wait is a previously verified comparison value,
not a stopping input to this construction and not newly traversed here.

This closes fixed rescheduling followed by one independent cut as a
way to turn this hard wait into a substantially smaller computation.
It does not exclude interacting blocks, changing cuts after contacts,
or an independently proved adaptive coordinate transformation.

## 5. Terminal counts and exact block transport

Only the last gate changes the last coordinate, so (3)--(5) imply

    (T_sigma^t Phi_h x)_last = (A^(t-H)x)_last.          (9)

Let V_A(x,L) and V_sigma(Phi_h x,L) count their respective terminal
coordinates at input times 0,...,L-1. Define

    Q_H(x)=sum_(j=1..H) (A^(-j)x)_last.

Shifting the two finite sums in (9) gives

    V_A(x,L) = V_sigma(Phi_h x,L)-Q_H(x)+Q_H(A^L x).     (10)

Thus a valid scheduled block summary transports as follows: decode its
endpoint by Phi_h^-1, retain L, and apply (10) to its terminal count.
The conversion costs O(n^2) gates, independent of L. It does not
construct the scheduled summary or make its power computation free.

On a complete cycle the potentials cancel. For the canonical root,
Phi_h R_n=R_n, so the rescheduled primitive period is p_n and its
terminal count is exactly v_n. For n>=2 the existing section-parity
theorem therefore gives the original pulse count directly from that
rescheduled cycle's period and visit parity. No physical midpoint
decoder or replay is needed. Open blocks require the correction; their
raw visit counts can differ.

## 6. Scope and verification

The gate-order conjugacy was already known. The additions are the exact
local-history shifts, the all-order contact optimizer, and the terminal
count transport. They show why the proposed rescheduling shortcut fails
on the hard input; they do not establish an asymptotic counting bound.

The [implementation](gate_history_retiming.py) includes the layered
coordinate changes and a budgeted optimizer. Six tests compare every
small state and order with the old conjugator, verify full gate-event
pairs on arbitrary nonnegative words, exhaust small all-order contact
maxima, and check open-block corrections and complete canonical cycles.
The charged audit records the width-42 construction and validation,
along with source hashes and reused comparison evidence.

```sh
python -m unittest test_gate_history_retiming
python gate_history_retiming_audit.py results/gate-history-retiming.json
```
