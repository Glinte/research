# Updated ARRIVAL budget: quadratic size is now sufficient

**Later reusable-simulation update:** the
[recurrent readout theorem](recurrent-rotor-counting.md) supplies a separate
polynomial algorithm under a stronger promise: indefinite canonical
simulation with internal root/section observables, possibly up to
telescoping corrections. That route permits any uniformly constructed
exp(o(n))-size marked graph. The cube-root budget below still applies to
the general one-shot halting route; no faithful construction for either
route is supplied.

The user supplied a newer preprint after the earlier ARRIVAL investigation.
Its primary arXiv text was checked on 7 November 2026.

Ghorbani, Lopes, and Mnich, [ARRIVAL in cube-root subexponential time](https://arxiv.org/abs/2610.28241),
20 October 2026, Theorem 1.1, gives deterministic time
`2^O(N^(1/3) log^(2/3) N)` for Multi-ARRIVAL with at most `2^N` tokens.
The model has binary token counts, absorbing terminals, and a path from
every nonterminal to a terminal. It computes terminal totals; arbitrary
switching flows are not necessarily actual edge-use profiles. Definition
5.3 and Proposition 5.4 supply the unit-increment and input-monotonicity
properties used by its guessing maps.

## 1. Consequence for this research

Substitution in that bound gives the sufficient size condition

    N(n) (log N(n))^2 = o(n^3).

In particular a faithful O(n^2)-vertex construction gives

    2^O(n^(2/3) log^(2/3) n) = exp(o(n)).

Construction, token bit lengths, the number of solver calls, and exact
readout must also stay within the desired total work. The existing
[marked-edge threshold reduction](round47.md#2-exact-edge-counts-reduce-to-destination-decisions)
uses polynomially many single-token calls on O(N) switches. It therefore
transfers the new solver bound to exact marked-edge counts without
identifying a feasible switching flow with the actual trajectory.
The [section parity theorem](canonical-membership-counting.md) now makes
elapsed clock and section-count parity sufficient for the pulse answer.

The threshold constructions must meet the solver's sink-reachability
promise. For a known terminating run, vertices having no directed path
to a sink are never visited. They can be removed and their incoming
ports redirected to a sink without changing that run. This is a static
graph reachability computation. The counter detour preserves the run
until its alarm, and adds paths to a sink. No orbit knowledge is needed
for this cleanup.

`arrival_threshold.count_port` now performs this cleanup before each
oracle call. Exhaustive terminating graphs of one and two switches check
that the destination is preserved, and every query vertex can reach a
sink. This is a promise adapter, not a Snaperz reduction or a termination
test for arbitrary switch graphs.

## 2. Which earlier conclusions change

The [variable-mass component bound](round48.md) still requires
Omega(n) reachable switches per independent universal pair gadget.
It excludes logarithmic gadgets, but a resulting quadratic total is
no longer outside the general solver budget. The later
[isolated mass construction](rotor-readout-obstruction.md) now supplies
a matching O(n)-switch core plus a static mass label: its common clock
has period lcm(1,...,n), and arithmetic decoding modulo the stored mass
gives the positive pair gate. A collection of n such components has
quadratic size. Their compositional interface is still missing.

The same follow-up proves that H repeated bit reads through exit labels
need at least H switches, even with persistent scratch. A mass-two versus
mass-three reset report requires floor(H/2)-floor(H/3) switches; no finite
gadget reports these branches correctly for indefinitely repeated isolated
calls. Affine token encodings, including complementary reservoirs, also
need Omega(Q) switches to materialize Q copies of a nonlinear gate output.
These bounds restrict specific read/branch/amplification interfaces. They
do not rule out all scheduled or token-based constructions. The amplified
affine-token bound also applies to full-sweep compilers promised only
canonical phase inputs: three explicit canonical states provide an
all-width nonlinear-output witness. A one-shot scalar counter is outside
that sweep-output interface.

The failed scheduled-register interfaces in rounds 50--52 remain
failed: their charge and common-period arguments do not depend on the
solver exponent. The new budget does not repair their correctness.
Likewise, the [queue obstruction](queue-arrival-obstruction.md) excludes
the direct additive-token interface regardless of size, and the raw
arrival-time replacement is nonmonotone as well.

The remaining construction target has shared occupancies, changing
neighboring pair masses, and a proved joint data/control invariant. The
reusable version should also supply internal root and section observables;
their recurrent mean rates determine p_n and v_n by rational linear
algebra. An autonomous clock alone cannot repair affine occupancy-charge
registers: the new necessary condition p_n | lcm(n,M) forces the clock
period M to contain every prime power of p_n missing from n. In particular,
independent power-of-two clocks fail at n=3 regardless of size.

General joint nonlinear encodings and data-dependent clock invocations
remain open. An isolated fixed-mass gate or an orbit-sized transaction
table does not meet the construction target. The membership counting
direction remains independently open; no ARRIVAL reduction has been
established here.

The later [unit-increment period criterion](unit-increment-period-obstruction.md)
adds a distinction: if a unit-increment map itself replays canonical root
visits indefinitely on a finite k-coordinate box, then p_n must divide
lcm(1,...,k). This is an application of known nonlinear Perron-Frobenius
period restrictions, with a finite-box proof. It constrains that recurrent
encoding contract; it does not apply merely because an ARRIVAL reduction
uses a unit-increment **guessing** map to find one fixed point. Rotor-state
dynamics also need not be a unit-increment map of its storage coordinates.
