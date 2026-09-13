# Round 51: proposal — carry the gate schedule in token position

Date: 2026-09-14.

**Completed follow-up:** [Round 52](round52.md) proves a new obstruction
for the path registers and two milestones, then exhaustively rejects their
endpoint-wiring extension with one unrestricted persistent scratch bit.
No transaction protocol was found. The original proposal follows.

**Status at proposal time: a bounded test, not a working encoding.** The
next algorithmic test I recommend is an autonomous rotor walk whose token
position selects the next Snaperz gate. Its chance of success is unknown.
No new wiring search or compiler had been run at that point.

## 1. Change the interface that caused the contradiction

Round 50 required every raw gate call to start at the same vertex, end at
one exit, and store the next gate index in rotor memory. Its general
obstruction concerns a unique, phase-independent data code separated from
that memory clock. The two exhaustive searches used that common entry.

Instead, mark internal control vertices q_0,...,q_(n-2). A single token
follows permanently wired paths from q_i to q_(i+1), implementing g_i on
the way, and from q_(n-2) back to q_0 after the last gate. These are
milestones inside one run, not externally selected entries or restarted
calls. The token's location carries the instruction index. Every control
vertex's rotor bit and all other persistent memory still count as storage.

The boundary invariant describes (r,q_i), where r is the complete rotor
memory. It may admit multiple memories for a logical state. All admitted
reachable memories must implement the next gate and preserve the invariant;
an external decoder must not choose a route or reset scratch switches.

There is a precise reason the Round 50 proof does not automatically extend.
Its per-step charge identity remains valid, but a segment from q_i to q_j
satisfies

    C(r_after) - C(r_before) = [e_(q_i)] - [e_(q_j)].

This is not the same fixed charge increment after every raw gate. The
ten-call argument establishing an element of order ten therefore cannot
be imported unchanged. This observation only removes that particular
contradiction; it does not establish that suitable control paths exist.

## 2. A second obstruction must be respected from the start

Moving the clock alone cannot implement the entire Snaperz permutation
with one unique complete memory encoding per state at a sweep boundary.

**Corollary of Round 48's common-period theorem.** Suppose every sweep
starts at q_0, completes at its next visit to q_0, and all logical states
have unique complete boundary memories. Cut edges returning to q_0 and
redirect them to a fresh exit. This gives a fixed-entry, single-exit
invocation graph whose recurrent memory cycles all have the same primitive
length. Faithful unique encoding would force all Snaperz cycles to have
that length.

At n=4, the sweep has three cycles, of lengths 3, 5, and 6. Thus this
universal unique-memory interface is impossible, even if gate selection
uses token position internally. The cycles are listed in Round 38,
section 4, and were independently enumerated again from `snaperz.py` for
this proposal: all 14 states occur, with lengths [3,5,6].

This corollary does not exclude an interface supporting only the canonical
execution, or one with multiple persistent auxiliary encodings per logical
state. In the latter case a complete-memory cycle can cover several
repetitions of one logical cycle. Any surviving design must state which of
these relaxations it uses. Merely deleting the old clock bit is insufficient.

The common-period result is proved locally in Round 48 using
[Pham's rotor-router theorem](https://arxiv.org/abs/1403.5875).

## 3. The first deliverable

Work on two overlapping gates on three cells, using the proved cyclic
registers as an available primitive. Specify actual paths between two
control milestones and a symbolic invariant for shared data and persistent
scratch. Cover the canonical schedule, its changing pair masses, zeros,
and the reset branch. No whole-orbit lookup table qualifies.

The first useful result is either a proved transaction protocol or an
obstruction for a precisely stated protocol class. Before a large wiring
search, check its charge relations, repeated-call behavior, and the
full-sweep corollary above. Search over an arbitrary larger collection of
auxiliary bits has no current justification.

A successful three-cell demonstration must next attach a fourth cell
through the same register/control interface. Give a construction uniform
in the mass bound, and a tree decomposition including all control paths.
Without this compositional step, a finite success is not evidence of an
all-length reduction.

## 4. What would connect success to the original objective

The eventual construction must be initialized directly from n, implement
the canonical computation, recognize its stopping event, and expose a
marked edge whose count recovers the physical pulse count (or supply both
the canonical period and the required midpoint bit). Persistent scratch
must not make a logical return invisible to the stopping mechanism.

For N polynomial in n and treewidth w, Round 49's threshold lemma together
with [Haslebacher's ARRIVAL algorithm](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ICALP.2025.95)
would give exact counts in

    2^O((w+1) log^2 N),

up to polynomial factors. Thus (w+1) log^2 n=o(n) is a sufficient width
target. This remains conditional on the entire faithful terminating
encoding, not just on a register or a moving token.

This proposal stays within the original counting objective and changes a
specific untested interface assumption. It does not establish that ARRIVAL
is the most likely route to a breakthrough. If no concrete protocol passes
the bounded test, stop this construction effort rather than enlarge the
search indefinitely. The cap-cancellation and persistent-contact problems
remain alternative structural theorem targets, with no established
subexponential counting consequence.
