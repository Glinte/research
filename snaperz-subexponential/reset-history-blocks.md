# Arithmetic reset histories with the physical wiring retained

**Result:** an exact compressed temporal relation across unbounded sequences
of resets, an additional canonical four-column relation, and two guarded
five-sweep relations that retain both outgoing flux and later payload
demands. Terminal closure recovers the known three-cell and five-cell
variable-mass formulas. **This file does not provide a canonical history
generator or a subexponential counting algorithm.**

The useful advance over the earlier forward-only boundary guard is that
the representation crosses arbitrarily many resets and remembers their
order and their right-hand payloads. It also distinguishes a reset pulling
zero mass from an unconstrained zero-flux event.

Code: [reset_history_blocks.py](reset_history_blocks.py).
Tests: [test_reset_history_blocks.py](test_reset_history_blocks.py).
Audit: [results/reset-history-audit.json](results/reset-history-audit.json).

## 1. Exact temporal column semantics

Let x_i(t) be a cell's occupancy before sweep t, f_i(t) its incoming flux
from the left gate, and f_(i+1)(t) its outgoing flux. Write

\[
a_i(t)=x_i(t)+f_i(t).
\]

The gate and the occupancy update require

\[
\begin{array}{c|c|c}
a_i(t)& f_{i+1}(t)&\text{extra condition}\\\hline
0&0&\text{none}\\
1&-b&x_{i+1}(t)=b\ge0\\
\ge2&1&\text{none}
\end{array}
\qquad
x_i(t+1)=x_i(t)+f_i(t)-f_{i+1}(t).
\]

These are the same temporal flux conditions used by
[short_cycle_count.py](short_cycle_count.py). The additional condition is
part of the interface even when b=0. Dropping it would allow a neighboring
cell with positive occupancy at a reset that is supposed to pull zero.

The previous `(D,mu)` prefix guard gives long stretches of f_out=1. The
following reset-time representation connects those stretches chronologically.

## 2. First reset sequence and the exact second-column lift

Use one-based cell numbers in this note. The first cell has no incoming
flux. Let tau_j be its reset times, measured just before that sweep, and
let B_j be the second-cell payload pulled at that reset. Assume B_j>=1.
Then

\[
\boxed{\tau_{j+1}-\tau_j=B_j+1.}
\]

This is an exact renewal relation: after a reset the first occupancy is
B_j+1; it takes B_j forward sweeps to become one again.

For the interval beginning at tau_j the two outgoing words are

\[
\boxed{f_1=(-B_j,1^{B_j}),\qquad
       f_2=(0,1-B_{j+1},1^{B_j-1}).}
\tag{1}
\]

The next column must have occupancy B_(j+1)-1 at time tau_j+1. The first
two occupancies, before the sweep at offset u, are

\[
(x_1,x_2)=
\begin{cases}
(1,B_j),&u=0,\\
(B_j+1,0),&u=1,\\
(B_j+2-u,B_{j+1}),&2\le u\le B_j.
\end{cases}
\tag{2}
\]

**Proof.** The first reset clears the second cell, whose gate is then
idle. The next incoming unit makes its pre-gate occupancy one, forcing
a reset. The reset must load B_(j+1), because later incoming unit fluxes
leave a positive second occupancy unchanged until the next first-cell
reset. Hence the demanded third payload is B_(j+1)-1. This proves the
entire timed word, including its endpoint.

The B_j=0 case is separate: first occupancy one and second occupancy zero
then remain fixed at that interface. Canonical roots of width at least
three enter the positive-payload class, so this case is not silently mixed
with (1).

### Compression and composition

The implementation accepts a run-length payload motif, repeated N times.
A run B=b of q reset intervals has duration q(b+1), irrespective of how
large q or b is. Division identifies the interval containing a queried time.
Looking ahead by one payload gives (1) without expanding the reset count.

Thus an input such as `(2^(10^30),7^(10^30+1))^(10^30+3)` describes about
10^60 reset intervals using two runs. This is a supplied history, not a
method to discover the canonical payload sequence.

Prefix fluxes also remain arithmetic. At any queried time,

\[
\sum_{s<t}f_1(s)=1-x_1(t),\qquad
\sum_{s<t}f_2(s)=1+B_0-x_1(t)-x_2(t).
\]

### A complete terminal closure, and its scope

If the third cell is the final cell, its outgoing flux is zero. Conservation
and the demand in (1) give exactly

\[
\boxed{B_j+B_{j+1}=M}
\tag{3}
\]

for total mass M. Positive payloads therefore alternate B,M-B, or stay
constant when 2B=M. This closes the entire physical three-cell history,
including unlimited repetitions. For the root and M>=3 it gives period
M+2. This is the known three-cell base case, recovered as a check of the
new temporal interface; it is not additional original-width progress.

## 3. What the third column permits

At tau_j+1 the third cell is cleared by the second-cell reset. It then
receives B_j-1 unit inputs, followed by one zero input before its next
forced drain. Write C=B_(j+2)-1.

- If B_j=1, it receives no units, stays zero, and necessarily B_(j+2)=1.
- If B_j>=2, the first unit forces a reset, leaving occupancy D+1. Later
  units retain that value. At the final zero there are exactly two choices:
  - **Carry:** D=C>=1, then the zero step decrements C+1 to C.
  - **Split:** D=0, then the zero step resets occupancy one, demanding
    a later right payload C-1.

Consequently B_j=1 if and only if B_(j+2)=1. The two choices above are
complete for an active interval; they are not sampled possibilities.

`ThirdColumnLift` represents either choice word in compressed form and
provides the exact third-cell trajectory, third outgoing flux, and fourth
occupancy demands. It does not conflate the choice with an arbitrary
update of persistent processor memory.

For example, constant B=2 has a carry lift with flux `(1,0,-1)` and a
split lift with flux `(0,0,0)`. The split lift still demands fourth
occupancy zero at two specified times. An all-zero flux word alone omits
those constraints.

### Canonical histories select the split branch

Arbitrary supplied payload histories permit different choices. That is
**not** the remaining canonical ambiguity here: the parallel section
analysis proves the invariant

\[
x=(H,0,0,0,z),\qquad H\ge4,
\]

at paired canonical section visits. A brief algebraic proof is as follows.
The paired map on r=(u,0,w), u>=2, forms the injected vector
`(0,0,A(w))`. After at least two injections its first coordinate is one
and its second coordinate is positive. The final sweep therefore starts
`(v,0,...)` with v>=2. The remaining two suffix sweeps preserve that leading
zero. Hence the paired section retains three zeros after its head.

At the third cell's primary reset, this invariant leaves the fourth
occupancy at zero. The split branch is therefore forced. The literal
canonical audits through width 30 agree, but the invariant is the reason
to use this branch, not the samples.

## 4. A branch-free four-column relation

Index paired intervals by their section heights H_j>=4. Start the interval
one sweep before the section `(H_j,0,0,0,...)`, at the first-edge reset
whose payload is H_j-1. The next first-edge payload is one. The total
paired duration is H_j+2.

Combining the canonical split lift with the fourth column gives

\[
\boxed{f_4=(0,0,0,4-H_{j+1},1^{H_j-4},0,0).}
\tag{4}
\]

At offset three the fifth occupancy is required to equal H_(j+1)-4.
These are all fifth-cell requirements from the fourth gate in that pair.

**Proof.** The fourth cell is zero through the first three zero-flux
events. Its first incoming unit, at offset three, causes a reset. It
must load H_(j+1)-3 so that the later third-cell drain can clear it.
That reset demands fifth payload H_(j+1)-4. Subsequent unit inputs
preserve the positive occupancy; the later drain clears it and the
remaining zero inputs leave it zero. This proves (4), including the
zero-payload case H_(j+1)=4.

The complete first-four-cell state is stored arithmetically by
`PairedResetHistory.state(time)`. Its prefix flux is
H_0 minus the current total of those four cells. Run lengths in the
height word and an outer repetition count both remain compressed.

### Another exact terminal closure

When the fifth cell is terminal, conservation and its demand give

\[
\boxed{H_j+H_{j+1}=M+4.}
\tag{5}
\]

The root height sequence alternates M,4. For M>=5 its primitive period is
M+8. This recovers the known width-five formula, now through a physical
history relation that composes across arbitrary numbers of resets.

For larger widths, (5) need not hold: the fifth cell has an outgoing gate.
The next exact necessary condition remains useful:

\[
\boxed{H_j=4\quad\Longleftrightarrow\quad H_{j+2}=4.}
\tag{6}
\]

After its forced drain the fifth cell receives H_j-4 unit inputs and
then five zero inputs. If there are no units, it stays zero until the
next forced drain. If there is a unit, it becomes positive, and a zero
input gate never changes a positive occupancy to zero. This proves both
directions. For canonical width greater than four, every other paired
height is four.

## 5. Crossing the five-zero window

For an active paired interval H_j>4, let D be the sixth payload at the
fifth cell's first unit-input reset. The ensuing unit inputs retain fifth
occupancy D+1. It then experiences **exactly five consecutive sweeps with
zero incoming flux** before the next demand is checked.

This reduces the next temporal lifting problem to a fixed physical window.
The following two identities preserve the actual complete suffix and also
give a two-cell outgoing interface. Ticks within a window are numbered
zero through four. `R` means a reset and `F` a forward branch.

### RFRFF family

Entrance suffix `(1,1,w)`, with w_0>=1. Write A(w)=(C,v), so C>=1. Then

\[
\boxed{A^5(1,1,w)=\bigl(C,\ J^2(0,0,A^2(v))\bigr).}
\tag{7}
\]

In particular, the first two occupancies at exit are `(C,1)`.

| Information | Exact chronological values |
|---|---|
| First gate branches | R F R F F |
| First outgoing flux | `(-1,1,-C-1,1,1)` |
| Second outgoing flux | `(0,-C,0,0,1)` |
| Third-cell demands | C at tick 1; zero at tick 3 |

**Proof.** The first reset leaves `(2,0,A(w))`. The following forward
step lets the second cell pull C, and the next first-gate reset pulls
C+1. The first occupancy is now C+2, so the last two steps are forward
and implement two injections into the suffix `(0,0,A^2(v))`. Tracing the
second gate gives the flux and demands in the table.

The particularly useful entrance prefix `(1,1,1,1)` has C=2 independently
of the remaining suffix.

### FFRFR family

Entrance suffix `(3,b,0,z)`, where b is zero or one. Write

\[
J^2(b,0,z)=(1,v),\qquad C=2+(A(v))_0,
\qquad r=J(0,A(v)).
\]

Then

\[
\boxed{A^5(3,b,0,z)=(C,0,A(r_1,r_2,\ldots)).}
\tag{8}
\]

The first two exit occupancies are `(C,0)`.

| Information | Exact chronological values |
|---|---|
| First gate branches | F F R F R |
| First outgoing flux | `(1,1,-1,1,1-C)` |
| Second outgoing flux | `(b,1,0,2-C,0)` |
| Third-cell demands | zero at tick 0 if b=0; C-2 at tick 3 |

**Proof.** The first two forward steps apply J twice to `(b,0,z)`;
its first coordinate becomes one under the stated guard. The next reset
therefore loads first occupancy two. One forward step and one reset
remain. The last reset payload is `1+(A(v))_0`, giving C and (8).
The second-gate trace gives the table.

These identities hold for arbitrary nonnegative remaining suffixes.
`five_zero_window` verifies their complete endpoints, not just the first
coordinate, and records the second outgoing flux and later demands.

### Actual canonical checks, including previously difficult widths

The dedicated audit stores only a current physical state and pending
window times; it still enumerates the canonical sweeps. It found:

| Width | Canonical period | FFRFR windows | RFRFF windows | Other windows |
|---:|---:|---:|---:|---:|
| 31 | 115318 | 3444 | 3444 | 0 |
| 35 | 201661 | 6020 | 6020 | 0 |
| 50 | 439822 | 13104 | 13104 | 0 |

Every FFRFR entrance in these cases begins `(3,1,0,0)`; every RFRFF
entrance begins `(1,1,1,1)`. Consequently the guarded identities apply
at every audited window. At width six the actual pattern is RFRFR, a
small terminal-boundary exception that is explicitly retained.

### Uniform canonical justification, independently of the samples

The [eight-zero return theorem](prefix-return-induction.md) proves that
`(H,0^8,z)`, H>=9, returns to that same section after eight Q steps, for
every nonnegative suffix including a terminal boundary. Its intermediate
section heads are 2,4,2,6,2,4,2. Hence only the initial height H and the
height-six phase have active fifth-cell unit runs.

The window entrance is the last state before the corresponding Q return.
For section coordinates `(u,c,z)` it is exactly

\[
\bigl(1,c+1,J^u(0,A(z))\bigr).
\]

Applying the theorem's sound interval operations to section phases zero
and four gives respectively the physical prefix enclosures

```
(1,1,1,1,1,1,1,1,1+)
(1,1,1,1,3,1,0,0,1+).
```

The fifth-cell entrances therefore satisfy the guards of (7) and (8)
for **every canonical width L>=9 and every block of its orbit**. The
RFRFF window always has C=2. `canonical_window_certificate` checks this
finite deduction using the existing interval proof; the audit table is
additional independent evidence. Widths six through eight are handled
by the stated finite boundary checks.

## 6. Failed shortcuts and the remaining closure question

1. **Shift the successful open carry model back to physical memory.**
   Its eventual affine-state theorem does not survive: under constant zero
   drive, the physical width-three root is a nonconstant five-cycle. An
   eventually affine periodic state would have zero slope and become fixed.
   Thus the open processor theorem is not a theorem about closed sweeps.
2. **Use flux values without reset demands.** A zero-flux reset still
   requires a zero right occupancy. The tests exhibit a literal incorrect
   physical successor if that demand is dropped.
3. **Treat the arbitrary third-column binary choices as canonical freedom.**
   The canonical sparse section forces the split branch. The general
   relation has more solutions than the root problem; those solutions
   cannot be used as a canonical complexity lower bound.
4. **Declare every supplied compressed word physically realizable.**
   Terminal conditions (3) and (5), parity conditions, and all later
   payload demands must still be checked. For example a height word can
   satisfy (6) while failing terminal closure (5).

The unresolved operation is constructing the actual next-level history
and controlling its size as width grows. The present calculus provides
exact arithmetic pieces for that operation: weighted reset intervals,
chronological demands, and the fixed five-sweep relations. It does not
replace the remaining suffix by a freely chosen input.

## 7. Verification and reproduction

All **66 focused tests pass**. They include exhaustive first-two-cell
relations, randomized complete gate-chain checks of the third and fourth
columns, huge nested repeat lengths, both terminal closures, primitive
width-five root checks, the zero-demand failure, and full-suffix checks
of both five-window identities on arbitrary nonnegative tails. The
universal window certificate is also checked at 200 arbitrary suffixes,
including empty suffixes and heads as large as 10^30.

```sh
.venv/bin/python -m pytest -q test_reset_history_blocks.py
.venv/bin/python reset_history_blocks.py > results/reset-history-audit.json
```

All formula claims have gate-level proofs above. The canonical audits are
clearly separated from those proofs and are not presented as fast counters.
