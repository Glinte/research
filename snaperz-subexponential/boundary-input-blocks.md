# Prescribed boundary inputs: a faithful guarded family and an open variant

**Result:** exact arithmetic response formulas for a growing-width physical
block under a class of ordered external drives, including long zero/burst
patterns. Their branch condition composes through a two-number prefix
summary. A second, explicitly different open carry model admits a full
compressed output stream and exact spatial composition for any repeated
run-length motif. **Neither closes the canonical system's feedback or
improves its period count.**

This is relaxation 3 of the parallel investigation. Width is unrestricted;
the result does not depend on holding twelve cells fixed. The relaxation
is external driving, and the surviving physical formula requires a proved
condition preventing the first gate's reset branch.

Implementation: [boundary_input_blocks.py](boundary_input_blocks.py).
Reproducible examples: [results/boundary-input-audit.json](results/boundary-input-audit.json).

## 1. Faithful physical semantics

Keep the original sweep A on a nonnegative k-cell state. At each tick,
inject a prescribed nonnegative amount c at the first cell:

\[
B_c(x)=A_k(x+c e_0).
\]

There is no change to a gate or to the assignment of physical cells across
ticks. This finite block includes no outgoing gate to another block.
Consequently its endpoint is meaningful, but an observation of its last
coordinate must not be advertised as an arbitrary neighboring block's
output interface.

The unrestricted version is not automatically easier than the original
problem: the zero input word gives B_0^N=A_k^N. We therefore need a
specified tractable input/entrance class.

## 2. The cumulative-surplus guard

Write x=(a,z), k>=2, and let c_1,...,c_N be the drive. Suppose

\[
\boxed{a+\sum_{s=1}^t(c_s-1)\ge1
       \quad\text{for every }1\le t\le N.}
\tag{G}
\]

Then the complete response is

\[
\boxed{B_{c_N}\cdots B_{c_1}(a,z)
=\left(a+\sum_{s=1}^N c_s-N,\ J_{k-1}^{N}(z)\right),}
\tag{1}
\]

where J_l(z)=A_l(z+e_0). This includes the entire suffix state, not just
mass or an unordered event count. Replacing N by any t gives random access.

**Proof.** Just before the first gate at tick t, its left value is
a+sum_(s<=t)c_s-(t-1). Condition (G) says this is at least two. The
gate therefore subtracts one from the left cell and injects exactly one
unit into the suffix. The remaining gates implement J on that suffix.
Induction proves both the coordinate formula and the guard implication.

The previously proved injection identity is

\[
J_l^N(z)=J_l^h(z)+(N-h)e_{l-1},\qquad h=\min(N,l-1).
\]

For completeness, once the first l-1 coordinates are positive, an injected
unit passes through them while leaving them fixed. If the first coordinate
is zero, one J makes it positive; thereafter J acts on the suffix. Induction
on l gives the l-1 bound. Thus (1) takes O(k^2) gate operations plus arithmetic
on the input summary, independently of N except for integer bit lengths.

### A genuinely ordered, composable input summary

For a nonempty word W define

\[
D(W)=\sum_{c\in W}(c-1),\qquad
\mu(W)=\min_{1\le t\le |W|}\sum_{s=1}^t(c_s-1).
\]

For concatenation and positive repetitions,

\[
\begin{aligned}
D(UV)&=D(U)+D(V),\\
\mu(UV)&=\min\{\mu(U),D(U)+\mu(V)\},\\
D(W^q)&=qD(W),\\
\mu(W^q)&=\mu(W)+\min\{0,(q-1)D(W)\}.
\end{aligned}
\tag{2}
\]

The guard is exactly a+mu(W)>=1. Equation (2) checks every internal phase
of a repeated word without enumerating them. It also supports arbitrarily
nested concatenations and powers mathematically. The implementation uses
run-length motifs, explicit transient motifs, and one outer repeat.

For a run c^b, its drift is b(c-1), and its minimum is c-1 if c>=1,
or -b if c=0. The summary is therefore arithmetic even when both a run
length and the number of motif repetitions have hundreds of digits.

The order information is essential. For instance (0,2) and (2,0) both
have D=0, but their minima are -1 and 0. From a=1, only (2,0) satisfies
the guard. Replacing the summary by final input mass would accept an
incorrect branch sequence. This is consistent with, and does not bypass,
the [round-41 scheduling obstruction](round41.md).

### Infinite zero/burst family, with arbitrary width

For every k>=2, b>=1, and q>=1, let

\[
W=(0^b2^b)^q,\quad N=2bq,\quad x=(b+1,0^{k-1}).
\]

Here D=0 and mu=-b. The first coordinate remains at least one, even during
every zero run, and returns to b+1 at every motif boundary. If N>=k-2,

\[
\boxed{B_W(x)=(b+1,1^{k-2},N-k+2).}
\tag{3}
\]

The suffix identity gives the shorter-time cases as well. Formula (1)
also handles arbitrary initial suffixes, unbalanced motifs with sufficient
initial reservoir, and temporally concatenated motifs whose guards remain
valid. It is not limited to the particular all-zero suffix in (3).

For a positive-drift motif only its first period can give the worst guard;
for a negative-drift motif the worst occurs in its last period. No
assumption of zero drift is used in the implementation.

### What spatial composition is actually available

In the guarded regime the first cell has the exact downstream schedule
1^N. Thus it composes with the physical suffix response J^N, with no phase
enumeration. Additional leading cells can be separated whenever their
own forward guards are proved. Temporal composition is exact by (2) and
J^(m+n)=J^m J^n.

This does not yet provide an interface closed under arbitrary physical
feedback. When the first gate takes its reset branch, it pulls the current
first suffix value to the left and clears that suffix value. The reservoir
formula then stops applying, and the suffix is no longer driven by 1^N.

For the canonical root and no external injections, condition (G) holds
only through N=k-1 and fails at N=k. That is precisely where the first
reset must be handled. Consequently (1) compresses a controlled branch
regime; it does not remove the canonical return difficulty.

## 3. Positive drive without an entrance guard

There is a related faithful variant for any c_t>=1 and any initial
nonnegative x. After h=min(N,k-1) ticks, the first k-1 coordinates are
positive. Let y=B_(c_h)...B_(c_1)(x). For k>=2,

\[
\boxed{B_{c_N}\cdots B_{c_1}(x)
=y+\left(\sum_{t=h+1}^N(c_t-1)\right)e_0
 +(N-h)e_{k-1}.}
\tag{4}
\]

To prove the saturation bound, if the first coordinate is already positive,
every positive injection makes the first gate send one unit right and
retain a positive value. If it is zero, one positive injection makes it
positive; induction on the suffix gives the bound. Once all these cells
are positive, a unit moves all the way to the last cell each sweep, with
the injection surplus retained at the first cell.

Only h literal sweeps are needed. The remaining input sum is obtained
arithmetically from the compressed word. This supplies endpoint and
random-access state formulas. It still relies on sustained external input;
it does not assert mass preservation or a canonical period formula.

## 4. Secondary variant: an open carry processor chain

This model changes the memory wiring, so keep it separate from (1)-(4).
A processor has persistent state b, receives a carry a, retains the left
output of G(a,b), and emits the right output:

| Input a | New persistent state | Emitted carry |
|---|---:|---:|
| 0 | 0 | b |
| 1 | b+1 | 0 |
| >=2 | a-1 | b+1 |

At one tick the carry passes through k processors in order, and the last
carry is the emitted symbol. Zero symbols consume a tick and are retained
in the representation. The chain is nonabelian: from b=0, inputs 1,2
leave state 1 and emit 0,2, whereas inputs 2,1 leave state 2 and emit 1,0.

### Periodic-stream theorem

For an arbitrary nonempty input word U repeated N times, any k-processor
initial state has, after at most k input periods:

1. A fixed emitted word of length |U| each subsequent period.
2. A retained state affine in the number of subsequent periods.

**Proof.** The state update of one processor over U is either
b -> b+|U| if U is all ones, or a reset to a constant if U contains
a non-one. In the reset case the constant is determined by the last
non-one and the trailing run of ones. After the first period both its
state at period boundaries and its output word are fixed. In the all-one
case its state grows linearly and its output is immediately all zeros.
Thus one processor adds at most one transient period to an eventually
periodic input. Induct along the chain. Once the input at a processor is
periodic, its boundary state either resets each period or gains exactly
|U|; this also proves the vector's affine formula.

For a constant input letter the same proof has |U|=1: at most k transient
symbols are followed by a constant tail. This handles each long run of U
arithmetically. If U has r runs, one output period has at most r(k+1)
runs. The complete U^N response stores at most (k+1)^2 r runs and costs
O(r k^3) gate operations, plus integer arithmetic. Both inner run lengths
and the outer repetition count remain compressed.

### Actual feed-forward composition

The output is a sequence of at most k explicit compressed periods followed
by a repeated compressed period. It can be fed directly into a second
chain. The second chain adds at most its width in transient periods.
Endpoint, zero symbols, event times, arbitrary output-symbol access, and
weighted prefix sums are preserved. Direct evaluation of a combined chain
agrees with evaluation of its two pieces. This is full feed-forward
composition for this open model, not a claim of physical feedback closure.

### Exact relationship and mismatch with canonical sweeps

For a physical state (a,b_1,...,b_k), one tick of this carry chain has
retained outputs (s_0,...,s_(k-1)) and outgoing c, and

\[
A_{k+1}(a,b_1,...,b_k)=(s_0,...,s_{k-1},c).
\]

But a second physical sweep needs incoming s_0 and processor memory
(s_1,...,s_(k-1),c). The open model instead retained (s_0,...,s_(k-1)).
The required spatial shift is not included in its theorem.

For example the first sweep 300 -> 210 agrees exactly. Retaining the open
memory (2,1) and feeding the next physical first value 2 produces 122.
The physical second sweep produces 111. Even prescribing the correct
first-coordinate stream does not repair the different memory wiring.

Thus the polynomial theorem cannot be applied to the canonical system.
Its insight is narrower: ordered reset/add processors have compact timed
responses; their nonabelian nature alone is not the obstruction. The
spatial memory shift reintroduces the missing interaction.

## 5. Experiments, verification, and limits

The saved audit uses 10^30-scale inner and outer repeats. Examples include:

| Model | Width | Input duration | Stored output runs | Gate operations |
|---|---:|---:|---:|---:|
| Open carry, (1,2) repeats | 12 | about 2*10^30 | 20 | 312 |
| Open carry, three long runs per motif | 12 | about 2*10^60 | 21 | 4212 |
| Open carry, three long runs per motif | 64 | about 3*10^60 | 140 | 811200 |

The audit checks direct versus two-block composition and exact mass
accounting sum(initial)+sum(input)=sum(final)+sum(output). Physical driven
examples at width 64 cover about 2*10^60 sweeps, with at most 63 explicit
sweeps in the positive variant or 62 suffix injections in the guarded one.
These are driven response calculations, not periodic canonical orbits.

All **49 tests pass**. They include independent physical sweep comparisons,
exhaustive constant-run responses through five processors, random repeated
motifs, period stabilization, nested enormous repeat lengths, random access
and prefix sums, temporal and spatial composition, branch-guard failure,
both signs of period drift, and the explicit canonical-wiring mismatch.

```sh
.venv/bin/python -m pytest -q test_boundary_input_blocks.py
.venv/bin/python boundary_input_blocks.py > results/boundary-input-audit.json
```

No literature theorem is assumed: all claims above follow from the stated
gate, the proved injection identity, and elementary ordered prefix sums.
The implementation does not fit formulas to a sampled orbit.

**Next substantive target:** incorporate first-gate reset events while
retaining a compact ordered schedule description and prove that this
description stays small when the neighboring block supplies the actual
feedback. The current guard pinpoints exactly which intervals are easy
and which branch must be crossed. Replacing that requirement by a claim
that arbitrary prescribed boundaries are now solved would be incorrect.
