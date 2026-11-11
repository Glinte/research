# Terminal history loses information even on erodible states

**Exact counterexamples.** At width twelve, two different erodible
cycles have the same infinite terminal-bit history. Another erodible
cycle has state period 146 but terminal-bit period 73. Consequently,
complete terminal observations do not determine an erodible state or
its first-deletion endpoint, and their primitive period need not be the
full state period.

This matters when learning or compressing deletion events: observing the
rightmost cell is sufficient to identify the next event time, but does
not make the endpoint state redundant. The examples below have the same
known colors chi=0, eta=1, as well as erasure core zero.

They are **outside** the joint canonical root colors chi=eta=0. No
canonical-only nonobservability result follows. The finite scan through
width thirteen finds no ambiguity inside that stronger restriction;
this is not an all-width injectivity theorem.

The subsequent [root-restriction audit](root-terminal-observation.md)
finds erodible aliases with chi=eta=0 at width fourteen and inside the
sixteen-zero invariant suspension at width 25. At width 27 an erodible
input starting exactly on that section has state period 468 and terminal
period 234. The earlier finite negative finding therefore does not extend
to all widths. Canonical-cycle observability and simultaneous section
alignment remain separate questions, not settled by those examples.

## 1. A factor that does preserve the whole observation

For any Catalan state x, let c(x) be its eventual erasure width and put

    r(x) = x with its first c(x) coordinates removed.

The [erasure-core theorem](eroding-prefix-invariant.md) identifies those
first c(x) coordinates as the longest shielded balanced prefix u. Write
x=u||v. Because u always ends in zero after a sweep, its boundary with
v is inert, and

    A^t(x) = A^t(u) || A^t(v),
    r(Ax) = A(r(x)).                                        (1)

Also v is erodible. Otherwise it would have a nonempty shielded balanced
prefix w, and u||w would be a longer shielded prefix of x. This
contradicts maximality of c(x). If v is empty, the terminal history of
x is identically zero; otherwise it is exactly the history of v.

Thus r is an exact dynamical factor preserving terminal observations.
The tempting converse, that those observations recover r(x), holds in
the finite scan through width eleven but **fails at width twelve**.

## 2. Identical infinite histories, different deletion endpoints

Take

    x = (3,0,0,3,0,0,1,2,0,2,0,1),
    y = (2,0,2,2,0,0,1,2,0,2,0,1).

The independently replayed ordinary cycles are disjoint and each has
primitive period 53. Starting at the displayed states, both terminal-bit
histories, including time zero, are

    (1 0^51 1) repeated forever.

Both next deletions occur at positive time 52, but their endpoints after
deleting the final one are respectively

    (1,2,0,1,2,0,2,0,1,1,1),
    (1,1,3,0,1,0,2,0,1,1,1).

Literal erasure empties x in 74 sweeps and y in 71 sweeps. Thus both
have core zero, but even their complete erasure times differ despite
identical infinite ordinary terminal observations. Both also have chi=0
and eta=1. Width, those known colors, core width, and the entire terminal
history therefore cannot together decode the first-deletion endpoint.

The infinite claim has a finite certificate: replay all 53 states of
each cycle, check primitive closure and disjointness, and compare every
terminal bit. It does not extrapolate from a long unfinished trace.

These two examples have the same full period. They do not prove that
the numerical period is not some more complicated function of the whole
terminal history and width.

## 3. The terminal period can hide a state phase

For

    z = (1,1,2,1,1,0,1,2,1,1,1,0),

the exact primitive state period is 146. Its terminal word has primitive
period 73, with one primitive block

    010101 0^67.

After 73 sweeps the state is

    (3,0,0,1,2,0,2,1,1,1,1,0),

which differs from z but has the same infinite future terminal history.
The ordinary trajectory closes for the first time only after 146 sweeps.
Erasure empties z in 20 sweeps, and its colors are again chi=0, eta=1.

An estimator that identifies the primitive terminal period with the full
state period therefore fails even on a completely erodible cycle. This
does not establish arbitrary multiplicative loss, nor a failure on the
canonical root cycle.

## 4. Exact finite-domain discovery and the remaining restriction

The [partition audit](terminal_observation.py) starts by labeling each
state with its terminal bit at time zero. If labels describe the first
T bits, the pair `(label(x), label(A^T x))` describes the first 2T bits.
Once refinement stops increasing the number of classes, equality of
labels also implies equality of the next T-bit block. Induction extends
this through every future block. The stabilized partition is therefore
equality of **infinite** histories on the enumerated finite domain.

The audit covers all 1,033,411 nonempty Catalan states through width
thirteen, with state construction, successor sweeps, refinement tables,
and erasure-classifier work separately reported. It finds:

| Width | Erodible states | Classes containing multiple erodible states | Erodible states in those classes |
| --- | ---: | ---: | ---: |
| 11 | 15,087 | 0 | 0 |
| 12 | 46,082 | 126 | 252 |
| 13 | 149,018 | 53 | 106 |

Here erodible means c=0, not merely a finite first deletion.
Every ambiguous erodible class found at widths twelve
and thirteen lies outside the joint root-color restriction. The absence
of a collision inside that restriction is finite evidence only.

The scan also rejects using a state's erasure time as its necessary
terminal-observation horizon. At width twelve, the saved erodible state

    (1,1,3,0,0,2,1,0,1,2,1,0)

empties under G in 19 sweeps, yet its ordinary terminal history agrees
with another erodible state's history for 701 initial bits. They first
differ at index 701. A 702-bit prefix is needed to separate this pair.
This is a finite counterexample to the proposed horizon bound, not an
asymptotic lower bound on distinguishing windows.

[Saved certificates](results/terminal-observation.json) include both
complete-cycle counterexamples and the explicit long-agreement pairs.
Tests compare the partition with literal paired-cycle traversal on every
pair through width five, check the factor (1) through width nine, and
independently replay the saved event, period, erasure, and window claims.

```sh
python terminal_observation.py results/terminal-observation.json
python -m unittest test_terminal_observation test_eroding_prefix
```

This scan is exponential state enumeration, not a counter. The useful
decision is to retain additional state information in a general erodible
event model. A smaller interface still needs a proved restriction on
the canonical-derived jobs or a new sufficient state summary. Neither
the observability scan nor the general
[first-deletion compilation obstruction](first-deletion-obstruction.md)
settles those jobs or supplies a subexponential pulse counter.
