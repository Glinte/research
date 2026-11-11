# The known root restrictions do not restore terminal observability

**Exact result.** Adding the joint root colors chi=eta=0 to erodibility
does not make the infinite terminal-bit history a sufficient state
description. Distinct cycles already have identical histories at width
fourteen. Ambiguities also occur in the invariant domain swept out by
the certified sixteen-zero return section. At width 27, an erodible
cycle through that section has state period 468 but terminal period 234.

This closes the root-color escape left by the preceding
[width-twelve counterexamples](terminal-observation.md). It does not
prove nonobservability of a canonical root cycle: the known colors and
return sections are invariant supersets of that cycle.

## 1. Same colors, same core, same observations, different endpoints

The following width-fourteen states both have chi=eta=c=0:

    x = (5,0,0,0,0,1,2,1,0,1,1,1,2,0),
    y = (2,0,3,0,0,3,0,1,0,1,1,1,2,0).

Their ordinary cycles are disjoint and each has primitive period 40.
Including time zero, both infinite terminal histories are

    (0^21 1^6 0^7 1^6) repeated forever.

Both first deletions therefore occur at time 21. The endpoints after
deleting the terminal one are respectively

    (4,0,0,0,1,1,3,0,0,1,1,1,1),
    (2,0,2,0,3,0,0,1,1,1,1,1,1).

Their full erasure times are 67 and 69. Hence width, both known colors,
zero erasure core, and the entire future terminal history together do
not determine the state, its first-deletion endpoint, or its erasure
time. This is an information obstruction regardless of decoder size,
training method, or available observation horizon.

The certificate replays the complete 40-state cycles, verifies primitive
closure and disjointness, and independently empties both states under G.
The equality of infinite histories follows from those closed cycles,
not from extrapolating a finite unfinished trace.

## 2. Ambiguity inside the sixteen-zero return domain

Use the established physical decoder D_16 and return map

    F = P^31 A^435 E,     duration = input head + 466.

Let I_16 be the union of all physical states between successive visits
to this certified section. It is A-invariant and contains the physical
canonical root cycle. The audit restricts further to c=0.

At residual width nine, set

    u = (2,0,1,2,1,1,1,1,0),
    v = (2,0,6,0,1,0,0,0,0).

Their physical decodings lie on distinct erodible cycles of period 939.
The phases

    A^907 D_16(u),     A^441 D_16(v)

have identical infinite terminal histories. Their next deletions occur
at the same time 524, but their endpoints and complete erasure times
differ. The complete bit word, aligned states, and independently replayed
cycles are retained in the [audit artifact](results/root-terminal-observation.json).

Thus membership in the larger invariant suspension I_16, together with
erodibility, still does not suffice for a terminal-only endpoint model.

There is an essential phase qualification: the two displayed aligned
states are not simultaneously on the original sixteen-zero section.
An alias of rotated cycle words is not automatically an alias of inputs
promised to be exactly at the section. The implementation checks those
two properties separately.

## 3. A terminal period can be too short even from a section input

At residual width eleven take

    w = (2,3,0,1,0,1,3,0,1,0,0).

The literal family evaluator verifies F(w)=w, with physical duration
468. Its decoded physical state is

    z = D_16(w) = (18, 0^16, 3,0,1,0,3,0,0,1,1,0).

The ordinary trajectory first returns to z after 468 sweeps. Its terminal
history, starting at z itself, has primitive block

    0^86 11 0^146,

of length 234. After 234 sweeps the state is different; after 468 it
returns. The first deletion occurs at time 86, and erasure empties z in
468 sweeps. In particular z has both root colors zero and erasure core
zero, and it starts exactly on the certified sixteen-zero section.

Therefore identifying the primitive observed terminal period with the
physical state period fails even under all those promises. The state
after 234 sweeps is not on the original section, so this does not claim
two simultaneously section-aligned inputs with the same history.

A second disjoint period-468 cycle has the same primitive terminal word.
Combining this cycle ambiguity with the hidden half-period gives four
erodible states per observation phase in this finite class. The audit
does not find two different full periods for the same infinite history
and width. A more elaborate scalar period decoder is not excluded by
these examples; the endpoint/state decoder and observed-period shortcut
are the interfaces actually refuted.

## 4. Exact finite audits and classification

The [implementation](root_terminal_observation.py) uses two different
finite constructions.

For the joint-color domain K_n, generate the two proved tower columns
over every lower state a in C_(n-3). Their physical bases are

    (a_0+3,0,0,0,a_tail), with a_0+3 phases,
    (2,0,a_0+1,0,a_tail), with two phases.

This produces exactly `C_(n-2)+4 C_(n-3)` distinct states. Tests compare
it with an independent first-four-coordinate color filter.

Erasure classification is bottom-up without tracing G from every state.
A cycle with no terminal one is shielded. If a cycle contains y||1,
then A-invariance and the append-one theorem give `c(cycle)=c(y)`.
For n>=5, y remains in the lower joint-color domain, since deleting its
last coordinate does not alter its first four coordinates. At n=4 all
lower width-three states are erodible. Consequently the lower erodible
set classifies every higher cycle exactly. The audit checks that all
terminal deletions on each cycle give consistent labels.

For I_16, construct the complete finite F permutation on C_m, charge
the A/P power tables and exchanges, and enumerate its cycles. The
physical duration is the sum of head+466 around a return cycle. For
every retained erodible cycle, replay that many ordinary sweeps, check
that no earlier physical return occurs, and check every section state
against D_16. Erasure classification and inverse decoding have separate
work ledgers.

For each actual physical cycle, compute the primitive terminal word
and its least cyclic rotation. If that word has length q and the state
cycle has length p, it contributes p/q states to every observation phase.
Equal rotated primitive words from different cycles contribute to the
same classes. Section states are compared with their exact phase modulo
q, not merely by the rotated word.

Selected results are:

| Domain | Physical width | Erodible physical states | Ambiguous infinite-history classes | Largest class |
| --- | ---: | ---: | ---: | ---: |
| Joint root colors | 14 | 156,145 | 102 | 3 |
| Joint root colors | 15 | 510,110 | 102 | 3 |
| Sixteen-zero suspension | 25 | 1,872,088 | 939 | 2 |
| Sixteen-zero suspension | 26 | 6,613,294 | 939 | 2 |
| Sixteen-zero suspension | 27 | 23,254,389 | 234 | 4 |

There are no aliases between simultaneously aligned sixteen-zero section
inputs through residual width eleven, and no aliases involving a
canonical root cycle in either audited range. Both are finite negative
findings, not all-width theorems.

The return-domain audit replays 32,529,293 physical sweeps across residual
widths one through eleven, plus 4,892,897 erasure-classifier sweeps and
the separately charged table/decoder work. This is explicit enumeration,
not a faster counter or an asymptotic size estimate.

Tests independently compare the word algorithms with brute force,
the tower generator with color filtering, and the small-domain cycle
catalogue with the previous terminal partition. They directly check
every saved counterexample using the separate tuple-based sweep,
including erodibility, colors, first-deletion endpoints, and periods.

```sh
python root_terminal_observation.py results/root-terminal-observation.json
python -m unittest test_root_terminal_observation test_terminal_observation test_canonical_tower_restriction
```

## 5. Consequence for the next counting attempt

The combined known colors, erodibility, and membership in the sixteen-zero
suspension do not justify dropping the state from an event model.
A successful rule needs additional state information or a stronger
restriction on the actual jobs it evaluates. The canonical-only and
simultaneously section-aligned cases remain distinct open possibilities;
they must be proved sufficient for the counter's auxiliary calls.
The subsequent [actual-job audit](lazy-deletion-counting.md#5-canonical-origin-does-not-imply-a-canonical-auxiliary-cycle)
finds that two dominant jobs are not on the root cycles at their own
widths, despite originating in a canonical parent count. A same-width
canonical-only rule would not cover those jobs.
No subexponential pulse-counting algorithm or general computational
lower bound follows from these interface counterexamples.
