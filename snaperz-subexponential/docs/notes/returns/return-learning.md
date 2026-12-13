# Learning suffix information for canonical returns

The first supervised experiment finds weak transfer to larger widths, not
a new counting rule. This is evidence to change the representation and
learning target; it is not an impossibility result for machine learning.

## Exact data and question

The [literal exporter](../../../head_history_export.cpp) records every visit to the
certified 16-zero section, then applies the known suffix normalization.
This removes the fixed template and gives actual canonical F_(31,435)
states. We induce further on

    U0 = {(a+1,0,z)}, U1 = {(1,x)}.

The target is the physical first-return duration to their union minus the
input F-head. Subtracting the head removes a known affine contribution;
it does not use any future information. The successor and number of F
steps are retained for exact validation and feature-closure diagnostics.

Widths 18--72 were replayed with a 30,000,000-physical-sweep cap per width:
482,596,513 physical sweeps in total. There are 125,900 labeled induced
returns from 43 complete laps. Twelve widths were capped and excluded
from this first experiment: 49,53,55,57,59,61,63,65,66,67,70,71. This
selection favors shorter periods and is explicitly part of the limitation.

The predetermined split is whole widths:

| Split | Widths | Returns |
| --- | --- | ---: |
| Training | 18--48 | 30,601 |
| Validation | 49--56 | 32,916 |
| Test | 57--64 | 41,441 |
| Further extrapolation | 65--72 | 20,942 |

Training assigns equal total weight to each width. Validation selects tree
depth and the best model; no test result is used for that choice. Features
include prefixes of 4, 8, or 16 coordinates, contact positions, prefix
masses, zero runs, degree counts, height statistics, moments, and residues.
All are computed from the input alone. Models are decision trees and
64-tree random forests; the [audit](../../../return_learning_audit.py) fixes their
parameters and records package versions, the dataset digest, and every
width's score.

## Exact-duration result

Accuracy below averages each width equally, rather than letting one long
lap dominate. The baseline always predicts a single F step, whose duration
is input head plus 466.

| Predictor | Validation | Test | Further extrapolation |
| --- | ---: | ---: | ---: |
| Single-step baseline | 46.96% | 44.69% | 45.25% |
| Selected prefix-8 forest | 47.35% | 44.83% | 45.59% |
| Prefix-8 plus summaries, forest | 47.23% | 44.80% | 45.30% |

The gain is too small to motivate a duration conjecture. Only about 1.2%
of test labels were absent from training, so the result cannot be explained
simply by a classifier's inability to emit unseen durations. Importance
scores often emphasize width or quantities that grow with it. They do
not establish which variables are mathematically sufficient.

## Closure check and a useful counterexample

The summary features produce 125,807 distinct vectors for 125,900 samples:
they almost name individual observations, rather than compressing them.
Even this large feature collection has an exact same-width collision.
At physical width 41 and physical times 68,937 and 322,084, the F-states are

    (3,0,0,2,1,2,0,1,5,0,4,0,0,0,0,1,0,0,1,2,0,1,1,0,1)
    (3,0,0,2,1,2,0,1,5,0,4,0,0,0,0,1,0,0,1,1,2,0,1,0,1).

Their complete prefix-8-plus-summary features coincide, but their next
union-return durations are 469 and 2,810 (one and six F steps). The change
is the local triple `(2,0,1)` to `(1,2,0)`. It preserves the degree multiset
and first moment; the latter triple is also one ordinary three-cell sweep
of the former. Local ordering/phase is a concrete candidate for additional
features. It remains to test whether such features transfer across widths.

There are also 75 feature vectors with different successor feature vectors,
so the proposed summaries do not define a closed state description. These
are finite counterexamples to these exact features, not a general lower
bound. Python independently checks 173 sampled/witness returns against the
family evaluator, and replays the width-41 witness from the physical root.

## Diagnostic: prediction within versus across widths

A separate, explicitly post hoc [diagnostic](../../../return_learning_diagnostic.py)
uses all available coordinates and summaries, and predicts only whether
the return takes one F step. An Extra Trees classifier gives:

| Split | Accuracy | Majority baseline | ROC AUC |
| --- | ---: | ---: | ---: |
| Random rows sharing widths/orbits | 67.39% | 50.42% | 0.751 |
| Widths <=48 to widths >=57 | 56.67% | 55.50% | 0.599 |

The random-row result is deliberately not evidence of an all-width rule.
It shows some learnable finite signal, with substantially weaker transfer.
Fixed absolute coordinates and unnormalized statistics are plausible
contributors: larger-width coordinates may never occur in training.
This motivated the relative-position experiment below, evaluated at new
widths not used to choose that representation.

## Follow-up: relative positions and ordered motifs

The [follow-up](../../../return_relative_learning.py) compares the absolute-coordinate
model with 137 relative-position features and a 473-feature extension
including frequencies of ordered words of lengths two, three, and four.
Symbols are grouped as 0, 1, 2, and at least 3 for those word counts. The
relative features read both ends, all 16 spatial bins, and normalized
Catalan height profiles. They inspect the entire input even beyond the
maximum training width. No future sweeps are used to form features.

Training remains at widths 18--48; the binary model gives equal weight to
each return, matching the preceding binary diagnostic. Mean per-width ROC
AUC on validation widths 49--56 selects the representation before any
model is scored at fresh widths 73--80. All use the same 96-tree Extra
Trees configuration. The absolute model is selected.

The new dataset replays 5,000,000 physical sweeps at each of those eight
widths. All eight laps are capped, yielding 40,799 *completed observed*
excursions. An unfinished final excursion is omitted, and no capped lap
is wrapped artificially to its root. These are early orbit segments,
not complete-cycle samples.

| Representation | Validation mean-width AUC | Fresh accuracy | Fresh mean-width AUC |
| --- | ---: | ---: | ---: |
| Absolute coordinates and summaries | 0.5665 | 57.52% | 0.5991 |
| Relative positions and profiles | 0.5271 | 52.51% | 0.5472 |
| Relative positions plus ordered motifs | 0.5497 | 53.07% | 0.5510 |

The fresh majority-class baseline is 50.72%. Relative positioning and
motif counts do not improve transfer in this experiment. All three models
fit the training data almost perfectly, so fitting ability alone is a
poor reason to increase model capacity. These measurements say nothing
about the impossibility of another architecture or representation.

First-contact features have high training impurity importance in each
model, but this is not a sufficient statistic or a causal conclusion. In
the already independently verified width-23 example, both mode-one inputs
have exactly the same first prime Catalan factor `(1)`, yet their return
durations are 935 and 467. Thus even retaining the complete first factor
does not close this return map. The earlier contact and autonomous-prefix
results also do not supply a canonical counting decomposition.

The [full follow-up results](../../../results/return-relative-learning.json) include
all width scores, digests, parameters, and validation costs. Python checks
32 fresh excursions independently against the arithmetic family evaluator
(77 F steps and 2,174,357 local gates). Feature schemas and motif frequency
normalization are checked on all 1,250 section states through dimension 8.

These results motivated the subsequent
[exact transformation search](return-program-search.md), with an explicit
full-state evaluator and construction-cost score.
The present results do not justify promoting a learned duration predictor
into an exact counting component. Known 2/3/4/8/16-coordinate reductions
provide positive controls for a program-search experiment; a new rule must
also improve composition or dimension reduction beyond those controls.

## Proposed next experiment: mechanistic intuition

**Status: executed; results below.** The purpose is to obtain a mathematical
hypothesis about a useful return decomposition. Prediction accuracy is a
diagnostic along the way. The existing failures concern particular feature
sets and exact model classes; they do not make approximate learning useless
for discovering structure. No ETH or #ETH assumption is needed.

Start with the existing binary target: whether a canonical excursion takes
one F step or more. Keep the complete ordered input and compare one small
sequence model with the existing Extra Trees baseline. A gated recurrent
model with parameters shared across positions is a concrete first choice:
it can read a variable-length suffix without replacing order by motif
counts or giving each absolute coordinate separate learned parameters.
Its suitability here is a hypothesis, not an established advantage. Train
on input states only; future states, return times, and orbit positions are
labels or audit metadata, never input features.

Freeze the architecture, seed list, training budget, baseline, and split
manifest before evaluating a new test set. Earlier widths 18--80 have
already informed the research and are development data now. Audit other
experiments before designating any additional widths as untouched. Hold
out whole widths, preserve an odd/even breakdown, and report per-width
scores and their equal-weight average. Use mean per-width ROC AUC as the
primary ranking metric and include accuracy against the majority baseline.
Compare models on identical samples and weights; the earlier published
aggregate accuracy is historical context, not a matched new baseline.
Keep incomplete laps explicit and report completed excursions from capped
prefixes separately from complete-cycle observations. A timed-out return
has an unknown label, not a negative one.

The interpretation step is central:

1. Inspect confidently correct examples, confident failures, and matched
   inputs with similar simple summaries but different exact durations.
   The verified width-41 pair above is an existing challenge example, not
   a new test discovery.
2. Make valid changes to the ordered suffix, such as swapping sibling
   subtrees in its plane-tree encoding. Check Catalan and section validity,
   then recompute the exact return. Compare the change in model score with
   the actual change in behavior. Attention or feature importance alone
   does not establish a mechanism. Perturbed states need not belong to the
   canonical orbit; label that distinction and independently check
   reachability before making a canonical claim.
3. Express the resulting pattern as a short predicate or transformation
   rule, with an explicit domain. Search for the smallest counterexample
   by exact enumeration on small domains and replay on larger canonical
   samples. Adapted rules return to development; used tests are retired.

A useful deliverable would be a rule explaining when a whole block of
returns can be skipped, which input-dependent branch to choose, or which
subtree interactions prevent a proposed decomposition. A predictor can
guide where to search even while making errors. An exact fast counter
requires the later proof of the rule's endpoint, elapsed time, and
composition, plus the cost of constructing it. A clock label predicted by
the model cannot satisfy that obligation. Track label generation, training,
candidate search, and evaluation costs separately.

Advance to learned ranking of candidate reduction programs if this pilot
provides interpretable branches. Use the certified 2/3/4/8/16 reductions as
recovery controls and the known padding lifts as negative controls for
claimed speedup. The total-clock theorem means that the candidate language
must permit independently justified clocks, input-dependent control, or a
proved restricted domain. If the pilot yields neither reproducible width
transfer nor a falsifiable mechanism, record that outcome before increasing
capacity. A larger model is not itself a new research hypothesis.

This approach follows the predictor-to-conjecture workflow illustrated by
[Davies et al.](https://doi.org/10.1038/s41586-021-04086-x).
For the later program-ranking stage,
[FunSearch's implementation](https://github.com/google-deepmind/funsearch)
provides a precedent for generated proposals evaluated by executable
checks. Neither source supplies evidence that these methods will discover
a Snaperz counting algorithm; that is the experiment's open question.

## Sequence pilot: ordered inputs did not yield a usable mechanism

The frozen [pilot](../../../return_sequence_learning.py) was committed as `9e712b5`
before the new dataset was generated. It trains three bidirectional GRUs,
each with 10,305 parameters and 12 epochs, on the same 30,601 complete-lap
returns at widths 18--48. Validation at 49--56 selects epochs 5, 6, and 6.
The comparator is the existing 96-tree Extra Trees configuration, fitted
to identical rows with identical uniform per-return weights. No architecture
or checkpoint was selected using the new labels.

Literal simulation at widths 81--88 costs 8,000,000 physical sweeps and
supplies 7,851 completed excursions. Every lap is capped at one million
sweeps, so these are initial trajectory segments, not full-cycle samples.
These widths are held out from this experiment; their aggregate counts
had already appeared elsewhere in the research.

| Predictor | New-segment accuracy | Mean per-width ROC AUC |
| --- | ---: | ---: |
| Global majority baseline | 51.62% | 0.5000 |
| GRU ensemble | 55.67% | 0.5827 |
| Matched tree baseline | 55.78% | 0.5757 |
| Head/mode only, post hoc | 52.31% | 0.5191 |
| Head/mode/first contact, post hoc | 53.94% | 0.5361 |

The GRU seed test AUCs are 0.5821, 0.5833, and 0.5834. The ensemble's
mean per-width accuracy is 55.65%, versus a per-width majority baseline
of 52.79%. Its even/odd mean AUCs are 0.5838/0.5815. The slightly better
ranking score than the tree model is not evidence of an algorithmic gain.
The [post hoc ablation](../../../return_sequence_ablation.py) indicates that the
signal is not fully explained by head, mode, and first contact alone.
It reuses the test data and is not another independent evaluation.

The fixed perturbation protocol produces 91 valid adjacent-sibling swaps,
preferring changes after the first eight reduced coordinates. They preserve
the degree multiset, head, and section mode. Exact one-F-step evaluation
changes the binary return event in 16 pairs. The GRU score moves in the
correct direction for only 6 of those pairs; the tree score does so for 7.
The largest GRU score change among the label-changing pairs is below 0.009.
The perturbed states have not been shown to lie on the canonical orbit.
Thus this diagnostic finds no reliable account of the effects of those
suffix changes. It does not show that all ordered models fail: selected
GRU training accuracies are only about 58--59%, and the budget was limited.

The [full result](../../../results/return-sequence-learning.json) retains every epoch,
seed, width, perturbation, source/data digest, clock ledger, and package
version. Python independently verifies 32 new excursions, including their
endpoints and durations. Eight focused tests check the original label
pipeline, padding and batch-order independence, lossless occupancy input,
and valid subtree swaps exhaustively through Catalan dimension eight.
The run took about 128 seconds after data generation. This is an empirical
negative result for the bounded pilot, not a lower bound on counting or ML.

The user's next suggestions are to seek additional invariants and embed
states in a structure with simpler dynamics. Those provide new targets for
discovery: a verified conserved quantity or composable transformed update
would be more useful than further tuning this event classifier. No new
return rule or subexponential counter has been obtained here.

## Next target: invariants that support conditional arithmetic coordinates

**Invariant pilot executed below; no new invariant or jump law found.**
Prioritize an embedding with cheap
long-time composition; use invariant discovery to identify useful branches
of that embedding. The recent [bit-layout obstruction](../../../bit-layout-rank.md)
rules out universal explicit operator tables in every ordinary bit order,
but does not exclude an input-dependent arithmetic program. An embedding
may need exponentially many distinct latent values while still describing
each value and its update with polynomially many bits. Small state count
is not the objective.

An invariant J satisfies J(Ax)=J(x). On the canonical cycle it is constant,
so canonical samples alone cannot show which conserved information
distinguishes trajectories. A bounded discovery experiment should instead
use complete small-width cycles, with an ordered-input encoder, and seek
low variation within each orbit without collapsing all orbits to one
value. Compare within the same width and known invariant classes, so
width, total mass, and the known colors cannot explain apparent novelty.
Distinct orbits need not receive different values: a useful invariant may
merge many of them. A learned orbit identifier is not yet a useful formula.

Learning conserved quantities from grouped trajectories has a precedent in
[Ha and Jeong's ConservNet](https://arxiv.org/abs/2102.04008). That paper
does not establish applicability to this discrete system. Here the exact
transition gives a stronger falsification test: distill a candidate into
an explicit expression and check J(Ax)=J(x) independently, first over
complete small domains and then on larger valid states. Capped trajectories
cannot establish invariance over a whole orbit. Keep known invariants as
recovery controls and label adapted evaluation sets as development data.

An invariant earns further work only if its level set has a useful
decomposition, a tractable counting description, or a closed transformed
update. Merely attaching another conserved label does not compute a
period. A concrete embedding target is

    E(x)=(J(x),z(x)),       E(Ax)=(J(x),U_J(z(x))),

where U_J admits a proved arithmetic jump or reduction. This is a search
specification, not a claim that action-angle coordinates exist. In
particular, do not impose one nonzero translation increment on all
Catalan states: the [coprime-cycle lemma](../../../modular-invariant-obstruction.md#2-coprime-cycles-at-every-length-at-least-four)
already rules out that universal abelian model. Conditional or nonlinear
updates are essential possibilities. A phase number obtained by enumerating
the orbit, or a modulus supplied as the known period, does not meet the
construction requirement.

For the immediate counting target, a learned proposal should select an
explicit rule for the saved scalar exceptions, including the 293552-step
wait, with ordered state and driver context retained. Candidate programs
may use comparisons, modular operations, and justified exact division;
integer +,-,* alone is already excluded. Require an exact elapsed time
and endpoint (or a proved aggregate replacement), then charge candidate
construction and execution separately. Recovery of short known rules is
a control, not a long-wait improvement. The fixed-prefix/histogram collision
with clocks 293552 and 16 is another mandatory diagnostic on the erodible
domain; its short-clock alternative is not canonical.

The next deliverable should be a falsifiable expression or composable
transformation with measured saved work. A better classifier score, a
visually clustered embedding, or a larger model alone would not supply
that mechanism. These experiments and proof obligations do not use ETH.

## Invariant pilot: complete cycles reject the learned conserved score

The [pilot](../../../invariant_learning.py) and its protocol were frozen in commit
`63f4068` before fitting. This changes the learning objective from return
classification to conserved-quantity discovery. Every input is erodible
with chi=eta=0. Width and known invariant classes therefore cannot supply
the sought distinction between cycles of the same width. Complete cycles,
including transitions back to their starts, are used throughout.

| Split | Widths | Complete cycles | States |
| --- | --- | ---: | ---: |
| Training | 6--10 | 44 | 2,265 |
| Validation | 11 | 44 | 4,748 |
| Test | 12--13 | 287 | 64,029 |

These widths are held out from this fit, not from earlier mathematical
research. Dataset construction enumerates 1,033,403 Catalan states through
width thirteen, then selects the stated domain using the exact erasure
classifier. It charges 177,350 cycle sweeps / 2,055,042 gates, 73,947
erasure-membership sweeps / 849,811 gates, and 71,061 independent inverse
edge checks / 819,933 gates. The extra width-four/five cycles are dataset
controls, not training examples. No cheap membership constructor is claimed.

Three bidirectional GRUs have 2,433 parameters each and train for 300
full-batch epochs with equal weight per width, then per cycle, then per
state in that cycle. The loss discourages within-cycle variation and
collapsed outputs. Specifically, W is the mean within-cycle variance,
B is the variance of cycle means, and V=W+B. The score W/V is zero for
a nonconstant exact invariant; a constant output is rejected rather
than credited with zero error. Computing variation over whole cycles
also rejects slowly changing phase signals that fool an adjacent-step
consistency loss. Six focused tests include those two controls.

Validation selects seed two, epoch 200. Its training W/V ranges from
0.215 to 0.701 across widths, so this bounded fit has not even solved
the training invariant problem. Its new-width scores are:

| Width | Neural W/V | Distilled rule changed edges | Cycles with changing rule |
| --- | ---: | ---: | ---: |
| 12 | 0.50854 | 1,128 / 15,182 | 90 / 96 |
| 13 | 0.58208 | 3,254 / 48,847 | 182 / 191 |

Thus substantial variation remains inside individual cycles. This is a
negative result for the frozen fit, not an architectural or mathematical
impossibility theorem. The loss, every checkpoint score, selected weights,
dataset digest, and principal operation counts are saved in
[the result](../../../results/invariant-learning.json). The 900 optimizer steps
process 2,038,500 training states and 4,273,200 checkpoint-validation
states, with validation counted separately from backpropagation.

### The extracted rule and its exact counterexample

A depth-four tree fitted to the training scalar's median split agrees
with 93.95% of those neural labels. That agreement is not invariant
accuracy. The rule is mostly about the right boundary. Its zero-terminal
branch simplifies to

    x[-1]=0:  predict 1 iff x[-2]<=1
              or (x[-4]>=2 and number_of_ones<=1).

On a terminal one, its other branch tests at least six balanced contacts,
the seventh cell from the right being zero (or absent at width six), and
maximum occupancy at most two. This complete simplified rule is compared
pointwise with the reconstructed original tree on all 71,042 fit/audit
states, not just by aggregate accuracy. It already fails at width six:

    202020 -> 130011,       predicted bits 1 -> 0.

Both states are erodible and have both known root colors zero. The exact
transition is a counterexample to conservation, independent of rounding
in the neural weights. No learned clock is installed in the counter.

The [post hoc diagnostic](../../../results/invariant-learning-diagnostic.json)
also checks all possible scalar thresholds on the saved finite neural
evaluations. The intervals between each cycle's minimum and maximum
overlap into one component at every width 6--13. Consequently no threshold
of these computed scores gives a nonconstant exact invariant on any of
those domains. This is a finite floating-point diagnostic, not a proof
about the real-arithmetic network at every input.

Two suffix baselines chosen after inspecting the tree have test W/V
0.627/0.690 for terminal-zero, and 0.584/0.619 for terminal-zero with
penultimate occupancy at most one. The neural score improves on those
post hoc controls but does not become conserved. They do not fully
explain its signal and are not prespecified competitors. No model was
retuned after these observations; the test widths are now development
data for any follow-up.

### An exact consequence for suffix-based embeddings

The terminal-cell diagnosis motivated a separate
[suffix-factor theorem](../../../suffix-factor-obstruction.md): on all C_n, every
exact autonomous factor determined by the final n-2 occupancies is
constant, with arbitrary nonlinear encoder and update. Its proof uses
explicit Catalan completion pairs and induction, not ML evidence. On
the canonical cycle the same conclusion follows from the consecutive
states R_n and A R_n sharing that suffix. The full-domain argument does
not establish the all-width erodible-only conclusion.

As a finite additional check, the diagnostic builds projected graphs of
the erodible joint-color cycles. At each width 6--13, every suffix length
through n-2 gives a connected graph with a self-loop, hence only a constant
autonomous factor on that finite domain. Retaining n-1 cells is lossless
and preserves all physical cycle components. These finite observations
are not substituted for an all-width restricted-domain proof.

The next construction must still supply a cheap conditional arithmetic
update or exact clock rule. The pilot found no extra conserved quantity,
no long-wait shortcut, and no reason to scale this same model before
introducing a concrete new representation or rule primitive.

```sh
python -m unittest test_invariant_learning test_suffix_factor_obstruction
python invariant_learning.py results/invariant-learning.json
python invariant_learning_diagnostic.py results/invariant-learning-diagnostic.json
```

These commands need the same NumPy, scikit-learn and CPU PyTorch versions
listed below. The diagnostic regenerates and charges its small-domain
dataset separately, reloads the saved selected checkpoint, and reconstructs
the original tree with unchanged settings; it performs no new neural fit.

Reproduce the earlier sequence pilot with Python 3.14.8, CPU PyTorch 2.9.1, NumPy 2.5.4,
and scikit-learn 1.8.0:

```sh
/tmp/snaperz-head-export states 1000000 $(seq 81 88) > /tmp/snaperz-sequence-test.jsonl
python return_sequence_learning.py /tmp/snaperz-return-states.jsonl /tmp/snaperz-sequence-test.jsonl results/return-sequence-learning.json
python return_sequence_ablation.py /tmp/snaperz-return-states.jsonl /tmp/snaperz-sequence-test.jsonl results/return-sequence-ablation.json
python -m unittest test_return_sequence_learning test_return_learning -v
```

## Reproduction and scope

```sh
g++ -O3 -std=c++17 -Wall -Wextra -pedantic head_history_export.cpp -o /tmp/snaperz-head-export
/tmp/snaperz-head-export states 30000000 $(seq 18 72) > /tmp/snaperz-return-states.jsonl
uv run --no-project --with scikit-learn==1.8.0 python return_learning_audit.py /tmp/snaperz-return-states.jsonl results/return-learning.json
uv run --no-project --with scikit-learn==1.8.0 python return_learning_diagnostic.py /tmp/snaperz-return-states.jsonl results/return-learning-diagnostic.json
/tmp/snaperz-head-export states 5000000 $(seq 73 80) > /tmp/snaperz-return-states-fresh.jsonl
uv run --no-project --with scikit-learn==1.8.0 python return_relative_learning.py /tmp/snaperz-return-states.jsonl /tmp/snaperz-return-states-fresh.jsonl results/return-relative-learning.json
python -m unittest test_return_learning -v
```

The data exporter explicitly enumerates orbits. No model supplies an exact
successor, a midpoint decoder, or a subexponential counting algorithm. The
[full results](../../../results/return-learning.json) retain errors and failures,
including the capped widths; no period-growth claim follows.
