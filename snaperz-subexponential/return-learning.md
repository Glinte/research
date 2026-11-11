# Learning suffix information for canonical returns

The first supervised experiment finds weak transfer to larger widths, not
a new counting rule. This is evidence to change the representation and
learning target; it is not an impossibility result for machine learning.

## Exact data and question

The [literal exporter](head_history_export.cpp) records every visit to the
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
64-tree random forests; the [audit](return_learning_audit.py) fixes their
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

A separate, explicitly post hoc [diagnostic](return_learning_diagnostic.py)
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

The [follow-up](return_relative_learning.py) compares the absolute-coordinate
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

The [full follow-up results](results/return-relative-learning.json) include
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

**Status: proposed, not trained.** The purpose is to obtain a mathematical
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
[full results](results/return-learning.json) retain errors and failures,
including the capped widths; no period-growth claim follows.
