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
The next experiment should use relative positions and local ordered motifs,
then evaluate at new widths not used to choose that representation.

## Reproduction and scope

```sh
g++ -O3 -std=c++17 -Wall -Wextra -pedantic head_history_export.cpp -o /tmp/snaperz-head-export
/tmp/snaperz-head-export states 30000000 $(seq 18 72) > /tmp/snaperz-return-states.jsonl
uv run --no-project --with scikit-learn==1.8.0 python return_learning_audit.py /tmp/snaperz-return-states.jsonl results/return-learning.json
uv run --no-project --with scikit-learn==1.8.0 python return_learning_diagnostic.py /tmp/snaperz-return-states.jsonl results/return-learning-diagnostic.json
python -m unittest test_return_learning -v
```

The data exporter explicitly enumerates orbits. No model supplies an exact
successor, a midpoint decoder, or a subexponential counting algorithm. The
[full results](results/return-learning.json) retain errors and failures,
including the capped widths; no period-growth claim follows.
