# The width-69 repetition is controlled by a shared width-42 wait

**Result.** The first `(14,39)^20` in the recorded width-69 phase word
comes from an ordinary 27-cell suffix cycle and one width-42 first-event
clock. The width-42 input is exactly 102 sweeps after a previously saved
queue job from the width-50 deletion-code counter. This connects two
canonical-derived computations and explains the repetition count.

It does **not** supply a fast constructor for that clock. The calculation
below uses the existing quiet-prefix independence rule, and still
traverses the smaller wait. The proposed new interpretation as twenty
successive two-cell transfers is withdrawn. Neither an unbounded family
of width reductions nor a subexponential counter follows.

## 1. An independently constructible suffix

Let Y_q=A_13^q(1^13), with phase taken modulo its primitive period 129.
Set

    B = (4,0,0,0,2,1,1,1,1,1,1,1,1,0),
    Q = B || Y_58.

Direct small-cycle construction gives Q primitive period 3,430. Within
one lap, its last thirteen cells leave and return to the Y cycle in
exactly these two excursions:

| Start | End | Duration | Input phase | Output phase | Phase correction |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 2,567 | 2,567 | 58 | 59 | 14 |
| 2,822 | 3,175 | 353 | 56 | 61 | 39 |

There are 255 clean sweeps between the displayed excursions and another
255 before the next lap's first excursion. The phase correction is
`output - input - duration mod 129`. The entire suffix returns to Q;
its terminal coordinate equals one at 3,202 of the 3,430 input states.

These are finite exact computations from the displayed input, not
extrapolations from the large width-69 orbit. Constructing the 13-cell
phase table and 27-cell cycle costs 3,559 sweeps and 90,728 local gates.
The implementation retains both small cycles and charges that storage.

## 2. The prefix is an old queue job at a short new phase

Let X be the width-42 state saved among the width-50 lazy counter's
long waiting jobs:

    X = (6,1,1,1,1,1,1,0,0,0,2,0,2,0,0,0,4,0,0,0,2,
         0,2,1,1,0,4,0,0,0,4,0,0,0,2,0,2,0,2,0,2,0).

Define P=A_42^102 X. All 102 outputs have terminal zero. The canonical
width-69 trajectory, rooted at O_69=(1^69), satisfies the exact identity

    A_69^366775 O_69 = P || Q.                         (1)

The audit constructs the left side literally and compares all 69
coordinates. Its 366,775 sweeps are charged separately; (1) is not
treated as a cheap uniform entrance constructor.

The first positive terminal time of X is 71,209. It is freshly computed
by stopping at the actual event, not by accepting the old saved time.
Consequently the corresponding clock of P is

    tau = 71209 - 102 = 71107.                        (2)

This is the same smaller waiting problem that already dominates one
part of the width-50 auxiliary computation, not an independent new
clock to fit. The source state is compared with the saved audit, whose
file digest is recorded in the new audit.
X is not on the same-width canonical A_42 cycle; its relevance comes
from its certified occurrence as a smaller auxiliary job.

## 3. Exact endpoint, duration, and parity of the repeated block

For Catalan u and v, if `(A^j u)_last=0` for j=1,...,L, then

    A^j(u||v) = A^j(u) || A^j(v),  0<=j<=L.           (3)

The internal prefix gates produce terminal zero, making the boundary
gate inert regardless of the positive suffix head. This is the same
inert-boundary argument as the
[quiet-prefix product rule](quiet-suffix-excursions.md). With just one
suffix there is no further internal boundary to protect: that suffix
need not have terminal zero, and its terminal visits can be summed over
its separately constructed cycle.

Using (2), exactly

    floor((tau-1)/3430) = 20

complete suffix laps fit before the first interaction. Equation (3)
therefore proves the long block

    A_69^68600(P||Q) = (A_42^68600 P) || Q.            (4)

Its terminal-one visit count is `20*3202=64040`, hence parity zero.
The implementation records the prefix at each complete suffix lap
while computing (2), so the endpoint in (4) requires no additional
prefix replay or full prefix orbit table. The 42|27 Catalan contact
persists throughout; R_69, which has no proper nonempty balanced prefix,
cannot be missed inside this jump.

The global end time in (4) is 435,375. The first contact is lost at
time 437,882, or 2,507 sweeps into the next suffix lap. That is 60
sweeps before the next predicted normal 2,567-sweep excursion ends.
Starting from the independently constructed product state just before
this interaction, 61 full sweeps verify that the predicted normal exit
does not even have its final thirteen cells on the Y cycle. Thus a
twenty-first normal pair cannot be inferred by continuing the suffix
cycle. The expensive coupled excursion remains to be computed.

## 4. Construction cost and decision

The long-block constructor, once the displayed source inputs are given,
uses 71,209 width-42 sweeps plus the 3,559 small-cycle sweeps. It uses
3,010,297 local gates and advances the target by 68,600 width-69 sweeps,
whose literal cost is 4,664,800 gates. This is a finite gate saving,
not a reduction in the number of source sweeps or an asymptotic gain.
The canonical entrance in (1) costs another 24,940,700 gates.
Independent direct validation of (4) is additional audit work, not
part of the proposed block constructor.

Discovery also traversed the complete width-69 lap, using 1,125,011
sweeps and 76,500,748 gates, before checking the smaller sources. That
work must not disappear into the supplied cut and entrance time. No
end-to-end counting speedup is claimed. The earlier
[uniform bridge test](round46.md) already explains why the particular
width-69 reflection bridge does not extend by straightforward padding.

The smaller clock in (2) remains the bottleneck. No recurrence for
computing such clocks without traversal has been found. In particular,
the number 20 is determined by a waiting-time quotient, not by consuming
two cells on each pair of corrections. Increasing the number of phase
examples or enlarging the source-cycle catalogue would not resolve that
missing arithmetic construction.

Retain the exact shared-input identity and the explained repetition as
cross-checks for a future long-wait algorithm. Close this proposed
two-cell transfer as a lead for canonical dimension reduction.

## 5. Reproduction

```sh
python -m unittest test_canonical69_shared_wait.py
python canonical69_shared_wait_audit.py results/canonical69-shared-wait.json
```

Five tests check the primitive suffix cycle, the actual canonical
entrance, the entire 68,600-sweep endpoint and terminal count, the first
interaction and interrupted normal exit, and budget failures. An
additional whole-domain small-state check verifies the independence
condition with arbitrary final suffixes, including nonzero terminal
histories. The saved audit records code/proof hashes, the original queue
artifact's digest, and separate construction and verification ledgers.
