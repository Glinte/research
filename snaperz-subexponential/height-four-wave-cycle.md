# Closing the wave collision: an exact cycle at growing width

**Identification correction:** this is a phase of the existing
[two-packet cycle](wave-packet-identification.md), with background width
3k. Its period and closed return dynamics were already proved. The
construction below is an independent local certificate and explicit
arbitrary-phase implementation; it does not establish a new period
family. The initial report did not identify this overlap.

The [delayed height-three collision](height-three-delayed-exit.md) closes
after three further traversals and two boundary interactions. For every
k>=2, the height word

    H_k=(322)^(k-1)32110,       N=3k+2,

has **primitive period 18k-9=6N-21** under both the inverse ring rule
and the ordinary Catalan sweep. Every phase has height at most four,
and every terminal occupancy is zero. Exact arbitrary-time coordinates
and the period are computable with polynomial bit work in log k and
the supplied time's bit length. Explicit full-state output costs linear
coordinate work in N.

These waves interact across the interior: H_k has strictly positive
height before its last coordinate, so its occupancy word has no proper
balanced cut for an independent Catalan product. This representation
reexpresses the earlier packet interactions as eight local height-word
identities. The family has chi=1 and is therefore noncanonical.
There is no subexponential canonical counting result or claim that all
height-four trajectories have this form.

Implementation: [height_four_wave.py](height_four_wave.py).

## 1. Eight uniform identities

All strings below are height words. Define

    U=211, V=322, W=32110,
    P=234, Q=334, R=33210, L=121.

The following table gives exact identities under the local inverse
height rule J. Variables j,s are nonnegative; r and ell are positive.
All pre-sweep and endpoint heights are at most four, and the final
two heights are constantly (1,0) throughout every identity.

| Stage | Source | Target | Sweeps |
| --- | --- | --- | ---: |
| A | U^j V^r W | U^(j+1) V^(r-1) W | 6 |
| B | U^ell W | U^(ell-1) P R | 6 |
| C | U^r P Q^j R | U^(r-1) P Q^(j+1) R | 3 |
| D | P Q^j R | 014 Q^j R | 6 |
| E | 0 L^j 14 Q^r R | 0 L^(j+1) 14 Q^(r-1) R | 6 |
| F | 0 L^j 14 R | 0 L^j 1232110 | 6 |
| G | 012 (112)^r V^j W | 012 (112)^(r-1) V^(j+1) W | 3 |
| H | 012 V^j W | V^(j+1) W | 3 |

The representation at the end of F also equals 012 (112)^j W.
Stage A is the earlier height-three transport. Its last receiver
collision first reaches height four at the fifth sweep of B.

Starting from H_k, the stage sequence is

    A^(k-1), B, C^(k-2), D, E^(k-2), F, G^(k-2), H.    (1)

Zero exponents mean an empty stage, so k=2 is included. The elapsed
time is

    6(k-1)+6+3(k-2)+6+6(k-2)+6+3(k-2)+3 = 18k-9.

These statements retain the changed boundary at every collision.
Neither the clock nor the intermediate endpoint is inferred solely
from a returning bulk pattern.

## 2. Finite local proof and primitive-period certificate

Each row is verified by the same exhaustive local-cone method as the
height-three result. Pair source and target heights at their identical
spatial positions, then build a finite graph spelling the fixed and
repeated paired blocks. For example C uses

    (U,U)^* (UP,PQ) (Q,Q)^* (R,R).

All length-(2d+1) graph paths are checked against d iterations of the
local rule, where d is three or six. The graphs allow cyclic repeats
of these patterns, including different repetition counts. This is an
overapproximation containing every requested circular word. It only
strengthens the finite obligations. The eight numbers of checked cones
are respectively

    198, 68, 58, 68, 159, 68, 61, 30.

Intermediate legal slopes and height bounds are checked as well as
the endpoint. Tagged centres at the final two positions prove the quiet
boundary at every intermediate time. Consequently the occupancy image
stays Catalan, the ring inverse equals the ordinary inverse sweep, and
every terminal-one observation is zero.

A separate local certificate proves minimality of the period. Anchor
the first coordinate immediately after the tagged final zero. A cone
of length 2d+3 determines the first three heights at every residual
time 0,...,d-1 of a stage. Across all eight graph languages these three
heights can equal **322** only in stage A, at residual time zero, with
no initial U block. Within (1), that is exactly time zero. The source
H_k has this marker, so no time strictly between zero and 18k-9 can
return to it. This proves primitive period, rather than just divisibility.

Both certificates are built by `height_four_wave.build_certificate()`.
They inspect fixed graphs and fixed-radius cones; their construction
cost is independent of k. No large orbit or period oracle is used.

## 3. Arbitrary-time state construction

First reduce the supplied time modulo 18k-9. The eight stage lengths
locate its stage with a constant number of comparisons and subtractions.
An integer division by three or six gives the number of completed
transport blocks and leaves at most five local sweeps.

The exact stage source has at most five repeated-word pieces, with
binary repetition counts. To read one coordinate, obtain at most eleven
source heights from those pieces and evaluate its finite local cone.
An occupancy is one plus the difference of adjacent heights. This gives
random access using polynomial bit work in log k and the time and index
lengths. No source-wide sweep, phase table, or replay of the represented
time is performed. For ordinary forward powers use the negative of the
inverse-ring time. Signed times are supported directly by `query`.

The terminal-one count over any interval is zero. Thus the endpoint,
elapsed clock and required parity compose exactly, even across an
arbitrary number of complete cycles. As always, writing N occupancies
still costs at least N output operations; compressed widths do not make
explicit output free.

## 4. What this changes

The earlier first-exit theorem still rules out finite-depth stabilization
of the height-three survivor language: the present cycles eventually
exceed height three. Their subsequent return does not invalidate that
first-exit obstruction.

The eight identities form a closed sequence, and their repetition counts
can all be computed arithmetically. This is a second certificate of the
existing packet mechanism, with a full-phase query implementation.
It should not be counted as another independently discovered solvable
interaction class.

The canonical bridge remains missing. The source's first occupancies
are (4,0,1), which give the invariant chi=1, while R_N has chi=0.
These cycles therefore cannot serve as delayed canonical checkpoints.
Further work should seek a corresponding closed transformation on
actual canonical return inputs, rather than expand a fixed-height
catalogue solely because this family is solvable.

## 5. Independent verification

Six tests check the fixed certificates, a corrupted certificate,
every phase of complete cycles for k=2,...,24, the one-coordinate
difference from the old wave, both sweep directions, and huge binary
width/time queries. They also check the packet phase bridge and its
variable-height extension. The primitive-period and first-exit claims are
independently checked against inverse occupancy gates.

The [audit](results/height-four-wave-cycle.json) replays all 63 complete
cycles for k=2,...,64, covering widths eight through 194. It checks
3,104 selected phases against the formula and against a three-copy
gate implementation of the ring. Reference work totals 39,959 sweeps
and 5,367,352 inverse gates; formula materializations have a separate
local-cone ledger. Three binary controls use widths up to 3,324 bits
and times of 6,644 bits, with zero source sweeps. Their checks cover
stage boundaries and local transition consistency, not an impossible
literal replay of the huge periods. The all-width certificates establish
those periods. The audit additionally checks 436 variable-height
one-step bridges and all 63 period values against the earlier packet
counter. Eleven proof/code hashes accompany the saved report.

```sh
python -m unittest test_height_four_wave -v
python height_four_wave_audit.py
```
