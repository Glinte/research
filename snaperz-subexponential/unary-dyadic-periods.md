# Repeated inputs have only dyadic spatial periods

Feed a fixed binary word w repeatedly into a depth-t cascade of the
four-state sweep transducer. At each copy boundary observe its entire
t-state configuration. Any starting configuration is allowed.

**Theorem.** The eventual period of this unary walk is 2^k for some
0<=k<=t. If its preperiod is mu, then

    mu <= (3(t-k)+1) 2^k - 1,
    mu+2^k <= (3(t-k)+2) 2^k - 1.                       (1)

Consequently a first repeat occurs within at most

    1 configuration,                     t=0,
    5*2^(t-1)-1 distinct configurations,  t>=1.          (2)

These are spatial periods as the number of input copies varies. They
are not periods of the Snaperz state under repeated sweeps: the latter
can have odd factors. Nor does this prove a doubling law for erasure
times. It strengthens the generic 4^t configuration bound used in the
[all-one erasure certificates](all-one-erasure-plateaus.md).

## 1. A complete 63-map certificate

For one layer, discard emitted bits temporarily and retain the map on
states induced by a whole input word. The two generating maps are

| State | Input 0 | Input 1 |
| --- | --- | --- |
| N | N | T |
| T | R | S |
| S | T | S |
| R | N | R |

Their transformation monoid has exactly 63 elements. Every element has
only fixed points and two-cycles. If it has no two-cycle, every state
reaches a fixed point within three iterations. If it has a two-cycle,
every state reaches a cycle within one iteration.

This finite assertion is certified without bounding input-word length.
The [constructor](unary_dyadic.py) starts with the identity and closes
under the two generators. The verifier checks all 63 witness words,
all 126 generator extensions, and every map's complete functional graph.
Witnesses prove that all recorded maps are attainable; containing the
identity and being closed proves by induction that every binary word
is represented. Thus the graph constraints hold for arbitrary words,
including the long emitted words driving deeper layers.

Equivalently every one-layer word map satisfies f^5=f^3. That identity
alone gives the period restriction and a transient bound of three.
The stronger one-step transient bound when a two-cycle exists gives
the sharper joint bound (1).

## 2. Induction through the cascade

Suppose the first j layers have reached their eventual cycle, of
period d. Their emitted word over one full cycle is fixed. It can be
empty; in that case the next layer's induced map is the identity.
Otherwise it is still an ordinary binary word, so Section 1 applies.

At every d-copy boundary the next layer follows this single four-point
map. Its eventual orbit has length r in {1,2}. The full j+1-layer
configuration therefore has period exactly rd: its projection already
has primitive period d. It reaches that cycle within at most 3d more
input copies if r=1, or at most d more if r=2. The latter follows
because following a two-cycle forces the induced map to have one.

Starting from the empty, period-one cascade, each added layer thus
either preserves the period or doubles it. If the final period is 2^k,
exactly k of the t layers doubled it. The transient contributions of
those layers sum to at most

    1+2+...+2^(k-1) = 2^k-1.

Each of the other t-k layers contributes at most 3*2^k. Adding them
proves (1). Maximizing mu+2^k over k gives (2): for t>=1 the maximum
of the displayed bound occurs at k=t-1. This is an upper bound; no
claim that it is attained at every depth is needed.

The argument uses the entire preceding cascade configuration, ensuring
that its emitted driving word repeats. Equality of occupancy endpoints
or of the last transducer state alone would not justify the induction.

## 3. Consequences for erasure of repeated Catalan blocks

Start all layers at N and take w=W(D) for a nonempty Catalan block D.
The existing infinite-one boundary identity recovers G^t(D^q) from the
finite emitted word by deleting trailing ones. If P is the output
before the unary loop, B its output over a full loop, and C_r the
output over its first r copies, then

    output(mu+j*2^k+r) = P B^j C_r,
    j>=0, 0<=r<2^k.                                    (3)

Each transducer state records a bounded output lag. Since the entire
configuration returns around the loop, those lags cancel at every
layer: B contains exactly |D|*2^k zeroes, as does the loop's input.
This also follows directly from the transition table using the
per-state lag and retained-mass balances.

Trimming trailing ones removes no zeroes. Hence the number of deleted
coordinates

    delta_t(q) = q*|D| - |G^t(D^q)|

is eventually periodic in q with period dividing 2^k. It is always
between zero and t. In particular, the eventual generating series for
this deletion count has denominator dividing 1-z^(2^k), with a finite
polynomial correction for the initial transient.

The loop's binary word need not itself encode a Catalan block relative
to height zero. To promote (3) to a physical concatenation identity,
the required boundary and Dyck conditions must still be checked.
Those checks are present in the preceding
[prefix/tail certificate](terminal-three-erasure.md).

## 4. What this does and does not accelerate

The theorem gives a proved exp(O(t)) ceiling on unary-loop discovery,
improving the old 4^t count and ruling out odd spatial periods. A
discovery routine must still pay for its actual loop length, all t
layers, emitted words, and stored configurations. A cap exhaustion is
inconclusive. Formula (2) is exponential in the supplied time t; it is
not a subexponential algorithm in the original width n.

The 63-map label is not itself a complete next-layer summary. The
same-width Catalan words 1120 and 2011 have binary encodings 10101100
and 11001010. Both induce the map (R,R,R,N) on (N,T,S,R), yet their
two-layer unary walks from (N,N) have (preperiod,period) equal to (0,2)
and (2,2), respectively. Their emitted words differ. A compiler must
retain enough output information to drive subsequent layers; the
local monoid supports the bound, not arbitrary cascade reconstruction.

Most importantly, the theorem fixes t before varying q. First-erasure
times H(D^q) choose different t at different q, so their jumps need
not occur at powers of two. The known failure of the all-one dyadic
clock conjecture at width 224 is fully consistent with this theorem.

This identifies the algebra behind the repeated doubling seen in
spatial certificates. A useful further algorithm would have to build
or compose the needed long-time certificate without work proportional
to its time, while preserving the actual boundary data.

The subsequent [layer compiler](unary-layer-compiler.md) retains emitted
words as shared grammars and constructs each new layer using at most
four local states. It also restores the ordinary endpoint and terminal
count by exact finite-word flushing. Its actual grammar growth is
charged, and its temporal loop still has one step per supplied sweep.

## 5. Verification

The [saved audit](results/unary-dyadic-periods.json) includes the entire
63-map certificate. Construction checks 504 generator-map entries;
independent witness replay uses 1284 state transitions, and closure
verification checks another 504 entries. No witness is longer than
ten bits, but closure proves the assertion at every word length.

The controls include every binary word of length at most six from
neutral configurations through depth 24, all starting configurations
through depth five for seven inputs, and physical Catalan blocks
through width five at times 0--12. In total, 13,571 unary traces and
1509 independent physical deletion-period comparisons pass. The latter
use 16,586 scalar sweeps and 241,761 gates. The finite input controls
do not replace the all-depth induction.

Six tests cover complete closure, altered certificates, arbitrary
starting states, exact maximization of the bound, previous all-one
certificates, the summary collision, and explicit caps. Together with
the residual, witness, erasure and binary-sweep suites, all 42 related
tests pass.
