# A layer compiler preserving ordinary endpoints and terminal counts

There is now an exact output-aware compiler for repeated-input sweep
cascades. It adds one temporal layer at a time, inspecting at most four
local boundary states per layer and retaining the emitted words in a
shared binary grammar. It does not enumerate the complete cascade's
input-copy orbit, or assume that the 63-map label determines outputs.

For a supplied Catalan block D, time t, and copy count q, it answers

    G^t(D^q),
    A^t(D^q),
    sum_(j=1..t) (A^j(D^q))_last.                        (1)

Endpoints remain compressed, with exact coordinate access and capped
materialization. The ordinary query returns both its elapsed time t
and terminal-one parity. In particular D=(1) gives intervals on the
actual canonical orbit through O_q, rather than only an erasure model.
The empty-input count is zero.

For n>=2, the known root expansion gives a direct canonical corollary:

    A_n^(n-1+t)(R_n) = A_n^t(O_n),
    terminal visits during that interval = 1 + visits from (1).

Thus a binary-supplied enormous width also gives a compressed ordinary
root interval after its initial expansion. This does not identify the
first return to the root.

Construction still adds t layers and charges every allocated grammar
node. There is no proved polynomial bound on that grammar size, no
logarithmic-time power construction, and no discovery of the canonical
period. This is a fixed-time interval compiler, not the requested
subexponential pulse counter.

## 1. Compile a loop using four states and its emitted words

Let w=W(D), or more generally any supplied finite binary word. The
initial state of each transducer layer may be arbitrary. At layer j
retain an aligned eventual-loop description

    (mu_j, d_j, P_j, B_j, s_j).

After mu_j input copies, the first j layers are on a cycle of primitive
period d_j. They have emitted P_j; every subsequent d_j copies emit
B_j. The last layer's state at this loop boundary is s_j. Words P_j
and B_j are grammar references, not expanded arrays. The start mu_j
is valid but need not be the smallest possible preperiod.

At depth zero, set mu_0=0, d_0=1, P_0=empty, B_0=w. To add layer j:

1. Feed P_(j-1) from that layer's specified initial state. Retain its
   emitted prefix and resulting state a.
2. Repeatedly feed B_(j-1), starting at a, until the single-layer state
   repeats. Retain both the next state and emitted grammar on every
   transition. This visits at most four states.
3. If the local path has h transient steps and a cycle of length r,
   append its first h emitted words to the new prefix, and concatenate
   its r cycle outputs to obtain the new loop.

The [monoid theorem](unary-dyadic-periods.md) gives r in {1,2}, h<=3
when r=1, and h<=1 when r=2. Set

    mu_j = mu_(j-1) + h*d_(j-1),
    d_j  = r*d_(j-1).                                  (2)

This is a proof by induction for all input-copy counts. After its old
transient, the preceding cascade supplies the same B_(j-1) each cycle;
the local four-state walk therefore describes the entire next layer.
Its period r*d_(j-1) is primitive because projecting onto the preceding
configuration forces a multiple of its primitive period d_(j-1).

The new loop boundary is aligned with the old one. Thus earlier layer
states are unchanged at that boundary; only the new s_j must be added.
There is no need to store a length-j configuration for every input-copy
phase. As an example of a nonminimal aligned start, input 0110 at depth
four gives mu=2, while the full walk first enters its cycle at copy one.

## 2. Retain exact transducer responses on the grammar

The implementation extends the existing
[binary concatenation grammar](annotated_circuit_obstruction.py).
For each requested (state,grammar-node) pair it memoizes

    (final state, emitted grammar).

At a concatenation U||V, feed U first, then feed V from U's final
state, and concatenate the two outputs. Terminal bit rules are exactly
the original four-state sweep table. There are at most four response
entries per allocated grammar node. The evaluator is iterative, so
deep grammars do not depend on the Python recursion limit.

This retains the information missing from the 63-map summary. The two
width-four words with the same state map but different downstream
transients remain distinct through their emitted grammar references.
Identical constructed nodes are shared; equal strings with different
parse trees need not be identified. No optimal-compression assumption
or probabilistic equality test is used.

For q>=mu_j, write q-mu_j=Q*d_j+r. The raw output is

    P_j || B_j^Q || loop_prefix(j,r).                    (3)

The partial loop is obtained recursively from the preceding layer's
loop and its remainder, fed from s_j. Each period divides the next one,
and all loop boundaries are aligned. For q<mu_j, apply the last layer
to the preceding layer's exact finite-prefix query instead. These rules
cover every q, including the transient and incomplete final loops.
Powers are built by binary concatenation, so their expanded copy count
is not enumerated.

For neutral layers and Dyck input, trimming the final raw word's trailing
ones gives W(G^t(D^q)), by the established infinite-one boundary identity.
Zero counts, prefix balance, and zero selection are stored or computed
on grammar nodes. Coordinate i is the distance between its two adjacent
zero separators, minus one. These queries do not expand the endpoint.

## 3. Ordinary endpoint and terminal parity from the flush

Let (c_1,...,c_t) be the actual cascade configuration after q input
copies, before finite-word flushing. It is obtained from the same
layer certificates and partial-loop responses. During the transient,
the implementation can instead feed the compressed finite input through
the layers; that work is charged too.

Start a carry word Z_0=empty. At layer j, feed Z_(j-1) from c_j,
obtaining an adjusted state b_j and emitted word U_j. Set

    Z_j = U_j || FINAL(b_j).                            (4)

This is exactly finite-word cascade flushing. The final raw output
followed by Z_t is W(A^t(D^q)). The carry has at most j bits at layer
j: it supplies the accumulated output lag of the first j layers.

There is also an exact readout from each intermediate adjusted state.
At that point the j-th layer has read the complete Dyck word encoding
the ordinary state after j-1 sweeps. Its raw final state is N or R.
The ordinary image has terminal coordinate one exactly in the R case:
R supplies the final zero of its terminal 10, whereas N has already
emitted a complete image ending in a zero coordinate. Therefore

    terminal visits at times 1,...,t = # {j : b_j=R}.    (5)

Thus the flush yields the entire ordinary endpoint and exact section
count, not merely the erasure endpoint. It must not be replaced by
counting R states in the unadjusted configuration: previous layers'
terminal outputs can change later states before their final output.

## 4. Charged complexity and the remaining issue

Let G be the total number of grammar nodes actually allocated across
construction and queries. There are at most 4G response entries, t
layer records, and at most O(t) new remainder records per query.
Construction uses at most five root-feed calls per layer: one prefix
and at most four local loop states. A finite query adds O(t) calls and
O(log(q+1)) power-concatenation work, besides requested coordinate
traversals or explicit output. Each previously uncomputed node response
is charged once. Selected work is therefore output-sensitive in G,
t, and the query bit lengths; G is not an uncharged oracle.

Integer metadata has to be paid at its actual bit length. From (2),
period and aligned-preperiod bit lengths are O(t); endpoint length
metadata additionally depends on log(q+1) and log(|w|+1). This arithmetic
cost is separate from a unit-cost selected-operation ledger.

The compiler has explicit node and work caps. Exhaustion returns no
endpoint or counting conclusion. It records the requested time and
number of fully constructed layers, preventing a partial construction
from being mistaken for a power certificate at the requested time.
Its implementation has an unavoidable t-layer loop. Even when grammar
reuse is effective, this does not skip an unknown long temporal clock.

The relevant progress is that output words now compose exactly, with
the ordinary clock and parity readout intact, and without enumerating
the full unary orbit. A further temporal transformation must act on
this constructed state or a richer parameterized family while keeping
its construction cost controlled.

## 5. Construction measurements and independent verification

The [charged audit](results/unary-layer-compiler.json) compares cold
construction with the earlier whole-configuration unary walk. Both
methods construct the result; no loop or emitted word is supplied free.

| Input block / time | New grammar nodes | New selected operations | Old layer dispatches | Old binary transitions |
| --- | ---: | ---: | ---: | ---: |
| (1) / 23 | 133 | 906 | 368 | 736 |
| (1) / 475 | 2195 | 14119 | 30400 | 60296 |
| (1) / 9907 | 245154 | 1293784 | 4755360 | 8998736 |
| (1,2,0) / 81 | 518 | 3375 | 648 | 3888 |
| D_3, width 24 / 9907 | 61416 | 371463 | 29721 | 1424520 |

These are different operation types, not a universal runtime ratio.
Grammar nodes also carry metadata and memo tables, so smaller work
counts do not by themselves prove smaller memory usage. All allocated
nodes, including unreachable intermediates, remain charged.

Each compiled case answers both ordinary and erasure queries at
q=10^100+17. For example, the 475-step all-one interval has exactly
436 terminal visits; the ordinary endpoint has q cells. Construction
uses 14119 selected operations, and the two huge queries plus first/last
coordinate controls add 11870 operations and 579 nodes. The 9907-step
all-one queries add 576836 operations and 99689 nodes: query-time
output construction is not assumed cheap. The width-24 block's huge
ordinary interval has nine terminal visits, while its erasure endpoint
has width 24q-12, agreeing with the earlier prefix/tail theorem.

The audit checks 9408 physical intervals: every Catalan block through
width six, six copy counts, and eight times. It separately compares
raw outputs with the old unary certificates, and uses independent
scalar gates for ordinary endpoints, erasure endpoints, and visits.
For each enormous query, an independent finite-width input at the
same proved cascade phase checks the count and first/last coordinates.
This uses periodicity of the entire configuration, including the
finite-word flush, rather than assuming that raw-output equality
determines ordinary readout.

At all widths 1--24, charged scalar traversal supplies the actual
canonical period. Feeding that time to the new compiler returns O_n
and the same complete terminal count. Its parity gives epsilon_n for
n>=2; width one retains its known exception. These are supplied-period
controls, not period discovery by the compiler.

The hard control is explicit. Given time 439822, the known width-50
period, a cold uniform compiler with a 50000-node cap completes only
4027 layers before exhausting that cap. It returns no requested power
or count. The aligned loop at this partial depth has period 32 and
start 64, but that does not certify the missing 435795 layers. This
also builds more than a width-specialized calculation would require;
the failure is not a lower bound for all specialized methods.

Seven new tests and the related monoid, all-one and binary-sweep suites
give 24 passing tests. The audit's independent work totals 231039
ordinary sweeps and 21793768 gates, 151403 erasure sweeps and 19847154
gates, plus 9250 sweeps and 177684 gates to discover the small canonical
control periods. Construction and query work are recorded separately,
with ten source/fixture hashes. No long-time or subexponential conclusion is
inferred from the successful fixed-time controls.

A separately charged probe materializes the short bulk loops of the
9907-layer all-one construction. All (period, loop-state, loop-word)
keys are distinct in that range. This supplies no immediate temporal
cycle to reuse; it is a finite control, not a general no-cycle theorem.

```sh
python -m unittest test_unary_layer_compiler test_unary_dyadic test_all_one_erasure test_binary_sweep_transducer
python unary_layer_audit.py
```
