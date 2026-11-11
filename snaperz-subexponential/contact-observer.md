# Prefix contacts are a faithful observer on the erodible domain

The balanced-prefix contact history determines every erodible state,
including nonprime states. Its primitive temporal period is the actual
ordinary period. This supplies a sufficient observation interface where
the [terminal bit alone](terminal-observation.md) was insufficient.

There is also a useful offline computation: from a supplied p-phase
contact table, all p erasure clocks can be computed in O(np) arithmetic
table work and O(p) scratch space, without additional ordinary or erasure
sweeps. Constructing that contact table remains paid work. No compressed
constructor or subexponential canonical counter follows here.

## 1. A moving prefix marker needs only one contact bit

Write x_t=A^t x and

    c_k(t) = [the length-k prefix of x_t is balanced],
    c_0(t)=c_n(t)=1.

Suppose the eroding prefix has length k at time t. Prefix coupling says
its next length is either k or k-1. If it stays at k, the ordinary
output has a zero in position k-1 and a balanced prefix of length k;
its length-(k-1) surplus is therefore one. If it drops to k-1, that
shorter prefix is balanced. These alternatives are disjoint, giving

    k(t+1) = k(t) - c_(k(t)-1)(t+1),       k(t)>0.          (1)

In particular the one-cell prefix always disappears at the next tick.
Starting with k(0)=n, equation (1) reproduces the entire deletion code
from contact observations on the *ordinary* trajectory.

Equivalently, let d_0=0. Its successive deletion times satisfy

    d_j = min {t>d_(j-1): c_(n-j)(t)=1},    1<=j<=n.       (2)

Thus there are n-1 nontrivial next-contact queries, followed by the
automatic last deletion d_n=d_(n-1)+1. This is the same erasure code
used previously, now extracted from an ordinary contact history.

## 2. State and period observability

The complete deletion code determines its initial state uniquely. Reverse
the finite event word from the empty state: a deletion reverses by
A^-1(y||1), while a nondeletion reverses by A^-1(y) and requires that
y be nonempty and end in zero. These are the established
[inverse-code rules](deletion-code-counting.md).

Consequently, if x is erodible, its positive-time contact snapshots
through time H(x)-1 distinguish it from **every** Catalan state of the
same width. Any other state with those snapshots has the same marker
path, reaches length one at time H(x)-1, and empties one tick later.
It has the same complete code, hence is x. At width one the empty
observation window already suffices.

In particular, two erodible states with the same infinite contact
history are equal. If an erodible ordinary cycle has primitive period p
and its contact word has primitive period q, then q divides p. The
states x and A^q x have equal infinite contact histories, so they are
equal and p divides q. Therefore

    primitive contact period = primitive ordinary period.             (3)

This theorem does not assume the integer contact conjecture. Temporal
faithfulness does not imply linear independence of the contact columns.
Nor does it say that a single contact snapshot identifies a state.

## 3. All clocks from a periodic contact table

For a p-periodic contact history let w_k(t) be the strictly positive
wait to the next contact at cut k. A missing contact column means the
formal eroding marker eventually gets stuck. For an actual ordinary
cycle, every proper column being nonempty is equivalent to erodibility,
as in the existing prefix-contact theorem.

Each w_k table is constructed by a backward scan through two copies of
its column. If the column is nonempty, 1<=w_k(t)<=p. Put h_1(t)=1 and
compute, for k=2,...,n,

    h_k(t) = w_(k-1)(t)
             + h_(k-1)((t+w_(k-1)(t)) mod p).             (4)

When the length-k prefix is balanced at phase t, (4) is its exact
erasure time: it waits for the next shorter contact and then uses that
shorter prefix's clock. At other phases h_k is just a formal value;
the full-width prefix is always balanced, so h_n(t)=H(x_t) at every
phase. The formula also gives H(x_t)<=(n-1)p+1.

Only the previous clock row and one wait row are needed at each stage.
This costs O(np) table entries and O(p) scratch entries, beyond the
supplied p rows of n contact bits. Entries have O(log(np)) bits.
Contact-bit extraction from packed Python integers has additional
representation costs; the arithmetic-entry count is not a claim of
unit-cost access to unbounded integers.

If all n wait tables are retained, each individual complete deletion
code uses n table queries and O(n) event coordinates. Constructing all
p codes costs O(np) queries and output coordinates. The contact data
itself is still input, and literal discovery of it uses p ordinary
sweeps. This is an offline improvement to erasure-clock postprocessing,
not a way to obtain the unknown canonical period for free.

## 4. Exact realizability of a supplied periodic contact word

For a proposed word with every proper column nonempty, (2) constructs
one candidate code. Decode it by the inverse-code rules. An illegal
nondeletion rejects the word. Otherwise the code supplies the only
possible erodible state at that phase. Replay that candidate for p
sweeps, compare every contact row, and require the endpoint to equal
the candidate. These checks are necessary and sufficient.

If a proper column is missing, there is no erodible realization; this
does not exclude nonerodible realizations. A cap during inverse decoding
or forward checking is inconclusive, not a rejection. Successful replay
also lets (3) recover the primitive state period from the contact word's
primitive root. The terminal-one count is read from column n-1, with
the width-one case handled separately.

The decoder's literal inverse work is at most O(n H)=O(n^2 p) gates.
The forward check uses O(np) gates and contact-coordinate scans. This
is polynomial in the explicit table size, not a succinct verification
theorem for arbitrarily compressed contact words.

## 5. Local contact rules leave unrealizable periodic words

The local gate gives two necessary binary rules, for 1<=k<n:

    c_(k-1)(t)=0 => c_k(t)=c_k(t-1),
    c_(k-1)(t)=1 => c_k(t)+c_k(t-1)<=1.                   (5)

Indeed, a zero at cut k can disappear only when the updated left cut
is zero; then it must disappear. A new zero at k can arise only when
that updated left cut is zero. More explicitly, the two ways to get
new height zero are (old height, updated left height)=(0,1) or (1,0).
At the last proper cut the height is always zero or one, so the exact
terminal boundary rule is

    c_(n-2)(t) = c_(n-1)(t) XOR c_(n-1)(t-1).             (6)

These rules do not characterize physical histories. Encode a four-phase
column by a mask whose bit t is its value at time t. For every r>=0,
the following columns satisfy (5), (6), and nonempty contacts at every
cut:

    c_0,...,c_n =
    15, 5, 3, (14,9,7,12,11,6,13,3)^r, 1, 15,
    n=4+8r.                                             (7)

Each displayed adjacent pair satisfies (5), including the repeated
3-to-14 link. The last pair satisfies (6), since the cyclic difference
of mask 1 is mask 3. The joint temporal period is four. For r>=1 the
four contact rows cannot span n>4 columns. Thus the local binary rules
alone cannot prove the period-versus-width or full-rank conjectures.
The established [exact period-four classification](erodible-short-cycles.md)
allows erodible widths
only one and two, so every word in (7) is unrealizable.

Already r=0 has valid deletion codes at *all* four phases:

    (4,5,6,7), (3,4,5,6), (2,3,4,5), (1,2,3,4).

They decode to (1,3,0,0), (4,0,0,0), (3,1,0,0), (2,1,1,0).
The last state sweeps to (1,1,1,1), not back to (1,3,0,0); their
contact rows also disagree with (7). Valid codes at individual phases
are therefore insufficient without the cross-phase consistency check.

There is a torsion example too. At p=n=6 the columns

    63, 40, 39, 34, 30, 53, 63                           (8)

obey (5) and (6), and all are nonempty, but the contact matrix has
integer index two. Its phase-zero code (2,3,5,6,9,10) is invalid: at
reverse time seven it demands a nondeletion from (1,1). No actual
erodible cycle is claimed in either example.

## 6. Relation to the residual-matrix lead

The simplest mass projection does not supply the smaller dynamics
missing from the contact-lattice proof. At width four, the erodible
period-five cycle through (3,0,0,1) has minimum largest proper balanced
cut m=2. Both that state and its successor (2,1,0,1) clip to R_2,
whereas A_2 R_2=(1,1). The known full/stopped-sweep controlled projection
explains the pause; it is not a new ordinary-sweep conjugacy.

The contact observer gives an exact replacement for lost state
information, but it does not prove that the residual integer rows are
contacts of a smaller physical system. Any such reduction must preserve
the consistency that excludes (7) and (8). The later
[period-21 family](period21-erodible-family.md) refutes the general contact
conjecture, while using this observer to prove its exact block-erasure
clock. The subexponential pulse-counting objective remains open.

## 7. Implementation and independent checks

[contact_observer.py](contact_observer.py) implements the next-contact
tables, the all-phase clock dynamic program, inverse-code decoding,
the exact erodible realizability test, and the deliberately insufficient
local-bit test. The latter has a separate name and never returns a
physical-realizability certificate.

Six new tests cover every balanced marker through width eight; all
phase codes and reconstructions through width nine; finite observation
windows against every competing state through width six; the known
terminal aliases and hidden half-period; the phantom families and
index-two example; and caps and validation. All 25 tests pass with the
three related suites.

The [charged audit](results/contact-observer.json), reproduced by
[contact_observer_audit.py](contact_observer_audit.py), enumerates all
290,511 states through width twelve, in 5,496 ordinary cycles. Every
one of the 68,630 phases on their 475 erodible cycles has its extracted
clock compared with an independent erasure classifier. Every erodible
cycle also passes reconstruction and primitive-period recovery. All
2,444 erodible phase codes through width nine are compared with literal
erasure and decoded back to their exact input states.

The ordinary input histories cost 290,511 sweeps and 3,079,518 gates.
The separate classifier uses 205,808 sweeps and 2,173,806 gates. Clock
extraction processes 1,516,764 clock entries and 2,674,387 contact-bit
checks, with zero physical sweeps. Inverse decoding, complete forward
realizability checks, code references and input-coordinate scans have
separate ledgers in the artifact.

Fresh canonical histories at widths 35, 50 and 69 give:

| Width | Supplied cycle length, freshly discovered | Minimum H | Maximum H | H(R_n) |
| ---: | ---: | ---: | ---: | ---: |
| 35 | 201661 | 35 | 86757 | 2357 |
| 50 | 439822 | 50 | 366687 | 2372 |
| 69 | 1125011 | 69 | 439909 | 439841 |

The tables satisfy the previously proved canonical tail-clock identities
at every phase. Twelve selected values are independently checked by
literal G trajectories. Input construction and those references remain
charged. For width 69 alone, extraction uses 77,625,759 clock entries,
153,001,496 bit checks and at most 3,375,033 scratch entries; it adds no
physical sweeps to the already constructed input history. No wall-time
advantage for a complete period counter is asserted.

Eighteen phantom controls cover widths four through 804. Every one
passes the local bit conditions and is rejected by the exact realizer.
All nine recorded source hashes match the finished audit.

```sh
python -m unittest test_contact_observer test_contact_lattice test_completion_from_code test_periodic_contact_transfer
python -u contact_observer_audit.py results/contact-observer.json
```

The subsequent [recursive contact-trace experiment](contact-traces.md)
constructs and queries these histories inside the return evaluator.
Equation (1) recovers marker events on demand, replacing eager arrays
for all initial markers. The complete charged implementation is exact
but more expensive on the saved workloads; it preserves the scalar
schedule and leaves both width-69 counters capped. The explicit-table
result here and that recursive replacement establish no fast period
counter or general bound on trace construction.

The [periodic lift follow-up](contact-lift-obstruction.md) strengthens the
warning about controlled projections. Its rank-deficient five-step loop
uses actual erodible snapshots and exact A/P transitions, and has ordinary
nonerodible realizations at every width from eight onward. A finite graph
of one additional particle proves that no ordinary erodible realization
can repeat that projected history at any larger width. The graph accounts
for lifted periods that are multiples of the supplied word period.
