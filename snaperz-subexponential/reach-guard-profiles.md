# First-contact guards close on smaller ordinary power profiles

The finite zero-buffer reduction now has a constructed guard. An ordinary
power profile can carry the first time its rightmost occupied cell reaches
each position. These observations close under the existing completion,
independent-split and loop rules. Padding a surplus prefix with zeros then
turns its first possible interaction with the remaining suffix into a
strictly smaller stopping query.

This gives an exact transformation spanning multiple actual controller
exchanges, with endpoint, clock, terminal count and all initial marker
histories retained. The guard and every child answer are paid. It does
not bound their total recursive cost or establish a subexponential counter.
The complete-cost audit finds that this variant is slower than the
current coupled counter. Retain the exact stopping interface and finite
reduction as research tools; do not replace the coupled implementation.

## 1. A polynomial-size first-reaching observable

For a nonempty Catalan word x define

    r(x) = max {j : x_(j-1)>0},

using one-based positions. Set r(empty)=0. For an ordinary power of length
H, define

    Q_j(x,H) = min {0<=t<=H : r(A^t x)>=j},              (1)

with value infinity if the set is empty, and Q_0=0. Include time zero.
There are at most n+1 values, each finite time using O(log(H+1)) bits.

Store (1) as a compact monotone envelope: its starting reach r(x) and the
first times of the subsequently reached levels r(x)+1,...,R, where
R=max_(0<=t<=H) r(A^t x). Unreached larger positions are implicit. A
composition cannot change first times for levels already reached by its
left interval; it only appends newly reached levels from the right.
This avoids copying an n-entry array at every macro.

If profiles of lengths H and K compose, then

    Q_j(composition) = min(Q_j(first), H+Q_j(second)).    (2)

For a positive number of repetitions of a known loop, the first-reaching
times are exactly those of its first lap. Zero copies give the identity
profile. These statements are independent of period primitivity.

### Completion jumps preserve the observable

Recall a proper balanced prefix u of width k and a nonempty Catalan
suffix z. During the exact prefix-completion construction, j deletions
of u leave a closed suffix of width |z|+j at physical offset k-j. It
always has positive mass, so the full state's rightmost occupied cell
belongs to that suffix. The remaining prefix cannot affect (1).

During an idle interval beginning at time t, a suffix power contributes

    physical reach = (k-j) + suffix reach.

Shift its first times by t and its positions by k-j, then merge using
(2). At an arrival, the construction already performs the exact sweep
of 1||z_current; scan that endpoint for its rightmost occupied cell at
the new offset k-j-1. The source phase is already represented. Thus the
entire first-reaching profile is obtained from the same smaller suffix
powers and arrival sweeps used by the existing full profile.

For a shielded proper-prefix split, the nonempty right factor similarly
determines all rightmost support, with its fixed spatial offset. The
left factor still supplies its ordinary endpoint and marker events.

The original marker histories, terminal visits, endpoints and elapsed
times are unchanged. We have therefore extended the mutually recursive
code/power family by (1), with polynomial additional output and no new
same-width recursive dependency. This is an observer construction, not
an autonomous quotient of the underlying dynamics.

## 2. Stop at first contact without an external clock

For a Catalan source v with r(v)<c, a supplied horizon H defines

    tau = min {1<=t<=H : r(A^t v)>=c},                  (3)

or no contact if the set is empty. The stopping evaluator constructs
ordinary macros, each with the full first-reaching profile above.

* A macro that does not reach c is appended to the safe computation.
* If a macro first reaches c at its local time s, the global first
  contact is the already accumulated time plus s. Retain only s-1 ticks
  of that macro, using one paid ordinary power query if s>1.
* If a safe ordinary state repeats, its completed loop never reached c.
  The existing exact loop rule can skip repetitions within H.

The result is a full profile of duration tau-1, or H when no contact
occurs. Its endpoint and every marker history are known, so no separate
reconstruction of the entire preceding safe interval is needed.

This does not bound work by tau. A constructed macro can extend beyond
its first contact, and constructing its prefix code may also be expensive.
That work and the possible truncation query are included. The stopping
interface removes an uncomputed guard oracle; it does not make the guard
free or prove that every short contact is cheap to discover.

## 3. A finite inactive zero boundary

Let x be a width-n Catalan word. Choose a proper cut c satisfying

    x_(c-1)=0,       m=sum(x[:c]),       c<m<n.

The prefix has positive surplus d=m-c. Complete it to the smaller
Catalan word

    v = x[:c] || 0^d,       |v|=m<n.                    (4)

Since its c-th cell is initially zero, r(v)<c. Construct (3) on v. Let
h=tau-1 if contact occurs within H, and h=H otherwise.

**Finite independence theorem.** Through every time 0,...,h, the full
state is

    A^t x = (A^t v)[:c] || A^t(x[c:]).                  (5)

The right action here is the ordinary fixed-width sweep on a deficient
suffix; it will be reduced to Catalan factors below.

**Proof.** Before contact, the completion has no occupied cell at or
beyond position c. During a sweep its gate at the physical cut therefore
has zero left input. Indeed, the right input is still zero padding; a
positive internally swept left occupancy a would leave a positive
occupancy at c after that gate: one if a=1, or a-1 if a>=2. Later gates
do not change that cell. This would already be contact in (3).

Thus every boundary gate before tau is inactive. Inductively the real
prefix has the same internal evolution as the completed prefix, and
the real suffix evolves independently. All padded cells outside the
retained prefix remain zero. This proves (5), including the exact endpoint.
At tau the internally swept boundary input is positive; the construction
stops before that step. The actual suffix might sometimes make this
first potential contact harmless, but no such extra promise is used.

This is a finite guard, rather than a claim that the cut stays inactive
forever. It allows the completed prefix to contain an arbitrary evolving
controller and all exchanges inside the absorbed zero buffer.

## 4. Close the endpoint and all observations on smaller queries

The suffix z=x[c:] belongs to the suffix-capacity domain and has deficit
d=m-c. Use the established [forest factorization](reset-coupling.md):

    z = y_0 || 0 || ... || 0 || y_d,

where every y_i is Catalan or empty. The separators are invariant under
ordinary powers, so the suffix in (5) is reconstructed from A^h y_i.
All these child widths are below n, as is the completed width m.
No supplied schedule or contact time enters this construction.

The full terminal count comes from y_d, or is zero if y_d is empty.
For marker histories, put

    L = n-|y_d|.

For every initially balanced prefix label k<=c, use the completed prefix
profile's k-marker history. There is no balanced label with c<k<L:
the suffix's relative height has not yet reached its final deficit -d.
The first balanced cut beyond c is L, whose final separator remains zero
throughout the guarded interval. Hence, for a balanced label k>=L, use
the y_d profile's marker of length k-L, with no time shift. The L-marker
itself has no events. This supplies every marker, including the full one.

Since m<n, the suffix has positive mass. Its last nonempty y_i therefore
determines the rightmost occupied cell of the whole system at every
time. Shift that child's first-reaching envelope by its physical offset.
Empty components after it contribute no support. This constructs (1)
for the entire guarded transformation as well, closing the new family
under further guarded recursion.

The resulting query graph is well founded by width for these guard and
forest subqueries. Ordinary same-width iteration consumes positive time,
and paid state loops are handled exactly. Finite resource caps can still
interrupt construction and return an unfinished query.

### A guarded canonical macro cannot skip the root

Throughout (5), the right suffix retains its positive mass n-m. The
canonical root has all mass in its first cell. It cannot occur inside
this guarded interval. Thus substituting the guarded profile into the
existing canonical macro loop preserves the first positive root return,
not merely some later return. The usual terminal-visit parity formula
then gives the physical pulse count on completed computations.

## 5. Implementation policy and accounting

The [implementation](reach_guard_profiles.py) provides `ReachProfileEngine`
and `VacuumGuardEngine`. Both retain the original full code/power API.
`before_contact` returns a full safe profile and its first-contact time
when present. The `.reaches` property expands the compact envelope only
for optional readout and independent verification; construction uses
compact records directly.

This variant extends the original completion/split engine. It does not
yet propagate reach envelopes through the later joint-floor, periodic-
prefix and coupled-reset implementations. The comparisons below concern
these complete implementations; they do not isolate the guard's cost
from the cost of losing those specialized accelerations. A combined
implementation could have a different tradeoff.

The default guard policy considers zero cuts at or beyond half width,
selects the smallest completed mass, and takes the rightmost cut with
that mass. It activates from width 12 and horizon 128, with guard horizons
at most 435. These are explicit finite experiment choices. The theorem
permits any cut and horizon meeting its hypotheses.

Nested guard attempts are disabled while a guard is being constructed
by default; ordinary smaller profile recursion still operates. A control
enables nesting, and the small-domain audit forces it below the default
thresholds. This policy limits unsuccessful probing, not mathematical
validity. The construction remains exact with nesting enabled.

Every probe, rejected guard, stopping macro, truncation, suffix power,
marker transformation and reach-record construction is charged. The same
engine and caches handle all recursive calls under one sweep, selected-
operation and record-reference budget. Live stopping tables and guard
forest references count against the record cap and are released on caps.
These units are not full bit complexity or resident memory bytes. A
capped canonical run reports only a completed outer endpoint and clock,
never an inferred period.

## 6. An actual multi-exchange block with a constructed guard

Take the first designated width-34 residual source from
[reset coupling](reset-coupling.md), advance it independently for 53
sweeps, and cut after position 19. The prefix has mass 22. Its completion
(4) is the smaller word

    (2,3,1,0,4,0,0,0,2,1,1,0,2,1,1,1,3,0,0,0,0,0).

The constructor obtains its first reaching time at position 19 as 174,
giving a safe interval of 173 sweeps. The deficient suffix factors into
widths (4,8,0,0). The exact full endpoint, every marker history, terminal
count and first-reaching envelope agree with independent scalar replay.

At the earlier controller cut after position 17, that interval contains
32 pulls, including 18 positive pulls with total payload 18, and 19 unit
emissions. These actual exchanges and their feedback are all absorbed
into the computed smaller completion. The transformation is not merely
a batch of zero-payload pulls or a supplied boundary history.

The complete guard and suffix construction uses 22,535 selected operations,
209 literal sweeps on smaller words, and 3,799 local gates. Literal replay
of the width-34 source would use 173 sweeps and 5,709 gates. The guard
itself makes 174 stopping macros; its clock is not obtained in logarithmic
or constant work. Thus the saving is in gate work from smaller states,
not an asymptotic compression of all underlying iteration.

This is a local control, not a complete canonical speedup. The entrance
state is obtained by a separately counted 53-sweep reference calculation;
it is not a free intermediate state in a claimed root counter.

## 7. Cold paired powers and complete counters

The [audit](reach_guard_audit.py) and
[saved result](results/reach-guard-profiles.json) use the matched caps of
2,000,000 sweeps, 300,000,000 selected operations and 200,000 record
references. They verify all 21 source hashes of the preceding coupled
baseline. The nineteen paired powers are freshly constructed with all
three engines; larger baseline counter costs are retained historical
measurements with matching source hashes.

| Nineteen cold powers | Selected operations | Local gates |
| --- | ---: | ---: |
| Ordinary engine with reach profiles | 1,249,205 | 237,840 |
| New finite-guard variant | 1,213,165 | 192,294 |
| Current coupled full-profile engine | 723,072 | 104,864 |

The guard variant modestly improves total work over the otherwise
unaccelerated reach-profile engine, but is worse than the stronger
coupled engine on **every one** of these nineteen controls, in both
selected operations and local gates. The observation interface alone
must not be presented as an improvement over the current counter.

For the two designated width-34, horizon-435 sources:

| Source / engine | Selected operations | Local gates |
| --- | ---: | ---: |
| A / ordinary reach profiles | 71,134 | 14,355 |
| A / finite guards | 62,410 | 11,248 |
| A / coupled profiles | 33,335 | 5,227 |
| B / ordinary reach profiles | 71,185 | 14,355 |
| B / finite guards | 60,819 | 10,953 |
| B / coupled profiles | 38,872 | 5,942 |

Enabling nested guard attempts increases selected work to 154,120 and
146,132, with gates 16,741 and 16,438. The default disables this extra
probing while retaining ordinary smaller-profile recursion. This is a
measured policy choice, not a complexity bound for either configuration.

All 33 completed canonical controls match the known counts and independent
scalar laps. The larger completed controls show the practical limitation:

| Canonical counter | Coupled selected ops | Guard selected ops | Coupled gates | Guard gates |
| --- | ---: | ---: | ---: | ---: |
| n=35, largest cut | 16,016,503 | 22,211,365 | 3,343,264 | 3,246,818 |
| n=50, largest cut | 37,676,346 | 79,886,561 | 8,086,679 | 13,961,292 |
| n=50, balanced cut | 34,366,371 | 72,232,382 | 7,377,179 | 12,840,165 |

At width 35, fewer gates do not offset the observer and guard construction
work. Both width-50 policies use roughly twice the selected work of the
coupled engine. All three hard deletion codes also complete correctly,
but cost 86,777,112 selected operations / 14,871,126 gates in total,
versus 39,850,902 / 8,213,913 for the coupled engine.

Both width-69 attempts reach the two-million-sweep cap. Their completed
outer clocks remain 68 and 439,841, with unfinished internal queries.
Their partial work totals do not establish complete-counter savings,
and neither supplies a period. No new canonical count is claimed.

### Independent correctness scope

Twenty-eight related tests pass. The audit additionally checks:

* All 2,055 Catalan states through width eight under both cut policies:
  8,220 full profiles and reaching envelopes per policy, 870 erodible
  codes and 1,185 shield certificates. Small controls force guards from
  width four and horizon two, including nested guard construction.
* All 2,806 initially unoccupied stopping thresholds on those states,
  at horizon 31. Every returned first contact and full safe profile
  matches independent simulation, including truncations inside macros.
* Every eligible small surplus-zero cut: 2,550 guard queries, of which
  940 admit at least two safe sweeps. Every accepted endpoint, marker
  history, terminal count and first-reaching envelope is checked.
* The nineteen cold powers, the 173-sweep block with independent flux
  accounting, all completed canonical controls, and every initial
  marker's deletion history on the three hard codes.
* A silent stopping query at horizon 10^50+13, solved by an exactly
  certified safe loop, and the first reaching time seven of position
  eight from R_8 at the same huge supplied horizon.
* Honest sweep, operation and record caps; cleanup leaves no live
  stopping/guard records, and incomplete counters emit no period.

Independent reference work totals 2,971,923 sweeps, 113,155,807 gates and
2,067,314 support-coordinate inspections. The separately instrumented
173-sweep flux check is recorded in its own ledger. All 24 audit source
hashes and three fixture hashes match. Exploratory dense-observer,
long-horizon-probe and policy trials are outside these cold audit totals.

## 8. What changed in the open problem

First contact is no longer an unspecified oracle for this zero-buffer
family: it is an exact member of a closed recursive profile interface.
That is the constructive result. The output stays polynomial in width
and logarithmic in represented time, and a real multi-exchange block
has a fully paid smaller-query reduction.

The remaining problem is its construction cost. The stopped completed
prefix can still walk many ordinary states or build expensive codes.
The new interface does not prove a controlled branching rate, shorten
every actual query, or remove the existing literal-iteration barriers.
Its tested whole-counter policy loses to the coupled implementation.

Keep the current coupled counter as the performance baseline. The next
concrete integration question is whether its paid prefix kernels and
deferred forest can supply the same first-reaching envelopes without
losing their existing savings. That needs exact range observations on
kernel intervals and observation ownership by the rightmost nonempty
tree, including times when the entire right forest is empty. Its costs
must remain shared and explicit.

Beyond that comparison, a useful new identity must compress the smaller
stopping computations themselves or derive their contact clocks
structurally. Merely broadening the guard search or tuning thresholds
would not supply the missing subexponential argument. The original
counting objective remains active and unachieved.

```sh
python -m unittest test_reach_guard_profiles test_erasure_profiles test_coupled_profile_counter test_reset_coupling test_deferred_reset_coupling
python reach_guard_audit.py
```
