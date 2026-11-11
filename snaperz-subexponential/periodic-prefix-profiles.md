# Paid silent-prefix compilation reduces actual long power computations

Several costly powers contain a short surplus prefix that evolves on
its own silent cycle. Discovering that cycle, checking every terminal
zero and retaining all its phases gives an exact arbitrary-time prefix
endpoint. The rest separates into ordinary Catalan factors at permanent
descending height crossings. No period, endpoint or cycle catalogue is
supplied to the counter.

This changes construction on the saved hard jobs. Including failed
probes, successful construction, recognition, storage and smaller powers,
selected work falls 4.15% and literal gates fall 4.29% relative to the
joint-floor counter. Both complete width-fifty policies improve by about
4%. Both width-sixty-nine attempts remain capped. The finite improvement
does not establish a subexponential bound.

## 1. A closed surplus-prefix certificate

Let x be Catalan, with width and mass n. Suppose its prefix q of width
k has mass M=k+s, with s>=0, and satisfies

    A_k^P q=q,          (A_k^t q)_last=0 for 0<=t<P.       (1)

Here A_k acts on a nonnegative word of arbitrary mass; q need not be
balanced. A certificate contains the P consecutive states and checks
every gate transition, including the closing one. If the first return
is used, P is primitive, although the endpoint identity only needs a
certified period.

The final coordinate is zero after every internal sweep, so its gate
against any right neighbor is inactive. Thus, for every t>=0,

    A_n^t x = A_k^t q || A_(n-k)^t x[k:].                 (2)

This is an ordinary product identity with arbitrary right mass. The
right word need not be Catalan by itself. The identity follows from
the complete local certificate and induction; it does not extrapolate
an observed quiet interval before the prefix returns.

The common prefix inequalities of q are preserved by its internal gates.
Appending s zeros gives a Catalan word u=q||0^s of width M. Those zeros
remain fixed because q stays silent, so its endpoint is supplied by
the same P-state table. This completes the prefix to the ordinary
domain without changing its mass or replaying the long power.

## 2. Recover ordinary smaller factors and the observations

Assume s>0. At cut k the full height H_k=M-k=s is constant. For
h=s-1,...,0, let m_h be the first cut to its right with height h.
The [height-locality proof](color-floor-profiles.md#2-permanent-crossings-of-each-lower-height)
shows that each m_h is permanent and its coordinate is zero. Put m_s=k
and write

    y_j = x[m_j:m_(j-1)-1],   j=s,...,1,
    z = x[m_0:].

The source and its endpoint are exactly

    x = q || y_s || 0 || ... || y_1 || 0 || z,
    A^t x = q_(t mod P) || A^t y_s || 0 || ...
                         || A^t y_1 || 0 || A^t z.        (3)

Each y_j and z is Catalan or empty. The widths of u,y_s,...,y_1,z sum
to n. Every other nonempty factor has width strictly below n; u is
answered directly by the compiled prefix table even if M=n. Formula
(3) therefore makes no same-width recursive call to solve the prefix.

The implementation currently applies this rule only to native
nonzero-color power queries left unsplit by the joint-floor rule.
For those sources, the first balanced prefix beyond cut two is the
whole source, and the only possible smaller initial markers have
length one or two. The new cuts end at that same balanced shield.
Consequently the full terminal count and full-marker events are zero.
The smaller markers have the established explicit codes

    C(1)=(1),     C(2,0)=(1,2),     C(1,1)=(2,3),

truncated at the requested horizon. The prefix's padded word has the
same small-marker property. This supplies the full profile interface,
including endpoint, elapsed time and terminal parity. The generic
endpoint identity (3) has wider scope than this observation shortcut;
no unproved general marker formula is used.

## 3. A bounded compiler, including unsuccessful construction

The current defaults are maximum prefix width B=12, maximum candidate
period P_max=64, and minimum requested power horizon 128. First use the
existing joint-floor split when it already produces smaller powers.
Only its unsplit positive-color factors receive the new search.

Scan zero-ending prefixes of widths four through B. Before simulation,
reject a candidate of mass M if

    M > 1+(k-1)(k-2)/2.

The existing [silent-capacity bound](terminal-cap-maximum.md) proves that
such a k-cell word cannot have a silent ordinary cycle. This test is
only a necessary condition.

For each remaining candidate, simulate its isolated gates until:

* a positive terminal coordinate occurs: the prefix is not silent;
* the initial state returns with only terminal zeros: retain the cycle;
* P_max sweeps finish without return: reject only this bounded kernel
  search, with no claim that the prefix eventually leaks.

Memoization records every visited phase, including failed probes. If a
probe leaks, all preceding phases on that isolated cycle are nonsilent.
If it fails to return within P_max, the primitive period of every visited
phase exceeds P_max, since the isolated fixed-mass sweep is a permutation.
Indeed, on a pair of total mass m, the local gate fixes left occupancy
zero and cycles the positive left occupancies 1,m,m-1,...,2.
Thus those phases cannot satisfy the current short-period search either.
A later probe stops as soon as it meets a recorded rejection. A stored
successful cycle already contains every one of its phases.

Every probe sweep, gate, key, cycle coordinate and lookup is charged.
Stored prefix entries and cycle references share the existing record
cap with ordinary profiles; live probe states also count against it.
All caps unwind the query/probe stacks without returning an invented
period or endpoint. A mathematical silence rejection and a bounded
kernel rejection are distinguished in the work ledger.

### The compiler's finite-state bound

For an outer input of mass n, every recursively generated Catalan factor
and every probed prefix has mass at most n. The number of nonnegative
words of width at most B and mass at most n is

    R(n,B) = sum_(k=1..B) binom(n+k,k)
           = binom(n+B+1,B)-1.                           (4)

On a completed run, every compiler sweep starts at a new prefix-memo
key. The current trace is distinct until return; each earlier completed
trace is memoized in full; encountering its rejection stops a new probe.
Successful cycles are also memoized in full. Therefore

    total prefix-certificate sweeps = prefix-memo entries
                                    <= R(n,B).           (5)

The same bound covers successful and unsuccessful probes. A run stopped
inside a live probe has at most one additional incomplete trace, and
its work is still charged by the execution caps.

The implemented mass prefilter gives a stronger bound. Put

    U_k = min(n, 1+(k-1)(k-2)/2),
    K(n,B) = sum_(k=4..B) binom(U_k+k-1,k-1).             (6)

Every retained key has terminal zero: after a leaking update the probe
stops before appending the new state. Its mass is conserved and at most
U_k. Stars and bars counts the possible remaining k-1 coordinates by
the summand in (6). Hence the entries in (5) are also bounded by K(n,B).
Since U_k=O(k^2), this is exp(O(B log(B+1))), independently of n.
For fixed B the accumulated compiler table is therefore bounded
independently of the outer length, although the bound is very loose.

The compiler's gates and stored coordinates are
O(B min(R(n,B),K(n,B))). Successful cycle payload references add at most
one reference per stored phase plus the number of cycles. Testing
candidate keys additionally costs O(B^2) coordinate work per eligible
power request, and a successful factorization pays for its full scans
and endpoint join. These are bounds on this compiler's table and fresh
probe work, not the number or cost of all recursive requests.

More generally the R bound is exp(o(n)) when B=o(n), by the binomial
bound. That does not imply a subexponential counter: no theorem ensures
that enough costly powers have such a prefix, or bounds the remaining
construction tree.

## 4. One actual 435-step query

The supplied test source is an actual width-34 power input inside the
saved width-50 erasure job:

    (3,3,0,0,3,1,3,1,1,1,0,0,1,1,1,1,1,3,1,1,0,2,0,0,
     1,1,0,0,1,1,1,1,0,0).

Its first twelve cells have mass sixteen and primitive silent period
thirty. The counter discovers that period from scratch, then answers
the leading endpoint by reducing 435 modulo thirty and recurses on the
remaining ordinary factors. Its cold totals are:

| Engine | Literal sweeps | Literal gates | Selected operations | Peak record references |
|---|---:|---:|---:|---:|
| Joint floors | 436 | 14,355 | 63,572 | 481 |
| Compiled surplus prefix | 99 | 685 | 6,417 | 92 |

The new total includes 31 prefix-probe sweeps: thirty to certify the
accepted cycle and one for a rejected smaller candidate. The complete
cycle is retained in the audit and independently verified with scalar
gates. It is not an input to the cold solver.

The [exploratory diagnostic](periodic_prefix_discovery.py) that selected
the test is separate, with its own
[saved ledger](results/periodic-prefix-discovery.json). A new query
observer reproduced all three joint-floor work ledgers exactly. Among
their long-power literal gates, repeated states covered about 12--15%,
so broadening state caches remained unpromising. Isolated-prefix probes
on the top twelve queries per job used 99,848 sweeps / 2,278,366 gates,
with a 1,000-sweep per-prefix cap. They identified short autonomous
prefixes on actual costly inputs. Those exploratory costs are not folded
into the cold counter's work, whose runtime compiler has no supplied
catalogue and uses the smaller explicit cap of 64.

## 5. Matched complete-counter and hard-code audit

Twenty-three tests pass with the color-floor, six-cell, surplus and base
profile suites. The new tests compare all Catalan states through width
eight under both power-cache settings and four horizons, exercise every
phase of the newly certified thirty-cycle with a different suffix at
time 10^30+7, distinguish a short-period rejection from actual leakage,
check cap cleanup and verify cold canonical controls.

The full audit retains the original domains, caps, policies and cold
starts: 2,055 small states under both cut rules; 35 canonical attempts;
three hard deletion codes; and three enormous-power controls. All 33
completed canonical counts and all hard codes agree with independent
references. In every completed run the recorded construction counts
satisfy (5) exactly.

| Hard code width | Joint-floor ops | New ops | Joint-floor gates | New gates |
|---:|---:|---:|---:|---:|
| 50 | 39,844,586 | 38,092,168 | 9,040,802 | 8,631,371 |
| 42 | 6,389,224 | 6,173,199 | 1,421,758 | 1,371,675 |
| 48 | 6,257,933 | 6,050,136 | 1,395,936 | 1,347,185 |

Their totals are 50,315,503 selected operations and 11,350,231 gates:
savings of 4.15% and 4.29% from joint floors, respectively. Relative to
the original profile engine, the savings are 14.58% and 18.68%. Literal
sweeps total 426,690, including 10,897 compiler sweeps. The compiler finds
69 cycles across the three cold runs and answers 148 leading powers,
representing 85,808 requested time units. That last number is a query
clock sum, not disjoint saved physical time.

| Complete canonical counter | Joint-floor ops | New ops | New gates |
|---|---:|---:|---:|
| n=35, largest | 15,987,652 | 16,002,231 | 3,343,264 |
| n=50, largest | 49,069,893 | 47,076,099 | 10,873,969 |
| n=50, balanced | 45,794,933 | 43,775,758 | 10,165,567 |

The n=50 policies save 4.06% and 4.41% of selected work. The n=35
control is slightly worse, so this is not a uniform speedup. All
construction and failed recognition remain included in these totals.

At n=69, largest cuts reach the 200,000-record cap at outer clock 68,
after 1,826,338 literal sweeps and 220,808,420 selected operations.
Balanced cuts reach the two-million-sweep cap at outer clock 439,841,
after 293,346,798 selected operations. Neither run returns a period.
The outer checkpoints are unchanged from joint floors.

Fresh matched references cost 1,689,559 sweeps / 55,860,809 gates. The
representative-query and certificate checks add 1,380 sweeps / 44,880
gates. Sixteen current source hashes and four fixture hashes are saved.
These are selected-operation ledgers, not a complete bit-work or memory
measurement; the record cap counts logical references.

## 6. Remaining obligation

The independent-prefix identity was already available. The new result
is a paid compiler that finds short surplus cycles on actual hard powers,
uses their clocks to bypass long-time endpoint construction, and has a
bounded accumulated table cost. It is broader than the preceding fixed
analytic-wave recognizer, while retaining exact ordinary child problems.

This still leaves most long queries unresolved. Increasing the prefix
width or period cap without a coverage argument would only move cost
into a larger constructor. The next structural question is why the
remaining costly cores fail to expose a small autonomous prefix, and
whether their interacting boundary events admit a different exact
reduction. The subexponential counting objective remains open.

The [independent-cut follow-up](autonomous-cut-obstruction.md) now gives
an explicit native family on which the smallest proper silent prefix
retains the full period, and certifies large interacting components in
actual residual powers. It supplies a coverage limitation without
changing the counter's measured savings or proving a counting lower bound.

Implementation: [periodic_prefix_profiles.py](periodic_prefix_profiles.py).
Audit: [periodic_prefix_audit.py](periodic_prefix_audit.py).
Evidence: [results/periodic-prefix-profiles.json](results/periodic-prefix-profiles.json).

```sh
python -m unittest test_periodic_prefix_profiles test_color_floor_profiles test_six_cell_floor test_surplus_profiles test_erasure_profiles
python periodic_prefix_audit.py
python periodic_prefix_discovery.py
```
