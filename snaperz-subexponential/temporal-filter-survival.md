# Eternal survivors of weak filters, and the exact escape-horizon criterion

**Unconditional obstruction.** At every width n=16q, q>=1, at least
34^q noncanonical states survive every individually sound filter of one
consecutive triple, at every sweep time. They form 34^(q-1) distinct
cycles. Arbitrarily many time checks, randomized choices of tests, and
arbitrary nonlinear functions of those triples cannot remove them.

Consequently the [automatic temporal-window constructor](lax-filter-cascades.md#5-automatic-construction-for-short-time-window-chains)
cannot isolate the canonical orbit with span w<=3 at these widths, for
any horizon h. Its completed domain has at least p_n+34^q states. Such
filters alone cannot supply a subexponential-size sound superset either.

**Scope.** This exponential family is nonerodible. For n>16 it also fails
the existing sixteen-zero suspension filter. It does not obstruct a
combined erodible-suspension predicate, wider windows, distant-coordinate
features, or joint histories that compare values across time. It is a
membership and survivor-cardinality obstruction, not an exponential
lower bound for implicit counting or for p_n.

Separately, a finite erodible 32-cycle at width fourteen survives every
adjacent-pair test forever. There is no all-width erodible lift here.

## 1. An exact criterion for whether more time checks can help

Fix a width n and span w. Let O be the canonical orbit, let
T_i={x[i:i+w]: x in O}, and define the narrowest sound window domain

    B_w = {x in C_n: x[i:i+w] in T_i for all i}.

For any x in B_w, define its escape time

    e(x) = min{t>=1: A^t x not in B_w},

or infinity if it never leaves. Because A is a permutation of a finite
set, the infinite-survival set K_w is exactly the union of complete A
cycles contained in B_w. There are no trajectories that merely converge
to such a cycle from outside it.

**Criterion.** O has a span-w temporal-window representation with checks
at times 0,...,h if and only if

    K_w = O,             max_(x in B_w minus O) e(x) <= h.       (1)

An empty maximum is zero. If K_w contains another cycle, no finite h
works. Otherwise the maximum in (1) is the smallest possible horizon.

To prove the criterion, every sound window table must contain T_i.
Therefore every sound chain accepts all states passing the T_i tests at
those times. Using the T_i themselves attains that smallest intersection.
A point in B_w passes times 0,...,h exactly when e(x)>h; points outside
B_w fail at time zero. This proves both directions. Allowing different
sound tables at different times does not improve the minimum, since each
must still contain T_i.

This criterion is diagnostic: obtaining T_i from an already enumerated
orbit still pays for the orbit. It does not replace the orbit-free
constructor or supply an asymptotic bound.

### Exact finite computation

For an explicitly supplied finite B, compute A(x) for each x in B.
Initially mark states with A(x) outside B with escape time one. Propagate
the marks backwards, increasing the time by one at each step. Injectivity
gives at most one predecessor in B, so the marked components are paths;
the remaining components are complete cycles. This takes |B| sweeps and
linear graph work after B has been enumerated. The total gate cost is
(n-1)|B|, plus enumeration, table construction, and bookkeeping.

If N_t is the number of points with escape time t, then the exact count
passing checks 0,...,h is

    |K_w| + sum_(t>h) N_t.                                     (2)

The implementation checks this formula against independently followed
trajectories. A state-count threshold or enumeration cap gives no
conclusion about the uncomputed kernel.

## 2. A 34-state finite certificate

Let

    C_0 = 1^9 || (3,1,3,0,0,0,0),
    C_t = A_16^t C_0.

Literal integer sweeps verify these finite facts:

1. C_0,...,C_33 are distinct, and C_34=C_0.
2. Every C_t is Catalan and ends in two zeros.
3. Let B_s=A_16^s(1^16), for 0<=s<=178. Every B_s with s>=1
   ends in zero.
4. For every t and each internal triple position i=0,...,13, there is
   s<=178 with C_t[i:i+3]=B_s[i:i+3].
5. For every t, both (0,0,C_t[0]) and (0,C_t[0],C_t[1]) occur at the
   corresponding boundary positions of B_s||B_s, for some s<=178.

The [certificate implementation](temporal_triple_obstruction.py) replays
34+178 sweeps, or 3,180 gates, and records a matching canonical phase for
each of the 544 internal and boundary queries. The
[saved artifact](results/temporal-filter-survival.json) contains the entire
short cycle and every matching phase. These are exact finite identities;
they do not rely on numerical optimization or a conjectured period.

## 3. Independent blocks give exponentially many permanent false positives

For q>=1, define

    F_q = {C_(a_1) || ... || C_(a_q): a_j in Z/34Z}.

Every word is Catalan because it is a concatenation of balanced Catalan
blocks. Distinct phase vectors give distinct words, so |F_q|=34^q.

Block boundaries stay inert: after each block's internal sweep its last
coordinate is zero, so the following boundary gate does nothing.
Consequently

    A_(16q)(C_(a_1)||...||C_(a_q))
       = C_(a_1+1)||...||C_(a_q+1).                             (3)

Thus F_q is invariant. Every state has primitive period 34, because even
its first block has that primitive period. There are 34^(q-1) cycles.
Every word ends in zero forever, whereas the canonical cycle contains
1^(16q). Hence F_q is disjoint from the canonical orbit. It is also
nonerodible: terminal deletion never occurs. The maximum head over the
base cycle is twelve, so for q>1 these cycles cannot meet the sixteen-zero
section, which requires a head at least seventeen.

The canonical block identity needed for the local matches is equally
direct. Starting from all ones, fact 3 makes every block boundary inert
through step 178. Therefore

    A_(16q)^s(1^(16q)) = (B_s)^q,           0<=s<=178.           (4)

These are genuine canonical states since 1^n=A_n^(n-1)R_n.

A triple inside one C-block matches (4) by fact 4. A triple crossing a
block boundary is either (0,0,C_(a_j)[0]) or
(0,C_(a_j)[0],C_(a_j)[1]), independently of the preceding block's phase,
and matches (4) by fact 5. Every triple of every F_q word therefore has
a canonical witness at the same position. The witnesses may have
different phases; a single-time local filter has no way to require them
to agree.

Any individually sound function of one such triple must accept its value.
Equation (3) makes the same statement true at every positive or negative
sweep time. Random or adaptive choices among these individually sound
tests do not help: every available test accepts every F_q state. This
proves the obstruction in the introduction. Spans one and two are
included because their observations are projections of triples.

The survivor count is

    34^(n/16) = 2^((log_2 34)n/16),

independently of any unknown growth rate of p_n. A small symbolic formula
can count this family, so its large cardinality must not be confused
with a lower bound for every implicit counting algorithm.

## 4. Erasable states can also survive pair filters forever

At width fourteen, take

    z = R_4 || R_4 || R_2 || R_4
      = (4,0,0,0,4,0,0,0,2,0,4,0,0,0).

Its A-cycle has primitive period 32, while the canonical period is 198;
the cycles are disjoint. Every adjacent pair at every phase of this
32-cycle occurs at that position on the canonical orbit. The finite
certificate records all 32*13 matching phases.

The state z is erodible by the root-concatenation theorem, independently
confirmed by a 52-step erasure run. The established erasure invariant
makes its entire A-cycle erodible. Thus adding erodibility does not repair
adjacent-pair filters at this width, regardless of how many times they
are checked. This is a finite example, not an asymptotic barrier for
methods that can handle finitely many small widths separately. It does
not involve the sixteen-zero suspension, which is unavailable at n=14.

## 5. Finite horizons and the cost of waiting for a violation

The exact kernel calculation gives the following profiles. Each allowed
table comes from a complete reference orbit; each completed profile
enumerates its whole represented domain.

| n | w | Initial domain | Eternal survivors | Minimum exact horizon |
|---:|---:|---:|---:|---:|
| 13 | 2 | 12,206 | 129 | 48 |
| 14 | 2 | 26,837 | 330 | impossible |
| 15 | 2 | 182,867 | 225 | 123 |
| 16 | 3 | 12,682 | 566 | impossible |
| 16 | 4 | 3,027 | 466 | 33 |
| 18 | 4 | 8,114 | 468 | 43 |
| 20 | 4 | 19,014 | 470 | 434 |
| 20 | 6 | 3,223 | 470 | 406 |
| 24 | 4 | 192,844 | 942 | 454 |
| 24 | 6 | 16,917 | 942 | 403 |

The apparent adjacent-pair success through n=13 fails at n=14. The
span-three failure at n=16 is part of the infinite family proved above.
At widths 20 and 24, the witnesses attaining the listed finite horizons
are independently verified erodible and inside the sixteen-zero
suspension. Those lower bounds on the required horizon therefore survive
both baseline filters. They are finite bounds, not an asymptotic
impossibility theorem for the promising parameter regime.

At width 32, spans four and six have initial domains of 92,186,010 and
1,385,776 states. Both exceed the audit's 300,000-state threshold, so
their kernels were not computed. No claim of eternal survival or exact
isolation follows from those rows.

## 6. Better next target: joint temporal patterns on the reduced section

Separate allowed-value checks lose correlations between times. A small
verified countercontrol demonstrates this distinction. On the width-16
quiet cycle, the eleventh coordinate at phases 13,14,15,16 is

    (1,1,4,3).

That four-value word never occurs at the eleventh coordinate on the
canonical cycle, including across its cyclic boundary. Every unary word
of length at most three occurring anywhere on the quiet cycle *does*
occur canonically at the corresponding coordinate. Thus a short joint
temporal predicate can distinguish a cycle that survives arbitrarily
many separate triple-value tests. This is verified at width sixteen;
no all-width claim about the word is made.

The next useful feature family should retain such temporal correlations,
preferably on the actual induced section map, where one return can replace
hundreds of physical sweeps. It should be tested on erodible states inside
the certified suspension and on survivors found adversarially. The
existing infinite triple obstruction is already rejected by those
baseline filters, so extending it without controlling that promise is
not the primary constructive task.

A concrete compiler candidate is a table of joint space-time patches:
the values in w consecutive coordinates at times 0,...,h. Sweep
constraints can be written column by column using one carrier per time
layer. Guessing a full column of all time layers and checking the local
gate equations avoids the triangular memory needed by naively buffering
a staggered pipeline. Only complete consistent diagrams should count;
the deterministic sweep makes the completed time layers unique for each
input state. This proposal is now implemented and proved in the
[joint-history constructor](joint-history-constructor.md). It generates
the extra image layer directly and bounds counting, image projection,
and root-seeded closure together by exp(O(w(h+1) log(n+1))). The missing
condition is a subexponential canonical patch-area bound. The induced
section map, including its variable exchange step, still needs its own
symbolic compiler; the implemented theorem concerns ordinary sweeps.

## Reproduction

```sh
python -m unittest test_window_survival test_temporal_triple_obstruction test_temporal_window_filters test_lax_filter_cascade
python temporal_survival_audit.py results/temporal-filter-survival.json
```

The [audit](temporal_survival_audit.py) saves 26 finite profiles, the full
triple and erodible-pair certificates, six independently replayed block
lifts through width 1,040, the joint-time countercontrol, explicit
construction and enumeration work, caps, and source hashes. The tests
independently enumerate all 1,156 two-block phase pairs, compare finite
kernel counts with literal trajectories, and check multi-block dynamics.
The all-width conclusion follows from (3)--(4), not extrapolation of
those finite lifts. The unrestricted subexponential counting goal remains
open.
