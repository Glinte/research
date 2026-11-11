# Completion rotation and the number of balanced prefixes

**Follow-up:** the [particle-pump family](particle-pump-completion.md#4-a-new-unbounded-winding-family)
now proves unbounded winding. At width 14+21k it has ordinary period 21,
one completion fixed point, winding 3k+2, and b_*=3k+3 for k>=1. The
general bounds below remain valid and are asymptotically sharp on this family.

The completion map has a useful connection to monotone circle dynamics.
This extends the one-lap theorem beyond the canonical orbit and explains
why foreign erodible cycles can have several completion cycles or wind
more than once. It does not evaluate the long completion clocks faster.

Let C be an erodible ordinary orbit of width n and primitive period p.
Write x_t=A^t(x_0), H_t=H(x_t), and B(x)=A^H(x)(x). Let b(x) be the
number of nonempty balanced prefixes of x, including x itself, and put

    b_* = min_(x in C) b(x).

**Theorem.** There are positive coprime integers q,w such that every
directed B cycle in C has exactly q steps and total ordinary clock wp.
If there are r such cycles, then

    r*w <= b_*,                                          (1)
    H(x) <= b(x)*p for every x in C.                      (2)

The minimum-prefix quantity in (1) need not be computed to use a
certificate: any visited state with b(x)=b supplies r*w<=b. In particular,
one state with no proper nonempty balanced prefix forces r=w=1. Such a
state will be called prime here. This is a condition on Catalan
concatenation, not on its integer coordinates.

## 1. The circle-map connection and the common winding

The established marginal identity gives the integer lift

    f(t)=t+H_t,
    f(t+1)-f(t)=omega(x_(t+1))>=0,
    f(t+p)=f(t)+p.                                       (3)

Linear interpolation and rescaling by p turn f into a continuous
nondecreasing degree-one circle-map lift. Thus completion dynamics is
a finite invariant subset of a monotone circle map. Common rational
translation numbers and the common primitive period of periodic orbits
are classical here; see Theorem 14.10 in
[Milnor's notes on rotation numbers](https://www.math.stonybrook.edu/~jack/DYNOTES/dn14.pdf).
The following elementary proof records exactly what is needed without
assuming that B is invertible on its entire domain.

On a B cycle of length q, write its positive total clock as wp. Its
lifted orbit has average displacement wp/q per B step. For any two
integer starting phases, translate one by a multiple of p to place it
between the other and its p-translate. Monotonicity and (3) keep their
iterates between the same bounds. Their average displacements therefore
agree. Hence every B cycle has the same ratio w/q.

This ratio is reduced for a primitive B cycle. List its lifted phases
in increasing order as ...,y_-1,y_0,y_1,..., with y_(j+q)=y_j+p.
On this set f is an increasing bijection: a collision would contradict
the cyclic permutation on the finite B orbit. Every increasing bijection
of this integer-indexed list is an index shift. If f(y_j)=y_(j+s), then
f^q(y_j)=y_j+sp, so s=w. A shift by w acts transitively on q indices
exactly when gcd(q,w)=1. Equality of the reduced ratios now proves that
all B cycles have the same q and w.

The normalized lift's translation number is w/q; the usual rotation
number is its residue modulo one. Retaining the translation number is
essential here: a fixed completion point can have w=2 rather than w=1.

## 2. Balanced prefixes bound the winding and multiplicity

Use the cyclic erasure marker from the completion theorem. At ordinary
phase t its allowed values are the positive balanced-prefix lengths k
of x_t. After y=A(x_t), update

    k' = k - 1[y_(k-1)>0].

If k'=0, record a completion and reset k to n. The marker always remains
a positive balanced-prefix length after this reset. The update is a
deterministic finite map on pairs (ordinary phase, marker length).

A primitive B cycle lifts to a marker cycle of length wp physical ticks.
This marker period is primitive: an earlier repeated phase and marker
would make all subsequent completion events repeat earlier, giving an
earlier B return. Every ordinary phase occurs exactly w times in this
marker cycle, at w distinct marker lengths. Different B cycles have
disjoint marker cycles, because intersecting deterministic cycles are
the same cycle and hence have the same future completion events.

At each ordinary phase there are only b(x_t) allowed marker lengths.
The r completion cycles therefore occupy r*w distinct slots there.
This proves (1). These slots are an actual packing of balanced-prefix
markers, rather than an assumption about the displayed clock values.

For (2), start the erasing marker at full width and do not reset it after
emptying. Examine it whenever the ordinary state returns to x, at times
0,p,2p,... before erasure finishes. Its positive values belong to the
b(x) balanced-prefix lengths of x and must strictly decrease from one
visit to the next. Equal values would repeat the same nonempty eroding
prefix forever, contradicting erodibility. At most b(x) full laps can
therefore elapse before it empties.

## 3. A prime-state dichotomy, without an erodibility promise

Let z be any prime Catalan state, and let p be its ordinary period.
Exactly one of the following holds:

* the entire ordinary cycle has terminal coordinate zero, and G never
  deletes a cell on that cycle;
* z is erodible and H(z)<=p.

To prove this, run G from z while retaining its prefix in the ordinary
trajectory. If there is no deletion in the first p ticks, G^p(z)=z and
the cycle is permanently silent. If there is a deletion, then at time p
the retained prefix, if nonempty, would be a proper balanced prefix of z.
There is no such prefix. It must have emptied by then. Erodibility is
invariant along the ordinary cycle, so the second case covers that whole
cycle. A prime state alone is not a termination certificate: the silent
case really occurs, for example at (2,2,0,0).

In the erodible case (1) forces a unique completion cycle with winding
one. More precisely, B(z) belongs to that cycle. Indeed every reset-marker
trajectory passing through the ordinary state z has marker n. The lifted
state (z,n) returns after p ticks, so its first future completion is
already on the periodic completion schedule.

Consequently the existing completion-counter interface generalizes:
given a prime source z whose first completion succeeds, start at B(z)
and sum clocks and terminal visits until that anchor returns. The result
is the primitive ordinary period and one-lap terminal count of z's orbit.
This does not claim that this foreign orbit supplies the physical
canonical pulse count at its width. Literal completion evaluation still
costs p+H(z) sweeps.

## 4. Scope and examples

For x=(3,0,0,2,0), the ordinary period is five and B(x)=x with H(x)=10.
Its orbit has b_*=2, so r=1,w=2 gives equality in (1), and (2) is sharp
at x. The fixed point's normalized translation number is two, although
its rotation number modulo one is zero.

The width-five noncanonical orbit through z=(4,0,0,1,0) has period eleven.
This z is prime, so its completion cycle has winding one by the theorem.
Canonical membership was not needed for this conclusion.

There is also a width-ten orbit through (1,1,1,1,1,3,0,0,1,1) with period
28 and two completion fixed points. Here r=2,w=1,b_*=2, giving a different
sharp case of (1). Thus neither multiple cycles nor higher winding can
be excluded on the whole erodible domain.

The complete width-twelve audit also finds winding three: the state
(6,0,0,0,0,0,1,2,0,1,2,0) has ordinary period fourteen and is a completion
fixed point with erasure clock 42. Its ordinary orbit has b_*=3, again
attaining (1). That was a finite witness; the later particle-pump family
linked above proves unbounded winding.

This refines the domain on which weighted completion cycles give exact
ordinary periods. It gives no construction of H, no cheap way to find a
prime state on a supplied orbit, and no subexponential bound for q. The
saved first-deletion waits remain unresolved. The earlier sixteen-cell
return experiment already charges its inner work and does not remove
those waits; it is not repeated as a new shortcut here.

## 5. Charged implementation and verification

[prime_completion_counter.py](prime_completion_counter.py) checks that
its supplied source is prime, constructs the first completion anchor,
and follows its completion cycle. A successful seed query certifies the
erodible side of the dichotomy. All queries share one explicit physical-
sweep budget. A cap returns neither a period nor a termination conclusion.
The counter reports the ordinary period and terminal count, with no
physical pulse formula for a potentially foreign orbit.

The optional prime search performs literal sweeps with a prefix scan at
each state. It can report a found prime, a full cycle containing none,
or a budget exit. Search work is additional to the completion counter.
No claim of a cheap prime-state constructor is made.

Four new tests cover every prime Catalan source through width eight,
the foreign and silent prime examples, search failure, and budget and
validation behavior. All sixteen tests pass with the completion-counter
and paired-erasure suites. The independent scalar gate implementation
checks their ordinary periods and terminal counts.

The [complete-domain audit](results/completion-rotation.json) enumerates
all 290,511 Catalan states through width twelve, partitioned into 5,496
ordinary cycles. Their 475 erodible cycles contain 68,630 states. All
common-period, coprimality, winding, clock-bound, and prime-anchor claims
pass. The audit explicitly walks each cyclic marker lift, checking that
it has wp distinct lifted states, exactly q completions, and disjoint
marker slots at each ordinary phase. This adds 68,996 marker updates.
There are 292 erodible cycles containing a prime and 2,289 silent cycles
containing a prime; both branches of the dichotomy are checked.

The ordinary partition and the separately constructed erasure classifier
each use 290,511 sweeps and 3,079,518 gates. Prefix scans inspect 3,370,029
coordinates. Completion successors are obtained from the charged erasure
clocks, not from an uncharged catalogue.

The saved hard jobs give the following complete counts. Widths 42 and
48 are not canonical at their own width; the prime theorem supplies the
one-lap guarantee for them.

| Width | Sweeps to find a prime | Seed completion clock | Completion cycle steps | Ordinary period | Terminal visits |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 50 | 0 | 366482 | 3 | 439822 | 71672 |
| 42 | 1664 | 71436 | 11 | 228794 | 22386 |
| 48 | 70968 | 129722 | 5 | 540550 | 390 |

The width-48 completion cycle has clocks 104860, 130140, 104860, 70968,
129722. These sum to 540550, as independently checked by a fresh scalar
ordinary lap. Equal clock values are not treated as equal source states.

Across the three controls, prime search costs 72,632 sweeps and 3,403,720
gates; prefix scans and Catalan validation each inspect 3,476,492
coordinates. Completion counting adds 1,776,806 sweeps and 83,321,110
gates. The independent scalar references use 1,209,166 sweeps and
56,337,682 gates. Thus this implementation broadens the proved domain
but does not improve runtime over ordinary replay. Source and fixture
hashes are retained in the audit.

```sh
python -m unittest test_prime_completion_counter test_erasure_completion_counter test_paired_erasure_clocks
python completion_rotation_audit.py results/completion-rotation.json
```
