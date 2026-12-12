# Exact fast forwarding for a typical subcritical bulk cell

There is an exact algorithm for a typical cell's value after a
binary-supplied time T and its occupancy-one count over times 0,...,T-1.
For every fixed rational geometric parameter 0<=q<1/2 its expected work is
sublinear in T. In the sufficient sparse regime

    16 q(1-q)<1,   equivalently q<(2-sqrt(3))/4,

the expected bit complexity is O(log(T+2)), including the exact count's
output. The input ensemble is the stationary geometric bulk law, using
the exact [pointed-block sampler](bulk-renewal.md). It is **not** the
canonical root at a supplied width.

The same renewal representation also proves zero metric entropy,
rational pure point spectrum, and an adding-machine description of
almost every orbit closure. These structural statements do not bound
any individual finite period.

## 1. Query a finite component without storing its orbit

The sampler supplies a Catalan block x of width M and an offset j in
x||0, where j=M denotes its permanent separator. For a separator,
the answer is identically zero. Otherwise advance x by I, counting
occupancy-one observations at j, until either T sweeps are completed
or x first returns. In the first case the query is already answered.

In the second case the discovered period p is primitive, because I is
a permutation and the test is the first positive return to the source.
Write T=ap+r with 0<=r<p. If v is the count in the complete lap, the
answer is obtained by replaying r sweeps from x and returning

    value=(I^r x)_j,   one_visits=a v+v_r.                  (1)

There are at most 2 min(T,p) literal inverse sweeps. Only the source,
current state and counters are retained. In particular, the method does
not enumerate or store the full Catalan state space or save a trajectory
whose length depends on T.

The bound p<=C_M<4^M supplies a small loop limit min(T,4^M), whose
binary length is O(M), even for an extremely large T. Once a return
is found, only division and multiplication involving T remain. Source
observations exclude the final endpoint, as in the pulse-count problem.
The sampled component is never rejected or truncated for being large.

## 2. An unconditional expected-work bound

Put z=q(1-q), lambda=4z<1, and c=1-2q. The known typical-cell width law is

    Pr(M=m)=c binom(2m,m) z^m <= c lambda^m.               (2)

This includes the size bias; a block sampled at a separator has a
different law. Let S be the algorithm's total number of literal sweeps.
For r in {0,1,2},

    E[M^r S] <= 2c sum_(m>=1) m^r lambda^m min(T,4^m).     (3)

For r=0 this bounds sweeps; r=1 bounds local gates; r=2 bounds a
conservative polynomial bit cost of those sweeps. The m=0 block costs
no sweeps, and the separator shortcut only decreases the left side.

For T>=1 put K=floor(log_4 T), a=4 lambda=16z. Splitting at K gives
an exactly computable rational upper bound

    B_r(q,T)=2c [sum_(m=1)^K m^r a^m
                   + T sum_(m>K) m^r lambda^m].           (4)

The remaining geometric tails have explicit rational forms. In
particular the r=1 tail is

    lambda^(K+1) [(K+1)/(1-lambda)
                    +lambda/(1-lambda)^2].

`expected_weighted_sweeps_bound` evaluates (4), including the entire
unbounded tail. It does not estimate the expected work from samples.

### Sparse inputs: a time-independent simulation budget

If a<1, replace min(T,4^m) by 4^m in (3). All three series converge.
For local gates a convenient bound is

    E[local gates] <= 2c a/(1-a)^2.                        (5)

For example it is 95/4 at q=1/20 and 420 at q=1/16, uniformly in T.
These are upper bounds, not fitted means. The expected sampler work
is finite, and every fixed polynomial moment of M is finite.

Within the simulation, occupancies have O(log(M+1)) bits and the loop
counter has O(M) bits, so O(M^2) bit work per sweep is a safe bound.
The division T divmod p and count multiplication use O(M log(T+2))
bit work by elementary arithmetic. Their expectation is O(log(T+2)).
The sampled state, loop and output use O(M log(M+1)+log(T+2)) bits.
Thus the entire exact query has expected O(log(T+2)) bit complexity
for each fixed rational q in the sparse regime.

### Every subcritical parameter still has a sublinear bound

If a>1, let alpha=log_4(a), so 0<alpha<1. Finite geometric sums in
(4) give

    E[M^r S] = O_q(T^alpha (log(T+2))^r).                  (6)

Consequently expected bit work is

    O_q(log(T+2) + T^alpha (log(T+2))^2),                  (7)

which is o(T). At the boundary a=1 the same elementary estimate gives
O((log(T+2))^3) bit work. The exact rational sampler implements rational
q; the boundary parameter itself is irrational and is only part of the
distributional bound, unless an exact Bernoulli oracle is supplied.

For general real q these are distributional work bounds; implementing
the component sampler requires an appropriate exact Bernoulli oracle.
The threshold a=1 comes from the worst-case Catalan period bound. It
is a sufficient regime for the linear-in-input-length result, **not**+a proved transition or divergence threshold for the true expected
algorithmic work. No lower bound on typical periods is assumed.

## 3. What this algorithm receives

`query_pointed` accepts a finite block, offset and binary time.
`sample_query` generates the containing component of a typical spatial
cell and applies that query. This is a generative stationary-bulk
calculation. It does not certify record separators using finitely many
reads of an arbitrary externally supplied infinite configuration.

The width law in (2) is essential. A canonical width-n input is one
particular block, with no averaging over M or shape. On that input
the constructor can still use a full p_n-sweep lap, followed by a replay.
Nothing here proves a subexponential canonical period algorithm.
The method computes occupancy-one visits at the marked cell; it does
not identify these with physical pulse counts for a general bulk cell.

## 4. Zero entropy of the subcritical bulk dynamics

The renewal theorem gives almost-sure periodic histories for every
finite spatial window, and the stationary bulk map is invertible
almost surely. Take any finite-valued observation f of a finite window;
clipping occupancies at a finite cutoff provides such observations.
Let E_K be the invariant event that its complete history has period
at most K. Then Pr(E_K) tends to one.

For an observation alphabet of size b, there are at most
sum_(r=1)^K b^r periodic names on E_K. A length-T name therefore has
Shannon entropy at most

    log 2 + log(sum_(r=1)^K b^r) + Pr(E_K^c) T log b.

Divide by T, then let T tend to infinity and K tend to infinity. Every
finite-window finite-valued observation has entropy rate zero. These
partitions generate the bulk sigma-algebra, so the full measure-preserving
system has Kolmogorov--Sinai entropy zero for every q<1/2.

This proof does not require bounded periods, finite expected periods,
or the sparse condition a<1. At q=1/2 the [record argument](critical-records.md)
also proves zero entropy, without permanent separators.

The [bulk entropy extension](bulk-entropy.md) proves zero temporal entropy
below density one without independence, under joint stationarity and
spatial ergodicity. It also constructs correlated mixing laws with positive
entropy at every density above one. Those constructions do not determine
the entropy of the geometric product law at q>=1/2.

## 5. Rational pure point spectrum

For a bounded local observable f, let E_K now mean that every renewal
block intersecting its window has width at most K. This event is
invariant, and Pr(E_K) tends to one. Every such block has period at
most C_K. Therefore f 1_(E_K) is invariant under the finite power
L_K=C_K! of the bulk time map.

Finite Fourier averaging decomposes f 1_(E_K) into eigenfunctions whose
eigenvalues are L_K-th roots of unity. As K tends to infinity these
truncated functions approach f in L^2. Bounded local observables are
dense in L^2, so roots-of-unity eigenfunctions span the whole space.
This proves rational pure point spectrum. The later
[universal-clock construction](universal-odometer.md#4-exact-bulk-point-spectrum)
proves that every root of unity occurs when 0<q<1/2. The invariant
renewal geometry also means the
system is not temporally ergodic when 0<q<1/2.

This extends the earlier [terminal-mixture spectral calculation](terminal-correlation-boundary.md)
to the entire subcritical bulk system. The factorial cutoff is an
existence argument, not a computational recipe for period queries.

## 6. Almost every orbit closure is the same infinite adding machine

Assume 0<q<1/2. Every specified finite Catalan block has strictly positive
probability at a separator, and successive blocks are independent.
Hence almost surely every such block occurs infinitely often. This holds
simultaneously for all blocks because the family is countable.

Let

    L_k = lcm{primitive periods of all Catalan cycles of width <=k}.

These integers are finite and L_k divides L_(k+1). They are unbounded:
the width-k canonical cycle has at least k distinct ramp states, so its
period is at least k and divides L_k. Define the inverse-limit group

    G = lim_<- Z/L_k Z,

with its operation of adding one to all compatible residues. This is
an infinite procyclic adding machine. Its definition does not depend on q.

For a typical initial bulk configuration, label its countably many
renewal components by their initial phases. A compatible element g of G
acts on each component by its residue modulo that component's period.
This defines a continuous map from G to configurations. It is injective:
if two residues differ modulo L_k, they differ modulo the period of at
least one cycle of width at most k, and a component with that period
occurs in the configuration. The corresponding component states differ.

Integer times are dense in G, since every residue modulo L_k is reached
by an integer. The map's image is therefore exactly the closure of the
time orbit. Compactness is valid despite unbounded global occupancies:
each spatial coordinate is confined to its own finite block's mass,
so this orbit closure lies in a product of finite coordinate sets.
The inverse bulk step is conjugate to addition by one on G.

Thus every finite window is periodic, while the full infinite
configuration is almost surely **not** periodic. If it had period T,
every component period would divide T, contradicting the unbounded L_k.
This strengthens the earlier statement that a common period need not
exist. The later [universal odometer theorem](universal-odometer.md)
identifies G with the full profinite completion of Z: traveling waves
supply all prime powers except three, and the two-packet family supplies
exact periods 3^a for every a>=3. It proves d divides L_(4d), without
providing a cheap constructor for the full L_k.

## 7. Verification and scope

`bulk_power.py` implements the exact query and rational bounds.
`test_bulk_power.py` checks every small pointed state against independently
stored cycles, source-count conventions, huge binary times, geometric
tail identities and exactly weighted ensemble work. The sampler remains
uncapped. The proofs above supply the unbounded-width and asymptotic
claims; finite experiments only validate their implementation.

The [independent audit](results/bulk-power.json) checks 121256 exact
queries on all 17577 pointed sources through width eight, using forward
cycles to verify the inverse queries. It also evaluates 36 exactly
weighted partial-ensemble sums against bounds that include the full
unbounded tail, and 105 rational work bounds up to time 10^120.

There are 1930 uncapped sampled queries at parameters from zero through
49/100. Their largest component has width 6776; it is processed at its
requested finite horizon without dropping the sample. Sparse queries
include times beyond 10^120. These samples validate implementation,
not the asymptotic expected-work theorem.

A cold canonical width-50 query is included as a scope control. It
discovers p_50=439822 by that many literal inverse sweeps, then replays
131705 sweeps for time 10^120+317. Independent forward terminal data
verify its endpoint and exact count. The averaging theorem has supplied
no speedup for discovering this canonical period.

The JSON records nine source hashes and separate constructor/reference
work. All sixteen tests in the combined suite pass, including six new
tests:

```sh
python -m unittest test_bulk_power test_bulk_renewal test_bulk_stationary
python bulk_power_audit.py
```
