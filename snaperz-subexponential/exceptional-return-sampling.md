# Uniform sampling after every minimum-clock case is removed

There is an exact sampler of the inverse section returns on which the
known minimum-clock rule fails. Its expected work is O(n) coordinate
operations, including rejected proposals and constructing the return
endpoint. No period or state catalogue is supplied. This strengthens
the [uniform section sampler](section-return-sampling.md): the retained
examples all require more than the proved minimum clock, rather than
merely having at least three trailing ones.

This is a source of exact research labels, not a canonical counter or
a claim that every retained example has a large clock. The canonical
distribution remains separate. In particular, a successful classifier
on these inputs does not solve the saved width-50 long waits.

Implementation: [exceptional_return_sampling.py](exceptional_return_sampling.py).
Tests: [test_exceptional_return_sampling.py](test_exceptional_return_sampling.py).

## 1. A positive-density family of exceptions

Let S_n be the Catalan width-n states ending in one, let tau(x) be the
first positive inverse return to S_n, and let L(x) be the maximal trailing
run of ones. Set m(1)=1 and m(L)=2L-2 for L>=2. Define

    H_n = {x in S_n : tau(x)>m(L(x))}.

The [minimum-clock theorem](scalar-fibre-polynomial.md) decides H_n
exactly. For x=u||1^L, L>=2, membership holds precisely when I^j u
ends in one for some 1<=j<=L-2. The empty prefix never qualifies.
Thus every exception has L>=3. Testing requires at most L-2 inverse
prefix sweeps, with no evaluation of the unknown long return.

**Lemma.** Among targets with L=3, the exceptions are exactly

    v || (2,0,1,1,1),       v in C_(n-5).

Indeed the only tested time is j=1. A nonempty u ends in zero, and its
penultimate occupancy a is at most two. The final inverse gate produces
terminal one exactly when a=2. Deleting this balanced (2,0) suffix
leaves a Catalan prefix. The converse follows from the same gate.
Consequently H_n is nonempty for every n>=5, and

    |H_n| >= C_(n-5).                                      (1)

At smaller widths there are no exceptions. The lemma is a subset
certificate, not a characterization of exceptions with longer runs.

## 2. Rejection sampling costs less than sixteen proposals in expectation

Sample uniformly from

    P_n = {v||1^3 : v in C_(n-3)},

using the existing exact cycle-lemma sampler. Test membership in H_n;
repeat when the minimum-clock test succeeds. Every element of H_n is
in P_n, so the first accepted source is exactly uniform on H_n.

By (1), its acceptance probability alpha satisfies

    alpha >= C_(n-5)/C_(n-3) > 1/16.

The expected number of proposals is therefore at most
C_(n-3)/C_(n-5)<16. The construction does not restrict the answer to
the displayed fixed-suffix family: longer trailing runs are included
with their correct conditional weights.

The predicate also has linear expected cost per proposal. With
r=n-3, a uniform proposal has L=3 plus the trailing-one run of a
uniform C_r state. Hence

    E[L-2] = (sum_(j=0)^r C_j)/C_r <= 2,       r>=2.         (2)

The inequality follows from C_j>=2 C_(j-1) for j>=2, starting with
C_0=C_1=1. Each predicate sweep costs O(n), and source construction
also has expected O(n) coordinate work. For independent repeated
proposals, expected total cost is expected single-proposal cost divided
by alpha; cost need not be independent of acceptance within a proposal.
Thus rejected candidates are included in the O(n) bound.

The return-tower identity from the preceding sampler gives

    sum_(x in S_n) tau(x) = K_n <= C_n,

where K_n counts states on cycles meeting S_n. Therefore

    E_(uniform H_n)[tau] <= C_n/|H_n|
                         <= C_n/C_(n-5) < 4^5 = 1024.       (3)

Literal construction of the accepted endpoint consequently costs
O(n) coordinate work in expectation too. Straightforward expected bit
work and random-bit usage are O(n log(n+1)). Live configuration storage
is O(n log(n+1)) bits; recording an uncapped proposal counter additionally
uses O(log(number of proposals)) bits, with bounded expected size.
These statements concern fixed n and this sampling distribution.

Each completed label has its exact endpoint, clock, one positive-time
terminal visit and parity one. The certificate includes the trailing
run and the first inverse prefix hit that proves nonminimality.

## 3. Caps preserve the distinction between source selection and labels

With proposal cap M, the probability of no accepted source is at most

    (1-C_(n-5)/C_(n-3))^M <= (15/16)^M.

Conditional on selection within that cap, the source is still uniform
on H_n: summing the same geometric acceptance factors gives equal
probability to every accepted state. A selection failure reports no
source, clock or endpoint.

With return cap B, conditional on source selection, the probability
of a censored label is at most

    min(1, C_n/(C_(n-5)(B+1))).

A censored record retains its source, exact state at time B, and lower
bound tau>=max(B+1,m(L)+1); it has no exact clock or return endpoint.
Do not discard censored labels and call the completed set uniform.
Setting both caps to None gives the theoretical uncapped sampler.

Example:

    python exceptional_return_sampling.py --width 512 --samples 100 --seed 17

## 4. The limiting exception density exists and is computably enclosed

Write N_k(m) for the number of C_m states with k consecutive terminal
zeros, including time zero. Include the empty state, whose bit is zero.
Forward and inverse zero-window counts agree by stationarity.

The targets with L=1 number C_(n-1)-C_(n-2). For L=k+1>=2,
minimum-clock targets are exactly u||1^(k+1) where u contributes to
N_k(n-k-1). Its terminal zero ensures that the trailing run is maximal;
an empty u accounts for the all-one target. These cases are disjoint.
Thus, for n>=2,

    |H_n| = C_(n-2) - sum_(k=1)^(n-1) N_k(n-k-1).          (4)

Let Q_k(z)=Q_(0^k)(z) be the already proved terminal-window polynomial,
so sum_m N_k(m)z^m=C(z)Q_k(z). Fixed Catalan coefficient ratios give

    N_k(n-k-1)/C_(n-1) -> 4^(-k) Q_k(1/4).

The omitted terms k>K are minimum targets with at least K+2 trailing
ones. Their total is bounded by C_(n-K-2); after division by C_(n-1),
the limiting upper bound is 4^(-K-1). This justifies passage to the
infinite sum and proves

    h = lim_(n->infinity) |H_n|/C_(n-1)
      = 1/4 - sum_(k>=1) 4^(-k) Q_k(1/4).                 (5)

In particular, putting h_K=1/4-sum_(k=1)^K 4^(-k)Q_k(1/4),

    max(1/256, h_K-4^(-K-1)) <= h <= h_K.                 (6)

The error also follows from Q_k(1/4)<=3/4, since a zero window is
contained in the single-zero event. Ten finite cone constructions give

    3091488973/549755813888 <= h <= 3091620045/549755813888,

an interval approximately [0.005623386, 0.005623624]. Thus about
0.56234 percent of the full section is exceptional in the large-width
limit. The proposal acceptance probability converges to 16h, about
0.08998; its expected number of proposals converges to about 11.11.
This is a proved limit of an exactly decidable predicate. It does not
exchange a limit with the unbounded return clock, or prove convergence
of its conditional mean.

The density constructor charges each finite cone and shares its caps
across all horizons. Its worst-case dependence on K is still exponential;
the O(n) sampling bound neither calls this constructor nor requires h.

## 5. What the width-50 probe resolved

The two saved 1,402-sweep targets have a common suffix of width 26
after their first 24 cells. Their standalone balanced prefixes first
reach inverse terminal one at times 1,408 and 1,412. The common suffix
has its own first return at time 1,402. The existing independent-prefix
rule therefore explains both identical clocks and suffix endpoints.
This is an instance of the earlier block rule, not a new temporal
compression. The construction and independent full trajectories are
charged in the accompanying audit. The 293,552-sweep gap remains open.

The useful next experiment is to propose exact endpoint/clock identities
on these uniformly sampled exceptions, and test surviving identities on
the saved canonical gaps. Generic sample accuracy is still insufficient.

## 6. Reproducible checks

The [audit](results/exceptional-return-sampling.json) constructs all
82,499 states through width eleven and checks the predicate against
actual inverse gaps obtained from independently traversed forward cycles.
It checks all 23,714 section targets, including 361 exceptions, and
verifies the exact count formula (4). Reference construction costs
82,499 sweeps and 791,386 gates. Predicate work is separately charged.

All 33,094 bridges at proposal-prefix widths two through eight are
decoded and filtered. Every accepted source has exactly 2m+1 preimages,
and the accepted set equals the independently identified exception set.
This checks the exact conditional distribution without a statistical fit.

The seeded sampler constructs 432 labels at widths 16, 50, 128, 512 and
4,096. All complete within the chosen caps of 256 proposals and 5,000
return sweeps. There are 4,063 proposals, 3,631 minimum-clock rejections,
5,357 predicate sweeps using 2,364,509 gates, and 7,235 return sweeps using
3,243,633 gates. Source construction uses 3,695,893 bridge bits and
54,365,392 random bits. Independent return replay charges another
7,235 sweeps and 3,243,633 gates. Finite observed costs do not prove
the expectation theorem; Sections 1 and 2 do.

The ten-horizon density construction uses 62,946 attempted frontiers
and 515,764 inverse gates. Its exact rational interval is saved, along
with every zero-window polynomial. Shared-budget failure reports the
cumulative construction work, including previously completed horizons.

The width-50 block explanation costs 4,222 smaller sweeps and 99,910
gates; the two independent full-state controls cost 2,804 sweeps and
137,396 gates. This illustrates fewer gates but no new saving in elapsed
leaf clock. The largest saved canonical gap is linked by source hash
and its exact exception certificate; it is not recomputed in this audit.

Separate forced controls verify source-selection failure and censored
return output. Six focused tests and the preceding related tests pass.
Source hashes, seeds, complete work ledgers and selected hard examples
are retained in the artifact.
