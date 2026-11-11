# Exact random return labels in linear expected work

An exact next-return label is cheap on a uniform random terminal-one
state, even though particular canonical returns can be very expensive.
This provides a constructor for experiments and candidate-identity
discovery without enumerating the Catalan domain or a complete orbit.

Let S_n={x in C_n:x_last=1}, and let tau(x) be its first positive
return time under A_n, or under I_n=A_n^-1. Both directions have the
same multiset of return gaps. Write K_n for the number of states on
cycles that meet S_n. Silent cycles are omitted from K_n.

**Theorem.** There is an exact uniform sampler for S_n with expected
O(n log(n+1)) random bits and O(n) arithmetic operations. Following
its state until the next section visit takes

    E[tau] = K_n/C_(n-1)
           <= C_n/C_(n-1) = (4n-2)/(n+1) < 4.             (1)

Thus an uncapped sample, including its exact endpoint, elapsed clock,
and terminal-visit parity, takes expected O(n) coordinate operations
and O(n log(n+1)) straightforward bit operations and working bits.
No period is supplied or discovered. The worst-case clock is still
allowed to be as large as C_n.

The proof is a finite return-tower count, together with the classical
cycle-lemma sampler for Catalan paths. The new use here is exact
Snaperz return-label generation with a uniform cost guarantee.

The [exceptional-return sampler](exceptional-return-sampling.md) now
removes every minimum-clock case while keeping exact uniformity on
the remaining targets and linear expected work. This uses the same
source sampler and tower identity, plus an explicit acceptance lower
bound. It includes all exceptional trailing-run lengths.

## 1. Counting return towers

On a cycle of length p that meets S_n in v states, its v consecutive
positive return gaps partition one complete lap. Their sum is p.
Summing over all such cycles gives

    sum_(x in S_n) tau(x) = K_n.                           (2)

The same argument works in reverse. A cycle not meeting the section
contributes neither inputs nor gaps. Since deleting the last one
bijects S_n with C_(n-1), its size is C_(n-1), proving (1).

Every sampled state has a finite positive return: it starts in S_n
and A_n is a permutation of a finite set. No erodibility assumption is
needed. The induced return map is a permutation of S_n, so the endpoint
of an unstratified sample is also uniform on S_n. Reversing an edge
recovers its source and its exact clock.

Each completed positive return has exactly one post-sweep terminal-one
visit, at its endpoint. Its pre-step count is also one, at its source.
Both conventions therefore give parity one for these individual edges.
This does not determine how many edges belong to the canonical cycle.

## 2. Uniform inputs without a Catalan table

To sample C_m, generate a uniform binary word of length 2m+1 with m
ones and m+1 zeros. With u ones and r total positions left, draw a
uniform integer below r and emit one exactly when it is below u.
Deterministic cases use no random draw. Exact rejection from unbiased
random bits implements each integer draw with fewer than two expected
attempts and at most ceil(log_2 r) bits per attempt.

Regard one as +1 and zero as -1. Rotate the word to start immediately
after the **first** occurrence of its global minimum prefix sum, then
remove the final down-step. The result is a Dyck word, decoded as
1^x_0 0 ... 1^x_(m-1) 0.

Here is the needed cycle-lemma argument. Write S_j for the original
prefix sums and r for their first minimum. Before wrapping around,
rotated proper prefix sums are S_j-S_r>=0. After wrapping, they are
S_j-S_r-1>=0 for j<r, since the minimum was first attained at r.
The final sum is -1. Conversely the unique good rotation must use
that cut. Each rotation class has size 2m+1: a nontrivial repetition
would force a common divisor of m and m+1. It therefore contains one
Dyck word followed by a down-step. Every Dyck word has exactly 2m+1
preimages, proving exact uniformity, not just asymptotic uniformity.

This is the usual cycle-lemma construction; see
[Dershowitz and Zaks, *The Cycle Lemma and Some Applications* (1990)](https://www.cs.tau.ac.il/~nachumd/papers/CL.pdf).
The argument above fixes the first-minimum convention explicitly.
Taking m=n-1 and appending one occupancy equal to one samples S_n.
Generation, rotation, decoding, and source validation all take linear
work. The implementation uses no list of C_m states, combinatorial
rank table, floating-point probabilities, or acceptance test on Dyck paths.

## 3. Stratifying toward harder inverse returns

For 1<=L<=n let S_(n,L) be the states ending in at least L ones.
Deleting those L ones bijects this set with C_(n-L). Thus sample a
uniform C_(n-L) state and append 1^L. Since all clocks are positive,
(2) also proves, in either time direction,

    E[tau | uniform S_(n,L)] <= K_n/C_(n-L)
                             <= C_n/C_(n-L) < 4^L.        (3)

For fixed L this retains linear expected work in n, with a larger
constant. For L=o(n), the stated expected work is subexponential in
n **for one random return label**, not for the canonical pulse count.
The ratio in (3) can be evaluated in L rational multiplications using
C_j/C_(j-1)=(4j-2)/(j+1), without materializing huge Catalan integers.

The existing [inverse fibre theorem](inverse-silence-counting.md)
gives tau>=2L-2 for L>=2 in the inverse direction. In particular L=3
removes the ubiquitous clocks one and two; it is an exact sampling
stratum, not a learned filter. It still contains easy clocks and does
not condition on canonical membership. For L>1 the next endpoint need
not remain in the same stratum.

## 4. Caps preserve censoring, not an exact label

The implementation permits an explicit sweep cap B. If no section
visit has occurred after B sweeps, it returns a censored record with

    elapsed=B, clock_lower_bound=B+1,

the exact current state, and zero partial terminal visits. It does not
return a clock or a first-return endpoint. Markov's inequality and (3)
give a per-sample bound

    Pr(censored) <= min(1, C_n/(C_(n-L)(B+1))).             (4)

The bound is over the specified uniform input law. It is not a
guarantee for each state or for a selected canonical input. Completed
records after censoring are conditioned on tau<=B. Discarding censored
records and calling the remaining labels an unbiased sample is wrong.
They must remain in a training/evaluation export as censored cases.

The mathematical uncapped algorithm has the expected bound (3). The
CLI retains a finite cap; reaching it provides a strict lower bound
and no exact label. Random draws, sampled coordinates, validation,
return sweeps, and local gates are recorded separately.

## 5. The Boltzmann return law and its scope

For the established Catalan Boltzmann mixture at 0<z<=1/4, write
Q(z)=Pr_z(the ordinary cycle never visits terminal one). Since
Pr_z(B_0=1)=z, the same tower count gives the exact identity

    E_z[tau | B_0=1] = (1-Q(z))/z.                        (5)

The empty state is silent and has mass 1/C(z). Since
1-1/C(z)=z C(z),

    E_z[tau | B_0=1] <= C(z) <= 2.                        (6)

Every nonempty silent cycle makes the first inequality strict. This
is a stationary-mixture identity. It is not obtained by interchanging
the large-width and long-time limits; convergence of finite terminal
windows alone does not justify convergence of their return-time means.
Nor does (6) give a finite-expected-work sampler of an entire critical
Boltzmann state, whose mean width is infinite. The implementation here
samples a fixed finite width and uses (1) or (3).

## 6. Relation to the canonical problem and the reflection probe

At width sixteen the canonical cycle has two section gaps, 436 and
30, giving mean 233. This exceeds the uniform-domain upper bound
62/17. There is no contradiction: canonical phases are a different
distribution. The sampler supplies cheap exact generic labels for
transformation discovery, but does not resolve the expensive canonical
queries or provide a uniform canonical sampler.

The concurrent reflection probe checked the known entrance
U V^q (9,0^8), q>=1, at canonical time N+442, N=16q+17.
Its next section visit is eight sweeps later. This is already the first
F_(31,435) return from the root, whose known duration is
(N-16)+466=N+450. Comparing the decoded family output confirms that
this is not a new reduction beyond the sixteen-cell theorem. It should
not be counted again as progress toward an unbounded return hierarchy.

The all-q eight-step check uses P=U||V, repeated block V, and suffix
(9,0^8). For seven steps the prefix's exit carry is fixed by each
repeated block, and the final bit is zero. At step eight the prefix
exits with zero; the first repeated block, if present, changes it to
one, and every later block fixes one. The suffix ends in one for both
incoming values. These finite carrier identities establish the return
for every repetition count; the finite-width comparisons are separate.

A useful learning experiment can now draw large-width generic inputs
and stratified inverse-return inputs without first compiling their
state spaces. Candidate identities still need exact counterexamples
and proof. Evaluation must retain censored cases and test the saved
hard canonical queries separately; high uniform-domain accuracy does
not establish a canonical counter. The original objective remains open.

## 7. Implementation

[section_return_sampling.py](section_return_sampling.py) exports exact
sources, endpoints, clocks and parity, or explicit censoring records.
Seven tests exhaust the cycle-lemma preimages through width seven,
compare all small section edges in both directions, verify the tower
and stratum bounds, and check canonical and censored controls.

The [independent audit](section_return_sampling_audit.py) and
[saved results](results/section-return-sampling.json) include:

* All 33,098 bridges through Catalan width eight, with exactly 2m+1
  preimages of every output state.
* Complete ordinary cycles on 82,499 states through width eleven,
  followed by independent construction of all 47,428 directed section
  edges. Reference cycles use 82,499 sweeps and 791,386 gates; the
  edge constructors use 94,158 sweeps and 901,342 gates. All endpoint
  bijections, gap sums, strata, and 924 censoring inequalities agree.
* 2,432 seeded samples at widths 16,50,128,512,4096, using strata
  L=1,3,5 where specified. Construction uses 18,424 sweeps and
  3,315,188 gates, plus 13,989,310 random bits. Independent replay
  pays the same sweep/gate costs separately. Sample seeds, full-record
  hashes, histograms, and selected hard examples are retained.
* A dedicated censored canonical input. No random sample in this
  particular audit reached its 2,000-sweep cap; that observation is
  not a guarantee against future censoring.
* The reflection's all-copy carrier certificate, with 424 local gate
  checks, and five literal canonical comparisons against the existing
  F_(31,435) constructor, with all costs reported separately.

The width-16 unstratified batch illustrates why an expectation is not
a per-batch bound: its 200 samples include a 1,715-sweep return, making
their average 2057/200, above four. The theorem does not assert bounded
variance or concentration of every batch. The finite tests are also
not the proof of uniformity or of the expected-work bound.

All 28 tests pass together with the inverse-fibre, Boltzmann, and
unimodal-kernel suites.

    python -m unittest test_section_return_sampling
    python section_return_sampling_audit.py
    python section_return_sampling.py --width 200 --samples 100 --min-ones 3 --direction inverse --sweep-cap 10000 --seed 17

The CLI emits JSON lines followed by a summary with its work ledger
and theoretical censoring bound. Its output can be redirected to a
dataset file; an incomplete sample is retained with status `censored`.
