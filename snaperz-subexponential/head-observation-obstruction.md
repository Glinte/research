# A periodic prefix can hide an arbitrary canonical tail

**Result:** no exact full-state period decoder based only on a fixed
prefix's entire time history works uniformly on Catalan states. This
includes a head-only verifier even when the supplied history is known
to be physically realizable. The hidden suffix can be an original
canonical Snaperz instance of arbitrary width.

The obstruction also holds **inside the F_(31,435) return family**, not
just outside its section. A certified two-step prefix has visible heads
4,3 and fixed total weight 939, while its hidden suffix executes A^939.
Another has heads 6,3 and total weight 941. The two weighted full-return
periods recover the hidden suffix's original period by taking their gcd.
Thus the original canonical period problem reduces, with constant width
overhead, to return counting in these constant-observation subfamilies.
With the correct suffix phase, their physical midpoint bit is also the
canonical midpoint bit, giving a reduction of the complete counting interface.

This is an information obstruction to an interface, not a computational
lower bound for the canonical root problem. The canonical orbit avoids
the invariant family used in the proof. A head-history separation theorem
for canonical phases therefore remains possible, but it cannot follow
from a separation claim on the whole Catalan domain.

**Erodible follow-up:** the shielded prefixes above are not needed to
refute head-only decoding on the known root restrictions. At physical
width 20, two erodible inputs exactly on the sixteen-zero return section
have identical infinite first-sixteen-cell histories and equal erasure
horizons, but different first-deletion clocks and full periods. Another
such pair has the same full period and different midpoint bits. Section 8
gives the finite exact certificates and their scope.

## 1. A four-cell autonomous prefix

Let

    P_0=(1,2,1,0),  P_1=(3,0,1,0),  P_2=(2,2,0,0).

Direct application of the physical gates gives A_4(P_i)=P_(i+1 mod 3).
Each state is Catalan, has mass four, and has final coordinate zero.
Consequently, for any nonnegative suffix z,

    A_(4+m)(P_i || z) = P_(i+1 mod 3) || A_m(z).       (1)

All internal prefix gates execute first. The boundary gate then sees
left input zero and does nothing, after which the suffix executes exactly
its ordinary sweep. This proves (1) for arbitrary suffix length and state,
without simulation over a proposed period.

If z is Catalan of mass m, concatenation is Catalan of mass 4+m.
Iteration of (1) gives the exact product dynamics. In particular, if z
has primitive period q, the full state has primitive period lcm(3,q),
while its entire first-four-cell history has primitive period three.

## 2. Any fixed observed prefix can be insulated

Repeat P_0 b times and append z. Every boundary between copies remains
inactive, so for all t>=0,

    A_(4b+m)^t(P_0^b || z) = P_(t mod 3)^b || A_m^t(z). (2)

All C_m possible Catalan suffixes give the same history on the first 4b
cells. Thus the observation fibre has C_m states. Choosing
b=ceil(k/4) makes the first k cells independent of the suffix for
arbitrarily long observation, not merely for a bounded window.

The full period is not a function of these observations and total width.
Already at width eight, P_0||P_0 has period three while
P_0||(4,0,0,0) has period six; their first four cells agree forever.
Both histories are actual trajectories, so a realizability check does
not remove this ambiguity.

The discrepancy is unbounded. Take m divisible by four. The tail
P_0^(m/4) gives full period three, whereas the tail R_m gives
lcm(3,p_m). Since the root head decreases from m to one before it can
return, p_m>=m. Thus the ratio is at least m/3, with no assumption of
exponential canonical period growth. The latter embedded family contains
the full canonical tail dynamics; its constant head history does not
make that dynamics easy to count.

This excludes exact period decoding from (width, observed prefix history),
and uniform constant-factor approximation from the same information.
It does not exclude a summary retaining additional suffix data, an
algorithm that receives the full state and uses it, or a separate theorem
restricted to the canonical root orbit. An explicitly injective state
refinement of this fibre needs at least C_m values; this statement does
not impose C_m storage on arithmetic representations of those values.

## 3. Why the canonical restriction is substantive

A canonical root orbit cannot enter any state P_i||z with a nonempty
suffix. Such a state stays in the product family forever, and its first
coordinate is always at most three. It can never return to R_(4+m),
whose head is 4+m. This contradicts membership in the root's finite
permutation cycle. The same argument applies to repeated copies.

Therefore the product construction must not be presented as a canonical
grammar-size lower bound or as evidence that canonical head phases can
agree forever. The unique root head already ensures that two different
canonical phases eventually separate. The missing issue is how long
that can take, and how many distinct short factors occur.

## 4. An explicit obstruction inside the actual return family

Write F=F_(31,435). Set

    V_0=(4,0,1,0,0),  V_1=(3,0,1,1,0).

For every Catalan suffix z of any width, the following **full-state**
identities hold, with their physical durations:

    F(V_0 || z) = V_1 || A^470(z),     duration 470,
    F(V_1 || z) = V_0 || A^469(z),     duration 469.       (3)

Hence F^2(V_0||z)=V_0||A^939(z). The visible first five coordinates
alternate with period two independently of z; in particular the reduced
head word is just (4,3) repeated.

**Finite interface proof of (3).** Decode V_i by the established D_16
coordinate change. Their physical 21-cell prefixes are

    Q_0=(20,0^17,1,0,0),  Q_1=(19,0^17,2,0,0).

The certificate in `certify_family_prefix` checks all 939 physical
sweeps starting at Q_0. Every resulting last coordinate is zero,
A^470(Q_0)=Q_1, and A^469(Q_1)=Q_0. The only 16-zero section times in
this whole primitive lap are 0,470,939. Each of the 939 checked boundary
gates is therefore inactive for **every** possible right suffix. This
proves the corresponding suffix evolution A^470 and A^469 by induction,
without a suffix-width bound or an assumed suffix period.

The tail conjugacy in D_16 must also be included. The four-cell tails
of V_0 and V_1 have A-periods one and two respectively, and their last
coordinate is always zero. Thus A^-15 on V_i's tail concatenated with z
splits into its four-cell prefix action and A^-15(z). Decoding, applying
the physical transaction, and encoding back cancels the two suffix
conjugacies, leaving exactly A^470(z) or A^469(z). This proves (3),
including first-return status and elapsed weight.

If z has A-period q, the full F-state primitive period and its weighted
physical period are consequently

    F steps = 2 q/gcd(q,939),
    physical sweeps = 939 q/gcd(q,939).                  (4)

Returning to V_0 requires an even number of F steps. After 2j steps
the suffix has advanced by 939j, so q divides 939j exactly when the
state returns. This proves minimality in (4).

For example, at the same reduced width nine, tails P_0 and R_4 give
F-periods two and four and weighted periods 939 and 1,878, despite
identical infinite first-five-coordinate histories. Their physical
decodings lie in the certified 16-zero section. More generally, for m
divisible by four the tail P_0^(m/4) gives F-period two, while R_m gives
at least 2m/939 steps. The ambiguity again has unbounded ratio without
an exponential-period assumption.

This specifically excludes a uniform head-only sufficient interface for
the next induction of F. Correct head histories, weights, total width,
and section membership still do not determine the whole return period.
The suffix phase must remain in the summary unless a further restriction
is proved. This is also a useful exact product transaction for testing
such summaries; it is not a fast evaluator for its hidden A powers.

The canonical F root orbit cannot enter this family: after decoding,
its first 21 cells would stay on the autonomous Q cycle and its head
would be at most 21, whereas a root of width 21+m has head 21+m.
Thus (3) does not itself prove a canonical complexity lower bound.

## 5. Two constant head streams retain the original counting problem

A second independently checked finite prefix gives

    W_0=(6,0,1,0,0,0,0),  W_1=(3,0,1,3,0,0,0),
    F(W_0||z) = W_1||A^472(z),
    F(W_1||z) = W_0||A^469(z).                          (5)

Its physical prefixes have width 23:

    (22,0^17,1,0,0,0,0),
    (19,0^17,2,1,1,0,0).

The certificate checks 941 sweeps, zero boundary throughout, and section
times exactly 0,472,941. The six-cell tails of W_0 and W_1 have isolated
A-periods one and six with zero boundary. The same conjugacy argument
therefore proves (5) for arbitrary suffixes, not only sampled ones.

Let an exact weighted-period oracle for F return B_939 on V_0||R_m and
B_941 on W_0||R_m. Equations (3) and (5) imply

    B_939 = lcm(939,p_m),  B_941 = lcm(941,p_m),
    gcd(B_939,B_941) = p_m,                              (6)

because gcd(939,941)=1. These inputs have reduced widths m+5 and m+7.
Constructing them takes O(m) space and time. The gcd has polynomial bit
cost, since both periods have O(m) bits. This is an exact reduction of
the original canonical **period** problem to weighted F-period counting
on two families whose infinite head streams have period two.

This makes the information issue precise even if the proposed algorithm
also receives the initial suffix state: small observed period alone does
not remove the original counting problem. A subexponential uniform solver
on these families would supply a subexponential canonical period solver.
Conversely, once p_m is supplied, their weighted periods are immediate.
No exponential lower bound for either task is inferred.

An infinite periodic head description and a finite complete state lap
must be distinguished. The latter repeats the two heads an unknown
p_m/gcd(p_m,c) times. If that repetition count is already supplied, it
contains the missing return-length information. The reduction does not
claim a constant-size *complete-lap* word with its multiplicity known.

### The midpoint reduction

To retain the full pulse-count observable, use V_0||A_m^15(R_m) and
W_0||A_m^15(R_m) instead. This takes only 15 ordinary sweeps to construct.
Their physical decodings are exactly Q_0||R_m and its 23-cell counterpart,
because the D_16 suffix conjugacy cancels the chosen initial phase.
Their full periods are still B_c=lcm(c,p_m).

Both c=939 and c=941 are odd. Thus B_c and p_m have the same parity,
and B_c/p_m=c/gcd(c,p_m) is odd. When p_m is even,

    A_m^(B_c/2)(R_m) = A_m^(p_m/2)(R_m).

The last physical cell lies in this suffix, so either embedded system's
midpoint positivity bit equals the canonical epsilon_m. When p_m is odd,
both periods are odd and both bits are defined as zero.

Consequently, from the two exact weighted periods and either physical
midpoint bit e, recover the original complete pulse count as

    (1+e) gcd(B_939,B_941) - m + 1.                     (7)

This is a constant-overhead reduction to the **period-plus-midpoint
interface** on general F inputs. It does not assert that the usual
root-pulse formula describes an actual retraction experiment from those
nonroot embedded states. It also does not supply the two required return
periods or their midpoint bits without solving their hidden dynamics.

## 6. Exact separation diagnostics

[head_observation.py](head_observation.py) computes the smallest separating
window of a supplied primitive cyclic word using exact doubling ranks.
It returns two phases agreeing for one fewer symbols, so both the upper
bound and a sharp lower-bound witness can be checked. The algorithm takes
O(N log N) dictionary operations and storage for supplied word length N;
it is not a constructor for that word from physical width.

For the residual F_(31,435) word U, a matching block of k symbols gives
exactly sum_(j<k)(u_j+466) matching physical head values, by the previously
certified reset-template identity. This supplies a physical-time witness,
not the maximum over all possible physical starting times.

Eleven focused tests check the four-cell product identity on every Catalan suffix
through width eight, root-tail product periods through width thirteen,
the different-period example, exact factor separation against every pair
in small supplied words, and weighted access against expanded head values.
They also check both finite interface certificates, all four F identities
on every Catalan suffix through width seven (2,500 transactions), and
both primitive-period formulas and gcd recovery on canonical suffixes
through width nine.
Literal physical midpoint sweeps additionally check the phase correction
and full pulse recovery through suffix width nine.

```sh
python3 -m unittest -v test_head_observation.py
```

## 7. Completed canonical and interface audit

The [saved audit](results/head-observation-audit.json) independently
reconstructs both complete finite prefix certificates in C++. All 939
and 941 physical states agree with the Python traces, and both
implementations check the inactive boundary and exact section times.
The all-suffix conclusion follows from that boundary certificate, not
from extrapolating the 2,500 small-suffix test transactions.

The same literal C++ gate implementation exports complete canonical
reset words at 18 widths, including 60,64,69,72. Python independently
checks complete physical laps at widths 17..24. Every exported residual
word is primitive, has the unique correct root head, satisfies the fixed
112-reset template, and gives the observed period by its weight sum.
The output retains word hashes and executable reproduction instructions.

| L | Physical period | Residual symbols | Shortest separating residual window | Physical head agreement of the witness pair |
|---:|---:|---:|---:|---:|
| 31 | 115,318 | 246 | 10 | 4,240 |
| 35 | 201,661 | 430 | 59 | 27,212 |
| 50 | 439,822 | 936 | 122 | 56,882 |
| 56 | 926,640 | 1,972 | 848 | 397,948 |
| 60 | 7,640,708 | 16,262 | 487 | 228,156 |
| 64 | 22,789,768 | 48,506 | 3,850 | 1,808,218 |
| 69 | 1,125,011 | 2,394 | 936 | 439,322 |
| 72 | 3,778,640 | 8,042 | 936 | 439,322 |

At L=64 the states at physical times 366,996 and 20,615,068 have equal
heads for exactly 1,808,218 sweeps. Their next heads are 20 and 26.
A separate full-state replay verifies this agreement directly, without
using grammar evaluation or the template to infer the agreement. Their
complete gate-branch words already differ in the first sweep. This
illustrates why short *full-branch* separation cannot be substituted for
head separation.

These are finite witnesses, not a proof that the canonical separating
window is superpolynomial. A bound exactly (L-16)^2 already fails at
L=64, but larger constants or exponents remain possible. Nor do the
large matching windows establish small grammars: many other distinct
factors may still force large grammar size.

The audit charges 37,446,648 full-lap discovery sweeps and 24,298,595
additional sweeps for reaching and directly comparing selected state
pairs. Small Python cross-checks, reference-template construction,
finite interface certificates, and the deliberately capped run are
charged separately in the result. The capped run reports no period.

```sh
c++ -O3 -std=c++17 -Wall -Wextra -pedantic head_history_export.cpp -o /tmp/snaperz_head_history_export
python3 head_observation_audit.py /tmp/snaperz_head_history_export > results/head-observation-audit.json
```

## 8. Erodibility does not restore clock, period, or midpoint decoding

The preceding product families have a shielded core. They do not by
themselves refute a head-only interface restricted to erodible inputs.
The following two pairs close that escape, even with more information
supplied: physical width, chi=eta=0, c=0, exact erasure horizon H, the
entire section-membership history, and the infinite time history of the
first sixteen physical cells.

All four inputs have width 20 and start exactly on the sixteen-zero
section. In the established D_16 coordinates they are:

| Pair | Reduced input | Physical input | H | Full period p | First deletion tau | Midpoint bit |
|---|---|---|---:|---:|---:|---:|
| Clock and period | (2,2,0,0) | (18,0^16,1,1,0) | 468 | 936 | 19 | 0 |
| Clock and period | (2,1,0,1) | (18,0^16,1,0,1) | 468 | 468 | 1 | 1 |
| Midpoint with p supplied | (1,1,1,1) | (17,0^16,1,1,1) | 467 | 1872 | 1 | 0 |
| Midpoint with p supplied | (1,2,1,0) | (17,0^16,2,1,0) | 467 | 1872 | 1 | 1 |

Within each pair, the first sixteen coordinates agree at **every** future
physical time. Their common prefix histories have primitive periods 468
and 936 respectively. The first pair therefore refutes both a clock
decoder and a full-period decoder from the listed data. The second pair
refutes midpoint decoding even when the correct full period is also
supplied. The two inputs in that pair are phases 936 sweeps apart on the
same physical cycle.

The small return identities explain the missing multiplicities. With
F=F_(31,435),

    (2,2,0,0) -> (2,0,1,1) -> (2,2,0,0),
    (2,1,0,1) -> (2,1,0,1).

Every arrow takes 468 physical sweeps. Both observed reduced head streams
are the constant two, although one full return cycle needs two arrows.
For the second pair the return cycle is

    (1,1,1,1) -> (3,1,0,0) -> (1,2,1,0) -> (3,0,1,0) -> (1,1,1,1),

with durations 467,469,467,469. The reduced heads repeat after two arrows;
the full state needs four. These are identities of the established return
map, independently checked by literal physical sweeps in the tests.

**Finite proof certificate.**
[erodible_head_observation.py](erodible_head_observation.py) replays all
four primitive physical laps, checks their first returns, and compares
each pair over the least common multiple of its full periods. Closure
then proves equality of the observed prefixes for all future times.
It also checks the complete section-indicator streams. Literal erasure
reaches the empty state in the listed H, proving c=0. The initial prefix
colors are both zero; their established invariance supplies the whole
cycle restriction. First positive deletion times and midpoint bits are
read from the full laps, with no prediction from the head word.

The [saved certificate](results/erodible-head-observation.json) records
the physical inputs, endpoints, section times, trace hashes, and work.
The audit uses 5148 physical sweeps and 2808 pair-phase comparisons;
decoding and erasure work are charged separately. The independent tests
use the tuple gate implementation and uncached literal erasure, as well
as the small return identities.

```sh
python3 erodible_head_observation.py results/erodible-head-observation.json
python3 -m unittest test_erodible_head_observation test_head_observation
```

This is an exact information failure at one width, not a growing-width
complexity bound. The largest heads of these cycles are 18 and 19, so
none contains R_20. Nor does this extend the arbitrary canonical-tail
reduction of sections 4 and 5 to erodible inputs. A canonical-only rule or
an algorithm using additional full-state data remains possible. The
root pulse formula is not being asserted for these nonroot initial states;
the claims concern the clock, period, and midpoint interfaces themselves.

## 9. Consequence for the next attempt

A uniform return-family summary must correctly retain the hidden A
phase in (3) and (5), including the physical midpoint convention. If
it simply identifies the repeating observed heads with a full return,
these examples refute it. A purported fast solver that *does* handle
these examples solves the original canonical counting interface through
(6) and (7); it must expose where that computation becomes cheap.

The alternative is a canonical-specific constructor or verifier with a
proved restriction excluding these invariant families. The current
Catalan domain and 16-zero section do not provide that restriction, even
after intersecting with erodibility and both known root colors. The
section-8 examples also defeat exact horizon and section-clock refinements
of a head-only summary. A learned representation should retain enough
state to separate these examples whenever their requested outputs differ.
The canonical head-grammar question remains open; the general head-only
interface is now ruled out, and additional compression measurements
alone would not repair it.
