# Exact prefix excursions through a quiet suffix

There is an exact long-block transformation which reuses a prefix
computation across different ordered suffixes. It preserves the endpoint,
elapsed time, absence of an internal root visit, and terminal-one parity.
The implemented complete counter charges the quiet-cycle catalogue and
all prefix discovery. It does make long canonical jumps, but its literal
prefix constructor has the period-relative lower bound

    construction sweeps + outer iterations >= 2 sqrt(p_n) - 1.       (1)

Consequently this constructor cannot separate exponential period length
from subexponential counting time. No exponential lower bound on p_n is
assumed or proved. The transformation remains a tool for a future
nonliteral prefix constructor; enlarging the current lookup catalogue
does not fix (1).

## 1. Transformation and its precise boundary condition

A **quiet cycle** is a complete A-cycle all of whose states have terminal
coordinate zero. Let z_1,...,z_k be states on supplied, certified quiet
cycles, and let u be a nonempty Catalan prefix. Suppose an exact summary
supplies an endpoint v and integer s>=0 such that

    A^s(u)=v,       (A^t(u))_last=0 for every 1<=t<=s.                (2)

Each A here acts at the width of its argument. Then

    A^s(u || z_1 || ... || z_k)
      = v || A^s(z_1) || ... || A^s(z_k).                           (3)

If z_j has cycle length l_j and phase a_j, its factor on the right is
the supplied cycle entry at (a_j+s) mod l_j. No s-step suffix replay is
needed. The order of the quiet blocks is arbitrary and retained exactly.

**Proof.** After the internal sweep of u, its last coordinate is zero by
(2), so the boundary gate against z_1 is the identity. The same is true
after each quiet block's internal sweep. Thus the full sweep is the
concatenation of the independent internal sweeps. Induction proves (3)
at every intermediate time as well.

The range 1<=t<=s in (2) is essential: the boundary gate sees the
**post-internal-sweep** terminal coordinate. It is insufficient to stop
only after observing the first interaction. A maximal safe summary ends
one sweep before the prefix first produces terminal one.

The final quiet block has terminal zero at all times, including time
zero. The whole block therefore contributes exactly zero terminal visits
and zero parity. A nonempty quiet suffix also retains positive mass at
positive absolute coordinates throughout the block. The full root cannot
occur at an internal time or at the endpoint. These observations permit
safe jumps while searching for the *first* canonical return.

Given (2) and the certified cycles, evaluation takes one phase lookup per
suffix block, O(n) output-coordinate copies, and arithmetic polynomial
in log(s+1) and the cycle-length bit sizes. Construction of the prefix
summary and the quiet cycles is a separate charged requirement.

## 2. What is reused, and what was already known

The inert-boundary argument is already present in the
[independent quiet-block construction](temporal-filter-survival.md).
The [lazy queue cascade](lazy-deletion-counting.md) also decomposes
balanced states and caches quiet waits. Neither observation is new here.

The present bounded attempt makes (3) into a complete forward canonical
counter: the cache key is only the active prefix, while the ordered quiet
suffix is advanced from its separate cycle phases. Two full states can
therefore reuse the same long prefix summary despite different suffix
orders and different physical branch words. This is a different reuse
condition from an identical whole-state query or an unchanged physical
branch guard. It does not by itself guarantee sufficient reuse.

For example the quiet six-cycle includes

    c=(3,1,0,2,0,0),       d=(1,3,0,2,0,0).

For u=R_12 the ten-sweep safe prefix summary can be reused on both
u||c||d and u||d||c. The second query requires no additional prefix
sweeps. The two suffix orders remain different at the output. The
six-cycle certificate and all ten physical sweeps are independently
checked in the tests.

A discovery diagnostic found the same mechanism inside actual width-30
canonical states at phases 1867 and 2813: they share an eighteen-cell
prefix and end in c||d and d||c respectively. Their occupancy histogram
histories agree for 34 observations before diverging. This motivated the
ordered block transformation; histogram agreement itself never licenses
a state or clock shortcut. Discovery was a paid full-orbit scan, not
part of the counter's initialization.

For these actual canonical inputs, the safe duration is 33. The first
prefix query executes 34 lower sweeps, including the excluded boundary
event; the second query reuses the label with **zero** new prefix sweeps.
The audit reconstructs both phases from R_30 and replays both histories,
charging discovery and verification separately.
This check supplies the cut at coordinate 18 explicitly. The complete
counter's longest-quiet-suffix heuristic chooses a different cut at these
states and does not obtain this particular reuse. This is a verified
transformation example, not a claim that the default chooser finds it.

## 3. Complete constructor and accounting

The implementation first enumerates all Catalan states through width b,
with b<=10 enforced, computes their cycles, and retains precisely the
quiet cycles. The bounded audit uses b=8, separately for each width.
All atlas states, sweeps and gate operations are charged.

For a current canonical state, find its balanced cuts. A backward dynamic
program finds the longest suffix tiled by retained quiet cycle states.
Blocks need not be prime: d in the example starts with a balanced
singleton, although its complete six-cell cycle is quiet. A greedy
prime-only decomposition would miss this valid phase. There are O(nb)
candidate cuts and O(nb^2) coordinate work with direct tuple keys.

For the remaining prefix, consult a cache of summaries satisfying (2).
If absent, execute prefix sweeps until one of three events:

1. The next prefix terminal coordinate is one; exclude that step.
2. An already cached prefix is reached; append its safe summary.
3. A per-query or global construction cap is reached; retain only the
   finite no-terminal segment actually verified so far.

Every traversed prefix gets a safe summary by propagating the endpoint
and the remaining duration backwards. A cap never asserts that an
unobserved future segment is safe. Zero-length summaries simply trigger
one ordinary full sweep. A whole-counter iteration cap returns an
incomplete state and elapsed time, with no guessed period or pulse count.

Every nonempty jump uses (3), adds s to elapsed time, and adds zero to
the terminal count. An ordinary fallback step records its initial
terminal bit. Starting at R_n and stopping at the next R_n therefore
gives exactly p_n and v_n, hence epsilon_n=v_n mod 2 for n>=2 and
T_n=(1+epsilon_n)p_n-n+1. Width one is treated separately for epsilon.

The saved audit reports ordinary sweeps, auxiliary prefix sweeps,
catalogue construction, split-coordinate reads, candidate-cut tests,
phase lookups and endpoint copies. Gate counts are one comparable work
metric, not a claim about wall-clock speed. The independent midpoint
counter and largest-jump physical replay are also separately charged.

## 4. Why the current constructor has a square-root-period floor

Let B be the total number of literal prefix sweeps used in construction
and Q the number of outer iterations in a completed run. Include all
initial cache construction in B; in the implementation the prefix cache
starts empty. Quiet-cycle lookup does not add time to a prefix summary.

**Lemma.** Every cached prefix duration is at most B.

**Proof.** Initially all durations are zero. A new summary is a chain of
newly executed one-step prefixes followed by at most one old summary.
If q new sweeps were used, its duration is at most q plus the old maximum.
The global literal construction count has increased by at least q.
Backward labels within the chain are no larger. Induction proves the
claim, including truncated queries and queries ending at terminal one.

Each outer iteration contributes either one physical sweep or a jump of
at most B sweeps. Thus

    p_n <= (B+1) Q <= (B+Q+1)^2/4,

which proves (1). This argument also covers variable quiet-catalogue
widths, ideal cache lookup and arbitrary permutations of the quiet suffix.
Additional atlas and arithmetic work can only increase the total cost.
It does not exclude an arithmetic prefix identity, a recursively faster
prefix solver, or a constructor that proves and powers a loop without
first reading its interior states. Those are substantive new requirements.

Simple cycle detection in the prefix does not provide that escape on a
canonical input. A repeated prefix state before any positive terminal
output would certify a quiet prefix cycle. Together with the quiet
suffix, (3) would then keep positive mass permanently separated from the
head and prevent any later full root return. That contradicts the input
being canonical. Long safe canonical prefix excursions have no such
repeat to power.

## 5. Bounded verification and decision

```sh
python -m unittest test_quiet_suffix_counter test_controlled_peak
python quiet_suffix_audit.py > results/quiet-suffix-excursions.json
```

The tests check every stored quiet-cycle edge, all Catalan prefixes
through width six with mixed quiet suffixes, block-order reuse,
construction caps, incomplete-result handling, canonical counts through
width eighteen and at 21,24,30, and the macro-span bound.

The complete paid audit uses widths 16,21,24,30,31,35,50. It independently
replays each run's largest jump, checking every intermediate terminal
bit and the absence of a root encounter, and compares the full count
with the separate midpoint implementation.

With the fixed stated budgets, the final controls are:

| n | p_n | Skipped sweeps | Largest jump | Prefix construction sweeps | All constructor/counter gates | Direct parity-counter gates |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 466 | 212 | 16 | 40 | 17,592 | 6,990 |
| 21 | 1,874 | 0 | 0 | 0 | 50,946 | 37,480 |
| 24 | 942 | 61 | 32 | 165 | 36,474 | 21,666 |
| 30 | 4,702 | 3,396 | 1,443 | 2,019 | 97,375 | 136,358 |
| 31 | 115,318 | 4,268 | 71 | 5,777 | 3,480,222 | 3,459,540 |
| 35 | 201,661 | 9,246 | 2,020 | 10,260 | 6,832,751 | 6,856,474 |
| 50 | 439,822 | 10 | 5 | 12 | 21,564,746 | 21,551,278 |

Each gate total includes the 13,466-gate quiet atlas construction. The
counter also pays splitting and lookup work listed in the artifact; the
width-30 gate reduction is not a measured total-runtime speedup. The
largest width-30 jump itself requires 1,444 new prefix sweeps. Its label
is not a cheap arithmetic constructor merely because the suffix is
advanced in constant many phase lookups.

This attempt supplies an actual temporal transformation and a complete
counter, rather than just a new local coordinate rule. Its literal
prefix constructor is nevertheless closed as a primary subexponential
lead by (1). Do not respond by expanding the quiet catalogue or collecting
more complete orbit benchmarks. Reusing (3) requires a genuinely
nonliteral construction of long prefix excursions.
