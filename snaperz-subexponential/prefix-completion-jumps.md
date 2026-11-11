# Proper-prefix completions as exact first-prime jumps

A proper balanced prefix supplies an exact interval during which the
ordinary state cannot be prime. Its erasure code reconstructs the full
endpoint and terminal count using ordinary powers on smaller states.
This gives a forward counterpart to the earlier inverse-silence counter,
with a different interaction rule: prefix deletions become arrivals in
a growing closed suffix, so the boundary need not remain inactive.

The result supplies the complete canonical counter, rather than only
an event predictor. Its literal code constructor still conserves the
represented clock. Memoization saves construction on some controls,
but suffix reconstruction can consume the saving. There is no
subexponential counting theorem here.

## 1. A jump which cannot skip a prime state

Let x=u||z be a Catalan concatenation, with u and z nonempty and u
erodible. Let its deletion code be d_1<...<d_k, k=|u|, and H=d_k.
For 0<=t<H, the prefix G^t(u) is a nonempty balanced prefix of A^t(x).
Its width is at most k<|x|. Consequently A^t(x) is not prime throughout
this interval. The endpoint at time H must be checked; it may be prime.

All earlier proper balanced prefixes contained in u have also emptied
by time H. New balanced prefixes may exist at the endpoint, so one jump
need not complete the entire first-prime problem.

Set d_0=0 and z_0=z. Then

    y_j=A^(d_j-d_(j-1)-1)(z_(j-1)),
    z_j=A(1||y_j),                      1<=j<=k.       (1)

The endpoint is z_k=A^H(x). Its terminal-one count at positive times
1,...,H is

    sum_j [V(z_(j-1),d_j-d_(j-1)-1) + (z_j)_last].   (2)

This is the previous completion assembler with an initially nonempty
suffix. The moving-cut proof is unchanged: an idle prefix boundary
sweeps the suffix, while a deleted prefix singleton is prepended to it
and then swept. Here the suffix never becomes empty, so it supplies the
full ordinary terminal bit at every step.

Every power in (1) has width at most |x|-1, and the erasure-code source
also has smaller width. The final arrival is one full-width sweep.
Thus (1) is a strict width reduction for all nontrivial subqueries,
but neither the number of jumps nor their construction cost follows
from that width inequality alone.

## 2. Prime returns and the full canonical count

Starting at a prime state, take one ordinary sweep whenever the current
state is prime. At a nonprime state choose a proper balanced prefix and
apply (1). Stop at the first prime endpoint to obtain a first-prime
return. No intermediate prime can have been missed.

Every required proper prefix is erodible on an orbit containing a prime
state, even when the full orbit is silent and nonerodible. Indeed its
eroding marker stays a proper balanced prefix until empty, so it must
have emptied by the next visit to that prime state.

For the canonical counter start at R_n and instead stop only when R_n
returns. Every selected prefix is erodible. Proper-prefix jumps cannot
skip R_n, and scalar steps are inspected individually. Therefore the
first detected root return has clock p_n. Summing (2) and scalar terminal
bits gives v_n and hence T_n=(1+(v_n mod 2))*p_n-n+1 for n>=2. At n=1
the separately required epsilon is zero.

The elementary prime encoding by one fewer cell is consistent with this
interface but supplies no independent long clock. If

    Prim(y)=(y_0+1,y_1,...,y_(m-1),0),

then A Prim(y)=Prim(Ay) when y_0>=2. The extra head unit does not change
the first gate branch, and the appended zero remains inactive. When
y_0=1 the next full head is one, so the state leaves the prime section.
It is this nonprime excursion that needs the construction above. The
prime return is not generally an ordinary lower sweep: at physical
width four its canonical prime-return cycle has length three, while
the ordinary width-three sweep is a five-cycle.

## 3. Paid code reuse and clock conservation

A code is cached only after its erasure trajectory has been evaluated
or has joined a previously completed cached trajectory. If a construction
has reached state y after t ticks and j deletions, the completed full
code d supplies C(y)=(d_(j+1)-t,...,d_k-t). Intermediate records may share
the same event tuple with an offset and an index; they need not copy
every suffix code.

The checkpoint policy below stores call inputs, post-deletion states,
and states in the known sixteen-zero section. This is only a sampling
policy for exact equality lookups. It does not assume that a checkpoint
is canonical, or extrapolate its future without constructing its code.

Let S be the scalar full-width steps, E the newly executed prefix erasure
sweeps, and R the elapsed prefix clock supplied by valid cached codes.
Every complete canonical run satisfies the exact accounting identity

    S + E + R = p_n.                                  (3)

The new and cached parts partition each chosen prefix's erasure time;
those times and the scalar steps partition the primitive root lap.
In particular, with caching disabled E+S=p_n before any suffix assembly
work is charged. Merely delegating each jump to a smaller literal eroder
cannot change the subexponential status of direct traversal. This is a
relative-work statement and does not assume exponential growth of p_n.

Suffix assembly has its own clock accounting. Let P be its literal
power sweeps, D its singleton-arrival sweeps, and C the physical ticks
skipped after actually discovering suffix cycles. Since the initial
suffix of every jump is nonempty,

    P + D + C = p_n-S.                                (4)

The algorithm pays both E and P+D, as well as S. Keeping (3) and (4)
separate prevents counting the same physical interval as a saving twice.
Cache construction, state keys, event coordinates, lookups, and scans
also require work and storage. No bound on their number is proved.

## 4. Verification and cost

`prefix_completion_jumps.py` implements the counter with one shared literal
sweep cap. A cap exhaustion returns an unfinished computation, never a
guessed period. It supports largest and near-half balanced cuts, with no
cache, whole-query caching, or checkpoint caching. Six new tests and the
two related suites pass (sixteen tests total). They also check every proper
erodible-prefix split through width seven, first-prime returns including
silent cycles, stored code views, and cap behavior. In particular the
silent prime source (2,2,0,0) has period three, and the foreign prime source
(4,0,0,1,0) has period eleven.

The independent audit in `results/prefix-completion-jumps.json` checks all
2056 prime first returns through width nine, and 42 complete canonical
counts at widths 1--40, 50 and 69. Every endpoint, elapsed clock and
terminal count agrees with scalar traversal. The small return checks
execute 6222 source sweeps / 32153 gates, against 4518 reference sweeps /
34135 gates. The fresh complete scalar controls execute 3147972 sweeps /
154699956 gates. Source and prior-fixture hashes are recorded and verified.

Here is the largest-cut checkpoint policy. Assembly sweeps include both
smaller powers and singleton arrivals; all entries are literal work.

| n | p_n | Scalar | Code construction | Assembly | Total sweeps | Gates |
|---:|---:|---:|---:|---:|---:|---:|
| 25 | 3753 | 24 | 1077 | 867 | 1968 | 27404 |
| 35 | 201661 | 3043 | 87568 | 107211 | 197822 | 4733945 |
| 50 | 439822 | 9492 | 147018 | 283396 | 439906 | 16641580 |
| 69 | 1125011 | 68 | 1124913 | 16066 | 1141047 | 63292723 |

The 24-row ablation crosses both cut choices and all three cache modes
at these four widths. Four default rows reuse the completed controls, so
there are 62 actual full counter runs. Together they execute 12861953
literal sweeps and 545983254 gates. The audit also records 3219650 code
lookups inspecting 160170137 key coordinates and 476673 stored key
coordinates across runs. Peak pending records and coordinates are maxima
across runs (1003 and 52480), not sums. These are selected work and storage
ledgers, not total bit-operation bounds.

The width-50 construction saving is almost entirely consumed by assembly:
the final count uses 84 more literal sweeps than a direct lap. At width 69,
near-half cuts with checkpoints use 1081764 sweeps, versus p_69=1125011;
the largest cuts hardly reuse any code. Single-run Python timings show
no speed improvement on the width-35, width-50 or width-69 default controls.
They are diagnostics, not stable benchmark claims.

The exact jump is useful, but code caching alone is not a successful new
counting route on these hard controls. The next construction should make
the erasure-code query itself recursive. One candidate is to enrich every
smaller ordinary power with the remaining lengths and deletion times of
all initially balanced-prefix markers. Such a profile would reveal the
full eroder's deletions inside a reconstructed interval. It must include
nonerodible suffix states, paid composition and cycle discovery; no such
implementation or complexity theorem is claimed by this experiment.
