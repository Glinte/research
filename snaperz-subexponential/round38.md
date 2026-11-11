# Round 38 — exact synthesis and an all-length template obstruction

Date: 2026-09-11. This extended round pursues construction, rather than another
finite certificate-size comparison. All theorem labels below refer to written
mathematical arguments, not Lean proofs.

## Results and scope

1. **[T] Polynomial weight synthesis on a supplied template.** An exact streaming
   linear system finds every additive invariant, or decides whether countdown
   weights exist, without enumerating states or following the canonical orbit.
2. **[T] An all-length obstruction.** Every rational/real additive invariant on
   the full Catalan prefix-sum graph is constant. The analogous statement holds
   on the minimal diagram of the first-three-coordinate root-color domain.
   These two particular compact-template approaches cannot separate the root
   cycle, regardless of solver quality.
3. **[T] Exact size of that color domain:**
   `|D0_n| = C_(n-1) + 3 C_(n-2)` for `n >= 3`. It retains asymptotic fraction
   `7/16` of all Catalan states and remains exponential.
4. **[E/V] Construction from length alone.** Finite-memory invariant refinement
   followed by countdown synthesis produces independently verified answers at
   lengths 6 and 8. Increasing memory guarantees eventual representational
   sufficiency, but the sufficient templates have exponentially many variables.
5. **[V] Reconstructing labels from a supplied domain.** The length-24 domain
   admits exact countdown synthesis after all supplied distance labels, period,
   and midpoint are discarded. The minimal length-14 domain does not, agreeing
   with Round 37's obstruction.

**The original `exp(o(n))` counting problem remains open.** This round resolves
specific construction questions, not the all-length small-certificate claim.
Polynomial verification is useful because it checks a compressed object. It
neither supplies that object nor guarantees its size. Polynomial weight
synthesis now removes one of those construction tasks when the template is
already supplied; domain discovery and sufficient representation remain.

## 1. Definitions and representations

Write `C_n` for both the Catalan state domain (when used as a set) and its
cardinality (when used as a number). A state `x=(x_0,...,x_(n-1))` has
nonnegative entries, total `n`, and prefix sums at least their lengths. Let `A`
be the left-to-right sweep and `R=(n,0,...,0)`.

A sweep is a streaming transducer. Reading a carrier `a` and the next input
coordinate `b`, its emitted coordinate and new carrier are

```
gate(0,b) = (0,b)
gate(1,b) = (b+1,0)
gate(a,b) = (a-1,b+1)  for a >= 2.
```

The initial carrier is `x_0`; the final carrier is the last output coordinate.
As established in the ledger, `A` permutes the Catalan domain.

A template is a deterministic layered acyclic graph accepting an invariant
candidate domain `D`. Each edge reads one coordinate. A path function is the
sum of its edge costs, plus an optional root constant. On the full Catalan
prefix-sum graph, nodes are `(i,s)`: depth and cumulative mass.

Gauge normalization subtracts the cost of the lexicographically first suffix
at each node, making the first outgoing edge cost zero. The removed root cost
is a single constant. Every function representable on the graph has such a
normalization. It is unique: a zero path function forces every reachable
suffix function to be constant; its lexicographic suffix costs zero, hence
all its edge costs are zero. Therefore non-first-edge weights parameterize
path functions modulo constants injectively. This argument also applies to
memory-refined templates.

## 2. Polynomial synthesis without orbit traversal

**Theorem.** Given an invariant layered template accepting `D`, one can compute
the vector space of rational additive functions satisfying `f(Ax)=f(x)` for
all `x in D` in polynomial time in its explicit size, `n`, and arithmetic bit
lengths. One can likewise decide and solve

```
f(Ax) - f(x) + 1 - |D| * 1_R(x) = 0.                 (1)
```

Count `|D|` by DAG dynamic programming. Introduce one variable per non-first
edge. Stream the input and its sweep through two copies of the template. A
product state consists of

```
(input node, output node, carrier, input-prefix-matches-R).
```

The output lags the input by one coordinate. Accumulate the linear form
`f(output-prefix)-f(input-prefix)` and, for (1), start with constant `1`.
At the end emit the last carrier and subtract `|D|` on the root-marked path.

At each product-state merge, retain one representative accumulated form and
impose its equality with the form on each other incoming path. Impose zero
on each terminal form. These equations are **necessary**: paths reaching the
same product state have the same available continuations and future costs,
so their differences vanish whenever every completed path has value zero.
They are **sufficient** by induction through the DAG: the merge equations
identify each path form with the retained representative, and terminal
constraints finish the argument. No complete input paths need be listed.
An output transition missing from the domain rejects the invariance premise.

For `S` explicit template nodes, carrier values lie in `0,...,n`, giving
`O(S^2 n)` product states and `O(S^2 n^2)` transitions as coarse upper bounds.
Rows have polynomially many variables and coefficients of polynomial bit
length (`log |D| = O(n)`). Exact rational elimination consequently has a
polynomial bit-complexity bound. The implementation uses sparse integer rows,
cross multiplication, and gcd normalization, with rational back-substitution.
This is not a claim of especially low polynomial degree.

If `D` contains `R`, equation (1) also certifies that `D` is exactly the root
cycle: summing it around any other cycle gives its positive length equal to
zero. On the root cycle the same sum gives length `|D|`. After shifting
`f(R)=0`, its unique values are the integer countdown

```
f(A^t R) = (-t) mod |D|.
```

Gauge-normalized weights are then integral: they are differences of integral
suffix values. Thus a consistent rational solution produces integer distance
labels on this template. This is a sufficient certificate construction, not
a test that every root-cycle membership diagram must pass; length 14 fails.

### What the polynomial statement does not cover

The candidate domain and template are inputs to the theorem. In the
length-24 reconstruction, their provenance is still the previously enumerated
orbit, even though no orbit steps or supplied labels enter the new solve.

Extracting the level set `f(x)=v` is a separate task. The implementation
memoizes `(node, remaining target)` with a 100,000-subproblem cap. The number
of target values per node has no polynomial bound here. This affects both
invariant filtering and finding an even-period midpoint. The existing
certificate verifier checks a **supplied** midpoint in polynomial time;
that fact is not a polynomial midpoint-search theorem.

## 3. The first-three-coordinate projection

For an admissible prefix `(a,b,c)`, define

```
chi(a,b,c) = 1 if a=1, b>=2, c>0;
             1 if a>=3, b=0, c>0;
             1 if a>=2, b>=2;
             0 otherwise.
```

Admissibility means `a>=1`, `b,c>=0`, `a+b>=2`, and `3<=a+b+c<=n`.
For `n>=5`, each lookahead

```
max(0,4-a-b-c) <= d <= n-a-b-c
```

extends to a full state: after the fourth coordinate put any remaining mass
in the next coordinate, followed by zeros. The projected sweep is

```
a=1:          (b+1, 0, phi(c,d))
a>=2, b=0:    (a-1, c+1, 0)
a>=2, b>=1:   (a-1, b, c)       if c>0
               (a-1, b, 1+d)   if c=0,
```

where `phi(0,d)=0`, `phi(1,d)=1+d`, and `phi(c,d)=c-1` for `c>=2`.
Case substitution shows that every such transition preserves `chi`.

**Lemma.** For `n>=5`, the underlying undirected projection graph has exactly
two components, the two colors. More strongly, every prefix has a directed
path to `(1,1,1)` if its color is zero, or `(2,2,0)` otherwise.

Use `d=max(0,4-a-b-c)` everywhere except `(2,1,0)`, where choose `d=2`.
The exception is admissible for `n>=5`.

For color zero, the possible forms reduce to `(1,1,c)`, `c>=1`:

* `(a,1,c>0)` decreases `a` until it reaches one.
* `(a,1,0)` with `a>=3` goes to `(a-1,1,1)`; `(2,1,0)` goes to `(1,1,3)`.
* `(1,b>=2,0)` goes to `(b+1,0,0)` and then `(b,1,0)`.
* `(2,0,c>=1)` goes to `(1,c+1,0)`; `(a>=3,0,0)` goes to `(a-1,1,0)`.

For `c>=3` there is the explicit reduction

```
(1,1,c) -> (2,0,c-1) -> (1,c,0) -> (c+1,0,0)
         -> (c,1,0) -> (c-1,1,1) -> ... -> (1,1,1).
```

For `c=2` the path reaches `(2,1,0)`, whose exceptional lookahead sends it
to `(1,1,3)`. The case `c=1` is already the anchor.

For color one, prefixes `(a>=3,0,c>0)` go directly to
`(a-1,c+1,0)`. Prefixes with `a>=2,b>=2,c>0` reduce `a` to one;
`(1,b>=2,c>0)` then goes via `(b+1,0,phi(c,0))` to
`(b,phi(c,0)+1,0)`, where `phi(c,0)>=1`. Thus all cases reach a core
prefix `(a>=2,b>=2,0)`. Such a prefix goes through

```
(a,b,0) -> (a-1,b,1) -> ... -> (1,b,1)
        -> (b+1,0,1) -> (b,2,0).
```

Apply this reduction again if necessary to reach `(2,2,0)`. This proves the
lemma. These are paths in a **projection graph**: successive choices of
lookahead need not come from the same full state. No full-cycle connectivity
is asserted.

## 4. All-length obstruction to prefix-sum additive invariants

**Theorem.** For every `n>=1`, if a rational or real path function on the full
Catalan prefix-sum graph satisfies `F(Ax)=F(x)` on every state, it is constant.

**Proof by induction.** For `n<=3`, the full domain is a single cycle (sizes
1, 2, 5). At `n=4` the three cycles are

```
alpha: 1111, 2020, 1300, 4000, 3100, 2110
beta:  1120, 2011, 1201, 3001, 2101
gamma: 1210, 3010, 2200.
```

The same letters denote their invariant values. Prefixes `11,20` reach the
same graph node, so pairing them with suffixes `11,20` gives the additive
rectangle identity `2 alpha - 2 beta = 0`. Prefixes `12,21` paired with
suffixes `01,10` give `alpha - gamma = 0`. Thus all values coincide.

Now let `n>=5`, gauge-normalize `F`, and write `E2=(1,1)`, `R2=(2,0)`.
For every `x in C_(n-2)`, streaming gives

```
A_n(E2 || x) = R2 || A_(n-2)(x).                    (2)
```

Both prefixes reach node `(2,2)`, with a common suffix function `G`.
Invariance and (2) imply `G(x)-G(Ax)=constant`, the difference of the two
prefix costs. Summing on any suffix cycle makes that constant zero over
`Q` or `R`. The induction hypothesis makes `G` constant. Its gauge-normalized
lexicographic suffix costs zero, so all edges reachable from `(2,2)` have
zero weight.

Every full-graph node `(i,s)` with `i>=3` is reachable from `(2,2)`: in the
tail prefix of length `i-2`, put `s-2` in its first coordinate and zeros
thereafter. Hence every edge at depth at least three has zero weight.
The value of `F` depends only on the first three coordinates.

The projection lemma now makes `F` constant on each color. Finally take
prefixes `u=(1,2)`, `v=(2,1)` and suffixes of equal length and mass

```
s = (0)   || (1 repeated n-3 times)
t = (1,0) || (1 repeated n-4 times).
```

All four concatenations are admissible. The states `u||s`, `v||s`, and
`v||t` have color zero, while `u||t` has color one. Since `u,v` meet at the
same graph node, their additive rectangle identity equates the two color
values. Therefore `F` is constant. QED.

The field restriction matters: the cycle-sum and `2(alpha-beta)=0` steps
need characteristic zero. This does not rule out modular invariants.

**Later resolution:** the [abelian-group extension](modular-invariant-obstruction.md)
replaces the cycle-sum division by explicit coprime cycles and supplies
integer base certificates. It proves constancy for every abelian target
group at n>=5, including the root-color corollary below. The n=4 parity
exception is real. The original characteristic-zero proof above remains
as written; the extension has additional arguments and checked bases.

### The same obstruction after restricting to root color

Let `D0_n={x:chi(x_0,x_1,x_2)=0}`; for `n<3`, use the full domain.

**Corollary.** Every rational/real additive invariant on the minimal forward
membership diagram of `D0_n` is constant.

For `n>=5`, the prefixes `E2,R2` each allow every tail in `C_(n-2)` and thus
merge in the minimal diagram. Equation (2) makes their common tail function
invariant on the full Catalan tail domain. The theorem makes it constant.
Every suffix node at depth at least three is represented among these tails,
so the remaining function depends only on the first three coordinates.
The color-zero projection component is connected, making the function
constant on `D0_n`. At `n=4`, the domain is the alpha and beta cycles;
the first rectangle above equates them. Smaller cases are single cycles.

The minimal-diagram restriction is essential. Duplicating nodes to remember
history enlarges the function class; the corollary does not automatically
apply to those refined graphs.

## 5. Exact size of the root-color domain

**Proposition.** For `n>=3`,

```
|D0_n| = C_(n-1) + 3 C_(n-2).
```

At fixed prefix mass `s>=3`, the total number of admissible triples is
`s(s+1)/2-1`. For `s>=4`, color-one triples in the three disjoint cases above
number respectively `s-3`, `s-3`, and `binom(s-2,2)`. Subtraction leaves
exactly `s+2` good triples; this also holds at `s=3`.

Put `m=n-3` and `h=s-3`. The number of allowed suffixes of length `m` is

```
B(m,h) = (h+1)/(m+1) * binom(2m-h,m),  0<=h<=m.
```

One derivation reverses the suffix: the prefix constraint becomes a ballot
path ending with excess `h`, giving the displayed ballot number. Equivalently
its generating series at fixed `h` is `z^h C(z)^(h+1)`, as follows by
expanding `C=1+z C^2`. Thus

```
|D0_n| = sum_(h=0)^m (h+5) B(m,h).
```

Summing the generating series over `h` gives `C/(1-zC)=C^2`;
summing with weight `h` gives `z C^2/(1-zC)^2=z C^4=C^3-C^2`.
The desired series is therefore `C^3+4C^2`. Since
`C^3=(C^2-C)/z`, its coefficient at `z^m` is
`C_(m+2)+3 C_(m+1)`, proving the formula.
Finally `C_(n-k)/C_n -> 4^(-k)` for fixed `k`, so the fraction tends to
`1/4+3/16=7/16`. A single color restriction leaves exponential growth.

## 6. Finite-memory construction from length alone

`refinement_experiment.py` constructs the full Catalan domain by dynamic
programming and duplicates each template node by the last `k` input
coordinates. It then:

1. Solves for all additive invariants on the current template.
2. Keeps the states having the same invariant vector as `R`.
3. Repeats on the resulting domain. If only constants remain, attempts the
   countdown solve and independently verifies any certificate produced.

Each restriction is an invariant domain containing the entire root cycle.
There is no scalar orbit traversal in these steps. If the countdown system
is inconsistent, the implementation reports `stalled` rather than a count.

To avoid processing one basis vector per iteration, scale the rational basis
vectors to integers and combine them in mixed radix. A vector with maximum
edge magnitude `M` has path values in `[-nM,nM]`. Use radix `2nM+1` for its
digit, and successive products of those radices as multipliers. Equality of
the resulting integer implies equality of each basis value: reduce the
value difference modulo the first radix, use its strictly smaller absolute
bound, and continue after division. Thus one exact level-set operation
preserves all distinctions made by the invariant basis. The integer bit
length is polynomial in the basis description; level-set graph growth is
still unbounded by the synthesis theorem.

### Guaranteed sufficiency is exponential

For `k>=max(0,n-3)`, the full-domain template represents **every** function
on the Catalan states. Up to depth `n-3`, history determines the entire
prefix. At depth `n-2`, the prefix sum together with the last `n-3`
coordinates determines its missing first coordinate. Each choice of the
penultimate coordinate then determines the whole state, because the last
coordinate is forced by total mass. Assign arbitrary function values to
these distinct penultimate edges and zero to other edges. The cases `n<=2`
are immediate.

Consequently, at this memory the invariant space contains every cycle
indicator. Its common root level set is exactly the root cycle after one
restriction, and the next template can represent its countdown. This proves
termination of the ideal algorithm **without resource caps**. It does not
prove efficient termination: representing all functions requires `C_n-1`
independent weights modulo constants, an exponential number. In particular,
this construction is not evidence of a speedup over orbit enumeration.

## 7. Measurements

Raw JSONL records are in `results/round38-*.jsonl`. Benchmark subprocesses
have 60-second and 1-GiB address-space limits. Suites ran concurrently, so
times are exploratory and not isolated speed comparisons. A process status
`ok` means it finished; inspect its final stage to distinguish `solved`
from `stalled`. Timeouts establish no mathematical impossibility.

### Minimal supplied-domain synthesis

| Length | Domain nodes | Weight variables | Result |
| --- | ---: | ---: | --- |
| 14 | 300 | 140 | Countdown inconsistent, as predicted by Round 37 |
| 24 | 1,560 | 534 | `p=942`, `epsilon=0`, `T=919`; verified |

For length 24, the product has 2,118 states and 2,650 transitions; it produces
536 equations of rank 534. In the benchmark, equation generation/elimination
took about 0.025 seconds; label instantiation, midpoint extraction, and
verification about 0.094 seconds. These times exclude discovering the domain.
Midpoint extraction visited 4,515 subproblems.

### Construction starting with only the length

| Length | Memory | Initial template nodes | Outcome |
| --- | ---: | ---: | --- |
| 4 | 0 | 10 | Stalls at 14 states |
| 4 | 1 | 19 | Solves, period 6 |
| 6 | 1 | 55 | Stalls at 84 states |
| 6 | 2 | 117 | Stalls at 27 states |
| 6 | 3 | 207 | Solves, period 14, pulses 23 |
| 8 | 1 | 119 | Stalls at 825 states |
| 8 | 2 | 319 | Stalls at 196 states |
| 8 | 3 | 726 | Stalls at 196 states |
| 8 | 4 | 1,430 | Stalls at 196 states |
| 8 | 5 | 2,431 | Solves, period 30, pulses 23 |
| 10 | 1 | 219 | Stalls at 9,152 states |
| 10 | 2 | 702 | Stalls at 1,881 states |
| 10 | 3 or 7 | — | 60-second timeout in initial template/constraint stage |

Length 8, memory 5 uses 1,429 weight variables, precisely `C_8-1`; its
78-dimensional invariant space modulo constants separates all 79 cycles.
The resulting certificate has only 60 nodes, but the initial template and
linear system are much larger. Counting only the final certificate would
hide the expensive construction.

The full and root-color minimal templates have zero nonconstant invariant
nullity in every tested case `n=4,8,12,16,20,24,28`, consistent with the
all-length proofs. At length 28 the full domain represents
263,747,951,750,360 states with 406 nodes; its system has 3,654 variables,
full rank, and took about 17 seconds. This large symbolic calculation checks
an obstruction, not the canonical count.

## 8. Validation, reproduction, and next target

`uv run pytest -q -W error`: **190 tests passed**. Relevant checks compare
symbolic equations with independent state-by-state equations, compare the
streaming gate to the scalar sweep, check all admissible projected-prefix
paths through selected lengths up to 20, and compare the exact color-domain
formula with symbolic counts through selected lengths up to 30. Tests also
check that mixed-radix equality retains the entire invariant vector.

The length-6 end-to-end test and length-24 reconstruction test disable scalar
state enumeration and scalar sweeps during construction. Every saved Round
38 certificate was independently verified; all solved benchmark pulse counts
also agree with the independent scalar reference. The latter is validation,
not part of the construction algorithm.

```sh
uv run python refinement_experiment.py 6 --memory 3
uv run python refinement_experiment.py 8 --memory 5
uv run python synthesis_experiment.py certificate --input certificates/round36-L24.json
uv run python distance_certificate.py certificates/round38-L8-synthesized.json
uv run python benchmark_templates.py --suite invariants
uv run python benchmark_templates.py --suite refinement
uv run python benchmark_templates.py --suite synthesis
```

The concrete remaining target is a rule for constructing small sufficient
state distinctions, with a bound on intermediate template and level-set
sizes. The minimal prefix-sum route is now ruled out uniformly. Growing
history to represent every function succeeds but incurs Catalan-size cost.
A useful next advance must explain which distinctions can be omitted while
still separating the canonical cycle and representing its countdown, or
supply a different counting representation with a proved complexity bound.
