# Multiple reset clocks: exact optimization and bounded canonical results

This is a constructive test of an additive multi-clock model, beyond the
one-floor-per-coordinate charts. It gives exact decompositions and certified
minimum clock counts in several cases. It does **not** construct the
canonical period from the width without orbit enumeration.

## 1. The candidate and its precise scope

Let h(t) be the first occupancy of the canonical physical orbit, of period p.
Define its reset impulse word

    r(t) = h(t+1)-h(t)+1.

It is zero at a forward step and equals the next reset height at a reset.
Its values lie in {0,...,L}, its sum over a lap is p, and r(t)=L occurs
exactly once per lap, immediately before the root. Thus r has primitive
period p. Write N for the number of nonzero reset impulses.

The candidate is an exact global representation

    r(t) = sum_j c_j 1[t = a_j mod m_j],   for all integers t,

with positive integer moduli and arbitrary real coefficients. Both the
nonnegative and signed versions are investigated. Integration gives

    h(t) = L-t + sum_j c_j (
        floor((t-1-a_j)/m_j) - floor((-1-a_j)/m_j)).

Each clock therefore supplies a floor term and arithmetic head access.
This model permits many interacting modular terms and signed cancellation.
It does not include nested floors, products of clocks, nonlinear decoders,
or a general floor((a*t+b)/m) with large numerator a as one primitive: such
a floor can contain many distinct pulse phases. If an arbitrary affine
drift is free, it can contribute one additional constant clock; clock-count
lower bounds below then lose at most one term.

An exact head formula alone is not a full-state counter or midpoint
decoder. In particular a decomposition discovered after counting the lap
does not solve the original problem, even if that decomposition is short.

## 2. Arbitrary moduli reduce to period divisors

**Averaging lemma.** A p-periodic word with a K-clock representation has
a representation with at most K clocks whose moduli all divide p. The
statement holds for signed real coefficients as well as nonnegative ones.

For one clock of modulus m, put g=gcd(m,p). Average the identity over
enough shifts t -> t+j*p to cover a common period of all the clocks.
The left side is unchanged. The clock's average is

    (c*g/m) 1[t = a mod g].

Indeed a compatible residue appears in exactly the fraction g/m of the
shifts, and an incompatible residue never appears. Averaging all clocks
preserves their number and the signs of their coefficients. Conversely,
divisor clocks are allowed in the original model. Thus minimizing over
divisors gives the true minimum even when original moduli are unrestricted.
This is a representation theorem, not an efficient way to find the unknown p.

## 3. Nonnegative support certificates

Every nonnegative clock must have its whole residue class inside the
reset support, since no other term can cancel a positive value at a zero.
For each proper divisor m of p, the audit checks every supported residue
class exactly. Let A be the largest such class size, or one if none exists.
Let E be the number of reset positions in no supported proper class.
Each of those E positions needs its own full-period singleton. Therefore

    K >= E + ceil((N-E)/A).

When no proper class is supported, K=N exactly: the singleton construction
attains the lower bound. This is an exhaustive divisor test, not a heuristic
failure to find a useful clock.

## 4. Signed lower bounds by prime-factor separation

Fix a prime q with exact exponent a in p. Put m=p/q and k=p/q^a.
After the averaging lemma, clocks of modulus dividing m contribute an
m-periodic baseline. Every other divisor clock has modulus divisible by
q^a and covers at most k positions in one p-lap.

For each residue b modulo m, consider the q values r(b+j*m). The best
constant baseline in that class leaves q minus the largest value-frequency
nonzero residuals. Hence define

    D_q = sum_(b mod m) (q - max_v #{j : r(b+j*m)=v}).

No m-periodic baseline can leave fewer than D_q nonzero positions. Since
the other clocks together must cover them, even with cancellation,

    K >= ceil(D_q/k).

This bound is valid for every supplied period and arbitrary signed clock
coefficients. It does not assume that zero is the most common value.
Taking the maximum over prime factors gives a checkable lower-bound
certificate. For prime periods it is particularly strong.

## 5. Exact signed optimization for prime powers

When p=q^a, divisor residue classes form a rooted q-ary tree: a node
(m,b) has children (q*m,b+j*m), and leaves are the individual times.
A clock coefficient adds to every leaf in its node. Equivalently assign
a cumulative value to each node; an edge with different parent/child
values costs one clock. The root's external parent has fixed value zero.
Leaf values are prescribed by r.

It suffices to use labels V={0} union {r(t)}. To see this, contract every
connected component of equal labels in any solution. A component with
an unobserved label has no fixed leaf or external-root label; changing
it to a neighboring component's label cannot increase the number of
unequal edges. Repeat until only labels in V remain.

Let D_v(x) be the minimum subtree cost given parent value x. At a leaf,
D_v(x)=1[x!=r(v)]. At an internal node,

    S_v(y) = sum_(children w) D_w(y),
    D_v(x) = min(S_v(x), 1+min_y S_v(y)).

Backtracking returns exact clock coefficients, including negative ones.
The cost is O(p*|V|) for the DP and storage, with a straightforward
backtracking implementation; the code records its operations. This is
the usual minimum-change tree-labeling dynamic program, specialized to
divisor classes, not a new general parsimony algorithm. A reference for
the general recurrence is [Sankoff/Fitch lecture notes, Rhodes College](https://www.cs.rhodes.edu/~welshc/CS342/S20/SankoffFitchDetails.pdf).

For prime p only a constant baseline and singletons exist, so the exact
minimum simplifies to

    min_c (1[c!=0] + p - #{t:r(t)=c}),   c in V.

In particular, if zero is a mode, the minimum is N. The implementation
uses this frequency shortcut instead of materializing a huge star tree.

## 6. A signed certificate for twice an odd prime

For p=2q, q an odd prime, divisors are 1,2,q,2q. All clocks of modulus
1 or 2 combine into two parity baseline values. Each q-clock acts on
one pair {b,b+q}; the remaining clocks are singletons.

Let Z be the number of pairs where both target values are zero. If the
parity baseline is nonzero, each of those Z pairs requires at least one
q-clock or singleton to cancel it, as well as at least one baseline clock.
Thus if Z>=N, every nonzero parity baseline costs more than the N-clock
singleton solution. The optimal baseline must be zero.

With zero baseline, a pair of equal nonzero values needs one q-clock;
a pair with one nonzero value needs one singleton; two unequal nonzero
values need two clocks. Summing these independent pair costs is the
exact signed optimum, and supplies a matching decomposition. If Z<N,
this particular certificate is inapplicable; it does not report an optimum.

## 7. What the canonical tests establish

The initial exploration found some supported proper congruence classes,
so a blanket assertion that reset times never form such classes is false.
For example, at L=18 there are supported six-element classes. At L=31,
there are 2,706 supported proper classes, all pairs.

The signed optimizer gives no improvement over one clock per reset at
the tested prime-power periods, including p=32 and p=64. At L=35,
p=201,661 is prime and the optimum is 48,160 clocks. At L=50,
p=439,822=2*219,911 and Z=115,079 exceeds N=104,832; no opposite pair
has two resets, so the exact signed optimum is 104,832 clocks.

These are rigorous instance-specific minima in the stated global additive
clock model. They are not an all-length exponential lower bound. We have
not proved that the relevant period factorizations occur infinitely often,
nor that p_L grows exponentially. The general signed certificate may be
weak on other factorizations. Neither a new canonical constructor nor a
subexponential pulse counter is supplied by this diagnostic optimization.

## 8. Reproducibility and operation accounting

[Implementation](reset_clock_sums.py), [audit](reset_clock_sums_audit.py),
[saved records](results/reset-clock-sums.json), and
[tests](test_reset_clock_sums.py).

The audit covers L=3 through 31, plus 35 and 50: 31 complete laps,
requiring 803,628 literal discovery sweeps. Every subsequent optimizer
receives the full already-enumerated impulse word. No orbit-discovery
cost is attributed to compression. The records include support scans,
prime-factor lower-bound certificates, and DP work where applicable.

There are 13 certified signed optima, all equal to the number of resets.
Other cases report bounds and no exact minimum:

| L | p | Reset events N | Nonnegative lower bound | Signed lower bound | Exact signed minimum |
|---:|---:|---:|---:|---:|---:|
| 10 | 32 | 8 | 6 | 6 | 8 |
| 11 | 64 | 16 | 16 | 16 | 16 |
| 18 | 468 | 112 | 34 | 4 | not obtained |
| 29 | 11,279 | 2,688 | 2,688 | 2,688 | 2,688 |
| 31 | 115,318 | 27,552 | 24,846 | 1,968 | not obtained |
| 35 | 201,661 | 48,160 | 48,160 | 48,160 | 48,160 |
| 50 | 439,822 | 104,832 | 104,832 | 52,416 | 104,832 |

Each returned optimal decomposition is expanded and compared exactly with
the impulse word. The independently integrated floor formula reconstructs
heads at seven times per optimum, including a time above 10^40. This is
random access *after* discovery; it does not make the initial construction
cheap or supply a physical midpoint state.

Eight tests include exhaustive internal-label comparisons on small trees,
an example where negative coefficients really save clocks, arbitrary-modulus
averaging, brute parity-baseline checks of the twice-prime certificate,
lower bounds checked against supplied decompositions, and exact canonical
head reconstruction. The audit uses integer/rational coefficients; the
proofs explain why real coefficients cannot improve the stated optima.

    python3 -m unittest -q test_reset_clock_sums
    python3 reset_clock_sums_audit.py > results/reset-clock-sums.json

**Decision:** the tested additive periodic reset-clock model gives no
canonical construction or demonstrated substantial compression. A successor
would need a concrete operation outside this class, such as clocks selected
by state, composition of floors, or a recursively generated nonuniform time
change. Merely adding more fixed additive clocks repeats the audited model.
These possible escapes are not claimed to be efficient or to exist for
the canonical problem. The active goal remains open.
