# Unordered occupancies cannot supply a clock or an autonomous embedding

Write H(x) for the multiset of occupancies of a width-n Catalan state,
including zeros. Equivalently it is the integer partition given by its
positive occupancies; the width determines the missing zero count. Every
permutation-invariant feature of the physical cells is a function of H:
all moments, the entire degree histogram, or an arbitrary learned pooling
of the cells are included. Position-dependent features are not included.

**Canonical theorem.** Suppose pi(x)=phi(H(x)) and pi(Ax)=F(pi(x)) on
the canonical root cycle. Then the latent trajectory has period at most
two, for every n>=3. Encoding and update may be arbitrary nonlinear
functions of unrestricted dimension, chosen separately at each width.
Such a representation cannot decode the root-return indicator or the
complete state. This is a canonical-only result; no exponential-period
hypothesis is used.

**Static clock theorems.** Histogram information alone also loses the
scalar wait, without imposing any autonomous update requirement:

* Two actual canonical states with the same histogram have first positive
  inverse terminal-one times n and n-2, for every n>=3.
* On erodible states with both known root colors zero, same-histogram
  interior states have waits 1 and m-1 for every m>=4. They may have an
  arbitrarily long identical observed prefix, and both end in zero.
  Consequently no fixed-factor multiplicative approximation works uniformly
  from the prefix and the complete unordered remainder alone.
* The analogous section targets both end in one and have exact clocks
  **9 and 4** for every m>=6. They also permit an arbitrary common erodible
  prefix; choosing that prefix as a root preserves both root colors.
  Thus even the section-fibre clock and its parity are not functions of
  these summaries.

The two root-block families need not be on the canonical cycle. A separate
full-domain result below shows that every histogram-only invariant and
every histogram-only autonomous factor on all C_n is constant for n>=3.
Its resampling proof does not establish the same full collapse on E_n or
on a root-color restriction.

These are information and representation obstructions. They do not rule
out ordered encodings, symmetry-breaking position features, histories,
approximate learning for discovery, or direct arithmetic counting. None
of the witnesses establishes that the long canonical waits are hard.

## 1. Two canonical phases force a two-cycle

Let R_n=(n,0,...,0). Direct application of the physical gates gives

    A R_n = (n-1,1,0,...,0),
    I R_n = (1,n-1,0,...,0),           I=A^-1.

Their histograms are identical. If z=pi(R_n), then pi(A R_n)=Fz and
F(pi(I R_n))=z. Equality of the two encoded states therefore gives

    F^2 z = z.

Every canonical latent state is an iterate of z, proving the bound.
In particular R_n and A^2 R_n receive the same encoding. They are different
physical states for n>=3, so a decoder cannot recognize the unique root.
If the primitive physical period p_n is odd, the latent period divides
both two and p_n and is one. The bound two is sharp: on the width-four
canonical six-cycle, equal histograms occur only at equal phase parity,
and the phase parity gives an exact histogram-based two-cycle factor.

This permits an arbitrary nonlinear phi; showing merely that H itself
is not Markov would be a weaker statement. An externally supplied time
register or additional persistent memory is outside the hypothesis.

## 2. The same canonical alias separates scalar waits

The root-append identity is

    I^j(u || R_h) = B^j(u) || R_(h-j),
    B(u)=I(u||1),                         0<=j<=h-1.

In particular the first positive inverse terminal-one time of u||R_h
is exactly h-1 whenever h>=2. The prefix u may be any balanced Catalan
state, including the empty state. There is no membership or period oracle.
See the [root-append proof](erodible-power-rank.md#1-appending-a-root-preserves-the-erasure-core).

For R_n this first event is at n-1. Starting at A R_n, the first inverse
step returns to R_n and the event is at n. Starting at I R_n, it is at
n-2. Both starting states end in zero for n>=3 and have the same H.
Thus a static function of H cannot compute the wait even on the actual
canonical orbit. The same pair interchanges these two waits in forward
time, using the ordinary forward root cone through the all-one state.

## 3. An unbounded wait ratio after an identical prefix

Fix m>=4 and a balanced erodible prefix u, possibly empty. Set

    x = u || R_m || R_2,
    y = u || R_2 || R_m.

These states have exactly the same histogram and the same prefix u.
Both end in zero. Root appending preserves erodibility, so x and y are
erodible without a membership traversal. The root-append formula gives

    tau(x)=1,                 tau(y)=m-1.

With u empty, the first four cells are respectively `(m,0,0,0)` and
`(2,0,m,0)`. Both satisfy chi=eta=0. Choosing u=R_k for any k>=4 gives
the same promise with an arbitrarily long identical observed prefix.
All histogram statistics of the unobserved part still coincide.

An estimate depending only on those shared inputs must take the same
value v on x and y. If it is within a multiplicative factor c>=1 on
both, then v<=c and v>=(m-1)/c, requiring

    c >= sqrt(m-1).

This is an information lower bound for this interface, not a complexity
bound for an algorithm receiving the ordered state. The clocks in this
particular family are themselves trivial to compute from the last root.

## 4. Equal histograms with exact section clocks nine and four

For m>=6 and the same kind of prefix u, use

    a = u || R_m || R_2 || 1^3,
    b = u || R_2 || R_m || 1^3.

Both targets end in exactly three ones. Both are erodible, by repeated
root appends, and their histograms and common prefixes agree. The same
root-color argument applies when u is empty or u=R_k with k>=4.
Their exact inverse section clocks are

    q(a)=9,                  q(b)=4.                       (1)

For b, the prefix preceding the three ones ends in R_m. Its first inverse
terminal one is at m-1, so it is zero at times zero and one. The proved
[minimum-clock criterion](scalar-fibre-polynomial.md) gives q(b)=2*3-2=4.

For a, put v=u||R_m. Its terminal cell is zero until time m-1. Its first
possible interaction with the following five-cell suffix is on step m:
the boundary gate sees the previous-time left occupancy. The inverse
sweep has a radius-one dependence rule, so a perturbation at the first
suffix cell on step m cannot affect its last cell before step m+4>=10.
This reasoning retains the arbitrary prefix u through the root-append
identity; it does not assume that u and R_m evolve independently forever.

The isolated five-cell suffix has the following exact inverse history:

| Time | State |
| ---: | --- |
| 0 | 20111 |
| 1 | 11210 |
| 2 | 21200 |
| 3 | 31010 |
| 4 | 40010 |
| 5 | 13010 |
| 6 | 20210 |
| 7 | 11300 |
| 8 | 21020 |
| 9 | 30011 |

Its first positive terminal one is at nine, before any left-boundary
influence can arrive. This proves (1) at every width m+5, or larger with
the common prefix. Only a nine-step fixed certificate is needed; no long
clock labels or extrapolated numerical fit enter the argument.

## 5. Full-domain histogram factors and invariants collapse completely

The stronger collapse in this section assumes validity on all C_n.
Take any integer partition of n with k positive parts. If k<n, put a
part a>=2 first, the other positive parts next, and all zeros last:

    z=(a,a_2,...,a_k,0^(n-k)).

This is Catalan. A literal sweep gives

    A z=(a-1,a_2,...,a_k,1,0^(n-k-1)).                    (2)

The first gate sends one unit through the entire positive prefix, leaving
each later positive occupancy unchanged. It fills the first zero with
one, and any following `(1,0)` gate leaves that one in place. Thus the
number of positive parts increases from k to k+1.

Resample the physical arrangement of each new histogram using the same
construction. After exactly n-k transitions the histogram is all ones.
These are paths in the histogram transition graph, not physical orbits.
In particular z need not be erodible: the completion 2200 of partition
(2,2) has a nonempty erasure core. This prevents applying the proof to
an erodible-only model without a further argument.

Every histogram-only invariant is constant along each such path, hence
equal to its all-one value. For an autonomous factor, A permutes C_n, so
F is a permutation of the finite image of pi. If z_*=phi(H(1^n)), then
the path lengths imply

    phi(H(x)) = F^(k(x)-n) z_*,

where k(x) counts positive cells. For n>=3, the actual edge

    (n-1,0,1,0^(n-3)) -> (n-2,2,0^(n-2))

has k=2 at both ends. Substitution forces Fz_*=z_*, making every value
equal. The threshold is sharp for autonomous factors: C_2 is a two-cycle
with two different histograms. Histogram-only invariants are constant
also at n=1,2.

## 6. A small partition abstraction does not bound the root cycle

The histogram alphabet really is subexponential in n. Put b=floor(sqrt(n)).
Record the counts of the b possible part sizes at most b, and a padded
list of the at most floor(n/(b+1)) larger parts. This injectively encodes
every partition using at most 2sqrt(n) integers in {0,...,n}, giving
at most exp(O(sqrt(n) log n)) possibilities. Granting an exact transition
graph on that alphabet still does not give the required count.

Consider the exact one-step histogram graph on all Catalan completions.
Every graph edge lies on a projected physical cycle, because A is a
permutation. Thus every edge is contained in a directed cycle. Section 5
gives a path from every histogram to the all-one histogram, and the cycle
property supplies reverse paths. The graph is therefore strongly connected.

Consequently its closure from the root histogram contains **every integer
partition of n**. Lifting that closure back to physical states retains all
of C_n, so its state-count upper bound on the root period is exactly the
Catalan number. Its shortest positive abstract root return is exactly two
for n>=2: the root moves to H(A R_n)=H(I R_n), whose completion I R_n
moves straight back to the root. A self-loop at the root is impossible,
since its histogram has only the one Catalan completion R_n. This false
two-step return remains even if completions are restricted to actual
canonical states. No orbit restriction is obtained by the full-domain
closure, and one-step existential transitions lose the phase constraint.
This conclusion concerns the full-domain one-step abstraction; adding a
proved invariant restriction or temporal constraints changes the graph.

## 7. Implication for the remaining search

This is different from the [support-only obstruction](support-factor-obstruction.md):
support retains positions but discards magnitudes, while H retains all
magnitudes but discards positions. Neither representation determines the
other. The canonical two-cycle bound and the scalar clock pairs are new
obstructions for unordered pooling, independent of the full-domain proof.

The fixed-prefix plus histogram counterexamples explain why increasing
the number of symmetric summary statistics cannot supply an exact clock
interface. Ordered nonlinear transformations remain a candidate language,
but no useful long-wait transformation has been found here. ETH is not
used, and the original subexponential counting problem remains open.

## 8. Charged audits and the actual longest saved wait

The [audit artifact](results/histogram-obstruction.json) independently
builds the full-domain histogram graphs through width ten, covering
23,713 physical states. Every graph is strongly connected. The exact
deterministic quotient has one class except at width two, where it has
two. The shortest abstract root return is two at every audited n>=2.
This costs 23,713 forward sweeps and 203,526 gates.

All 1,596 integer partitions at widths one through eighteen have their
claimed completion paths checked, costing 14,477 resampled sweeps and
214,778 gates. These checks are explicitly not physical trajectories.
Canonical alias clocks are independently checked through width 64 and
at 100,256,1000. Separate complete small laps through width 24 confirm
the sharp two-cycle examples and many constant factors; no claim that
the factor is always constant at larger widths is inferred from them.
The root-block audit checks 164 interior pairs and 156 section pairs,
with common-prefix lengths 0,4,17,128 and total widths up to 1,133.

There is also a finite collision against the actual expensive width-50
input. Retain its first thirty cells, a balanced erodible prefix u.
Replace the remaining twenty-cell suffix as follows:

    original:    (5,1,1,1,0,0,0,0,1,1,1,3,0,0) || 1^6
    alternative: R_1 || R_1 || R_5 || R_1 || R_1 || R_1 || R_1 || R_3 || 1^6.

Both full targets have the same histogram, first thirty cells, maximal
trailing run L=6, and normalization deficit r=3. Their clocks are

    original q = 293552,            alternative q = 16.

After the five timer-collapse steps their remaining waits are 293547
and 11. Their histograms need not agree after that normalization; the
claim concerns the stated input features and the shared deficit.
The alternative is erodible because balanced prefixes of erodible states
are erodible and every appended block is a root. Both colors stay zero
because the first four cells are retained.

The alternative is **not canonical**, as verified against the complete
width-50 inverse orbit. Thus this collision obstructs a universal
erodible-domain predictor from those features; it must not be promoted
to a canonical-only collision with a retained prefix. The source state
occurs at inverse phase 73135, and its next terminal one in that same
table is exactly 293552 steps later.

The bounded discovery search checks fourteen root orders after the
thirty-cell prefix of the large job, and four orders after a thirty-four
cell prefix of each smaller job. Seven large-job alternatives preserve
the deficit: two finish at clocks 16 and 70, and five exceed the declared
10,000-sweep cap. No smaller-job alternative in that search preserves
the deficit. All failures and caps are saved. Labels cost 50,086 inverse
sweeps and 2,454,214 gates; timer feature checks and the independent
sixteen-step forward replay are charged separately.

For the committed run, canonical membership and the source clock use a
digest-checked column table from the earlier binary-time audit. Its prior
439,822-sweep discovery cost is recorded as reused work, and all new table
reads are counted. Source artifact hashes are retained. Reproduction
without the optional column file rebuilds the full canonical table and
charges that discovery afresh. No cheap orbit-table constructor is claimed.

Seven focused tests include exhaustive verification of the quotient
constraint solver against every coloring of every nonempty-successor
graph with at most three vertices, in addition to physical clock controls.
Reproduce the tests and audit with:

```sh
python -m unittest test_histogram_obstruction
python histogram_obstruction_audit.py results/histogram-obstruction.json
# To reuse a previously generated table, whose digest is checked:
python histogram_obstruction_audit.py results/histogram-obstruction.json --canonical-columns /path/to/columns.bin
```
