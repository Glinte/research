# Find and compare nested repetitions on separate clocks

Take a fixed number of words given as separate binary
concatenation grammars. We want to decide a pointwise
relation on their letters. One word might be made of
runs of zeros and ones, grouped into periods of a trillion
ticks. Another word may use different runs and different
periods. Each period may itself contain repeated pieces.

The [algorithm](rank_power_words.py) finds such descriptions
when they are small. No periods, boundaries or alignments
need to be supplied. The words can use unrelated descriptions.
The application to counting uses the actual lengths of the
repetitions only through their bit lengths.

## The promise used for the bound

Use depth d and width L, both integers with \(d\ge0,L\ge1\).
At depth zero allow any literal of length at most L. At
depth d above zero allow the concatenation of at most L
pieces
\[
                               U^a
\]
where each U is a nonempty depth-\((d-1)\) word of the
same width bound, and \(a\ge1\) is any integer. Call any
contiguous substring of a depth-d word eligible. In particular
one can trim both ends of a repetition. This definition
is hereditary and only enlarges when d or L increases.

**Theorem.** If the inputs are eligible, every letter tuple
can be checked against the relation in total bit work
\[
           2^{O((d+1)^2)}(L\log(2+N))^{O(d+1)}
                       \operatorname{poly}(g).
\]
Here N is their common length and g the total grammar
encoding size including letter encodings. Assume a polynomial
cost on each tuple. There is the same bound on arbitrary
inputs, allowing an inconclusive answer. A definite answer
is always correct. The exponents in the polynomial in g
are independent of d.

## Discovering the repetitions

First find the least period p of a nonempty compressed word
of length m if it is at most \(m/2\), returning m otherwise.
Use one [compressed search](local_history_words.py) for its
prefix of length \(\lceil m/2\rceil\) at shifts from one to
\(\lfloor m/2\rfloor\). Test the least match by comparing
the whole overlap. Indeed if a period q at most \(m/2\)
exists then it is a match. The least matching shift agrees
on at least q letters, hence preserves the q-periodic pattern
everywhere. So a failure of the overlap test rules out every
short period.

The recursive parser promises to handle **a concatenation
of up to three eligible substrings** at its depth. At depth
zero accept through length \(3L\). Above depth zero allow
\(3L\) successive steps. At each step try a prefix W of
the remaining input. Use the period procedure on W and
call the parser one level down on its first p letters.
If successful store W as copies of this base with possibly
one truncated copy at the end. Failure makes this trial
inconclusive.

To choose the prefix, first try the whole remainder.
Otherwise use binary search keeping a successful lower
endpoint (one letter always works) and a failed upper
endpoint. Stop at consecutive endpoints and consume the
successful length. No monotonicity of the trial procedure
is required.

Indeed there exists a partition of the promised input into
at most \(3L\) substrings of powers at the current level.
At each step all trial lengths through the end of the current
part must succeed. To see this, suppose W lies in \(U^a\).
If \(|W|\ge2|U|\), the period procedure gives \(p\le |U|\).
Otherwise \(p\le |W|<2|U|\). Either way the first p letters
are contained in at most three consecutive copies of U,
so the recursive promise applies. Thus a failed upper
endpoint stays strictly past the part, and each step
finishes at least one part. Induction proves the claim.

The parse is exact even when these sufficient conditions
fail. Each successful trial verifies its period or uses the
whole prefix as base. There are \(O(L\log(2+N))\) calls per
level per parent. A trial requires only substring extraction
and polynomial-time searches. Every input to a search is
a substring of an original grammar. One can use the original
interval coordinates throughout. With the balanced ropes
in the implementation each slice adds polynomially many
nodes in \(\log(2+N)\). The total grammar size for the
searches is thus at most the initial size plus the number
of calls times this polynomial. The search cost has an
absolute polynomial exponent.

## Checking all combinations

Emit an unambiguous list of locations for each literal.
At a concatenation shift by the length so far. For a full
repetition of a p-letter base, add a variable multiplying
p with bounds zero through the copy count minus one.
Handle a partial final copy separately by descending with
its shorter length. This gives at most
\(3L(6L)^d\) terms per word, each of the form
\[
                (\text{letter},\ a+\sum_{j=1}^s p_j x_j),
             \qquad 0\le x_j\le b_j,\quad s\le d.
\]
Every coefficient and bound has \(O(\log(2+N))\) bits.
The lower levels span strictly less than the next step
since they stay inside one copy.

Enumerate one term from each word. For any forbidden tuple
check whether the locations can agree. With a fixed number
of words this uses \(O(d+1)\) variables in the
[box solver](rank-power-box.md). A common tick proves a
violation. If every forbidden tuple has empty intersection,
all positions pass. This proves the claimed bit bound.
The implementation first treats single progressions by
congruences, restricting other sets to the resulting
interval even when the common step is one.

## Checks

The [tests](test_rank_power_words.py) compare short periods
with all binary words through length ten, reconstruct random
trimmed nested powers literally and compare intersections
with expanded sets. One compressed example checks \(4m^2(m+1)\)
ticks for \(m=2^{15}\). One operand has a run of m ones
starting at zero every \(4m^2\) ticks. The other has a run
of m ones starting at \(2m\) every \(4m(m+1)\) ticks. They
are disjoint by their residues modulo \(4m\), although the
[small-modulus check](rank-disjoint.md) for arbitrary letters
is inconclusive at scale three. Moving the second word left
by \(m+1\) creates an overlap of one tick at the first pulse.

    uv run --frozen pytest -q test_rank_power_words.py test_rank_power_box.py
