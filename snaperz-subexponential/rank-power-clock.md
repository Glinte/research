# Counting with independent nested repetitions on the collision clocks

The [counter](rank_power_clock.py) predicts just unmarked collision
bits, one per edge in each direction of time. Its new test can
handle very long independent periods **and periods within those
periods**. They need no common phases or multiples. It can also
handle exceptional edits to those repeated patterns. A depth
growing slowly with n is allowed.

## A sufficient bound from the raw bits

Use the inverse packed lap of width n from the root to just
before the first return p. Write \(M_i\) for the presence of
particles at both sites \(i-1,i\), with exterior zeros, and
\(N_i(t)=M_i(-t\bmod p)\). As in the
[collision clock theorem](rank-mask-clock.md), E is the maximum
of one and the number of different k-words divided by k over
individual \(M_i\) and positive k, without wrapping.

Fix depth d, width L and an arithmetic budget b. Use the
[nested repetition definition](rank-power-words.md#the-promise-used-for-the-bound).
Each word can have its own description with at most L
children at a concatenation and L letters at a literal.
A common interval at site i is easy if **either**

* its four annotated readings pass the old
  [arithmetic test](rank-mask-clock.md#which-alignments-cost-work)
  at b, including lengths up to 64, or
* each of \(M_i,N_i,M_{i+1},N_{i+1}\) on this interval is
  within L insertions, deletions and substitutions of a
  substring of some depth-d, width-L word.

Count the different joint length-k factors of the **four raw
bits** that have a difficult occurrence, for each dyadic k
and each site i. Let R be the largest such count divided by
k, taking at least one. As before the annotated readings use
their actual margins even at a cut through the lap. The test
is hereditary since restricting an edit alignment leaves
an alignment with a substring.

**Theorem.** From n alone there is a deterministic exact
counter with bit work bounded for every choice above by
\[
        \operatorname{poly}(n,E,b,R)\,
        2^{O((d+1)^2)}(nL)^{O(d+1)} .                       \tag{1}
\]
The exponents in the first factor are independent of d.
For example it suffices to have
\[
 \log(E b R)=o(n),\qquad d=o(\sqrt n),\qquad
                   (1+d)\log L=o(n).
\]
No such simultaneous estimates for all packed widths are known.

## Restoring the annotations

A trimmed depth-d word still has a depth-d expression with
at most \(3L\) children at a concatenation. A trim across
copies of a base leaves an initial partial copy, full copies
and a final partial copy. Apply the same rule to the partial
copies. A word with L edits is a concatenation of at most
\(2L+1\) such substrings and single letters. Concatenating at
equal depth flattens only the root. Thus all degrees and
literal lengths are bounded by \(3L(2L+1)\), including the
depth-zero case. Single letters can be raised to any needed
depth by powers of exponent one.

The annotations on a record of bits attach the state of a
scan with at most \(s=4(n+2)\) states and a window of at
most n future bits. The initial state and the future bits
at the end can be arbitrary. The scan records a count modulo
the smallest even integer above n, a parity and one previous
bit. In particular it does not use the future window to
update that state.

For an input expression of width A the annotated word has
the same depth, with width at most \(O((n+2)^2 A)\).
Consider the consecutive copies of one base. The starting
state evolves by iteration of a fixed map, so after at most
s copies it cycles with period at most s. Also set aside the
last n copies so that on the others the future window is
independent of the following piece. Thus the annotated
copies consist of at most s initial copies, repetitions of
one group of at most s copies, fewer than s further copies
and at most n final copies. If the run is shorter, take
the copies individually. The top concatenation has at most
\((2s+n+1)A\) pieces. Each grouped base flattens at most s
top concatenations of its individually annotated children.
Inductively their top degrees are at most \((2s+n+1)A\)
as well. The extra factor s is only on this newly flattened
level, so it does not compound down the tree. The same
calculation covers concatenating literals. Exterior readings
are constant. For example
\[
               W=1024(n+2)^2 L^2
\]
is an adequate parse width for all four readings. The
algorithm never needs to guess or undo the edits.

## What is charged to verification

The [collision clock verifier](rank_mask_clock.py) uses the
same decoder, endpoint checks, root exclusion and terminal
parity as before. In each comparison the
[relation scanner](rank_power_words.py) can now also parse
and compare all four annotated words by the box algorithm.
This costs the factor in (1) involving d and L, times a
fixed polynomial in the actual grammar sizes, taking parse
width W. The old arithmetic check still runs first.

At most \(\operatorname{poly}(n,E)R\) is needed as the factor
ratio of **annotated** difficult occurrences. A raw joint
word fixes the interior annotations up to four initial states
and two following n-bit words. Each following word has at
most \(n(E+1)\) choices by reversal and allowing a cyclic
seam, including \(n>p\) by counting the p possible starts.
This estimate also covers factors taken from a genuine
prefix in any successful probe.

A technical point is that the parser can succeed outside
its promise. In particular a successful interval need not
cause success again on every subinterval at that budget.
The [scanner](rank_disjoint.py) searches just before all
previously completed leaf ends. This includes all starts
needed by the [charged split argument](rank-product-windows.md#a-search-that-needs-no-certificates-on-subintervals).
Indeed for a previous charged k-block at v the searches
before v and \(v+k\) cover the \(k-1\) positions on either
side of v, clipped at zero. At least one interior leaf end
also covers v itself, since a charge requires subdivision.
The search before the current start u covers its preceding
\(k-1\) positions. Thus two equal length-\(2k\) extensions
of charged blocks, with starts from one to k positions
before each charge, would have supplied a copy. All such
extensions are difficult, by heredity of the **promise**.
Each charge except possibly the first gives k different
extensions. This is the required split bound even when
the parser makes additional successful checks.

## Uniformity

Run `PowerClock(d, W).packed(n)` with fixed parse parameters.
The arithmetic and split budget doubles on a genuine missed
extension as in the
[discovery proof](rank-mass-cuts.md#scale-and-discovery).
A budget polynomial in n, E, b and R suffices. The two
predicted bit streams have factor ratios at most \(E+1\).
Thus the number of probes and the sizes of their input
grammars are polynomial in these parameters. A parser makes
no change to a predicted history. Newly interned substrings
do not require the next probe to scan the entire word table.
This proves (1) for the indicated run. For fixed d one can
also simply run `PowerClock(d)`, using the doubling budget
as parse width, at polynomial cost in \(n,E,L,b,R\).

For (1) without parameters, interleave the runs for all
depths through \(2n+1\) and all dyadic parse widths through
the first power of two at least \(4^n\). Stop on the first
answer. There are polynomially many runs and the one with
width rounded up from W has the stated bound. When W exceeds
the largest width, even the literal lengths of genuine
comparisons fit. For d larger than this range the direct
scalar sweep already fits the time bound, so include it as
one more run. Interleaving is a bit algorithm for the bound.
The Python entry point runs one selected depth.

## Checks

The [tests](test_rank_power_clock.py) compare discovery
with the literal counter through width 12 and at 15 and
19. They force the new check on a word just short of
\(2^{29}\) laps at widths 2 through 5, including verification
of parity and endpoint. They also reject a corrupted interior
bit at width 6. At width 21 the default run copied 1,094
of the 1,874 ticks and found 3,728 pulses. This is a check
of the whole counter. It does not show a speedup over the
previous verifier on small packed laps.

    uv run --frozen pytest -q test_rank_power_clock.py test_rank_mask_clock.py
    python3 -c 'from rank_power_clock import PowerClock; print(PowerClock().packed(21))'
