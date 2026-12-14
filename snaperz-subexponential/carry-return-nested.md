# Concatenation grammars with interleaved terminals

The [independent strides](carry-return-strides.md) allow a history
word to be split across several arithmetic progressions. Here we also
allow **reuse** of such an interleaved word inside larger concatenation
grammars, including repeated uses at different alignments.

Besides integer letters and binary concatenation rules, permit a rule
`interleave(Y_0,...,Y_(m−1))` of length N equal to the sum of the lane
lengths. The lane lengths are required to be the counts of indices
0≤i<N in the corresponding residues modulo m. The resulting word X
satisfies X[a+mt]=Y_a[t]. Count all lane references towards grammar
size and bound the maximum number of interleaving rules along any
root-to-letter path by a constant D. Call this the depth, counting
only interleavings. Ordinary grammars have depth zero.

## Operations at fixed depth

[NestedWords](carry_return_nested_words.py) supports the following
operations in deterministic polynomial bit work for fixed D. Include
letter bit sizes and the logarithm of word length in the cost.

* Concatenation, slicing, random access and length-preserving letter
  maps work as for [ordinary grammars](local_history_words.py), treating
  interleavings as terminals of the outer concatenation tree. On
  entering such a terminal, a slice rotates its lanes and takes
  contiguous subintervals of them.
* Sampling at stride s is polynomial also in s. Use one variant per
  residue of each concatenation rule. Sampling an interleaving of m
  lanes visits a cycle of m/gcd(m,s) lanes. In each, take the indicated
  subinterval sampled at stride s/gcd(m,s), then interleave the
  results in that cyclic order. This needs one recursive sampling
  within each lane, at one lower depth, with stride at most s.
  Crucially, if the sampling stride is m, the result comes from a
  **single lower-level lane**.
* Short-window pattern matching and the first nonzero sum of a
  bounded number of words work as proved next. Neither operation
  requires constructing the ordinary grammar of an interleaving.

### Matching

Search for a nonempty pattern P in T at starts in [lo,hi], with
hi−lo≤|P|. Use the [ordinary crossing algorithm](local_history_words.py)
on outer concatenations, with one extra case. If the pattern is an
interleaved terminal, use the case immediately. Otherwise when the
ordinary search descends the text and reaches an interleaved terminal,
use the case for the starts wholly contained in this terminal. Matches
strictly crossing an outer seam are still covered by the ordinary
crossing table.

In the extra case at least one operand is an interleaved terminal of
stride m. Split the allowed starts by residue modulo m. In one residue
write them as a+mt, 0≤t≤q. For each nonempty lane P[i::m] match it at
starts 0,...,q in T[a+i::m], trimming T to the needed length. The
lane length is at least q by the initial width bound. These are
short-window searches with the sum of the two operands' depths
strictly smaller, since the terminal operand became one lane. Intersect
the progressions for t and combine over a using the ordinary-word
progression property. Within one level the outer crossing table has at
most one entry per pair of nodes. Each entry needs only constantly
many shorter pattern searches and each search visits polynomially
many outer text nodes. The new cases make polynomially many calls on
smaller depth, with polynomial-size inputs for each. This proves the
bound by induction.

### Sums

Use the [dyadic sum scan](carry-return-linear.md) with its margins
and group certificates. At a candidate interval each operand normally
gives a template crossing an outer concatenation seam. If one operand
instead has its enlarged interval inside an interleaved terminal, use
that terminal's stride m. Split the current interval into residues
modulo m. Sample **all** the operands at each such residue within this
interval and find the first nonzero sum recursively, converting each
answer back to its original position. Again one operand reduces in
depth and the others do not increase. This case completely decides
the interval, so it causes no further descents in the outer dyadic
scan. The bound on outer visits is unchanged. This works over the
integers or modulo any supplied integer M≥2.

The [operation tests](test_carry_return_nested_words.py) use literal
comparisons at depths up to three, late sum failures, and two pulse
trains with coprime periods interleaved and repeated. The tests also
exercise the interleaved terminal cases of both base algorithms.
