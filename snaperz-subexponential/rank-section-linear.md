# Verifying compressed section lengths with arbitrary endpoint gaps

Use the [binary endpoint test](rank-section-endpoints.md) with
\(h\in\{3,4\}\) and \(d\in\{1,2\}\). A section consists of gaps
of sizes \(h,h+d\) summing to 438. Either size is allowed at
either end. The bits Z and Y mark long gaps, forcing a mark on
the first and last gap of each section respectively.

**Theorem.** Give the first s bits of Z for a delay \(s\ge2\)
and a binary concatenation grammar of G rules for the **number
of gaps per section**. There is at most one compatible gap word
satisfying \(Z_{k+s}=Y_k\) wherever both positions exist.
Existence and an optional prescribed final queue can be checked
in polynomial time in G and s. After verification any individual
gap can be read in polynomial time, even for an exponentially
long list of sections.

This is a test of the delay equation. Additional
[physical constraints](rank-section-endpoints-physical.md)
may rule out the word. The result requires a supplied grammar
and leaves the complexity of finding one open.

## A formal queue map

Start with the s supplied bits, padding arbitrarily if the
entire word has fewer gaps. Remove Z and append Y at each
gap. Write q for the queue on entering a section of m gaps.
The first bit \(q_0\) must be one. Let a indicate that the
first gap is long. At offset \(0\le j<m\) the long bit is
\[
 b_j =
 \begin{cases}
 a & s\mid j,\\
 q_{j\bmod s} & s\nmid j .
 \end{cases}
\]
Indeed all later Z bits in this section are either still in
the original queue or read from a previous Y within the
section. The last Y override is too late to affect them.

Reject m unless \(L=(438-mh)/d\) is an integer in \([0,m]\).
Counting the long gaps gives the affine expression
\[
 a=\frac{L-\sum_{1\le j<m,\ s\nmid j} q_{j\bmod s}}
          {\lceil m/s\rceil}.
\]
It determines the section uniquely. The next queue is the
last s entries of \(q\,b_0\cdots b_{m-2}\,1\), also affine.
In particular the forced last Y replaces even a short final
gap. At the end of the entire list there is no requirement
for another section start. Requiring the final queue to
equal the initial one tests cyclic continuation.

Use homogeneous columns \(v=(q,1)\) over the field modulo
257. Each denominator is invertible since \(m\le146\).
The two necessary local tests are
\[
                     q_0-1=0,\qquad a(a-1)=0 .
\]
They are sufficient on binary input. The second test selects
a bit, so the resulting integer long count and L belong to
\([0,m]\) and agree modulo 257. They are therefore equal.
The output queue is binary again, proving sufficiency by
induction through the expanded list.

## Keeping only a basis of entering queues

Each grammar rule is a feasible terminal m or a concatenation of
two earlier rules. The last rule is the root. Compute the gap
counts by addition and the formal matrices by composition,
\(M_{AB}=M_B M_A\). This makes sense even on invalid inputs.

Lift a column v to all products \(v_i v_j\), \(i\le j\).
The dimension is \(D=(s+1)(s+2)/2\). Both tests are linear
in this lift, which includes constants and degree-one terms.
Every formal matrix M acts linearly on lifts since each
\((Mv)_i(Mv)_j\) expands as a linear combination of the
same products.

In reverse rule order maintain a collection of candidate
entering columns. Seed the root with the initial column.
At a concatenation keep a subset of candidates whose lifts
form a basis for their span, using Gaussian elimination.
For each retained v send v to A and \(M_A v\) to B.
At terminals check both tests on every candidate.

At each rule the incoming lifts and the lifts of the formal
inputs at every occurrence of the rule span the same subspace.
This follows by
induction from the linear action on lifts, taking the sum
of the contributions from all parents. Thus checking the
representatives checks every occurrence, even if an earlier
formal input was invalid. Keeping the original columns that
supplied the pivots avoids having to invert a lift.

Each edge carries at most D columns. Ordinary elimination
takes \(O(GD^3)\) field operations in total, including the
lower costs of matrix products and evaluating maps.
The gap counts have \(O(G)\) bits each. For random access
descend from the root with the initial column. On entering
a right child, subtract the left gap count and apply the
left matrix. Evaluate the bit formula at the terminal. This
costs \(O(Gs^2)\) field operations and \(O(G)\) operations
on counts.

## Example and checks

In the [delay-ten branching example](rank-section-endpoints.md#genuine-branching-in-the-words)
the same terminal 129 is visited with three different queues.
The next example appends the single-section loop of length
133, then doubles the combined word 140 times.

    from rank_section_linear import EndpointWord

    seed = tuple(map(int, "1001001001"))
    rules = [129, 133, (0, 0), (2, 0), (3, 1)]
    for _ in range(140):
        j = len(rules) - 1
        rules.append((j, j))
    word = EndpointWord(3, 1, seed, rules, final=seed)
    assert word.size == 520 * 2**140
    assert word.gap(word.size - 1) == 3

The [implementation](rank_section_linear.py) exposes the
homogeneous matrix for rule i as `word.maps[i]`. The
[tests](test_rank_section_linear.py) compare with direct
simulation for delays two through five, check both branching
examples, reject an incompatible final pair of sections after
an exponentially long prefix, and exercise the basis reduction.

    python3 -m pytest -q test_rank_section_linear.py
