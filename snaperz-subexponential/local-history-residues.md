# Counting from separately copied small remainders

A different sufficient condition for subexponential counting uses
small moduli on **pile sizes**. Each site and each modulus can take
its history from different places in the past. The key to checking
positivity is a signed sum of counts on those separate histories.
This avoids forming a joint word of remainders.

Take the [nonroot inverse lap](local-history.md) at times 1 through
p−1. For site i with pile x_i and support s_i, form the word

    V(i,q) = (x_i mod q, s_i, s_(i+1)),

using outside support zero. Take Q minimal with

    sum_{1<=q<=Q} phi(q) > 2n,

where phi counts the primitive q-th roots of unity. Use just the
moduli Q/2 < q <= Q, since each smaller one divides a selected one.
Write F for the maximum of one and the number of distinct length-k
substrings divided by k over these words and positive k.

**Theorem.** From n alone the [counter](residue_history.py) computes
the ordinary period, midpoint bit and pulse count in deterministic
poly(n,F) bit work. Here Q is O(sqrt(n)). Small separate grammars for
these words suffice. The occupancy criterion of the [site counter](local-history.md)
implies this criterion by applying letter maps to the
[lifted grammars](local-history-measure.md). The growth of F and the
converse on packed laps are open.

## A signed test for false positives

On the integer domain 0 through 2n we can build integer tables a_q
and a positive integer D such that

    sum_q a_q[x mod q] = D [x=0 or x>=n].                    (1)

Indeed the matrix with rows indexed by x and columns by (q,r) has
entries [x mod q = r]. If row coefficients c_x annihilate all columns,
then the polynomial with those coefficients vanishes at every q-th
root of unity for every selected q. This gives more than 2n distinct
roots, so every coefficient vanishes. Solve the full-row-rank system
over the rationals and clear denominators. Ordinary rational elimination
costs polynomial bit work, since the intermediate ratios of minors
have polynomial bit length by the determinant expansion.

The same argument shows that these residues determine all counts
of the individual integers in that domain. In particular no positive
integer through 2n has all residues zero.

For the size estimate, at most Q² times the sum of 1/d² for d>=2
of the ordered pairs in [1,Q]² have a common divisor greater than one.
The sum is at most 1/4 plus the integral of 1/t² from 2 to infinity,
hence at most 3/4. The coprime pairs on or below the diagonal therefore
number at least Q²/8, giving the square root bound.

There is a matching order-of-growth obstruction for a test based
solely on separate remainder **counts** of arbitrary integers.
If the sum of phi(q) through Q is less than n, take the monic least
common multiple of z^q−1 for q through Q. Its degree is that sum,
its coefficients are integers and its constant coefficient is a
unit. The positive and negative parts of its coefficients give two
histograms on 0 through n−1. Exactly one includes zero, yet all
their separate remainder counts and total sizes agree. This says
nothing about tests using the dynamics or order of those integers.

## Certifying a proposed interval

The predictor supplies a previous actual interval for each V(i,q).
All intervals have the same proposed length. The following tests
rely on this provenance. In particular they are not a verifier for
arbitrary untrusted words.

First check every first letter against one literal inverse tick,
stopping separately if this is the root. Within each site check
agreement of the two support bits across moduli. Check agreement
between neighbors on the shared bit. At each modulus use the
[flow comparison](local-history.md#2-checking-differently-aligned-copies)
modulo q. Specifically the outgoing flow from i is

    f_i = x_i (1−s_(i+1)) − s_i.

Compare it on the proposed interval of i and on the source interval
used at i+1, on all but the last tick. This enforces the modular
equations x'_i = x_i + f_(i−1) − f_i. Each check can shorten the
proposal to the prefix before the first failed letter, including the
one-tick delay for a flow mismatch. Every shortened-away failure
involves an incorrect prediction by that position.

Now scan the sites **from left to right**. On the surviving prefix
the preceding site has already been certified to have consistent
support and exact integer values in [0,n−1]. Use zero on the outside.
For analysis, define a candidate integer z at the present site. Start
at its true first pile. With a and u its proposed own and right
support bits, and l and y the certified left support and pile, set

    z' = z u + 1 − l       when a=1,
    z' = y − l             when a=0.

These integers agree with every proposed residue by induction. At
a=0 this uses that each genuine source has residue zero there.

**Range lemma.** Even before checking the proposed support, z stays
in [0,2n]. Every update except a=u=1 resets it to a value in [0,n].
During a run of a=u=1 it increases by zero or one at each tick.
Take any one of the proposed sources. The source pile also increases
by zero or one there. Its increments must agree exactly with those
of z, because they agree modulo q>=2. That source stays in [0,n],
so the total increase in the run is at most n. This is the step that
uses actual past intervals.

Thus a zero flag already implies integer zero. For positive flags
sum (1) at this site over the surviving prefix. Each summand table
uses just its own V(i,q), with zero weight on inactive positions.
Memoize sums at the grammar rules. The total is D times the number
of incorrect positive flags or piles reaching n or more. If positive,
binary search on prefix lengths for the first violation and cut
immediately before it. This leaves an exactly certified site on the
remaining interval. The range lemma applies anew at the next site.
Reversing the order of the site checks would lose its left-pile
hypothesis.

The remaining block satisfies the integer equations and all support
tags. It cannot contain a packed return because a head of n is
forbidden. The final row is recovered by looking up its individual
residue tuples among the n possible values. No time-indexed joint
tuple was formed.

## Construction and checks

Use the [same independent phrase predictors](local-history.md#3-finding-the-sources-without-the-words-in-advance)
on all V(i,q). A failure either ends at the root or witnesses a
wrong proposed letter, since a true block passes every test. Thus
the same bound on rounds applies, with polynomially many monitors
and O(F log²(p+1)) phrases each. Each round uses polynomially many
slice, equality and sum operations. The parity of the terminal
support is available at any modulus. This proves the theorem.

The [tests](test_residue_history.py) include a failure that survives
the modular equations and support comparisons. At n=16 take a first
row (14,1,0,1,0,...) and at each modulus q copy the two rows starting
at (14−q,1+q,0,1,0,...). The true second row is (15,0,0,1,0,...).
Every proposed second row is (15−q,0,q,1,0,...). They all report a
positive pile at site two with residue zero. The signed count catches
this error. Other tests cover independent source offsets, a block
of length 3 times 2^90 and agreement with scalar counting. Direct
runs through width 21 agreed as well.

    from residue_history import Residues
    print(Residues().packed(13))

    python3 -m unittest test_residue_history
