# Counting a packed lap with separate binary pattern indicators

A window of the [Fredkin sweep](facilitated-sweep.md) has a few
unprocessed input bits, two bits which earlier gates may have touched,
and an output prefix determined by the window alone. These three views
let us use a separate clock for **each individual pattern**, including
when the window length grows with the row width. Neither the sequence
of whole patterns nor the individual input bit histories enter the cost.

Take a packed lap of width n starting at the root, with p ticks and
tape length L=2n. Number bits starting at zero. Choose 3≤b≤L. For each
0≤j≤L−b write B_j(t) for the b bits beginning at j immediately before
gate j at tick t. For each pattern u occurring there, define

    C(j,u)[t] = [B_j(t) = u],       0≤t<p.

Let S count the pairs (j,u) which occur. Let Z be the maximum, over
these binary words and k≥1, of the number of distinct length-k factors
divided by k. Use ordinary factors without wrapping around the end.

**Theorem.** [Patterns().packed(n,b)](carry_return_patterns.py) computes
p, epsilon and the physical pulse count deterministically in
poly(n,S,Z) bit work. It also constructs a separate concatenation
grammar for every indicator. For n=1 use the direct answer.

In particular S≤(L−b+1)2^b. For any computable choice b=o(n) with
subexponential selection cost it suffices to show Z=exp(o(n)). One
can also try all lengths in parallel with polynomial overhead and use
the first answer. A bound on the minimum of S+Z over b would suffice.
The theorem gives no such growth bound.

## Checking the first error

Write G for the single controlled swap of the second and third bits at
a leading one. Write F for a complete left-to-right Fredkin sweep on a
b-bit word. Thus F applies the b−2 gates wholly inside the word. Take
a candidate interval with one separately proposed binary word C(j,u)
per known key. Unlisted patterns have implicit zero words. The first
frame must agree with the known correct next frame, which costs one
literal sweep. Check the following two families of equations.

* **Across neighboring gates.** For j<L−b and every (b−1)-bit word v,
  compare the sum of C(j,u) over u with G(u)[1:b]=v to the sum of
  C(j+1,w) over w with w[0:b−1]=v. Each side has at most two terms
  since G permutes the b-bit patterns. The gate can touch only bits
  inside the first window. The windows therefore agree on the overlap
  after applying G.
* **Across ticks.** For each position i from 0 to L−b+2 take the
  interval of b−2 bits beginning there. Its input at the next tick is
  a projection of B_a at that tick, with a=max(0,i−2). Its output at
  the current tick is a projection of F(B_c), with c=min(i,L−b).
  In each case project to that same absolute interval. For every
  (b−2)-bit word v compare the two sums of indicators projecting to v.
  There are at most four terms per side since F is a permutation. Only
  compare pairs of ticks contained in the candidate.

For the input claim, the first window at 0 sees the entire initial
block. At any positive a, bits from offset two onward have never been
touched. For the output claim, after the internal sweep of window c
every bit except possibly the last has finalized. The next control is
at c+b−2 and can change only bits from c+b−1 on. In the last window
all bits have finalized.

Suppose a tick is correct. The vertical equations imply that every
window at the next tick has exactly one present pattern, since its
suffix projection appears in the equations and the correct preceding
output contributes exactly one unit. They force every suffix of length
b−2 and all input bits in the first window, including positions 0 and
1 by the extra intervals i=0,1. Now go from left to right. The
horizontal tests fix the first b−1 bits of each succeeding window,
which together with the suffix fix its entire pattern. The correct
Fredkin windows satisfy the tests, proving uniqueness. This induction
also covers b=L, when there is just one window.

Use [the deterministic sum test](carry-return-linear.md) to find the
first failed equation, charging vertical failure to the later tick.
There are at most eight signed streams per equation and only O(S)
nontrivial equations. The first failure coincides with the first
incorrect predicted frame. To read the successor tape after a verified
interval, take the leading bit at every window except the last, then
the complete F image of the last window.

## Discovery and termination

Use one [online phrase predictor](local-history.md) per observed key.
Take a common proposed length up to the shortest offered copy and the
next horizon. Accept the good prefix and do the next tick literally
when an offer fails or a predictor requests a literal. A newly seen
pattern must first occur at a literal, since its implicit history so
far predicts zeros. Initialize its earlier all-zero word by doubling,
with the last zero as a single anchor if the word was nonempty. Every
factor of that earlier prefix has an occurrence ending at the anchor.
The predictor proof for subsequent phrases thus applies unchanged,
allowing one extra initial phrase. In particular every failed copy or
request for a literal can still be charged to some individual predictor.

Use horizons 2h for h=1,2,4,8,... . At a horizon take the indicators
for the initially present patterns, one per j. For each one find all
shifts 1≤s≤h matching its entire length-h prefix. These starts form an
arithmetic progression returned by the [short-window search](local_history_words.py).
Intersect the progressions. A common shift already forces equality of
all windows at that tick to their initial values, hence forces equality
of all input bits to the packed tape. Conversely p is a common shift
whenever p≤h. Stop at the first nonempty intersection and take its
minimum, which is exactly p. Thus the last horizon is less than 4p
and there are O(n) extra copy truncations, since p≤4^n.

The substring ratio at any such horizon is at most Z+1. For k≤p at
most k−1 new factors can cross a lap seam, and for k>p there are at
most p phases. The predictor bound therefore gives polynomially many
rounds in n,S,Z. All word lengths and shifts have O(n) bits. A search
progression can be normalized to step one for a singleton, or its
step can be kept as an lcm of O(S) integers of O(n) bits. Either choice
gives polynomial bit work. Read epsilon by the usual midpoint rule.
When p is even the penultimate input bit at time p/2 is the terminal
occupancy, and for odd p take epsilon=0.

## Measuring a binary history from its occurrences

For growth questions Z can equivalently be replaced, up to polynomial
cost in n and Z, by the maximum substring ratio of the successive
distance words for the occurrences of each individual pattern. Indeed a
binary grammar gives a gap grammar with at most one extra distance at a
concatenation seam. Compute it from the two bordering zero runs when
both children have a one. Conversely encode each distance d by d−1
zeros and one, adding the initial zeros, first one and trailing zeros
separately. Doubling costs O(n) per distinct distance. The equivalence
follows from the [substring ratio and grammar bounds](local-history.md).

There is also a direct exact measurement of the binary ratio. Given a
binary word of length m by the increasing positions of its r ones,
[sparse_peak](carry_return_sparse.h) takes O(1+r log(r+1)) operations
on O(log(m+2))-bit integers and O(1+r) space. This can measure all the
indicator ratios of a column in O(p log(p+1)) total work regardless of
the number of distinct patterns there.

Build the compact trie of suffixes starting at ones. A nonzero factor
is a run of x initial zeros, then a prefix of one of these suffixes.
For an edge from a parent of depth a−1 to a node of depth d let z be
the largest preceding zero run at any suffix below this edge, counting
also a suffix terminating at the node itself. For every prefix depth
h in [a,d] the possible x are exactly [0,z]. The edge thus contributes
to the distinct factor counts by length the convolution

    1_[a,d] * 1_[0,z].

No factor is counted twice since its first one recovers x and its
remaining bits determine the trie location. Add the all-zero factors
separately up to the longest zero run. The second difference of the
convolution consists of four signed points, +1 at a and d+z+2, −1 at
d+1 and a+z+1. Sort and accumulate these points for all edges. Between
changes the count is affine in k and its ratio to k is monotone, so
checking both endpoints suffices.

For the trie, sort suffixes of the successive distance list with larger
distances ordered first and append a unique smallest sentinel at the
last one. This order matches the binary suffix order since a longer
gap keeps a zero at the next differing bit. The last suffix has only
zeros after its one and is smallest, regardless of the trailing run.
If two suffixes have t common distances, the binary common-prefix
length is the sum of these t distances plus the lesser next distance,
using distance to the end of the word if a suffix has no next one.
Use the [suffix array](local_history_measure.h) on compressed gap
ranks and the usual linear adjacent common-prefix scan. A stack of
open trie nodes closes edges at these depths and propagates maxima
of preceding zero runs to their parents. This accounts for O(r)
edges including the case of one suffix ending inside another.

## Literal measurements

The [scanner](carry_return_pattern_measure.cpp) simulates the forward
lap and stores one bit per time and tape position. At one position at
a time it collects the occurrence lists of the B patterns, then uses
sparse or [ordinary](local_history_measure.h) suffix arrays. An
indicator with r ones has ratio at most r+1 since every nonzero
length-k substring has a one at one of k offsets. Thus a list may be
skipped when it cannot beat an existing maximum. This skip still
counts its pattern towards S.

Each cell below gives S and the exact maximizing ratio d/k. The
winning pattern at b=6 is `000011` at j=28 in all four cases, and at
b=9 it is `000001111` at j=27 in all four. Increasing b to 18 does
lower the peak, at a large cost in the number of patterns. In these
four cases S then exceeds the period. There is no indication here that
letting the length grow solves the problem.

| b | n=31 | n=35 | n=50 | n=69 |
|---|---|---|---|---|
| 3 | 443, 31520/33 | 510, 61921/35 | 745, 148072/41 | 1049, 288368/43 |
| 6 | 2443, 70141/29 | 2965, 97987/29 | 4194, 178367/44 | 6187, 316979/46 |
| 9 | 12721, 59223/41 | 16781, 86001/40 | 17558, 172982/53 | 26978, 299724/54 |
| 12 | 64784, 51689/92 | 96748, 67841/86 | 66811, 170439/86 | 107983, 303305/92 |
| 15 | 234020, 93133/300 | 439848, 130407/303 | 236298, 258027/256 | 418611, 491115/294 |
| 18 | 465788, 83762/463 | 1071304, 125822/463 | 738139, 249518/444 | 1489082, 436455/452 |

Reproduce the table with

    g++ -std=c++17 -O3 carry_return_pattern_measure.cpp -o /tmp/patterns
    for n in 31 35 50 69; do
      for b in 3 6 9 12 15 18; do /tmp/patterns "$n" "$b"; done
    done

Output fields are n, b, p, S, d, k, j, pattern in tape order, and
number of ones of the winning indicator. Optional trailing arguments
are a period cap (default 2000000) and one position to measure instead
of all positions. This literal tool uses b≤64. Run
`python3 -m unittest test_carry_return_patterns test_carry_return_pattern_measure`
for the discovery counter, perturbed histories, a long compressed lap,
literal scanner comparisons and the exhaustive short binary ratio check.

## Two parity bits per gate

There is a second binary criterion using no pattern indicators at all.
For each tick write U and V for the **prefix parities** of the input
and output tape respectively. The prefix includes its indexed bit. Use
V_{−1}=0, V_0=1 and V_{L−1}=n mod 2. At every gate i from 0 to L−3
one extra bit R_i suffices. Impose just the congruence

    2 V_(i+1) + 2 U_(i+1) + V_i − V_(i−1) − U_(i+2) + R_i = 0 mod 4.    (1)

**Claim.** Given U, (1) determines all V and R uniquely. V is the
true successor and R_i = V_(i−1) xor V_i xor U_(i+2).

Indeed the control bit is C=V_(i−1) xor V_i. The parity of the
following two bits at that gate is P=V_i xor U_(i+2), since the
preceding gates act entirely within the prefix through i+2. The
swap changes prefix parity through i+1 exactly when C and P are both
one, and no other gate can change this particular parity. Thus

    V_(i+1) = U_(i+1) xor (C and P).

For bits a,b,c the expression (a xor b) and (b xor c) is b xor
maj(a,b,c). Twice the majority equals a+b+c−(a xor b xor c) over the
integers. Apply this with a=V_(i−1), b=V_i, c=U_(i+2), and multiply
the update by two modulo four. This gives (1). Conversely for each
successive i the unknown pair (V_(i+1),R_i) enters as twice the
first bit plus the second, so it is uniquely determined.

The [parity counter](carry_return_parity.py) keeps independent words
V_j for 1≤j≤L−2 and R_i for 0≤i≤L−3. Let Z' be the largest substring
ratio of these 2(L−2) words over one lap. Deterministic bit work is
poly(n,Z'). Use the same binary discovery routine as above. Check
the first proposed frame literally and for each later frame substitute
the preceding V for U. The [modular sum verifier](carry-return-linear.md#arbitrary-integer-modulus-without-factoring)
finds the first violation of (1) using at most six independent words
per congruence. By uniqueness this is the first wrong frame even for
errors only in R. For termination, intersect half-prefix matches for
all stored V words. Unstored all-zero words impose no condition. The
first frame now represents the **successor** of the packed input.
Equality of its prefix parities gives equality of the whole successor
tape, and invertibility gives the same return test. At even p read
the penultimate tape bit as V_(L−2) xor V_(L−3) at index p/2−1.

Run `/tmp/patterns --parity n` to obtain n, period, and triples
(d,k,position) maximizing d/k separately for V and R. An optional
last argument changes the period cap. [Tests](test_carry_return_parity.py)
compare the update to the ordinary sweep on all Catalan rows through
width eight and exercise the binary verifier and packed counter.

| n | V maximum | position | R maximum | position |
|---|---|---|---|---|
| 31 | 29120/23 | 48 | 32578/20 | 47 |
| 35 | 56588/24 | 49 | 62431/21 | 48 |
| 50 | 140939/32 | 57 | 143066/26 | 57 |
| 69 | 274092/33 | 58 | 281080/27 | 58 |

These are fewer separate histories than at b=3 above. The peak ratio
is higher in each case. The modular argument establishes an exact
alternative criterion, with no asymptotic improvement proved here.
