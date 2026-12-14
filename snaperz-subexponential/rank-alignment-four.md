# Certifying one of two equalities on four compressed words

The [four-word procedure](rank_alignment_four.py) extends
[alignment on a common projection](rank-alignment.md).
The inputs are separate binary concatenation grammars for
\[
             (S,A_0),\quad (S,A_1),\quad (S,B_0),\quad (S,B_1).
\]
The shared symbol S may itself be a tuple. Values need only
support equality. The implementation uses hashable letters.
The desired condition on the four values is
\[
                 A_0(t)=A_1(t)\quad\text{or}\quad B_0(t)=B_1(t)
                 \qquad\text{at every }t .                      \tag{1}
\]
Different positions may use different equalities.

For integral scale \(L\ge1\), connect two distinct positions
i and j if both inclusive S neighborhoods of radius
\(L|i-j|\) fit and are equal. A component has a **witness**
if it contains four positions \(i_0,i_1,j_0,j_1\), allowing
repetitions, such that
\[
             A_0(i_0)\ne A_1(i_1),\qquad B_0(j_0)\ne B_1(j_1).
\]
Equivalently the component has more than one value across
the two A words and also more than one across the two B
words. Each word supplies at least one value on a nonempty
component.

**Theorem.** For grammars in a shared [word arena](local_history_words.py),
the following call takes deterministic polynomial bit work
in the grammar sizes, L and \(\log(2+N)\), with N the
maximum output length.

    from rank_alignment_four import consistent
    ok = consistent(w, a0, a1, b0, b1, scale)

True proves that all S words agree and (1) holds. Equal
S words with no witness in any component always return
True. A False result can be inconclusive. The component
condition need never be computed on the expanded positions.

## Searches from the first bin

First compare all S words. With equal projections, return
True if either pair of entire words is equal. For any four
grammar intervals we also have an inexpensive rejection of
possible witnesses. At each shared symbol record the
unique value in each interval or whether there are several.
A symbol permits an A mismatch if it occurs in both A
intervals and either has several values in one or has
different unique values. Define the B test identically.
If no symbol permits both, discard the quadruple.
Use this on the full words and again on bins. Each grammar
join combines the summaries of its two children.

Bisect a power of two covering the input and ignore empty
windows. Check singletons literally. On reaching a window
of length k with at least \(40Lk\) letters on each side,
begin the bin procedure instead. On the first call all
four windows start at the same actual position.

Use the [two-word bin rule](rank-alignment.md#intervals-and-bins)
separately on each input. Descend to the lowest original
rule containing the window and both margins. Round the
start inside that rule down to a multiple of k, obtaining
a bin of length \(m=2k\) containing the window. For \(k=1\)
use \(m=1\). Each length-k window with its margins crosses
the chosen rule's seam, so there are \(O(L)\) possible
rounded starts per rule. The bins still have at least
\(40Lk-k\) letters on both sides.

Index the four bins by \(0,1,2,3\) and their starts by
\(a_j\). After the symbol test do three searches from bin
zero. With \(r=32Lk\), find for each \(j>0\) the set
\[
 D_j=\{s: |s|<m,\quad S[a_0-r,a_0+r]=
                             S[a_j+s-r,a_j+s+r]\}.
\]
Each S slice here uses its own rule coordinates and includes
both endpoints. These are short-window searches, each giving
an arithmetic progression or an empty set. All queried
letters fit in the rules. An empty set discards this
quadruple. At \(k=1\) a surviving quadruple fails.

Otherwise split every bin into four windows of length
\(h=k/2\). Given child i of bin zero, allow child q of
bin j only when
\[
           D_j\cap[(q-i-1)h+1,\ (q-i+1)h-1]\ne\varnothing .
\]
This is the interval of possible differences of offsets
inside the **parent** bins, before rounding the children.
Recurse on all surviving combinations, at most 256,
using margins \(40Lh\) inside the current rules.

## Why reusing a result is sound

A successful quadruple excludes simultaneous inequalities
at **any** four offsets \(u_j\in[0,m)\) in its bins having
equal centered S neighborhoods of radius \(34Lk\).
Indeed if there were such offsets the values would survive
the symbol test. Each shift \(u_j-u_0\) lies in \(D_j\)
by restricting the neighborhoods to radius \(32Lk\)
about the shifted centers. At \(k=1\) this would fail the
check. Otherwise the child windows containing the offsets
pass the progression test. Their rounded bins still contain
the positions, with equal neighborhoods of the smaller
required radius. Induction proves the claim. An actual
violation of (1) has equal neighborhoods at the start of
this procedure, since all four initial windows coincide.

Consequently it is safe to cache by the four bin words
together with their S projections extended by \(34Lk\)
on both sides. Equal stored strings in different grammar
rules give the same exclusion. The implementation reuses
some equal slices even with different parse trees by
comparing with a few representatives using exact compressed
equality. Missing a reuse is harmless. Descending in
depth-first order and stopping on the first failure makes
every repeated key a previously successful one, since
width decreases strictly and the bin length determines k.

## A rejection gives a component witness

Assume the projections agree. A literal failure is already
a witness at one position. Otherwise trace the first
failure down the recursion in actual input coordinates.
Cached successes cause no descent. Let \(t_j\) be the
four positions at the failing singleton bins. Their values
satisfy the two inequalities by the symbol test.

For each \(j>0\) separately, at each width k on that
path choose any \(s\in D_j\). In global coordinates put
\(d_k=a_j+s-a_0\). As in the
[two-input failure argument](rank-alignment.md#what-a-failed-descent-implies),
each final position relative to its current bin start
lies in \([-k,3k]\), since later enlargements add less
than k on either side. Hence
\[
 |d_k-(t_j-t_0)|\le 6k,\qquad
 |d_{2k}-d_k|\le18k .
\]
The S neighborhoods at \(t_0\) and \(t_0+d_k\) agree
to radius \(32Lk-3k\) by restricting the match. This
suffices to connect \(t_0+d_k\) to \(t_0+d_{2k}\) when
both are present, allowing equality. At the outer level
the four bins came from one aligned start, so
\(|d_k|\le 4k\) and \(t_0\) is connected as well.
At the bottom \(d_1=t_j-t_0\). Thus the three paths
connect all four positions to \(t_0\) in the same
component. In particular no false rejection is possible
under the component hypothesis.

## Cost and checks

Ordinary bisection visits \(O(L)\) boundary windows per
level. With \(g_j\) reachable input rules for word j,
there are at most
\[
          O\left(L^4 \log(2+N)\prod_{j=0}^3 g_j\right)
\]
quadruple keys by the original rule and rounding count.
The slice cache can only decrease this. Each key makes
a bounded number of queries and child calls. The new
slices are used only for tests and caching. All bin
descents stay on the original rules. Summaries, projections,
slices, compressed searches and progression clipping have
polynomial bit cost including the letter sizes.

The [tests](test_rank_alignment_four.py) compare with
literal components, vary the grammar seams, corrupt both
equalities at a common position, and check a legal input
giving an inconclusive rejection at a small scale. They
also exercise large repeated words on which the two kinds
of mismatch can occur at the same symbol.

    python3 -m unittest test_rank_alignment_four
