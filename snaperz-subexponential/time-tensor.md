# Learning a lap by linear combinations on the time digits

A predictor can learn a binary word of length 2^K by correcting
only its **first wrong bit** on each round. Fix any binary tree on
the K digits of the index. They can occur in any order. At a node
S put the digits in its subtree on the rows of a matrix, and the
remaining digits on the columns. The entries are the target bits.
Write r_S for the rank over GF(2), and r for the maximum rank.

**Theorem.** Starting with zero, the [learner](time_tensor.py) makes
at most

    sum_(internal S with children U,V) r_S r_U r_V
      + sum_(leaves S) 2 r_S                                    (1)

mistakes. The total bit cost excluding the first-error queries is
poly(K,1+r). The algorithm does not know any ranks, pivot positions
or coefficients at the start. In particular it works for an arbitrary
interleaving of the digits in the two subtrees of each node.

## Pivots in chronological order

Use the original digit weights throughout. An assignment a on S
is the integer with all other digits cleared. Adding assignments on
disjoint sets simply combines them. For the matrix M at S start with
residual R=M. Take the nonzero entry with smallest time a+b, put

    f(x) = R(x,b),      g(y) = R(a,y),      R <- R + f g^T,

and continue until R vanishes. The column and row used as pivots
vanish in the update. Each step reduces the rank by one, by Gaussian
elimination at a nonzero entry. Both f and g start with a one at
their respective leaders a,b and vanish at smaller arguments. Thus
all changed entries have time at least a+b, and the pivot times
increase strictly. Write a_i,b_i,f_i,g_i for this list at S. Each
side is a basis for its corresponding space of M. At the root a
nonzero word has a single f, the word itself.

The pivots with time below T are determined by the word below T.
For these pivots the entries f_i(x) with x+b_i<T and g_i(y) with
a_i+y<T are also determined. Indeed an elimination can affect an
entry only by using two entries at equal or earlier times. This
argument applies to every node independently.

## The coefficients that can first matter now

At a leaf use the two values f_i(x) as coefficients. At an internal
node S with children U,V there is a unique expansion

    f_i^S = sum_(j,k) C_ijk f_j^U f_k^V.                      (2)

Every f_i^S is a combination of columns of M_S. Fixing either
child argument leaves a combination of columns at the other child.
Expanding successively in the two child bases proves (2).
Attach time b_i+x to a leaf entry, and time

    b_i^S + a_j^U + a_k^V                                      (3)

to C_ijk. Three conditions on a nonzero coefficient are essential.

    a_i^S <= a_j^U + a_k^V,
    b_j^U <= b_i^S + a_k^V,
    b_k^V <= b_i^S + a_j^U.                                   (4)

The first follows by expanding in increasing order of the distinct
leaders of the products in (2). For the second, f_i^S is a
combination of columns of M_S at outside indices at most b_i^S.
This follows inductively from the pivot formula, since g_l(b_i)
vanishes for b_l>b_i. At fixed V argument y, the coefficient of
f_j^U in that combination is a sum of g_j^U at arguments at most
b_i^S+y. It vanishes for b_i^S+y<b_j^U. Expanding this coefficient
as a function of y in the V basis proves the second inequality by
triangularity. Exchanging the children proves the third.

**Causality of the coefficients.** A nonzero coefficient with
time below T uses only pivots with time below T, by (4). It can
be recovered from any completion of that prefix. To see the latter,
eliminate products in (2) in increasing order of their leaders.
When considering a leader x+y, its residual value uses f_i^S(x+y)
and earlier nonzero terms. A term with child leaders x',y'
contributes only for x'<=x and y'<=y. By (4) its child evaluations
use times at most b_i^S+x+y. All these evaluations are known from
the prefix. Terms with either child pivot still unknown cannot
have a nonzero coefficient at this time. This proves the claim by
induction, including for a prefix with an arbitrary continuation.

Conversely, computing the word at time t needs only coefficients
at times at most t. Start at the root and expand a nonzero term
on its actual digit assignments. Its child leaders are at most
the respective assignments. If the parent's outside leader is at
most the actual outside assignment, inequalities (4) give the same
property for the children. The induction begins with outside index
zero. Thus (3) is at most t, including at the leaves.

## Learning without enumerating time

Given the true prefix below T, use (2) with every coefficient at
time T or later set to zero. This preserves that prefix. To update,
take the first mismatch t, flip the predicted bit there and apply
this construction at T=t+1. The input to the construction agrees
with the target up to and including t. All its later guesses are
irrelevant. If the previous threshold was T', a mismatch at t
requires some nonzero target coefficient with time in [T',t].
These intervals are disjoint, proving (1).

A word is stored as a directed acyclic graph on the digit tree.
A node function is a sum of products of two child functions. A
leaf has just two bits. Use symmetric difference for addition.
Pointwise multiplication by another such word pairs the two sets
of functions at each node, with products expanded distributively
and shared. A fixed number of additions and multiplications on
polynomial size inputs thus has polynomial cost. A single-bit
correction adds just the product testing each digit. Each prediction
has at most r node functions per node by (4), with at most r² pairs
per function. No successive growth of the representation is needed.

Here is how to perform the pivot operations on these graphs.

1. For the functions stored at S take a basis with distinct leading
   assignments. Store those assignments and each function's values
   on them. The sample determines every function in the span and
   contains its first one if nonzero. On a leaf use the two inputs.
   At a parent evaluate on pairs of child samples and perform row
   elimination there, using the original digit weights. This works
   because products of the two triangular bases have distinct leaders
   on that grid. In particular this gives the first one of a word.
2. In the opposite direction sample the coefficients of the stored
   functions at S in the final output, as functions of the outside
   digits. At the root use constant one. At a child, each coefficient
   is a sum of products of a parent coefficient and a sibling function.
   Use step 1 with those two samples.
3. At S evaluate the word on the child grid of step 1 and the outside
   sample of step 2. Every residual stays in the same row and column
   spans or their subspaces. Thus the earliest nonzero entry on this
   grid is the true earliest one. Elimination gives each f_i on the
   child grid, enough to expand it by its children's triangular bases
   as in (2). On a leaf keep its two values directly.

All grids and tables have polynomial size in the input graph and K.
In (1) a tree is supplied as a layout, with no advice about the word.
A uniform application must also pay for finding or specifying that
tree.

## A separation from copying exact substrings

Take k=2^b. Write a time index as two k-bit strings x,y followed
by a b-bit address j. Consider

    w(x,y,j) = [x=y] x_j.

The word contains every binary word of length k as a consecutive
block. Thus the [substring ratio](local-history.md) is at least
2^k/k. At the split after x its binary rank is 2^k-1, since all
nonzero rows have disjoint support. Instead pair corresponding
digits of x and y, combine the pairs by a binary tree, and attach
the address subtree at the root. Across any cut above whole pairs
or within the address the rank is at most k by summing over j.
A single digit has rank at most two.

The [tests](test_time_tensor.py) verify causality on every length-eight
word in three layouts, compare each rank with direct matrix elimination
on random examples and learn the k=16 example using first errors only.
This is a separation between word descriptions. It makes no claim
that these words occur on a packed Snaperz lap.

## The packed counter

Use K equal to the bit length of the Catalan number C_n, so even
time C_n has an index. From the packed start take inverse sweeps.
For each site i and occupancy a use the binary word

    X_(i,a)(t) = [site i has a units at time t]   for 0 <= t <= p,

zero elsewhere. This includes the return. Fix one digit tree shared
by all sites and let r be the largest rank over all these words and
all nodes of the tree. The [counter](time_tensor.py) computes p,
terminal parity and the physical pulse count in **poly(n,r) bit
work from n and the layout alone**. In the default layout the
digits in ordinary order are recursively split into equal halves
up to rounding. Neither p nor a compressed history is required.
A uniform construction of layouts with r=exp(o(n)) would suffice
for subexponential counting. This growth bound is open.

Start each learner with the prescribed bit at time zero. Keep the
whole predicted words, and form a one-step inverse prediction by
the following rule. For consecutive occupancies a,b,c the new
central occupancy is

    max(a-1,0)               if b=0,
    [a=0] + b [c>0]          otherwise.

Use exterior zeros. This is the [simultaneous flux](ring-support.md)
written at a single cell. Sum the products of the three one-hot
indicators giving each output. This is binary arithmetic on the
verified prefix, with just one contributing triple. The code
factors the expression using the tests for zero.

Compare the inverse prediction delayed by one with the learner's
current word, ignoring time zero. Delay costs a polynomial factor
even for interleaved digit trees. Sum over the K possibilities
for the lowest set bit j of t. On that cube, t-1 flips the digits
through j, a separate substitution on each leaf. Zero has no such
bit and gives zero. The first nonzero test locates the earliest
disagreement over all sites and occupancies. Separately locate
the first positive time with predicted head n.

If the head marker occurs strictly before any disagreement, all
bits through it are genuine by induction and it gives the first
return. Count last-site ones strictly before this marker modulo
two. The prefix mask is a disjoint sum of at most K digit cubes,
by the highest differing bit in a comparison. After masking, each
sum over all times factors into sums over child assignments. Apply
[terminal parity](canonical-membership-counting.md), which is the
same in either direction of traversal.

Otherwise every disagreement at the earliest time must be flipped.
The whole preceding row has already been verified, so each flip is
a first-error query answered exactly. There may be many errors at
later times, and no correctness of those predictions is assumed.
The first disagreement cannot be after p unless the marker already
stopped the procedure. Therefore the zero padding contributes no
additional learning requirement. Summing (1) over n(n+1) learners
bounds all corrections. The branch at n=1 is direct.

Run `python3 -m unittest test_time_tensor` for direct counts in two
layouts and the local rule on every Catalan state through n=7.

    from time_tensor import packed
    work = {}
    print(packed(10, ledger=work))
    print(work)

At n up to 12 the default layout still takes p+1 rounds. The proof
controls construction cost, and these small cases show no saving
in elapsed steps. The [all-time lower bound](binary-time-obstruction.md)
uses indices extending to order p² and does not apply to these
single-lap words.

## Logarithmically many streams per site

The option `packed(n, binary=True)` uses only the binary digits of
shifted occupancies. Put B equal to the smallest power of two at
least n, and use

    U_i = x_i + h_i,    h_0 = B-n,    h_i = B-1 for i>0.

Use the digits from the units through B. At the head the high bit
is exactly the return marker. At every other site it is the support
bit, including the terminal readout. Head support is constant one
on genuine rows. As before, only times 0 through p matter.

The same poly(n,r) bound holds using just these individual digit
ranks. Each digit is a sum of at most n+1 one-hot streams, so the
earlier bound implies this one. Expanding one-hot tests as products
of all the digits could instead cost an exponent growing with n.
The following check avoids those products.

Let L and R be the old left and right support bits, with zero at
missing sites. Write the new code Y at i as X+C+(1-L). Select
one of three inputs and constants using the old supports.

| Condition | X | C |
|---|---|---|
| Empty site | U_(i-1) | h_i-h_(i-1)-1 |
| Occupied site with R=1 | U_i | 0 |
| Occupied site with R=0 | 0 | h_i |

The first case never applies at the head. All answers fit in the
chosen number of digits, so check the addition modulo 2B. At bit
j require Y_j to be the XOR of X_j, the j-th digit of C and the
incoming carry. The initial carry is 1-L. For the next carry use

    X_j AND (NOT Y_j)     if the constant bit is zero,
    X_j OR  (NOT Y_j)     if the constant bit is one.

These are the two binary addition tables with the incoming carry
eliminated. Thus every check is of constant degree in time streams,
even at the top bit. On a given tick, induction from low to high
forces the unique correct digits. A wrong low digit can also make
a correct higher digit fail a check. At the first failing time
evaluate the verified previous row and perform the scalar local
update to identify exactly which digits to correct.

## The best possible layout on four packed inputs

Let d be the bit length of p. Consider the maximum rank over all
sites, streams and tree nodes, minimized over all common binary
trees on the time bits. For each of the two encodings above these
four minima are exact.

| n | p | d | Low bits tested | Unordered splits tested | Minimum |
|---:|---:|---:|---:|---:|---:|
| 31 | 115318 | 17 | 16 | 25883 | 64 |
| 35 | 201661 | 18 | 16 | 25883 | 64 |
| 50 | 439822 | 19 | 19 | 218348 | 108 |
| 69 | 1125011 | 21 | 19 | 218348 | 128 |

These minima equal the **worst-case upper bounds** for arbitrary
binary words supported on times 0 through p. To see the upper
bounds, separate the d active bits into three groups of sizes
l,l,d-2l with the last group the most significant bits. Join three
trees at one vertex and root by subdividing an edge. A cut inside
one of the first two trees has rank at most 2^l. In the last tree
at most ceil((p+1)/2^(2l)) group assignments occur, so this also
bounds every cut there by restriction to the separated digits.
Attach all additional high bits as a separate subtree testing zero.
Use l=6 on the first three examples and l=7 at width 69.

For the lower bound fix every digit above the tested m low bits
to zero. Any original tree induces a tree on these m leaves by
deleting the fixed leaves and suppressing vertices of degree two.
Each induced edge represents some original edge, so the new ranks
are at most the originals. Some edge separates at least ceil(m/3)
leaves on both sides. Indeed move toward any branch with more than
half the leaves until there is none, then choose a largest branch
among at most three.

The [finite check](time_tensor_measure.cpp) tries every such unordered
split. At each split it takes the smaller side as rows, using only
the first r assignments for the claimed minimum r. It tests a
non-head site's support tape by subtracting column zero from each
column, then performing ordinary binary elimination. The resulting
rank lower bound applies to the complement too. For a window strictly
inside the lap this tests both the shifted high bit and the one-hot
zero indicator. At width 50 the window crosses the return, so test
both modes separately with the required zero padding. At every
split at least one of the listed sites attains r.

    g++ -O3 -march=native -std=c++17 time_tensor_measure.cpp -o /tmp/time-tensor
    /tmp/time-tensor 31 16 positive 18
    /tmp/time-tensor 35 16 positive 17
    /tmp/time-tensor 50 19 positive 24 26 22
    /tmp/time-tensor 50 19 empty 24 26 22
    /tmp/time-tensor 69 19 positive 26 24 22

The output gives n, m, mode, number of unpadded times, splits,
lower bound, number of unsuccessful splits, then how often each
site first met the target. For the periods themselves use the
[direct layer counter](layer-clock.md). This is a finite test of a
growth criterion. It gives no asymptotic lower bound.
