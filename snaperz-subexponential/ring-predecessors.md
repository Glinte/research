# Ring predecessors and the exact density-one singularity

Put the existing inverse flux rule on a ring of N labelled cells:

    F(x)_i=x_i+f(x_(i-1),x_i)-f(x_i,x_(i+1)),
    f(a,b)=a[b=0]-[a>0],                              (1)

with indices modulo N. It preserves nonnegativity and total mass M.
Three exact results follow.

* If M<N, the ring is a permutation conjugate to independent Catalan
  blocks with invariant separator positions. At M=N-1 it is exactly
  N disjoint copies of the ordinary inverse Catalan permutation.
* Every ring state, at every mass, has at most three predecessors.
  A three-state carrier recognizes their number and constructs all of
  them in O(N) gates. Three occur only for an even ring of all ones.
* The numbers of states with zero, one, two, or three predecessors have
  an exact O(N)-term formula. At critical mass M=N, the number with no
  predecessor is `2^(N-1)` for even N and `2^(N-1)-1` for odd N.

The singularity here is failure of bijectivity at density one; no
claim about a thermodynamic phase transition is needed. The canonical
Snaperz period is preserved exactly by the one-vacancy embedding, so
this reformulation does not itself shorten its computation.

## 1. The subcritical cyclic forest

Repeat x periodically on the whole integer line and integrate increments
`x_i-1`. If M<N, the height decreases by d=N-M each circuit. Its strict
descending records exist in both directions, are periodic with period
N, and give exactly d separator cells per circuit. The same argument
as in the [stationary renewal forest](bulk-renewal.md) partitions x into
d cyclically ordered words `u||0`, each u Catalan or empty.

These separators are intrinsic: they are the strict descending records
of the periodic lift, independently of the chosen spatial origin.
Each component's last coordinate is at most one in every Catalan phase,
so both fluxes adjacent to its extra zero vanish. Formula (1) therefore
acts by I on each u and fixes its separator. The same partition remains
valid at every step, and each component is a finite permutation.

An O(N) parser rotates after the first global minimum of the finite
prefix heights. The rotated path stays above its final height -d and
reaches that height for the first time at its end. Split at successive
first descents by one. Each removed final zero is a separator, and
each intervening word is Catalan. The periodic-lift argument proves
that rotating the input simply rotates the resulting separator set.

For d=1 there is exactly one separator s. Reading immediately after s
gives a unique state u in C_(N-1), and

    F <-> (s,u) |-> (s,I_(N-1)u).                     (2)

In particular R_n||0 on a ring of n+1 cells has primitive period p_n.
Its number of visits with coordinate n-1 equal to one is exactly v_n.
Thus both the period and the parity needed for the physical pulse count
are retained, without a clock multiplier or an unspecified observation.

## 2. All predecessors from a closed carrier

Apply the ordinary gate g to a carrier c and the next input b. The
outgoing carrier is

    h_b(c)=b if c=0;  0 if c=1;  b+1 if c>=2.         (3)

For a target x, start a carrier at cell zero, process inputs
`x_1,...,x_(N-1),x_0`, and require the final carrier to equal the first.
The gate's left outputs are a predecessor y of x.

To prove both directions, given `F(y)=x` put

    c_i=y_i-f(y_i,y_(i+1)).

If y_i=0 then c_i=0. If y_i>0 and y_(i+1)=0 then c_i=1. Otherwise
c_i=y_i+1>=2. In these three cases direct substitution gives

    g(c_i,x_(i+1))=(y_i,c_(i+1)).                     (4)

Conversely a closed carrier run has `y_i>0` precisely when `c_i>0`.
If c_i=1 its next carrier is zero; if c_i>=2 its next carrier is
positive. These facts recover the same three cases, the fluxes, and
(1). Thus closed runs and predecessors are in bijection, including
their actual coordinates, not just a count.

After one input, h_b depends only on whether the original carrier was
0, 1, or at least 2. The induced category maps, in that order, are

    b=0:    (0,0,1),
    b=1:    (1,0,2),
    b>=2:   (2,0,2).                                 (5)

Let H be their composition over one circuit. Each fixed category of H
has exactly one fixed actual carrier: apply the full exact composition
to any representative of that category. Every predecessor arises this
way. Consequently the number of predecessors is the number of fixed
categories of H, at most three. Category composition needs 3N tiny
transitions. Propagating representatives and then emitting all actual
predecessors needs at most 6N gates and O(N) output coordinates.

The maps in (5) generate a 23-element transformation monoid. That
finite census is an implementation check; the three-state proof does
not rely on guessing or learning its transition table.

Only b=1 induces a bijection of the three categories. Therefore H can
have three fixed categories only if every input is one. In that case
it is a transposition raised to N, giving three fixed categories for
even N and one for odd N. This also proves the claimed uniqueness of
the triple-predecessor target.

## 3. Count noncoalescing carrier pairs

Write alpha={0,1}, beta={0,2}, gamma={1,2}. A pair survives an input
if its two categories remain distinct. Mark input mass by z and put
`h=z^2/(1-z)`, the weight of an arbitrary input at least two. On these
three unordered pairs, the transition-weight matrix is

             [ z   h    0 ]
    U(z) =   [ 1   0    z ].                         (6)
             [ 1  z+h   0 ]

The signed version records whether the increasing order of the pair
is preserved or reversed:

             [-z  -h    0 ]
    V(z) =   [ 1   0    z ].                         (7)
             [ 1  z+h   0 ]

The trace of the Nth power sums closed pair runs over all labelled
words of length N; a transition input is not quotiented by rotation.
If at least one input differs from one, H has rank at most two. It has
an invariant two-element subset exactly when that subset consists of
two fixed points, or is a two-cycle. In the first case the target has
two predecessors and the pair has sign +; in the second it has no
predecessor and the pair has sign -. There is only one such subset.

The all-one input is the explicit exception. For even N its identity
map has three positive closed pairs; for odd N it has one negative
closed pair, but also a fixed third category and hence one predecessor.

Let a_N(z) count targets with no predecessor. This reasoning gives

    a_N(z)=(tr U(z)^N-tr V(z)^N)/2-[N odd]z^N.        (8)

Direct 3-by-3 determinant expansion gives

    det(t Id-V) = t^2(t+z),
    det(t Id-U) = t(t^2-zt-2z^2/(1-z)).              (9)

Thus `tr V^N=(-z)^N`, and (8) simplifies for every N>=1 to

    a_N(z)=(tr U(z)^N-z^N)/2.                        (10)

This is an exact small transfer for the one-step information loss.
It is not a transfer for long temporal powers or canonical membership.

## 4. Closed formulas and the matching connection

Let L_0(a)=2, L_1(a)=1 and `L_N=L_(N-1)+a L_(N-2)` for N>=2.
The two nonzero eigenvalues in (9), or this recurrence directly, give

    tr U(z)^N=z^N L_N(2/(1-z)),  N>=1.

For N>=1,

    L_N(a)=sum_(k=0..floor(N/2)) c_(N,k) a^k,
    c_(N,k)=N/(N-k) binom(N-k,k).                    (11)

For N>=3 these coefficients count k disjoint edges of a labelled
cycle: distinguish one of the k edges, cut just after it, count the
remaining nonadjacent edges on the resulting path, then divide by k.
This gives `N/k binom(N-k-1,k-1)`, equal to (11). The constant term is
one. For N=1,2 the displayed recurrence specifies the small cases
directly; in particular the two-cycle has two labelled edge choices.
The recurrence or a direct generating-function expansion verifies
(11), independently of the matching interpretation.

Put E=M-N. If E<0, a_(N,M)=0. If E>=0, extracting (10) gives

    a_(N,M)=sum_(k=1..floor(N/2))
       c_(N,k) 2^(k-1) binom(E+k-1,k-1).             (12)

Let `b=[M=N and N even]` and `S=binom(M+N-1,N-1)` be the total number
of occupancy words. The complete predecessor distribution is

    count(0)=a,
    count(1)=S-2a+b,
    count(2)=a-2b,
    count(3)=b.                                      (13)

The relation count(0)=count(2)+2 count(3) also follows by summing all
indegrees of a finite mass-preserving self-map. All quantities in (12)
and (13) require O(N) binomial terms, without enumerating configurations.
Large M is used only in integer arithmetic. N is the actual width, not
a binary-compressed repetition parameter for this complexity claim.

At M=N the roots for `L_N(2)` are 2 and -1. Hence

    a_(N,N)=2^(N-1)-[N odd].                         (14)

In particular, for N>=2 every critical mass shell fails to be a
permutation. The exceptional N=1 map is the identity at every mass.

There is also a structural restriction at critical mass: any target
with other than one predecessor uses only occupancies 0,1,2. To see
this for a nonconstant input, follow its invariant pair. Give alpha
height zero and beta,gamma height one. Every surviving transition has
input excess `b-1` at least the change in this height. Equality fails
for input b>2 and for gamma --(b>=2)--> beta. Around a closed pair the
height changes sum to zero. Total excess M-N=0 forces equality on every
edge, excluding all inputs above two. The all-one exception already
satisfies the restriction.

## 5. At criticality, the exceptional set is exactly binary height

The preceding restriction sharpens to an exact one-pass test. Let
`H_i=sum_(j=0..i)(x_j-1)`, so H_(N-1)=0, and compute its range R and
the number Z of positions attaining its minimum. Then at M=N:

    R>=2: exactly one predecessor;
    R=1:  two predecessors if Z is even, none if Z is odd;
    R=0:  all ones, with three predecessors for even N, one for odd N.

For necessity, equality in the pair-potential bound above implies that
H differs from the pair height (zero for alpha, one for beta or gamma)
by a constant. Thus a closed pair is impossible when R>=2.

Conversely, for every nonconstant binary height word, assign alpha to
its zero positions. A rise from zero to one has input two and takes
alpha to beta. Along a run of ones, input one alternates beta and gamma.
The fall to zero has input zero and returns either category to alpha.
This constructs the unique closed pair for the given word. Its order
reverses precisely on departures from alpha: both alpha --1--> alpha
and alpha --2--> beta reverse the two categories. All other allowed
edges preserve order. Its sign is therefore (-1)^Z, proving the test.

The normalized binary height word is unique. Conversely every
nonconstant labelled binary word gives a distinct occupancy word by
`x_i=1+H_i-H_(i-1)` cyclically. There are exactly binom(N,Z) such words
with Z minima. Summing over odd Z gives (14) directly, excluding the
constant all-zero height word when N is odd. This gives a second proof
of the critical count, independent of the transfer-matrix arithmetic.

The binary-height exception is a property of a target of one step.
Height range and Z are not asserted invariant along a trajectory.

## 6. An exact section for the entire noninvertible part

Let E_N contain all critical words with height range at most one,
including all ones. Its size is exactly `2^N-1`. Every word outside
E_N has exactly one predecessor. It follows that every positive orbit
started in E_N returns to E_N: otherwise it eventually enters a cycle
outside E_N from elsewhere, giving that cycle entry two predecessors.

Interiors of first-return paths from different section sources cannot
intersect, since every interior vertex has exactly one predecessor.
All remaining states lie on disjoint cycles entirely outside E_N.
For the latter assertion, trace the unique predecessors of a remaining
state backward. Either they reach E_N, contrary to the state remaining,
or finiteness gives a cycle, and then the state already belongs to it.

Consequently the whole critical functional graph consists of a weighted
map on E_N, with its edges expanded by their exact first-return gaps,
plus independent permutation cycles that never meet E_N. The indegree
of each contracted section target is its original indegree. If B_N is
the union of section sources and all return interiors, then

    |B_N|=sum_(x in E_N) tau(x).                      (15)

The [critical canonical embedding](critical-canonical-embedding.md)
places ordinary canonical computations in those independent permutation
cycles. Its two sources have initial height two and a fixed prefix
followed by ones; their entire cycles avoid E_N. Two ring periods and
one last-coordinate parity recover the canonical pulse count. Thus the
section above covers all noninvertibility, but does not cover every
canonically relevant counting instance of the ambient ring rule.

`critical_first_return` constructs an endpoint, elapsed clock, and the
number and parity of positive-time observations `x_last=1`. Composition
therefore preserves these observables exactly. It still uses literal
sweeps. A failed cap retains the partial state and a strict clock lower
bound, and does not report a finished endpoint. Explicitly constructing
all section edges takes exactly |B_N| sweeps; the section itself is
already exponential in N.

Even one-step section returns have a simple interpretation. Normalize
a nonconstant section height word to h in {0,1}. Its image stays in
the section exactly when h has no cyclic adjacent ones. In that case
its unnormalized image height is

    h'_i = [h_(i-1)=0 and h_i=0].                    (16)

If adjacent ones occur, they give an output height two, while a one-to-
zero boundary leaves an output height zero, so the image exits E_N.
If they do not occur, direct use of (1) gives (16). All ones as an
occupancy state is handled separately and stays fixed. Thus the number
of unit-clock section returns is the number of independent vertex sets
of the labelled cycle: the sequence L_N(1) from (11), with values
1,3,4,7,11,18,... at N=1,2,3,4,5,6,... . The longer gaps require the
full integer dynamics; (16) does not evaluate them.

## 7. Scope and verification

The missing-image fraction at criticality is exponentially small,
approximately `sqrt(pi N) 2^(-N)`, yet these exceptional transitions
prevent treating the ring as a permutation. A small exceptional set
alone does not bound how often a particular trajectory meets it or
the cost of finding its first encounter.

The ring also has moving periodic behavior at criticality: 201 maps
to 012, then 120, then 201. No coordinate stays zero. Meanwhile 20
and 02 both map to the fixed state 11. Thus neither permanent-zero
decomposition nor bijectivity extends automatically to the critical
domain. No classification of its attractors is asserted here.

`ring_dynamics.py` implements the flux map, all predecessor states, the
cyclic forest parser, and the closed shell counts. Tests compare whole
predecessor sets with complete enumerated functional graphs, verify
forest autonomy and rotation equivariance, check every rotated Catalan
embedding through width nine, and exercise the formulas at masses
above 10^60. The matching formulas are proved by the transfer argument;
finite agreement alone is not their justification.

The [independent ring audit](results/ring-dynamics.json) verifies 72
complete mass shells through width nine, containing 227,238 states and
227,238 constructed predecessor edges. A three-periodic input padding
followed by the old inverse gate sweep independently evaluates every
ring edge; it is compared with the new simultaneous flux implementation.
There are 33,098 critical height checks and 33,098 subcritical forest
certificates. All seven ring tests and 30 related tests pass.

The section audit constructs all 8,178 sources across widths one through
twelve, using 518,738 sweeps, and independently replays every return.
Interiors are explicitly checked to be disjoint, as required by (15).
At width twelve its 4,095 sources cover 360,296 states; the longest gap
is 710. At width eleven the longest gap is 732. These finite results
are not a monotonicity or asymptotic clock bound.

Two controls assess its relevance to counting:

* Removing the separator does not preserve the root period. For width
  nineteen, the critical ring root has no repeated state through
  100,000 steps, while the ordinary canonical period is 936. The ring
  run is censored, not assigned a putative period.
* The [canonical checkpoint audit](results/ring-canonical-section.json)
  finds very few binary-height states, but their gaps retain almost the
  whole computation. It uses two forward implementations on every step
  and saves each endpoint, gap, terminal-one count, and parity.

| Canonical width | Period | Binary-height checkpoints | Largest gap |
| ---: | ---: | ---: | ---: |
| 16 | 466 | 6 | 288 |
| 21 | 1,874 | 13 | 467 |
| 35 | 201,661 | 5 | 201,645 |
| 50 | 439,822 | 6 | 439,518 |

These last gaps belong to the ordinary canonical permutation, not the
different critical-ring first-return map. Each row's gaps sum to its
period, and the visit counts sum to the full canonical section count.

For the original objective, (2) preserves exactly the unresolved
canonical computation. The new constructive tool is an O(N) recognizer
of one-step branching and loss on a broader ambient system, together
with exact aggregate counts. A useful next reduction must turn that
tool into faster long intervals or a canonical scalar count. Expanding
the critical-ring census or compiling more explicit section edges is
not justified as the main counting direction by these controls.
