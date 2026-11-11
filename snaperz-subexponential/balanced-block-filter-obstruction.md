# Balanced-block repairs force nearly Catalan-sized false-positive families

The [erodible follow-up](erodible-block-filter-obstruction.md) replaces
the shielded guard by a root-composition guard and restricts every block
accordingly. At even widths it forces 2^(n-o(n)) collisions inside
c=chi=eta=0 for q=o(sqrt(n)) reversible automata. Those witnesses fail
the sector filter; the full erodible-sector promise remains outside that
extension. The larger 4^(n-o(n)) family below is on the full domain.

**Theorem.** Let a deterministic automaton with q states read the binary
Catalan encoding W(x)=1^(x_0)0 ... 1^(x_(n-1))0. Suppose both letter
transitions are permutations. The automaton and its acceptance rule may
depend arbitrarily on the supplied width n. If it accepts the canonical
all-one state O_n, then, for every L>=4 with floor(n/L)>=q^2, it accepts
at least

    C_L^(floor(n/L)-q^2)                               (1)

distinct noncanonical states of C_n. Here C_L is a Catalan number.

Consequently, when q=o(sqrt(n)), every such sound filter retains

    4^(n-o(n))                                         (2)

false positives. In particular, filtering and then enumerating survivors
cannot give an exp(o(n)) counter in this class. An exact canonical
membership automaton with reversible letters needs q>sqrt(n)/2 states:
take L=4 in (1). No growth assumption on the canonical period enters.

The same construction applies to many **singular** automata. Its finite
graph condition and a constructive certificate are given below. It does
not apply to all singular models; in particular, a rejection sink may
keep the protected foreign prefix separate from the canonical state.

This is a direct indistinguishability argument. It requires no invariant
score, bounded invariance error, or clock certificate. Accepting O_n
alone suffices; accepting all canonical states is a stronger assumption.

## 1. A protected foreign prefix

The three states

    Q_0=(1,2,1,0),  Q_1=(3,0,1,0),  Q_2=(2,2,0,0)

form a closed sweep cycle, and all end in zero. Hence Q_0 followed by
any Catalan suffix is a valid state whose first four coordinates forever
follow this cycle independently. For n>=4 its first coordinate is always
at most three, so it cannot reach R_n. It is noncanonical.

For a supplied L>=4, use the guard block

    G_L=Q_0 || O_(L-4).

It belongs to C_L. Any concatenation beginning with this block and
followed by Catalan blocks retains the protected foreign prefix. The
entire L-cell guard need not be shielded; only its first four cells are.

## 2. A finite graph of balanced blocks

Let B be any finite set of distinct L-cell Catalan blocks containing
O_L and G_L. Reading a block induces a function on the q automaton
states. Write a for the function induced by O_L, and let q_0 be the
initial automaton state. Its trajectory under a has a transient of
length mu and an eventual cycle of length ell, with mu+ell<=q.

Add a phase counter modulo ell. A vertex is (s,j), and each block b
gives the directed edge

    (s,j) -> (delta_(W(b))(s), j+1 mod ell).             (3)

Restrict to vertices reachable from (q_0,0); there are at most q*ell.
The all-one block trajectory is eventually periodic of length ell in
this graph. Let S be the strongly connected component containing that
eventual cycle.

The certificate condition is:

1. S has no outgoing edge to another component.
2. The vertex reached by the guard block can reach S.

Both are finite graph properties. If either fails, this construction is
inconclusive; failure is not evidence of a good filter.

Choose a shortest path from the guard vertex into S. Let g be one plus
its length, so that the resulting fixed prefix consists of g blocks,
starts with G_L, and ends in S. Put h=|S|-1. The alphabet B can then be
used freely for any number of middle blocks without leaving S.

## 3. Repair the final automaton state without changing the width

Write n=kL+r, 0<=r<L. Assume

    k>=max(mu,g+h),       t=k-g-h.

For every choice of t middle blocks from B, append a repair consisting
of exactly h blocks, then the suffix O_r. The repair makes the automaton
state equal to its state on O_n, as follows.

After the fixed prefix and the middle, the phase is k-h modulo ell and
the vertex lies in S. The desired vertex is

    (a^k(q_0), k mod ell).

It is in S because k>=mu. A shortest path to it has length d<=|S|-1=h.
The phase counter implies d=h modulo ell. The target is on the eventual
a-cycle, so appending h-d copies of O_L returns to that same target:
h-d is a nonnegative multiple of ell. This completes a repair of exactly
h blocks. Reading the final O_r now gives precisely the state on O_n.

Every constructed physical state is Catalan and is noncanonical by its
first four cells. Distinct middle choices remain distinct physical
states: their different blocks occur in the same fixed positions before
the repair. Thus there are exactly |B|^t such false positives whenever
the filter accepts O_n. An arbitrary final decoder cannot distinguish
them from O_n.

For a fixed singular model passing the condition and |B|>=2, the bound
is exponential in n. The condition permits irreversible merging of
internal states; the proof uses only the closed component and the
all-one cycle for the final length adjustment.

The total overhead is at most q*ell even in this singular case. A
shortest entry path visits at most |R|-|S| vertices outside S, where R
is the reachable phase graph. Thus g+h<=|R|<=q*ell<=q^2, and also mu<q.
When B=C_L, the same numerical bound (1) follows for every automaton
passing the condition at that L.

The protected prefix can also be replaced by any supplied nonempty
Catalan state with a certified closed cycle whose terminal cell is zero
at every phase. A finite cycle certificate proves that its boundary is
always inert. Such a prefix cannot be canonical, nor can any of its
Catalan extensions. Choose L at least its width and pad it with ones to
make the guard block. The graph and repair proofs are unchanged. This
flexibility is useful for filters that correctly reject the four-cell
guard but retain a different shielded cycle.

## 4. Reversible automata always pass, with quadratic overhead

If the binary letter maps are permutations, so is every block map and
every augmented map (3). A set reachable under finitely many
permutations is a single closed strongly connected component: inverses
are positive powers of the same finite permutations. Thus S is the
entire reachable graph, the guard is already in S, mu=0, and g=1.

Since |S|<=q*ell<=q^2, the total fixed overhead is

    g+h=|S|<=q^2.

Take B=C_L. The construction gives C_L^(k-|S|) false positives, and
therefore at least the number in (1). This proof does not have to
enumerate C_L or the permutation group to establish the lower bound.

For q=o(sqrt(n)), choose an integer L tending to infinity with Lq^2=o(n),
for example L=floor(sqrt(n/q^2)), once this is at least four. Then

    log C_L = L log 4 - O(log L),
    (floor(n/L)-q^2) log C_L = n log 4 - o(n).

The elementary bounds C_L<=4^L and
C_L>=4^L/((L+1)(2L+1)) suffice for this calculation. This proves (2).
The statement is about the exponential rate; it does not assert that
the accepted false positives occupy a positive fraction of C_n.

## 5. Scope for cascades and matrix features

A cascade of deterministic filters can be represented by the product
of their automata, with conjunction as its final decoder. If its letter
maps are reversible and the **product state count** is o(sqrt(n)), (2)
applies. Independently refitting transitions, starting states, or final
decoders at each width does not affect the argument.

An arbitrary readout of a finite-group product is a reversible automaton
with one state per group element. Consequently groups of order
m=o(sqrt(n)) also retain 4^(n-o(n)) false positives. This includes
invertible d-dimensional matrices over a fixed finite field when
d=o(sqrt(log n)), because their group has at most |F|^(d^2) elements.

Do not identify the dimension of a permutation-matrix representation
with the state count for an arbitrary readout of its whole product. Such
a readout may require tracking the entire permutation, with up to d!
states. A usual deterministic automaton with a single initial state
tracks only its image and genuinely has d states. The two interfaces
have different bounds.

The result does not exclude symbolic counting and correction of a large
survivor set, larger automata, position-dependent transitions, or singular
models failing the graph condition. It supplies no general counting
lower bound and no lower bound on p_n.

The indistinguishable states also obstruct the existing score-and-clock
certificates. Suppose the real score is any function of the automaton's
final state, n, and optionally the exact root indicator. The constructed
foreign states and O_n have the same final state and both have root
indicator zero. They must therefore receive the same score. The
[invariant-score certificate](invariant-score-counting.md) requires score
one precisely on the canonical cycle; the
[robust certificate](robust-root-isolation.md) requires thresholding at
one half to recover that same cycle. Either requirement contradicts
the collision. This excludes both certificates whenever a constructed
family exists, even with an unrestricted clock and a non-Boolean score.

## 6. A singular sector filter still has exponential survivors

The known aligned/staggered sector indicator has a 22-state deterministic
recognizer, obtained by determinizing its two partial deterministic
components. Its full four-cell block graph fails the condition above:
the four-cell guard goes to rejection, and arbitrary Catalan blocks can
leave the accepting component. That failed certificate is inconclusive.

There is nevertheless a different certificate. Use the shielded prefix

    (1,3,0,2,0,0),

whose six-state closed cycle has terminal cell zero throughout. Let B be
the twelve aligned-sector Catalan states of width six. This alphabet
contains the guard and O_6. The certified component has one vertex, the
guard enters it immediately, and every block of B stays there. Thus
g=1 and h=0. At every even n>=6, the sector filter accepts O_n and at
least

    12^(floor(n/6)-1)

noncanonical states. This shows that singular transitions alone do not
make survivor enumeration efficient, even for the existing global
invariant that escapes the earlier local-score obstruction. Further
filters might distinguish these states; no conclusion is asserted for
an unrestricted refinement or an efficiently counted survivor set.

It also excludes every score that is an arbitrary function only of the
sector bit, the root indicator, and n from either score-and-clock
certificate at every even n>=6. The clock may be unrestricted. The
foreign construction has sector bit one and root indicator zero, just
like O_n, so the collision argument above applies. This strengthens the
earlier width-six failure of the particular unary-clock fit without
excluding additional score features.

## 7. Exact certificates and verification

[balanced_block_filters.py](balanced_block_filters.py) implements the
finite graph test, independent graph/guard verifier, exact integer count
bound, and a literal constructor for any supplied middle-block choices.
It checks a supplied foreign guard cycle explicitly; it never traverses
the canonical cycle. Construction limits return a budget status and
failed graph conditions return an inconclusive status.

The [saved audit](results/balanced-block-filter-obstruction.json) records:

* Every binary transition pair with one, two, or three states and initial
  state zero: 746 models. Relabeling covers other initial states. All 41
  reversible models and 685 singular models pass the four-cell condition.
  Twenty singular three-state models remain inconclusive for this guard
  and alphabet; they are not reported as successful classifiers.
* All 576 pairs of four-state permutation transitions. Every model
  passes, with at most twelve fixed blocks in this audit. The theorem's
  uniform bound remains q^2; no sharper universal bound is inferred.
* 4,352 literal model/state cases across fixed-width families, including
  nontrivial phase periods, padding a short repair by whole all-one
  cycles, a transient all-one trajectory, and a nonempty entry path.
  These also include 432 sector-filter false positives.
* Large lower bounds kept as symbolic integer powers. For a reversible
  seven-state model at width 1,000,000, the universal construction forces
  at least 2^1,902,096 false positives if O_n is accepted. No member of
  that large family or canonical orbit is enumerated for this bound.

```sh
python balanced_block_filter_audit.py results/balanced-block-filter-obstruction.json
python -m unittest test_balanced_block_filters test_fixed_width_reversible test_invertible_score_obstruction test_uniform_spectral_obstruction test_invariant_score_counter test_local_score_obstruction
```

All 53 focused tests pass. The growing-size and all-width conclusions
follow from the protected-prefix and repair proofs; the finite audits
check the implementation and keep inconclusive cases explicit.
