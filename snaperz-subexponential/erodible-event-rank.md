# Exponential first-event relation rank on erodible states

**Theorem.** Let r>=1, 5r+9<=k<=8r+16, and n>=4r+2k+9. Write
F_n(x)=A_n^tau(x)(x) for the full state at the next positive terminal-one
event. On pairs of erodible Catalan states with chi=eta=0, every exact
linear representation of `[z=F_n(x)]` in aligned binary Dyck coordinates
has dimension at least **2^r** across the cut after 8r+16 positions.
This holds over every field and allows arbitrary behavior outside the
promise. All witness inputs have **tau(x)=k**, so supplying the exact
clock does not remove the bound.

For every n>=41, take r=floor((n-27)/14) and k=5r+9. The resulting
lower bound is **2^floor((n-27)/14)**. It excludes uniformly small exact
weighted automata, matrix-product operators, and other separated linear
representations of the full erodible event relation in this ordering.
It also applies to the stronger mixed-domain interface needed by the
[endpoint-fibre counter](event-fiber-counting.md).

This is a representation-size theorem. Its clocks are linear in n and
each witness can be evaluated in polynomial time. It does not rule out
nonlinear implicit evaluation, different encodings or variable orders,
direct scalar fibre counting, or a further restriction proved to cover
the canonical counter's actual calls. Canonical subexponential counting
remains open. No canonical-period growth assumption is used.

## 1. A two-step prefix delays a root beyond its width

Let y be any Catalan state whose first terminal-one event is at time
two, and let q>=3. Set x=y||R_q, where R_q=(q,0^(q-1)). Then

    (A^t x)_last=0 for 0<=t<=q.                           (1)

The proof only follows the appended block. Write its positions as
0,...,q-1. At the first sweep, A(y) ends in zero, so the boundary gate
is inert and the appended block becomes

    (q-1,1,0^(q-2)).

At the second sweep, the prefix still evolves as A^2(y) up to its
boundary, where its terminal one meets q-1. The gate `(1,q-1)->(q,0)`
absorbs that mass into the prefix. The appended block becomes

    (0,1,0^(q-2)).

At the third sweep, the value arriving from the prefix may be arbitrary.
The boundary gate delivers either zero or one to the block's first
cell. Its next gate therefore produces either `(0,1)` or `(2,0)`.
The block's rightmost nonzero cell is still at position at most one.

In any later sweep, a block's rightmost nonzero position advances by
at most one, even with arbitrary input at its left boundary. At the
first previously zero cell, the gate delivers at most one; that one
cannot traverse the following zero. Thus at time t>=3 the rightmost
nonzero position is at most t-2. For t<=q this is at most q-2, proving
(1). Times zero, one, and two were already checked explicitly.

The assumptions matter. For q=2 the appended root can already reach
`11` at the first sweep. Without the two-step-prefix condition,
`R_4||R_3` reaches its first terminal-one event at time two. This lemma
does not claim a formula for the eventual clock of y||R_q.

## 2. A second root provides an independent timer

For any Catalan x satisfying `(A^t x)_last=0` for 1<=t<=k, append
R_(k+1). At every one of those sweeps the boundary gate is inert.
Consequently, for 0<=t<=k,

    A^t(x||R_(k+1))
      = A^t(x) || (k+1-t,1^t,0^(k-t)).                   (2)

The last cell is zero before time k and one at time k. Therefore

    tau(x||R_(k+1))=k,
    F(x||R_(k+1))=A^k(x)||1^(k+1).                      (3)

If x=y||R_q with tau(y)=2 and q>=max(k,3), (1) supplies the hypothesis.
Unlike the earlier universal guard, these two appended roots preserve
erodibility: the proved identity c(v||R_h)=c(v) applies twice. No
erasure classifier, orbit search, or first-event oracle is needed to
construct the source.

The failed shortcut of replacing a single root by an all-one event
suffix remains false. Here the middle root only supplies a delay; the
separate final root supplies the known clock. Neither lemma requires
the middle block to complete its own first event.

## 3. An identity submatrix with every cross pair erodible

Use the [erodible power prefixes](erodible-power-obstruction.md): for
each signature sigma in {0,1}^r, y_sigma has width m=4r+8, is erodible
with chi=eta=0, and has first event at time two. The prefixes are
distinct and take O(r^2) inverse-gate work individually to construct.

For 5r+9<=k<=2m, the k-layer binary sweep cascade after W(y_sigma)
has emitted `1^(2m-k+1)` and has configuration `(N,R,q_3,...,q_k)`
with q_i in {S,R}. Feed k more ones: N consumes the first and emits
k-1 ones, while the later layers copy the run. The total emitted word
is therefore the common prefix `1^(2m)`.

Choose padding p>=0, set q=k+p, and define

    x_sigma=y_sigma||R_q,
    X_sigma=x_sigma||R_(k+1),
    Z_sigma=A^k(x_sigma)||1^(k+1).                       (4)

The remaining q-k ones and q zeros finish the middle root's binary
word. For some V_sigma,

    W(A^k(x_sigma))=1^(2m) V_sigma.                      (5)

All V_sigma are distinct: A^k is a permutation and the x_sigma are
distinct. Equation (3) gives F(X_sigma)=Z_sigma and tau(X_sigma)=k.
Root appending proves c(X_sigma)=0, and invariance under A proves
c(Z_sigma)=0. The first four source cells are those of y_sigma, giving
both zero colors; their A-invariance supplies the target colors.

At the aligned cut after 2m binary positions, take

    row sigma:
      input W(y_sigma), output 1^(2m);
    column tau:
      input 1^q 0^q 1^(k+1) 0^(k+1),
      output V_tau (10)^(k+1).

Every cross input is exactly X_sigma. Every cross output is exactly
Z_tau. Both are erodible Catalan states with chi=eta=0, including all
off-diagonal pairs. Since the V_sigma are distinct, the corresponding
2^r-by-2^r matrix is the identity.

If the relation factors across this cut as a sum of D products of a
left function and a right function, that matrix has rank at most D.
Its rank is 2^r over every field, proving the theorem. Cancellation,
position-dependent matrices, and nonuniform choices for n and k do not
change the argument. The known-clock and clock-truncated relations
have the same identity submatrix whenever they include time k.

The same matrix also rules out small **nondeterministic one-way
recognizers reading aligned input/output pairs**, even with ambiguous
accepting paths. Choose an accepting path for each diagonal pair. If
two paths use the same state at the cut, joining the left part of one
to the right part of the other accepts an off-diagonal pair. That pair
is inside the promise and must be rejected. Thus the cut needs 2^r
distinct states. Guessing and validating a clock does not evade this
long-event bound.

The total width is

    n=m+q+k+1=4r+2k+9+p.

At k=5r+9 the minimum width is 14r+27. Choosing
r=floor((n-27)/14) and p=n-(14r+27) proves the all-width corollary.
For post-deletion endpoints, remove the known final `10` from every
output; the same cut and identity matrix remain.

## 4. Consequence for endpoint-fibre counting

The fibre-clock identity remains valid. Its proposed uniform exact
small-bond event relation does not exist in aligned binary coordinates,
even on the weaker E_n x E_n promise. Requiring exact erodible rows and
columns for valid fibre sums cannot evade this bound.

The 56-state time-one-or-two relation is also still valid. Its small
size cannot extend uniformly to longer clocks with subexponential bond
in n. These are separate facts from the deterministic output-table
obstruction: the new theorem proves rank directly.

This does not bound the complexity of the scalar function
`y -> |F^-1(y)|`, nor of endpoint evaluation by a nonlinear algorithm.
Those interfaces, a different variable order or encoding, and a proved
smaller family of actual counter calls remain possible directions.
An approximation learned from samples is not an exact relation; the
theorem does not infer its minimum size from the exact rank bound.

There is an explicit separation on this very family:

    |F^-1(Z_sigma)|=2k for every sigma.                   (6)

Indeed, go backward from Z_sigma to X_sigma in k sweeps. All intermediate
states have terminal zero, by (2). With I=A^-1 and B(v)=I(v||1), the
root-append identity then gives

    I^j(X_sigma)=B^j(x_sigma)||R_(k+1-j),  0<=j<=k.

For j<k its last cell is zero; at j=k it is one. The preceding section
state is exactly 2k sweeps before Z_sigma, so the fibre-clock theorem
proves (6). Thus an exponentially complex event relation coexists with
a constant fibre size on its witness targets. This is a concrete reason
to investigate scalar clock formulas separately; it does not provide
such a formula for arbitrary erodible or canonical targets.

## 5. Verification

[erodible_event_rank.py](erodible_event_rank.py) constructs a signature
without an event search, replays every physical phase in (2), checks
the first-event condition, and verifies the two root-closure certificates.
The [audit](results/erodible-event-rank.json) checks all signatures through
r=8 with all cross pairs, padded and maximum-power cases, and individual
r=64 and r=128 certificates. The largest exhaustive matrix has size 256;
the large individual certificates use the all-width proof and do not
enumerate their exponentially many companions.

The finite exhaustive and padded controls charge 52612 physical sweeps,
5362360 physical gates, and 9664508 inverse gates for root-membership
certificate replays, in addition to constructor work. Binary cascades
and cross-word checks are separately identified verifier overhead.
The audit also charges an independent 2k-step inverse replay from each
endpoint to verify its full fibre clock.

Six focused tests independently use tuple gates to check the root-delay
lemma on all small two-step prefixes, replay complete first events,
check erodibility by full deletion for small timer examples, verify all
width parameters, and compare saved cross-pair audits. No test infers a
canonical counting-time bound or an erodible physical-cell spatial-rank
bound. The later [whole-cell event theorem](physical-event-rank.md) handles
the broader Catalan joint-color domain; erodibility of that new family
is not asserted.
The scalar control is checked both against complete small Catalan endpoint
tables and by forward replay from the preceding section state.

```sh
python erodible_event_rank.py results/erodible-event-rank.json
python -m unittest test_erodible_event_rank
```
