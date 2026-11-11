# Prefix contacts make the erodible fixed-period language regular

**Follow-up:** the [particle transfer](particle-contact-transfer.md) improves
the construction bound to exp(O(t)) and completes period 21. Its explicit
[erodible family](period21-erodible-family.md) has unbounded width and
primitive period 21. The contact theorem and cell-flux construction below
remain valid; the formerly unresolved existence question is now settled.

**Uniform result.** For every supplied temporal period t, the spatial
language of erodible Catalan states fixed by A^t is regular. Its width
generating function is rational, with a constructible transfer graph of
exp(O(t log(t+1))) states. A graph search decides whether it has bounded
width or contains an infinite pumpable family. This removes the
potentially unbounded reverse-height search in the
[previous fixed-period certificate](erodible-short-cycles.md).

The parameter is t, not the original width n. Canonical periods are
unknown and can greatly exceed n; this does not give the requested
exp(o(n)) pulse counter. The result provides a complete fixed-period
decision procedure; the later period-21 certificate demonstrates that
its infinite-width outcome actually occurs.

Code: [periodic_contact_transfer.py](periodic_contact_transfer.py).
Tests: [test_periodic_contact_transfer.py](test_periodic_contact_transfer.py).

## 1. The erasure core is visible in the orbit's minimum prefix surpluses

For a state x in C_n define the length-k prefix surplus

    D_k(x) = sum_(i=0)^(k-1) x_i - k,       0<=k<=n,
    m_k(x) = min_(r in Z) D_k(A^r x).

The minimum ranges over the finite closed cycle. Let c(x) be the eventual
width under ordinary sweep followed by terminal-one deletion.

**Theorem.** If every m_k is zero, then c(x)=0. Otherwise

    c(x) = 1 + max {k : m_k(x)>0}.                         (1)

In the latter case, m_(c(x)-1)=1 exactly.

**Proof.** The established
[balanced-prefix coupling](eroding-prefix-invariant.md#2-prefix-coupling)
says that G^r(x) is a balanced prefix of A^r(x). Each deletion changes
the width by one. The erasure path therefore passes through every width
k between n and c(x), inclusive. At such a visit D_k(A^r x)=0. Hence
m_k=0 for all k>=c(x).

If c(x)>0, its first c(x) coordinates form the longest shielded balanced
prefix u. Its entire closed orbit has terminal occupancy zero, and its
boundary with the remainder is inert. The first c(x)-1 coordinates thus
have mass c(x) at every phase: D_(c(x)-1)=1. This proves (1). A nonempty
shielded prefix has width at least two, so that cut is well defined.
If c(x)=0 the first argument gives m_k=0 at every cut. Conversely, any
positive core supplies the positive minimum just identified.

Thus erodibility has the exact characterization

    x is erodible  iff  every prefix touches height zero
                       at some time on its ordinary cycle. (2)

Different prefixes can touch at different times. This does not say that
an erodible cycle contains the all-one state; most do not. Computing all
these minima by replaying a cycle is not a faster point-membership test.

## 2. A periodic flux word determines the height of an erodible cut

At a cut of a t-periodic trajectory let f_r be the mass sent to its right
during sweep r. Its surplus obeys

    D_(r+1) = D_r - f_r,        sum_r f_r=0.

Write S_0=0, S_r=sum_(s<r) f_s and beta(f)=max_(0<=r<t) S_r. Equation
(2) forces, and is forced by,

    D_r = beta(f)-S_r.                                    (3)

This is the unique nonnegative periodic surplus profile with minimum
zero. In particular its time-zero height is beta(f); there is no
independent spatial height counter left to store.

Use the existing temporal frontier (f,e), where e records exact next-cell
requirements, with -1 meaning unspecified. For a generated column with
time-zero occupancy a, outgoing flux g, and new requirements e', retain
the transition exactly when

    beta(g) = beta(f)+a-1.                                (4)

The local conservation equations then give the entire outgoing height
profile (3), not merely its time-zero value. Start at
(0^t,(-1)^t); accept zero outgoing flux with every requirement either
unspecified or zero. These conditions close the actual terminal gate.

Every accepted path is an ordinary periodic Catalan trajectory, because
all its prefix heights are nonnegative and its final height is zero.
Every cut also has minimum zero, so (2) makes it erodible. Conversely,
an erodible trajectory satisfies (3) and (4) at every cut and supplies
an accepted path. The original transfer's state/path bijection is
preserved: each accepted path counts one physical state at time zero.

The implementation additionally rejects a nonaccepting frontier if a
required next occupancy e_r>=0 violates D_r+e_r>=1. No actual next column
could then have a nonnegative prefix surplus. An accepting frontier is
retained even if it cannot continue: the fictitious terminal cell is not
another physical prefix. This distinction matters already at width one.

## 3. Regularity, rational counting, and a finite pumping decision

On a t-periodic closed trajectory, fluxes lie in [1-t,1] and sum to zero;
occupancies lie in [0,t]. The
[existing flux argument](short-cycle-counting.md#why-the-temporal-frontier-does-not-grow-with-width)
proves these bounds without dependence on spatial width. Requirements
therefore lie in {-1,0,...,t-1}. There are at most

    S(t) = binomial(2t-1,t-1) (t+1)^t

frontiers. Equation (4) needs no additional state. Constructing all
transitions by the existing bounded temporal-column generator costs
exp(O(t log(t+1))) elementary work. These are uniform bounds; no
erasure-termination oracle or unbounded height exploration is required.

Let B be the nonnegative integer adjacency matrix and a the accepting
indicator. The complete erodible width series is

    E_t(z) = e_0^T (I-z B)^(-1) a.                        (5)

Thus it is rational for **every** t. Its coefficients count fixed states,
including those whose primitive period is a proper divisor of t. They
are not counts of cycles. The empty state contributes the constant one.
Coefficient n is e_0^T B^n a; matrix powering uses O(log n) matrix
multiplications, but output integers can have O(n) bits. This is not
logarithmic bit complexity in n, nor subexponential complexity in t.

Trim the graph to vertices reachable from the initial frontier and able
to reach acceptance. If the result is acyclic, E_t is a polynomial and
its degree is the largest possible erodible width at that period. It is
at most S(t)-1. If it contains a directed cycle, a path into that cycle,
repetitions of the cycle, and a path to acceptance give an infinite
family. In the unquotiented graph the loop returns to the same flux,
requirements, and height beta(f). Its time-zero occupancy word can be
repeated literally: the result has the form u||v^r||w, with a nonempty
block v whose mass equals its length, and remains erodible and fixed by
A^t for every r>=0. The block v need not itself be a Catalan state.
Choose simple entrance/exit paths and a simple cycle to get lengths at
most 2S(t) for u||w and S(t) for v.

This is a complete bounded-width-versus-infinite-family decision
procedure for any given t. It is not a proof of the same outcome for
all t. An actual infinite family would still need canonical-filter
compatibility and suspension membership before addressing the current
triple-filter obstruction.

## 4. Time rotation is an exact weighted quotient

Rotate f and e by the same temporal phase. Formula (3) rotates the
surplus profile by that phase too. Rotating a legal temporal column
gives a bijection of transitions, and preserves (4), the next-prefix
test, and acceptance. The initial frontier is fixed by every rotation.

Therefore every member of a frontier's rotation orbit has the same
number of outgoing transitions to each other orbit. Choose one canonical
rotation per orbit and retain these transition multiplicities. Aggregating
the path counts over each orbit commutes with every transfer step.
The quotient computes exactly the same E_t(z), including phase
multiplicities; merely replacing all nonzero edge weights by one would
be wrong.

A successful directed cycle in the quotient also implies infinitely
many accepted widths by (5). For an explicit repeated physical block,
lift it to the unquotiented graph; repeating the quotient cycle enough
times closes the residual time rotation. At most t repetitions suffice.

## 5. Enforcing contact constraints during column generation

Filtering completed temporal columns wastes work on prefixes that cannot
be extended. The integrated generator applies the same conditions while
traversing the time circle. Write H_r for the incoming surplus, x_r for
the new occupancy and K_r=H_r+x_r-1 for the outgoing surplus. Require
K_r>=0 throughout and K_r=0 at least once.

For an internal column, when the pre-gate occupancy is one, the next
temporal occupancy y>=1 determines outgoing requirement y-1. The next
physical prefix will be possible only if

    K_r+(y-1)>=1,       equivalently y>=max(1,2-K_r).        (6)

The other two local branches force y=0 or y=a-1 and impose no next-cell
requirement. Equation (6), the input requirements, and the cyclic closing
condition are all enforced before further recursion.

There is at most one terminal column. Its outgoing surplus is identically
zero, so x_r=1-H_r. This is possible exactly when all H_r<=1 and these
occupancies satisfy the incoming requirements. The local rule then gives
zero outgoing flux and requirements in {-1,0}. Because H has minimum
zero, some x_r is one; this terminal column fails (6) at some phase.
It is therefore generated separately, with no overlap with the internal
columns. These two cases are exhaustive.

Every weighted edge of the integrated and original filtered generators
agrees in the test through period twelve. The new generator also charges
and caps recursive temporal-walk nodes. This cap is separate from yielded
column candidates and stored frontiers.

## 6. Verification and limits

The tests compare (1) with independent erasure classification on every
Catalan cycle through width ten. They compare both the unquotiented and
rotation-quotiented graph with the previous height-transfer counts
through spatial width fourteen and temporal period nine, and compare
their complete all-width polynomials. A separate control exercises the
infinite-support branch of the graph analysis; it is explicitly not a
Snaperz witness. Partial graphs report a budget result and are never
used as exact counts or finiteness certificates.

At period fourteen the old temporal graph had 447,964 frontiers. The
contact-normalized, pruned rotation quotient has 1,082, of which 35
can reach acceptance, and returns the same complete polynomial. This
is a measured reduction at that period, not a polynomial-size theorem.

The [saved audit](results/periodic-contact-transfer.json), reproduced by
[periodic_contact_audit.py](periodic_contact_audit.py), checks six direct
source hashes and independent literal cycle counts. It enumerates 290,511
nonempty Catalan states through width twelve in 5,496 cycles, using
3,079,518 sweep gates. Independent erasure classification uses another
1,565,771 gates. Every completed transfer count agrees with those literal
counts through width twelve.

The all-width certificates complete for periods 1--20, 23 and 24. They
are all polynomials; period 24 has largest erodible width seventeen.
Periods 21 and 22 hit the twenty-million temporal-walk-node cap, with
84,299 and 102,097 stored frontiers respectively. Those historical runs were
inconclusive; the new particle transfer resolves period 21 as infinite.
The subsequent [pump audit](particle-pump-completion.md#7-verification) resolves
period 22 with finite maximum width nineteen. The old caps were 200,000 frontiers, two million yielded columns
and twenty million walk nodes per profile; none is an elapsed-time bound.

There is also a separately verified restriction inside the suspension.
Prescribe the complete time history of the first seventeen cells of the
canonical width-eighteen, period-468 orbit. Its boundary frontier has
exactly one admissible erodible completion column, which accepts and
cannot continue. Thus the only possible total width is eighteen. This
is an all-width statement for that **fixed temporal prefix**; it does not
exclude other period-468 histories or every fixed-period family in I_16.
At its root phase the prescribed prefix is (18,0^16), so any hypothetical
completion would indeed lie in I_16. The test independently reconstructs
the 468-step prefix and exhausts its local completion choices.

The original period-470 search with seventeen canonical cells prescribed
exhausted a 300,000-node budget. The
[symbolic completion follow-up](contact-profile-obstruction.md) now
finishes it: temporal coaccessibility exposes a true degree of 2^73-1,
and a proved terminal-forcing rule rejects all mixed profiles together.
The completed graph has four states and unique total width twenty.
The same follow-up proves an exponential first-row lower bound for the
unpruned forward contact construction at every supplied period. This
does not apply to its symbolic family pruning, nor does the latter supply
a general canonical-history constructor. The unrestricted counting goal
remains open.
