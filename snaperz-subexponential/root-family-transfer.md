# Exact rational counts and a complete growth test for root-family survivors

Fix a q-state deterministic binary automaton with a fixed accepting set.
For m>=0, let a_m count accepted states of the form

    O_4 || U_(j_1) || ... || U_(j_s),
    U_j=(1,2j-1,0^(2j-2)),  sum j_i=m.                  (1)

The empty composition is allowed at m=0. Every candidate has width
n=4+2m and satisfies c=chi=eta=0 in S_0. These are the explicit root
compositions used by the [joint-domain theorem](joint-sector-filter-obstruction.md),
not all states in that domain.

**Theorem.** The entire series sum a_m z^m has a nonnegative integer
transfer representation with at most q+q^3 states and O(q^4) edges.
It is rational. The transfer graph gives a complete polynomial-time
decision, in q, between finite support, polynomial growth, and
exponential growth on an infinite arithmetic progression of widths.
An exponential outcome has an explicit family of distinct accepted
physical states; a polynomial outcome has a graph certificate.

The result applies to singular as well as reversible transitions. It
classifies this witness family exactly, avoiding the inconclusive
closed-component condition in the earlier repair construction. It does
not decide canonical membership or the growth of all accepted Catalan
states. The accepting set and transitions are fixed across widths;
arbitrary width-dependent readouts are outside the growth theorem.

## 1. A finite transfer for arbitrarily long root blocks

Write f_1 and f_0 for the binary transition maps. A block U_j has word

    10 1^(2j-1) 0^(2j-1).

Use main states M(s), s in Q, and open-block states P(a,b,t), a,b,t in Q.
Each transfer edge consumes one unit of half-width, not one binary letter.

From M(s), put a=f_1(f_0(f_1(s))). For every b in Q set t=f_0(b), and
add an edge to P(a,b,t). If a=b, also add an edge to M(t).

From P(a,b,t), put a'=f_1^2(a). For each b' with f_0^2(b')=b, add an
edge to P(a',b',t). If a'=b', also add an edge to M(t).

An edge ending in a main state closes the current block. An edge ending
in an open state keeps it open. Start at M(DFA(O_4)); accept M(t) exactly
when t is an accepting DFA state. No open state is accepting.

**Bijection.** Consider a path that starts at M(s), consumes j units,
and closes a block for the first time at M(t). The forward coordinate
at closure is a=f_1^(2j-1)(f_0(f_1(s))). The reverse coordinate ends
at the same a and has followed j-1 inverse steps of f_0^2. Its initial
value must therefore be b=f_0^(2j-2)(a), and t=f_0(b). Thus the path
exists exactly for the actual transition on U_j. All reverse choices
are uniquely determined by their terminal value a, even when f_0 is
singular. There is exactly one successful path for this block.

Concatenate these paths. The main-state visits record the unique
composition of m, so accepted paths of length m are in bijection with
the physical states in (1). Nondeterministic intermediate guesses do
not multiply the count of any completed state.

## 2. Exact counts without enumerating blocks or compositions

Let T be the adjacency matrix, e the initial basis row, and c the
accepting column. Then

    a_m = e T^m c,
    sum_(m>=0) a_m z^m = e (I-zT)^(-1) c.              (2)

There are at most q+q^3 states. Each state has at most q+1 outgoing
edges, proving the O(q^4) edge bound. Reachability and trimming can
reduce the actual graph. Sequential coefficients cost O(m |E|)
integer additions; binary matrix powering costs O(N^3 log(m+1))
integer multiplications for N<=q+q^3. This is arithmetic complexity:
output counts can have Theta(m) bits, so it is not logarithmic bit
complexity in the width.

This representation has no block-width parameter and does not list
the exponentially many compositions. It complements the earlier
O(m^2 q^2) [block-profile recurrence](canonical-anchor-filter-obstruction.md),
which remains useful as an independent exact control.

## 3. A complete growth classification

Keep only vertices reachable from the initial state and able to reach
an accepting state. Compute their strongly connected components.

If a productive component has a vertex with at least two internal
outgoing edges, counted with multiplicity, choose two such edges and
short return paths. They give closed walks W_0,W_1 at the same vertex,
with lengths l_0,l_1 and distinct first edges. The walks

    V_0=W_0^(l_1), V_1=W_1^(l_0)

have equal length l_0 l_1 and are distinct. Fix an entrance path and an
accepting exit path. Any r choices of V_0 or V_1 between them produce
2^r distinct accepted paths at one length, hence 2^r distinct physical
states by section 1. Both l_i are at most N, and the entrance and exit
can be chosen of total length at most 2(N-1). This supplies an explicit
exponential family on an arithmetic progression, not an assertion of
exponential growth at every width.

Otherwise every cyclic productive component is a simple directed cycle
with all internal weights one. The condensation graph is acyclic. A
successful path visits at most N components, and within each cyclic
component is determined by a number of full turns plus a bounded entry
and exit segment. Consequently the accepted count is polynomially
bounded. If r is the largest number of cyclic components on a path
from the initial component to an accepting component, its degree is
r-1 when r>=1: a fixed such path and common multiples of the r cycle
lengths give a matching polynomial lower bound on an arithmetic
progression. If r=0, the support is finite. If there is no successful
path, the series is identically zero.

Thus the classification is exact for (1). Unlike the previous repair
criterion, a polynomial result is affirmative evidence that this whole
witness family has no exponential survivor count for the supplied fixed
filter. It says nothing about survivors outside the family.

## 4. Why the two canonical anchors cannot force this outcome universally

The regular language

    (10)*  union  10 1* 0*                              (3)

accepts O_n and Z_n=A_n^(-1)R_n at every n>=2. On the Catalan domain,
its second branch has exactly n-1 ones and n-1 zeros after the initial
10, so it accepts precisely Z_n. The first branch accepts precisely
O_n. These are distinct for n>=3. Thus (3) is a finite-state predicate
accepting only two canonical states at each such width.

Within family (1), its only accepted state is O_(4+2m). A nontrivial
U_j with j>=2 introduces consecutive ones after the O_4 prefix; the
word is neither alternating nor of the second form in (3). Hence
a_m=1 for every m>=0.

This is not a sound canonical-membership filter: it rejects other
canonical states, including R_n. It proves that accepting just the two
anchors cannot imply an exponential survivor bound for arbitrary
finite-state models. Extending the three-state result therefore needs
additional dynamics or soundness evidence. Increasing the alphabet
width or improving a closed-component search cannot overcome this
counterexample to the anchor-only implication.
