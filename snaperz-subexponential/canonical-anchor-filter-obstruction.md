# Canonical anchors and symbolic block repairs for singular filters

The [joint-sector survivor theorem](joint-sector-filter-obstruction.md)
repairs candidates to the automaton state of O_n. A singular model can
leave that state's component irreversibly, making that particular test
inconclusive. A sound filter must also accept the explicit canonical state

    Z_n = A_n^(-1) R_n = (1,n-1,0^(n-2)).                 (1)

Using either anchor enlarges the certifiable class. Neither anchor needs
a canonical orbit computation. At even n>=4, both are in S_0, erodible,
have chi=eta=0, and are different from R_n.

## 1. Count and summarize the complete block alphabet polynomially

Let B_(2m) consist of the aligned-sector root compositions, uniquely
concatenated from U_j=(1,2j-1,0^(2j-2)). Its size is 2^(m-1) for m>=1.
For a q-state binary DFA, let Q_j(s) be the state reached from s by U_j.
The binary word of U_j is

    10 1^(2j-1) 0^(2j-1).

Let C_m(s,t) count blocks of width 2m taking s to t. Unique factorization
at the first U_j gives

    C_0(s,t) = [s=t],
    C_m(s,t) = sum_(j=1)^m C_(m-j)(Q_j(s),t).           (2)

This computes every block transition multiplicity in O(m^2 q^2)
integer additions. Counts have O(m) bits. Computing the letter powers
for all Q_j costs O(mq) table operations; storage for the count tables
is O(mq^2) integers. Thus the bit complexity is polynomial in m and q.

Whenever C_m(s,t)>0, choose j with a positive term in (2), output U_j,
and recurse on the remaining mass m-j. This constructs an actual block
witness for the transition without enumerating the block alphabet.

In particular C_((n-4)/2), started at the state after O_4, counts exactly
the complete O_4-prefixed root-composition family by final DFA state.
An arbitrary final decoder can be summed over those entries. These are
exact counts of that family, not of the entire joint promise or of the
canonical cycle.

## 2. A repair certificate may target either canonical anchor

Fix positive even block width L and even n>=4. Write n-4=kL+r.
Construct a directed graph on the DFA states with edge s->t whenever
C_(L/2)(s,t)>0. Each edge stores a reconstructible physical block.

Choose a state v whose final O_r suffix reaches the DFA output of either
O_n or Z_n. Choose a nonempty directed loop at v of length d<=q; a
shortest loop, if one exists, has this bound. Lift the block graph to
(state, block count mod d). Put

    start = (DFA(O_4),0),  target = (v,k mod d).

The certificate requires a closed strongly connected component S
containing target, and a simple path of g edges from start into S,
with no earlier vertex in S. Set h=|S|-1. If k>=g+h, then there are
at least

    |B_L|^(k-g-h) = 2^((L/2-1)*(k-g-h))                (3)

joint-promise survivors, assuming the filter accepts the chosen anchor.
The entry and repair budget satisfies g+h<=qd-1<=q^2-1.

**Proof.** After the entry path, concatenate k-g-h arbitrary blocks.
Closure keeps the current vertex in S. A shortest path from there to
target has length e<=h. Phase agreement gives e=h modulo d. Follow
that path and then repeat the stored loop (h-e)/d times. This uses
exactly k blocks and ends at v. Append O_r to match the anchor's final
DFA state. Prefix O_4 and every free, entry, and repair block are root
compositions in S_0, so the entire candidate has c=chi=eta=0 and lies
in S_0. Its root indicator is zero, matching both anchors.

Different free-block choices remain readable at fixed physical offsets,
so the constructed states are distinct. The entry path's vertices
outside S are distinct, and there are at most qd total phase vertices;
this proves the budget bound. No claim that these survivors are foreign
is needed for an enumeration lower bound.

This test is sufficient, not universal. It can certify targets outside
the all-one component, and its padding loop need not consist of all-one
blocks. It applies to arbitrary singular transition tables when its
conditions hold. Failure remains inconclusive. With L supplied, the
complete graph, loop searches, and arithmetic counts can all be built
in polynomial time in L and q using (2), even when |B_L| is exponential.

## 3. Extending finite width checks to all widths

For q<=3, each function on the state set has transient at most two and
eventual period dividing six. Thus both anchor outputs in (1) and O_n
are unchanged by n->n+48 once n>=4. With L=8, this change preserves r
and increases k by six. Every chosen loop has d<=3, so target's phase
is unchanged as well. The graph, target, component, and entry path of
any certificate can therefore be reused at n+48, adding six free
blocks. This is an exact finite-function argument, not an extrapolation
from observed canonical periods.

Consequently a complete check of all transition tables and all even
residues in any interval of 48 widths can certify an all-width result
for three-state filters. Arbitrary initial states are covered by
relabeling the tables; fewer states can be padded with unreachable
states. A decoder and its transition tables may still be chosen
independently at each width.
