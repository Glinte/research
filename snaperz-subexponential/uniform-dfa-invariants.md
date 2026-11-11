# All-width and eventual invariant readouts of a supplied DFA

Fix a deterministic binary automaton with q states and a width condition
n mod M in H. Its final-state decoder is independent of n. The transition
tables may be singular. This note gives polynomial-time constructions
of all sweep-invariant decoders, both at every allowed width and at all
sufficiently large allowed widths. They do not traverse canonical orbits.

The eventual version matters for asymptotic counting: a finite list of
small-width failures cannot by itself exclude a uniform architecture
that handles those lengths separately.

## 1. Read an input and its sweep simultaneously

Use the established four-state binary sweep transducer, including its
final output word. A combined state records

    (transducer state, input DFA state, output DFA state, width mod M).

An input bit updates the input DFA directly, feeds the transducer's
emitted word to the output DFA, and increments the width residue on
zero bits. There are at most N=4q^2 M states. Unreachable combined
states can be discarded before further work.

For a nonempty Dyck input, start the combined machine at
(N,start,start,0), where the first N denotes the transducer's initial
state. At the end, feed the transducer's final output to the output DFA.
The resulting pair (p,r) is exactly

    (DFA(x), DFA(A_n x)).

Thus a scalar decoder d is invariant precisely when d(p)=d(r) for
every resulting pair at an allowed width.

## 2. A finite nonempty-Dyck grammar

For combined states u,v, let D_(u,v) be the nonempty Dyck words taking
u to v. These languages have the productions

    10,
    1 D_(delta_1(u),b) 0,
    D_(u,w) D_(w,v),

with the endpoints in each production required to agree. The first
production exists when delta_0(delta_1(u))=v. Saturate productive
endpoint pairs under wrapping and concatenation. There are at most
N^2 pairs and O(N^3) productions. A stored derivation proves each
productive pair; closure proves that no nonempty Dyck word is omitted.
The derivations can be stored as a directed acyclic straight-line
grammar rather than expanded words. Witness lengths can be exponential
in the number of summaries; their binary lengths are still polynomial.

The use of **nonempty** children is essential. For every dependency
from a production's parent to a child, the surrounding context adds
at least one unit of Catalan width: wrapping adds one, and concatenation
adds the positive width of the other child.

Consequently D_(u,v) has unbounded widths exactly when its productive
dependency graph can reach a directed cycle. A dependency cycle pumps
a positive-width context around a fixed productive derivation. If no
cycle is reachable, the derivation depths are bounded and the language
is finite. Iteratively deleting vertices with no remaining dependencies
finds exactly the finite summaries, in child-before-parent order.

For a finite summary, compute its exact largest width by taking the
maximum of 1 for a base production, 1+max(child) for a wrap, and the
sum of both child maxima for concatenation. This is a DAG calculation,
not a search through all words up to the largest width.

## 3. The two invariant partitions

Each productive summary from the initial combined state determines a
sweep-output pair (p,r), after final-output flushing. Keep only allowed
width residues. Make two undirected graphs on the original q DFA states:

* Join p and r for every productive summary in the all-width graph.
* Join them only for summaries of unbounded width in the eventual graph.

**Theorem.** A decoder is invariant at every positive allowed width iff
it is constant on the components of the all-width graph. It is invariant
at every sufficiently large allowed width iff it is constant on the
components of the eventual graph.

For the second claim, an unbounded-width edge crossing two decoder
values gives arbitrarily large counterexamples. Conversely, if all
unbounded edges preserve the decoder, the remaining violations occur
in finitely many finite summary languages. The maximum of their exact
largest widths gives a computable cutoff beyond which invariance holds.
The decoder may take values in any set; no Boolean or linear-readout
assumption is needed for this equivalence.

## 4. Root normalization also has a finite all-width test

For positive roots, saturate triples (s,t,r) representing a word
1^n 0^n taking original state s to t, with n mod M=r. Seed the n=1
triples. Wrapping 1...0 gives an edge

    (s,t,r) -> (a,delta_0(t),r+1 mod M)
    whenever delta_1(a)=s.

There are at most q^2 M triples. Every edge increases n by one. A
triple has unbounded root widths iff it is downstream of a reachable
cycle. Other triples form a DAG whose longest paths give their exact
largest positive root widths. Restrict to s=start and allowed residues
to get the output states that occur for some root, or for roots at
arbitrarily large widths.

For Boolean decoders, mark every invariant component meeting the
corresponding root-output set. Accept precisely the marked components.
This is the **smallest** invariant root-normalized readout of the
supplied architecture, for either the all-width or eventual contract.
For scalar scores normalized to one, these components are forced to
one and the other component values are free.

The Boolean readout contains the whole canonical cycle at every width
where both invariance and root acceptance hold. The eventual construction
has an explicit cutoff, obtained from the finite violating sweep and
root languages. Its soundness is not inferred from selected anchors.

## 5. Consequence for the filter-enumeration question

Feed this smallest Boolean readout to the
[root-family transfer](root-family-transfer.md). To impose a general
width condition, first augment the original DFA with its width residue;
the zero transition advances it and the one transition leaves it fixed.
Accept only the marked states at allowed residues. This remains a
polynomial-size fixed DFA.

If its root-family transfer has productive branching, it retains
exponentially many joint-promise states on an arithmetic progression of
allowed widths. Every other invariant root-normalized Boolean decoder
for these transition tables accepts at least that many states. Thus
enumerating all survivors is not subexponential for any such decoder.
For the eventual contract, discarding the finite initial segment before
its cutoff does not remove the exponential family.

If the minimum has polynomial or finite root-family growth, that is an
actual invariant, eventually sound filter escaping this particular
witness-family obstruction. It does not imply polynomial growth of all
accepted Catalan states, exact canonical membership, or fast pulse
counting. The remaining scalar clock or exact-isolation requirements
are not supplied by this partition construction.

The model and decoder are fixed across widths, apart from the explicit
regular width condition. Arbitrary width-dependent transition tables
or decoders, and general weighted-automaton scores, are outside this
uniform architecture test. Graph and grammar caps must report an
incomplete result, never an invariant partition or cutoff.
