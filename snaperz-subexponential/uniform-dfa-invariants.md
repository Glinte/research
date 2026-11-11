# All-width and eventual invariant readouts of a supplied DFA

Fix a deterministic binary automaton with q states and a width condition
n mod M in H. Its final-state decoder is independent of n. The transition
tables may be singular. This note gives polynomial-time constructions
of all sweep-invariant decoders, both at every allowed width and at all
sufficiently large allowed widths. They do not traverse canonical orbits.
The polynomial bound is in q and the explicit residue-state count M,
not in the bit length of a succinctly specified modulus.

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

## 6. Export the complete scalar score family

Give each unmarked invariant component its own rational parameter and
set every marked component to one. With the original deterministic
letter matrices, this is the complete affine family of invariant,
root-normalized scalar readouts for the chosen contract. It can be
passed directly to the [exact score-and-clock solver](invariant-score-counting.md).
Learning need only propose transition structure; conservation and the
allowed final-state coefficients are determined exactly.

For the eventual contract, distinguish two cutoffs. The smallest
Boolean filter's cutoff ignores finite edges between two rejected
components: both have value zero. The whole affine family must also
exclude those finite edges, since its two free parameters may differ.
Its common cutoff is one plus the largest width of a finite sweep edge
joining components whose values are not forced equal, or of a root
output in an unmarked component. Components forced to one have equal
values even if the partition keeps them separate. This gives a validity
bound for every choice of the exported parameters.

A regression control makes the distinction strict. A trie separating
the three states of the foreign width-four cycle containing (1,2,1,0)
has a minimum Boolean cutoff of two, but its whole scalar family has
cutoff five. The Boolean minimum rejects all three states equally; its
three free score values can break invariance on that cycle at width four.

Exact invariance and root normalization do not isolate the canonical
cycle. The remaining clock residual must still be below one. Failure
of a supplied clock family is not a failure of every possible clock,
and exponential survivor growth does not obstruct symbolic aggregation.

## 7. Implementation and audit

[uniform_dfa_invariants.py](uniform_dfa_invariants.py) implements the
grammar, both partitions, exact finite cutoffs, capped physical witness
expansion, root-family growth analysis, and affine score-family export.
The verifier checks the stored derivations and complete production
closure, then recomputes finite/unbounded classifications, root ranges,
and partitions. It does not rely on the saturation procedure to assert
that its discovered summary relation is complete.

The [saved audit](results/uniform-dfa-invariants.json) covers all 746
binary transition-table pairs with at most three states and initial
state zero. Relabeling covers every choice of initial state. Each is
compiled for all positive widths and for positive even widths:

* 1,492 complete grammar certificates and independent root-range checks;
* 11,796 Boolean decoder checks against the component characterization;
* 256,624 model/domain comparisons using all Catalan states through width
  six, with the 196 literal sweeps cached once;
* 4,158 expanded physical witnesses for sweep-output pairs, attaining
  the largest width when the corresponding language is finite.

Every eventual minimum has exponential root-family growth. Of their
soundness cutoffs, 1,478 are one and 14 are two. This audits the new
compiler; the earlier three-state anchor theorem already gave a
stronger width-dependent enumeration obstruction for that small class.
The largest compiled grammar in this audit has 2,808 summaries and
105,372 productive productions. The artifact stores compact rows and
a digest of the full deterministic certificate stream; the selected
larger controls below retain their complete certificates.

The controls distinguish useful cases:

| Supplied architecture/readout | Certified result |
| --- | --- |
| Known 22-state sector DFA, even widths | Its sector union is invariant and root-normalized at every allowed width; the minimum is nonconstant and has exponential root-family growth. |
| Ten-state two-anchor predicate | Its supplied readout fails eventual invariance and root normalization. Its repaired minimum is sound from width three and has exponential root-family growth. |
| Three-state exact-root detector | It accepts every root but fails eventual sweep invariance. Root normalization alone does not give canonical soundness. |
| Accept everything except the exact word for R_k, k=2,4,8,20 | The supplied readout and eventual minimum have exact soundness cutoff k+1; maximum-width witnesses realize the final defect. |

Excluding the exceptional width by a residue condition removes the
last control's defect entirely. The tests check this separately.

As an integration control, the sector architecture exports 20 free
scalar component parameters, with the root components fixed to one.
With unary occupancy clocks, the exact solver gives J=10/17 at width
four and recovers p_4=6, v_4=1, T_4=9. At width six its minimum is

    71100441007813088437 / 3529146786231125774 > 1,

so that supplied score/clock family fails the certificate. No canonical
orbit labels or sweeps construct either family. The width-four result
is a pipeline control, not a new uniformly feasible counting family.

```sh
python uniform_dfa_invariant_audit.py
python -m unittest test_uniform_dfa_invariants test_root_family_transfer test_canonical_anchor_filters test_joint_sector_filters test_erodible_block_filters test_balanced_block_filters test_fixed_width_reversible test_invertible_score_obstruction test_uniform_spectral_obstruction test_invariant_score_counter test_local_score_obstruction
```

All 97 related tests pass. They include finite-exception cutoffs,
residue restrictions, physical witness expansion, score-solver export,
tampered certificates, and inconclusive resource caps.

## 8. How to use this in the filter search

Propose a small singular transition architecture, compile its invariant
partition, and retain the minimum Boolean filter or the complete scalar
family. Evaluate the exact clock residual with a separately supplied
clock family. For a survivor-enumeration proposal, also classify the
minimum filter's root-family growth before investing in larger samples.

A finite cascade can be represented by a product automaton and a joint
decoder. Charge the product size and certify the joint model; there is
no independence assumption that permits multiplying empirical rejection
rates. These certificates provide no false negatives on the canonical
cycle at their stated widths, but requiring invariance on the whole
Catalan domain is stronger than merely requiring canonical acceptance.
Filters sound only on the canonical cycle, arbitrary randomized rules,
and invariance restricted to an additional promise need separate tests.
The unresolved target remains a uniformly cheap feature-and-clock family
that passes the full counting certificate.
