# Easy arithmetic membership with no uniform finite-state orbit relation

The original Snaperz sweep has a useful separation between arithmetic and
finite-state descriptions. There is a regular family of pairs of silent
Catalan states whose orbit-membership test is precisely

    gcd(9r+7, 9s+7) = 1.                                  (1)

The test and its first hitting time take polynomial bit work in r,s.
Nevertheless, the relation of being on the same Snaperz cycle, uniformly
over all widths, is not a rational relation in the occupancy or binary
word encoding. No single nondeterministic two-tape finite-state transducer
can recognize it, even when Catalan validity, equal width, and occupancy
cap four throughout both orbits are promised. Arbitrary asynchronous
reading and epsilon transitions do not help.

This is not a lower bound for arithmetic algorithms, width-dependent
automata, or canonical membership. The witnesses are explicitly
noncanonical. The new content is the nonrationality theorem and its
constructive nonsemilinearity certificate; the wave and product dynamics
are existing results.

## 1. Two waves turn membership into coprimality

For each r>=0 define the occupancy words

    B_r = (3,2) || (0,1,2)^r || (0,0,0),
    C_r = (2,2) || (2,0,1)^r || (1,0,0).

Their common width and mass are 3r+5. Both words are prime Catalan:
their prefix surplus is positive at every proper nonempty prefix.
For B the head surplus is three, each middle triple visits 2,2,3,
and the last triple visits 2,1,0. For C the head surplus is two,
each middle triple visits 3,2,2, and the last triple visits 2,1,0.

The [cap-four wave theorem](bounded-four-waves.md) identifies B_r with
its width-(3r+5) source and proves

    A B_r = C_r,       per(B_r) = 9r+7.                    (2)

Every phase is silent at the final coordinate and has occupancy at most
four. Thus concatenating two blocks leaves their boundary gate inactive
forever. On the product, one ordinary sweep advances both phases by one.
Put

    X_(r,s) = B_r || B_s,       Y_(r,s) = B_r || C_s.

The target is reached exactly when

    t = 0 mod (9r+7),       t = 1 mod (9s+7).

The elementary Chinese remainder criterion proves (1). When it holds,
the least nonnegative time is

    t = (9r+7) * ((9r+7)^(-1) mod (9s+7)).                 (3)

The product's primitive period is lcm(9r+7,9s+7), and every terminal
observation is zero. Construction of the explicit words costs their
width; formulas (1)--(3) need no orbit construction.

This also decides the entire Cartesian regular input family

    source in B_* B_*,       target in B_* C_*.

Both target blocks are prime. The original source boundary remains a
balanced prefix at every phase, whereas the target has just one proper
balanced prefix, at its displayed boundary. Therefore membership forces
the two component widths, and hence their parameters, to match. A linear
scan recovers those boundaries, then (1)--(3) answer the query.

## 2. A constructive nonsemilinearity proof

Let S={(r,s)>=0 : gcd(9r+7,9s+7)=1}. A semilinear subset of N^2 is a
finite union of sets b+N v_1+...+N v_k. Every such set has a common
positive integer D with the following property: for each fixed s, its
horizontal slice is eventually D-periodic. The starting threshold may
depend on s, but D does not.

To prove this property directly, fix one linear component. At fixed s,
generators with positive second coordinate have only finitely many
possible coefficient combinations. The remaining generators are
horizontal. If none is positive the slice is finite. Otherwise choose
one positive horizontal length d. In each residue modulo d that its
additive monoid reaches, choose the least reachable value; adding d then
reaches every larger value of that residue. Thus the slice is eventually
d-periodic. Take a common multiple of these selected d over the finite
list of components. This proves the assertion, including finite slices.

Here is an explicit contradiction for every proposed D>=1. Set

    q=63D+1,       s=49D,
    j=(4-D) mod 7,       k=7+9j,
    r_0=(qk-7)/9.                                        (4)

These are nonnegative integers. For any h>=0 let r=r_0+7qh. Then

    9s+7 = 7q,
    9r+7 = q(k+63h).

Consequently (r,s) is outside S. On the other hand,

    gcd(9(r+D)+7,q) = gcd(9D,q) = 1,
    9(r+D)+7 = k+2D = 1 mod 7.

Thus (r+D,s) belongs to S. Taking h arbitrarily large defeats every
eventual threshold in the single slice s=49D. Therefore S is not
semilinear. No prime-distribution theorem or factorization is needed.

[orbit_gcd_relation.py](orbit_gcd_relation.py) constructs (4), including
a lift beyond a supplied binary threshold, using a constant number of
integer arithmetic operations. Integer bit lengths count toward cost.

## 3. Why asynchronous finite-state recognition also fails

Suppose a rational relation R correctly answered orbit membership on the
promised inputs. Intersect each tape separately with the regular languages
B_* B_* and B_* C_*. This is restriction by a Cartesian product of regular
languages, under which rational relations are closed. There is no use of
the generally false claim that arbitrary rational relations are closed
under intersection.

The block languages have unambiguous finite-state parsers. While reading
each tape, annotate complete middle triples with one of four counters:
the two source parameters r,s and the two target parameters u,v. Combine
the parsers with the proposed transducer. Its successful finite paths
form a regular language, and the sums of their four nonnegative edge
weights form a semilinear subset of N^4. This is the regular-language
case of Parikh's theorem; see the primary
[automaton construction by Esparza, Ganty, Kiefer and Luttenberger](https://arxiv.org/abs/1006.3825).

Intersect this semilinear set with the linear equations r=u and s=v,
then project onto r,s. Semilinear sets are closed under these operations.
Every remaining pair consists of valid equal-width Catalan states, so
even an arbitrary extension outside the promise must give exactly S.
Section 2 contradicts semilinearity.

Occupancy words here use only the finite alphabet {0,1,2,3}. The binary
Dyck encoding sends each occupancy a to 1^a 0, a fixed finite code.
Composing a proposed binary recognizer with this code on both tapes
would give the forbidden occupancy recognizer. Thus the same theorem
holds in the exact binary encoding of the sweep.

More generally, finite-state recoding cannot make this relation rational:
if E is a rational encoding and a rational target orbit relation gives
correct answers between its codes, compose E, that relation, and E's
converse. The result would be a rational recognizer on the original
words. This statement requires an orbit-faithful recoding; it does not
cover arbitrary arithmetic encodings or an algorithm whose automata
depend on the supplied width.

## 4. Testing the bounded-automatic-action connection

Bartholdi's 2026 preprint
[Automatic actions I, Theorem 4.1](https://arxiv.org/html/2606.08101v1)
constructs an omega-regular orbit relation for finitely generated inverse
semigroups acting by bounded automatic transformations. It is a stronger
framework than synchronous rooted-tree automorphisms and is a relevant
candidate for accelerating the known four-state sweep transducer.

The theorem cannot supply a uniform orbit recognizer in our finite-word
coordinates. Pad each finite word with a distinct terminal symbol #
forever. If its orbit relation were omega-regular, a finite automaton
could read the finite pair of words and accept exactly when the reached
state admits an accepting continuation on (#,#)^omega. On equal-length
inputs this would give a synchronous regular, hence rational, relation,
contradicting Section 3. The same argument covers omega-regular recodings
whose pulled-back orbit relation is faithful on these padded words.

This excludes that direct uniform application; it does not assert that
every alternative presentation of Snaperz lies outside Bartholdi's class.
A non-finite-state arithmetic recoding is an explicit remaining option.
Indeed (1) already solves the witness family's membership efficiently.

## 5. Research boundary

The example distinguishes representation difficulty from computational
difficulty. No single finite-state orbit relation exists even for these
easy, bounded-occupancy products. The complete relation nevertheless has
a short gcd algorithm on the specified family, with an exact first clock.

This does not show that the canonical orbit has nonregular membership,
that width-specific automata need exponential size, or that subexponential
canonical counting is impossible. The product has a permanent silent cut
and cannot contain the canonical root. Further work should seek arithmetic
transformations that survive interactions across a canonical cut, rather
than enlarge an automaton to recognize these already solved products.

## 6. Independent checks

Six stdlib unittest tests pass. The
[independent audit](orbit_gcd_audit.py), with its
[saved report](results/orbit-relation-nonrational.json), checks 49 complete
single-wave cycles and 81 complete product cycles by literal local gates.
It verifies every earliest hit and all 6,561 source/target combinations
in the Cartesian test family, including different component widths.
Of the 81 aligned products, 56 accept their specified target.

This validation uses 125,291 ordinary sweeps and 5,799,827 local gates,
separately from the arithmetic constructors. It checks 10,000 proposed
horizontal periods beyond threshold 10^9, and three larger certificates
with parameters or thresholds up to 6,644 bits. Those large words and
orbits are not materialized. Three further binary-parameter membership
controls include a 6,650-bit first hitting time computed with no source
sweeps. Five source hashes are saved and verified.

The exhaustive controls establish finite implementation agreement; the
arbitrary-D contradiction in Section 2 proves nonsemilinearity. The audit
does not construct a nonexistent universal automaton or infer asymptotic
hardness from the measured clocks.
