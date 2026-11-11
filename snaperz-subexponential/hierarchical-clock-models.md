# What a fixed hierarchy can and cannot do

The proposed tree model was a hierarchy of small choices: a state is
encoded by a path, and updating a prefix of the path requires only that
prefix. Longer prefixes progressively refine the state. This would let a
recursive clock operate without reconstructing its entire state at each
level.

There is a precise obstruction to this proposal. If the same hierarchy
implements both the ordinary sweep A and the tail sweep P on all C_n,
its first informative split must have **Catalan(n) children**. Arbitrary
depth, nonlinear updates, nonuniform branching, and globally noninvertible
updates do not avoid the obstruction. This holds at every n>=2 and does
not assume exponential growth of the canonical period.

For A on just its canonical cycle, the bound is weaker: some split must
have at least the largest prime divisor of p_n children. These two scopes
must not be conflated. A supplied smooth period has a small-radix
hierarchical counter, even when the period is enormous.

This is a new consequence of the already proved full/tail primitivity
theorem, not a new primitivity result or a fast canonical counter. It
excludes a fixed hierarchy with small branching. It does **not** exclude
changing a plane tree's shape, asynchronous prefix replacement, a
schedule-dependent representation, or arithmetic on a very large radix.

## 1. The exact interface

Let T be a rooted tree. It may have unbounded depth and need not be
regular. An update f fixes the root, preserves depth, and sends a child
of v to a child of f(v). Thus the ancestor at level h of f(x) depends
only on the ancestor at level h of x. This is the prefix property.

The update need not be one-to-one or onto outside the encoded states.
It may be nonlinear and use different local rules at different nodes.
An encoder phi sends states to vertices at one depth, or to infinite
rays. For an action s on the states it satisfies

    phi(s x) = f_s(phi(x)).

A fixed arbitrary decoder may be used. Only nonconstancy of phi is needed
for the shared result below; an exact endpoint or unique-root decoder
provides it. These are paths in a hierarchy of state descriptions, not
the nodes inside a plane tree representing one Catalan state.

## 2. A primitive action forces one flat split

**Lemma.** Suppose permutations s_1,...,s_k generate a primitive action
on a finite set X of N>1 points. Any nonconstant shared encoder with the
above prefix property has N distinct children at one node of T.

For each depth h, put x~_h y when their encoded paths have the same
prefix at that depth. The prefix property preserves ~_h under every
generator. It also preserves it under inverse generators: on the finite
set X, an inverse is a positive power of the generator. No global inverse
of f_s on T is needed. Thus ~_h is an invariant equivalence relation.

Primitivity makes every ~_h either indiscrete or equality. Nonconstancy
gives a finite first level h with more than one prefix, even for rays.
At level h-1 all states share one node. At level h they occupy N distinct
children of that node. This proves the lemma and injectivity of phi.

The [full/tail theorem](sweep-tail-group.md#2-there-are-no-nontrivial-blocks-at-any-width)
proves that <A_n,P_n> is primitive on C_n for every n>=2. Consequently

    maximum branching >= |C_n| = binom(2n,n)/(n+1).       (1)

Unlike the earlier linear and free-word bounds, (1) needs neither
alternating-group containment nor a characteristic-zero representation.
There are no exceptional composite widths. In particular, a binary,
fixed-alphabet, polynomial-branching, or exp(o(n))-branching hierarchy
cannot support this shared full-domain interface.

The bound is sharp as a representation statement: a star with one child
per Catalan state implements every state permutation at its children.
This construction supplies no counting algorithm.

## 3. One periodic orbit: a different, sharp bound

Let one tree update have an encoded cycle of exact period p. A unique-root
decoder forces exactness when the physical cycle has period p: merging
two phases would merge a root visit with a nonroot visit after some
common number of updates.

Let p_h be the period of the level-h prefix on this orbit. Then

    p_0=1,   p_h divides p_(h+1),
    r_h=p_(h+1)/p_h <= children of the level-h prefix.    (2)

Indeed f^p_h fixes that prefix, and its action on the selected next child
has exact period r_h. That child's orbit cannot exceed the number of
children. At a sufficiently deep finite level the p marked paths are
distinct, so p_H=p. Thus p is a product of the integer ratios r_h.

Writing p=product_q q^e_q gives two necessary conditions:

    maximum branching >= max {q : q divides p},
    sum of the nontrivial ratios r_h >= sum_q e_q*q.     (3)

The second follows by repeatedly splitting a composite ratio ab into a
and b: a+b<=ab for a,b>=2. Both bounds are attained by a mixed-radix
odometer whose radices are the prime factors of p, with multiplicity.
Read digits from least significant to most significant; incrementing a
prefix is then independent of later digits, as required by the model.

In particular, a finite cycle is representable with branching at most
b>=2 **if and only if** every prime divisor of p is at most b. A deep
binary hierarchy can represent periods 2^e, but never period five.
Allowing noninjective updates and a transient before a finite cycle does
not change its possible period primes.

This argument extends to finite factors of an infinite-ray orbit when
the decoder depends on a finite prefix. It does not assume that an
arbitrary discontinuous decoder has that property.

The previously verified canonical periods give the following necessary
branching, without any new canonical orbit traversal:

| Physical width | Supplied p_n | Largest required branch |
| ---: | ---: | ---: |
| 3 | 5 | 5 |
| 16 | 466 = 2*233 | 233 |
| 35 | 201661 | 201661 |
| 50 | 439822 = 2*219911 | 219911 |
| 69 | 1125011 = 353*3187 | 3187 |

These finite values do not prove a growing-width lower bound for
canonical-only models. No lower bound on the largest prime divisor of
p_n has been established.

## 4. Two essential escapes

**A large radix can be succinct.** If p is already known, the update
t->t+1 mod p uses O(log p)-bit integers, even when its one-level tree has
p children. Equation (1) is a branching obstruction, not an exponential
bit-memory or running-time bound for arithmetic child selection. With
an explicit transition list that first informative split has N entries;
with a succinct formula its branching is still N but its encoding can
be much smaller. Discovering p from n is not performed by the odometer.

**Restructuring a binary tree escapes the hypothesis.** The complete
binary prefix code

    0, 10, 110, 1110, 1111

supports a five-cycle by replacing each codeword with the next and
retaining the remaining tail. This changes prefix depths and is not a
rooted-tree endomorphism. The five encoded rays cycle exactly. Hence
the single-orbit result does not rule out all binary tree representations
or asynchronous transducers. The earlier transducer-power work still
needs a separate evaluation bound; this example does not supply one.

There is also a concrete full-domain scope control at width four. The
three A-cycles have lengths 6, 5, and 3. Giving each its own mixed-radix
phase produces a five-branch hierarchy for A alone on all fourteen
states. The same codes fail prefix compatibility for P. The shared
bound is fourteen, rather than five; it must not be applied to A alone.

## 5. Research decision

Do not search for a shared small-radix hierarchy for A and P, or score a
learned model by depth alone. The first informative split already
contains the whole Catalan state set. This closes the proposed fixed
hierarchy even when its internal functions are nonlinear.

A constructive tree attempt must permit changes of shape or depth, or
be specialized to the actual scheduled canonical computation. Those
escapes need an actual long-return rule and a construction-cost bound.
They are not established by this obstruction. The main subexponential
counting objective remains open.

## Verification

The [implementation](hierarchical_clock_models.py) certifies necessary branching for supplied periods,
checks prefix-period profiles, and implements the sharp odometer controls.
It does not construct a Snaperz phase encoder. The audit exhausts all
16,384 binary depth-three tree endomorphisms, including noninjective maps and
transients, checks explicit shared Catalan stars, and verifies the
asynchronous five-cycle escape. Prior canonical and primitivity evidence
is reused with its source hashes checked, rather than replaying large
orbits. The proof above covers arbitrary depths and widths; these finite
checks audit the implementation and scope.

Reproduce the six focused tests and the charged audit with:

```sh
python -m unittest test_hierarchical_clock_models
python hierarchical_clock_audit.py results/hierarchical-clock-models.json
```
