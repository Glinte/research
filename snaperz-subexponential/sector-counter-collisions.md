# Canonical collisions for commutative counters on the sector automaton

**Theorem.** At every even width n>=8, the complete transition-count
vector of the known 22-state sector DFA takes the same value on a
canonical state and at least

    C_floor(n/4) - C_(floor(n/4)-1)
      = 2^(n/2-O(log n))

distinct foreign states. They also have the same final automaton state,
terminal coordinate, and root-marker value.

Therefore arbitrary nonlinear decoders of these features cannot decide
canonical membership. Any sound filter using only these features retains
that many false positives. This covers any number of additive counters,
arbitrary counter weights and moduli, and a final decoder of unrestricted
complexity. The model may be refitted at each width. It also excludes
both the invariant-score and fully approximate robust counting
certificates for scores depending only on these features, independently
of the clock family.

The theorem concerns commutative counters: their final values depend
only on how often each base-automaton edge was traversed. It does not
cover counter feedback that changes future transitions, ordered products
of noncommuting updates, or extra features such as the known color chi.
Indeed chi explicitly distinguishes the witnesses here.

## 1. A canonical phase available without counting its orbit

Let n=4m+2r with r in {0,1}. Directly applying two sweeps to the all-one
state gives

    A_n^2 O_n = (1,3,0,0)^m || (1,1)^r.              (1)

The first sweep produces (2,0)^(n/2). On the second sweep, each two
successive (2,0) pairs become (1,3,0,0); an unmatched final pair becomes
(1,1). Zero outputs separate the processed blocks, so the formula
follows from the local gates. Since O_n is on the root cycle, (1) is
canonical for every even n. Its construction uses just two sweeps.

Put P=(1,3) and Q=(0,0). The canonical word in (1) is (PQ)^m followed
by the fixed suffix (1,1)^r.

## 2. A family of legal reorderings

Take any Dyck word d of semilength m. Replace each up-step by P and
each down-step by Q, then append (1,1)^r. Denote the physical result by
x_d. It has width and mass n. A P block raises the prefix surplus by
two, and a Q block lowers it by two. Inside P, the first coordinate
leaves the surplus unchanged; inside Q, it decreases by one before
the second decrease. Thus the Dyck prefix condition proves x_d is
Catalan, including every intermediate coordinate.

Restrict to Dyck words starting with two up-steps. Every resulting
physical word begins (1,3,1,3). Its conserved prefix color is

    chi(x_d)=1,

whereas the canonical root has chi=0. Every such state is foreign.
Distinct Dyck words yield distinct physical words. The number of Dyck
words of semilength m starting with up-down is C_(m-1), by deleting
that first peak. All others start up-up. Hence the foreign family has
exactly C_m-C_(m-1) members.

For m>=2,

    C_m-C_(m-1) = 3(m-1)/(4m-2) * C_m >= C_m/2
                >= 4^m / (2(m+1)(2m+1)).             (2)

This gives the stated exponential lower bound at every even n>=8.

## 3. Why the entire counter vector collides

Let a be the sector DFA's initial state and s its state after reading
W(P). In the established determinization a=0 and s=3. Reading either
W(P) or W(Q) from s returns to s. Every family member starts with P,
then executes m-1 P loops and m Q loops, in some order, before the same
fixed suffix. Therefore its transition-count vector is exactly

    c_a(P) + (m-1)c_s(P) + m c_s(Q) + r c_s(1,1),    (3)

including the canonical alternating order. Its final DFA state is also
independent of the order. No invariance hypothesis on the counter or
decoder is needed for this equality.

Both the canonical and foreign words begin with a one, so their root
indicators are zero for n>=8. Every Dyck word ends with a down-step:
the common terminal coordinate is zero for r=0 and one for r=1.
Adding those flags to the decoder cannot distinguish the words.

This argument generalizes immediately to any deterministic base
automaton satisfying

    delta_(W(P))(a)=s,
    delta_(W(P))(s)=delta_(W(Q))(s)=s.                (4)

The automaton, its counter weights, and its decoder may depend on n.
Condition (4) is a sufficient local test, not a classification of all
counter architectures. It includes the known sector DFA and the
one-state counter model. A product of base automata satisfying (4)
again satisfies it, so the collision also covers finite cascades of
such commutative-counter features, with arbitrary joint decoders.

## 4. Consequences for exact counting certificates

An invariant score normalized at the root has value one at the
canonical phase (1). Equality of the complete feature vectors forces
the same value at every foreign witness. Invariance propagates value
one around any of their foreign cycles. Telescoping the clock around
one such cycle F gives

    sum_(x in F) (h(Ax)-h(x)-1)^2 >= |F| >= 1,

so the strict residual condition J<1 fails for every clock.

The [fully approximate robust certificate](robust-root-isolation.md)
would imply that the threshold s>1/2 identifies the canonical cycle
exactly. A canonical/foreign pair with the same score makes that
conclusion impossible, so that certificate is excluded too. This
argument does not assume that the supplied score is exactly invariant.

The survivor count in (2) obstructs enumerating all accepted states.
Symbolically counting a large accepted set and correcting it remains
outside this cardinality argument. Neither this theorem nor the
[integer counter-collapse theorem](sector-counter-obstruction.md)
settles the general subexponential pulse-counting problem.

## 5. Implementation and checks

[sector_counter_collisions.py](sector_counter_collisions.py) checks the
generic two-loop condition, constructs foreign states from Dyck words,
computes their exact common feature vector, and returns the exact
Catalan count or a symbolic exponential lower bound. The interface
reports an inconclusive result when the sufficient loop condition fails.
It does not declare the corresponding architecture free of collisions.

The [saved audit](results/sector-counter-collisions.json) checks all 2,858
members of these families at widths 8,10,...,34. Each check verifies
prefix admissibility, the wrong conserved color, the entire transition
histogram, final state, terminal coordinate, and root flag. The canonical
comparison states are independently obtained with 28 total sweeps from
the corresponding all-one states; no complete root orbit is traversed.

At width 10^6 the symbolic bound gives at least 2^499962 foreign states.
The audit computes their common transition histogram without expanding
a single physical word. A second symbolic control uses width 10^50.
Tests cover other qualifying automata, products, failed loop conditions,
forged certificates, and invalid Dyck words.

```sh
python sector_counter_collision_audit.py
python -m unittest test_sector_counter_collisions test_sector_counter_obstruction test_uniform_dfa_invariants test_root_family_transfer test_canonical_anchor_filters test_joint_sector_filters test_erodible_block_filters test_balanced_block_filters test_fixed_width_reversible test_invertible_score_obstruction test_uniform_spectral_obstruction test_invariant_score_counter test_local_score_obstruction
```

All 115 related tests pass. The practical next target is additional
state that changes future transitions or records order between blocks,
with soundness checked on the relevant promised domain. Increasing the
precision or number of counters on the same base automaton cannot
recover order already discarded by (3). The known color chi is a simple
example of an additional feature that distinguishes this family.

The subsequent [joint-promise construction](joint-counter-collisions.md)
uses different blocks to retain 2^floor(n/16) survivors inside
c=chi=eta=0 and S_0 at every even n>=16. It also preserves full aligned-pair
histograms within pair-position parity classes and arbitrary prefix/suffix
windows at a stated cost in free blocks. This closes the filtered-domain
gap for survivor enumeration, including randomized filters restricted to
those features. Unlike the family proved foreign here, its members are
not all foreign: at width 32 the word 01 is canonical. The later
[section-prefix theorem](section-prefix-recognizer.md) certifies that
every first-bit-one word is foreign at even n>=18, giving an all-width
score/clock exclusion for the original counter/pair-histogram interface
inside the core/color/sector promise. I_16 rejects that half. With the
section filter also imposed, the retained first-bit-zero family remains
exponential, but its canonical intersection still needs further work.
