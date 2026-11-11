# Exponentially many survivors inside the full erodible-sector promise

**Theorem.** Let n>=4 be even. A q-state deterministic binary automaton
has permutation letter transitions and accepts O_n. For every positive
even L with k=floor((n-4)/L)>=q^2-1, at least

    2^((L/2-1)*(k-q^2+1))                              (1)

distinct accepted states satisfy all of

    c(x)=0, chi(x)=eta(x)=0, x in S_0.

They have exactly the same final automaton state as O_n. Their separate
root indicators also agree with O_n. Models and decoders may depend on n.
If q=o(sqrt(n)), choosing even L tending to infinity with Lq^2=o(n)
gives at least 2^(n/2-o(n)) survivors at every sufficiently large even n.

This closes the **survivor-enumeration** gap left by the
[erodible-domain theorem](erodible-block-filter-obstruction.md): adding
the sector prefilter does not make enumeration of every survivor
subexponential for this architecture. There is no assumption about the
growth of the canonical period.

**These are survivors, not certified false positives.** If p_n is the
canonical period and B is the bound in (1), the unconditional foreign
count supplied here is only max(0,B-p_n). The theorem does not exclude
exact membership, either score-and-clock certificate, or symbolic
aggregation. It also does not cover every singular automaton, large
growing state spaces, or position-dependent transition tables.

## 1. An explicit language inside the joint promise

Define the width-2j block

    U_j = R_1 || R_(2j-1) = (1, 2j-1, 0^(2j-2)), j>=1.

Concatenations U_(j_1)||...||U_(j_s), where the j_i sum to m, are exactly
the aligned-sector root compositions of width 2m. To see necessity,
consider the first root of a root composition at an even position. A
good aligned pair must be (0,even) or (odd,odd). The positive first
occupancy therefore forces the root length to be one; otherwise its
next cell is zero. The following root has odd length. These two roots
constitute U_j, and the next root again starts at an even position.
Repeating proves the characterization. Sufficiency follows directly
from the same pair condition.

The composition of m is recovered uniquely. Thus this language has
exactly 2^(m-1) states for m>=1, and one empty state at m=0. Every member
is Catalan and erodible by the proved root-append identity
c(x||R_j)=c(x). Closure under arbitrary erodible concatenation is not
being assumed. One sweep sends each U_j to R_(2j), independently across
the zero-ending output boundaries; the corresponding staggered-sector
root compositions have only even root lengths.

Fix the initial prefix O_4. Concatenate arbitrary blocks from the above
language of width L, and finish with an even number r<L of ones.
Every resulting state is still a root composition in S_0. Its first
four occupancies are one, so chi=eta=0. The prefix also makes it
distinct from R_n for n>=4.

Already without an additional automaton, O_4 followed by the complete
language at width n-4 gives 2^(n/2-3) joint-promise states for even n>=6.
This is an all-width size bound; it is not an all-width foreign-state
bound.

## 2. Repair the final automaton state without leaving the language

Let B_L denote the width-L language from section 1, of size
b=2^(L/2-1). It contains O_L. Let s be the automaton state after O_4,
and a its transition on O_L. Since a is a permutation, its orbit from
s has length ell<=q.

Use the phase graph whose vertices are (state, block count mod ell).
Every block in B_L acts as a permutation. Consequently the reachable
set from (s,0) is strongly connected: the inverse of each generator
on this finite set is a positive power of that generator. It is closed
and has at most q*ell<=q^2 vertices. Write h for its size minus one.

For k>=h, choose k-h arbitrary blocks. The desired final vertex is
(a^k(s), k mod ell). A shortest path from the vertex reached by the
chosen blocks to this target has length d<=h. Phase agreement forces
d=h modulo ell. Append that path, then h-d all-one blocks. The latter
return to the same target because h-d is a multiple of ell. Finally
append O_r, where n-4=kL+r.

The resulting word has exactly width n and precisely the same final
automaton state as O_n. Its fixed-width free blocks can be read back
from fixed positions, so different choices give different physical
states regardless of how their repairs differ. Every repair block is
in B_L and therefore preserves the joint promise. There are b^(k-h)
distinct survivors. Since h<=q^2-1, this proves (1).

For q=o(sqrt(n)), take even L tending to infinity with Lq^2=o(n), for
example an even integer asymptotic to sqrt(n/q^2). Then

    (L/2-1)*(floor((n-4)/L)-q^2+1) = n/2-o(n).

The alphabet can itself be exponential in L. The symbolic universal
bound (1) does not construct it, and the existential enumeration lower
bound does not claim a cheap exhaustive alphabet construction.

## 3. Singular models and randomized cascades

For a singular automaton, compute the all-one block orbit from s, with
transient mu and eventual period ell. Build the same phase graph.
If the strongly connected component containing the eventual all-one
cycle is closed, follow all-one blocks until first entering it. Let
that prefix have g blocks, and let h be the component size minus one.
For k>=max(mu,g+h), the same proof gives b^(k-g-h) survivors. The
entry path has no repetitions before reaching the component, so
g+h<=q*ell-1<=q^2-1. Failure of the closure test is inconclusive.

This condition is sufficient, not necessary. It is checked on the
chosen block alphabet, not inferred just from letter-map singularity.

A cascade of reversible automata is a reversible product automaton;
q in (1) is its total number of product states, not the number of
filters. Fixing random choices before reading the input gives the same
bound for every resulting reversible q-state model accepting O_n.
Thus sound randomized cascades of this form cannot evade the survivor
bound by claiming independent rejection probabilities. Fresh randomness
depending on position or state, and other randomized architectures,
are not automatically covered by this fixed-model statement.

## 4. Research consequence

An exact algorithm that explicitly visits every survivor pays at least
2^(n/2-o(n)) work under the theorem's assumptions, even if the joint
prefilters are free and even if every survivor happens to be canonical.
An algorithm that counts an entire represented set at once has no such
per-survivor cost. That distinction preserves the constructive route:
find countable global features, then aggregate and correct their
survivor sets without enumerating them.

The stronger task of constructing exponentially many *certified foreign*
states inside this joint promise remains open. The observed scarcity
of canonical states among words in U_1 and U_2 does not prove it.

The [canonical-anchor follow-up](canonical-anchor-filter-obstruction.md)
now compiles the full root-block alphabet polynomially and permits a
second canonical target. It resolves all 54 singular three-state cases
that this note's sufficient criterion leaves inconclusive: every filter
with at most three states accepting both anchors has exponentially many
joint-promise survivors. Larger singular models still need a certificate.

## 5. Implementation and independent controls

[joint_sector_filters.py](joint_sector_filters.py) constructs and verifies
the closed-component certificates, counts their families, and supplies
individual repaired states. Every point certificate says canonical
membership is undetermined. The universal symbolic bound can return
just the base-two logarithm, without constructing the block alphabet,
the survivor family, or a large integer count.

The [saved audit](results/joint-sector-filter-obstruction.json) contains:

* Exact agreement between the block-language generator and exhaustive
  Catalan-state filtering at even widths through twelve. All 63 generated
  nonempty language states also pass independent literal erasure,
  paying for 555 memoized sweeps and 5,385 local gates.
* All 746 binary transition pairs through three states, with initial
  state zero. All 41 reversible cases and 651 singular cases pass;
  54 singular cases remain inconclusive. Relabeling states covers other
  initial states for this exhaustive transition-table collection.
  All 576 four-state permutation pairs also pass.
* 10,240 distinct-within-family literal construction checks across five
  models and all four even remainders modulo eight. These include a
  genuine transient, the existing sector filter, and a five-state
  permutation model with a 25-vertex phase graph and 24 repair blocks.
  These checks use neither erasure trajectories nor canonical orbits.
* At n=1,000,000, q=7, and L=204, the symbolic bound is 2^490153 joint
  survivors, computed without enumerating any block or candidate.

Separate finite membership controls pay for 774 canonical sweeps:

| n | O_4 followed by a sector root composition | Canonical members | Foreign members |
|---:|---:|---:|---:|
| 6 | 1 | 1 | 0 |
| 8 | 2 | 1 | 1 |
| 10 | 4 | 1 | 3 |
| 12 | 8 | 1 | 7 |
| 14 | 16 | 2 | 14 |
| 16 | 32 | 1 | 31 |

In particular the tempting claim that only O_n is canonical in this
larger language is already false at n=14. No asymptotic foreign count
is extrapolated from the table: O_8||U_3=(1^9,5,0^4) is the second
canonical member at that width. Nine focused tests and 62 related tests
pass, including certificate tampering, explicit caps, nontrivial phase
padding, and the distinction between survivors and foreign states.
