# Periodic word substitutions require large free-group rank

A reversible substitution can act on a long word without being linear
in its letters. Words may also have short grammar descriptions. This
suggests a possible algebraic representation of long Snaperz returns,
outside the earlier regular algebraic matrix actions. The test here is
whether fixed automorphisms of a small free group can represent the
finite dynamics exactly, either on words or on their conjugacy classes.

There are two obstructions. The first already applies to **the canonical
orbit and the ordinary sweep alone**. At width 50, an exact conjugacy-class
encoding requires rank at least 109,955; an encoding by actual group
elements requires at least 109,954. The second applies to a shared model
of full and tail sweeps on all Catalan states and gives exponential rank
for every sufficiently large width, independently of the canonical period.

Neither assertion is a general counting lower bound. The canonical
numerical bounds use already known periods, and no exponential growth
of p_n is assumed or proved. Arbitrary branching word programs,
noninvertible substitutions, and infinite latent orbits with periodic
decoders are outside the model.

## 1. The external input and finite permutation actions

Write F_d for the free group on d generators and

    rho: Out(F_d) -> GL_d(F_3)

for its action on homology modulo three. Its kernel is IA_d(Z/3).
[Handel--Mosher, Theorem 4.1, printed p. 19](https://arxiv.org/pdf/1302.2379)
states that every periodic conjugacy class under an element of this
kernel is fixed. The authors also restate the property in the
[introduction, pp. 1--2, of their later paper](https://arxiv.org/pdf/1801.09241).
This does not assert that every element of IA_d(Z/3) is rotationless.

Let G<=Out(F_d) preserve a finite set S of conjugacy classes. Every
element of G acts as a permutation on S. For g in G intersect ker(rho),
each s in S is g-periodic and hence g-fixed by the cited theorem.
Therefore the permutation image of G on S is a quotient of rho(G).

The statement applies even when G is infinite, the representing words
are arbitrarily long or compressed, or every word has zero abelianization.
It bounds the permutation action through the homology of the
**automorphisms**. It does not assume that abelianizing the encoded words
distinguishes their states.

In particular, if alpha has a conjugacy-class orbit of exact length p,
and M=rho(alpha), then

    p divides ord(M).                                      (1)

Indeed alpha^ord(M) lies in the kernel and must fix that periodic class.

## 2. Canonical-only rank certificates

Suppose phi encodes the canonical Snaperz cycle injectively as conjugacy
classes in F_d and phi(A_n x)=alpha(phi(x)). Equation (1) holds with
p=p_n. It is enough to require a decoder that identifies R_n uniquely:
if two phases have the same encoding, applying a suitable power takes
one phase to the root and the other to a distinct phase, contradicting
that decoder. No tail sweep or foreign Catalan state is needed.

For any prime power q^e dividing p with q!=3, some eigenvalue of M over
an algebraic closure must have order divisible by q^e. If its irreducible
polynomial has degree k, it belongs to F_(3^k), so

    ord_(q^e)(3) divides k,     d >= ord_(q^e)(3).            (2)

The characteristic-three part comes from Jordan blocks: if 3^a divides
p and a>0, some block has size at least 3^(a-1)+1. These are necessary
matrix-order conditions, not sufficient free-group realizability tests.

One can combine the requirements exactly at the matrix level. Let
m_i=ord_(q_i^e_i)(3) for the non-3 prime-power factors of p. Partition
these requirements among irreducible blocks. A block assigned a subset B
needs degree at least lcm(m_i: i in B); that degree is attainable using
an eigenvalue of order product(q_i^e_i: i in B). For a=0, the least
matrix dimension is

    min over partitions sum over B of lcm(m_i: i in B).      (3)

For a>0, multiply the cost of one block by h=3^(a-1)+1, or add a
separate eigenvalue-one block of dimension h, and minimize. Every matrix
gives such an assignment: each maximal prime-power requirement occurs
in at least one irreducible block, and the largest required unipotent
order occurs in one block. Conversely the block constructions realize
each candidate cost. Thus the minimum is exact for matrices over F_3.
It is only a lower bound for free-group encodings.

The [bounded arithmetic implementation](free_word_period.py) computes
(3) by subset dynamic programming. Trial division, modular powering,
subset lcms and partition candidates are charged, with an explicit cap.
There are at most twelve non-3 prime factors in this implementation.
The work counters are arithmetic operations, not bit-operation bounds;
this is a verifier for supplied finite periods, not a period counter.

For example, p_50=439822=2*219911 and

    ord_219911(3)=109955.

The factor 2 fits in the same irreducible block. Therefore d>=109955.
For p_69=1125011=353*3187 the orders are 352 and 118. Separate blocks
cost 470, whereas a single block costs lcm(352,118)=20768, so d>=470.
The audit checks these inputs against independent literal canonical
counts; the certificate construction does not discover p_50 or p_69.

## 3. Actual words cost at most one additional generator in the proof

An encoding by actual reduced words in F_d need not be injective after
taking conjugacy classes. Add a fresh generator t, extend every
automorphism to fix t, and encode w by [w t] in F_(d+1).

This is injective: in the free product F_d*<t>, the cyclically reduced
normal form of w t, for w!=1, has two syllables. Conjugate cyclically
reduced forms of length two differ by a cyclic permutation of syllables;
only the original ordering has its first syllable in F_d and second
syllable t. The case w=1 has length one and cannot be conjugate to any
of those length-two forms. Hence [w t]=[v t] implies w=v.

The map is equivariant because t is fixed. Any conjugacy rank lower
bound b therefore gives the actual-word bound d>=b-1. This is deliberately
one-sided; it does not assert that the extra generator is necessary.

For an ordered k-tuple of words, all updated by the same automorphism,
use k distinct fixed markers and encode it as
[w_1 t_1 ... w_k t_k]. This cyclically reduced word contains t_k exactly
once, so equality up to cyclic rotation aligns that marker and recovers
every w_i. The same argument bounds d+k. Thus adding polynomially many
word registers does not escape the uniform exponential rank bound below.

## 4. A uniform exponential bound for shared full/tail models

Let N=C_n and suppose <A_n,P_n> contains Alt(N), as supplied for every
sufficiently large n by the [two-sweep group theorem](sweep-tail-group.md).
Assume a nonconstant map phi from all Catalan states into conjugacy
classes of F_d intertwines A_n,P_n with two fixed outer automorphisms.

Equality of encoded classes is a group-invariant equivalence relation.
Two-transitivity makes phi injective, and the permutation image K on its
finite image contains Alt(N). Section 1 implies that K is a quotient of
a subgroup of GL_d(F_3). Consequently

    N!/2 <= |K| <= |GL_d(F_3)| < 3^(d^2).                    (4)

For N>=5, N!/2=product(j: 3<=j<=N)>3^(N-2), and therefore

    d >= floor(sqrt(N-2))+1.                                (5)

For actual words the bound is floor(sqrt(N-2)). Since
C_n=Theta(4^n/n^(3/2)), both are exp(Omega(n)). Factorials and state
orbits need not be enumerated to report (5); the implementation uses
integer square root and the existing alternating-containment certificate.
An inconclusive finite group certificate reports no bound at that width.

This covers all fixed free-group automorphisms, not only letter
permutations, positive substitutions, finite-order automorphisms, or
finite generated groups. It bounds rank, so arbitrary compression of
each group element does not evade it. A succinct description of
automorphisms on an exponentially large implicit alphabet is still
outside a lower bound on explicit computational cost.

## 5. What this changes, and what remains open

The closest earlier result is the
[implicit algebraic matrix obstruction](algebraic-matrix-core-obstruction.md).
Its regular-action hypothesis does not include discrete free-group
conjugacy actions. The new ingredient here is the mod-three aperiodicity
theorem. In addition, the single-automorphism argument gives a
canonical-only test; it does not infer canonical hardness from a large
foreign-state permutation group.

The [rational-readout obstruction](rational-readout-obstruction.md) also
uses large prime divisors of known periods, but assumes a linear latent
update and rational decoding. Free-group substitutions allow nonlinear
word manipulation and arbitrary decoders; homology need not identify
encoded states. The hypotheses and the mechanism differ.

There is an escape if the latent state is allowed to keep growing.
The automorphism a->a b, b->b sends a to a b^t after t steps. Its
homology modulo three has order three, yet decoding t modulo an
arbitrarily supplied q gives a q-periodic output. This is not an exact
finite equivariant encoding of a q-cycle, and it does not construct the
unknown Snaperz period. Context-dependent substitutions and parameterized
return identities likewise are not ruled out by the theorems above.

## 6. Verification and construction cost

The [audit](free_word_period_audit.py) and
[saved result](results/free-word-period-obstruction.json) contain:

- Exhaustive enumeration of GL_d(F_3) for d=1,2,3: 11,282 invertible
  matrices and 113,949 matrix products. Their literal orders give 400
  independent comparisons with the minimum-dimension certificates.
- Marker injectivity on all 161 reduced rank-two words of length at
  most four, and on all 289 pairs of words of length at most two;
  substitution checks verify the equivariance of both constructions.
- Explicit order-q automorphisms on q-1 generators for 2<=q<=11,
  with 1,550 whole-word return checks. Matrix feasibility is not
  promoted to a free-group construction at the smaller claimed rank.
- Shared basis models for 622 Catalan states at widths 3--7, including
  inner conjugations, with 1,244 generator checks and 6,286 gate calls
  to build their supplied permutation tables. A five-cycle control has
  infinite order on actual words but finite order on encoded conjugacy
  classes; the proof admits that case.
- Independent canonical counts at widths 3,4,16,35,50,69: a total of
  1,766,971 literal sweeps and 104,915,518 local gate calls. These are
  validation costs, not an accelerated counting algorithm.

| Width | Independently counted p_n | Necessary conjugacy rank |
| --- | --- | --- |
| 3 | 5 | 4 |
| 4 | 6 | 2 |
| 16 | 466 | 232 |
| 35 | 201661 | 16805 |
| 50 | 439822 | 109955 |
| 69 | 1125011 | 470 |

The supplied-period certificates at widths 50 and 69 use respectively
400 and 225 charged arithmetic operations, excluding the literal
validation counts above. These unit arithmetic counts do not pay for
bit complexity or finding the input period. The saved result hashes all seven code/proof
dependencies. Seven unit tests cover caps, arithmetic, group-certificate
scope, and the independent matrix and word controls.

Close the bounded fixed-automorphism attempt here. The result does not
justify a further alphabet-size or matrix-order optimization project.
The constructive target remains an exact return transformation whose
parameters and construction are controlled without simulating the
expensive width-42 waiting orbit.
