# Exact power tables stay large after erodibility and section filtering

**Theorem.** Let r>=1, 5r+917<=k<=8r+936, and n>=4r+468+k.
Restrict the relation `[z=A_n^k(x)]` to input AND output states satisfying
erodibility, chi=eta=0, and membership in I_16. In the aligned binary
Dyck encoding, its separated linear rank at the cut after 8r+936
positions is at least **2^r over every field**. The same witnesses meet
every smaller known section filter I_2, I_3, I_4, and I_8.

Consequently, at every n>=1394, taking r=floor((n-1385)/9) and
k=5r+917 gives an exponential rank bound. Combining these filters does
not make universal exact matrix-product sweep-power tables small. This
closes a promise gap in the [erodible power theorem](erodible-power-rank.md).
It does not extend the separate static-triple filter obstruction, prove
a scalar counting lower bound, or exclude canonical-only algorithms,
nonlinear representations, other variable orders, or other encodings.
The tested powers are linear in n and are easy to evaluate literally.

The mechanism generalizes: any fixed finite collection of return
sections defined by a large head followed by zeros can be imposed along
with erodibility. It changes constants, not the exponential rank bound.
The maximum section width must be fixed independently of n.

The [relaxed-filter trade-off](relaxed-power-filter-tradeoff.md) extends
this family to sound false-positive relations. Over the reals, a spatial
dimension D and average survivor count B satisfy D B>=2^r; over every
field D(2B-1)>=2^r. Balanced hashes attain the real bound. Randomized
filters obey the corresponding expectation bound, so materializing a
universal linear filter and listing all surviving outputs cannot both
take subexponential work. Symbolic aggregation and early-stopping
verification are separate interfaces and are not ruled out.

## 1. A section certificate that survives arbitrary balanced extensions

Write G for erasure, I=A^-1, and B(x)=I(x||1). The established identities
are G(B(x))=x and G(I(x))=x when x ends in zero. Balanced-prefix coupling
says that G^t(u), while nonempty, is a balanced prefix of A^t(u||v) for
every Catalan continuation v.

Suppose G^h(y)=s and s itself starts with a head at least R+1 followed
by R zeros. Then every Catalan extension y||v belongs to I_R: at time h
its first |s| cells are exactly s, so it is in that section. This proves
membership without assuming append-one closure of I_R. The later
[prefix recognizer](section-prefix-recognizer.md) proves that closure
for I_16 on inputs of width at least seventeen, but this argument and
its general fixed-R extension do not require it.

Choose the fixed seed

    s = R_17 || 1 || 1 = (17,0^16,1,1).

It is erodible by root erodibility and append-one closure, has both
root colors zero, ends in `11`, and starts in every section listed in
the theorem. Direct exact erasure gives the word

    w_s = 0 11 0^12 1 0^435 1^16.                         (1)

It has length 467, nineteen deletions, and

    max_(0<=j<=467) (j - 2*number_of_ones(w_s[:j])) = 445. (2)

These are finite certificates checked with the physical gates. The
all-width part below uses only these constants and reverse-erasure
identities; it does not extrapolate a finite-width rank experiment.

## 2. Reverse erasure encodes independent choices above that seed

First set s'=B^448(s). Four consecutive B steps preserve a terminal
`11`, so s' still ends in `11`. Its first 448 erasure steps delete once
each and lead back to s.

For a state ending in `11`, the established gadgets

    T_0(x)=B^4(x),       T_1(x)=B^3 I B(x)

both add four cells and retain that ending. Their G words until they
reach x are respectively `1111` and `11101`. The idle inverse step in
T_1 is valid because B(x) ends in zero. Apply r chosen gadgets to s'
and then apply I B. Call the result y_sigma. It has width

    m=4r+468,

and its complete deletion word is

    01 [r blocks, each 1111 or 11101] 1^448 w_s.           (3)

The blocks appear in reverse construction order. They are prefix-free,
so the 2^r resulting states are distinct. Every state is erodible and
has chi=eta=0, by inverse-sweep and append-one invariance of those
properties. Its full erasure time is

    H(y_sigma)=4r+917+weight(sigma) <= 5r+917.

More importantly, it reaches the original section seed s at the known
time

    h_sigma=4r+450+weight(sigma).                          (4)

Thus every balanced extension of y_sigma belongs to all the required
section suspensions, by the coupling argument of section 1.

## 3. The binary cascade retains a common output prefix

Recall the [four-state binary sweep](binary-sweep-transducer.md).
After a prefix W(u) followed by a run of a ones, a deletion layer adds
one to that run and ends in state R. An idle layer with a>=2 removes
one and ends in S. The initial idle at a=0 is exceptional: it emits
W(G(u)) and ends in N. The next deletion supplies a=1 and state R.

In (3), each coding block raises a by at least three. After the extra
448 deletions, the run entering the seed part has length at least
1+3r+448. Equation (2) shows it never falls below

    1+3r+448-445 >= 7

during that part. Consequently no later idle exhausts the run. Once
erasure is complete, additional empty layers reduce its length by one.
For H(y_sigma)<=k<=2m it finishes with positive length 2m-k+1.

Therefore feeding W(y_sigma) through k layers leaves

    emitted word 1^(2m-k+1),
    configuration (N,R,q_3,...,q_k), each q_i in {S,R}.    (5)

Complete every input with the SAME root suffix and optional padding:

    x_sigma = y_sigma || R_k || 1^p,   p=n-m-k>=0.

Appending a root preserves the erasure core, as proved in the preceding
erodible rank theorem. The input therefore meets every promise. In
particular its section membership follows from (4), with no search.
Every output A^k(x_sigma) meets those promises by A-invariance.

The first k binary ones of W(R_k) add k-1 emitted ones to (5), producing
the common length-2m output prefix. Hence

    W(A^k(x_sigma)) = 1^(2m) V_sigma.                     (6)

The residuals V_sigma are distinct because A^k is a permutation.

## 4. Identity submatrix and repeated squaring

At the aligned cut after 2m binary positions, use rows
`(W(y_sigma),1^(2m))` and columns
`(1^k 0^k (10)^p,V_tau)`. Every cross input is exactly x_sigma and
every cross output is exactly A^k(x_tau). Even off-diagonal pairs
therefore satisfy the combined promise. The resulting matrix is the
2^r-by-2^r identity, proving the rank bound over every field, including
representations with cancellation and position-dependent factors.

For a dyadic consequence, let n>=2048 and choose the largest power of
two k<=n/2, then r=floor((k-917)/5). We have r>=1,

    5r+917<=k<=5r+921<=8r+936,
    m+k<= (9k-1328)/5 <= n,
    r>n/20-184.4.

The rank is therefore at least 2^(n/20-185). Universal exact power
tables on the combined promise can require exponential size already
after O(log n) squarings. No lower bound on the canonical period is used.

## 5. Any fixed finite collection of these section filters

For a fixed maximum section width R>=3, take s=R_(R+1)||11. This is
erodible, has the two root colors, ends in `11`, and starts in every
section with at most R following zeros. Let H be its finite erasure
time and b=4*ceil(H/4). Replace 448 by b. The seed part can consume at
most H boundary ones, so the same cascade argument works. Here

    m=4r+R+b+4,       H(y_sigma)<=5r+b+H+2.

The interval from this last upper bound to 2m is nonempty. Root
completion and the same identity matrix give rank exp(Omega_R(n)) at
linear powers for all sufficiently large n. The constants may grow
with R; this says nothing uniform about R growing with n.

## Verification and consequence

[filtered_power_rank.py](filtered_power_rank.py) checks the finite seed
word, reverse-erasure ancestry, physical arrival in the section at the
certified time, full powered outputs, and identity submatrices. The
[saved audit](results/filtered-power-rank.json) covers every signature
through r=5, padding and maximum-power controls, and individual r=64,
r=128, and dyadic k=1024 witnesses. The latter controls are individual
certificates, not enumeration of their exponentially large families.

All 79 witnesses and 1448 cross-pairs pass. The ledger records 9,919,352
constructor inverse gates, 10,464,926 prefix-erasure gates, and
109,597,078 physical power gates; the independent fixed seed certificate
costs another 6906 gates. Binary-cascade processing and string comparisons
are additional verification work. Section checkpoint checks share the
physical replay. Completed inputs are not erased in the audit: their
erodibility follows from the root-append lemma.

The tests additionally compare the existing section-normalization
oracle on both input and output, replay a full power with tuple gates,
check balanced-prefix coupling with a shielded continuation, and check
the all-width and dyadic parameter inequalities.

```sh
python filtered_power_rank.py results/filtered-power-rank.json
python -m unittest test_filtered_power_rank test_erodible_power_rank test_erodible_power_obstruction test_binary_power_rank
```

The remaining filter target is still a cheap, sound outer approximation
whose surviving set admits efficient counting or branching. This result
excludes expecting erodibility plus finitely many fixed section tests
alone to rescue these particular exact spatial power tables. It does
not show that filtering is useless for scalar counts, or prove that an
exponential number of these witnesses are noncanonical false positives.
