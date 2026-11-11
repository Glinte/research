# A delayed wave collision and no finite height-three survival horizon

For every k>=2, put N=3k+2 and consider the normalized ring height word

    H_k = (322)^(k-1) 32110.

It differs in just one height coordinate from the known silent wave
at its phase with leading occupancy four. There is an exact first exit:

    J^(6k-1) H_k = (121)^(k-2) 12343210,
    max(J^t H_k) <= 3 for 0 <= t < 6k-1.                 (1)

The displayed endpoint has maximum four. Thus its first height-three
exit is exactly **6k-1=2N-5**, not just an occurrence at that time.
The final two heights stay (1,0) throughout this interval, so the
corresponding occupancy state has terminal coordinate zero throughout.

This supplies an exact transformation at growing width, including the
endpoint, elapsed clock and zero terminal-one parity. An arbitrary phase
within the interval can be queried without traversing it. It also proves
that **no fixed finite simulation horizon decides persistent height at
most three** by accepting all inputs which have not yet exited. This
contrasts with the proved eighteen-step height-two recognizer.

The result is a structural detour. These inputs are not canonical, the
endpoint has left the promised height class, and (1) is not an iterable
period formula. No subexponential canonical counter follows.

Implementation and finite certificate:
[height_three_collision.py](height_three_collision.py).

## 1. Exact transport through an arbitrarily long word

Use the previously established unnormalized inverse-ring height rule

    J(a,b,c) = b,  if a=b+1;
               a,  if a!=b+1 and b=c+1;
               b+1, otherwise.

Every downward adjacent slope is at most one. An occupancy word is
x_i=1+h_i-h_(i-1), with cyclic indices. The fixed final zero in this
construction keeps the height normalized; the all-one correction is
never needed.

Write U=211, V=322 and W=32110. There are two local identities:

    J^6(U^j V^r W) = U^(j+1) V^(r-1) W,
        j>=0, r>=1;                                    (2)

    J^5(U^ell W) = (121)^(ell-1) 12343210,
        ell>=1.                                        (3)

Every intermediate height in (2) is at most three. In (3) the same
holds through time four; the time-five endpoint has height four.
Both identities preserve the last two heights (1,0) at every time,
not just at the endpoints.

Starting with H_k=V^(k-1)W, apply (2) k-1 times and then (3).
The elapsed time is 6(k-1)+5. The intermediate bounds prove that this
is the first exit, giving (1). The condition k>=2 is essential: the
collision identity requires at least one U block.

## 2. A finite local proof, rather than extrapolated examples

The two identities are computer-assisted, with a fixed exhaustive
certificate. A radius-one update repeated d times at one coordinate
depends only on its length-(2d+1) source window. This remains true on
short rings: read the window in the infinite periodic repetition.

For (2), pair each source coordinate with its proposed target coordinate.
All paired circular words have the form

    (U,U)^j (V,U) (V,V)^(r-1) (W,W).

A fourteen-vertex labelled graph spells these blocks, with arbitrary
repetitions of (U,U) and (V,V), and a return from W to the beginning.
Its language includes cyclic concatenations with different j,r in
successive segments; this overapproximation is safe. Every source and
target in (2) is admitted. Exhaustively checking all 198 paths of length
thirteen verifies the six-step centre identity, legal intermediate
slopes, and the height-three bound at each step. Tagged centres in the
last two W positions also verify their constant values throughout.

For (3), the paired blocks are

    (U,121)^(ell-1) (UW,12343210).

The analogous eleven-vertex graph has 51 paths of length eleven.
Each verifies the five-step identity, the height-three bound through
time four, the height-four bound at time five, and the quiet final
two positions. The target word itself supplies a height-four witness.

These finite local windows exhaust every coordinate at every width.
The proof does not assume that a finite set of full-ring experiments
captures an unobserved collision. `build_certificate()` constructs and
checks both graphs and every indicated cone from their explicit words.

## 3. Arithmetic phase and endpoint queries

At each completed transport lap,

    J^(6q) H_k = U^q V^(k-1-q) W,   0<=q<=k-1.         (4)

For a requested t<6k-1, put q=min(floor(t/6),k-1). Formula (4) leaves
at most five local updates. A coordinate query reads at most eleven
heights from a constant-piece repeated word and evaluates that finite
cone. At the exit use (1) directly. Occupancies follow from two adjacent
height queries. There is no loop over q, k, or the elapsed time.

The descriptor and first-exit clock use O(log k) bits. A supplied
coordinate can be read with polynomial bit work in log k and its index
length. Explicit materialization costs O(N) coordinate work, with
integer indexing costs added. The implementation counts local cone
updates separately from source sweeps, of which it performs none.
All terminal-one counts through the excursion are zero, including
either choice of endpoint convention.

Because the terminal occupancy stays zero, the ring inverse step
equals the ordinary Catalan inverse sweep on every displayed state.
Thus (1) also supplies an ordinary forward excursion of the same
duration from its endpoint back to H_k. It does not establish canonical
membership. Indeed H_k has leading occupancy (4,0,1), so the existing
invariant chi is one, whereas the canonical root has chi zero.

## 4. Consequence for height-language construction

For any fixed horizon T, choose k>=2 with 6k-1>T. The input H_k
passes every height-three check through time T and eventually fails.
Therefore there is no width-independent finite survival horizon.

In particular, repeatedly taking exact preimages of the legal
height-three language cannot reach an exact fixed language after
finitely many rounds, even if only periodic spatial words matter.
If it did, survival through that many rounds would imply survival
forever, contradicting (1). This is a limitation of that finite-depth
closure method, not of all symbolic recognizers, arithmetic methods,
or bounded-height counting algorithms.

The height-two proof's successful graph stabilization must therefore
not be pursued at height three by merely increasing its depth or
graph cap. The useful object retained here is the exact moving-boundary
transformation (2). Extending it past (3) would require a new identity
for its changed boundary and height-four endpoint; neither is supplied
by the present theorem.

The [subsequent closed-cycle construction](height-four-wave-cycle.md)
does supply those further identities. It gives primitive period 18k-9,
height at most four, and arbitrary-time arithmetic phase queries for
this entire family. The first-exit theorem and finite-horizon obstruction
above remain valid: those cycles leave height three before returning.
