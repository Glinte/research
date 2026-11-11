# Two sweep operators already force Catalan linear dimension

**Result.** Let A_n be the ordinary sweep, and let P_n omit its first
gate:

    P_n(a,z) = (a,A_(n-1)(z)).

P here is the **tail sweep**, not the sweep stopped at the old rightmost
occupied coordinate. Write H_n=<A_n,P_n> on the Catalan set C_n, whose
size is c_n. Then:

1. H_n is transitive and primitive for every n>=2.
2. H_n contains Alt(C_n) for every prime n>=5, and for every sufficiently
   large n, including composite n.
3. Consequently, a nonconstant shared exact linear encoding of A_n and
   P_n requires D>=c_n-1 over **every field** at those widths. Shared
   affine encodings require D>=c_n-2. In particular, no such family has
   exp(o(n)) dimension. A root or terminal-bit decoder forces the required
   nonconstancy, even when the features and decoder are arbitrary functions.

This strengthens the [individual-gate result](gate-group-obstruction.md)
by requiring just two whole operators that already occur in the arithmetic
return family. No growth assumption about p_n or ETH is involved. The
linear bound is sharp as a representation bound: the quotient of K^(C_n)
by its constant vector has dimension c_n-1 and distinct images of the
basis vectors, with linear updates for every permutation.

The contract still supports arbitrary words in **both** A and P on all
of C_n. It is stronger than supporting the one prescribed sweep A, one
particular parameterized return map, or only its canonical computation.
This is neither a time lower bound for p_n nor a prohibition on nonlinear
or schedule-dependent transformations. In particular, the theorem is
not asserted for the pair consisting of A and the leading-one return F.

## 1. First-gate fibres give joint transitivity

Use right-to-left function composition. With the local gates g_i,

    A_n = P_n g_0,       H_n = <g_0,P_n>.

For x=(a,b,z) in C_n define

    pi_n(x) = (a+b-1,z) in C_(n-1).

Every first entry a is positive. At fixed pair mass s=a+b, g_0 cycles
through all a=1,...,s. Thus the fibres of pi are exactly the g_0-orbits.
The prefix inequalities show that pi maps onto C_(n-1), and that every
lift (a,u+1-a,z), 1<=a<=u+1, of y=(u,z) is Catalan.

Let f be any common invariant of g_0 and P_n, for example a joint orbit
label. It factors as f=h pi. Two sections of pi are

    C(u,z) = (1,u,z),       D(u,z) = (u+1,0,z).

They satisfy

    P_n C(y) = C(A_(n-1)y),
    P_n D(y) = D(P_(n-1)y).

The second identity follows because the first gate on the tail (0,z)
is inactive. Hence h is invariant under both lower operators. Induction
from the singleton C_1 makes h, and therefore f, constant. This proves
joint transitivity. Define A_1=P_1 as the identity for the base case.

As a consequence, any common autonomous factor retaining the unique root
marker is injective. A group word taking one state to R_n takes a distinct
state elsewhere; inverses can be replaced by positive powers on this finite
domain. Equal feature values would contradict the root readout.

## 2. There are no nontrivial blocks, at any width

Let B be a block containing R_n=(n,0,...,0). P_n fixes R_n, so P_n B=B.
If g_0 B=B too, transitivity implies B=C_n. Otherwise let k>1 be the
length of the g_0-orbit of B. Since g_0^n R_n=R_n, k divides n.

Suppose k<n. The state

    g_0^k R_n = (n-k,k,0,...,0)

belongs to B. Apply P_n another k-1 times. The embedded root R_k expands
to k ones in exactly k-1 sweeps, while its trailing zeros stay inert.
Since P_n preserves B, it follows that

    y = (n-k,1^k,0^(n-k-1)) in B.

Its first-gate cycle has length n-k+1. Thus g_0^(n-k+1) fixes y and
preserves its block B, so k divides n-k+1. Together with k dividing n
this gives k dividing 1, a contradiction.

We must therefore have k=n. The first-gate cycle of every point of B
has length divisible by n. All such cycles have length at most n; the
unique n-cycle is

    Z_n = {(a,n-a,0,...,0): 1<=a<=n}.

Hence B is contained in Z_n. Its n disjoint g_0-translates are also in
this n-point set, forcing |B|=1. Every block is trivial, as required.

## 3. A small-support power forces the alternating group

For prime n>=5, the previously established first-gate isolation gives
a single n-cycle in H_n. Primitivity and Jordan's prime-cycle theorem
then imply Alt(C_n)<=H_n. We use the classical theorem stated as
[Jones, Theorem 1.1](https://arxiv.org/pdf/1209.5169).

For general n, choose a prime p with n/2<p<=n and put k=n-p. Define

    L = lcm({1,...,n} minus {p}),
    e = L * (L^(-1) mod p).

There are no other multiples of p in the lcm. Thus g_0^e acts as g_0
on the pair-mass-p fibres and fixes all other states. Its support is
nonempty, as witnessed by the explicitly admissible state

    (p,0,1^k,0^(p-2)).

This has length n, mass n, and first pair mass p. Each fibre contributes
p moved states. There are at most as many fibres as weak compositions
of k into n-2 slots. For n>=3 this yields

    0 < support(g_0^e) <= U(n,p) = p*binom(n+k-3,k).       (1)

Only this upper bound is needed; it avoids enumerating valid suffixes.
The exponent has O(n log n) bits by the bound L<=n! and can be constructed
with elementary integer arithmetic. It is a power of g_0=P_n^(-1)A_n,
not a supplied fast power of A_n alone.

We use the classical minimum-degree consequence that a primitive group
of degree N not containing Alt(N) cannot have a nonidentity permutation
moving at most (sqrt(N)-1)/2 points (for N>=5). For a primary exposition,
[Babai, *Primitive coherent configurations and the order of uniprimitive
permutation groups*, Corollary 9.6](https://people.cs.uchicago.edu/~laci/papers/uni-update.pdf)
gives the stronger sqrt(N)/2 bound in the primitive but not doubly
transitive case; Theorem 9.3 there gives the classical N/4-1 bound in
the doubly transitive case. These imply the stated sufficient criterion.

In particular, the wholly arithmetic certificate

    (2*U(n,p)+1)^2 <= c_n                                (2)

proves Alt(C_n)<=H_n at a specified width. Failure of this sufficient
test is inconclusive, not evidence of a smaller group.

To obtain an asymptotic theorem, let p be the largest prime at most n.
The prime number theorem implies p=n-o(n), hence k=o(n). The elementary
binomial bound gives

    log U <= log n + k*log(e*(n+k)/k) = o(n),

with k=0 handled separately. Meanwhile

    log sqrt(c_n) = n*log(2)-O(log n).

Consequently (2) holds for every sufficiently large n. This is an
all-width eventual theorem; it is not an extrapolation from the finite
audit, and it does not borrow the individual-gate prime-tail restriction.
The operators A_n and P_n need not preserve that restricted tail domain.

## 4. Linear dimension follows over any field

Suppose phi:C_n->K^D is nonconstant and two fixed linear maps implement
A_n and P_n exactly on every state. On V=span(phi(C_n)) these maps are
invertible, since they permute the feature images. Therefore each even
permutation of C_n is represented linearly whenever Alt(C_n)<=H_n.

The elementary [point-encoding lemma](gate-group-obstruction.md) applies:
for N>=5, a nonconstant assignment of N vectors on which every even
permutation is implemented linearly has span dimension at least N-1.
Briefly, the kernel of e_x->phi(x) is Alt(N)-invariant. Two 3-cycle
differences turn any nonconstant kernel vector into a nonzero scalar
multiple of e_i-e_j. Ordered-pair transitivity would then place every
pair difference in the kernel, making phi constant. Hence the kernel
is contained in the one-dimensional constant subspace. The argument
also works when the field characteristic divides N.

Thus D>=c_n-1. Homogenizing affine updates gives D+1>=c_n-1. Over
characteristic zero, centering the finite affine orbit strengthens the
affine bound to c_n-1, as in the earlier result.

## 5. Research consequence and limits

This closes small **shared linear** models even for the full/tail
operator pair, a weaker requirement than modeling every gate separately.
The parity or endpoint decoder cannot rescue the dimension by being
nonlinear. A model of a particular scheduled nonlinear composition has
no obligation to expose P independently and remains outside the theorem.

Do not continue this branch merely to classify the finitely many small
exceptional widths or improve the asymptotic threshold. The constructive
target remains a nonlinear or schedule-specific long-return reduction
that preserves endpoint, elapsed time, and terminal-one parity and has
a charged construction cost. Neither joint transitivity nor the group
bound supplies such a reduction or proves exponential growth of p_n.

## 6. Verification

The [bounded audit](results/sweep-tail-group.json) checks the two section
identities and joint transitivity through width 9, and all root-pair
block closures through width 7, including composite widths. It contains
618 primitivity pair checks and 390 independently replayed divisor
witnesses through width 128. First-gate cycle tables through width 10
check the support power and its upper bound independently of the
primitivity implementation. The audit enumerates 32,662 state records
in total, including repeated/lower-width domains; it performs no
canonical-period traversal.

Arithmetic certificates give D>=c_50-1, approximately 1.98*10^27, at
width 50 and D>=c_69-1, approximately 3.37*10^38, at width 69. These
are dimensions for the specified shared linear model, not pulse counts.
At widths where neither sufficient certificate applies, the program
returns an unknown bound rather than claiming the group is smaller.
The all-width eventual result follows from Section 3, not these samples.

Five new tests and the six existing gate-group tests pass:

    python -m unittest test_sweep_tail_group test_gate_group
    python sweep_tail_group_audit.py > results/sweep-tail-group.json

The audit records hashes of the implementation, tests, proof, and reused
sources. Jordan's theorem, the minimum-degree theorem, and the prime
number theorem are mathematical inputs rather than computational tests.
