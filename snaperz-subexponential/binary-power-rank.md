# Exponential spatial rank of the powered sweep relation

**Theorem.** Fix k>=1 and n>=8k+2. Let

    K_(n,k)(x,y) = 1 if y=A_n^k(x), and 0 otherwise,

where both x and y are promised Catalan states, encoded as binary Dyck
words of length 2n. At the spatial cut after 11k+1 binary positions, any
exact separated linear representation of K has dimension at least

    binomial(k,floor(k/2)) >= 2^k/(k+1).

This holds over every field. In particular, every exact matrix-product
operator or weighted finite automaton reading the aligned input/output
bits in their natural order needs at least this bond/state dimension at
that cut. Matrices may depend arbitrarily on n, k, and position. Their
behavior outside the promised Catalan input/output pairs is unrestricted.

The result strengthens the deterministic
[binary-transducer compilation bound](binary-sweep-transducer.md).
Linear combinations of hidden states and cancellation do not avoid this
spatial rank obstruction. It is an endpoint-relation bound, not a bound
on the canonical scalar count, and does not assume exponential periods.

The [event-map extension](first-deletion-obstruction.md) embeds these
same identity submatrices in a first-deletion endpoint relation. Even
with the first-event time supplied, universal spatial linear endpoint
compilation has exponential rank. Erodible-only and canonical-only
interfaces remain outside that extension.

The later [erodible fixed-power extension](erodible-power-rank.md) proves
rank at least 2^r for 5r+9<=k<=8r+16 and n>=4r+8+k, even with both
input and output erodible and chi=eta=0. Its root-suffix construction
does not use the earlier guard and does not settle the erodible
first-deletion endpoint relation.

## 1. Linear factorization at a spatial cut

Write each aligned binary pair as a prefix pair a followed by a suffix
pair b. A dimension-D separated representation means

    K(a b) = sum_(j=1)^D L_j(a) R_j(b)

on all valid pairs. The functions L_j and R_j can be arbitrary; no local
feature restriction is needed for the bound. Every submatrix formed by
valid row/column splices has rank at most D.

A matrix-product operator

    left * M_1[x_1,y_1] * ... * M_(2n)[x_(2n),y_(2n)] * right

has such a factorization at every bond. The same applies to weighted
automata, including nondeterministic linear sums over paths. An identity
submatrix of size B therefore forces D>=B over any field.

## 2. Align the input and output cuts

Use the constructive notation from the preceding theorem. For every
sigma in {S,R}^k, there is a valid prefix U_sigma of length 11k+1 and
height h=3k+1. The k-machine cascade emits O_sigma of length 10k+1 and
ends in configuration sigma.

Append the common input suffix

    v = 1^k 0^(4k+1) 10.

The initial ones are copied by every S/R state without changing it. The
zeros reset the cascade to N^k and produce a response Z'_sigma of length
5k+1. These responses are pairwise distinct, by the same injectivity
argument as before. The final `10` is fixed by every sweep. Hence

    F^k(U_sigma v) = O_sigma 1^k Z'_sigma 10.

Both sides are Dyck words of width 8k+2. The cut is now synchronous:

    row input  = U_sigma,          row output = O_sigma 1^k,
    col input  = v,                col output = Z'_tau 10.

The row input and output have the same length 11k+1, and so do the two
column words. At a splice (sigma,tau), the input is independent of tau;
the proposed output is correct exactly when Z'_tau=Z'_sigma, hence exactly
when tau=sigma.

If outputs outside the Catalan domain were allowed as tests, all 2^k
signatures would already give an identity submatrix. To retain the promise
that **every cross-spliced output is Catalan**, restrict the signatures
to a common weight.

## 3. Every off-diagonal test also respects the promise

Let s=floor(k/2) and take signatures with exactly s entries S. There are
`B=binomial(k,s)` of them.

The single-machine conserved pending-one count is

    mass(N)=mass(R)=0,       mass(T)=mass(S)=1.

On each transition,

    output ones - input ones = mass(before) - mass(after).

Every U_sigma contains 7k+1 ones. Thus O_sigma contains 7k+1-s ones;
after the copied `1^k`, every row output has the same height

    H = 5k+1-2s.

The zero response Z'_tau contains s ones and has length 5k+1, so it
returns that height to zero. More importantly, it stays nonnegative from
height H: this is true in its own genuine diagonal output, and all row
outputs end at precisely the same height. Every row output is itself
nonnegative, as a prefix of a genuine Catalan image. Therefore every
cross-spliced output `O_sigma 1^k Z'_tau 10` is a valid Dyck word.

All row inputs share the same height h and the same valid completion v,
so their inputs are also valid. The full B-by-B submatrix lies inside
the promised domain and is the identity. Its rank is B over any field.
Finally, the largest binomial coefficient is at least the average of
the k+1 coefficients whose sum is 2^k, giving `B>=2^k/(k+1)`.

For n>8k+2, replace the final input `10` by `(10)^(n-(8k+2)+1)` and its
output by the k-fold sweep of that common Dyck word. The cascade is N^k
before this balanced tail, so the same common tail transformation applies
to every row and column. The cut and identity submatrix are unchanged.

## 4. What this excludes

At k=Theta(n) in the stated range, the exact spatial rank is exponential
in n. A repeated-squaring algorithm that stores every powered relation as
an exact matrix-product operator encounters such a bond already after
O(log n) squarings: choose the largest power of two k<=(n-2)/8, which is
greater than (n-2)/16. Its bond dimension is at least 2^k/(k+1).

Thus low bond dimension cannot furnish a universal exact power operator
in these binary coordinates, even with position-dependent matrices,
unrestricted scalar precision, signed weights, and arbitrary behavior
outside valid Catalan pairs. This conclusion does not depend on the
particular four-state implementation being used by the candidate model.

The bound concerns the full relation in the natural spatial order. It
does not rule out an implicit nonlinear circuit, a different encoding or
variable order, approximate discovery models, a representation only for
the root orbit, or an aggregate that gives the pulse count without
reconstructing the powered relation. Literal evaluation at k=O(n) is
polynomial; an exponential linear representation is not a time lower
bound for arbitrary evaluators. The original counting objective remains
open.

## 5. Verification

The [implementation](binary_power_rank.py) constructs the full central
binomial witness sets through k=10. Each diagonal image is compared with
literal physical sweeps. Every cross splice is checked for Dyck validity,
and the complete Boolean submatrix is checked to be the identity. Padded
instances at k=3,5,7 verify the larger-width construction. Individual
k=64 and k=128 samples exercise the polynomial witness constructor.

The negative control deliberately mixes all-R and all-S signatures: the
cross outputs fail the Catalan promise. This catches the tempting but
invalid claim of a 2^k rank bound using all signatures on the two-sided
promised domain. The correct stated bound is the central binomial size.

```sh
python binary_power_rank.py results/binary-power-rank.json
python -m unittest test_binary_power_rank
```

The rank certificate is a symbolically constructed identity submatrix;
neither floating-point singular values nor a finite growth fit is used.
