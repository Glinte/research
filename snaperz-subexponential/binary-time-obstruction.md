# Binary-time models still need a large explicit state space

**Result.** Let p be a primitive canonical period and q its odd part.
An exact deterministic finite automaton reading elapsed time in binary
and recognizing root returns needs at least q states. An exact linear
matrix-product readout of the return indicator also needs dimension
at least q, over every field. Both statements allow free knowledge of p
and arbitrary model coefficients.

This is different from a one-sweep temporal transfer: the input contains
only O(log t) digits, and the model may use different transitions for
zero and one. It addresses a proposed logarithmic-time query interface
whose explicit model still has to be constructed and stored.

The proof is stronger than an all-time automaton statement. At a single
fixed digit length, even position-dependent transitions need width q at
one cut. All distinguishing queries are at most 7p^2 in binary. It also
works for least-significant-digit-first reading by reversing the words.

For any fixed base b>=2, replace q by the largest divisor of p coprime
to b. A separate characteristic-zero extension covers the **head value
itself** when the odd part is prime, without requiring a linear decoder
of the root marker. At the verified widths 35 and 50 the resulting head
dimension bounds are respectively 201661 and 219911.

These are explicit model-size bounds. They do not prove exponential
canonical periods or rule out arbitrary arithmetic programs, native
remainder operations, nonlinear tests of a linear output, succinct
implicit matrices, or a compiler restricted to one lap. In particular
the query horizon matters: a first-lap table is outside the residue
witness proved here. The original counting problem remains open.

A later [dense-clock history bound](dense-clock-obstruction.md) does apply
to one lap, but to a different format: interval tests on shared rotation
clocks, or affine formulas with shared floor slopes. It uses short support
histories, not root-return residue queries. Arbitrary time-bit diagrams
can conceal exponentially many interval boundaries, so their lower bound
does not follow from that result either.

## 1. A residue identity matrix with short digit strings

Fix a base b and write p=sq, where every prime dividing s divides b and
gcd(q,b)=1. Choose a power B of b with B>=q, and a power M=b^k with
M>=p and s dividing M. Use the q prefix integers

    U_i=B+i,                 0<=i<q.

They all have the same digit length, with a nonzero leading digit. Set

    V_i=s * (-(M/s) U_i modulo q),        0<=V_i<p.           (1)

Encode V_i in exactly k digits, padding inside the number as necessary.
Concatenating prefix i and suffix j represents

    T_(i,j)=M U_i+V_j.

Every such number is divisible by s, and modulo q its quotient by s is

    (M/s)(U_i-U_j) = (M/s)(i-j).

The factor M/s is invertible modulo q. Therefore

    [p divides T_(i,j)] = [i=j].                             (2)

This gives a q-by-q identity submatrix of the root-return function.
One witness is constructed with polynomial bit work without enumerating
the q rows or knowing any orbit states. All whole input words have the
same length and no leading zero, so a convention forbidding leading
zeros does not remove the witness.

In binary, s is a power of two, so the smallest power M>=p is divisible
by s and satisfies M<2p except at the harmless endpoint p=1. Likewise
B<2q. Thus every cross query is below 6pq+p<=7p^2. Its digit length is
O(log p), despite the identity matrix having q rows.

## 2. Deterministic, nondeterministic, and linear consequences

A deterministic digit machine in the same state after two different
prefixes would give the same answer on every common suffix. Equation
(2) distinguishes every pair of prefixes, so q different states are
required at the cut. This also applies to an ordered decision diagram
or a position-dependent read-once branching program over the fixed
input length, counting distinct residual states at that cut.

For a linear readout, let R_i be the row vector obtained after prefix i
and C_j the column vector for suffix j and the final readout. The
identity matrix factors as

    [i=j] = R_i C_j.

Its rank is q over every field, so the intervening dimension is at
least q. Matrices may depend on the digit position, and arbitrary
signed or field-valued weights and cancellations are permitted. The
rank argument does not require a positive path interpretation.

The same identity is a fooling set for exact nondeterministic acceptance,
even with ambiguous accepting paths. Choose one accepting path per
diagonal input. If two paths share their cut state, splice one prefix
with the other suffix to accept an off-diagonal input, a contradiction.

Reversing every witness word transposes the prefix/suffix roles, so the
same lower bound holds for least-significant-digit-first models. This
does not claim a bound for every arbitrary permutation of digit positions.

## 3. A prime odd part also obstructs linear head readouts

The preceding deterministic head conclusion follows just by relabelling
head value n as acceptance: on the canonical orbit only the root has
head n. For linear models this relabelling would be nonlinear, so a
separate argument is needed.

Assume q>1 is prime, b=2, and let

    H(u)=head(A^(s u) R_n),        u modulo q.

It is an integer-valued q-periodic sequence. It is positive everywhere,
and H(0)=n while H(u)<n for 1<=u<q, by primitivity of p=sq. In particular
it is nonconstant. Replace the suffixes in (1) by V_j=sj. The matrix of
head outputs is then

    H((M/s) U_i+j),       0<=i,j<q,                          (3)

which is a row-permuted circulant matrix because M/s is invertible
modulo q.

Its rank is q in characteristic zero. To see this, put
P(Z)=sum_(u=0)^(q-1) H(u) Z^u. At 1 its value is positive. At any
nontrivial qth root of unity zeta, P(zeta) cannot vanish: the prime
cyclotomic polynomial 1+Z+...+Z^(q-1) is irreducible over Q, and a
degree-at-most-q-1 rational polynomial divisible by it has all
coefficients equal. Irreducibility follows by substituting Z+1 and
applying Eisenstein at q. Equal coefficients would contradict
nonconstancy of H. All
circulant eigenvalues are therefore nonzero. The matrix has integer
entries and a nonzero integer determinant, so it has rank q over every
characteristic-zero field, not only over the complex numbers used in
this proof.

Thus a linear binary-time model of the canonical head alone needs
dimension at least q in this case. The same statement holds in inverse
time. Primality is an explicit hypothesis: a composite-period scalar
sequence can be a sum of shorter periodic sequences and have much
smaller circulant rank. No such extrapolation is used here.

## 4. Why the smooth part and horizon cannot be ignored

For p=2^a, a deterministic binary machine with only a+1 states recognizes
root-return times when the required output is merely [p divides t].
Its state records the trailing-zero count, capped at a; a one resets
the count to zero. Initialize at a so that zero and leading zeros are
handled correctly. This gives a positive control with an exponentially
large period and a small digit machine. It does not generate Snaperz
states or discover a canonical period.

Consequently q cannot be replaced by p in the general binary theorem.
Nor can the all-time or 7p^2-horizon hypothesis be replaced by a single
lap: on 0<=t<p, the return indicator is simply [t=0] and has a tiny
decision diagram. A formula using the arithmetic test t mod p=0 is
also outside the explicit finite-state or linear-readout size bound.
Its use still requires obtaining p; the theorem grants that value and
shows a different cost for compiling it into the specified models.

The conclusion for an asymptotic family is conditional only on the
actual period factorization: if q_n is not exp(o(n)), these explicit
digit models cannot be built with exp(o(n)) size. No theorem about the
growth of q_n or p_n is asserted.

## 5. Relation to the single-lap column experiment

A separate exploratory representation stores each physical cell as a
multi-terminal decision diagram of the time digits over **one** lap.
This is outside the residue lower bound. The inverse sweep's local rule
makes checking such candidate columns a plausible alternative to
constructing a whole-state decision diagram, but compact candidates
must exist and be constructed cheaply before that is a counting method.

The bounded oracle experiment constructs exact columns by traversing the
entire orbit and records reduced diagrams in both digit orders. The
larger sampled tables remain approximately orbit-sized, so the data do
not justify building a larger compiler. These measurements must not be
presented as consequences of the different, multiple-lap theorem above.

The [reproducible audit](results/binary-time-obstruction.json) stores these
globally shared internal-node counts for exact occupancy columns:

| Width | Primitive period | Least-significant first | Most-significant first |
| --- | ---: | ---: | ---: |
| 16 | 466 | 1,925 | 1,148 |
| 28 | 7,520 | 37,006 | 10,684 |
| 31 | 115,318 | 546,437 | 153,322 |
| 35 | 201,661 | 1,057,366 | 244,953 |
| 50 | 439,822 | 2,508,068 | 469,328 |

Each build shares nodes across all cells, uses a distinct outside-lap
terminal to pad to a power of two, and reduces equal children. A traversal
from every column root confirms that all counted nodes are reachable.
Terminal nodes, root references, and the original occupancy tables are
excluded from these counts. These are the two natural time-bit orders,
not an optimization over arbitrary permutations or a lower bound for all
representations.

At width 50, clipping values to zero/nonzero gives 1,113,955 / 335,265
nodes in the two orders. Clipping to 0/1/at-least-2 gives
1,906,400 / 398,056. Even these lossy column observations do not exhibit
a large reduction at this width. The finite sizes do not prove how any
of these representations scale at untested widths.

Literal data generation costs 764,787 inverse sweeps and 32,077,322 pair
gates over the five widths. Every diagram construction attempt, input
entry, padding entry, reachability check, and sampled evaluator query is
charged separately in the artifact; there are 184,237,560 node attempts
across the fourteen diagram builds. No cached orbit or supplied period
is used to construct the diagrams. The separate table of theorem bounds
reuses previously verified periods with a source digest and zero new
physical sweeps; it does not claim to rediscover them cheaply.

## 6. Consequence for the research directions

This closes one explicit time-digit representation, not the user's
broader embedding proposal. A compact arithmetic description can contain
integer registers or implicit operations that this model counts as many
separate states. It still needs a demonstrated long-time composition or
counting rule, including the cost of constructing its parameters.

Learning remains useful as a source of explicit hypotheses about the
saved long scalar waits. Judge a candidate by total exact clock bypassed
and verification cost, rather than the fraction of easy queries it
predicts. A new invariant must constrain the return clock, certify a
useful arithmetic rule, or supply a restriction under which composition
becomes cheaper. None of those positive mechanisms is established by
this obstruction or the finite column experiment. ETH is not used.

The witness constructors and focused tests are in
`binary_time_obstruction.py` and `test_binary_time_obstruction.py`.
The audit driver is `binary_time_obstruction_audit.py`. Six focused tests
include exhaustive diagram evaluation on all small root laps through
width nine, both digit orders, and all three occupancy caps.

```sh
python -m unittest test_binary_time_obstruction
python binary_time_obstruction_audit.py results/binary-time-obstruction.json
```
