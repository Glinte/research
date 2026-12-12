# Synthesize modular clocks one binary position at a time

**Conditional counter.** For n>=2, let F be the [Fredkin sweep](facilitated-sweep.md)
on all L=2n-1 bits, with R=1^n 0^(n-1). We give a deterministic
algorithm to find a partial modular clock or exclude every such clock
with at most d live states per input position. The bit cost is

    exp(O(d log(d m))) poly(n)                              (1)

for modulus m>=2 with the fixed guards below. The entire transition
table **may vary with position**, and the clock is permitted to accept
foreign cycles. No orbit, chosen solution coefficients, training inputs
or feasibility oracles are needed. Only additive weights are used,
with a unique computation path on each binary input.

If d=o(n/log n) live states suffice for terminal parity and for
enough elapsed-time residues from moduli up to 2n+1, the constructor
gives the desired subexponential pulse counter. **We do not know this
bound.** In fact the simplest guard is excluded by the [crossed
ramps](ramp-matrix.md). We give a less restrictive guard and show
by a finite calculation that even there d=2 fails for every n>=4
for both counts modulo two.

## 1. What a clock certifies

Choose c(w)=1 for elapsed time or c(w)=the last bit for terminal
visits. This binary encoding omits the extra final zero, so the bit
is exactly the terminal occupancy on the Catalan orbit.
Let E be an exceptional set containing R and **no other word of
mass n**, where mass means number of one bits.

The output h(w) is either undefined or an element of Z/m. Require

* its domain contains R and is F-invariant,
* h(Fw)=h(w)+c(w) on the domain outside E.

It follows that

    c(R)+h(R)-h(FR) = sum_(w in root cycle) c(w) mod m.       (2)

Indeed every word on that cycle is live and only R is exceptional,
so all other increments telescope. A foreign cycle missing E may
be accepted if its total cost vanishes modulo m. For every choice
of guard there is a certificate at sufficiently large width by
defining h just on the root cycle. That construction does require
the whole lap.

The program reads the static input bits once from left to right with
one initial live state. It has at most d live states at each cut,
plus a permanent rejection state 0. A transition adds a weight
modulo m. All weights on a surviving path sum to h(w). A terminal
weight can be absorbed into the last edge. Weights on rejected
paths are immaterial.

## 2. Three guards and what they cost

The `root` guard permits just the original exception. A nonzero
residue for either sum then needs linearly many live states by the
[ramp matrix theorem](ramp-matrix.md). At least one elapsed residue
is nonzero if their least common multiple exceeds p_n.

The `packed` guard permits all packed words 1*0*. It allows the
other jumps needed to evade the pure diagonal in the elapsed
matrix. For terminal parity there is a remaining obstruction when
epsilon=1. In the lower triangle i>j of the ramp matrix the packed
state has mass M=n-i+j<n. It evolves on the ordinary width-M
canonical cycle padded by 2(i-j) extra zeros. Its terminal bit at
the full width is always zero. Thus its sole allowed jump must be
zero by summation, whether live or rejected. The terminal matrix
is upper triangular with nonzero diagonal over the binary field,
and d is still Omega(n).

The default `walls` guard permits a second word for each foreign
positive mass M, reached after t=min(M-1,L-M) forward steps from
its packed word. This is the end of its initial expansion,

    1^(M-t) (01)^t 0^(L-M-t).

For M<n this adds the all-one configuration of width M with
additional final zeros. For M>n it adds the first configuration
reaching the right wall. For M=n **there is no extra exception**.
At length L the whole guard is the union of the regular expressions

    1*0*        1(01)*00 0*        11 1*(01)*

where spaces are for readability. The last two have respectively
more zeros than in the critical word, or more ones. The second
allowed jump can absorb costs on the other part of the foreign
cycle. The previous triangular vanishing proof no longer applies.

A supplied finite list of extra foreign words also works. The
[code](residue_program.py) verifies their lengths and masses, builds
a suffix test by merging identical subtrees, and keeps R distinct.
For a guard with g states per layer replace d in the exponent in
(1) by g d, with the size of the guard added to the polynomial
cost. More generally the same compiler works with a deterministic
guard certified to mark just R on the root orbit.

## 3. The equations after a prefix

Move a forced output one step earlier in the [binary transducer](binary-sweep-transducer.md).
N and U have lag zero. B and C have lag one.

| State | Read 0 | Read 1 | At end |
| --- | --- | --- | --- |
| N | 0,N | 1,U | empty |
| U | empty,B | empty,C | empty |
| B | 00,N | 1,B | 0 |
| C | 01,U | 1,C | 1 |

Equivalently U processes a fresh suffix by swapping its first two
bits when present and then applying F. Thus both N and U give
bijections on suffixes of each fixed length. This can also be
seen directly from the Fredkin rule. B and C include a pending
zero or one after the control.

After i input bits store tuples (mark,q,a,b,e) with

* mark the state of the guard, distinguishing the exact root prefix,
* q the transducer state,
* a the current program state on the input, b its state on the
  emitted output prefix of length i-lag(q),
* e the accumulated input weight minus accumulated output weight.

Let A_a(u) and B_b(v) denote remaining program outputs starting
at the respective states. On each suffix u the tuple requires
matching definedness of A_a(u) and B_b(F_q u), where F_q includes
terminal output. On live nonexceptional cases it also requires

    B_b(F_q u) = A_a(u) + e + c(u).                          (3)

Here the remaining suffix determines c until the very last bit.
The root tuple also requires both complete root paths to survive.
For each next input bit use the new table at a and feed zero, one,
or two emitted bits from b. When the lag is one, the preceding
program table supplies the first output transition. That **one**
table is all the program history that can be needed besides the
tuples. At the final bit include all terminal emissions, check the
scalar equations, and read (2) from the root tuple.

Two optimization rules follow from minimality. At each layer merge
live states whose remaining partial functions agree up to a constant
translation, adjusting incoming weights. Remove any state with no
live continuation. These operations preserve solutions. Normalize
the first incoming weight to each state to zero by changing its
outgoing weights, or by changing the common output constant at the
last layer. It suffices to number states by order of first use and
reject any two rows with identical children and equal relative
weights on live edges.

If every suffix is nonexceptional for a guard state, a fixed q,b
determines a and, for a live a, the offset e, by (3) and minimality.
When q has lag zero a live a likewise determines b by bijectivity.
On all guard states b=0 requires a=0, and a=0 requires b=0 for
lag zero. Otherwise the definedness test would fail somewhere.
These tests can drop entire impossible prefixes. At the root tuple
both states must remain live. A candidate table sequence passing the
checks may be verified independently by the unreduced tuple algorithm.

## 4. Compressing the unresolved equations

For each remaining pair (mark,q), view the tuples as a bipartite
graph between input and output program states. Edge (a,b) has
weight e. For **each fixed suffix u** in (3) all vertices in a
component must agree on definedness. If exceptional for this
suffix, these are the only constraints. Otherwise subtract c(u)
on the output side, making the remaining equations differences
with weights e. A spanning tree suffices when the signed sums
on all graph cycles are zero. Replace it by any tree with those
same vertex differences. When some sum is nonzero, every vertex
in the component must reject this suffix. Then a tree of zero
edges plus a duplicate edge of weight one is equivalent. This
works over composite m too.

This proves equivalence for every possible future table sequence.
In particular the new edges need not correspond individually to
a real prefix. They propagate the same system of equations after
conditioning on the next bit. The implementation uses two joined
stars in each component and canonicalizes the order of the records.
The root record is always separate. The whole summary has O(d)
entries for a fixed guard, regardless of the number of input words.

Start from the one empty-prefix tuple. At each layer try every
normalized table from the current live states to at most d new
ones. Carry just one witness per resulting summary and preceding
table. There are (d m)^O(d) possible summaries, and no more than
(1+d m)^(2d) raw tables to try at each. Retaining full witness
paths costs an extra polynomial factor in n. The graph equivalence
and minimality argument give both soundness and completeness.
This proves (1).

## 5. From certificates to the pulse count

Run the terminal search at m=2 and combine the elapsed residues
by the Chinese remainder algorithm, allowing noncoprime moduli.
Once their least common multiple exceeds the Catalan number C_n,
the residue is the exact period. Having all moduli 2 through 2n+1
is sufficient. Indeed the integral of x^n (1-x)^n from zero to one
equals 1/((2n+1) binom(2n,n)) by repeated integration by parts.
Expansion gives denominator dividing lcm(1,...,2n+1).
Terminal parity is epsilon_n by the [reflection identity](canonical-membership-counting.md),
so the final answer is (1+epsilon_n)p_n-n+1. Width one is direct.

The implemented `count` returns no count when its searches do not
certify these conditions. It agrees with the scalar reference at
widths 1 through 3 with d=2. These are small controls, with a much
larger search cost than direct simulation there.

## 6. A uniform small-width exclusion

For fixed d,m the summaries and transition tests form a finite
graph. With the walls guard the layer sequence for n>=4 is

    a b c^(n-2) d' e f^(n-4) z.

These letters are the first two root-one tests, remaining root
ones, first two root zeros, remaining interior zeros, and the final
check. The guard rows depend on the input position only through
these types. The exponential description in (1) also permits
Boolean matrix powers in poly(log n) operations on matrices of
that size when only existence and residue are wanted.

For d=2, m=2 the finite calculation in `two_state_check` gives
the following stronger negative result. After a b c^2 the reachable
set contains 5395 summaries. Further c steps give sets of sizes

    7606 1123 1036 1209 1324 1391 1387 1387 1387,

then the set of size 1391 repeats exactly. This is preperiod six,
period four, verified by equality of the sets. From **each** of
the ten sets, apply d' e and take arbitrary numbers of f steps.
All ten resulting subset sequences have preperiod at most three
and period four. No such subset permits a final z for either
elapsed or terminal cost. This even relaxes the dependence between
the two exponents. Thus neither two-state clock exists at any
n>=4 with this guard, even when the answer is zero modulo two.

Run `python residue_program.py` for the whole subset calculation
and `python -m unittest test_residue_program test_ramp_matrix`
for the smaller checks. They include actual independently verified
programs, exhaustive guard words, forest equivalence over two fields
and a composite ring, and precomputed-lap programs used **only**
to exercise the compiler through n=11.
