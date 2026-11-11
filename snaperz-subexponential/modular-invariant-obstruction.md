# Additive prefix invariants over arbitrary abelian groups

**Result.** At every length n other than four, every sweep-invariant
additive path function on the Catalan prefix-sum graph is constant,
with values in **any abelian group**. In particular, switching to parity,
arbitrary composite moduli, a vector of modular checks, or circle-valued
phases does not evade the earlier rational/real obstruction. The same
statement holds on the minimal prefix diagram of the known root-color
domain. There is a real nonconstant parity invariant at n=4.

This closes an explicit gap in [Round 38](round38.md#4-all-length-obstruction-to-prefix-sum-additive-invariants).
It does not rule out general invariants, nonlinear combinations of
nonconserved features, representations with extra memory, noncommutative
products, or invariants defined only on other restricted domains. It proves
neither exponential root periods nor impossibility of subexponential counting.

The user's suggestions to find more invariants and change the state
representation motivate this check. The positive lesson is to change the
invariant's form or its domain, rather than merely its coefficient group.

The later [ordered-product theorem](ordered-product-invariants.md) extends
exact full-product constancy to noncommutative groups using separate word
certificates. Spectral invariants are genuinely weaker, as the
[explicit matrix controls](spectral-matrix-embeddings.md) demonstrate.

## 1. The class being excluded

Let G be any abelian group, written additively. For x in C_n, let
s_i=x_0+...+x_(i-1). A prefix-sum path function has the form

    I(x) = c + sum_(i=0)^(n-1) w_(i,s_i)(x_i),       w_(i,s)(a) in G.

Weights may depend arbitrarily on length, position, prefix mass, and the
current occupancy. This is broader than a sum of identical one-cell
statistics. Require I(Ax)=I(x) for every input in the specified domain.

Normalize by subtracting the value of the lexicographically first suffix
at every graph node and transferring that value to its incoming edges.
This makes each first outgoing edge have weight zero. It uses only group
addition and inverses, and works with torsion. The remaining edge weights
parameterize path functions modulo constants injectively, exactly as in
the earlier rational proof. The full graph has (n+1)n(n-1)/6 such weights.

This also covers products in an abelian group, using multiplicative
notation. For example, an exactly conserved product of commuting invertible
matrices assigned to these edges must be constant. A noncommuting ordered
product, or only its conjugacy class, is outside the theorem.

## 2. Coprime cycles at every length at least four

**Lemma.** For each m>=4, the sweep on C_m has two cycles of coprime lengths.
This concerns the full domain, not necessarily the canonical root cycle.

At m=4 use cycles of lengths 3 and 5, starting at 1210 and 1120. At m=5
use lengths 3 and 7, starting at 12200 and 12110.

For m>=6 we construct cycles of lengths 3 and 4 by concatenation. A cycle
is *shielded* here if the last coordinate is zero at every phase. If u
lies on such a cycle and v is a Catalan state, then

    A(u || v) = A(u) || A(v).

Indeed, the internal sweep on u leaves its last coordinate zero, so the
gate across the join is inactive. Concatenation preserves Catalan validity.
Concatenating shielded cycles of period p gives a shielded cycle of exact
period p: each component has that exact period and retains its coordinates.

The following finite seeds are directly checked for the stated exact
period and zero terminal coordinate at every phase:

| Period | Width | Seed |
| --- | ---: | --- |
| 3 | 4 | 1210 |
| 3 | 5 | 12200 |
| 3 | 6 | 122010 |
| 3 | 7 | 1220110 |
| 4 | 6 | 131100 |
| 4 | 7 | 1311010 |
| 4 | 8 | 13310000 |
| 4 | 9 | 133100010 |
| 4 | 10 | 1333000000 |
| 4 | 11 | 13330001000 |

For period 3 choose r in {4,5,6,7} congruent to m modulo 4, take its seed,
then append (m-r)/4 copies of the width-four seed. For period 4 do the same
with r in {6,...,11} modulo 6 and copies of the width-six seed. This proves
the lemma for every m, using O(m) construction and a constant number of
sweeps to verify a chosen cycle. The finite audit through m=256 is a check
of the constructor, not the reason the all-length statement holds.

**Consequence.** If f(Ax)-f(x)=h is constant on all C_m with m>=4,
then h=0 in every abelian group. Summing on the two cycles gives ph=qh=0;
Bezout's identity and gcd(p,q)=1 give h=0. This replaces the invalid
division by cycle length in positive characteristic.

## 3. Integral base certificates

At n<=3 there is one cycle, so every invariant is constant without a
representation assumption. At n=5 and n=6, form the integer matrix M
whose row for x is the difference of the normalized path-feature vectors
at Ax and x. Thus invariance of the edge-weight vector w means Mw=0 in G.

The [certificate generator](modular_invariant_obstruction.py) constructs
an **integer** matrix B with BM=I for each of these four cases:

| Domain | n | States / equations | Normalized weights |
| --- | ---: | ---: | ---: |
| C_n | 5 | 42 | 20 |
| C_n | 6 | 132 | 35 |
| Root-color domain | 5 | 29 | 17 |
| Root-color domain | 6 | 84 | 29 |

The matrices M and sparse rows of B are retained in the
[result artifact](results/modular-invariant-obstruction.json). An independent
integer multiplication checks BM=I entry by entry. Therefore w=B(Mw)=0
over every abelian group. A rational inverse would not suffice here: the
integrality is what excludes torsion at every modulus simultaneously.
No Smith-form library or floating-point rank calculation is trusted by
the saved certificate checker.

## 4. Induction on the full domain

Assume n>=7 and the theorem at n-2. Put E2=(1,1), R2=(2,0). For every
x in C_(n-2), the exact sweep identity is

    A(E2 || x) = R2 || A(x).

Both two-cell prefixes reach the same prefix-sum node (2,2), with a common
suffix path function H. If their prefix weights are u,v, invariance gives

    u + H(x) = v + H(Ax).

Hence H(Ax)-H(x)=u-v is constant. The coprime-cycle lemma at n-2>=5
makes this constant zero in G. By induction, H is constant; after gauge
normalization it is zero and all its reachable edge weights vanish.

Every full-graph node at depth i>=3 is reachable from (2,2): put the
required remaining prefix mass in its first tail cell, followed by zeros.
Consequently I depends only on its first three coordinates.

Round 38's constructive prefix-projection lemma has exactly two connected
components, indexed by its Boolean color chi. It follows that I takes
one value on each color. Set u=(1,2), v=(2,1),
s=(0,1,...,1), and t=(1,0,1,...,1), with both suffixes of length n-2.
The prefixes merge at the same node. Therefore their path functions obey
the rectangle identity

    I(u||s) + I(v||t) = I(u||t) + I(v||s).

The first, second, and fourth terms have color zero; the third has color
one. Group cancellation makes the two color values equal. No division
is used. The two certified bases n=5,6 complete induction for all n>=5.

## 5. Root-color restriction and the exception

For the minimal diagram of D0_n={x:chi(x_0,x_1,x_2)=0}, E2 and R2 still
admit every Catalan tail and merge. At n>=7 the same argument makes their
common suffix function constant by the full-domain theorem. Minimality
identifies all depth-at-least-three residuals with such unrestricted tails,
as in Round 38. What remains depends only on the first three cells and is
constant on the connected color-zero component. The two separate integer
certificates above handle n=5,6. Refining the graph to remember extra history
changes the function class and is not covered by this corollary.

At n=4, the full domain has cycles alpha, beta, gamma of lengths 6,5,3.
The earlier two rectangle identities imply alpha=gamma and
2(alpha-beta)=0, which allow a nonzero two-torsion difference. The saved
binary edge weights realize exactly this exception: value one on beta's
five states, zero on the other nine. Every sweep is checked to preserve
it. Its restriction is also nonconstant on D0_4. Thus claiming the
modular theorem at every length without this exception would be false.

## 6. Research consequence and reproduction

Do not search for a new all-length invariant by changing only the modulus
of these additive prefix features, even after the known color restriction.
Useful remaining targets include joint nonlinear invariants and ordered
matrix products whose conjugacy invariants are preserved. Such proposals
still need an exact identity and a counting consequence; none is supplied
by this obstruction. The original counting goal remains open.

```sh
python -m unittest test_modular_invariant_obstruction -v
python modular_invariant_obstruction.py results/modular-invariant-obstruction.json
```

The four tests verify integer certificates and reject deliberate corruption,
recover the actual n=4 invariant, check shielded concatenation and coprime
cycles, and compare the earlier streaming equations with literal equations
over F_2 through n=9. The proof uses the ten checked seeds and four finite
integer identities together with the all-length construction and induction.
