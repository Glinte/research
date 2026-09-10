# Round 36 — arithmetic distance certificates

Date: 2026-09-11. Priority: exact subexponential pulse counting.

**Outcome:** a polynomial-time checker for this arithmetic certificate format,
with a proved intermediate-width bound and an independently loadable example.
The oracle-built diagrams are still approximately orbit-sized in the measured
range. **No subexponential counter or fast certificate constructor was found.**

## Experiment contract

Direct iteration of `P -> P union A^{-1}(P)` from `{R}` adds exactly one
canonical phase until saturation. A compact set representation alone cannot
make that iteration subexponential in L when p is exponential.

This round tests a stronger arithmetic representation: a sparse multi-valued
decision diagram with integer edge offsets, representing the exact remaining
distance `d(A^t R)=(-t mod p)` on the canonical orbit. Two residual functions
share a node when their domains match and their outputs differ by a constant.
This is a different representation from an unweighted one-hole tree grammar.

The experimental constructor will enumerate the orbit. **It is an oracle
diagnostic for representation size, not a proposed fast counting algorithm.**
Even excellent compression would still require a fast uniform constructor.

The useful test is whether the resulting certificate can be verified without
enumerating its represented states, using the local sweep gates. Measurements
must include construction time, reachable nodes, edges, verification time,
and intermediate growth. A binary counter provides a positive control for
exponential phase compression by additive offsets.

The stop condition is lack of useful compression as p grows. Do not substitute
large-scale simulation or adjacent structural theorems for the counting goal.

## 1. Certificate and correctness [T]

Let a partial integer function d be defined on a finite set D of nonnegative
length-L states. A certificate supplies p, d, and a midpoint state M if p is
even. Check the following:

1. `|D|=p`, all d-values are nonnegative, and the unique zero is `R_L`.
2. As partial functions, including equality of their domains,

   \[
   d\circ A_L=g,\qquad
   g(x)=\begin{cases}p-1&x=R_L,\\d(x)-1&x\ne R_L.\end{cases}
   \]

3. If p is even, `M in D` and `d(M)=p/2`.

Partial-function equality implies `A_L(D) subset D`. Starting at R, the
successive values are `0,p-1,p-2,...,1,0`. Nonnegativity and the unique zero
force the first return to R to occur at exactly time p. These p distinct
states exhaust D, so the midpoint witness really is `A_L^(p/2) R_L`.
The ledger's midpoint theorem then determines epsilon and the physical count.

The implementation also checks the redundant consistency condition
`max(d)=p-1`. Certificate coordinates are restricted to `0..L`, which includes
every actual canonical state. It does not need a separate assumption that
every state of D is Catalan: the checks prove D is the actual orbit of R.

This is a certificate of an exact answer, not an algorithm for finding the
certificate. The midpoint is supplied as a witness because searching for a
prescribed value in a weighted diagram must not be silently assumed cheap.

## 2. Representation and local compiler

`distance_diagram.py` implements a sparse, ordered, multi-valued decision
diagram. Each internal node tests one coordinate. Each supported edge has a
coordinate value, an integer offset, and a child. A missing branch denotes an
undefined state. There is one zero terminal.

Every residual function is normalized by subtracting its minimum; the minimum
is stored on the incoming edge. Nodes share exactly when these normalized
residual functions agree, including their domains. Root offsets and edge
offsets sum to the represented distance. This is an injective phase function
stored with arithmetic sharing, not a many-to-one dynamical quotient.

Construction here uses the enumerated canonical orbit and labels state
`A^t R` by `(-t mod p)`. This costs at least p sweeps and is explicitly an
oracle experiment. Verification has a separate implementation that does not
call the scalar sweep or enumerate states.

To precompose a diagram f with local gate i, expand only its two corresponding
levels. Each supported output pair `(c,d)` has the unique predecessor

\[
(c,d)\mapsto
\begin{cases}
(0,d),&c=0,\\
(1,c-1),&c>0,\ d=0,\\
(c+1,d-1),&c>0,\ d>0.
\end{cases}
\]

Rearrange those pairs and normalize the two levels again. Shared suffixes stay
shared. Precomposing gates in reverse sweep order computes `f composed with A`
without constructing any global power of A.

## 3. One-cut width lemma [T]

Define `w_k(f)` to be the number of distinct normalized, nonempty residual
functions after fixing the first k coordinates in the chosen order. These are
exactly the node counts at level k in the reduced diagram. The internal node
count is `S(f)=sum_{k=0}^{L-1} w_k(f)`.

For a bijection acting on adjacent coordinates at levels i and i+1,

\[
\boxed{w_k(f\circ T_i)=w_k(f)\quad(k\ne i+1).}
\]

**Proof.** At a cut before both coordinates, precomposition applies the same
bijective suffix transformation to every residual. It preserves equivalence
up to an additive constant in both directions, including domains and minima.
At a cut after both coordinates, it merely permutes the possible fixed
prefixes, so the set of residual functions is unchanged. Only the cut between
the two coordinates can change. This argument applies to finite partial
functions over nonnegative coordinates; it does not require full Cartesian
domains. The Snaperz gate is bijective on nonnegative pairs by the formula
above.

Both forward and reverse coordinate order keep each physical gate adjacent.
Each cut is crossed exactly once during a complete sweep. Consequently the
width at any cut in an intermediate diagram is either its initial width or
its final width; no later gate can alter it again.

For a valid countdown certificate, the final function is a global additive
shift of the initial function, with a correction at one state R. At each cut,
only the residual for the prefix of R can change. Replacing one member of a
set of residual classes changes its cardinality by at most one. Therefore

\[
\boxed{S(f_{\rm intermediate})\le S(d)+L-1.}
\]

In **forward coordinate order** the bound sharpens to exact equality at every
intermediate. In the canonical domain, `a_0=L` identifies R uniquely. Its
residuals below the first coordinate are singletons; changing a singleton's
value changes its offset but not its normalized node. Thus every final width
equals its initial width, and the one-cut lemma gives

\[
\boxed{S(f_{\rm intermediate})=S(d).}
\]

For an unweighted invariant-set diagram, the same exact-width conclusion
holds in either order because the final function equals the initial function.

### Polynomial checking, including rejection

The checker enforces the conservative cap `S(d)+L` after each gate. Exceeding
it is grounds for rejection: a valid certificate cannot exceed it. This is
needed to give a bound for malformed candidates too, rather than only
successful verification runs.

One local transformation expands at most pairs of supported edges and hashes
the resulting normalized nodes. Its cost is polynomial in the current graph
size, L, and the integer bit lengths. All initial coordinate values lie in
`0..L`; inverse gates preserve total mass, so even on a candidate that will be
rejected the coordinate alphabet remains polynomially bounded in L. There
are L-1 transformations, with the node cap enforced between them. Cardinality,
minimum, maximum, zero multiplicity, and witness evaluation are DAG operations.

**Therefore this certificate format has a checker polynomial in L and the
encoded certificate size.** The final reduced graph bound is not a claim that
temporary hash tables contain exactly S nodes; those are separately measured.

This is a sufficient verification mechanism for a future subexponential-size
arithmetic certificate. A uniform subexponential constructor, including the
midpoint witness, is still missing. An efficient checker alone does not give
an efficient search algorithm.

## 4. Positive controls

The tests construct, without enumeration:

* an 80-variable binary rank function with `2^80` distinct values in 80 nodes;
* a family of `2^40` Catalan states, each a concatenation of `(1,1)` or `(2,0)`,
  with a distinct binary rank for each state in 120 nodes.

The second family is **not asserted to be a Snaperz orbit**. It establishes
that neither the Catalan restriction nor exact phase labels automatically
prevent exponential compression in this format.

## 5. Measurements [V]

The bounded benchmark tested 16 lengths under both forward and reverse
coordinate order. Each subprocess had 40 seconds and a 1 GiB address-space
limit, with an orbit-enumeration cap of 200,000 sweeps. The selected lengths
all closed below that orbit cap. Of 32 cases, 31 completed symbolic
verification; L=31 in reverse order timed out during verification after
successfully building the diagram.

Selected forward-order results (internal nodes, excluding the terminal):

| L | p | Membership nodes | Distance nodes | Oracle construction seconds | Verification seconds |
|---|---:|---:|---:|---:|---:|
| 16 | 466 | 523 | 601 | 0.005 | 0.020 |
| 24 | 942 | 1,560 | 1,560 | 0.017 | 0.079 |
| 28 | 7,520 | 7,630 | 8,329 | 0.134 | 0.635 |
| 29 | 11,279 | 20,522 | 20,634 | 0.222 | 1.661 |
| 31 | 115,318 | 132,769 | 133,677 | 2.945 | 17.585 |
| 33 | 36,536 | 102,403 | 102,435 | 1.038 | 10.636 |
| 36 | 37,586 | 49,455 | 50,279 | 0.955 | 6.401 |
| 40 | 21,606 | 85,766 | 85,783 | 0.925 | 12.035 |

Construction time excludes the preceding explicit simulation; the raw data
records both. These are exploratory timings, not isolated performance
benchmarks. Some other validation jobs ran during the measurement sequence.

Every recorded forward-order intermediate has exactly the original number of
reachable nodes, consistent with the proved width lemma. The reverse-order
traces obey the `S+L` bound as well. At L=31 forward, the largest allocated
manager size recorded before collection was 299,621 nodes, versus 133,677
nodes in the active transformed function. Peak resident memory is not measured.

Membership diagrams are obtained by forgetting all integer offsets and
reducing again. In this fixed-order sparse-diagram format, their size is a
lower bound on any distance-labelled diagram for the same domain: forgetting
labels can merge residual classes but cannot split them. At L=31 and L=40,
almost all of the measured distance-diagram size is already required by the
domain representation. Changing the phase-offset convention alone cannot
remove that particular cost.

The counts are roughly orbit-sized in this sample; they do not demonstrate
`p^{o(1)}` compression. No asymptotic lower bound is inferred. The result is
specific to the two coordinate orders and this representation, not a lower
bound on arbitrary encodings of the canonical set.

## 6. Reproduction and independent example

```sh
uv run python benchmark_distance.py > results/round36-distance.jsonl
uv run python distance_experiment.py 24 \
  --certificate certificates/round36-L24.json
uv run python distance_certificate.py certificates/round36-L24.json
uv run pytest -q -W error
```

The saved L=24 certificate contains the diagram and midpoint witness. Its
independent checker reports `p=942`, `epsilon=0`, `T=919`, without constructing
or traversing the scalar orbit. The serialized format checks level ordering,
unique branches, nonnegative integer offsets, and minimum normalization before
running the mathematical identity check. This remains computational
verification, not a Lean formalization.

Tests include exhaustive local composition on partial labelled Catalan domains
through L=6, exact certificates through L=8 in both orders, corrupted-rank and
midpoint rejection, the one-cut lemma, the intermediate bounds, serialization,
and the exponential-size positive controls. The full suite has 116 passing
tests with warnings treated as errors.

## 7. Research decision

The useful outcome is a **proved, bounded certificate checker** that avoids
the global-power failure from round 35. It makes a future compact arithmetic
description directly testable.

The tested oracle constructions do not provide the necessary compression and
are slower than scalar simulation. Do not scale this constructor up as a
counting strategy. Further work needs either a different representation of
the canonical domain, or a uniform way to synthesize a small distance
certificate. The present format offers a verifier and a diagnostic, not a
subexponential solver.
