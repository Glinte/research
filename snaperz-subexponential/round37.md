# Round 37 — certificate-size claim

Date: 2026-09-11.

Target: establish or refute subexponential-size distance certificates for every
canonical Snaperz length, within the forward/reverse coordinate-diagram format.
An asymptotic refutation requires an infinite family, not large finite examples.

First subproblem: test whether modular phase offsets eliminate the extra cost
of phase labels over the reduced membership diagram. If they do, prove the
bridge; if they do not, extract an exact counterexample rather than extrapolate.

The larger size claim remains unresolved at the start of this round.

## Outcome

**The all-length subexponential-size claim is still unresolved.** This round
does not establish it or refute it. It proves minimality facts that make the
target precise, gives a checked counterexample to the same-size modular-lift
shortcut, and identifies what an actual asymptotic refutation would imply.

## 1. Exact formulation and minimality [T]

For a fixed L, every valid round-36 certificate represents precisely the
canonical orbit `O_L` and the same function

\[
d_L(A_L^tR_L)=(-t\bmod p_L).
\]

There is no freedom to choose different phase labels in an integer countdown
certificate: its defining identity forces these values. Its domain is also
forced, because it has p states and the checks prove a p-state orbit from R.

For each coordinate order, two nonempty residuals can share an integer-offset
node exactly when their domains agree and their values differ by a constant.
Subtracting the minimum chooses a unique representative of this equivalence
class. Thus the reduced diagram constructed in round 36 has the **minimum
node count in this fixed-order, fixed-coordinate, integer-offset format**.
This is a direct residual-function argument, not evidence from a heuristic
compressor. It does not address another state encoding or a different proof
format.

Write `S_L^f` and `S_L^r` for those minimum forward/reverse node counts, and
`S_L=min(S_L^f,S_L^r)`. The precise target in this format is

\[
\lim_{L\to\infty}\frac{\log S_L}{L}=0.
\]

The quantifiers matter: refutation requires a constant c>0 and infinitely many
lengths with `S_L>=exp(cL)`. A large graph at one length does not refute it.

Node count and encoded certificate size have the same subexponential status:
each node has at most L+1 edges, coordinates need O(log L) bits, valid offsets
need O(L) bits because `p_L<=C_L<4^L`, and node identifiers need O(L) bits under
the trivial upper bound below. The midpoint witness adds only polynomial size.

## 2. Bounds and a consequence for any negative proof [T]

For each order let M be the reduced membership-diagram node count. Forgetting
labels can merge residual classes but cannot split them. A full prefix trie of
p length-L states uses at most Lp internal nodes. Hence, separately in each
order,

\[
\boxed{M_L\le S_L\le Lp_L.}
\]

Here the same inequality holds after minimizing each size over the two orders.
Consequently:

* If `p_L=exp(o(L))`, small certificates already exist via the trie.
* If `S_L>=exp(cL)` on infinitely many lengths, then
  `p_L>=exp(cL)/L` on those lengths. In particular,
  `limsup p_L^(1/L)>=exp(c)>1`.

So a genuine negative answer would also establish an exponential canonical
period lower bound along an infinite family. This project does not currently
have the lower bound needed for that argument. Finite-range fits from the
ledger cannot supply it.

The converse implication from large p to large S is invalid as a general
representation argument: round 36's positive controls encode exponentially
many distinct labels in linearly many nodes. A Snaperz-specific lower bound on
residual classes is required.

## 3. Modular offsets: the proposed bridge is false

Perhaps the extra distance nodes in round 36 merely came from wrapping the
phase at p. To test that, `modular_diagram.py` stores offsets in `Z/pZ` and
normalizes each residual using the value at its lexicographically first
completion. This anchor is equivariant under modular translation; numerical
minimum normalization would not be.

Conversion from an integer diagram visits its shared nodes rather than its
represented states. A separate positive control has integer residuals
`(1,5)` and `(6,2)` modulo 8: modular normalization correctly merges these
where integer normalization cannot. Thus the implementation can detect an
actual modular compression advantage.

### Exact length-14 witness [V with algebraic obstruction]

The saved certificate establishes `L=14`, `p=198`, with the following prefixes
of length 9:

\[
u=(2,0,2,0,2,0,2,0,4),\qquad
v=(2,0,4,0,0,1,1,0,4).
\]

They have exactly the same two possible suffixes in the canonical orbit:

\[
s=(0,0,1,1,0),\qquad t=(0,2,0,0,0).
\]

The verified countdown values are:

| | s | t |
|---|---:|---:|
| u | 152 | 86 |
| v | 146 | 114 |

Sharing one residual node with modular offsets would require
`d(u,s)-d(v,s)=d(u,t)-d(v,t) mod 198`. Instead the differences are 6 and 170:

\[
\boxed{152-146-86+114=34\not\equiv0\pmod{198}.}
\]

Therefore the two residuals **must split** in any modular-offset phase
diagram, even though they share one membership node. In this same fixed-order
format, the whole reduced membership diagram has 300 nodes, while both the
integer and modular phase diagrams have 323. The modular normalization also
gives a canonical reduced form, so this is not an inefficient choice of
offsets in the constructor.

The exact conclusion is that a same-size modular lift of every canonical
membership diagram is false. This does **not** refute a polynomial-overhead
lift, subexponential certificate size, or another certificate format.

## 4. Why the finite witness has not become an asymptotic proof

Repeating a finite obstruction requires a theorem embedding independent copies
inside infinitely many canonical orbits. No such embedding was obtained.
The straightforward direct-product dynamics is not available: for any
positive k,m, the product of the two canonical orbits is not invariant under
`A_(k+m)`.

Indeed, choose `u=A_k^{-1}(E_k)` in the first orbit and any state v in the
second. Internal prefix gates take u to E_k. The gate across the cut then acts
on `(1,v_0)` and moves `v_0>=1` units into the prefix, giving prefix mass
`k+v_0` instead of k. The remaining gates do not touch that prefix. Thus the
next state lies outside the product. This only rules out treating the product
as independent dynamics; it does not rule out more subtle embeddings as
subsets of a larger orbit.

Neither this observation nor the length-14 witness gives the required infinite
family. Claiming that they settle the size question would be unjustified.

## 5. Reproduction and validation

```sh
uv run python distance_experiment.py 14 \
  --certificate certificates/round37-L14.json
uv run python size_obstruction.py certificates/round37-L14.json
uv run pytest -q -W error
```

`size_obstruction.py` loads and verifies the period certificate, checks equality
of the two suffix domains by reduced membership-node identity, checks their
cardinality is two, evaluates the four distances, and checks the nonzero mixed
difference. It also converts the shared distance graph to modular form and
checks the sizes. It does not enumerate the orbit.

The full suite has 134 passing tests, including modular conversion in both
orders, the positive wrapping example, and the saved obstruction.

## 6. Status of the requested decision

The main question is not settled. The only claim resolved false here is the
explicit same-size modular-lift subclaim. The remaining mathematical target is
an all-length upper bound on the minimal residual diagrams, or an exponential
lower bound on their size along an infinite canonical family. Existing finite
data establishes neither. No push was performed.
