# Reset-word grammars: remove the known template before judging compression

**Outcome:** the canonical reset word and the head word of the certified
F_(31,435) return map have equivalent grammar-construction complexity,
up to constant factors. The fixed 112-reset template does not provide a
second recursive reduction. Weighted access to a supplied grammar is cheap;
constructing the correct residual word and recovering the terminal midpoint
bit remain unresolved.

This is an exact reduction between two descriptions of the same problem,
not a subexponential algorithm or a grammar lower bound. In particular,
the existing full-branch itinerary obstruction must not be applied to a
word that records only reset heights.

Code: [reset_word_grammar.py](reset_word_grammar.py).
Tests: [test_reset_word_grammar.py](test_reset_word_grammar.py).

## 1. The residual word is a specified dynamical object

Start the physical lap at the root (L,0,...,0). Record the new first-cell
height after each first-gate reset, with the root height recorded first.
Call this cyclic word W. A height H contributes the physical head segment
H,H-1,...,1, so its duration is H and p_L=sum(W).

For L>=17 the existing [arbitrary-suffix induction
certificates](arithmetic-induction-closure.md) give

    W = (u_0+16,T)(u_1+16,T)...(u_(M-1)+16,T),
    |T| = 111,  sum(T) = 450,  max(T) = 14.

Here U=(u_0,...,u_(M-1)) is exactly the sequence of first coordinates
along the root orbit of F_(31,435) on L-16 coordinates. In particular,

    p_L = 466 M + sum(U).

The implementation stores T explicitly in the root-aligned convention.
The identity is already present, in a rotated convention, in the older
[round-15 audit](../snaperz-extenders/research/audit/r15d.py).
It is an input to this investigation, not a newly discovered pattern.

## 2. Grammar equivalence without word expansion

Use a straight-line grammar with positive integer terminals and binary
concatenation. Rules may share earlier rules; the start rule denotes one
root-aligned lap. Count both terminal and concatenation rules.

**Inflation.** From any grammar for U, replace a terminal u by (u+16,T).
The template can be shared, so the resulting grammar for W has O(g+1)
rules when the supplied grammar has g rules. This is a grammar morphism.

**Extraction.** From a grammar for W, select indices congruent to zero
modulo 112, then subtract 16 from the retained terminals. For a rule
X=YZ and a desired local residue r, construct

    select(X,r) = select(Y,r) select(Z,(r-|Y|) mod 112).

Cache each (rule,residue) pair. There are at most 112g pairs, hence O(g)
rules and arithmetic operations with the constant 112 fixed. Empty words
are allowed during this transformation. Only retained terminals are shifted.
The premise is the canonical template identity; the extraction routine
does not certify this premise for arbitrary input grammars.

Thus a subexponential-size grammar exists for W if and only if one exists
for U. A constructor from L for either one gives a constructor for the
other with constant-factor overhead. This does **not** give either
constructor. The canonical period is at most the Catalan state count,
so lengths and weights need O(L) bits; their arithmetic costs are also
polynomial in L. For arbitrary supplied grammars, charge their actual
integer bit lengths instead.

## 3. What a supplied grammar can answer

Attach a word length and sum of terminal values to every rule. Weighted
descent locates the reset interval containing physical time t in time
proportional to the grammar depth. If its height is H, its local offset
is v in [0,H), and the following height is K, then

    first cell  = H-v,
    second cell = 0 if v=0, otherwise K-1.

The second identity follows from the proved [two-column reset
relation](reset-history-blocks.md). The balanced grammar built from a
literal list has logarithmic depth, but reading that list costs its entire
length. Grammar compression after simulation is not fast orbit discovery.

This interface handles weighted midpoint location and the first two cells.
The exact pulse count still needs epsilon, the positivity of the last cell
at the physical midpoint when p_L is even.

An arbitrary head history cannot decode that terminal bit. These two
mass-five Catalan cycles have the same head stream (1,3,2) repeated forever:

    (1,2,1,0,1) -> (3,0,1,0,1) -> (2,2,0,0,1) -> repeat,
    (1,2,2,0,0) -> (3,0,1,1,0) -> (2,2,0,1,0) -> repeat.

Their terminal bits differ at every time. This only rules out a decoder
from generic head histories: neither cycle is the canonical mass-five
root cycle. A canonical-specific midpoint theorem is still possible.

## 4. Even the fixed template and root marker are insufficient

At L=18 inflate the residual word U=(2,1). It gives a 224-reset grammar
with physical duration 935. Its head equals 18 exactly once. Every proposed
two-cell state satisfies first>=1, second>=0, and
2<=first+second<=18. The reset heights alternate between two and a larger
height and satisfy the full fixed-template identity.

Nevertheless it is not the canonical lap: that root returns after 468
sweeps. At t=468 the fabricated head is 17 while the actual head is 18.
Simple prefix constraints, the template, and a unique root marker therefore
do not supply a sound canonical verifier. The remaining suffix dynamics
cannot be discarded merely because a candidate word has a small grammar.

## 5. Next research target

Focus on constructing the residual U from the canonical root under
F_(31,435), allowing state-dependent resets inside a recursive rule.
Require a rule that actually reduces a growing dimension, proves its
canonical domain and successor identity, and controls the total work of
all recursive calls and sweep powers. Another fixed prefix reduction or
a grammar fitted to a fully enumerated lap does not meet that target.

A successful full counter must also attach a sufficient suffix summary
for the midpoint bit, or prove a separate canonical formula for epsilon.
If investigating a head-word grammar obstruction instead, it needs a new
canonical substring/separation argument: the full-branch theorem and the
generic nonobservability example above do not prove one.

## 6. Completed audit and its implications

The [audit](results/reset-word-grammar.json) covers 31 complete canonical
laps: L=3..31,35,50. It explicitly charges 803,628 physical discovery
sweeps. Independent F_(31,435) evaluation verifies every residual symbol
at L>=17 and charges another 801,839 full, tail, and injection sweeps.
For remaining dimension at least three this verification again needs
exactly p_L-1 sweeps per case. No step of orbit discovery is hidden in
the reported rule counts.

The grammar builder uses balanced adjacent pairing and shares equal
rules. These are upper bounds from one heuristic, not minimum sizes.

| L | Physical period | Reset symbols | Full-word rules | Residual symbols | Residual rules | Rules after reinflation |
|---:|---:|---:|---:|---:|---:|---:|
| 18 | 468 | 112 | 32 | 1 | 1 | 32 |
| 24 | 942 | 224 | 44 | 2 | 3 | 41 |
| 29 | 11,279 | 2,688 | 123 | 24 | 28 | 94 |
| 31 | 115,318 | 27,552 | 373 | 246 | 162 | 249 |
| 35 | 201,661 | 48,160 | 507 | 430 | 245 | 339 |
| 50 | 439,822 | 104,832 | 690 | 936 | 361 | 434 |

At L=50 the apparent compression of 104,832 heights into 690 rules
therefore includes a fixed 112-to-one template reduction. The remaining
936 heights use 361 rules; even that representation was constructed
only after reading the residual word. No growth rate follows from this
small sample.

There are also rigorous finite grammar lower bounds. If D_k is the
number of distinct cyclic length-k factors in U, then a binary grammar
with g concatenation rules satisfies

    D_k <= (g+1)(k-1),    2 <= k <= |U|.

Indeed, append one rule for UU. Assign each distinct length-k factor to
the lowest concatenation boundary that it crosses and its crossing
offset. Each rule contributes at most k-1 possibilities. The audit uses
exact doubled ranks to count factors, with no probabilistic fingerprints.

| L | Smallest window distinguishing all residual phases | Certified concatenation-rule lower bound |
|---:|---:|---:|
| 29 | 5 | 13 |
| 31 | 10 | 64 |
| 35 | 59 | 86 |
| 50 | 122 | 115 |

The bounds apply to any binary word grammar for these particular residual
words. They are not an all-length obstruction. In particular, a proposed
separation bound of just L-16 reset symbols already fails at L=35 and
L=50. A polynomial separation bound with a larger exponent remains an
open possible route to a broader grammar obstruction.

Eight focused tests pass, including every canonical two-cell state through
L=24, exact residue projections, an exponentially long supplied word
with 3*2^120 symbols, the two counterexamples, and an independent literal
check of the factor-count lower bounds.

```sh
python3 -m unittest -v test_reset_word_grammar.py
python3 reset_word_grammar_audit.py > results/reset-word-grammar.json
```
