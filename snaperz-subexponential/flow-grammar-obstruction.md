# One gate can make an exponentially larger flow grammar

There is no polynomial-size generic compiler from separately compressed
Catalan coordinate words to the flow-word format used by the
[coordinate certificate verifier](coordinate-lap-certificates.md).
This holds even if the swept coordinates and all pre-gate occupancies
are also supplied by short grammars. The lower bound is unconditional
and concerns the required output size, not a complexity conjecture.

It does **not** establish a bound on actual canonical trajectories.
The constructed rows are valid individual Catalan states but are not
successive sweeps. A compiler restricted to genuine canonical histories,
or a checker that rejects a candidate before constructing its flows,
is outside the theorem.

## 1. Two short periodic words

For r>=1 set a=2^r, b=a+1, T=ab, and n=2r+4. At times 0<=t<T put

```
A(t) = [t = a-1 mod a],       B(t) = [t = b-1 mod b].
```

The words are (0^(a-1)1)^b and (0^(b-1)1)^a. Binary repetition gives
O(r)-node grammars for each. Their ones coincide only at t=T-1.
Write A'=A with that final one removed and B'=B with that final one
removed. These too have O(r)-node grammars:

```
A' = (0^(a-1)1)^(b-1) 0^a,
B' = (0^(b-1)1)^(a-1) 0^b.
```

Every row

```
x(t) = (3-B(t), A(t), B(t), 1-A(t), 1^(n-4))
```

has mass n and satisfies all Catalan prefix inequalities: the first
three prefix masses are 3-B, 3-B+A, and 3+A. Every coordinate word has
an O(r)-node grammar, so total input size is O(nr).

## 2. The swept coordinates remain short

The first gate always pushes. The next gate sees u=1+A and b_in=B.
It resets when A=0 and pushes when A=1. Its rightward flux is

```
f_1(t) = A(t)-B'(t).
```

Nevertheless the coordinates after one full sweep have the small form

```
(A_n x(t))_0 = 2-B(t),
(A_n x(t))_1 = 1+B'(t),
(A_n x(t))_2 = A(t).
```

After gate two, the remaining suffix starts with 1-A'(t), followed by
n-4 ones. Its swept output depends only on the one bit A'(t). Compute
the two constant suffix vectors once and apply a letter homomorphism
to A' for each remaining coordinate. All output coordinates therefore
also have total grammar size O(nr).

The pre-gate occupancies have the same property: they start with
3-B, 1+A, A+[t=T-1], followed by unary functions of A'. The word
A+[t=T-1] is obtained by making the last one of A a two. Thus adding
all pre-gate words still costs only O(nr) rules.

## 3. A factor-count lower bound for the flow

The nonnegative flow code F=n+f_1 is

```
F(t) = n+1  if A(t)=1,
       n-1  if B(t)=1 and A(t)=0,
       n    otherwise.
```

Consider all length-b windows contained in positions 0,...,T-2, avoiding
the final collision. There are T-b such windows. Each contains an
A marker and exactly one B marker. Their distinct symbols determine
the starting time modulo a and modulo b. Since gcd(a,b)=1, these windows
have distinct starting times modulo T and are all different words.

A binary concatenation grammar with s concatenation nodes has at most
s(L-1) distinct factors of length L>=2. To see this, assign each factor
occurrence to the lowest derivation node whose concatenation boundary
it crosses. For any one grammar rule there are only L-1 possible offsets
across that boundary, and each offset determines the factor. Reusing a
rule cannot add new factors at the same offset.

Consequently every grammar generating F has

```
s >= ceil((T-b)/(b-1)) = ceil((a^2-1)/a) = a = 2^r.
```

This lower bound applies even when the flow grammar shares nodes with
all coordinate grammars, since every node reachable from its root still
belongs to a grammar for F. The same word is the zero_flux_lower slack
of gate one: its pre-occupancy is never zero, so that slack equals F.
Thus the existing certificate format necessarily pays the exponential
size for this example. The obstruction already affects a linear
combination of two short words, A-B', not just nonlinear gate evaluation.

Even nonnegative pointwise addition has this obstruction. The binary
words A and 1-B' both have O(r)-size grammars, while their sum is
F-(n-1). A unary relabeling of its three letters recovers F, preserving
grammar size. Thus its grammar also needs at least 2^r concatenations.

Allowing ordinary run-length rules X=Y^m does not avoid the exponential
bound. Binary powering expands such a rule into O(log m) concatenations.
All reachable nonempty words have length at most n+T, with log(n+T)=O(r),
so a run-length grammar still needs Omega(2^r/r) rules. Charging binary
exponent encodings gives an Omega(2^r) description-bit lower bound up to
the constant-factor conversion to concatenation rules.

## 4. Root anchoring and the Catalan horizon do not remove the example

If desired, prepend the n-row expansion prefix

```
P_n(t) = (n-t,1^t,0^(n-t-1)),       0<=t<n.
```

This costs O(n^2) explicit symbols per family of coordinate words.
The concatenated candidate begins at R_n and its head takes value n
exactly once. It contains the all-ones state, so every prefix surplus
attains zero somewhere in the supplied word. Its duration n+T is at
most C_n: root concatenations give C_n>=2^(n-1)=8a^2, while n+T<=8a^2.
The same flow factor lower bound persists in the suffix.

The candidate still fails temporal sweep consistency. No canonical-orbit
lower bound or erodibility promise is inferred from these conditions.
Root anchoring is included only to exclude a repair using these cheap
preliminary checks alone.

## 5. What the obstruction changes

The missing synthesis theorem cannot assert that short coordinate and
pre-gate words automatically yield short ordinary flow/slack grammars.
A general constructor that materializes those words has an exponential
output-size obstruction already for one gate. Canonical-specific
structure, rejection before materialization, or a richer representation
is necessary.

The obstructing flow itself has a tiny arithmetic description n+A-B',
using two modular pulses. Its polynomial fingerprint is also cheap by
linearity. The unresolved work in such a richer format is certifying
pointwise ranges and gate conditions without materializing their values.
Exact counting of local combinations of modular pulses is a concrete
next route: intersections are single congruences computable by the
generalized Chinese remainder algorithm. Any proposed construction must
charge the number of simultaneous modular tests in each proof obligation,
as well as the size and construction cost of the expressions.

The [exact modular pulse filter](modular-pulse-filters.md) now implements
that arithmetic check. It counts all truth patterns of k supplied pulse
tests by CRT intersections and subset inversion in 2^k polynomial work.
The same note gives a sufficient local dependency condition for a future
deterministic subexponential canonical certificate checker. Its missing
canonical representation and constructor are explicit.

## 6. Reproducible checks

[flow_grammar_obstruction.py](flow_grammar_obstruction.py) builds the
coordinate, swept-coordinate, and pre-gate grammars using only unary
letter maps, concatenations, and binary repetitions. It never builds the
large flow grammar. The [audit](flow_grammar_audit.py) records source hashes
and construction costs in [its results](results/flow-grammar-obstruction.json).

All rows and gate traces are checked explicitly at r=1,...,5. Distinct
length-b factors are counted directly at r=1,...,6. Larger instances
use the four-case arithmetic proof and exact CRT truth counts, together
with grammar random-access checks at each case and the root anchor.

| r | Width n | All allocated input/output/pre-gate grammar nodes | Proved minimum flow concatenations |
| ---: | ---: | ---: | ---: |
| 8 | 20 | 402 | 256 |
| 16 | 36 | 760 | 65,536 |
| 32 | 68 | 1,478 | 4,294,967,296 |
| 64 | 132 | 2,916 | 18,446,744,073,709,551,616 |
| 128 | 260 | 5,794 | 340,282,366,920,938,463,463,374,607,431,768,211,456 |

For every large example the arithmetic sweep formula passes exactly
over the entire T-position interval. The separate temporal consistency
check rejects the rows as a trajectory. The false no-coincidence claim
has exactly one counterexample, found at T-1 without a time scan.
Seven new tests bring the related suite to 63 passing tests.
