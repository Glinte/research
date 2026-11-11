# Uniform all-one erasure plateaus from a unary cascade certificate

Let G sweep a Catalan state and remove its final coordinate if the swept
coordinate is one. Write O_n=1^n and let H(x) be the time to empty under G.
Every O_n is erodible by the established
[core-invariant theorem](eroding-prefix-invariant.md).

**Theorem.** There are explicit Catalan words X of width 24 and B of
width 32 such that, for every h>=1 and 0<=r<32,

    G^475(O_(32h+r)) = X || B^(h-1).                         (1)

Consequently, at every width n>=32,

    H(O_n) = H(O_(32 floor(n/32))).                         (2)

This is an identity at all widths, not an extrapolation from a bounded
table of erasure times. It proves blocks of 32 equal values arbitrarily
far out in the sequence. It does not compute the unknown values at
multiples of 32. The stronger proposal that H(O_n) depends only on
floor(log_2 n) is now [disproved at n=224](erasure-front-counterexample.md).
The ordinary canonical period is not the erasure time.

The explicit words, written as coordinate lists, are

    X = (2,0,4,0,0,1,1,0, 2,0,4,0,0,1,1,0,
         4,0,0,1,1,1,1,0),
    B = (10,0,0,0,0,0,0,0,0,1,7,0,0,0,2,0,
         0,0,0,3,1,0,2,0,0,0,2,0,2,1,1,0).

The earlier merging pattern also has an all-width form. Put

    D = (10,0,0,0,0,0,0,0,0,0,4,0,0,1,1,0).

Then, including n=0,

    G^23(O_n) = D^floor(n/16).                             (3)

For n>=16 this gives blocks of 16 equal erasure times. Equation (1)
strengthens the conclusion to 32-cell blocks from width 32 onward,
after the known sixteen-cell kernel has ceased descending monotonically.

## 1. Extract an erasure endpoint without terminal flushing

Use the existing [four-state binary sweep](binary-sweep-transducer.md).
Its states N,T,S,R have these transitions, written (output,next state):

| State | Input 0 | Input 1 |
| --- | --- | --- |
| N | (0,N) | (empty,T) |
| T | (1,R) | (1,S) |
| S | (0,T) | (1,S) |
| R | (00,N) | (1,R) |

Encode a Catalan state by W(x)=1^x_0 0 ... 1^x_(n-1) 0. On an infinite
one tail, the established boundary identity is

    F_infinity(W(x) 1^infinity) = W(G(x)) 1^infinity.       (4)

Compose t copies of this transducer, initialized at N^t. Feed only the
finite word (10)^n, and let Y_t(n) be the emitted word. Do not perform
any finite-word terminal operation. From any state, reading ones emits
only ones or nothing. The omitted infinite input tail therefore cannot
produce any zero, in any layer. Applying (4) t times shows that

    W(G^t(O_n)) = Y_t(n) with all trailing ones removed.    (5)

An output with no zero decodes to the empty state. This is why equality
of the raw emitted words is unnecessary: different numbers of trailing
ones represent the same finite erasure endpoint.

## 2. A finite certificate proves an identity at every width

Regard the two-bit input 10 as one letter. A depth-t cascade has a finite
configuration set {N,T,S,R}^t. Starting from N^t, its configurations after
n such letters form a deterministic unary walk. If configurations repeat
at indices mu and mu+d, all subsequent configurations and emitted words
repeat with period d. If P is the raw output through mu letters, B_bit
the output during the following d letters, and C_r the output in the
first r letters of that loop, then

    Y_t(mu+qd+r) = P B_bit^q C_r,
    q>=0, 0<=r<d.                                         (6)

This is a finite-state proof of an infinite family, not a guess about
unseen widths. It requires replaying and checking the finite unary walk,
including equality of the complete cascade configurations at its two
loop endpoints.

In the useful special case where P=W(X), B_bit=W(B), and every C_r
consists entirely of ones, equations (5)--(6) give

    G^t(O_(mu+qd+r)) = X || B^q.                           (7)

If this state is nonempty, the first erasure times agree as well. A
trajectory cannot have emptied earlier and subsequently become nonempty.
Hence H(O_(mu+qd+r))=t+H(X||B^q).

## 3. The two finite certificates

For t=23, the configuration returns to N^23 after exactly 16 input
letters. The only nonempty outputs within that loop are:

| Input letter index | Emitted bits |
| ---: | --- |
| 8 | 11111111 |
| 16 | 110000000000111100010100 |

Their concatenation is W(D). Before letter 16 the output consists only
of ones, which disappear in (5). Thus (3) holds for every n.

For t=475, the first repeated configuration occurs at indices 32 and
64. The output through letter 32 is exactly W(X). Before letter 32
there is no zero. In the following 32-letter loop, the only nonempty
outputs are:

| Input letter index | Emitted bits |
| ---: | --- |
| 48 | 11111111 |
| 64 | 11000000000101111111000011000001110100110000110011010100 |

Their concatenation is W(B). Every proper prefix of the loop emits only
ones. Equation (7), with mu=d=32 and q=h-1, proves (1). X is nonempty,
so it also proves (2). Checking these records entails only 64 input
letters in a 475-layer cascade. The layer transitions are the four
explicit rows in Section 1; no ordinary canonical orbit is supplied as
an oracle.

## 4. Construction cost and relation to the counting problem

For a general supplied t, discover the unary walk up to an explicit
input-letter cap. Cap exhaustion is inconclusive. If the first repeat
occurs after L letters, the implementation stores at most L+1 depth-t
configurations and performs tL layer dispatches. Each layer, started at
N, has nonnegative output lag. Over all L letters it therefore receives
at most 2L bits. Total binary transitions are at most 2tL. State storage
is O(t(L+1)), besides dictionary and integer bookkeeping.

There is no useful general bound on L proved here beyond L<=4^t.
Nor is there a fast method to discover a large time t with a useful
certificate. The construction is charged and explicitly capped; it is
not a free compiled power table.

The later [dyadic cascade theorem](unary-dyadic-periods.md) improves
this generic bound to L<=5*2^(t-1)-1 for t>=1, and proves that every
eventual unary period divides 2^t. The bound remains exponential in t
and does not establish a dyadic law for first-erasure times.

Once the certificate for (1) is checked, a width given in binary yields
its exact endpoint as X, B, and the repetition count floor(n/32)-1,
using integer division and constant stored coordinate words. It yields
the exact number of erased coordinates too: n-|X B^(h-1)|=r+8.
Materializing the endpoint still costs its output length. This is a
compact endpoint calculation after a fixed 475-step interval, not a
complete long-time erasure algorithm.

The canonical connection is through the proved stopped-sweep embedding:
the stopped absorption time from O_(n+1) equals H(O_n). Thus (2) also
proves all-width plateaus for those genuine canonical stopped entrances.
The endpoint version is explicit as well. With P the stopped sweep and
R_k=(k,0^(k-1)), for h>=1 and 0<=r<32 it gives

    P_(32h+r+1)^475 O_(32h+r+1)
      = X || B^(h-1) || R_(r+9).                          (8)

Indeed O_(n+1)=D_(n+1)(O_n), and the surviving erasure prefix in (1)
has width 32h-8. The pile therefore has size n+1-(32h-8)=r+9.
For ordinary roots, H(R_(n+1))=n+H(O_n), so their erasure times grow
with slope one within each of these 32-cell blocks. Neither identity
converts H into p_n or the physical pulse count.

A useful next question is whether these coalescence certificates admit
a transformation that produces the next scale with controlled cost.
The [subsequent counterexample](erasure-front-counterexample.md) shows
that such a transformation must account for the moving boundary:
H(O_223)=439773, while H(O_224)>=20000172, within the same dyadic band.
Merely constructing longer depth-t cascades would retain a cost proportional
to the time parameter and is not the missing subexponential counter.

## 5. Implementation and independent checks

The [constructor](all_one_erasure.py) discovers a unary loop with an
explicit letter cap, returns its complete emission record and loop
configuration, and computes compressed endpoints at any width. A
separate verifier replays those records using the existing cascade
implementation. It rejects changed emissions, incorrect loop states,
and incorrect loop indices. The plateau rule is exposed only when
the finite sufficient conditions in Section 2 hold. In particular a
periodic unary walk alone is not treated as a plateau certificate.

The [saved audit](results/all-one-erasure-plateaus.json) contains full
certificates at times 1,3,9,23,475. Their construction uses 61,204 binary
transitions, 30,854 layer dispatches, and 94 stored configurations in
total. The t=475 certificate alone uses 60,296 transitions, 30,400 layer
dispatches and 64 configurations. Independent certificate replay is
charged separately, with the explicit binary-transition upper bound
from Section 4.

Independent in-place occupancy gates check 645 endpoints at widths
0--128 and those five times, using 53,518 nonempty erasure sweeps and
3,379,926 gates. Empty-state identity steps are not counted as sweeps.
Separate literal runs give H(D)=428 and H(X)=1848, and independently
reproduce H(O_16)=451 and H(O_32)=2323. Consequently the entire intervals
16--31 and 32--63 have erasure times 451 and 2323, respectively.
The costs of those four additional runs are retained in the audit.

For n=10^100+17, the constructor returns the exact 475-step endpoint
using X, B, and a repetition count, without materialization. It has
width n-25; exactly 25 coordinates have been erased. This example uses
the already charged fixed-time certificate and makes no claim about
the time to empty that enormous endpoint.

Seven new tests cover general fixed-time endpoints, the missing terminal
flush, the two uniform formulas, hitting-time controls, enormous widths,
tampered certificates, and incomplete or invalid inputs. Together with
the existing erasure and binary-transducer tests, all 18 tests pass.

```sh
python -m unittest test_all_one_erasure test_eroding_prefix test_binary_sweep_transducer
python all_one_erasure_audit.py results/all-one-erasure-plateaus.json
```
