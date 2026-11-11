# Erodibility does not make exact sweep-power transducers small

**Theorem.** For every r>=1 and 5r+9<=k<=8r+16, at every width n>=4r+10,
any deterministic subsequential transducer computing A_n^k on all
erodible Catalan inputs with chi=eta=0 needs at least **2^r states**.
Arbitrary output delay, transition emissions, and terminal emissions are
allowed. The machine may depend on n and k.

In particular, taking r=floor((n-10)/4) gives an exponential explicit
state bound at a power k=Theta(n). The interval of exponents also gives
a direct repeated-squaring consequence. For every n>=16, let k be the
largest power of two not exceeding n and put r=floor((k-9)/5). Then

    4r+10 <= (4k+14)/5 <= k <= n,
    5r+9 <= k <= 5r+13 <= 8r+16.

The compiled dyadic power therefore needs at least

    2^floor((k-9)/5) >= 2^(n/10-3)

states. Thus a universal deterministic repeated-squaring table already
has exponential size by a dyadic exponent linear in n, even on this
invariant erodible domain. This closes the erodible-domain escape
for the preceding [deterministic power-compilation theorem](binary-sweep-transducer.md).
It does not bound arbitrary computation time: these powers can be
evaluated literally in O(n^2) gates. Nor does it establish a bound for a
canonical-only solver or the first-deletion endpoint map. The separate
[erodible spatial-rank theorem](erodible-power-rank.md) now handles
linear representations of the powered relation using a common root
completion; the deterministic argument here alone does not imply it. A separate
[event-selection theorem](erodible-event-obstruction.md) now covers the
unparameterized first-deletion map on erodible inputs. The later
[erodible event-rank theorem](erodible-event-rank.md) separately rules out
small spatial linear first-event relations, even with the clock supplied.

The construction uses erodibility directly, through reverse erasure
steps. It does not apply the earlier guard and then assume that its
shielded core disappears. Every individual witness has polynomial
construction cost and an explicit erodibility certificate.

## 1. Two reversible construction steps

Write I=A^-1 and define B(x)=I(x||1). If x is erodible, both I(x)
and B(x) are erodible, by the proved invariance of the erasure core
under A and append-one. Moreover,

    G(B(x)) = x,
    G(I(x)) = x whenever x_last=0.                         (1)

Thus B adds one deletion when its construction is reversed under G.
An I step taken from a state ending in zero adds one idle sweep.

Start with the fixed seed

    s=(1,3,0,0,1,1,1)=U_7=A^-7 R_7.

It has both root colors zero, ends in two ones, and empties in seven
consecutive G deletions. For any x ending in two ones, define

    T_0(x)=B^4(x),
    T_1(x)=B^3 I B(x).                                    (2)

Both add four coordinates and preserve the ending `11`. This follows
from the inverse gates, without an erasure-orbit search. B sends the
last-two-cell patterns

    11 -> 10 -> 01 -> 20 -> 11.

After the first B in T_1, the state ends in `10`. I is then an allowed
idle reverse step, and leaves a suffix `00` or `10`. Either suffix goes
under the remaining three B steps to `01`, then `20`, then `11`.

By (1), the leading G deletion words of T_0(x) and T_1(x) are respectively

    1111,     11101,                                      (3)

after which the process is exactly at x. Here one means a deletion and
zero an idle sweep. The two words are prefix-free. Therefore applying
r choices in (2) to s gives 2^r distinct states x_sigma, each of width
4r+7. Their complete G words are the r chosen blocks in reverse
construction order, followed by `1^7`. In particular,

    H(x_sigma)=4r+7+number_of_1_choices <= 5r+7.

All states remain erodible and have chi=eta=0: every construction step
is an inverse sweep or an append-one at width at least seven.

## 2. Two common completions inside the promised domain

For each signature, put

    y_sigma=I B(x_sigma)=A^-2(x_sigma||1).

Since B(x_sigma) ends in zero, its complete G word is

    01, followed by the complete G word of x_sigma.         (4)

Thus y_sigma has width m=4r+8, first deletion time two, and erasure time
at most 5r+9<=k. In particular `(A y_sigma)_last=0`.

Use these two fixed completions, at the same width m+2:

    u_(sigma,0)=y_sigma||1||1,
    u_(sigma,1)=y_sigma||2||0.                              (5)

The first is erodible by append-one closure. For the second, the last
zero of A y_sigma makes the boundary inverse gate inert, giving

    y_sigma||2||0 = A^-1((A y_sigma)||1||1).                (6)

This proves its erodibility too. Both retain chi=eta=0. Appending any
common number p of ones preserves these promises and supplies every
larger width n=4r+10+p.

The linear erasure bound above concerns y_sigma. It is not a bound for
the completed inputs (5). For example, the r=1 zero-choice prefix
empties in 13 sweeps, while its `11` completion takes 49. The proof of
membership uses (6), not a fast erasure classifier or an unproved bound.

## 3. The emitted prefix is independent of the signature

Use the established binary Dyck encoding W and four-state transducer
with states N,T,S,R. Recall that after reading a complete W(z):

* If the sweep does not delete, the emitted word is W(Gz) and the
  machine is in N.
* If it deletes, the emitted word is W(Gz) followed by one binary `1`,
  and the machine is in R.

For a subsequent run of a binary ones, a deletion layer therefore sends

    W(z)1^a -> W(Gz)1^(a+1), with final state R.

A nondeletion layer with a>=2 instead sends

    W(z)1^a -> W(Gz)1^(a-1), with final state S.

The first layer of (4) is a special nondeletion at a=0: it leaves a=0
and has final state N. The next layer deletes, giving a=1 and state R.
The following layers start with at least three more deletions. Every
later idle in (3) is preceded by three deletions and followed by another
deletion. Consequently every remaining nondeletion layer has a>=2.
After the state empties, the remaining layers just reduce the run of
ones by one each. Since k<=8r+16=2m, the final run is still positive,
so each of these additional layers also has at least two incoming ones.

At depth k all m coordinates of y_sigma have been deleted. Exactly one
nondeletion layer, the first, consumed no boundary one. Hence feeding
the input prefix W(y_sigma) through the k-layer cascade gives

    emitted word = 1^a,       a=2m-k+1>=1,
    configuration = (N,R,q_3,...,q_k),  q_i in {S,R}.       (7)

This follows from the explicit G word, not a guess that erodibility
alone makes every finite cascade configuration simple.

The binary suffixes in (5) are `1010` and `1100`. Their first two
symbols each emit exactly one binary `1` through (7), leaving the first
layer in R and S respectively; the later layers remain in {S,R}.
Their third symbols are `1` and `0`. The former emits a `1` through
every remaining layer. The latter emits a word starting with `0` through
every remaining layer. Thus the two complete powered outputs have
longest common prefix exactly

    ell=a+1=8r+18-k,

which is 3r+9 at the smallest allowed k. This prefix is `1^ell`,
independent of sigma. Appended common ones
cannot change this already emitted disagreement.

The first completed inputs in (5) are distinct. A^k is a permutation,
so their complete outputs are distinct. Since their length-ell prefixes
are identical, their output suffixes starting at ell are pairwise distinct.

## 4. Arbitrary emission delay does not remove the state bound

Feed the 2^r equal-length prefixes W(y_sigma), of length 8r+16, to a
proposed deterministic subsequential transducer. Suppose two prefixes
reach the same machine state. On the two common remaining input strings
`1010(10)^p` and `1100(10)^p`, their residual outputs v_0 and v_1 must
then agree, including all terminal emissions.

Let e_sigma be what the machine has already emitted. The proved common
prefix length gives

    ell = length(e_sigma) + lcp(v_0,v_1).

Thus both emitted words have the same length. Both are prefixes of the
fixed word `1^ell`, so they are identical. The complete output on the
first completion would then also be identical, contradicting the
distinctness proved above. Every prefix must reach a different state.

This argument allows delayed output, final output strings, and machines
chosen separately for every width and exponent. It makes no assumption
that an explicit k-layer cascade is already minimal.

It also gives the same bound for deterministic transducers whose input
and output symbols are whole physical occupancies. The two outputs have
different heads, so their common prefix in that alphabet is empty.
Nothing can be emitted after the common input prefix y_sigma; equal
machine states would give equal complete first-completion outputs.
This physical-cell deterministic conclusion does not extend the separate
binary spatial-rank proof to a different tensor ordering.

## 5. Exact verification and consequence for counting

The [audit](erodible_power_obstruction.py) saves
[certificates](results/erodible-power-obstruction.json) for every signature
through r=10 at the smallest exponent, with padding and maximum-exponent
controls, full dyadic-power controls at k=16,32,64, and individual r=64
and r=128 witnesses. It independently replays ordinary physical powers, G deletion
words, and the boundary identity (6), then checks the binary cascade
configuration and the two output residuals. Constructor inverse sweeps,
physical powers, prefix erasure, and membership-identity work are charged.
Enumerating all small signatures is verification, not a proposed counter.

Tests also check the tail construction on every small Catalan parent
ending in two ones, classify both completed inputs independently through
r=3, and compare their powers with a separate in-place sweep. The seed,
padding, larger individual witnesses, and the distinction between prefix
and completed-input erasure times have separate checks.

```sh
python erodible_power_obstruction.py results/erodible-power-obstruction.json
python -m unittest test_erodible_power_obstruction test_binary_sweep_transducer test_eroding_prefix
```

A universal exact deterministic power compiler cannot evade exponential
state growth merely by promising erodibility and the known root colors.
An implicit nonlinear composition rule, a different representation, or
a further proved restriction covering the actual auxiliary jobs is still
possible. No canonical-only or scalar counting lower bound follows.
The first-deletion guard theorem is not automatically strengthened by
this result: its guard can destroy erodibility, and its stopping-event
interface is different from the fixed powers proved hard here.
The later [event-rank construction](erodible-event-rank.md) uses two
erodibility-preserving root suffixes to obtain a known-clock event
relation bound, without using the earlier universal guard.

## 6. The original finite first-deletion follow-up

**Later status.** The [two-short-completion construction](erodible-event-obstruction.md)
now proves an all-width erodible state bound for the unparameterized
first-event selector. The specific injectivity question below remains
open, but is no longer needed for that obstruction. A further proof here
should justify a stronger clock interface or useful implicit evaluation,
not repeat the newly settled selector bound.

The same pairs (5) give finite first-deletion endpoint certificates. Let
D remove the terminal one at the first positive event. For each sigma,
compute D(u_(sigma,0)) and D(u_(sigma,1)), encode them, and remove their
longest common binary prefix from both words. The resulting ordered pair
is an invariant of the transducer state after W(y_sigma): if the machine
had emitted e, the complete outputs are e v_0 and e v_1, and removing
their common prefix leaves exactly the normalized pair from v_0,v_1.
This remains true when the common-prefix length varies with sigma.

Consequently, distinct normalized pairs force distinct machine states.
The exact audit finds 2^r distinct pairs for every r=1,...,12. It therefore
certifies, for example, at least 4096 states for a deterministic first-event
endpoint transducer on the erodible joint-color domain at width 58.
This is a finite certificate, not an exponential all-width theorem.

All second-completion waits are one, as follows directly from (6).
In the audited first completions the wait is always H(y_sigma)+m+1;
this formula too is currently an observation. The physical first events
and endpoints are explicitly replayed and charged.

The missing step is an all-r proof that these normalized pairs are
distinct, or another explicit erodible witness family with that property.
The fixed-power proof above cannot simply be reused: from r=6 onward,
some first-event output pairs have a common prefix containing zeros,
and the common-prefix lengths vary. The artifact retains the first such
case. A proof that assumes a fixed all-one prefix would be invalid.
These completed inputs already satisfy the erodible promise, so this
route avoids the earlier guard's shielded-core problem.
