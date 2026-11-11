# A four-state binary sweep, and an exponential obstruction to compiling powers

**Theorem.** Let k>=1 and n>=7k+2. Any deterministic subsequential
transducer which computes A_n^k on every Catalan input of width n, in the
binary encoding below, has at least **2^k internal states**.

The transducer may depend on n and k, delay output arbitrarily, emit
arbitrary finite words on transitions, and have terminal outputs. It need
not recognize or behave correctly on other inputs. The bound therefore
applies even with valid Catalan input promised and the width supplied.

One sweep has an exact four-state representation. Flattening its powers
into a single explicit deterministic transition table nevertheless requires
exponential size once the exponent is a fixed fraction of n. This is an
unconditional obstruction to that compilation method, independent of the
unknown growth of the canonical period. It is **not** a general counting
lower bound: the k-machine cascade itself remains an O(k)-size implicit
circuit, and canonical-only algorithms are outside the theorem.

The [erodible-domain follow-up](erodible-power-obstruction.md) now proves
an exponential deterministic state bound even when c=chi=eta=0 is
promised. For 5r+9<=k<=8r+16 and n>=4r+10 it needs at least 2^r states.
At the largest dyadic power k<=n this is at least 2^(n/10-3), directly
covering a repeated-squaring stage. Its reverse-erasure witnesses avoid
the nonerodible guards, and still permit arbitrary delayed emissions.
This does not extend the spatial-rank or stopping-event theorem below
to the erodible domain.

The separate [erodible event-selection theorem](erodible-event-obstruction.md)
does cover an unparameterized first-deletion endpoint table at every
width, using clocks one and two. It is an explicit-state obstruction
caused by selecting the clock after reading the input. The known-clock
erodible stopping-event interface remains open.

The [spatial-rank follow-up](binary-power-rank.md) extends the obstruction
to exact linear compression of the powered input/output relation. At
n>=8k+2 it constructs a Catalan-only identity submatrix of size
binomial(k,floor(k/2)), forcing exponential matrix-product bond dimension
over every field. It also leaves nonlinear implicit evaluation open.

The [first-deletion follow-up](first-deletion-obstruction.md) transfers
both compilation bounds to a single event endpoint. A linear-width
guard and timer give an exactly known deletion time while retaining an
arbitrary powered sweep in the endpoint. It still concerns general
inputs, not the canonical-only or erodible-only restrictions.

## 1. The binary embedding

For a finite occupancy composition a=(a_0,...,a_z), use the word

    V(a) = 1^a_0 0 1^a_1 0 ... 0 1^a_z.

The zeros are separators; the final run is included even when empty.
Every binary word has a unique such composition. The ordinary sweep
permutes compositions of fixed length and mass, since each local gate
is invertible. Consequently the induced finite-word map F is a permutation
of binary words of each length and weight.

The following subsequential transducer computes F. Start in N; each entry
gives `(emitted word, next state)`.

| State | Read 0 | Read 1 | Terminal output |
| --- | --- | --- | --- |
| N | (0,N) | (empty,T) | empty |
| T | (1,R) | (1,S) | 1 |
| S | (0,T) | (1,S) | 1 |
| R | (00,N) | (1,R) | 0 |

Here is a run-based proof. At an ordinary cell boundary N, an empty cell
emits its separator and leaves N. A cell of occupancy one enters R after
reading `10`; the next run of b ones is copied after the already emitted
one, and its separator emits `00`. This implements `(1,b)->(b+1,0)` and
the subsequent inert gate out of the zero. At the end of the word, R's
terminal zero gives the same pair without a following separator.
For occupancy a>=2, the transducer emits `1^(a-1)0` and enters T. This
records the unit added to the next cell. In T, a positive next occupancy b
emits `1^b0` and retains T; an empty one enters the preceding merge case.
The terminal outputs restore the unfinished last run. These cases cover
every composition, including zeros and arbitrary total mass.

For a Catalan state x in C_n, encode

    W(x) = V(x_0,...,x_(n-1),0) = 1^x_0 0 ... 1^x_(n-1) 0.

These are exactly the Dyck words of length 2n, with 1 an up-step. The
composition adds one zero cell. After A_n, the last Catalan coordinate is
at most one, so its extra gate with zero is inert. Therefore

    F(W(x)) = W(A_n x).

The map is not a synchronous invertible Mealy automaton on binary strings.
The variable output lengths and terminal outputs are part of its definition.

## 2. Cascades, reset, and an injective response

Compose k copies in a cascade, each receiving the previous copy's emitted
word. Terminal outputs must also pass through all subsequent copies. Let
Q=(q_1,...,q_k) be its internal configuration.

The output lag is ell(N)=0 and ell(T)=ell(S)=ell(R)=1. Each transition
satisfies

    emitted length = 1 + ell(before) - ell(after).

Thus a cascade started at N^k and ending in {S,R}^k has emitted exactly
`input length - k` bits. Feeding zeros to any single state resets it to N
within three input symbols. For m>=3 its response has at least m-2
trailing zeros. Induction through the cascade proves that `0^(3k)` resets
every configuration to N^k.

For sigma in {S,R}^k, feed `0^(3k+1)`. Call the emitted word Z_sigma.
The final configuration is N^k and every Z_sigma has length 4k+1.
**The 2^k words Z_sigma are distinct.** The following argument proves this
for all k, without enumerating them.

Extend the transducer to eventually-zero infinite streams, omitting the
terminal operation. Its N action F_infinity is injective on this domain:
truncate two streams after a common sufficiently long zero tail. Both
machines have reset to N, and equality of their outputs would contradict
the finite composition permutation.

Write F_q for the stream action with initial state q. Directly from the
first two transitions,

    F_infinity(11 w) = 1 F_S(w),
    F_infinity(10 w) = 1 F_R(w).

If two k-fold S/R cascades have the same response to `0^infinity`, prepend
one output bit and use injectivity of F_infinity. Their last states must
agree, and the responses of the first k-1 layers agree. Induction recovers
every state of sigma. Reset makes the finite Z_sigma sufficient to
distinguish these infinite responses.

## 3. Construct every S/R configuration in polynomial work

Let F^-1 be the inverse finite-word permutation, computed by decoding the
composition and executing inverse gates from right to left. Construct a
control word u_sigma as follows:

    u_empty = 1
    u_(S tau) = F^-1(u_tau) 1
    u_(R tau) = F^-1(u_tau 0) 1.

Every u_tau ends in 1. A finite output ending in 1 can have final raw state
only T or S. Appending an input 1 sends either to S and makes the raw
output exactly u_tau. A finite output ending in `10` has final raw state
R: terminal T/S would end in 1, and reaching N after any 1 has been read
requires an emitted `00`, after which an N-ending output still ends in at
least two zeros. Appending input 1 leaves R and emits u_tau followed by 1.

The extra 1 has no effect on downstream S/R states: both copy it and
remain unchanged. Induction proves that u_sigma takes the N^k cascade to
exactly sigma. Since F^-1 preserves length and weight, if r is the number
of R entries,

    |u_sigma| = k+1+r,    ones(u_sigma)=k+1,    zeros(u_sigma)=r.

The constructor takes k inverse sweeps on O(k)-length compositions, hence
polynomial work for one supplied signature. It does not build a catalogue
of 2^k states.

## 4. Equal-length Catalan prefixes and common completions

For every sigma in {S,R}^k, define

    U_sigma = 1^(6k) 0^(4k-r) u_sigma,
    h = 3k+1,
    v_0 = 0^h 10,
    v_1 = 1 0^(h+1).

The initial ones take the cascade to S^k. The following zero block has
length at least 3k and resets it to N^k. The control word then produces
sigma. All U_sigma have the same length 11k+1, the same number 7k+1 of
ones, and the same height h. They are nonnegative prefixes: even before
the control word their height is at least 2k+r, while that word has only
r zeros. Both U_sigma v_0 and U_sigma v_1 are therefore Dyck words of
width n_0=7k+2.

Let O_sigma be the output already emitted after U_sigma by the cascade.
Every O_sigma has length 10k+1. After v_0, the residual output begins with
Z_sigma and hence with 0. After v_1, it begins with 1, since all S/R states
copy that initial bit. Thus the longest common prefix of the two complete
outputs is exactly O_sigma. The residual outputs for v_0 are pairwise
distinct, because their equal-length prefixes Z_sigma are distinct.

For any larger fixed n, append `(10)^(n-n_0)` to both common completions.
This preserves Dyck validity, the first residual bits, and their distinct
Z_sigma prefixes. The witnesses therefore apply at every n>=7k+2.

## 5. Why output delay cannot remove the lower bound

Consider any proposed deterministic subsequential transducer computing
A_n^k correctly on all of C_n. Suppose two distinct witness prefixes
U_sigma and U_tau leave it in the same internal state q. Let E_sigma and
E_tau be what it has emitted so far, and G_0,G_1 its future outputs from q
on the two common completions, including any terminal outputs. Then

    output(U_sigma v_i) = E_sigma G_i,
    output(U_tau   v_i) = E_tau   G_i.

Let G_* be the longest common prefix of G_0 and G_1. By the preceding
section, `O_sigma=E_sigma G_*` and `O_tau=E_tau G_*`. Removing these common
prefixes leaves the same normalized future outputs for sigma and tau.
This contradicts their distinct residual outputs on v_0.

All 2^k prefixes must therefore reach distinct internal states. This proof
permits arbitrary output delay and output words; it does not assume that
the proposed implementation uses our cascade states or our emission timing.

## 6. Consequence for compiled binary powers

At k=floor((n-2)/7), the required state table is exponential in n. In a
binary-squaring scheme, the largest power of two k<=(n-2)/7 is greater
than (n-2)/14, so one of the powers reached after O(log n) squarings
already requires more than `2^((n-2)/14)` states.

Consequently a method that materializes a universally correct deterministic
one-pass binary transducer for every successive doubled power cannot have
subexponential construction cost. This applies on the promised fixed-width
Catalan domain; enlarging the domain to arbitrary words is not responsible
for the lower bound. The endpoint alone forces it, without clock or
midpoint complications.

This does not rule out a compact *implicit* cascade or other circuit, an
algebraic way to evaluate such a circuit quickly, multiple passes, random
access to the input, a different encoding, or specialization to the root
cycle. Evaluating k sweeps literally is only polynomial for k=O(n), so
the theorem is about explicit compilation size, not inherent evaluation
time. No exponential lower bound on p_n is used or obtained. The original
subexponential pulse-counting objective remains open.

## 7. Independent checks

The [implementation](binary_sweep_transducer.py) compares the four-state
machine with literal reversible composition gates on all 8191 binary words
through length 12, and with Catalan sweeps on all 23713 states through
width 10. It constructs every S/R witness through k=10, verifies its common
prefix lengths, reset, Dyck completions, and distinct zero responses, and
compares both complete powered outputs with k literal physical sweeps.
This covers 2046 witnesses and 4092 physical power comparisons.

Three individual witnesses of lengths 64, 128, and 128 exercise the
constructor without enumerating their families. Their physical widths are
450 and 898; the certified table bounds are 2^64 and 2^128. A separate
focused test checks all 4^k initial configurations through k=5 for reset,
terminal propagation in cascades, and padding to larger fixed widths.

```sh
python binary_sweep_transducer.py results/binary-sweep-transducer.json
python -m unittest test_binary_sweep_transducer
```

The all-width lower bound comes from the construction and cancellation
proof above. The finite checks are independent implementation controls,
not an extrapolation of observed machine sizes.
