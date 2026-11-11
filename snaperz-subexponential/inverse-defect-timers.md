# A parity-controlled inverse timer with an exact endpoint transformation

An arbitrary Catalan prefix can precede the timer in this note. A single
bit decides whether its next terminal-one event has the explicit clock
given below or is strictly later. On the successful branch an exact
composition of growing inverse-prefix maps constructs the endpoint too.

A consequence for section returns is the all-parameter identity

    q((2,0)^k || 1^L) = 4k+2L-1,       k>=1, L>=3.        (1)

This extends the previously proved two-root case q(R_2 R_2 1^L)=2L+7.
The scalar query uses arithmetic on k,L without expanding the state.
The endpoint constructor is polynomial and fully charged. These are
linear-duration intervals, not a subexponential canonical counter.

Implementation: [inverse_defect_timer.py](inverse_defect_timer.py).
Tests: [test_inverse_defect_timer.py](test_inverse_defect_timer.py).

## 1. The timer and its one-bit test

Write I=A^-1 and B(u)=I(u||1). The empty word is a Catalan state, with
terminal bit defined to be zero. For a Catalan prefix u, m>=0 and L>=3,
put q=m+L and define the balanced suffix

    D_(m,L) = (q-1, 0^m, 1, 0^(L-2)),
    x = u || D_(m,L).

The suffix has width and mass q. Its extra singleton is at position
m+1, using zero-based positions inside the suffix. The last cell is
zero, so positive-time and time-zero first-event conventions agree.
Let b(u) be the prefix terminal bit and set

    delta = (b(u)+m) mod 2.

**Theorem.** The exact state after m+1 inverse sweeps is

    I^(m+1)x = w || (L-delta, 0^(L-1)),
    v = B^m(u),
    w = I(v) + delta e_last.                              (2)

When v is empty, delta=0 and w is empty; no unit-vector operation is
performed. There are no terminal-one visits through this normalization.

If delta=0, the first event is exactly at time q and its endpoint is

    I^q x = B^(L-1)(I(B^m(u))) || 1.                      (3)

The interval contains one positive-time terminal visit and has parity
one. If delta=1, there is no terminal-one event through time q:

    tau(x)>q,                                            (4)

where an infinite wait is permitted. Equation (4) gives a bound, not
the later clock or an endpoint. The theorem makes no erodibility or
canonical-membership assumption about u.

On the zero-deficit branch the erasure core is also preserved:
c(x)=c(u). This follows from (2), invariance under I and B, and the
root-append identity for c(w||R_L). The endpoint still depends on the
whole prefix u. The one-bit clock test does not compress its future
dynamics into one bit.

### Proof of the normalization

Before the travelling pile meets the singleton, the inverse root rule
gives, for 0<=t<=m,

    I^t x = B^t(u) || (q-t-1, 0^(m-t), 1, 0^(L-2)).       (5)

For t<m, the pile is at least L>=3. Its next inverse gate against zero
leaves one unit behind and moves the remainder one cell right. All
earlier gates act exactly as B on the prefix. The singleton and its
following zeros are unchanged. This proves (5) inductively.

At time m the remaining block begins (L-1,1). Its inverse gate changes
this pair to (L,0). The next gate to the left extracts one unit from
that pile exactly when the last cell of v=B^m(u) is positive. Thus
the new prefix is I(v+delta e_last), and the suffix is the root of
mass L-delta in L slots.

For every nonempty Catalan word z, appending one and applying the last
inverse gate gives

    b(B(z)) = 1-b(z).

The same equality holds for empty z. Therefore b(v)=delta as stated.
If b(v)=1, adding one at its last cell leaves that cell positive in
both computations. The final inverse gate has the same left output
and right outputs differing by one. All gates farther left agree,
so I(v+e_last)=I(v)+e_last. Width one is immediate. This proves (2).

### Proof of the clock dichotomy

At all times in (5) the rightmost singleton is still followed by at
least one zero. At normalization the final L-1 coordinates are zero.
Hence there was no earlier terminal-one event.

If delta=0, w is Catalan. The established root-append identity gives

    I^j(w||R_L)=B^j(w)||R_(L-j),       0<=j<=L-1.

The first terminal one is at j=L-1. Adding m+1 gives q=m+L, and the
endpoint is (3).

If delta=1, the suffix is R_(L-1)||0. Its standalone inverse dynamics
keeps its final zero forever. Changes from the left boundary are made
at the first suffix cell after the suffix's internal inverse sweep.
The inverse sweep has radius one, so such a change cannot affect the
last suffix cell during the next L-1 sweeps. Thus the actual last cell
is still zero through total time (m+1)+(L-1)=q, proving (4).

Both outcomes on the unresolved branch occur. For u empty, m=1,L=3,
the source 3010 lies on the silent three-cycle. For u=11,m=0,L=3,
the source 11210 has its first inverse event at time eight, exceeding
the bound three. By comparison u=20,m=0,L=3 has event time three.
The one-bit test must not be turned into an erodibility classifier.

## 2. A whole family of nonminimal section clocks

Take y=(2,0)^k||1^L with k>=1,L>=3, and write n=2k+L.
For 1<=t<=L-1 direct inverse gates give

    I^t y = (t, 1^(2k-1), 2, 1^(L-1-t), 0^t).            (6)

For 0<=j<=2k-1 the next stage is

    I^(L+j)y = (L+j, 1^(2k-1-j), 0^(j+1), 1, 0^(L-2)).  (7)

To check (6), the first sweep changes every 20 to 11 and the start
of the one-run to 21. Each following sweep increases the head by
one, retains the intermediate ones and the central two, and adds
one trailing zero. Once that run is exhausted, its two moves a unit
right and leaves a zero. In (7), each next sweep consumes the last
of the intervening ones into the growing head region; the singleton
and its following zeros stay fixed. These substitutions also verify
the junction between (6) and (7).

At t=n-1, (7) is precisely

    (n-1, 0^(2k), 1, 0^(L-2)) = D_(2k,L).

Every state in (6) and (7) has terminal zero. The timer has empty
prefix and even m=2k, so (3) gives a further n sweeps and the endpoint

    B^(L-1)(I(B^(2k)(empty))) || 1.                       (8)

The total clock is (n-1)+n=2n-1, proving (1). The interval has exactly
one positive-time section visit. All these inputs are erodible, since
they are concatenations of roots; the construction does not assert
that they are canonical.

For k=0 the source is all ones and its clock is 2L-2, so that case
is intentionally excluded. For L=1 or L=2 the ordinary short trailing
run rules apply instead. Omitting these restrictions gives false clocks.

## 3. Construction cost and the scope of the reduction

The scalar timer test reads the prefix and uses one parity test and
an addition. With the prefix promise supplied and its terminal bit
available, it needs only arithmetic on the binary parameters. The
pair-run scalar query (1) likewise needs no trajectory construction.

To construct (3), the implementation applies B m times, I once, and
B another L-1 times. For a=|u|, the exact number of local inverse
gates is

    (q-1)a + (q-1)(q-2)/2 + max(a+m-1,0).                (9)

There are q inverse evaluations, including identity evaluations on
words of width zero or one. Source validation, growing-word copies
and endpoint construction are additional polynomial work. No long
power is a supplied free operation.

For (8), a=0,m=2k,q=n, so construction uses n inverse evaluations and

    (n-1)(n-2)/2 + 2k-1                                 (10)

gates, versus (2n-1)(n-1) gates for direct return simulation. This
is a proved constant-factor gate saving on an infinite family. Both
methods still have quadratic worst-case coordinate work for explicit
endpoints. It is not an asymptotic breakthrough for pulse counting.

The new useful feature is the arbitrary-prefix interface and exact
normalization to a root with deficit zero or one. The zero-deficit
branch closes with endpoint, clock and parity. The one-deficit branch
retains the unresolved dynamics; it must not be assigned the same
clock. A future extension must handle such deficits over long canonical
queries and include the cost of composing its endpoint transformations.

## 4. The cap-four screen that preceded this calculation

The proposed classification by independent known three-cycle shields
and single cap-four waves fails already at width six. The cycle through
113100 has primitive period six, cap four, terminal zero, and no proper
prefix balanced at every phase. It is neither the known width-six
three-cycle shield nor the known width-six wave of period ten. Thus
extending their existing evaluator does not classify the entire cap-four
domain. This finite observation is recorded as a rejected candidate;
no general cap-four period or complexity bound is inferred.

## 5. Verification and the canonical long-wait check

The [audit](results/inverse-defect-timers.json) checks all Catalan prefixes
through width six with m=0,...,8 and L=3,...,10: 14,184 cases, of which
7,360 have deficit zero and 6,824 have deficit one. Its independent
reference uses the simultaneous inverse flux law, rather than the
constructor's right-to-left gate loop. It verifies the normalization,
absence of an earlier visit, every successful endpoint, and every
strict lower bound. The reference costs 148,932 sweeps and 2,398,848
flux-edge evaluations; all normalization and endpoint work is separate.

There are 320 repeated-pair controls, with k=1,...,64 and
L in {3,4,7,17,64}. Every expansion state in (6),(7) and the first return
is checked. The endpoint constructor uses 26,880 smaller inverse
evaluations and 1,412,768 gates. Independent replay uses 53,440 full
sweeps and 5,648,832 flux edges. A scalar control with k=10^100 and
L=10^90+3 checks binary-parameter evaluation without constructing a word.

Complete canonical laps provide a separate applicability check:

| Width | Exact-clock inputs | Largest exact clock | Unresolved inputs | Largest actual unresolved wait |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 2 | 16 | 9 | 434 |
| 21 | 67 | 21 | 0 | — |
| 35 | 4,432 | 35 | 269 | 8,920 |
| 50 | 8 | 50 | 2 | 1,394 |

The first two numerical columns count interior queries, not disjoint
time intervals. Adding their clocks would double-count overlapping
intervals and is not a period counter. Every successful constructed
endpoint agrees with the preceding section state on the independent
canonical lap. Construction and complete-lap costs are saved separately.

At width 50 the unresolved cases have m=0,L=10 and a 40-cell prefix
ending in one. One normalization sweep gives exactly the two existing
1,393-sweep jobs in the earlier scalar-fibre audit. Independent eight-
and nine-sweep replays from the original section targets establish the
link. Thus this rule has not shortened those long waits or introduced
a new hard instance; it exposes their existing deficit-one boundary.
The 293,552-step section gap is also not solved.

All 26 related tests pass. The saved artifact includes source hashes,
exact parameter families, selected canonical inputs, work ledgers,
and the width-six counterexample to the proposed cap-four classification.
