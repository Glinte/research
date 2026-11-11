# Canonical counting inside critical rings of initial height two

The critical ring problem still contains the original canonical counting
problem even on two explicit families with **initial height exactly two**,
occupancies in {0,1,2,3}, and a fixed prefix followed by a run of ones.
No search for a canonical entrance or buffer is needed.

Let F be the inverse periodic-boundary rule and O_n=(1,...,1). Define

    Y_4(n)  = (0,1,3,1,1,0) || O_n,       width n+6,
    Y_11(n) = (0,3,0,2,1,1,0) || O_n,     width n+7.       (1)

Both have mass equal to width. If L_4 and L_11 are their primitive ring
periods, then

    L_4=lcm(4,p_n),  L_11=lcm(11,p_n),
    p_n=gcd(L_4,L_11).                                  (2)

Let C_11 count source states with **last occupancy one** over a complete
Y_11(n) lap. For n>=2 the exact physical pulse count is

    epsilon_n=C_11 mod 2,
    T_n=(1+epsilon_n) gcd(L_4,L_11)-n+1.                  (3)

Thus a subexponential algorithm for these ring periods and this natural
last-coordinate parity would give a subexponential canonical pulse
counter, with two calls and constant width overhead. Periods alone
recover p_n; they are not claimed to recover epsilon_n by themselves.
This is a reduction, not an unconditional lower bound or a new counter.

## 1. Reuse the existing coprime silent buffers

The two buffers and the gcd/parity argument were already proved for
[stopped sweeps](stopped-sweep-embedding.md). We reuse them here:

    b_4  = (1,3,1,1,0),
    b_11 = (3,0,2,1,1,0).

The second is phase one of that note's eleven-cycle. Each buffer has
mass one greater than its width, nonnegative prefix surpluses, and a
permanently zero last coordinate. Their primitive periods are four and
eleven under both ordinary sweep directions. The existing finite
certificate takes fifteen sweeps and 71 gates in total.

The new facts here are the critical-ring realization, the low initial
height, use of O_n rather than R_n, observation at the actual last
coordinate, and exclusion of the whole noninvertible ring section.
These should not be described as new buffer or coprime constructions.

For any x in C_n and any phase a, write

    E_(h,a)(x)=(0) || A^a(b_h) || x,       h in {4,11}.

Then the exact all-input identity is

    F E_(h,a)(x)=E_(h,a-1)(A_n^(-1) x).                 (4)

To prove it, use the inverse flux

    f(u,v)=u[v=0]-[u>0].

The flux from the leading zero to the buffer is zero, as is the flux
from the buffer's final zero to x. At the closing edge, x's terminal
occupancy is zero or one, so f(x_last,0)=0. All three separating fluxes
vanish. The two interiors therefore perform their ordinary inverse
sweeps independently, and the leading zero stays zero. The buffer
certificate and Catalan invariance preserve these properties forever.

There is exactly one inner inverse sweep per ring step. Projection to
the final n coordinates recovers every endpoint, and the ring's actual
last coordinate is exactly the inner terminal bit at every time.
Finite-horizon integer visit counts are preserved, not merely parity.

## 2. Why the input height is small and never singular

For a word z, let H_j(z)=sum(z[:j])-j. After the leading zero, the
unnormalized cumulative height is -1. Within a buffer it is -1+H_j(b);
after the buffer it is zero, and within x it is H_j(x)>=0. Its global
minimum is therefore -1 at every phase of (4).

Consequently the normalized parking heights are

    (0) || (H_j(A^a b_h))_j || (1+H_j(x))_j.           (5)

The selected phases b_4 and b_11 have maximum prefix surplus two.
Since all prefix surpluses of O_n are zero, (5) gives maximum height
exactly two in (1). Explicitly the initial height words are

    (0,0,2,2,2) || 1^(n+1),
    (0,2,1,2,2,2) || 1^(n+1).

The buffer's total surplus is always one, and its last occupancy is
always zero. Its penultimate prefix surplus is therefore always two.
The normalized heights at the leading separator, buffer penultimate
cell and buffer last cell are permanently 0, 2 and 1, respectively.

Thus these entire cycles avoid the exceptional section E_N of height
range at most one. By the [ring predecessor theorem](ring-predecessors.md),
every state on them has exactly one predecessor. There are no additional
states feeding into these cycles: an incoming path would give its first
cycle entry a second predecessor. The canonical counting difficulty is
therefore present in the independent permutation components, outside
the entire noninvertible part of the critical ring graph.

This also explains the distinction from the
[height-two counter](height-two-rings.md). That counter requires height
at most two throughout the trajectory, not just at the input. Since

    A_n^(-t) O_n=(t+1,1^(n-t-1),0^t),  0<=t<=n-1,

the inner block reaches R_n after n-1 ring steps. At that time (5)
has height at least n. For n>=5 its maximum is exactly n, because
the two buffer cycles have maximum prefix surplus at most four.

## 3. Recover the canonical period and pulse count

O_n is on the canonical cycle, so its primitive period under A_n^(-1)
is p_n. Independence in (4) proves the two lcm identities in (2).
Since gcd(4,11)=1, prime valuations, or the elementary gcd/lcm identity,
give gcd(lcm(4,p),lcm(11,p))=p for every positive p.

Starting at O_n and reversing direction changes neither the set of
states in the canonical lap nor its terminal-one count v_n. Thus

    C_11=(L_11/p_n) v_n=(11/gcd(11,p_n)) v_n.

The multiplier is odd, proving (3) using the section-parity theorem.
The n=1 exception remains p_1=T_1=1 and epsilon_1=0 even though C_11
is odd. The implementation handles it explicitly.

Construction uses O(n) coordinate work, the two oracle widths are n+6
and n+7, and gcd/parity postprocessing uses polynomial bit work. The
periods have O(n) bits since p_n<=C_n<4^n for n>=2. Hence an exp(o(N))
guarantee for the stated ring queries transfers to exp(o(n)). A power
oracle separately transfers to inverse ordinary powers by projection;
fast powering alone is not assumed to solve period finding.

## 4. Research consequence and limits

This supplies a concrete canonical target inside the bulk/ring direction:
the two unary families (1). A method exploiting a fixed prefix, small
initial alphabet, small initial height, a permanent separator, or unique
predecessors must still handle those families before it can claim a
general critical-ring counting result under those promises.

It does not invalidate the persistent-height classification, prove an
exponential canonical period, or rule out nonlinear fast-forwarding.
It also does not transfer difficulty into the binary-height section:
the constructed cycles never visit that section. Enlarging a census
of that section alone cannot cover these canonical embeddings.

[critical_canonical_embedding.py](critical_canonical_embedding.py)
constructs the sources and exact projection/readout. It reuses the
existing arithmetic decoder. Literal ring cycle counting is confined
to verification and is not advertised as an accelerated algorithm.

## 5. Verification

Five dedicated tests and all 32 related tests pass. The independent
[audit](results/critical-canonical-embedding.json) checks 103755 one-step
identities: all Catalan inputs through width nine, at every phase of
both buffers. Each compares the ring flux rule with a separate
right-to-left inverse gate sweep on three repeated copies, and checks
the permanent heights and unique predecessor.

It then discovers fifty complete primitive ring laps, for both sources
at every canonical width 1 through 25. Their periods, integer last-one
counts and decoded physical pulses agree with independent canonical
reference laps. These are paid literal checks: the full ring laps use
177589 sweeps, while canonical reference work uses 13003 sweeps.
The ring reference for all checks totals 281344 sweeps and 19725746
inverse gates. Buffer phase construction is recorded separately.

Two larger controls use canonical width 100003, hence ring widths
100009 and 100010. Each starts at height two and follows the exact
twelve-step contraction ramp to height thirteen. No period of these
large controls is computed or assumed.

Nine source hashes accompany the report. Reproduce it with

```sh
python critical_canonical_audit.py
python -m unittest test_critical_canonical_embedding test_stopped_embedding test_height_two_rings test_ring_parking test_ring_dynamics -q
```
