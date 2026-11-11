# Constant stopped runs contain the ordinary counting problem

A general shortcut for long runs of the stopped map P would also have to
handle arbitrary ordinary Snaperz runs. There is a constant-overhead
embedding that preserves **every endpoint, every elapsed sweep, and the
embedded terminal-visit parity**. It works under any mixture of full and
stopped sweeps, even when the choices depend on the current state.

Two such embeddings recover the ordinary primitive period from two
unmarked stopped-cycle periods:

    L_4 = lcm(4,p),    L_11 = lcm(11,p),    p = gcd(L_4,L_11).       (1)

For a canonical inner orbit, its terminal parity is also recoverable
from a single specified coordinate on the second stopped cycle. Thus a
uniform subexponential algorithm for arbitrary-input stopped periods
and that coordinate parity would solve the original pulse-count task
with the same asymptotic time bound.

This is a reduction, **not an impossibility theorem** for accelerating
both dynamics. It explains why treating constant stopped controls as an
automatically tractable base case is insufficient. The padded states are
not on the larger canonical orbit and do not converge to its root under
P. A solver with that additional promise is outside this reduction.

The later [root-tail reduction](stopped-root-basin.md) addresses an
explicit part of that escape: a Catalan prefix followed by a root pile
converges under P exactly when the prefix erodes, with identical clocks.
It covers every canonical terminal-one entrance. A final-bit power oracle
on this convergent class would already recover the erodible first-event
clock with linearly many queries; no such fast oracle is constructed.

The separation mechanism is the already-known inert-boundary argument
used by [quiet block composition](quiet-suffix-excursions.md). The result
here is its use with a one-unit surplus buffer and a fixed last particle,
giving constant overhead and the coprime period recovery (1). No
width-dependent buffer search or supplied canonical period is needed.

The [critical-ring follow-up](critical-canonical-embedding.md) reuses
these same buffers and arithmetic. A leading zero and an inner all-one
state give critical rings of initial height two, with the canonical
observable at their actual last coordinate. Those cycles avoid the
entire noninvertible binary-height section of the ring dynamics.

## 1. Two explicit finite buffers

Extend the ordinary occupancy sweep to any nonnegative vector; total mass
need not equal the vector's length for this local calculation. Use

    q_4  = (1,3,1,1,0),        width 5, mass 6;
    q_11 = (1,2,3,1,0,0),      width 6, mass 7.

Each buffer has one more unit than its width, satisfies all prefix
inequalities, and has terminal coordinate zero throughout its orbit.
Their exact cycles are:

| Phase | q_4 orbit | q_11 orbit |
| ---: | --- | --- |
| 0 | (1,3,1,1,0) | (1,2,3,1,0,0) |
| 1 | (4,0,2,0,0) | (3,0,2,1,1,0) |
| 2 | (3,3,0,0,0) | (2,3,0,2,0,0) |
| 3 | (2,3,1,0,0) | (1,3,3,0,0,0) |
| 4 | returns to phase 0 | (4,0,2,1,0,0) |
| 5 | | (3,3,0,1,0,0) |
| 6 | | (2,3,2,0,0,0) |
| 7 | | (1,3,2,1,0,0) |
| 8 | | (4,0,1,1,1,0) |
| 9 | | (3,2,0,2,0,0) |
| 10 | | (2,2,3,0,0,0) |
| 11 | | returns to phase 0 |

Every displayed edge is one direct application of the original gates.
The states within each column are distinct, so the periods are primitive.
This finite certificate costs 15 sweeps and 71 local gate evaluations.
It is independent of the inner width and of its unknown period.

## 2. A faithful embedding with seven or eight extra cells

For h in {4,11}, let w_h be the buffer width and define

    E_(h,a)(x) = A_(w_h)^a(q_h) || x || (0,1),
    N = n+w_h+2.

Here x is any state in C_n, and a is a buffer phase modulo h. The
embedded vector belongs to C_N: the buffer has surplus one, the x block
retains that surplus, the following zero spends it, and the last one
keeps the final surplus zero. All prefix inequalities hold, and total
mass equals total width. This also explains why the extra buffer unit
cannot simply be omitted.

**Theorem.** For either U=A_N or U=P_N,

    U E_(h,a)(x) = E_(h,a+1)(A_n x).                              (2)

**Proof.** Sweep the buffer internally first. Its final coordinate is
zero, so its boundary gate against x is idle. The gates inside x next
perform precisely A_n. The resulting terminal occupancy of that Catalan
block is zero or one. Facing the next zero, either value stays unchanged
and leaves that zero unchanged. The following gate has left value zero,
so it leaves the last marker one unchanged. This proves the ordinary
sweep identity.

The original rightmost occupied coordinate of every embedded state is
N-1. P_N applies all gates strictly before it, which in this case are
exactly all the gates of A_N. Hence the stopped identity is identical.
All these properties are preserved by the resulting product state. QED.

By induction, for **every** sequence U_0,...,U_(t-1) of full/stopped
choices, including choices computed from the past trajectory,

    U_(t-1)...U_0 E_(h,a)(x) = E_(h,a+t)(A_n^t x).                (3)

Projection to the middle coordinates gives the exact endpoint. There
are exactly t outer sweeps for t inner sweeps. At each pre-sweep time,
the coordinate N-3 equals the original terminal coordinate. Therefore
the whole integer terminal-visit count, and in particular its parity,
is preserved for every finite horizon. No hidden slowing or replay is
required to construct the embedding or read its endpoint.

The zero between x and the last marker is essential. For x=(2,0), replace
(0,1) by (1,0). The resulting vector is still Catalan, but the inner
terminal singleton created during its sweep pulls the marker left. The
middle block no longer equals A_2(x). Checking the post-internal-sweep
boundary value is necessary, just as in the earlier quiet-block identity.

## 3. Primitive periods, with no phase information supplied

If x has ordinary primitive period p, the state E_(h,0)(x) returns under
P exactly when both the buffer and x return. Hence its primitive period
is L_h=lcm(h,p), proving the first two equations in (1).

For each prime, at least one of 4 and 11 has valuation zero. Taking the
minimum of the two lcm valuations thus gives the valuation of p. This
proves gcd(L_4,L_11)=p, without knowing the factorization of p.

One buffer alone would not give this conclusion. L_4 cannot distinguish
inner periods one, two, and four; L_11 cannot distinguish one and eleven.
The second constant buffer removes the ambiguity at constant overhead.

The input states for the original counting problem are simply
E_(4,0)(R_n) and E_(11,0)(R_n). Constructing them takes O(n) coordinate
copies. A supplied exact arbitrary-input stopped-period solver therefore
gives p_n with two calls, on widths n+7 and n+8, followed by one gcd.
The periods have O(n) bits because these are ordinary finite Catalan
cycles as well. Constant width overhead and polynomial postprocessing
preserve an exp(o(n)) running-time guarantee, if one is established for
that solver. A stopped **powering** solver separately gives an ordinary
powering solver with one call and a coordinate projection; fast powering
alone is not silently claimed to solve period finding.

## 4. Recovering the physical pulse count

Write v_n for terminal-one visits in the ordinary canonical lap. On the
11-buffer stopped cycle, the number of visits of coordinate N-3 is

    V_11 = (L_11/p_n) v_n = (11/gcd(11,p_n)) v_n.

The multiplier is odd. Consequently V_11 mod 2 = v_n mod 2. Combining
this with the established section-parity identity gives, for n>=2,

    epsilon_n = V_11 mod 2,
    T_n = (1+epsilon_n) gcd(L_4,L_11) - n + 1.                    (4)

For n=1 the usual exception is handled explicitly: p_1=T_1=1 and
epsilon_1=0, even though the inner terminal count is odd.

This needs the **specified inner coordinate** observable, not the outer
terminal bit. The latter is always one in these embeddings. For example
at n=4 the 11-buffer cycle has length 66, so its outer terminal parity is
zero, while the inner terminal parity is one. Unmarked stopped periods
alone recover p_n by (1); the theorem does not claim that they alone
recover epsilon_n.

## 5. Scope and research decision

The embedding has no controls to discover and no arbitrary input word
to decompress: even the constant word P^t contains the original A^t
problem. Replacing an open-stream formula's prescribed input by a
constant stopped control therefore does not by itself yield an easier
canonical counting algorithm. An exact compiler valid for all Catalan
inputs must also handle these padded instances.

On the other hand the padded trajectories never reach R_N, because
their last coordinate is always one. They are also disjoint from the
larger ordinary canonical orbit, which contains R_N with last coordinate
zero. Thus this theorem does **not** exclude a method exploiting a
specific canonical-state promise, a proven P-root basin promise, or
some other entrance condition excluding the padded cycles. No such
promise is inferred merely from a short control word.

The result also leaves open simultaneously accelerating ordinary and
stopped dynamics by a new nonlinear identity. It does not establish an
exponential lower bound on p_n or on general algorithms. Do not extend
this reduction with larger buffer searches: its constant overhead already
preserves the entire asymptotic target. Any continuation of the stopped
route needs a constructive advantage on the actual canonical entrance
class, rather than a claim that arbitrary constant stopped runs are easy.

## 6. Verification and reproducibility

The tests compare both gate maps at every phase of both buffers on all
Catalan inputs through width seven, and compare all length-five control
words through width four. They also verify the complete count against
the independent scalar midpoint counter through width sixteen, the
coprime arithmetic on 500 supplied periods, the gap counterexample, the
outer/inner observable distinction, and honest work caps.

The audit extends the whole-domain identity through width nine and
literally counts both stopped cycles for canonical widths 4,16,21,35.
The latter is deliberately a paid verification, not an accelerated
algorithm. It records every stopped sweep and gate as well as all
reference counter work. The explicit buffer constructor always costs
only the 15 sweeps above; no canonical trajectory is used to construct it.

```sh
python -m unittest test_stopped_embedding test_controlled_peak
python stopped_embedding_audit.py > results/stopped-sweep-embedding.json
```
