# Convergent stopped sweeps retain the erasure clocks

The [constant-padding reduction](stopped-sweep-embedding.md) embeds the
ordinary dynamics into recurrent stopped cycles, leaving open a solver
restricted to the stopped **root basin**. The result here identifies an
explicit, invariant part of that basin, including genuine canonical
entrances. It is exactly the already-studied erasure dynamics in fixed
width coordinates. Its convergence does not eliminate its waiting times.

For a Catalan prefix u and fixed N>|u|, put

    D_N(u) = u || R_(N-|u|),    R_c=(c,0,...,0).

Let G sweep u ordinarily and delete its final coordinate if that swept
coordinate is one. Set G(empty)=empty. Then

    P_N^t D_N(u) = D_N(G^t u)     for all t>=0.                  (1)

In particular D_N(u) reaches R_N **if and only if u is erodible**, and
the two hitting times agree exactly. No erasure-state catalogue or
trajectory discovery is needed to build this embedding.

Even a solver returning only the **last bit** of P^t on this root-basin
promise would be useful: with at most 2m+1 queries on width m+1, it gives
the exact first terminal-deletion time of any erodible m-cell input.
The queried horizons have O(m) bits. This is a conditional algorithmic
reduction; a fast oracle is not constructed here.

There is also a direct canonical control, without the permanent padding
of the preceding result. At width 69, a verified canonical section state
remains terminal-one for **254160** sweeps. Throughout that interval P
agrees with A, and the stopped state subsequently reaches the root.
Thus the relevant long waits remain present even on actual canonical
entrances that satisfy the convergence promise.

## 1. An invariant domain with a growing last pile

D_N(u) is Catalan because it concatenates two Catalan words. If m=|u|,
its last occupied position is m and its last occupancy is N-m. Conversely
a Catalan state x has this form exactly when

    x_r=N-r,    r=lastpos(x).

Indeed the preceding r coordinates then have mass r and retain all
prefix inequalities. The inverse map reads x[:r]. It is not necessary
to search among decompositions; the last positive coordinate fixes it.

**One-step proof.** For m>0, P_N applies the m-1 internal prefix gates
and the single boundary gate against the root pile, then stops. Write
v=A_m(u), whose terminal coordinate is in {0,1}.

* If v_last=0, the boundary is idle. The result is v||R_(N-m), which
  equals D_N(G u).
* If v_last=1, the boundary gate changes (1,N-m) into (N-m+1,0).
  The last prefix cell joins the root pile, and the result is
  v[:-1]||R_(N-m+1)=D_N(G u).

For m=0 both sides are R_N and P is the identity. Induction proves (1).
The output remains in the same explicitly described domain at every
step, including after the first deletion and at the root.

The first occupied cell of the root pile moves left by one exactly at
each erasure event. Consequently the entire ordered deletion schedule
is retained, not merely the final erasure time. Endpoints are obtained
by the direct prefix extraction above, and one outer sweep represents
one inner erasure tick.

The mechanism is a direct gate calculation using the known erasure map;
it is not a new erasure algorithm. In particular, the old
[deletion-time coordinate counter](deletion-code-counting.md) already
provides arithmetic representations of those ordered events, with their
construction costs unresolved. Changing their physical representation
to a growing root pile does not construct them more cheaply.

## 2. What convergence is proved, and on which canonical inputs

Equation (1) gives the exact root-basin characterization on this domain:

    D_N(u) belongs to the P_N root basin  iff  u belongs to E_|u|.   (2)

For a nonerodible prefix, the residual core remains to the left of the
root pile forever. For example u=(1,2,1,0) has a silent three-cycle, so
D_7(u) has a three-cycle with its final pile R_3 unchanged. The earlier
permanent-buffer embeddings also have nonerodible prefixes when their
last singleton is stripped; they do not satisfy (2)'s erodibility
promise.

Every all-one state O_N is D_N(O_(N-1)). O_(N-1) is canonical and hence
erodible, so P_N^t(O_N) reaches R_N for every N, with exact time

    H_P(O_N) = H_G(O_(N-1)).                                  (3)

More generally, every canonical state x ending in one can be written
x=u||1=D_N(u). The erasure core is invariant under A and under appending
or removing a final one; see the established
[root-append/core identities](erodible-power-rank.md#1-appending-a-root-preserves-the-erasure-core).
Canonical x has zero core, so u is erodible. Thus **every canonical
terminal-one entrance** is proved to converge under P, with exactly the
erasure time of its prefix.

This does not prove convergence under P from every phase of the canonical
orbit. Some canonical states are outside the domain above; for example
A_4(R_4)=(3,1,0,0) has last position one and last occupancy one, whereas
the domain requires occupancy three there. Small experiments are not
used to infer the stronger all-phase statement.

## 3. A one-bit power oracle retains the first-event problem

For nonempty erodible u of width m, let tau be its first positive
terminal-deletion time under G. Initialize x=D_(m+1)(u)=u||1. The last
coordinate of the stopped trajectory is

    (P_(m+1)^t x)_last = 1  if 0<=t<tau,
                         0  if t>=tau.                         (4)

Before the first deletion the last pile has size one. At that deletion
it becomes size two and all later pile sizes are at least two; its
terminal coordinate can never become positive again. This proves (4),
including after the complete trajectory reaches the root.

Until its first deletion G follows an ordinary Catalan cycle. Since u
is erodible, this cycle contains a deletion event, so

    1 <= tau <= Catalan(m) < 4^m.

The value at time zero is known to be one. Query the promised oracle at
4^m to check the upper endpoint, then binary-search the transition in
(4). There are at most 2m+1 oracle calls, and all time arguments have at
most 2m+1 bits. Constructing x costs O(m) coordinate copies; searching
and storing the binary horizons costs polynomially many bit operations.

A full-state power oracle also returns the first-event endpoint with
one additional query at tau and the extraction D_N^-1. The scalar bit
alone gives the clock, not that endpoint. Likewise the eventual fixed
point R_N alone contains no clock information; supplying that point is
not a substitute for finite-time access or a fast hitting-time solver.

Thus uniform exp(o(m)) finite-time evaluation of just the stopped final
bit, on this proved root-basin class and O(m)-bit horizons, would solve
the erodible scalar first-event problem in exp(o(m)) work. This does not
yet give the full canonical count: generating all required return
queries and aggregating their ordered endpoints still need a bound.

## 4. Literal evaluation preserves the entire cost

Let H=H_G(u) be finite. At a pre-step prefix width r>0, the ordinary
erasure sweep uses r-1 local gates, while the stopped embedding uses r:
the same internal gates and its extra boundary gate. Therefore, through
absorption,

    stopped sweeps = erasure sweeps = H,
    stopped gates = erasure gates + H.                          (5)

This exact identity excludes a speedup from merely running the new
representation literally. It is not a lower bound for every possible
power oracle or symbolic hitting-time algorithm. Binary-searching with
a literal oracle can repeat substantial work; the audit charges every
such repetition rather than counting oracle calls as unit-cost sweeps.

The O(N)-bit description of the eventual root is also not a construction
of its time of arrival. Conversely, a proved fast absorption-time routine
for D_N(u) would give H_G(u) immediately by (1); these are the same scalar
problem on this domain.

## 5. Canonical long-run controls and decision

If a canonical x ends in one, P applies exactly the gates of A until
that terminal one first disappears. The number of consecutive
terminal-one observations from x is precisely the first deletion time
of its prefix u=x[:-1]. Equation (2) proves that P subsequently reaches
the root, independently of the finite replay.

The audit locates the longest such run by replaying a **complete**
canonical lap at widths 17,35,69. It records the source state and phase,
then independently runs both P to its root and G on the stripped prefix.
At width 69 the source phase is 435426 and the run length is 254160;
the original canonical period is 1125011. The full discovery is paid,
not hidden in a supplied entrance label.

| Canonical width | Source phase | First stopped event | Stopped absorption time |
| ---: | ---: | ---: | ---: |
| 17 | 16 | 436 | 451 |
| 35 | 6209 | 9869 | 10209 |
| 69 | 435426 | 254160 | 323103 |

All-one entrances give cheap constructors at every width. The additional
width-33 and width-65 controls are built directly, and their stopped
absorption times are respectively 2323 and 439773. These values are
checks of (3), not a claimed recurrence or asymptotic growth law.

The later [all-width plateau theorem](all-one-erasure-plateaus.md) proves
that these absorption times are constant on every block of 32 prefix
widths n>=32. It also gives the stopped endpoint after 475 sweeps as
X||B^(h-1)||R_(r+9), for initial width 32h+r+1, h>=1 and 0<=r<32.
Its finite unary certificate is charged explicitly; the time to absorb
the resulting repeated-block state is not computed by that formula.

This closes the idea that convergence or a constant stopped control
alone makes the missing long-time calculation easy. It does not close
every canonical-input method. A constructive continuation must either
compute these retained erasure clocks nonliterally or use a stronger
entrance property with an actual cost advantage. Further plateau fitting,
larger literal basin catalogues, or another fixed-point description are
not the next target. The objective of a subexponential full count remains
unmet.

## 6. Reproduction

```sh
python -m unittest test_stopped_root_tail test_stopped_embedding
python stopped_root_tail_audit.py > results/stopped-root-basin.json
```

The audit checks (1) on every Catalan prefix through width nine, including
the empty prefix, with three different pile sizes. It independently
classifies all prefixes through width eight by erasure, compares every
erodible trajectory's deletion schedule and gate ledger, and includes
nonerodible controls and capped runs in the tests. All large controls and
literal oracle invocations carry their own work ledgers and source hashes.
The whole-domain audit has 20754 cases. The separate complete-trajectory
check has 870 erodible prefixes among 2055 tested inputs through width
eight; it does not confuse the other 1185 inputs with convergent runs.
For the width-16 oracle control, 33 queries recover first event 436, but
their literal implementations use 14505 stopped sweeps. That repeated
work is retained explicitly in the saved ledger.
