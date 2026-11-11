# Assemble a completion from smaller closed suffix powers

Let x be an erodible Catalan state of width n, with deletion-time code
C(x)=(d_1,...,d_n), and put d_0=0. Its completion is B(x)=A^H(x)x,
where H(x)=d_n. The following constructs the entire weighted completion
from the supplied code, using ordinary powers only at widths below n.
It does not assume those powers, or the construction of C(x), are free.

## 1. An exact recurrence for endpoint and terminal count

Start with z_0=empty. For j=1,...,n, put

    g_j=d_j-d_(j-1)-1,
    y_j=A_(j-1)^g_j(z_(j-1)),
    z_j=A_j(1 || y_j).                                  (1)

An empty state stays empty and has terminal count zero. Then

    B(x)=z_n,  H(x)=d_n.                                (2)

For a state z, let V(z,g) count terminal ones after its first g positive
ordinary sweeps. The terminal count of the completion interval is

    sum_(j=1..n) [V(z_(j-1),g_j)+(z_j)_last].            (3)

In particular the first wait g_1 contributes no endpoint work and no
terminal visits. It still contributes to the elapsed clock d_n, and
its value may be expensive to determine.

**Proof.** At each time t, retain the eroding prefix u_t=G^t(x) in the
ordinary state A^t(x), and write the latter as u_t||z_t. Both parts are
Catalan. If the isolated sweep of u_t has final zero, the boundary gate
is inert and the suffix takes an ordinary sweep. If it has final one,
that cell leaves the retained prefix and becomes a prepended singleton
of the suffix. Its boundary gate and the remaining gates perform exactly
A(1||z_t). Thus

    z_(t+1)=A(1^b_t || z_t),

where b_t is the prefix's deletion bit. The suffix grows by one cell at
each d_j and never deletes a cell. At d_n the prefix is empty and this
suffix is the whole ordinary state. The ordinary terminal bit is the
suffix's terminal bit whenever the suffix is nonempty; before the first
arrival the full terminal bit is zero. This proves (1)--(3).

The growing-width drive is the previously used
[D_b operation](wave-arrival-absorption.md). The new application is its
composition over the complete deletion code to evaluate the synchronized
completion query. The earlier deletion-code insertion P instead used an
erasing queue G after each arrival; that is a different endpoint problem.

## 2. Paid cycle reduction for the smaller powers

For each requested power A_k^g(z), replay until either g sweeps are done
or z first returns. In the latter case the observed period p and its
terminal count v permit complete periods to be skipped arithmetically;
replay the final remainder. This uses constant state storage and at most
min(g,2p-1) literal sweeps when g>0, and none for g=0. The complete
period must be discovered before it is reused. No global cycle catalogue
or supplied period is assumed.

The arrival steps in (1) take n(n-1)/2 local gates in total. All unforced
power calls have width at most n-1. For a valid deletion code, a stronger
bound follows from its remaining eroder. After k deletions that eroder
has width n-k, so its next positive deletion occurs within at most
C_(n-k) ordinary sweeps. Otherwise its ordinary cycle would be silent,
contradicting erodibility. Hence

    g_(k+1) < C_(n-k),  0<=k<n.

The closed suffix has period at most C_k. Its literal power work is
therefore at most min(C_(n-k),2 C_k), up to a harmless subtraction of
one. Using C_m<=4^m and summing the geometric bounds on either side of
k=n/2 gives

    O(n 4^floor(n/2)+n^2) local gates,
    2^n poly(n) bit work,                               (4)

for assembly from a supplied valid n-event code. All clocks have O(n)
bits: H(x)<=sum_(m=1..n) C_m by the same first-deletion argument.
This is an exponential upper bound for one conditional endpoint
calculation, not a subexponential counting algorithm or a bound on
constructing the input code.

For arbitrary strictly increasing supplied arrival times, (1) still
evaluates the corresponding growing closed queue exactly. The remaining-
eroder bound in (4) specifically requires that the times are C(x) for a
width-n erodible state. The assembler need not solve code validity to
evaluate a supplied arrival sequence.

## 3. Exact congruence data suffice for the parity readout

If the current suffix has a certified period p with terminal count v,
then its endpoint and terminal parity after g sweeps depend only on
g modulo 2p. Indeed, complete periods contribute floor(g/p)*v visits,
and adding 2p to g changes that count by the even integer 2v without
changing the endpoint. Therefore (1) can assemble the full endpoint and
parity from the successive residues g_j modulo 2p_(j-1), together with
the final clock H(x). The first empty wait needs no residue.

The moduli are adaptive: each suffix state, and hence its period, depends
on the preceding responses. Discovering or certifying those periods must
still be paid for. A residue-only evaluator may have to discover a full
period even where a supplied small gap would have been cheaper to replay.
This is a sufficient exact input interface, not a cheap residue oracle.
Full terminal counts, unlike parity, require the corresponding quotients
or other additional information.

## 4. What this removes and what remains hard

The completion interface previously required a full ordinary power at
the erasure clock. Equations (1)--(3) replace that operation by n smaller
power queries and n one-step arrivals, retaining both endpoint and parity.
It is therefore possible to audit endpoint reconstruction separately
from discovering the deletion times.

The saved width-50 and width-69 completion sources confirm substantial
savings in this conditional reconstruction, with costs recorded below.
Computing the supplied codes by literal erasure still costs H(x) sweeps
and retains the long first-deletion bottleneck.
No complete-counter runtime improvement follows from counting only the
small number of reconstruction steps.

The next unresolved scalar task is to construct the needed deletion
times, or sufficient certified residues for the powers and terminal
parity together with the final clock. Merely supplying those residues
from an earlier full simulation would hide their construction cost.

## 5. Implemented counter and charged audit

[completion_from_code.py](completion_from_code.py) extracts codes by
literal erasure, assembles their weighted completions by (1), and uses
the synchronized completion cycle to count the complete canonical period
and physical pulse count. Both erasure and assembly have separate total
sweep budgets. Exhausting either returns no period or pulse count. The
assembler retains only the current suffix, a period-discovery start
state, and counters; the code stores n event times. Detailed power charts
are optional. No cache of all intermediate erasure or ordinary states is
retained.

Six new tests check all erodible inputs through width eight, arbitrary
supplied arrival streams, a 101-digit power with a paid five-cycle,
complete canonical counts, invalid inputs, and both budget failures.
All 39 tests pass with the preceding five suites. The
[audit](results/completion-from-deletion-code.json) independently checks
all 2,444 erodible states among the 6,917 Catalan states through width
nine, including the deletion times, ordinary completion endpoints,
terminal counts, and the remaining-eroder gap bound. Its scalar verifier
uses a separate in-place gate implementation.

Complete counters at widths 1--40, 50, and 69 agree with the scalar
period/midpoint counter. Saved completion endpoints also agree with the
previous marker-based audit, whose hash is retained. The following rows
are individual completion queries; their input-code construction is
included in a separate column, not treated as free.

| Width | H(x) | Code extraction sweeps | Assembly sweeps | Assembly gates |
| ---: | ---: | ---: | ---: | ---: |
| 50 | 70968 | 70968 | 222 | 5725 |
| 50 | 366482 | 366482 | 1932 | 50647 |
| 50 | 2372 | 2372 | 1892 | 50459 |
| 69 | 318688 | 318688 | 7206 | 189106 |
| 69 | 366482 | 366482 | 764 | 13967 |
| 69 | 439841 | 439841 | 8095 | 243542 |

For the 366,482-sweep width-50 query, the first 293,346 empty-suffix
ticks contribute no endpoint work. A later 71,208-sweep gap is handled
on a width-eight suffix whose period six is first discovered by six
literal sweeps. The remaining nontrivial waits use widths 26 and 34.
This reconstructs the full ordinary endpoint and all 35,836 terminal
visits. Code extraction nevertheless costs 366,482 sweeps and
17,335,469 gates.

For the width-69 query with that same clock, a 365,965-sweep gap uses
a width-13 suffix of discovered period 129. Its power, including discovery
and the final remainder, takes 250 literal sweeps. The whole assembly
takes 764 sweeps, but its code extraction still costs 366,482 sweeps
and 20,151,817 gates. Equal completion clocks at different widths do
not by themselves identify equal source states or deletion codes.

Across the 42 complete counters, 330 completion queries construct 9,945
event coordinates. Literal code extraction takes 3,616,993 sweeps and
160,431,309 gates. Assembly adds 136,927 sweeps and 2,529,607 gates;
its remaining represented time is 2,268,278 ticks skipped through paid
suffix cycles and 1,211,788 empty-suffix ticks. Thus assembly's complete
clock accounting is

    136927 + 2268278 + 1211788 = 3616993.

The extraction sweep total remains exactly the preceding counter's
p_n+H(R_n), summed over controls. Fewer gates on shrinking eroders and
small suffixes are not a subexponential bound or a measured runtime claim.
Independent scalar references take 4,049,733 sweeps and 190,141,516 gates.
Replaying the six focused assemblers to retain their power charts adds
20,111 sweeps and 553,446 gates; these validation costs are recorded
separately. The small full-domain check has its own complete work ledger.

```sh
python -m unittest test_completion_from_code test_erasure_completion_counter test_erasure_marginal_clock test_balanced_prefix_erasures test_all_one_erasure test_eroding_prefix
python completion_from_code_audit.py results/completion-from-deletion-code.json
```
