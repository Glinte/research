# Unbalanced product cuts do not turn the wait into a phase-coincidence query

The width-42 source has many balanced factors, but its long wait survives
their queue cascade. A possible escape is to cut at a surplus prefix:
the boundary gate can be inactive with terminal occupancy one if the
right head is zero. Could two independently cycling factors then supply
a long first interaction through an arithmetic phase-coincidence query?

**No. The right head's positivity never changes under its independent
sweep.** The first interaction is one threshold-hitting problem on the
left factor alone. This yields an exact product-block criterion for
arbitrary cuts, but its literal constructor retains the waiting cost.
On the saved width-42 input, every cut with at most forty left coordinates
has at most 244 independent sweeps. The only cut covering its long wait
retains forty-one coordinates and computes the same first-event clock.

This is a rejected constructive proposal, not a general counting
impossibility theorem. Interacting block reductions, nonliteral clock
constructors, and changing internal dynamics remain outside the result.

## 1. First interaction depends on one factor

Let x=u||v be any nonnegative word with both factors nonempty. The
factors need not be Catalan or have mass equal to width. Set

    b = [v_0>0],       theta = 2-b,
    tau = min {t>=1 : (A^t u)_last >= theta}.                 (1)

Allow tau=infinity. Then

    A^t(x) = A^t(u) || A^t(v),   0<=t<tau,                  (2)

and, when tau is finite, equality fails at t=tau.

**Proof.** A sweep leaves a zero head zero. A positive head stays
positive: one resets to one plus its neighbour, while a value at least
two decreases by one. At width one the head is unchanged. Thus b is
constant throughout the right factor's isolated evolution.

The boundary gate is the identity precisely for (a=0, arbitrary right
input) or (a=1, right input zero). These are exactly a<theta. Before
the boundary gate, the left factor has completed its isolated sweep
and the right factor has not started. Induction proves (2). At the
first failed test, the boundary changes the final left coordinate;
subsequent right-factor gates cannot undo that difference. This proves
the exact first-failure claim.

In particular a right-factor period, its head magnitudes, and relative
cycle phases cannot postpone the first interaction. The head magnitude
can affect the coupled endpoint after that event, which (2) does not
evaluate. This is the point that defeats the proposed Chinese-remainder
or phase-alignment shortcut.

If the left orbit returns to its initial state without the threshold
hit, the boundary is inactive forever. The
[implementation](inert_cut_clocks.py) uses this certificate rather than
mistaking a finite quiet trace for infinity. Every local gate is a
permutation on fixed-mass pairs, so the isolated sweep is a permutation
of its finite fixed-mass state set. A first return without a hit therefore
covers the complete orbit; no transient or other cycle can intervene.
The threshold is checked before the return test, since the first positive
hit can occur exactly at the returning phase.

## 2. Erodibility rules out a permanently independent cut

Now suppose x is Catalan, the left width is k, and its mass is m>=k.
If m=k, the right head is positive by the next Catalan prefix inequality.
An infinite tau would therefore mean that the left terminal is always
zero. The left factor is a nonempty shielded balanced prefix, so x is
not erodible.

If m>k and tau is infinite, deleting units at the far right cannot
remove or change the k-cell prefix. The remaining queue has width equal
to total mass, at least m>k, so the deletion boundary never reaches that
prefix. Its internal evolution and its inactive right boundary persist
by induction. It retains its positive mass forever, again contradicting
erodibility. Thus tau is finite on every erodible Catalan input, including
every canonical phase.

For a concrete control, u=(1,2,1), v=(0) form the shielded Catalan state
(1,2,1,0). The isolated left cycle has period three, contains terminal
ones, and never reaches terminal two. Its boundary is permanently
inactive. This is a valid nonbalanced product, but not an erodible input.

## 3. The construction cost remains in the clock

Discovering a finite tau by literal prefix evolution takes exactly tau
source sweeps and (k-1)tau local gates. The resulting safe product block
has only tau-1 sweeps. A shorter spatial vector can save gates without
reducing the number of source transitions. The right factor still needs
its own endpoint and terminal-parity evaluator if a full block summary
is required.

For any supplied safe length L<tau, the endpoint is given by (2), the
elapsed clock is L, and the terminal-one parity is exactly

    sum_(t=0..L-1) [(A^t v)_last=1] mod 2.

The endpoint convention counts input states and excludes the final
state. These identities retain the required observables; evaluating
the right power and parity is additional work, not a free operation.

Suppose a canonical counter uses only such independent product jumps
and literal outer sweeps. Let B count all distinct prefix transitions
constructed by literal evaluation, across every cut, mass, and cached
input, and let Q be its number of outer actions. A finite first-hit
path cannot repeat a left state before the event; otherwise it would
remain in a cycle avoiding the threshold. Consequently every jump has
length at most B, even if that path reuses cached transitions. Hence

    p_n <= (B+1) Q,       B+Q >= 2 sqrt(p_n)-1.              (3)

This extends the earlier
[literal-prefix accounting barrier](quiet-suffix-excursions.md) to
arbitrary unbalanced cuts. It does not assume exponential growth of p_n,
and therefore does not itself prove an exponential canonical runtime.
A nonliteral first-hit evaluator is outside its hypothesis.

For a complete counter, root detection also needs care: if m<n, the
constant prefix mass excludes the full root inside a safe block. If
m=n, root detection is a separate prefix event. Formula (2) does not
authorize skipping it. The implementation here reports boundary clocks,
not an unchecked complete period counter.

## 4. The actual width-42 bottleneck

Use X=SOURCE_42 from the
[shared width-69 calculation](canonical69-shared-wait.md). The audit
starts from that explicit tuple and discovers every proper cut's clock
without using the saved first-event time. Selected results are:

| Left width | Left surplus | Threshold | First interaction | Safe sweeps |
| --- | --- | --- | --- | --- |
| 14 | 2 | 2 | 112 | 111 |
| 15 | 1 | 2 | 245 | 244 |
| 16 | 0 | 1 | 245 | 244 |
| 25 | 1 | 2 | 31 | 30 |
| 26 | 0 | 1 | 31 | 30 |
| 41 | 1 | 2 | 71209 | 71208 |

All cuts with left width at most forty have safe length at most 244.
This is an exhaustive finite statement about this entrance state, not
about every phase or a succession of changing cuts. The 41|1 cut has
the whole mass on the left and a single zero on the right. Its threshold
hit is precisely the original first terminal-one event. Deleting this
last coordinate has not constructed that event's clock more cheaply
in sweep count.

The initial balanced decomposition has block widths

    16,4,2,4,4,4,2,2,2,2.

The audit replays its driven cascade only through sweep 260. At that
time every block except the last is empty. The last block, initially
R_2, has received forty arrivals, emitted none, and grown to the full
width 42. Its state equals A^260 X. Thus the remaining wait of 70,949
sweeps is an ordinary full-width queue wait, rather than a collection
of smaller still-active queues. This explains exactly where the
decomposition loses its hoped-for width reduction.

## 5. Verification and decision

The audit checks (1)--(2), including the first failing endpoint, on all
proper cuts of small Catalan inputs. Infinite certificates are checked
against a complete isolated left cycle and independent full-state replay.
The finite tests also cover surplus cuts, first hits on returning phases,
and the known shielded control. They support the code; the all-input
criterion follows from the gate proof above.

Every width-42 prefix sweep, cascade update, and independent reference
sweep is charged in the saved result. The full reference separately
checks the 260-sweep entrance and the first terminal event. Neither that
reference nor the prefix construction is advertised as a fast counter.

The [audit](inert_cut_audit.py) and
[saved result](results/inert-cut-clocks.json) check 16,140 cuts on 2,838
inputs: all Catalan states of widths 2--8, plus all nonnegative words
of widths 2--5 and mass at most six. Of these cuts, 2,980 have certified
permanent independence. Every such Catalan input is separately verified
nonerodible. The small controls charge 64,279 prefix discovery sweeps,
117,615 full validation sweeps, and 235,230 isolated-factor validation
sweeps, plus the erasure classifier's work.

Discovering all 41 width-42 cut clocks costs 71,977 prefix sweeps and
2,860,867 gates. Their full-state comparisons are separate validation.
The 260-tick cascade uses 2,600 queue updates, of which 826 have a
nonempty input, and 10,356 local gates. Recomputing the remaining wait
from its reconstructed entrance costs another 70,949 prefix sweeps;
the old saved duration is not used as a stopping time. All eight listed
code/proof sources are hashed. Five unit tests pass.

Reproduce with:

    python -m unittest test_inert_cut_clocks
    python inert_cut_audit.py results/inert-cut-clocks.json

Close phase-coincidence acceleration by independent product cuts here.
The next constructive idea must either summarize actual boundary
interactions or provide a nonliteral constructor for the one-factor
threshold clock. Further choice of cut, suffix period catalogues, or
Chinese-remainder arithmetic does not supply either ingredient.
