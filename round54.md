# Round 54: reconstruct the cap dynamics and prove equal-size cancellation

Date: 2026-09-14.

**Outcome:** equal-size cap cancellation is proved. More generally every
shrinking update is exactly F followed by rightmost-peak deletions. The
proof holds for any admissible ultimately periodic Catalan stream, without
assuming a fixed bulk period or a canonical block language. The canonical
permanent-front conjecture remains open.

The next invariant must retain the actual bulk information: a separate
argument shows that a cap-only relation allowing every admissible
power-of-two tail can erode every cap. This is an overapproximation
obstruction, not a counterexample to the canonical front.

The user authorized the permanent-front proof effort: begin with equal-size
cap cancellation, then use the actual synchronization rule to search for
a preserved nonemptiness/contact condition. This is a structural theorem
target; no subexponential pulse-counting consequence is currently known.

The supplied ledger states the cap transition but its later transposed-front
scripts are absent from this checkout. Reconstruct the canonical carrier
lassos from the inverse pair gate, independently compare them with direct
finite-width transducer orbits, and make the synchronization convention
explicit before relying on the reported large-width data.

The first proof target is

    n_(m+1)=n_m  =>  K_(m+1)=F(K_m),
    F = inverse of the opposite-order ordinary sweep.

The ledger gives F(K_m)=v 1^a 0^r and K_(m+1)=v w 0^h'. Equal size
therefore implies sum(w)=a. Investigate whether the inverse-gate stream
already forces w=1^a 0^(len(w)-a), independently of special canonical
block patterns. Treat this as a lemma to prove, not an empirical inference.

For the subsequent front work, quantify over the actual carrier extension.
A bound of 192 ECO edits applies only during period 64; it is not an
all-width invariant. Neither bounded surgery nor persistent sampled
contacts is a proof of permanence.

## Completed mathematical work

[The cancellation proof](cap_cancellation.md) reconstructs the infinite
carrier update, proves its cap and preperiod conventions, and gives the
key universal emission lemma. If total emitted mass is at most initial
carry a, the output is an initial run of ones followed by zeros; a
positive input before exhaustion would make the total jump to a+1.

Combined with n'-n=sum(w)-a, this yields

    n'<=n  =>  K'=pi^(n-n') F(K).

It also gives an exact boundary distinction: non-growing transitions
synchronize within the periodic driver's initial run of zeros. Growing
transitions continue past that run. The proof uses the actual first
synchronization, not an arbitrary stopping point.

[The boundary analysis](cap_boundary.md) separates an autonomous prefix
of the infinite carrier from a contact in its finite completed cap. A
three-state zero-terminal cycle gives a small example where the former
persists and the latter disappears. An explicit family of periodic tails
then shows why quantifying over every possible bulk realization is too
strong for a cap-only nonemptiness invariant.

## Reconstruction and checks

`transposed_caps.py` computes minimal carrier lassos directly from the
inverse gate, independently of the old scripts. Its separate finite-width
implementation validates the spatial/time transposition conventions.

```sh
python3 cap_audit.py --width 250000 --output results/round54-caps.json
python3 cap_boundary.py > results/round54-boundary.json
.venv/bin/python -m pytest -q test_transposed_caps.py test_cap_boundary.py -W error
```

The canonical reconstruction took about 86 seconds in this environment.
It reproduces first nonzero preperiod at width 436 and period doublings
at widths 1, 2, 6, 16, 452, and 246200. In particular mu_246200=4099,
rho_246200=64. At width 250000, mu=4130, h=2, and the cap has size 4132.

Among positive-parent transitions through that width there are 208,497
equal-size steps, 21,671 shrinking steps, and 19,396 growing steps.
The implementation checks the emission and mass identities at each such
step; 4,566 transitions additionally compare the full cap identity.
There are 69 independent comparisons with complete finite-width state
orbits. The reconstructed factor at 4026|4072 has period 304,508 and
zero terminal coordinate at every phase, agreeing with the supplied ledger.

The focused suite has **57 passing tests**. It includes exhaustive finite
emission words, 2,799 small admissible lassos, literal Dyck-peak deletion,
and forced erosion on all 2,055 nonempty Catalan caps through size eight.
No new all-width front theorem is inferred from the finite reconstruction.

## Remaining proof obligation

Find a predicate I(K,C) that includes a verified canonical starting state,
is preserved by the exact joint carrier extension, and excludes an empty
cap. A proposed invariant may use the recovered factor, its phase, and
the actual rooted periodic word. It must handle future period doublings
or prove they cannot occur. The cancellation theorem now removes all
extra boundary work on equal-size steps; it does not settle this joint
closure condition or imply faster physical pulse counting.
