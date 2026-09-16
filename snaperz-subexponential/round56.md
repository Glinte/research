# Round 56: canonical three-cell boundary states

The user authorized the next structural proof attempt: seek a canonical
cap/bulk invariant, beginning with the three-cell barrier from Round 55.
The target is to prove that every canonical lasso at width m>=436 with
mu=3 has M_C^2(a)!=a. Together with mu_436=3 and the one-cell decrease
bound, this would prove mu_m>=3 for all m>=436. It would not by itself
give subexponential physical pulse counting.

## Proof attempt

1. Derive necessary conditions for a normalized three-cell lasso to
   decrease, retaining the actual rooted periodic driver and carry.
2. Use exact backward reconstruction to distinguish canonical reachability
   from arbitrary admissible or coherently evolving streams. Check whether
   a finite boundary description is preserved under that reconstruction.
3. Validate new identities against independent finite gates and exhaustive
   small admissible examples. Use canonical finite runs only to falsify
   proposed invariants or verify initialization.
4. Record a proved invariant, a precisely scoped obstruction, or the exact
   remaining lemma. Do not treat an unbounded search or additional sampled
   persistence as a proof.

The new starting ingredients are Round 54's emission/cancellation theorem
and Round 55's exact two-lap shrinkage criterion. Fixed interior contacts
cannot be permanent, and coherent noncanonical streams can lose a front;
neither is a valid replacement for canonical reachability.

## Results

[The new proof note](boundary_ancestry.md) establishes an exact boundary
normal form. Write h=depth(C). In the sector

    C[-1]=h+1 and M_C(h)=M_C(h+1)=h+1,

a normalized three-cell lasso decreases precisely when its transient is
(h+3,0,0). More generally the decreasing b-cell caps, b>=2, are exactly
F^(-1)(w||1^(h+2)) for w in C_(b-2), giving Catalan(b-2) shapes independent
of the bulk period. Both canonical three-cell states at widths 436 and
437 satisfy the sector conditions and avoid the exceptional root cap.

The same note proves that every admissible non-all-ones-tail lasso has a
unique admissible predecessor. The predecessor-free seeds are exactly
finite Catalan prefixes followed by all ones. The canonical history starts
at the empty seed. This extends Round 54's inverse/observability formulas
to an exact seed characterization; the inverse formulas themselves are
not claimed as new. Bounded ancestry checks distinguish canonical
membership, other seeds, cycles, and an undecided budget exhaustion.

As a consequence the canonical width trajectory never repeats a lasso.
If its bulk period is bounded, its transient length must tend to infinity.
This does not prove that the period is bounded or that the front stays
positive starting at width 436.

## What the bounded reachability test found

Keeping the exact rooted canonical bulk at width 436 but replacing the
transient by (5,0,0) gives a decreasing three-cell state. At width 437,
transient (6,0,0) does the same and also has only even symbols. Exact
inverse histories reach different nonempty 32-cell seeds after 436 and
437 steps. Both histories replay forward without any tail replacement.

These examples exclude protecting every admissible cap by the actual
bulk alone at those widths. They do not exclude a joint cap/bulk invariant
or claim that the intermediate bulk phases equal the canonical history.
The proposed bulk sector is also not preserved at every canonical width:
the four-cell state at width 441 lies outside it.

## Validation

The [committed audit](results/round56-ancestry.json) checks all 8,734
primitive rooted mean-one cycles through period eight. The 1,296 cycles
in the sector support 12,876 normalized admissible three-cell states,
exactly one decreasing state per cycle. The focused suite passes 81 tests,
including the general b-cell normal form, exact ancestry, and independent
finite-gate replay of both same-bulk certificates.

```sh
python3 boundary_ancestry_audit.py > results/round56-ancestry.json
.venv/bin/python -m pytest -q test_boundary_ancestry.py test_contact_obstruction.py test_transposed_caps.py test_cap_boundary.py -W error
```

## Remaining proof obligation

The three-cell barrier remains open. A sufficient next theorem would show
that every future canonical three-cell state has a bulk in the specified
sector and a non-root cap. Neither clause is proved. The sector normal
form addresses the local boundary classification; controlling canonical
returns to that boundary remains the main missing step. A broader joint
invariant could instead handle boundary states outside the sector.

Do not repeat the same two initialization checks or extend the finite
width scan as a substitute for that closure theorem. Exact ancestry is
a reachability diagnostic, not a bounded representation of all histories.
No subexponential pulse-counting consequence has been established.
