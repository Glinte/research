# Snaperz recognition and proof-review packet

Prepared 14 September 2026 with AI assistance. **External review is pending.**
The packet makes no claim of established novelty or general hardness.

Start with [the problem statement](problem.md). It defines the entire finite
dynamical system, gives small cycle fingerprints, and asks whether this
precise map or canonical orbit is already known.

The other materials are optional follow-ups:

- [Selected arguments](proofs.md): branch-word separation, rotor obstructions,
  and a conditional counting reduction, with explicit hypotheses.
- [Literature comparison](literature.md): primary sources and the exact
  mismatch with ordinary cumulative-coordinate whirling.
- [Audit record](audit.md): what was checked, what was inherited, and what
  still needs independent review.
- [Ledger reconciliation](ledger-reconciliation.md): qualifications and
  later results affecting the supplied structural overview.
- [Standalone checker](check.py) and [recorded output](checks.json).

## Reproduce the small checks

Using Python 3 and its standard library, from this directory:

```sh
python3 check.py > /tmp/snaperz-review-checks.json
```

The resulting JSON should equal `checks.json`. Run without Python's `-O`
flag: assertions implement the checks. This program has no project imports,
network requests, or third-party dependencies.

## Rebuild the shareable archive

```sh
python3 build_bundle.py
```

This writes `snaperz-review.zip` using an explicit file list and fixed ZIP
metadata. It contains the review documents and checker, including this
README and the builder. The historical research repository is unnecessary
for these small checks. Provenance references to numbered research rounds
identify longer source documents; those documents and large historical
experiments are not bundled.

A useful reviewer response can be one existing-model identification, a
reference with matching hypotheses, or a counterexample to one stated
argument. Reviewing every historical experiment is not the initial request.
