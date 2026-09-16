# Verification and provenance

Status on 14 September 2026: self-audit with AI assistance, **no independent
expert review received**. Passing finite checks is not a proof of an
all-length statement, novelty, or a complexity lower bound.

## Checks performed for this packet

The independent implementation in `check.py` imports no project modules.
“Independent” here describes the implementation, not an independent human
review or independent provenance of the underlying physical model.

| Check | Completed scope |
| --- | --- |
| Catalan cardinality and sweep permutation | Every state for 1<=n<=8; 2,055 states in total |
| Local gate, inverse, prefix preservation, cumulative rule | 13,466 state/gate combinations |
| Canonical period, midpoint bit, physical first-retraction count | Every length 1<=n<=24, compared to a separate block-containing pulse implementation |
| Saved pulse-data agreement | All 24 counts equal the project's exact-integer CSV entries |
| Recognition fingerprints | All n=4 cycles and the ordinary-whirling mismatch in `problem.md` |
| Selected existing proof checks | 173 tests passed with warnings treated as errors |

The selected project test command was:

```sh
.venv/bin/python -m pytest -q test_itinerary_obstruction.py test_rotor_period.py test_rotor_clock_obstruction.py test_rotor_position.py -W error
```

It completed in 1.68 seconds in this environment. The preceding Round 52
work recorded a full-suite run of 944 tests at source commit `4032573`;
that full suite was not rerun for the document-only packet. Neither the
large endpoint-wiring search nor the million-width front computations
were rerun during packet preparation.

The archive was extracted separately and its checker output compared to
the saved JSON. Archive entries, CRCs, local Markdown links, and repeatable
archive construction were also checked.

Follow-up after the user's reminder about previous whirling work:
Round 53 adds 24 passing tests for four precise Catalan whirling actions,
the recovered guarded-swap factorization, and a five-state certificate.
All 32 order/direction choices in the named n=3 actions fail the Snaperz
cycle fingerprint. The original `r14d.c` factorization routine was also
rerun through n=8: 13,466 checks, zero failures. These results are recorded
in source commit `dd1f9db`; their project test file and large fingerprint
JSON are not part of the archive. The five-state proof itself appears in
[the literature comparison](literature.md) and can be checked directly.
The standard-library packet checker is unchanged.

## Lean source status

The sibling `snaperz-p12` repository was inspected at commit
`d3305fae4c26113910a2f2d9a7e313905b6bffc9`.
Its source contains:

- `SnaperzP12.p12_always_retracts` in `SnaperzP12/Final.lean`, line 552;
- `ordinarySweepEquiv` in `SnaperzP12/Catalan.lean`, line 93.

No `sorry`, `axiom`, or `admit` text matches were found in that source
directory. The Lean/Lake toolchain and compiled project modules were
unavailable here, so this task did not perform a fresh kernel check.
The termination theorem must not be described as formal verification of
the packet's midpoint formula, rotor deductions, or algorithmic claims.

## Data and historical results

The saved spreadsheet export was imported on 14 September 2026 from
the [user-supplied table](https://docs.google.com/spreadsheets/d/1TsWICwHCjPV0JRmxDnU5vnZZ8W_uuXsN2pIdI00WaHc/edit).
Its full-export SHA-256 is
`688792aecf96eb80b8c873538d9a8850aa9a55da9923113630f28cb1e64ec096`.
The 12-game-tick extract has 116 entries: lengths 1–96 and even lengths
98–136. The earlier import validated counts through 40 against the
project's scalar counter. Large table entries remain supplied measurements;
they were not newly recomputed in this task.

The sibling `snaperz-extenders` source was available at
`ccf6ebc1d5f78ccb3f8624d66956df92dabc73ca`. The local counting project's
pre-review baseline is `4032573`; problem preparation began in `daa4468`
and proof/literature notes in `aac7a22`. Its original `notes.md` records
rounds 1–34, followed by separate documents through Round 52.

The supplied 75-section overview is reconciled in
[a separate table](ledger-reconciliation.md). Its numerical success
probabilities have no supplied calibration and are not used in this packet.

## What an external review should resolve

1. Is the exact local action a known Catalan/whirling-type permutation
   under a different representation?
2. Do the short separation and common-period arguments hold with the
   stated hypotheses, and are their consequences already known?
3. Does a relevant existing theorem apply to the canonical length-only
   family, rather than only arbitrary initial states?

The literature search is targeted. The absence of an identification is
not evidence sufficient to label the problem a new frontier problem.
