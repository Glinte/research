# Pulse table

[pulse-table.csv](pulse-table.csv) is the unmodified CSV export of the first
worksheet in the [user-supplied pulse spreadsheet](https://docs.google.com/spreadsheets/d/1TsWICwHCjPV0JRmxDnU5vnZZ8W_uuXsN2pIdI00WaHc/edit),
downloaded on 2026-09-14. It preserves all exported columns, notes, and blank
rows, including the separate drive periods from 12 to 56 game ticks.

Export URL:
<https://docs.google.com/spreadsheets/d/1TsWICwHCjPV0JRmxDnU5vnZZ8W_uuXsN2pIdI00WaHc/export?format=csv>

SHA-256 of the saved full export:
`688792aecf96eb80b8c873538d9a8850aa9a55da9923113630f28cb1e64ec096`.

[pulses-12gt.csv](pulses-12gt.csv) extracts the nonempty values in the
`12 gt period` column as exact decimal integers. It contains 116 measurements:
every length 1–96, then even lengths 98–136. This matches the coverage described
in the rounds 1–34 ledger.

**Length 94 has a known discrepancy.** Both CSVs preserve the supplied
12 gt count. See the [independent recount](#length-94-recount) below
before using this row to check a counter.

The `pulses` field is the physical count T_L. The column heading's drive period
is a physical timing parameter; it is different from the canonical Catalan
orbit period p_L. Entries labelled `loops` in other columns are retained
verbatim in the full export and are not terminating pulse counts. The source
also reports known inaccuracies in some AVX loop-detection results.

## Validation

The extract was checked against the full export, including all lengths and
integer values. Counts at lengths 1–40 independently agree with
`scalar_counter.streaming_count`. Larger values are supplied measurements
and were not independently recomputed during this import. No floating-point
conversion was used.

A later layer-clock audit checked all lengths 1–69 and the even
lengths 70–98. Of the 84 entries checked, 83 agree. Length 94 is
the only discrepancy in that range.

The CSV export represents one worksheet and does not preserve spreadsheet
formulas, cell formatting, comments, or other worksheets.

## Length 94 recount

| 12 gt pulses at length 94 | Count |
|---|---:|
| [Worksheet export, cell B95](pulse-table.csv#L95) and [extract](pulses-12gt.csv#L95) | 2,723,605,247 |
| Recomputed from the physical sweep and the packed orbit | 2,723,606,257 |
| Recomputed minus supplied | +1,010 |

The [direct physical sweep](../payload_record_audit.cpp) starts
with all 95 cells occupied and keeps the payload in the row. At
the supplied count the payload is still in **cell 90** (numbered
from zero). Cell 0 contains only two units. Exactly 1,010 further
pulses bring all 95 units to cell 0 for the first time.

Two independent period implementations find an ordinary period of
2,723,606,350. The [inverse sweep audit](../prefix-lift.md#independent-audit)
counts 383,059,652 terminal visits, so the parity bit is zero.
The [layer clock](../layer_clock.cpp) also reports zero and takes
1,361,803,175 paired steps. The pulse count is therefore
2,723,606,350 − 94 + 1 = **2,723,606,257**.

To reproduce the counts, run from this directory. The physical
replay is the slowest. Its second argument caps the pulse count
and its third requests the row at the supplied measurement.

```sh
g++ -O3 -std=c++17 ../payload_record_audit.cpp -o /tmp/snaperz-data-direct
/tmp/snaperz-data-direct 94 2800000000 2723605247
g++ -O3 -std=c++17 ../layer_clock.cpp -o /tmp/snaperz-data-layer
/tmp/snaperz-data-layer 94
g++ -O3 -std=c++17 ../prefix_lift_audit.cpp -o /tmp/snaperz-data-audit
/tmp/snaperz-data-audit 94 2800000000
```

The audit prints width, period, terminal visits and phases ending in
`4000`, in that order. Its last argument caps the number of sweeps.

For a quick check, [recount-94.json](recount-94.json) saves the
first line of the physical replay. The following test runs the last
1,010 pulses from that row in Python and independently recovers the
pistons by reversing 1,010 ordinary sweeps from the packed root.
It relies on the saved checkpoint for the initial part of the lap.

```sh
(cd .. && python3 -m unittest test_payload_records.PayloadRecordTests.test_recount_94)
```

The two source files agree on the supplied value. The cause of the
difference from the packed model is unknown.
