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

The CSV export represents one worksheet and does not preserve spreadsheet
formulas, cell formatting, comments, or other worksheets.
