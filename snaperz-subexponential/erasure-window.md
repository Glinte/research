# Erasure plateaus of length 64 at every width from 5376

Put t=246317 and write O_n for the all-one word. There is a fixed
4100-cell Catalan word U and a primitive 64-cell Catalan word V with

    G^t(O_(5376+64j+r)) = U || V^j       (j>=0, 0<=r<64).    (1)

Both words are explicit. Split the state in the
[finite certificate](results/erasure-window.json) after cell 4100.
Thus the all-one erasure clock satisfies

    H(O_n) = H(O_(64 floor(n/64)))       (n>=5376).         (2)

This strengthens the [32-cell plateau law](all-one-erasure-plateaus.md)
at large widths. Neither 5376 nor 64 is claimed optimal for equality
of final erasure times. The widths 128 and 224 already have different
[erasure clocks](erasure-front-counterexample.md). In particular
the lower cutoff matters. Equation (2) also gives the corresponding
stopped-sweep absorption times. The ordinary period can be larger
and is not determined by (2).

## A three-marker test

For any proposed k,d,t with k>=0 and d>0, run the eroder only at width
k+d. In that run follow the widths left, inside, right of the retained
prefixes originally of lengths k, k+d-1 and k+d. At a positive marker
m replace m by m-[y_(m-1)>0] where y is the ordinary sweep before
deletion. A zero marker stays at zero. This uses the isolated terminal
bit, since a boundary gate into a suffix preserves positivity of the
left occupancy. Balanced-prefix coupling makes each marker identify
its exact eroder endpoint.

Check two conditions.

1. At every step through t the difference right-left stays equal to d.
2. At t the two markers left and inside coincide.

Condition 1 says that widths k and k+d have equal t-bit deletion
records, since they lose exactly the same number of cells at every
step. The [repeated tile identity](erasure-bulk.md) therefore applies
starting at k with period d, whether or not either is minimal. The
first k inputs give U, the next d give V. Condition 2 and monotonicity
make every residual width 0,...,d-1 give an empty extra prefix.
Together these prove (1) with the supplied parameters. A nonempty
U then gives equality of the first hitting times within each block.
For U empty the hitting-time conclusion still holds for j>=1.

## Finite calculation

The [verifier](erasure_window.cpp) uses an ordinary integer carry
sweep. It checks all intermediate differences and exits at the first
failure. A fourth marker for k-1, when available, tests minimality of
the record start. The computation uses 1,194,923,213 gates and four
integer marker updates per step. No long trajectory is stored.

| Quantity | Value |
| --- | ---: |
| First merge of 5376 and 5439 | 246317 |
| First differing bit of 5375 and 5439 | 246168 |
| Remaining width of 5375 | 4072 |
| Remaining width of 5376 and 5439 | 4100 |
| Remaining width of 5440 | 4164 |

V starts with 16 and its cell at offset 32 is 2. Thus period 32
and every divisor of 32 fail. The exact record period is 64 by
the spatial-period theorem. The fourth marker shows the *record*
preperiod is exactly 5376 at this horizon. The merge time is also
sharp for (1) at these widths since 5376 and 5439 had distinct
endpoints at every earlier time.

Reproduce with

    g++ -std=c++17 -O3 erasure_window.cpp -o /tmp/snaperz-eraser
    /tmp/snaperz-eraser 5376 64 246317
    python -m unittest test_erasure_window test_erasure_bulk

Tests replay the entire certificate, compare the verifier with direct
separate erasures on smaller windows including failures, and compare
the minimal periods with the independent row constructor. The result
skips arbitrarily many input copies at fixed t. The work to certify a
new horizon still depends on that horizon.
