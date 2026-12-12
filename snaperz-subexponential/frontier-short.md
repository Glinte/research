# Shorter ternary counters in the ordinary sweep

Here are two alternative finite programs for the
[circular ternary counter](frontier-counter.md). The first gives
an occupancy bound of seven. The second reduces the width per
trit by a factor exceeding 288 compared with that counter.
For each integer r>=1 the following widths and **primitive**
ordinary periods are attained by silent Catalan cycles.

| Occupancy at most | Width | Primitive period |
| --- | ---: | ---: |
| 7 | 296787539 r - 535 | 889269419 (r+1) 3^r |
| 8 | 50500133 r - 1113 | 151410311 (r+1) 3^r |

These cycles concern arbitrary balanced inputs. They give no
lower bound on the packed-root periods. For a smaller occupancy
bound see [the cap-six binary counter](frontier-six.md).

## Finite certificates

Keep the bit convention of the original counter. In symbol order
0,1,2,# the pairs (u,v) are (0,1),(0,0),(1,0),(1,1).
Take the following parameters, including physical controller
shapes indexed by u+2v.

| Cap | Spacing k | Controller shapes | Symbol length D | Symbol mass C |
| --- | ---: | --- | ---: | ---: |
| 7 | 541 | 1212, 22101, 3012, 2112 | 546570 | 29 |
| 8 | 1120 | 203011, 400201, 313, 412 | 45009 | 35 |

The exact words are the [SEVEN and EIGHT templates](frontier_short.py).
In each, use

    (1+u), first, (2-u), between, (1+v), second, (2-v), end.

The four named subsequences are compressed as alternating zero-run
lengths and literal positive letters, starting and ending with run
lengths. The sequences first and second are respectively

* for cap seven, 177559 zeros and the word 0^260354 1 0^107090,
* for cap eight, 24990 zeros and 16777 zeros.

For all sixteen pairs of initial controller c and input symbol x,
the output is the word of c. The final controller is # if x=#,
otherwise (x+1) mod 3 for c in {0,#} and 2-x for c in {1,2}.

These finite identities can be checked by the
[short ordinary orbit routine](frontier_six_register.py).
Set P=4+3k. For each positive letter a use the first entry of
A^(P-1) J^a(0 || Z) as the emitted letter, then apply A to the
remaining entries to get the next controller Z. Each run of j
zeros gives j output zeros and A^(Pj) on Z. The checker verifies
every shape used for powering is Catalan on its mass, with at
most nine sites, and returns within 500 sweeps. It tests the
occupancy bound over each full local orbit and after partial
injections. All words in a template have identical zero-run
lengths with just one longest run per symbol.

## Lifting the certificates

Use the [section construction](frontier-counter.md#4-initial-state-balance-and-occupancy)
on r copies of the symbol for zero and the controller shape for #.
For its mass t take

    m = rD-1,         d = m+rC+t-1.

Use k ones after each of the m active entries. The width is
(k+2)m+rC+t+2, and the same prefix inequalities prove balance.
The controller occupies fewer than d sites and the checked
local orbits and partial injections give the required cap and
silent terminal by the same retiming proof. A physical return
is at an active boundary, then at a symbol boundary by the
unique longest run. Therefore the
[primitive circular period](frontier-counter.md#2-a-circular-queue-implementing-a-pass)
of (r+1) 3^r symbols applies without shortening. Multiply by
PD+C ordinary sweeps per symbol, or by (k+1)D for the count
of head-one returns. This gives the table.

```python
from frontier_short import EIGHT, SEVEN

assert EIGHT.count(16).period == 151410311*17*3**16
assert sum(len(u)*k for u, k in SEVEN.code_parts(16)) == SEVEN.width(16)-1
```

Run `python -m unittest test_frontier_short` for the
[tests](test_frontier_short.py) of the finite identities, size,
balance and arithmetic factors.
