# A centered flux ambiguity at width 49

Use inverse time from the packed root, with sites indexed from
zero. Put \(S_i=[x_i>0]\), \(M_i=S_{i-1}S_i\) and
\(F_i=x_{i-1}(1-S_i)-S_{i-1}\).

**At phases 26022 and 264741 of the same packed lap**, the
five supports \(S_{33},\ldots,S_{37}\) agree at every relative
time in \([-272,272]\). Thus all four masks
\(M_{34},\ldots,M_{37}\) agree, along with every support
observation on these sites, even with temporal radius greater
than \(5n\). Yet \(F_{36}\) at the centers is 2 and 1 respectively.

For the longer common interval take reference phases 25844 and
264563. The five supports agree from offset \(-104\) through
450 inclusive, and the four-mask words differ just outside
both ends. Over these 555 ticks the common supports and both
flux readings are 21-periodic. The fluxes differ on 52 ticks,
with the exact schedule

| Offset modulo 21 | First flux | Second flux |
|---:|---:|---:|
| 0 | 1 | 2 |
| 10 | 2 | 1 |

The displayed centers use offset 178. The net flux difference
is zero over each full 21-tick period. This obstructs exact
pointwise recovery on this strip and time scale. It leaves
open the number of distinct flux histories over longer windows.

The [certificate](test_rank_mask_centered_packed.py) generates the two
intervals directly from the packed root and checks that no
earlier return intervenes. Run
`python -m pytest -q test_rank_mask_centered_packed.py`.

## Where the incoming paths stop

The amount and the [last occupied site](rank-mask-endings.md)
give different information. Following each incoming path beyond
the observed band gives these counts on the same 555 ticks.

| First amount | First last site | Second amount | Second last site | Ticks |
|---:|---:|---:|---:|---:|
| 1 | 37 | 1 | 38 | 52 |
| 2 | 38 | 2 | 39 | 54 |
| 2 | 38 | 1 | 38 | 26 |
| 1 | 37 | 2 | 39 | 26 |

This accounts for all 158 positive transfers at cut 36. Of the
52 with different amounts only 26 also differ in last site.
The centers 26022 and 264741 fall in the third row, so their
paths both end at site 38. The last site can vary even at a
fixed amount because occupied sites farther right influence
the number of stays. These five common site supports are a
narrower observation than the full band in the endpoint test.
