# Complete Q returns with two large parameters

The subsequent [threshold-eighteen extension](seven-boundary-threshold.md)
covers the larger domain with two parameters >=18 using 945 rules.
The threshold-64 table below remains available as the API default.

For Q(b,a,c)=(1,1,b,1,a,c,1), the positive first Q return is now
computable in polynomial time in binary mass whenever

    b>=1, a,c>=0, and at least two of b,a,c are >=64.

The result includes the exact endpoint, ordinary elapsed time,
terminal-one count and head-one return count. The three-large case uses
the existing bulk table. The remaining three faces have one bounded
parameter and are covered by 956 complete unbounded rules.

This closes the missing a=2 returns at arbitrary b residues within the
stated domain, as well as every other small middle parameter, small
positive first parameter, and small last parameter. The domain is not
invariant: targets with two small parameters still occur. This theorem
does not count a complete orbit by itself.

Code: [face constructor and evaluator](seven_boundary_faces.py).

## 1. The finite source partition

The source faces are disjoint because exactly one parameter is below 64.
The constructor uses these seven families:

| Small parameter | Range | Modulus | Rules |
| --- | --- | ---: | ---: |
| b | 1 through 63 | 4 | 204 |
| c | 0 through 63 | 4 | 212 |
| a | 0 through 2 | 4 | 48 |
| a | 3 | 12 | 144 |
| a | 4 through 6 | 4 | 48 |
| a | 7 | 12 | 144 |
| a | 8 through 63 | 4 | 156 |

Only a=3 and a=7 require the three-unit transfer. The nested outer
transfer occurs only on the two previously identified a=3 residue
quadrants. Using modulus twelve everywhere is unnecessary: the mixed
partition reduces the construction from 12033 rules to 956.

Each source residue box is explored over its full unbounded domain.
Every branch ends at its positive first Q visit. Native operations are
positive first head-one returns; compressed transfers carry proved
Q-avoidance conditions and exact weights. The existing exact geometric
partition check verifies complete, disjoint coverage of each source box.

The completed constructor has 576 nonempty initial residue boxes and
69684 symbolic pre-states. Its largest branch has 1805 operations and
59 arithmetic jumps. Endpoint coordinates remain constants or original
coordinates plus fixed offsets. Clock degree is at most three, and
terminal/head-one count degree at most two.

The operation limits are verified assertions: any unfinished domain
would make construction fail. They do not bound the input parameters.
Both finite construction and coefficient sizes are independent of mass,
so selecting and evaluating a rule has polynomial binary-mass cost.

## 2. Independent checks

Five tests pass, including ordinary returns with every allowed small
parameter value and binary controls on every rule. The separate
[audit](seven_boundary_faces_audit.py) independently replays one positive
ordinary first Q return for each of the 956 rules. It checks 7796930
sweeps and 46781580 local gates. Each rule also has a numerical-macro
control with parameters up to 1004 bits and clocks up to 3010 bits.
The [saved report](results/seven-boundary-faces.json) records eighteen
source hashes. These finite checks validate the implementation; the
full-domain claim comes from the unbounded symbolic construction.

## 3. What remains

The separately proved [thin-transfer extension](seven-boundary-thin-transfer.md)
also resolves some one-large-parameter cases, including Q(12,0,c),
but complete first-Q coverage at those corners is still missing. A
bounded exploratory construction with b>=1,a>=0,c>=0 fails on families
such as Q(b,2,1) and Q(b,2,4). Increasing its operation limit alone does
not sum the unbounded transfers observed there.

For the next counting interface, fix mass and use the section
Sigma={Q(b,a,c): b>=1 and min(b,a,c)<64}. Its two-large faces have one
free coordinate. A first Q return from this theorem followed, when
needed, by the proved bulk exit gives a first Sigma return. Turning
that composition into compact weighted interval maps would allow sums
of long return runs. The subsequent [interval compiler](seven-boundary-section.md)
now supplies this native map construction, with a uniform piece bound.
Its global component counter and corner sources with two small parameters
still need implementation or a different section.

Even a complete fixed-width-seven solver would need a growing-width
construction bound before it implies the original canonical exp(o(n))
counter. Neither exponential canonical period growth nor a general
counting lower bound follows from these face rules.

```sh
python seven_boundary_faces_audit.py
python -m unittest test_seven_boundary_faces -q
```
