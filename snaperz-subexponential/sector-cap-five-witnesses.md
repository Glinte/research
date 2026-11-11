# The next occupancy cap already permits a native period of 180

The [cap-four sector theorem](sector-bounded-four.md) gives a uniform
period bound of twelve. At cap five, the periods thirty and sixty do
not exhaust the new behaviour: there is also a primitive eighteen-cycle
at width twenty-two. Independent silent products consequently give a
native cap-five cycle of primitive period 180 at width thirty-eight.
No unbounded-period family or uniform cap-five upper bound is proved.

## Exact witnesses and a silent product

Here are four S_0 roots; the exponent denotes repeated zero coordinates.

| Primitive period | Width | Root | Maximum occupancy over cycle |
| --- | --- | --- | --- |
| 4 | 6 | (1,3,1,1,0,0) | 4 |
| 18 | 22 | (1,1,3,1,0,2,1,3,3,3,0,2,0,2,0^8) | 5 |
| 30 | 10 | (1,1,3,1,0,2,0,2,0,0) | 5 |
| 60 | 12 | (1,1,3,1,0,2,0,2,1,1,0,0) | 5 |

The [saved exact orbits](results/sector-cap-five-witnesses.json) verify
each finite claim: all listed phases are distinct, the next phase is
the root, sector membership alternates, and the terminal cell is always
zero. The script uses both the scalar sweep and the tuple implementation
to check every transition. This is a finite witness proof, not a fitted
period formula.

Concatenate the roots of periods four, eighteen and thirty. Each block
is Catalan, has even width, and ends in zero at every phase. Its final
cell is still zero after its internal sweep, so the gate to the next
block is idle. The blocks therefore evolve independently. The product
is Catalan and begins in S_0; during an S_1 phase, each boundary pair is
(0,positive even), which is good. Its primitive period is exactly

    lcm(4,18,30) = 180,

and its width is 6+22+10=38. Its maximum occupancy is five and terminal
count is zero. Adding any number of the four-cycle blocks gives further
examples of the same period at widths 38+6r. This supplies no growing
period sequence. The silent-product argument is already used elsewhere
in this project; the new ingredient is the native eighteen-cycle.

## A six-step driven return problem exposed by these examples

The eighteen-, thirty- and sixty-cycles all have the same first-three-cell
trace, repeated every six sweeps:

    113, 202, 130, 400, 310, 213.

Delete that head temporarily and view its effect on the remaining suffix.
The incoming signed flux is

    f = (1,0,0,0,-2,1).

At each sweep, add f_t to the suffix's first cell and perform its ordinary
internal sweep. The corresponding allowed pre-sweep first-cell values are

    {1,3,5}, {0,...,5}, {0,2,4}, {0,...,5}, {2}, {0,...,5}.

These conditions retain both the left boundary's good-pair condition and
the head's prescribed pull at phase four. They follow directly from the
gate rule. Given a suffix satisfying them throughout, its head trace
remains the displayed one, so this is an exact forced-suffix formulation.
The finite witnesses are checked against it at every phase.

One six-step return acts on the suffix with primitive period three, five,
or ten in the three examples. For the eighteen-cycle, the fourth full
coordinate at successive six-step returns is 1,5,3. Thus even a fixed
six-periodic head can support a genuinely longer downstream period.
In the sixty-cycle, that coordinate still has five-step return period;
the additional factor of two occurs farther right.

This identifies a concrete smaller return problem to investigate. It
does not accelerate it: the implementation here still performs six
literal suffix sweeps per return. Nor do these examples show that the
period multipliers can be iterated arbitrarily.

## What the exploratory search does and does not establish

A complete capped S_0 scan through width twenty found only periods
2,4,6,12,30,60. Width twenty-two adds exactly one eighteen-cycle, among
5,481,906 initially capped S_0 states. Its complete cycle histogram was

    4:1797, 6:656, 12:4365, 18:1, 30:152, 60:377.

Those scans suggested the witness; the saved full orbit is enough to
verify the theorem above without reproducing the large search. A second
width-twenty-two pass extracted the explicit root. A bounded template
probe around it tested 3,360 inputs, spending 27,915 sweeps and 2,802,249
gates: only the displayed eighteen-cycle stayed capped. Every other input
exceeded five before the 20,000-sweep limit. These costs are exploratory,
separate from the fresh finite-witness validation.

The simple cap-four certificate extension also failed: with the displayed
six-phase incoming profile, continuation windows of four, five and six
cells admit recurrent paths with different first-coordinate outputs.
This is a failure of that particular local forcing test, not an
impossibility theorem for other certificates or period bounds. Do not
infer an all-width cap-five classification from the current census, or
keep enlarging that census as the main next task.

The standalone check is:

```sh
python sector_cap_five_witnesses.py
```

It validates the four component orbits, the entire 180-cycle product,
and every driven-suffix transition, recording hashes and separate work
counts. The canonical subexponential counting objective remains open.
