# Every cubic-channel endpoint has an exact continuation

The [cubic seven-cell channel](seven-cell-nested-channel.md) now has a
proved continuation covering every one of its endpoints. Depending on
one small coordinate, the continuation is either one or two native
first returns to the same section. Their complete endpoint, ordinary
clock, terminal-one count and head-one return count have direct formulas.

The combined paths compile to thirteen interval pairings and eighteen
polynomial-weight pieces at a sufficiently large fixed mass. The
[polynomial orbit counter](polynomial-interval-orbits.md) sums their
weights without enumerating their points. These paths are not closed
ordinary cycles. The subsequent [boundary theorem](seven-boundary-cycles.md)
constructs W's first entrance to a coarser section and closes one residue
class; that continuation is separate from this thirteen-pairing compiler.

Code: [seven_channel_followup.py](seven_channel_followup.py),
[symbolic certificate](seven_followup_certificate.py), and
[path compiler](seven_channel_paths.py).

## 1. The complete continuation rule

As before, S consists of head-one seven-cell states with at least four
tail coordinates at most six. Let q>=5, B>=12 and 2<=e<=6. Define

    Z=(1,1,B,4q,3,4,e),
    Q=(1,B,0,4q-1,3,4,e+2),
    W=(1,1,B,4,3,4q,e),
    M=B+4q+e+9.

Z and W belong to S. The ordinary head-one return from Z to Q costs
two sweeps and zero terminal-one visits. Q belongs to S exactly when
e<=4. The following alternatives are therefore exact:

* For e=2,3,4, Z -> Q is the first S return. The next first return is
  Q -> W, with clock (q-1)(M+12)-2, terminal count 5(q-1), and
  8q-9 head-one returns.
* For e=5,6, the first S return from Z is W, with clock
  (q-1)(M+12), terminal count 5(q-1), and 8(q-1) head-one returns.

In both cases the total Z-to-W passage has

    clock=(q-1)(M+12), visits=5(q-1), T steps=8(q-1).       (1)

The cubic channel ends at Z with B=5k+12>=17 and e=a-12 in {2,...,6}.
Thus the rule covers every endpoint of that theorem, not only its
displayed cubic subfamily.

## 2. Proof by a thinner controller region

Write P(b,d,a,c)=(1,b,3,d,a,c) for the six-cell tail at head one.
The normal eight-step table in the preceding channel proof remains
valid under the new guards

    b>=10, d>=4, b+d>=22, 9<=a<=13, c>=7.

It sends P(b,d,a,c) to P(b-4,d+4,a,c), with clock M+12 and five
terminal-one visits. Every pre-state and its endpoint are outside S.
The lower a values make the old a>=14 proof inapplicable, so this is
checked separately on the whole unbounded domain. At the potentially
tight sixth step, c+5, b-2 and d+4 are all greater than six.

At b=6, d>=16 and the same a,c bounds, just the first six T steps
give the first entrance

    P(6,d,a,c) -> (1,c+5,4,3,d+4,a-7),
    clock=d+a+15, visits=4.                              (2)

The first five noninitial phases stay outside S; the endpoint belongs
to S because a-7 is between two and six.

One T step from Q gives

    P(4q-2,4,e+7,B-5),
    clock=B+1, visits=1.                                (3)

Here 9<=e+7<=13, B-5>=7 and b+d=4q+2>=22. Apply q-2 normal
transitions. They end at P(6,4q-4,e+7,B-5), to which (2) applies.
This proves Q -> W and excludes every intervening S visit. Adding
the initial Z -> Q step yields the two alternatives in section 1.

The [symbolic verifier](seven_followup_certificate.py) independently
checks the normal region, exit, Q lead and Z lead. It uses exact
unbounded interval domains and the bounded physical observation
prefix for each head-one excursion. The four identities have respectively
2,1,1,1 final boxes; equality and inequality splits are exhaustive.
No numerical threshold substitutes for infinity.

## 3. Compiling connected native paths

At fixed mass M, the original source family is

    Y=(1,2,0,2,4q,A,4),       A=M-4q-9,
    k=floor((A-14)/5),       e=A-5k-12.

Refine q into its five residue classes. On each chart, k and B=5k+12
are affine and e is constant. The existing compiler supplies Y -> Z
as a reflected interval pairing with quadratic weights. Place the
following Q and W charts in the same q order as Z. Their native edges
are translations with affine or constant weights given in section 1.

Every residue chart has either three nodes and two edges, or four nodes
and three edges. The five e values occur once each when all charts are
nonempty. There are therefore thirteen pairings and eighteen weight
pieces, independent of M. Small shells simply omit empty charts.

These node sets are disjoint. Y has second physical coordinate two;
Q has second coordinate B>=17. Z and W both have second coordinate
one, but their fourth physical coordinates are 4q>=20 and four.
Within a stage, q determines the state; across residue charts, the
bounded final coordinate distinguishes Z,Q,W, and the original q
distinguishes Y. Each component is exactly the proved consecutive
native path for one q.

Put the weight (elapsed, visits, T returns, 1) on each nonfinal vertex,
and zero on W. The marked component sum is the complete Y-to-W weight.
For an unmarked query all Theta(M) paths have a representation with at
most five polynomial output pieces. Both construction and counting
take polynomial work in the bit length of M, namely log(M+2).

This is a connected native-path compilation, not an artificial cycle
closed by an invented edge. W's actual outgoing first return is absent.
The component weight must therefore not be interpreted as a primitive
ordinary period or a complete canonical count.

## 4. Verification and remaining coverage

Five tests check the four unbounded symbolic identities and independently
replay 320 positive first S returns with ordinary gates. They compile
every source at masses 48--150 and compare all path endpoints and
component weights with the proved returns. A 1001-bit mass control
checks marked path weights at the ends and middle of every chart, then
checks the entire compressed output.

The [polynomial audit](polynomial_orbit_audit.py) records these binary
controls, all four symbolic certificates and sixteen source hashes in
[its saved results](results/polynomial-interval-orbits.json). It also
checks polynomial return-gap moments on complete native six-cell orbits.

The next result constructs the [first boundary entrance from W](seven-boundary-cycles.md#4-reaching-the-boundary-from-the-original-channel).
It closes the original A=0 mod 5 channel class and proves a primitive
period formula, including first-return minimality. The four other residue
classes remain unclassified. The thirteen-pairing graph documented here
still represents its initial paths only.

```sh
python -m unittest test_seven_channel_followup -q
```
