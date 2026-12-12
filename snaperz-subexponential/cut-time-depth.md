# Eleven consecutive ranks force an empty arch

Consider any erodible native cycle and any eleven successive
**even ranks** k,k+2,...,k+20 strictly below its width. Somewhere
in their cyclic motion words there is a block JJ D^d U^e with
**no intervening primitive arch**.

In particular, at most **nine consecutive lifts** from the
[section-avoiding construction](cut-time-cover.md) are possible.
Each such lift preserves the earlier proper ranks and adds a new
one. The initial ordinary cycle already has a proper penultimate
even rank. Thus a chain starting at width at least four cannot
multiply its period by more than 512 in total by these lifts.
The argument does not bound the number of passages through the
four-particle section on the packed orbit.

The proof uses a small [finite graph calculation](cut_time_depth.py).
The largest reduced graph in the certificate has only 18 states.

## Ten labels

Assume all blocks at all eleven ranks are proper. Use (H,d,L,e)
from the [cover rule](cut-time-cover.md#active-blocks-and-the-level)
and put b=H-d. At the next rank both slopes are at most one.
After two rank transitions the triples (d,L,e) must therefore
belong to the following alphabet. Letters D and E in this
alphabet refer to triples, distinct from the particle letters.

| Label | d | L | e |
|---|---:|---|---:|
| A | 1 | 1 | 1 |
| B | 0 | 1 | 0 |
| C | 0 | 2 | 0 |
| D | 0 | 2 | 1 |
| E | 1 | 2 | 0 |
| F | 1 | 2 | 1 |
| G | 1 | 3 | 1 |
| X | 1 | 4 mod 3, at least 4 | 1 |
| Y | 1 | 5 mod 3, at least 5 | 1 |
| Z | 1 | 6 mod 3, at least 6 | 1 |

Indeed the inner intervals of an active block give A. For a
bridge between adjacent active blocks write r for its level.
With i the entry port of the second and j the exit port of
the first, set t=r-b at the second. Then

    t = d_second+i-1 = e_first+j-1.

The bridge has half length t+1 and slopes j-1,i-1. Thus t=0
requires B, t=1 gives C,D,E or F, and t=2 requires G.

A bridge with intervening passive blocks starts just before the
first passive block at t=e_first+j-1<=2. Passivity requires
t>=d+2, forcing t=2 and j=2. After any passive block the new
t is at least two by t_new=t-d+e. Thus the active reentry has
t=2 and i=2. Both bridge slopes are one. Its half length is

    L' = (6+sum_passive g)/2,        g=2+d+2L+e,

so L'>=5 and L' is minus the passive sum modulo three. This
proves the alphabet restriction and its persistence.

## A finite overestimate of all possible next words

The register rule only needs to remember three data in a scan
from one lower block to the next.

* The current t capped at three.
* The previous active exit j, either one or two.
* A sentinel for no intervening passive block, or the sum of
  passive g values modulo three.

For t>=d+2 emit nothing, add the current cost g modulo three,
and update t to t-d+e. At cap three use all new capped values
obtainable from any old t>=3. Otherwise i=t-d+1 must be one
or two. Compute the new exit (L-2-i) mod 3 and reject zero.
Emit the bridge just described. Emit also one or more A letters
when L>=4, allowing **any** positive number instead of the exact
quotient. Reset the passive sum to its sentinel and use
t=e+j_new-1. These are all the rules in `steps`.

For a labelled graph consider words for which some positive power
labels a closed path. Begin with the one-vertex graph with all ten
loops. To update a graph, take the product with the scanning rule
and label its edges by the outputs. A bridge followed by A+ uses
one intermediate vertex with an A loop and an A exit. A passive
block uses an empty label. It suffices to start the product search
just after any active block, so the sentinel is set,
t is j-1 or j, and the graph vertex is arbitrary.

A true adjacent rank pair survives this update. Take a common
multiple of the time periods and the accepted input repetition,
and start just after an active block. There is one since the new
rank needs JJ. The emitted bridges begin at the last JJ in the
preceding active block. Thus the output describes the upper word
up to a cyclic shift and possible repetition.

Delete edges outside strongly connected components and discard
components with no nonempty output. Determinize from the set of
all vertices, with empty-label closure. Merge vertices by iterating
the partition into equal labelled successor classes from the
one-class partition. Keep only edges inside strongly connected
components again. These operations preserve the required cyclic
inclusion. Indeed a closed output walk permits arbitrarily many
copies of its label word, so some positive power also has a
closed deterministic path by finiteness. Merging and trimming
retain that path.

The eight updates starting at rank k+4 give these sizes.

| Updates | Vertices | Edges |
|---:|---:|---:|
| 0 | 1 | 10 |
| 1 | 5 | 34 |
| 2 | 8 | 38 |
| 3 | 10 | 24 |
| 4 | 10 | 18 |
| 5 | 12 | 20 |
| 6 | 14 | 21 |
| 7 | 18 | 25 |
| 8 | 18 | 24 |

Only D and E have nonzero displacement d-e. In the last graph
no strongly connected component contains both labels. A cyclic
particle history has zero total displacement, so it cannot use
either one. Delete these edges and trim. All remaining components
are simple cycles labelled by one of

    A, B, BF, C, G.

Run `python cut_time_depth.py` to construct the graphs and check
the component and cycle statements.

## Excluding all five cases

A cannot occur alone. Each active block supplies a bridge to the
next, and a bridge never gives A. The other four exclusions use
actual motion.

* At a rank with maximum site M the base b of any JJ is at
  most M-1. Indeed a JJ begins at a possible D, so the rank
  cannot already be at its maximum allowed site. A constant
  B word has d=0 throughout, so never reaches M.
* In a constant C word or an alternating BF word there is a
  half-length-two arch based at M. This contradicts the
  [native terminal gap exclusion](cut-time-native.md). To see it
  directly, UUDD from a terminal site would first merge the last
  two particles of that rank prefix. The second fall, from the
  terminal site minus one, requires the preceding even rank to
  advance to its own terminal, joining the pile. It must fall
  next, taking the joined particle with it, whereas D was
  required. This argument uses only the local sweep during the
  four letters.
* For G there are only two length-six primitive arches, UUUDDD
  and UUDUDD. An output U followed by D which is preceded by U
  or followed by D must cross an input block boundary. Indeed
  an internal UD is possible only between two DU slots, in
  DUDU. Consequently UUDUDD forces two boundaries around a
  single DU. Such an output block is impossible by the
  [block rule](cut-time-native-blocks.md#the-rule). At rank two,
  a double fall is already impossible.

Thus the only possible G history is a repetition of

    JJ D UUU DDD U.

Between the forced boundaries just before DDD the output is

    DDDU JJ DUUU.

Additional boundaries could only occur just before or after the
JJ. These would force DDDU or DUUU as a whole output block,
also impossible. Therefore the input is a single proper block
with slopes one and arch half length three. The entire previous
rank has label G. Repeating the argument forces G all the way
back to rank two, a contradiction.

This proves the eleven-rank theorem. The bound is an upper bound
on a run length, with no assertion of sharpness. Run
`python -m unittest test_cut_time_cover test_cut_time_depth` for
the graph certificate, short symbolic controls and the independent
physical lift comparisons.
