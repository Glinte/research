# Sharp two-clock margins at every width

Let H denote [erasure time](eroding-prefix-invariant.md). Among erodible
Catalan rows $x=u\Vert 1$ of width n with
[positive marginal](erasure-marginal-clock.md)
$\omega=H(x)-H(u)>0$, the exact minimum is

$$
 \min \{H(x)+H(u)-4(n-1)\} =
 \begin{cases}
 0 & n=2,4,\\
 1 & \text{otherwise.}
 \end{cases}
$$

The lower bound is the [two-clock inequality](clock-lift-mean.md),
Section 1. At width one use $H(\varnothing)=0$ and $H((1))=1$.
At widths two and four take the all-one row. The two clocks
$(H(u),H(x))$ are respectively $(1,3)$ and $(3,9)$.
The construction below also gives margin one at width four, so
[sharp_pair](orbit_method_margin.py) explicitly uses the exceptional
witness there.

At every $n\ge18$ exponentially many rows attain the minimum. Put
$m=n-1$ and define

$$
 F(s)=1\quad(0\le s<16),\qquad
 F(s)=F(s-7)+F(s-16)\quad(s\ge16).
$$

We construct $F(n-18)$ distinct witnesses, each with

$$
 H(u)=2m-2,\qquad H(x)=2m+3,\qquad \omega=5.
$$

In fact $F(s)\ge 2^{\lfloor s/16\rfloor}$ by induction. A second
choice of seed gives $F(n-27)$ positive marginals of weight exactly
467 inside the [sixteen-cell suspension](section-prefix-recognizer.md)
at every $n\ge27$.

These examples show the cost of listing candidates on the indicated
domains. They do not establish an exponential count on a single
canonical cycle or a lower bound for computing its period.

## 1. Constructing the earlier row

Write D for an erasure step that drops a terminal one, Z for an idle
step without a drop, and I for the ordinary inverse sweep. The
[deletion code](deletion-code-counting.md) determines the row.
To prepend Z to the code one must start at a row ending in zero and
apply I. To prepend D apply $v\mapsto I(v\Vert1)$ unconditionally.

A digit a means prepending $D^a Z^a$. Therefore perform a inverse
sweeps with the terminal-zero test before each, then a applications of
the D preimage. This adds a to width and $2a$ to H. Digits are given
in construction order, so the last digit supplies the first block
of the final code.

Begin with $(2,0)$ of code DD. Use the following three strings.

| Name | Digits | Added width |
| --- | --- | ---: |
| Seed | 122122212 | 15 |
| Short | 2212 | 7 |
| Long | 24212212 | 16 |

For a desired earlier width $m\ge 2$, use as much of the seed as
fits. If a digit 2 would overshoot by one, finish with 1 in its place.
After a full seed, while at least 16 more sites are needed, choose
either short or long. Fill the remainder from repetitions of short,
using the same final truncation. A final truncated digit is legal
whenever the original digit is legal, since it needs fewer initial
zero tests and the D preimages have no test.

The two branches differ at their second digit and there is no
branch below remaining width 16. Thus all choices are distinct and
give the stated recurrence for $F(m-17)$. The positive lengths of the
alternating D and Z runs parse the block digits uniquely before the
final DD, so distinct choices give distinct u. The exact count table
also permits direct indexing of a witness in polynomial bit work.
There are $O(m)$ entries of $O(m)$ bits and $O(m)$ inverse sweeps
on at most m cells. All certification work below is constant.

## 2. A finite certificate of legality

The full seed gives

    2 1 0 2 1 1 0 2 0 1 3 1 0 0 2 1 0

by the inverse operations just specified. Retain the last 14 cells
of this row. The following finite calculation overapproximates
all subsequent inverse operations, allowing arbitrary earlier sites.
For a current suffix v do the following.

* D preimage. Compute $I(v\Vert 1)$ and keep its last 14 cells.
* Z preimage. Require $v_{14}=0$ in one-based notation. Compute $y=Iv$.
  If $y_1>0$, allow both $y_1$ and $y_1-1$ as first entry. If $y_1=0$,
  allow all integers from 0 through $14-\sum y_i$. Keep every other
  entry of y unchanged.

Indeed an inverse sweep runs right to left. The next inverse gate
can affect only the first entry of the computed suffix. For D that
entry has been discarded. For Z a positive first entry either stays
unchanged or loses one. At zero the Catalan suffix mass bound on the
actual predecessor gives the stated interval.

Start a frontier with the single retained seed suffix and a seen
set empty. Add each frontier to seen, apply both digit strings to
the entire frontier with all allowed branches, then take the union
of the two images minus seen as the next frontier. The following
table is a reproducible certificate. Every tested Z input ends in zero.

| Frontier | Short image | Long image | Seen after insertion |
| ---: | ---: | ---: | ---: |
| 1 | 18 | 30 | 1 |
| 37 | 39 | 39 | 38 |
| 10 | 35 | 36 | 48 |

The next frontier is empty. The full set of 48 suffixes has short
and long images of sizes 41 and 39, both subsets. Induction proves
legality of every concatenation. The routine `certificate()` regenerates
the set and fails on any forbidden Z step.

## 3. Computing the later clock

Follow the [driven queue](queue-cycles.md) initialized at $(1)$,
with the code of u as input. On D prepend a singleton to the queue
before applying the eraser. On Z just apply the eraser. The full
eroder of x consists of the earlier eroder followed by this queue.

Write $O_b=1^b$, allowing $O_0$ empty. A block $D^a Z^a$ maps
$O_b$ to $O_a$ whenever $b\ge1$ and $H(O_{b-1})\le2a-1$.
After the a arrivals the queue starts with $(a+1,0^a)$, since each
arrival increases the head and inserts a zero. The following $a-1$
idle steps expand this prefix to $(2,1^{a-1},0)$. Throughout those
$2a-1$ steps the swept prefix ends in zero, so the remaining
$O_{b-1}$ erodes independently. It has now disappeared. The last
idle step sweeps the prefix to $O_{a+1}$ and drops the last one.

Only $a,b\in\{1,2,4\}$ are needed. For $a\ge2$ the condition follows
from the first four all-one clocks $0,1,3,3$ at widths 0 through 3.
For $a=1$, the next digit in construction order can be at most two,
including across block boundaries. Hence the queue arriving at this
block is $O_b$ with $b\le2$, as required. The initial queue also
qualifies. The first seed digit is 1, so the queue is $(1)$ before
the final DD even if no blocks were used. Those two arrivals leave
$(3,0,0)$, whose erasure takes five ticks. This gives
$H(x)=H(u)+5$ and proves the theorem.

## 4. A second seed in the sixteen-cell suspension

Start from the width-16 row

    2 0 4 0 0 1 1 0 2 0 2 0 2 1 1 0

of code $D^{16}$, verified by sixteen sweeps. Use construction
digits 212212. These give width 26 and the suffix

    0 1 1 0 2 0 1 3 1 0 0 2 1 0

in the same set of 48. This suffices for arbitrary further choices
as before. The earlier clock is now $t=2m-16$. The first digit 2
leaves $O_2$ before the final sixteen arrivals. The first arrival
drops the trailing singleton, leaving $(2,0)$, and the next fifteen
leave the packed row $R_{17}=(17,0^{16})$. Its erasure time is
$16+H(O_{16})=467$, also checked directly. Thus $H(x)=t+467$.

At time t the ordinary state has prefix $R_{17}$ by
[prefix coupling](eroding-prefix-invariant.md), so its orbit meets
the sixteen-zero section. This realizes the smallest positive
section length in the [section bound](docs/notes/pulses/pulse-lift-signals.md).
The suspension contains several cycles and the construction places
no restriction on which is used.

## Reproduction

Run `python3 orbit_method_margin.py` for the closure size and
`python3 -m unittest test_orbit_method_margin` for the two image
inclusions, all generated witnesses through width 80, the small
exceptions, large indices and direct checks of the second seed and
its residual queue.
