# Sparse suppression bounds the full native period independently of width

Take an erodible state of even width n in either of the
[alternating sectors](native-arch.md). At each even particle rank m,
let d_m be the primitive period of its position. Count J's, the
suppressed advances, **over that rank's own period**. They occur in
runs of even length. Let R be the largest count of JJ pairs at any
rank. These local periods may differ.

**Theorem.** For n>=4 one has R>=1 and the full primitive state
period satisfies

    D = 2R(5R+4),       B = R(2R+1)+1,
    p <= D^(6R) (3R)^B.                                         (1)

Thus log p is O(R² log(R+1)) with no width factor. The
[counter](peak_gap_native.py) recognizes this promise from the initial
state and an upper bound R, and returns all even position periods,
the full primitive period and the terminal visit count. This gives
subexponential work whenever R² log(R+1)=o(n).

The [native period-64 family](period64-code.md) realizes arbitrarily
large widths with R=16, seen directly on the five short tables since
every even column is copied up to phase. On the even packed root,
however, already d_2=p by the unique longest visit at zero. The
first-rank estimate below gives R>=p/6. Thus this condition alone
does not yield the desired general canonical count.

## Local words and the relative period bound

Use the [native block rule](cut-time-native-blocks.md). Write r, q,
s for the positions at ranks m, m+1, m+2 with m proper and even.
D increases position, U decreases it. Each proper even rank must
have a J. Read one primitive period d=d_m cyclically, splitting
at every JJ pair starting from the beginning of each J run.
Each block of r has form

    JJ D^a P U^b,

where P is empty or a primitive excursion of length 2h, strictly
below its starting position in its interior. Call that starting
position the peak, also when P is empty. The output on s is

    D^a JJ U^b                              if P is empty,
    D^(a+1) (DU or JJ)^h U^(b+1)            otherwise.

The number of blocks is at most R. The sum of a equals the sum of b
by closure. At rank two the only positions are zero and one, so
a<=1, h<=1 and d_2<=6R.

The odd position q is determined by r via the block rule. It is
also determined by s since the split s-q is one exactly after a D
of s. Hence its period divides g=gcd(d,e) where e=d_(m+2).
At each nonempty P with peak m-1 it visits its maximum m in one
interval of 2h consecutive times, separated from all such other
intervals. There are no other visits. There is at least one such
interval by erodibility. This proves d/g<=R by counting runs over
d. Moreover q is nonconstant.

If s is also proper, count those q intervals over e. An interval
with no DU slot uses at least one JJ of s. Every remaining interval
uses at least one maximum visit of s. Specifically a DU slot
gives an arrival at the maximum by D, which distinguishes it
from stationary visits there. There are at most two such arrivals
per block, one at the end of the initial D run and one on return
from P. Thus

    d/g <= R,                   e/g <= 3R.                       (2)

For the last rank s no J is possible, so all slots are DU and all
input blocks are nonempty. The output profile is entirely
determined by r, giving e dividing d. Since odd positions are
determined by their following even ones, p is the lcm of all the
even position periods. In particular every prime divisor of p is
at most 6R, by (2) and the initial bound.

An example of a strict drop in positional period is

    (3,1,1,1,1,1,0,4,0,0,0,2,0,0,3,1,0,0,1,3,0,0,1,1,1,1).

It is erodible, has period 1484 at each even rank through 24 and
has last-position period 742. The test replays the full lap.

## Bounding the D runs

A run of A consecutive D's at any even rank has A<=2R+1.
For the proof descend two ranks at a time. At each level track
a sequence of j JJ pairs, separated only by runs of D, followed
by at least A-2j D's. Initially j=0 and take the start of the
given maximal D run.

Suppose the final run still has at least two D's. Its first
letter necessarily starts an output block, since the only D's
away from the initial run would be isolated slot choices. The
corresponding input block starts JJ then at least A-2j-2 D's.
If j>0 the preceding j aligned JJ pairs in the tracked sequence
must be the ends of j successive **empty-excursion** output
blocks with b=0. Indeed every nonempty-excursion output ends in
U, and an empty-excursion output ending in JJ is D^a JJ.
Reading backwards gives all j such blocks. Their input blocks
are JJ D^a. This provides the required sequence with j+1 pairs
at the lower rank. Consecutive JJ boundaries are aligned because
each block contributes only even J runs.

The descent cannot encounter rank two with a remaining run of
two D's. After floor(A/2) descents, the tracked sequence contains
at least that many JJ pairs and no U. Every proper even rank
has a U in its primitive period, so the sequence is shorter than
that period and has at most R pairs. This proves the claimed bound.

At any proper rank m the depth of a peak at position c, measured
by m-1-c, is therefore at most R(2R+1). Indeed to reach a highest
peak one can use at most one lap, and only the initial D runs
can give net positive progress between peaks.

## Long excursions propagate to the right

Call P long when h>3R+2. Its output slots on a proper s rank
must all be DU. To see this, q is constant on 2h consecutive
times and nonconstant of period dividing e, so 2h<e. At most R
JJ slots can occur there. If there is at least one JJ slot, each
maximal consecutive string of DU slots abuts a JJ at one or both
ends. Such a string can have at most two slots. Indeed at the
start of the motion between two JJ pairs, three copies of DU
would force the primitive excursion to return to its peak twice.
The same reasoning works at the end, reversing time and exchanging
D with U. This would give at most R+2(R+1) slots in total.

A long all-DU string in the output, on the other hand, lies in a
single motion fragment of s. If c was the input peak, the string
attains c+2 at least three times. The enclosing motion fragment
can attain its own peak at most twice. Thus its peak must exceed
c+2. The string rises and falls repeatedly below that peak, so
all its slots lie in the interior excursion of that fragment.
This gives a long P at the next rank, of strictly smaller depth.
The condition of adjoining JJ in the preceding paragraph matters.
Long DU repetitions below a higher peak are allowed.

Consequently, from the first proper rank with a long P through
the penultimate even rank n-2 there are at most B ranks. At
every earlier proper rank the period is at most

    2 (number of blocks + sum a + sum h) <= 2R(5R+4) = D.

The lcm of all these shorter periods divides a product of at most
6R prime powers, each at most D. Appending one further proper
period to the lcm costs a factor at most 3R by (2). The final
period costs no factor. This proves (1).

## Algorithm and tests

Sweep until ordinary closure or the smaller of the period bound
and the Catalan number. Reject on timeout, and check contacts at
closure. For each even rank use the prefix function on its
displacements. The shortest period of each partial word has
length at most the true cyclic period. More than 2R stalls in
that initial piece therefore permits immediate rejection. At
closure reduce to the shortest period that tiles the whole word.
This also gives the position period, since a repeated displacement
block on a finite closed lap has zero net displacement. Width two
uses the direct period two and R=0.

Bit work is polynomial in n and the indicated iteration bound,
including the rank tables and rejection checks. When R>=n the
code uses the Catalan cap directly. Run

    python3 -m unittest peak_gap_native_test
