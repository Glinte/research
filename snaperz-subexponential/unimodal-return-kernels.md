# Unimodal return kernels: a universal rule and its complete classification

A single terminal-one run at width R+1 is enough to prove an exact
first-return identity after removing R coordinates, for every suffix
width and every nonnegative suffix. It recovers the earlier arithmetic
families with parameters (d,q)=(2R-1,L-1), where L is that run's length.
The proof uses an independent prefix followed by a descending pile;
it does not need a new interval or symbolic certificate for each R.

This also extends the preceding root-only result to larger canonical
cycles with multiple exceptional arrows. In particular a five-state
calculation gives a modular formula for p_(R+3). The kernel construction
is now exhausted at every width: its only removed widths are
1,2,3,4,8,16. The residual return map still needs evaluation. No
subexponential general counter is proved here.

## 1. An exact kernel criterion

Set O_R=(1,...,1), and let L be the first positive time for which

    Q_L=A_R^L O_R has terminal coordinate one.

Thus Q_t ends in zero for 1<=t<L. The time L exists: O_R belongs to
the canonical permutation cycle, so it eventually returns to itself.
For R=1, the empty sweep gives L=1.

At the first contact form the width-R+1 state

    C = Q_L[:-1] || (2,0).

Call R a **unimodal return kernel** if the next R-1 sweeps move the
rightmost occupied cell strictly left at each step, from R-1 to zero.
At R=1 this last condition is empty.

**Theorem.** This criterion holds if and only if the canonical terminal
word at width R+1 has exactly one positive run. If it holds, that run
has length L and

    p_(R+1)=2R+L-1.                                      (1)

Indeed O_(R+1)=O_R||1 follows Q_t||1 up to t=L-1: every preceding
boundary gate has left occupancy zero. At time L the gate (1,1)
pulls the last singleton, giving C. The stated descending continuation
then reaches R_(R+1) in another R-1 sweeps. Together with the initial
R-step expansion of the root, this proves the period and unique run.
No earlier root return is possible while the last coordinate is one
or the last occupied position is still positive.

Conversely the initial ramp and the final inverse ramp of a canonical
cycle have exactly R steps each, as proved in
[the root-extension theorem](canonical-root-extension.md). If its
terminal word has one run, the departure from that run must be the
beginning of the final strict descent. This gives precisely the test.

A literal certifier needs L prefix sweeps and at most R-1 falling
sweeps. A failure of a tested fall rejects the kernel; failure to find
the first contact within a simulation cap is only an incomplete search.
The test costs O(RL+R^2) gate work and O(R) state storage. The value L
is constructed, not a free oracle or a supplied canonical period.

## 2. The all-suffix collapse identity

Suppose R is a certified kernel and u is any nonnegative m-word with
positive head, m>=1. Put

    v=A_m^(L-1) u.

Then

    A_(R+m)^(L+R-1) (1^R || u)
      = (v_0+R, 0^R, A_(m-1)^R(v_tail)).                 (2)

An empty tail stays empty. The positive head of u stays positive under
ordinary sweeps, so v_0>=1.

For the first L-1 sweeps the prefix is Q_t and all its boundary gates
are inactive. The suffix therefore becomes v independently. The next
sweep reaches Q_L and its terminal singleton pulls v_0 into the prefix.
This creates the same state C as in section 1, with v_0-1 extra units
on its last occupied cell, a zero at the old suffix head, and one
ordinary sweep of v_tail.

An extra nonnegative mass on a last pile follows every prescribed
fall without changing any earlier gate: the preceding singleton pulls
the whole pile, and all remaining prefix gates see zero. Induction
through the certified R-1 falls carries the extra mass to the head.
The suffix tail takes another R-1 independent sweeps. This proves (2)
for every suffix, including unbounded occupancies. No suffix choices
were used to certify the kernel.

## 3. A canonical first return with the full endpoint and clock

Let a>=1 and z be any nonnegative word of length m-1. Start at

    X=(a+R,0^R,z).

Write J_m(y)=A_m(y+e_0) and E_m(a,z)=J_m^a(0,z). Define

    z_0=A_(m-1)^(R-1) z,
    u=E_m(a,z_0),
    v=A_m^(L-1) u,
    z'=A_(m-1)^R(v_tail).

**The first positive return** to the section with R zeros after a head
at least R+1 is

    X -> (v_0+R,0^R,z'),       clock a+2R+L-2.            (3)

During the initial a+R-1 sweeps the head sends one unit per sweep.
The first R-1 ticks fill its pipeline while z follows its own sweep;
the next a ticks inject into (0,z_0). The endpoint is 1^R||u. This
standard injection identity also follows directly by induction along
the pipeline. Equation (2) completes the excursion.

Before the head reaches one, the second coordinate is positive. During
the independent-prefix phase its head is at most R. During the final
collapse, a positive pile remains at an index in 1,...,R-1 until the
last step. These three observations exclude every earlier section
visit, including the R=1 and empty-tail cases.

For mass=width, deleting R from the head and deleting the R zeros
identifies the section with C_m. Thus (3) induces a permutation of C_m
and preserves its canonical root. Its raw reduced map is

    P_R A^(L-1) E P_(R-1),

where P_j acts by j ordinary sweeps on the tail, leaving the head fixed.
Conjugating by P_(R-1) gives

    F_(d,q)=P_d A^q E,       d=2R-1, q=L-1,
    weight x_0+d+q.                                       (4)

This gives one structural proof of the old normal forms, previously
obtained through separate induction certificates. It explains all six
parameter pairs: their L values are 1,2,1,6,16,436. Section 6 proves
that this kernel mechanism has no further widths.

## 4. Exact terminal counts, including the one-cell residual

Use V_A(y,t)=sum_(s=0..t-1)(A^s y)_last, with value zero on an empty
word. Let V_J(y,a) similarly sum the pre-injection terminal occupancies
along J^s y. For m>=2 the count throughout (3) is exactly

    V_A(z,R-1) + V_J((0,z_0),a)
      + V_A(u,L-1) + V_A(v_tail,R).                       (5)

These are the pipeline, injection, independent-prefix and collapsing
phases respectively. In the injection phase the added unit is at the
head, so the pre-injection and physical pre-sweep terminal values agree.
The collision's pre-step terminal is the terminal of v_tail; all R
collapsing ticks are included in the last term.

At m=1 the original terminal is the suffix head itself. Its first a
injection-phase values are 0,...,a-1; it then equals a for the L-1
independent ticks and the collision tick, and is zero afterward. Hence

    terminal occupancy sum = a(a-1)/2 + L*a.              (6)

The canonical singleton residual has a=1, recovering exactly L visits.
Formula (6) avoids the old one-cell failure of the uncorrected natural
observable. On arbitrary non-Catalan inputs these are sums of occupancies,
not necessarily sums of bits. On the canonical domain they give v and
its parity, hence the exact physical pulse count.

## 5. A modular formula two widths above the kernel

Let p=p_(R+1)=2R+L-1, and q=L-1. At residual dimension three the tail
sweep has period two and d=2R-1 is odd. The full three-cell sweep is a
five-cycle, so only q mod 5 matters. The canonical root cycle of
P_1 A_3^q E_3 is given by this complete table:

| q mod 5 | Root cycle, in order | Sum of (head-1) |
| --- | --- | ---: |
| 0 | (3,0,0), (1,2,0) | 2 |
| 1 | (3,0,0), (2,0,1) | 3 |
| 2 | (3,0,0), (1,1,1) | 2 |
| 3 | (3,0,0) | 2 |
| 4 | (3,0,0), (2,1,0) | 3 |

Every entry follows by applying the five-state gate table; the weight
is p+(head-1). Therefore the all-width conditional formula is

    p_(R+3) = 2p+2,   q mod 5 in {0,2};
              2p+3,   q mod 5 in {1,4};
              p+2,    q mod 5 = 3.                        (7)

For R=4,8,16 it gives respectively 28,64,936 at widths 7,11,19.
Those larger canonical cycles have 3,7,175 exceptional sources, so
this calculation genuinely goes beyond the single-exception extension.
It uses two smaller section states, not an atlas of their base cycles.
For R=2 it gives p_5=13; R=1,3 give p_4=6 and p_6=14.

This is a conditional formula from a certified kernel. Only residues
zero and one occur among the actual kernels classified below. The
five-row calculation does not imply short cycles in larger residual
dimensions.

## 6. The complete all-width kernel classification

**Theorem.** The set of unimodal return kernels is exactly

    {1,2,3,4,8,16}.                                      (8)

The proof reduces all unbounded widths to a finite gate certificate.
This is not an extrapolation from a width census.

First directly check widths 1--16. In increasing order their first
contact times are

    1,2,1,6,1,2,1,16,1,2,1,6,1,2,1,436.

The successful descents are exactly the six widths in (8). At each
other width r<=15 the descent first fails at respectively

    (r,failed step) = (5,1),(6,2),(7,3),(9,1),(10,2),
                     (11,3),(12,4),(13,1),(14,2),(15,3).

The same finite calculation verifies that B_t=A_16^t O_16 ends in zero
for 1<=t<=435. In particular

    B_435=(2,0,4,0,0,1,1,0,2,0,2,0,2,1,1,0).

**Nonzero residues.** Let R=16h+r, h>=1, 1<=r<=15. Through time 435,
inactivity of every block boundary gives

    A_(R+1)^t O_(R+1) = B_t^h || A_(r+1)^t O_(r+1).

Likewise the first positive terminal return of O_R occurs at L_r,
the first contact of O_r in the finite table. The trailing r+1 cells
remain a closed positive-mass subsystem through time 435; the last
occupied position therefore cannot be smaller than 16h. After the
first contact, r further strict falls would force it below 16h. Since
L_r+r<=435, such a descent is impossible. Thus no R in these residue
classes is a kernel.

**Positive multiples at least 32.** Write R=16h with h>=2. At time
435 the width-R+1 state is B_435^h||1. Eight further sweeps have the
following exact endpoint:

    A_(16h+1)^443 O_(16h+1) = U || V^(h-1) || (9,0^8),    (9)

where

    U=(2,0,2,0,2,1,1,0),
    V=(10,0,0,0,0,0,0,0,0,0,2,1,3,0,0,0).

The terminal zero counts at times 436,...,443 are respectively 1,...,8.
At time 444 the last pile pushes right, and the zero count drops to
seven. Thus the eighth proposed fall after first contact is a rise,
at every R=16h>=32.

Here is a finite certificate for (9), including why it holds for all h.
Represent the time-435 state as P B^k S with k=h-2>=0, initially
P=B=B_435 and S=B_435||1. Stream the local gate from left to right:
an incoming carry c and the next input b emit the gate's left output
and pass its right output as the new carry. Start with carry zero,
discard the initial emitted zero, and retain the final carry as the
last output coordinate. This is exactly one ordinary sweep.

For each of the eight steps, processing P leaves carry one, and
processing a copy of B sends carry one back to one. Therefore every
number k of copies has the same boundary behavior. The new prefix
loses one coordinate, the new repeated block keeps length sixteen,
and the suffix gains one coordinate. The eight finite substitutions
give P=U, B=V and S=V||(9,0^8), proving (9).

For the ninth step, the prefix still leaves carry one. The V block
sends either incoming carry zero or one to zero. The suffix computation
for both possibilities ends in (1,0^7), so the rise is uniform in k.
Equivalently the final pile nine in (9) is preceded by three zeros;
incoming flow cannot cross them in one sweep, so the pile pushes.
The [certificate implementation](unimodal_kernel_classification.py)
records all eight block substitutions and both final carry cases.
Together with the nonzero residues and the finite base cases this
proves (8).

### An all-width canonical first-return formula

The same certificate determines the first positive terminal-one return
from O_n at every width, even when n is not a kernel. Its clock depends
only on n modulo sixteen:

    residue:  0  1 2 3 4 5 6 7  8 9 10 11 12 13 14 15
    clock:  436  1 2 1 6 1 2 1 16 1  2  1  6  1  2  1.

For n=16h+r with r>0, the endpoint is B_(L_r)^h || A_r^(L_r) O_r.
For n=16h, stream B_435 once with incoming carry zero and once with
incoming carry one. Let P be the first output with its leading zero
removed and M the second output. Both exit carries are one, giving

    A_n^436 O_n = P || M^(h-1) || 1.

These are compact exact endpoints, constructed from fixed-size blocks
and the repetition count h. The pre-step terminal count is exactly one,
by first return. Prepending the known root expansion gives the canonical
endpoint at time n-1+L_r with the same terminal count. This is a uniform
canonical jump, but its source is specifically O_n (or the initial root
expansion); it does not evaluate subsequent arbitrary section returns.

## 7. Consequences for canonical histories and extension recursion

Among widths n>=2, the canonical terminal word has just one positive
run **exactly** at widths 2,3,4,5,9,17. At an even width its ones are isolated, so exactly
one terminal visit is possible only at widths 2 and 4. If an even
width n has two terminal visits, the preceding root-extension theorem
produces a one-run word at n+1. Thus n must belong to (8); the finite
base counts leave exactly widths 8 and 16.

Consequently the root-only exceptional-arrow extension succeeds
**exactly** at source widths

    2,3,4,5,8,9,16,17.

There are no further successes beyond source width seventeen. The
longest consecutive chain has four extensions, from width two to six;
the earlier bound of six was a weaker consequence of the binary-word
rule alone. This now exhausts an actual canonical construction at all
widths, not only the zero-exception compatible lifts.

The all-suffix result (3) remains useful: it gives a common proof and
counter for each of the six kernels, including multi-exception larger
cycles. But looking for a seventeenth-or-longer unimodal kernel cannot
produce an unbounded reduction hierarchy. This does not exclude other
return sections, other physical mechanisms for the same algebraic
normal form, or arithmetic controllers that survive a reversal of
the descending pile.

Equation (9) provides a concrete next entrance for that investigation.
At every N=16h+1 with h>=2, the structured state U||V^(h-1)||(9,0^8)
is reached from R_N at exactly N+442 sweeps, with 436 pre-step terminal
visits. Its following rise is already certified. Tracking subsequent
interactions in this repeated-block family would therefore start from
a proved canonical entrance at infinitely many widths. No return law
after that rise is asserted here.

The subsequent [section-sampling investigation](section-return-sampling.md)
certifies the next eight sweeps by fixed carrier identities: the first
seven have terminal zero and the eighth has terminal one for every h.
Its endpoint is the already known first F_(31,435) root return, at
time N+450. Thus this immediate reflection does not supply a larger
kernel or a new unbounded reduction hierarchy.

## 8. Algorithmic scope and verification

[unimodal_return_kernel.py](unimodal_return_kernel.py) implements the
literal kernel certifier, raw endpoint/clock/terminal-sum constructor and
a complete conditional canonical counter. Ordinary power queries discover
only their queried finite cycles and charge every smaller sweep and
stored state. Injection uses at most m-1 literal sweeps, then sums the
linear growth of the last coordinate arithmetically. Independent caps
for first contact, smaller sweeps and section returns report incomplete
work rather than a guessed period.

[unimodal_kernel_classification.py](unimodal_kernel_classification.py)
constructs the finite all-width certificate and provides direct lookup
of the six proved kernels. Certificate construction uses 14,420 gate
operations: 7,398 for the finite kernel tests, 6,540 for the quiet block,
and 482 for the repeated-block substitutions. A separate scalar verifier
checks the block interfaces with 7,022 gates and checks the sixteen base
cases through complete canonical cycles with 23,814 gates. Thus the
unbounded-width proof reduces to explicit, reproducible finite arithmetic.

Ten tests pass, including direct conjugacy checks against the existing
production arithmetic-family evaluator. The [independent audit](results/unimodal-return-kernels.json)
checks every first-return endpoint, clock and terminal count on 1,176
Catalan residual states through width six, and 414 arbitrary-mass
residual inputs through width four. All interior source times are checked
for the first-return property. Reference replays cost respectively
2,005,656 and 621,944 gates. Forty-eight complete canonical counter runs
across residual dimensions 1--8 agree with separately replayed periods
and terminal counts. Those counter constructions use 9,444 smaller gates;
the shared reference cycles use 177,684 gates.

In the width-19 control, the certified R=16 kernel needs two residual
returns, nineteen smaller sweeps and 32 smaller gates to obtain
p_19=936, v_19=364 and T_19=918. The kernel certificate's construction is
separate and charged above. This explains the larger cycle without
constructing its 175 exceptional-source returns. It is a small-residual
control, not an asymptotic speedup at growing residual dimension.

The repeated-block identity is also independently expanded at every
h=2,...,32, checking all 443 sweeps and the subsequent rise: 3,743,808
reference gates. These finite expansions test the implementation; the
fixed-carry identities prove the all-h statement.

The all-one first-return constructor is independently replayed at every
width 1--128. A genuine compact canonical control at width 10^100 gives
the endpoint at time 10^100+435 from the root with one terminal visit.
It stores 32 endpoint coordinates and a repetition count, using 32
local gate evaluations. No full huge state is materialized. This tests
the all-width initial jump, not its unknown canonical period.

An actual arbitrary-mass width-20 return with a=10^100 takes a+466 source
sweeps. The constructor uses 455 smaller sweeps and 1,348 gates, retaining
its exact endpoint and large integer terminal sum. An independent replay
of the 451 ticks after the explicit pipeline formula checks the result
with 8,569 gates. This control is noncanonical and does not enlarge the
six-kernel classification. Seven source hashes accompany the saved audit.

For a fixed residual width m, finite-cycle powers and at most C_m outer
returns give a bound of 16^m times a polynomial in m and the clock bit
length, in addition to any kernel certification. The largest actual
kernel removes only sixteen coordinates. Therefore this bound remains
exponential in the original growing width; the completed classification
prevents obtaining a subexponential hierarchy by finding larger kernels
of this type.

Reproduce with:

```sh
python -m unittest test_unimodal_return_kernel
python unimodal_return_kernel_audit.py > results/unimodal-return-kernels.json
```
