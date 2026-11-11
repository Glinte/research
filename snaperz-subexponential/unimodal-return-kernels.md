# One terminal run certifies a return rule for every suffix

A single terminal-one run at width R+1 is enough to prove an exact
first-return identity after removing R coordinates, for every suffix
width and every nonnegative suffix. It recovers the earlier arithmetic
families with parameters (d,q)=(2R-1,L-1), where L is that run's length.
The proof uses an independent prefix followed by a descending pile;
it does not need a new interval or symbolic certificate for each R.

This also extends the preceding root-only result to larger canonical
cycles with multiple exceptional arrows. In particular a five-state
calculation gives a modular formula for p_(R+3). The initial kernel still
needs certification, and the residual return map still needs evaluation.
No unbounded sequence of kernels or subexponential general counter is
proved here.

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

This proves the old normal form for **every** certified kernel, not
only the six previously certified removed widths 1,2,3,4,8,16. It does
not assert that further kernels exist. It explains the parameters of
all six existing families: their L values are 1,2,1,6,16,436.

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

This is a conditional formula from a certified kernel. Finite residue
arithmetic does not prove that any particular residue is realized by
additional kernels, nor that the general residual map has short cycles.

## 6. Algorithmic scope and verification

Implementation and an independent audit are being added. Certification
of the kernel remains charged. Small residual sweep powers can use
explicit finite cycles, charging their discovery; neither (3) nor (4)
turns an arbitrary large ordinary power into a constant-cost operation.
