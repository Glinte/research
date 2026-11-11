# The first failure of dyadic erasure bands, and a canonical clock bound

**The dyadic-band conjecture is false.** For H_n=H(O_n), the time to
erase the all-one state, exact evaluation gives

    H_128 = H_223 = 439773,
    H_224 > 439773.

A longer capped calculation, checked by a standalone replay, still
leaves 172 cells at time 20,000,000. Since at most one cell is deleted
per tick, it certifies

    H_224 >= 20,000,172,
    p_224 >= 20,000,395,
    T_224 >= 20,000,172.                                 (0)

The latter two bounds use (1) below. None of these numbers is asserted
to be an exact period or completion time.

Both 223 and 224 lie in [128,255]. Thus H_n is not a function only of
floor(log_2 n). The complete prefix calculation below verifies that
224 is the first n for which H_n differs from H_(2^floor(log_2 n)).
The [proved 32-cell plateau law](all-one-erasure-plateaus.md) remains
valid: 224 is a multiple of 32. What fails is the proposed further
doubling of the plateau intervals, not that all-width theorem.

There is a useful connection back to the original goal:

    T_n >= H_n                         for every n>=1,
    p_n >= H_n+n-1                     for n not in {2,4}.   (1)

These are lower bounds, not a method to recover p_n or T_n from H_n.
No asymptotic growth bound or subexponential counter follows.

## 1. All balanced-prefix erasures from one trajectory

Let x be a Catalan state, and consider all its nonempty balanced
coordinate prefixes u. The established prefix-coupling theorem says
that G^t(u) is a balanced prefix of G^t(x). Hence one evolving state
y=G^t(x) plus the current length k of each prefix determines all those
trajectories exactly.

Take a full ordinary sweep z=A(y), before the terminal deletion. The
length of each tracked prefix updates by the simple formula

    k' = k - [z_(k-1)>0],              k>0.                (2)

The zero length remains zero. To prove (2), run the common gates up to
the last cell of the k-prefix. Its isolated swept terminal value c is
zero or one. If this is the final cell of y, z_(k-1)=c. Otherwise its
boundary gate either leaves a zero unchanged or changes (1,b) into
(1+b,0). Thus z_(k-1)>0 is equivalent to c=1, exactly the condition for
the smaller eraser to delete its last cell. Earlier coordinates agree
by the same prefix-coupling argument. A test against z_(k-1)==1 would
be wrong: for example the prefix (1) of (1,2,0) erases, while the full
swept head is three.

The map k -> k-[z_(k-1)>0] is nondecreasing on integer positions.
Consequently the markers never cross. When two lengths agree, their
complete current states agree and they can be merged permanently.
Store each group as an interval in the ordered list of original
balanced-prefix labels. When a group reaches zero, all its labels have
the same first erasure time. Each earlier nonempty group state proves
that this time is minimal.

At a step with current full width w and g groups, this costs w-1 local
gates and g marker updates, with g<=w. It uses O(n) coordinate and marker
storage. The full calculation through a horizon s therefore costs
O(sum_(t<s) |G^t x|), including marker work. This shares a trajectory
between prefix queries; it does not skip its elapsed time.

For x=O_N every length 1,...,N is a balanced-prefix label, so the output
is the complete all-one erasure-time table up to N. For a nonerodible
input the remaining groups must be reported as unresolved at the cap;
neither the general coupling nor cap exhaustion proves erodibility.

## 2. The boundary at 224

Applying (2) to O_320 through time 439773 gives these complete blocks:

| Initial widths | First erasure time |
| --- | ---: |
| 1 | 1 |
| 2--3 | 3 |
| 4--7 | 9 |
| 8--15 | 23 |
| 16--31 | 451 |
| 32--63 | 2323 |
| 64--223 | 439773 |

At the same time, widths 224--319 have coalesced into one nonempty
172-cell state; width 320 has a different nonempty 266-cell state.
In particular the next change in H_n is at 224, not at a power of two.
The calculation does not claim that 319 ends the next erasure plateau:
different states can still merge later.

Independent literal erasure of O_223 reaches the empty state for the
first time at tick 439773. Independently erasing O_224 for exactly that
many ticks leaves the same 172-cell state returned by the coupled
calculation. Those two checks alone refute the conjecture. The earlier
blocks establish that this is its first failure.

## 3. Why erasure gives a lower bound for the actual pulse count

For n>=2, O_n occurs at canonical phase n-1 from R_n. Its next ordinary
root visit is therefore at

    r = p_n-n+1 > 0.

Every state strictly between that root and the following O_n has terminal
zero, by the explicit root expansion. If the canonical cycle has v_n>=2
terminal-one visits, it must have a positive terminal visit between time
zero and r when based at O_n. The erasure process makes its first deletion
at the first such visit. Its state thereafter is a proper balanced prefix
of the corresponding ordinary state. At time r that ordinary state is
R_n, which has no nonempty proper balanced prefix. Therefore

    v_n>=2  implies  H_n<=p_n-n+1.                       (3)

If v_n=1, the first positive terminal visit from O_n is at p_n. A deletion
occurs there, and the following root visit at p_n+r similarly gives

    v_n=1   implies  H_n<=2p_n-n+1.                      (4)

The established section-parity theorem says
T_n=(1+(v_n mod 2))p_n-n+1. Both (3) and (4) imply T_n>=H_n. At n=1,
H_1=T_1=1 directly. Finally the complete
[unimodal-kernel classification](unimodal-return-kernels.md) implies that
v_n=1 occurs only at n=2,4 among n>=2. Indeed a single terminal visit
is a single positive run, and the six classified runs have lengths
1,2,1,6,16,436 at n=2,3,4,5,9,17 respectively. This proves the second
bound in (1), including n=1 directly.

This strengthens the previously known bound
p_n>=n-1+H_(n-1) precisely where the nondecreasing sequence H_n jumps.
It remains a lower bound whose literal evaluation can itself be costly.

## 4. Consequence for the next construction

Periodic bulk descriptions alone do not justify a dyadic recursion for
H_n. The moving boundary can change which initial widths coalesce,
and the jump at 224 must be represented in any correct recurrence.
Equation (2) supplies an exact ordered-marker description of that
boundary. A useful continuation needs to compose or advance it together
with its driving state cheaply. Literal marker propagation, like the
literal cascade construction, retains the long-time bottleneck.

The all-width endpoint identity at time 475 and the canonical pulse
bound (1) survive this counterexample. The general subexponential
counting objective remains open.

## 5. Reproduction, cost, and verification scope

The [Python marker implementation](balanced_prefix_erasures.py) accepts
an arbitrary Catalan state, including nonerodible inputs, and shares its
trajectory among all balanced-prefix queries. Its group ranges refer
to the ordered list of balanced input prefixes; they do not assert that
intermediate nonbalanced widths are valid queries. The
[bounded C++ probe](prefix_erasure_probe.cpp) specializes to all-one
inputs. Its literal mode has no marker propagation and shares only the
gate kernel with the coupled mode.

The [audit](results/erasure-front-counterexample.json) retains complete
endpoints, event blocks, caps, gate counts, marker counts and source
digests. Its main computations are:

| Computation | Sweeps | Local gates | Marker updates |
| --- | ---: | ---: | ---: |
| All prefixes of O_320, through the first failure | 439773 | 117232840 | 1376880 |
| All prefixes of O_256, extended survival bound | 20000000 | 3420551250 | 20487769 |
| Standalone O_224 replay to the same horizon | 20000000 | 3420279294 | 0 |
| Independent Python O_223 and O_224 boundary checks, combined | 879546 | 99689652 | 0 |

The two extended runs agree on the complete 172-cell endpoint. They
share the C++ gate kernel, so they are not presented as independent
gate implementations. The Python boundary checks use the existing
in-place scalar implementation and compare the complete 172-cell state
at tick 439773. A smaller complete O_40 run checks every compiled event
and its work counts against the separate Python marker implementation.
All four C++ runs together use 6,958,116,785 gates; this is literal work,
not the complexity of a shortcut or a freely supplied certificate.

Forty complete canonical controls at widths 1--40 verify both bounds
in (1), including the two exceptions to the period bound. They use
1,583,139 sweeps and 56,647,930 gates and are charged separately.
The all-width bounds follow from Section 3, not from those controls.

Six new tests check every balanced prefix of every Catalan state through
width eight over twelve transitions, the positive-boundary test in (2),
exact small erasure blocks, merged and capped trajectories, nonerodible
inputs, and validation. Together with the existing all-one and erasure
tests, all 20 tests pass. No period is inferred when a cap is reached.

```sh
python -m unittest test_balanced_prefix_erasures test_all_one_erasure test_eroding_prefix
python erasure_front_audit.py results/erasure-front-counterexample.json
```

The audit compiles its probe in a temporary directory using g++ with
`-O3 -std=c++17 -Wall -Wextra -Werror` and removes the executable afterward.
