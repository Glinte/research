# Tree geometry does not repair the additive rotor charge

The proposed tree-based rotor construction fails for a natural class of
encodings. At every width n=16q+r, q>=1 and r in {0,1,2}, allow data charge
to be a sum of arbitrary functions of the following descriptors:

* At each preorder tree node: its degree, preceding degree sum, parent
  index, and inclusive subtree endpoint, **jointly**.
* At each position of the Dyck word: its bit, preceding height, and
  matching-parenthesis position, **jointly**.

Functions may depend arbitrarily on position and width and take values
in any abelian group. Both sums may be used together. If a reusable
canonical rotor simulator has this data charge and autonomous clock
modules of combined period M, then

    p_n divides lcm(4,M).                                  (1)

With no clocks this is impossible, independently of graph size. With
clocks, every odd prime power of p_n must already occur in M. These
coordinates therefore do not supply the missing nonlinear charge in the
[recurrent rotor construction](recurrent-rotor-counting.md).

The descriptors retain the full tree; this is not an information-loss
argument. For example, storing arbitrary binary encodings of each parent
pointer gives a faithful state representation, but its additive rotor
charge has the forbidden form. Likewise, storing all ancestor indicators
is covered because node i is an ancestor of j exactly when
i<=j<=subtree_end(i).

The result concerns this memory interface. It does not exclude nonlinear
functions combining descriptors at different nodes, arbitrary functions
of a subtree, nonlinear functions of tree depth, data-dependent clock
activation, or general joint data/control memory. It supplies neither a
Snaperz simulator nor a counting lower bound without these hypotheses.

## 1. The same integral trade cancels the new coordinates

Let B_t=A_16^t(1^16). Use the fourteen-state trade d_t from the
[prefix-aware pair theorem](pair-charge-clock-obstruction.md#1-a-fourteen-state-integral-certificate):

    (t,d_t) = (35,-2), (47,2), (71,15), (99,-2),
              (103,-15), (145,-2), (169,-15), (177,15),
              (203,15), (235,2), (247,-15), (301,2),
              (347,-13), (379,13).

Its coefficient sum is zero and its time moment is four. Append an
implicit final zero to each B_t and read the result as a preorder degree
sequence. At each of its seventeen nodes, the signed histogram of the
complete four-field tree descriptor is zero. Separately, encode B_t as

    1^B_t[0] 0 ... 1^B_t[15] 0.

At each of its thirty-two positions, the signed histogram of the
complete three-field Dyck descriptor is zero. These are **49 integer
histogram checks**, not a rank computation over a chosen field.
The [checker](tree_charge_obstruction.py) reconstructs the fourteen states
from 435 literal sweeps and verifies every histogram, without an orbit
closure or a supplied period.

Consequently every permitted data-charge function V satisfies

    sum_t d_t V(B_t) = 0.                                  (2)

This is an additional check on genuinely nonlocal coordinates; it does
not follow just by declaring a parent pointer or matching partner to be
one of the old occupancy/prefix pairs.

## 2. Why the certificate lifts to every stated width

The existing finite firewall certificate gives

    A_n^t(1^n) = B_t^q || T_r(t),      0<=t<=435,

where T_0 is empty, T_1=(1), and T_2 alternates (1,1),(2,0).
All trade times are odd, so the tail is fixed on the support. These are
actual canonical states, since A_n^(n-1)R_n=1^n. They are root-free;
indeed the same certificate gives p_n>=n+435>4.

Dyck matching is especially simple under this concatenation. Each
sixteen-cell block encodes a balanced thirty-two-bit word. No matching
edge crosses a block boundary; matching indices acquire a constant
offset, while bits and heights are unchanged. Thus each lifted descriptor
is a fixed function of one base descriptor, or is constant in the tail.

The preorder tree interpretation is different and needs its own proof.
Concatenating Catalan degree words replaces the implicit rightmost leaf
of one tree by the root of the next. Let p_i and e_i be the parent and
subtree endpoint of base node i. A finite check on the fourteen states
gives the same terminal-leaf parent in all cases:

    p_16 = 8.                                             (3)

For copy b, 0<=b<q, and base node i<16, the lifted descriptor is:

* Degree B_t[i], preceding mass 16b+s_i.
* Parent 16b+p_i for i>0; parent -1 for the first root; and parent
  16(b-1)+8 for the root of every later copy.
* Subtree endpoint n when e_i=16, and 16b+e_i otherwise.

In particular, the exceptional parent of a later copy's root is fixed
by (3); it does not introduce a new joint feature. Tail nodes and the
implicit last leaf have constant descriptors on the trade support.
Every remaining lifted descriptor is a fixed function of a single base
descriptor. Its signed histogram therefore vanishes by the base check.
This proves (2) at all n=16q+r, not just the finitely audited widths.

## 3. Charge increment and the clock consequence

Suppose V(Ax)-V(x)=h along the root-free interval in the certificate.
Then V(A^t 1^n)=V(1^n)+th, and (2) gives

    4h = 0.                                               (4)

For a fixed-entry, single-exit reusable rotor graph, use its standard
abelian charge group. Every completed invocation adds the same charge g;
the common recurrent memory period is ord(g), and faithfulness gives
p_n | ord(g). Autonomous modules called once per invocation contribute
a fixed total charge c with Mc=0. The data increment is h=g-c. Equation
(4) implies that lcm(4,M) annihilates g, proving (1).

This uses exactly the recurrent-model hypotheses in the
[existing charge proof](pair-charge-clock-obstruction.md#3-consequence-for-reusable-rotor-encodings).
No unique memory code, branch-output port, or bound on auxiliary switch
count is added. Other changing memory must still be accounted for; it
cannot silently be called scratch.

Over the reals, (4) also rules out a scalar potential in this class with
unit increment away from the root, even if a jump at the root is allowed.
This is a consequence, not a reason to restart filter refinement.

## 4. A concrete limit of the theorem and the research decision

Tree depth is not one of the joint descriptors in the theorem. Although
depth itself is a sum of ancestor indicators, a nonlinear function of
depth need not be an additive subtree-endpoint function. The same trade
gives, for zero-based node 12,

    sum_t d_t [depth_12(B_t)=5] = -19,
    sum_t d_t depth_12(B_t)^2 = -26.

Thus the certificate does not cancel even these simple nonlinear depth
features. Their survival is **not** evidence for a rotor construction:
there is still no fixed graph implementing the required updates or
readout, and no uniform phase formula is supplied.

Close this particular tree-memory construction attempt. Do not expand
the feature catalogue or fit another finite-orbit phase as its next
step. Reopening it requires an explicit fixed rotor update using joint
geometry or data-dependent activation, with its construction cost paid.
The canonical counting problem remains open.

## 5. Reproduction

```sh
python -m unittest test_tree_charge -v
python tree_charge_audit.py results/tree-charge-obstruction.json
```

The audit independently reconstructs geometry on all 2,055 Catalan
states through width eight, using recursive tree traversal and Dyck
height returns rather than the production stack parsers. It checks
1,728 arbitrary small block/tail grafts, including ancestry crossing
copy boundaries. Literal lift controls at twelve widths through 130
use 5,655 sweeps and 319,725 gates in total, including the base history.
They check 2,257 descriptor histograms with 31,598 signed insertions.
No complete canonical period is traversed. A changed trade coefficient
fails the certificate, and the nonlinear-depth control prevents widening
the scope to all tree features.
