# Prefix XOR by depth and exact removal of the highest layer

One ordinary Snaperz sweep factors into n-1 transformations L_h.
Each acts by prefix XOR on binary runs in the preorder depths of
a plane forest. Its inverse is a binary first difference. All powers
of an individual layer have short formulas, as do powers of any set
of nonconsecutive layers. The full product still has interactions
between adjacent depths.

The [implementation](depth_layers.py) also gives an exact relation
between hard height limits and the original problem. For n>=2,
limiting depth to n-2 and starting from all ones removes just one
tick from the canonical period and preserves the parity of terminal
visits. This identifies a simpler boundary condition, without an
asymptotic improvement so far.

## 1. Layers

Use zero-based indices throughout. For particle i at site p_i put

    d_i = i-p_i.

This is the height before up-step i of the Dyck word. The admissibility
conditions are d_0=0 and 0<=d_(i+1)<=d_i+1. If desired, these are
preorder depths with an implicit common parent above depth zero.
Write an entry as a leaf if it is last or the next depth is no greater.

For each h between 0 and n-2 use the maximal contiguous runs of

- all entries of depth h,
- all leaves of depth h+1.

Within a run encode depth h by one and depth h+1 by zero. Replace
each bit by the XOR of all bits through that bit within its run.
Decode and keep all other entries unchanged. This defines L_h.

**Theorem.** Apply L_0 through L_(n-2) in this order to get A.

To prove it, split the [particle gate](facilitated-sweep.md) on i
into tests T_(i,h) for the value d_i=h, for 0<=h<=i<=n-2. At this
value the gate switches d_(i+1) between h and h+1 exactly when it
has one of those values and the next depth d_(i+2) is at most h+1.
A missing next depth passes this last test. Indeed the ordinary
gate exchanges p_i and p_i+1 as choices for p_(i+1) provided that
p_(i+2)>p_i. Tests at one i are mutually exclusive and commute.

Across i and i+1, the only potentially interfering tests T_(i,h)
and T_(i+1,l) have l=h or l=h+1. The first can change the second
test's control only at those levels. The second can change the
first test's right inequality only by crossing between h+1 and h+2.
More distant ranks commute. Thus sorting into increasing h, retaining
increasing i inside each h, preserves the action.

At fixed h the eligible runs are unchanged by every test. In
particular, changing h to h+1 requires the result to be a leaf.
An existing depth h+1 just before a changed entry has the same
leaf status, since both choices are at most h+1. The successive
tests add each encoded bit to the following one modulo two using
the already updated control. This is precisely prefix XOR.

For example O_8 starts at 00000000 in depth coordinates. The first
L_0 gives 01010101 and no higher layer acts. On the second sweep
L_0 gives 00110011 and L_1 gives 00120012.

## 2. Arbitrary powers within a layer

Write S for the zero-filled right shift on a run of length m. The
inverse layer is 1+S on this run. Over the binary field

    (1+S)^(2^b) = 1+S^(2^b).

Thus an arbitrary signed power e of L_h can be evaluated by reducing
-e modulo the least power of two at least m, then applying one shifted
XOR for each set bit. For example L_h^(-1024) changes no run of length
at most 1024. The period of a specific run with a one is the least
power of two at least the suffix length starting at its first one,
since precisely the shorter shifts of that vector are nonzero.
A zero vector has period one. Take the maximum over runs.

The full order of L_h is the least power of two at least n-h,
attained on (0,1,...,h-1,h,...,h). An arbitrary such power needs
O(n log(n+1)) bit XORs, plus index arithmetic and the time input.
Distant layers commute, so any word in just the even or just the odd
depths, with binary exponents, reduces to one power for each depth.

## 3. Reordering depth layers

The ordinary period of the root survives any ordering of the layers.
Moreover its terminal word is shifted by the number of descents in
the inverse order. Fix an order defining B and set

    q_(n-2) = 0,
    q_h = q_(h+1) + [layer h+1 precedes h in B].

Form M by applying q_h copies of L_h, round by round in increasing
h, skipping a layer when its prescribed quota has been used up.
Then B M = M A. Both words have the same counts, and their projections
onto any two neighbouring layers h,h+1 are identical, alternating
from h. Indeed a one-copy excess of h before B is exactly the case
where B uses h+1 first. To compare the whole words, take their
required first letter from wherever it occurs in the other word.
Every letter it crosses must commute with it by the identical
neighbour projections. Iterate to prove equality.

M is a permutation and fixes the root (0,1,...,n-1) since the only
active layer there, n-2, has zero quota. Only layer zero can change
the terminal observable [d_(n-1)=0]. M follows the ordinary ordering
for q_0 partial rounds, with all omitted operations movable past
the retained ones by commutation. More explicitly, complete M to
q_0 rounds by adding the missing letters in their ordinary order.
Each omitted letter has no later retained occurrence of itself or a
neighbour, since the quotas drop by at most one with each increase
in depth. These extra letters omit L_0. Thus the terminal bit after
M equals that after q_0 ordinary sweeps. This proves the claimed shift.
For instance descending depth with the same prefix XOR inside each
layer takes the root to all ones in a single step.

## 4. A hard wall on prefix surpluses

Truncate the list to L_0,...,L_(k-1) and use only states with all
depths at most k, where 0<=k<=n-1. Equivalently, with

    b_i = sum_(j<i) x_j - i,    0<=i<=n,

require b_i<=k. Both maxima are the highest Dyck peak minus one.
In the original order by spatial sites i=1,...,n-1, the map fixes
b_i when b_i=b_(i-1)-1 and otherwise cycles b_i **downward** on

    b_(i-1), ..., min(k,b_(i+1)+1).

Indeed regroup T_(j,h) by site p_j=j-h=i-1. Adjacent interfering
tests have nondecreasing site, so retain increasing j at each site.
At a fixed site with positive occupancy and previous prefix mass P,
the possible active ranks j begin at P. Each test exchanges masses
through the site of j+1 and j+2 when both are attainable. In
surpluses this exchanges h and h+1. The retained transpositions
therefore apply in increasing order exactly along the stated interval,
giving the downward cycle. An empty site never supplies a control.

This gives a particularly short simultaneous inverse. With old
neighbours (a,b,c) and exterior entries b_0=b_n=0, set

    b' = b      if a=b+1,
         a      otherwise if b=k or b=c+1,
         b+1    otherwise.

The inverse scans from right to left, so its right neighbour has
already updated. But that updated value equals b-1 just when the
old value was b-1, since that is the frozen case at the next gate.
For the right boundary the statement holds directly. Thus the old
triple suffices. At k=1 this becomes 1 XOR a XOR b, giving a
second linear description of the one-layer case.

## 5. The top transposition

At k=n-2 the domain excludes just R_n. Indeed reaching depth n-1
forces the entire increasing ramp. The missing L_(n-2) is one
transposition, between that ramp and the same ramp with its last
depth reduced by one. The latter is A R_n, since every earlier
layer fixes R_n. The truncated sweep fixes R_n when extended to the
full domain and, on the rest, bypasses exactly R_n in the ordinary
cycles. Consequently the cycle from O_n has period p_n-1. The
omitted state has terminal bit zero for n>=2, so the parity of
terminal visits still gives epsilon_n. This proves the counter in
the implementation. At n=2 it uses k=0 and a fixed all-one state.

Removing additional layers may reroute the remaining states.
For example at width five, depth limit two gives period ten,
whereas the ordinary period is thirteen. There is no assumption
that repeated truncation simply subtracts one.

Run `python -m unittest test_depth_layers`. The tests compare direct
toggles with powers and their exact orders through width eight,
all caps and the top transposition on every Catalan word through
width nine, every layer order on the root through width seven,
and the recovered pulse counts through width 32.
