# Sharing two long intervals between widths 50, 64 and 69

Write X_n(t)=A_n^t O_n, with time measured from all ones.
One [joint calculation](coupled_checkpoints.py) gives

    (p_50, epsilon_50, T_50) = (439822, 0, 439773),
    (p_69, epsilon_69, T_69) = (1125011, 0, 1124943),
    H(O_64) = 439773.

It produces the width-50 [hard terminal gap](inverse-silence-counting.md)
of length 293552, constructs a checkpoint at time 437842 for width
69 and finishes that count by scanning 249191 layers. It takes no
longer-width state, period, long gap length or checkpoint time as
input. **Every width n>=64** has the same first 49 cells as X_50
throughout times 73087 to 366636 inclusive. This holds even with
an arbitrary Catalan tail after the initial O_64.

The interval uses a cut at which the prefix has *more* particles than
cells. A second interval reuses an earlier 42-cell trajectory backwards
via the [reflection](reflection-bridge.md) K. These are exact reductions
for the indicated cases. The short offsets are specific to this
certificate. We have no uniform bound on the number, discovery cost
or lengths of such overlaps elsewhere.

## 1. Warm-up and the first common interval

Evolve X_50 and the eroder G on O_64 through s=1890. On the second
trajectory keep a separate suffix from the input O_64 || z. Begin
with z and replace it by A(1^b || z) at each step, using the eroder's
deletion bit b. This is the [ordinary suffix rule](completion-from-deletion-code.md).
After s steps the eroder has width 56. Call the evolved suffix Z.
For width 69, z=O_5 and Z has width 13.

The two computed states X_50(s) and G^s O_64 have the same balanced
prefix r of width 42, ending in zero. Find the first positive time
q with (A^q r)_last=1. The scan gives q=71170. Up to s+q-1=73059
both states are products of A on this common prefix and two suffixes
of widths 8 and 14. Their computed periods are 6 and 12, and the
14-cell cycle is terminal-zero throughout. Thus the 56-cell prefix
is still the entire eroder, and Z evolves independently.

Execute 28 further sweeps on both words, reaching a=s+q+27=73087.
Check that the 56-cell word still never deletes and the smaller
word has terminal one at a-1 and zero at a. The two words now have
the form

    X_50(a) = P || 0,       G^a O_64 = P || V,

where P has 49 cells and 50 particles and V=(1,1,3,1,0,0,0)
has period 6 with permanent final zero.

## 2. A long common interval from a half scan

[Restart the layers](resume-layers.md) at root phase a+49 using X_50(a).
The first idle layer is j=439822. Only 293550 layers are scanned,
so the divisibility test gives p_50=j. The midpoint bit is zero.
The same scan checks that both last cells of X_50 are zero at
times a+1 through the midpoint measured from O_50. The last-particle
reflection extends this to every time through

    b = j-98-a-1 = 366636.

Through these steps the isolated 49-cell output ends in zero. Indeed
its boundary gate on the 50th cell could not have left both final
cells zero otherwise. The gate is therefore also idle against V.
By induction G^t O_64 shares those first 49 cells, and its remaining
seven cells follow the isolated V cycle. Terminal silence of V keeps
the 56-cell cut inactive with any further tail. This proves the
all-width assertion. The contact at 49 need not be balanced.

The endpoint X_50(b) itself is K_50 X_50(a+1), since K fixes R and
reverses A. Its next two terminal bits are zero and one by direct
evaluation. This exhibits consecutive terminal events at a-1 and b+2,
so the gap is 293552. The ending state, returned as terminal_target,
is the specified difficult input. Only the half scan and short
boundary checks were needed.

## 3. Reuse a reflected 42-cell interval

Reassemble G^b O_64 from that reflected prefix and the V cycle.
Another 139 sweeps without deletion give d=b+139=366775 and a split

    G^d O_64 = P' || W,            |P'|=42, |W|=14.

Let u=A^(q-1)r be the last input saved in Section 1. The short check

    P' = A^102 K_42(u)

identifies this state with K_42 A^h r for h=q-1-102=71067. Consequently

    A^i P' = K_42 A^(h-i) r,       0<=i<=h.

K preserves the terminal bit. All the indicated r states end in zero.
The first 42 cells therefore evolve independently through time
w=d+h=437842. This reuses the earlier waiting interval without another
42-cell first-event scan. It explains most of the later
[shared width-42 wait](canonical69-shared-wait.md) directly from a
previous part of the same trajectory.

For **every** initial tail z the ordinary full state at w is

    K_42(r) || A^h(W || A^(d-s) Z).

Z is the paid small-time construction in Section 1. In the 69-cell
case its period is 129, and the indicated 27-cell word has period
3430. Both cycles are constructed. Arbitrary z requires its own
two powers. To evaluate H at 64 instead, W erases independently
within h steps (in fact in 20). Thus G^w O_64=K_42(r). Its remaining
clock by direct erasure is 1931. This gives the equality of H(O_64)
and T_50 by two explicit clock calculations.

At width 69 the new ordinary checkpoint permits a restart at root
phase w+68. The next idle layer j=1125011 is 249191 layers away.
The only possible multipliers j/p_69 besides one are 2, 3 and 4 by
the restart bound. None divides j. This proves primitivity and oddness,
so no further terminal replay is needed.

## 4. Accounting and verification

The fixed offsets 1890, 28, 139, 102, the widths and the cuts specify
the proposed calculation. All necessary matches and silence statements
are verified by the program. The chosen search caps are explicit and
failure is inconclusive.

| Work in the joint constructor | Count |
| --- | ---: |
| Ordinary sweeps, including suffix cycles and erasures | 82674 |
| Gates in these sweeps | 3285189 |
| Additional ordinary sweeps for retiming | 58 |
| Additional ordinary sweeps for K | 131 |
| Gates in K | 5763 |
| Bit-parallel layers across both searches | 542741 |

A layer and an ordinary sweep have different costs. From the two
roots separately the direct layer counter takes 1564833 layers
without finding H(O_64). This comparison gives no asymptotic speedup.
The earlier exploration and independent literal tests are additional
work. No optimization of the short offsets or search for a uniform
selection rule is included in the table.

    python coupled_checkpoints.py
    python -m unittest test_coupled_checkpoints test_resume_layers

Tests recompute both periods from the roots, check the entire 49-cell
interval, the terminal gap, both endpoint words and the erasure time
against direct evolution. A changed reflection fails the certificate.
