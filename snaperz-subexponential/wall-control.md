# One extra pair is insufficient at cut 27

The [even wall recursion](wall-even.md) gives a finite test for
which prefixes can occur on a packed lap. At each active pull
allow a fresh choice of the mass through the pull site, subject to
an even upper bound. This relaxes the actual suffix dynamics.
Any prefix excluded by the relaxed test is excluded on the lap.

At cut 27 the test excludes a **whole erodible native cycle at
mass 28**, even with mass 30 allowed at every pull. Allowing 32
reaches every one of its 14 pull prefixes. Direct sweeps suffice
to verify this separation. It concerns a fixed finite cut and
gives no asymptotic bound on the size of the reachable set.

## What the suffix can supply

Number sites from zero. At an active pull the effective occupancy
at site h-1 is one and site h is positive. For an even packed lap,
the mass through h, including both sites, is even. Indeed the
[good pairs](defect-front.md) have even mass, as does a possible
unpaired head. The effective occupancy just before a pair starts
is even. This follows by propagation through (0, even) and
(odd, odd), starting with zero or the unpaired head. Thus the
effective one must be at the first site of a pair.

Write the through mass as 2r and bound it by 2m. Start with the
all-zero address of length h-1, which occurs on the packed lap
by the [cut formula](wall-cut.md). At an address x choose
any r from its cost c(x) through m and take

    x -> Q W_r x.

The elapsed time is twice the sum of the outside duration and
L_r at the new address. The actual choice of r depends on the
suffix. The formula for the next prefix applies to every suffix,
so the directed closure contains every address visited on any
even packed lap of total mass at most 2m and width greater than h.

For fixed r the transition permutes the finite set of names with
c at most r. Extending by the identity on the remaining names
shows that reachability is symmetric. In particular a closed set
disjoint from the initial address cannot be entered. Equivalently
each allowed step can be reversed by a finite number of steps
at that same mass.

## The finite test

Use the half units of the even recursion. For h at least 16 the
first 15 digits remain zero. At cut 16 the all-zero name is
fixed by Q and by every W and J where defined, by the
[single-prefix kernel](wall-kernels.md). The extension rules for
Q, W and J then preserve this initial string by induction.

Let b be the least integer with 2b at least h+1. List every
address of cost at most b starting with these 15 zeros. To extend
an initial segment x append precisely the integers from zero
through L_b(x)-1. These are the targets. Separately search from
zero using the transitions above with m=b+1. The middle column
of counts includes any visited names of cost b+1.

| Cut | Targets | Reached at any allowed mass | Missing targets |
|---:|---:|---:|---:|
| 16 | 1 | 1 | 0 |
| 17 | 218 | 219 | 0 |
| 18 | 234 | 469 | 0 |
| 19 | 234 | 390 | 0 |
| 20 | 703 | 1871 | 0 |
| 21 | 703 | 1617 | 0 |
| 22 | 2814 | 8915 | 0 |
| 23 | 2110 | 5901 | 0 |
| 24 | 11023 | 38463 | 0 |
| 25 | 8680 | 35878 | 0 |
| 26 | 52554 | 190110 | 0 |
| 27 | 35430 | 150549 | 14 |

At h=27 the missing names are exactly

    0^15 || (217,0,v,0,0,0,1,0,0,0,w),   v in {1,3}, 0 <= w <= 6.

Their actual zero runs in the stopped codes are twice these
digits. Since m=16 also permits all the paths at m=15, reaching
these last 14 suffices to cover all targets at that cut.

## A smaller physical certificate

Take the displayed name with v=1 and w=0. Its decoded prefix is

    (15,1,1,1) || 0^14 || (3,1,1,1,1,1,0,0,1).

For each trial at prefix u append the single pile 2r-sum(u) if
positive. Sweep once to clear it. Continue up to the next positive
last site that clears on the following tick. Retain the earlier
27 cells just before that clearing. This is the same transition
by the return formula, now evaluated without recursive matchings.

* With r=14 the 14 positive phases form the section of a single
  ordinary orbit of primitive period 6094. They pass the good-pair
  test and all finish erasing within 3749 steps.
* With r in {14,15} the directed search from this prefix closes
  on 170 prefixes, of masses 27, 28 and 29 with multiplicities
  14, 21 and 135. Its 184 allowed transitions take 16420 sweeps
  in total. The all-zero address is absent.
* From the all-zero address take r=14 plus each successive digit
  of the following string. All 57 choices are legal and reach
  the displayed prefix in 4260 sweeps.

      020101122222222222222222200010101010112222222222211221220

This last path uses independent mass choices. It makes no claim
that a single actual suffix supplies the choices in that order.

Run `python3 wall_control.py` for the whole table and exact
exception set. Run `python3 -m unittest test_wall_control` for
the smaller certificate, including a direct comparison of all
184 transitions and every step of the 57-pull path.
