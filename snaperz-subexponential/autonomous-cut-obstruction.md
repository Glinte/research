# Persistent independent cuts leave linear native cores

The silent-prefix compiler reduces some actual costly powers, but its
remaining failures are not all short cycles beyond the current period
cap. A fresh diagnostic identifies 31- and 32-cell interacting components
inside actual width-34 powers. An explicit all-width native family shows
that this limitation persists even with unlimited certification effort:
its finest permanent independent partition has widths (n-2,1,1).

The family starts with occupancies at most three. Nevertheless its orbit
attains occupancy n-2, and its smallest proper terminal-zero prefix has
width n-1 and the same primitive period as the whole source. An explicit
closed-cycle prefix certificate therefore enumerates that full period.

This excludes a uniform reduction of native powers to independent
contiguous components of sublinear width. It does not exclude interacting
summaries, induced return maps, or arithmetic evaluation of a large
component. No exponential lower bound on the family period is proved,
and no lower bound on general canonical counting follows.

## 1. The exact criterion for an independent fixed cut

At cut k, between coordinates k-1 and k, let a,b be their occupancies
when that gate is reached in a left-to-right sweep. Define its signed
rightward mass flux by

    f_k = 0       if a=0,
          -b      if a=1,
           1      if a>=2.

If M_k(x) is the mass in the first k cells, then

    M_k(Ax)-M_k(x) = -f_k.                               (1)

Every other gate preserves that prefix's mass. Moreover f_k=0 precisely
when this gate fixes both of its coordinates: either a=0 or (a,b)=(1,0).

Fix a source and a finite interval of H sweeps. A contiguous partition
is independent when, at every time 0,...,H, every physical block equals
the corresponding ordinary power of its initial block. The blocks may
have arbitrary mass; they need not be Catalan.

**Criterion.** The partition is independent if and only if every removed
boundary has zero flux on every sweep of the interval.

For sufficiency, every boundary gate is the identity, so the internal
gates are exactly the separate ordinary block sweeps. Induct on time.
For necessity, an ordinary block preserves its mass. Every prefix ending
at a partition boundary must therefore have constant mass, which (1)
forces to have zero flux at every tick.

Consequently form a path graph on the physical cells, retaining edge k
if any sweep has f_k!=0. Its connected components give the unique finest
independent contiguous partition for this interval. This is a theorem
about all intermediate powers. Merely matching a final endpoint, or
sampling at a longer return time, has a weaker requirement.

The same necessity applies to the existing fixed surplus completions:
adding fixed zero padding or removing fixed separator zeros does not
change a block's mass. It does not apply to a representation that permits
real mass exchange, changing boundaries, or coupled update rules.

A witnessed edge is also an obstruction to a permanent cut on the whole
cycle. For a finite permutation trajectory it recurs from every starting
phase. Unwitnessed edges in a finite interval may activate later, so its
component widths only lower-bound the corresponding full-cycle widths.

## 2. An explicit native family

For every even n>=6 define

    F_n = (n-2,0,2,0^(n-3)),
    V_n = (2,3,1^(n-5),0,0,0).                           (2)

Both words have mass and width n and satisfy the Catalan inequalities.
They lie in the native even sectors and have chi=1, eta=0. In particular
they are foreign to the canonical orbit, whose chi is zero.

There is a complete initial expansion formula:

    A^t F_n = (n-2-t,3,1^(t-1),0^(n-t-1)),
                                    1<=t<=n-3.          (3)

The first sweep sends one unit into the zero at coordinate one, whose
singleton pulls the two units at coordinate two. This gives
(n-3,3,0^(n-2)). On every subsequent sweep covered by (3), the head sends
one unit. The second cell retains three and sends one onward. Every
occupied singleton in the following run receives and forwards that unit;
the first zero becomes the new singleton. This proves (3) by induction.
In particular V_n=A^(n-4)F_n.

On the very next sweep from V_n the flux vector is exactly

    (f_1,...,f_(n-1)) = (1^(n-3),0,0).                   (4)

Thus every independent partition over even that one-sweep interval must
keep the first n-2 cells together. The initial occupancies are at most
three, and its initial prefix surplus is at most three. Small initial
values do not imply a decomposition into small recurrent blocks.

## 3. The permanent tail and the sharp full-cycle statement

The established [joint-color floor](color-floor-profiles.md) gives
H_3>=2 chi+eta=2 at every phase. In F_n, the first descending crossings
of heights one and zero are at cuts n-1 and n. The permanent-crossing
theorem therefore fixes coordinates n-2 and n-1 at zero forever.

In fact neither of their incoming gates can change them. The first n-2
cells evolve by their own ordinary sweep, and their terminal occupancy
is always at most one. If it were at least two immediately before its
gate against the next fixed zero, that gate would send one into the
zero, a contradiction. A terminal one against zero is itself unchanged.

Combining this permanent tail with (4) gives the exact full-cycle result:

    finest permanent independent component widths = (n-2,1,1).       (5)

It holds from every phase of the same cycle, since each active edge in
(4) recurs. No choice of a more favorable phase produces smaller
permanent contiguous blocks.

Let P_n be the primitive period of this family, distinct from the
canonical period p_n. There is a related sharp statement for the current
compiler's stronger terminal-zero promise:

    smallest nonempty proper permanently terminal-zero prefix
        has width n-1 and primitive period P_n.           (6)

For any smaller prefix of width at most n-3, a closed terminal-zero
trajectory would make its outgoing gate permanently inactive, contrary
to (4). The width-(n-2) prefix is autonomous but has terminal one at
phase n-3 in (3), so it also fails this promise. The width-(n-1) prefix
has a permanently zero terminal and succeeds. Deleting the final fixed
zero is injective on the entire orbit, so this prefix retains period P_n.

Thus a prefix compiler limited to width B<n-1 cannot recognize any
permanently terminal-zero prefix, regardless of its period budget or
starting phase. Allowing width n-1 does not give a shorter certificate:
explicit certification of its closed ordinary cycle needs at least
P_n distinct phases, and direct gate verification uses (n-2)P_n gates.
A more compressed mathematical certificate remains outside that
explicit-list lower bound.

This gives an all-width failure of the proposed coverage property, not
an exponential time lower bound. Exponential growth of P_n is unproved.
Nor does (5) prevent a large component from admitting a different fast
powering formula or a useful return-map reduction.

## 4. Exact occupancy growth from a small initial state

The autonomous first n-2 cells are periodic, unforced, and terminal-capped
by one. The [terminal-cap maximum principle](terminal-cap-maximum.md)
therefore bounds their coordinate maxima by

    max_t x_i(t) <= n-2-i,             0<=i<=n-3.          (7)

The seed F_n attains head n-2. Thus the global maximum occupancy of the
whole cycle is exactly n-2, despite max(V_n)=3. At least n-2 distinct
head values occur in (3), including the initial seed, so P_n>=n-2.

The maximum head also identifies F_n uniquely. At an even head n-2 the
native state is in the staggered sector, leaving only two units outside
the head. Color chi=1 either requires a positive second coordinate at
least two, or a zero second coordinate and positive third coordinate.
The former would have to be odd and at least three by the native good
pair condition, which is impossible with two remaining units. The
latter forces the third coordinate to be exactly two. All other cells
are zero. Hence the peak test x_0=n-2 is an exact return marker for this
family, but evaluating its return time is still an open computation.

## 5. Actual residual powers

The observer was rerun around the current silent-prefix engine on all
three saved hard deletion codes. All three engine work ledgers match the
previous cold audit exactly. Observer storage and operations are separate;
none of its recorded states is used as a counter answer.

Select the eight queries of greatest exclusive gate cost per job, then
retain their powers of horizon at least one hundred. This gives nineteen
powers. Their complete intervals are replayed to certify active cuts,
and an independent scalar implementation reconstructs every flux from
prefix mass differences. In ten of the nineteen, the largest necessary
component occupies at least 80% of the source width. Examples include:

| Job width | Power width | Horizon | Finest interval component widths |
|---:|---:|---:|---|
| 50 | 34 | 435 | 31,1,1,1 |
| 50 | 34 | 435 | 32,1,1 |
| 42 | 18 | 926 | 16,1,1 |
| 48 | 26 | 435 | 23,1,1,1 |

These are exact interval partitions, and lower bounds for permanent
cycle partitions. They are diagnostic evidence for the actual workload;
they do not assert that the explicit family (2) occurs in a canonical
computation.

The diagnostic also independently probes each zero-ending proper prefix,
with a 4,096-sweep cap. It distinguishes two causes of failure of the
current twelve-cell, sixty-four-period compiler. The largest-cost
width-34 power has a twelve-cell prefix of period 152; that is a genuine
short-width cycle beyond the current time cap. But in each of the two
31-/32-cell controls above, every eligible prefix through width twelve
leaks within fourteen sweeps. A larger period budget alone cannot
certify those prefixes as permanently terminal-zero.

One control also illustrates why interval silence must not be promoted
to permanent silence. Its width-32 prefix stays terminal-zero through
the entire 435-step query, then leaks at sweep 1,026 in the isolated
prefix probe. The current closed-cycle test correctly requires more
than a finite quiet observation. A cap without return or leakage remains
inconclusive about either eventual outcome.

The finite query audit does not estimate the average behavior over all
native states. Its selection targets unresolved expensive computations.
The constructor's new independent-prefix savings remain valid; this
follow-up changes the next research target rather than the solver.

## 6. Verification, cost and next obligation

Four new tests check the flux identity and the exact partition criterion
on every Catalan state through width six, all family expansion formulas
through width 128, and complete family cycles through width 24. Related
compiler and floor suites pass alongside them: twelve tests in total.

The [audit](autonomous_cut_audit.py) saves explicit witnesses and hashes:

* Actual interval diagnostics: 9,240 sweeps / 240,536 gates, plus the
  same scalar work independently to reconstruct the fluxes.
* Isolated prefix probes: 113,810 sweeps / 2,833,550 gates, plus the
  same independent reference work.
* Family expansion and one-step checks: 4,030 scalar sweeps /
  345,402 gates over 62 widths.
* Ten complete family cycles: 2,318 scalar sweeps / 45,626 gates.

The three full observed solver runs and their observer ledgers are also
retained in [the evidence](results/autonomous-cut-obstruction.json).
Twenty source hashes and two fixture hashes identify the checked code
and inputs. These fresh audit totals exclude the earlier exploratory
probes and broader capped family scan. No new complete canonical counter
or new width-69 attempt is represented by this diagnostic.

The autonomous-prefix branch now has both a useful exact implementation
and a proved coverage limitation. Retain it without trying to cure the
limitation by unbounded table growth. The next constructive target is a
coupled return transformation for one of the saved 31-/32-cell cores:
summarize several boundary exchanges together and preserve endpoint,
elapsed clock and terminal parity. The original input and child queries
must be constructed and charged; a supplied boundary word is not a
solution to the missing feedback problem. Further sharpening this fixed-
cut obstruction is not the next target. The subexponential counting
objective remains open.

The [coupled-reset follow-up](reset-coupling.md) now constructs those
individual returns using a Catalan forest, with cold savings on the two
designated cores and the wider residual sample. It retains the actual
feedback and has a linear compiler-state bound. Compressing successive
returns, rather than merely evaluating each one, remains unresolved.

```sh
python -m unittest test_autonomous_cut_obstruction test_periodic_prefix_profiles test_color_floor_profiles
python autonomous_cut_audit.py
```
