# Deferred forest powers inside the complete canonical counter

The forest evaluator now supplies exact **full profiles** on the native
whole shields whose marker histories follow from the joint-color floor.
This closes the gap between isolated power savings and complete counting.
The outer profile engine, recursive child powers, prefix compiler and live
forest share one set of resource caps and one ordinary profile cache.

At width 50, the two existing cut policies use 19.97% and 21.49% fewer
selected operations than the preceding periodic-prefix counter. Local
gates fall 25.63% and 27.43%. All 33 completed canonical controls and three
hard deletion codes agree with independent references. Both width-69
attempts still hit their caps. This is a finite-work improvement, with
no subexponential guarantee, new canonical period or uniform wall-time
speedup.

## 1. The native floor supplies the missing observations

A full profile for a source x and horizon H contains its endpoint A^H x,
elapsed time, post-sweep terminal count, and truncated deletion histories
of every initially balanced prefix. The standalone
[deferred evaluator](deferred-reset-coupling.md) computes the first three
quantities, but does not supply the general marker histories.

Use the [joint-color floor](color-floor-profiles.md) on an even native
sector. With kappa=2 chi+eta>0, the height at cut three is permanently at
least kappa. The first descending crossings of kappa-1,...,0 give permanent
inactive separators and independent Catalan factors. Consider exactly
the case where the completed leading factor has the full original width.
Since the factor widths are nonnegative and sum to that width, all other
factors are empty. The shield ends at n and the leading word equals x.

There is no balanced prefix between cut three and cut n, and the full
word is permanently terminal-zero. The only possible initial labels are
0, n, and the following small balanced prefixes:

| Label | Initial prefix | Deletion times |
| ---: | --- | --- |
| 1 | (1) | 1 |
| 2 | (2,0) | 1,2 |
| 2 | (1,1) | 2,3 |

Labels 0 and n have no deletion events. Truncating the displayed times
at H supplies every other marker history. Thus **any exact endpoint
constructor on this guarded class produces a full profile** by attaching
zero terminal visits and these histories. The endpoint method need not
reconstruct marker trajectories.

The implementation uses the existing smaller-factor reduction whenever
available, and retains accepted short periodic-prefix certificates ahead
of this new case. Defaults activate coupling only at width at least 12
and horizon at least 128. The guard uses the source, native sector and
proved floor; it needs no supplied orbit, period or endpoint.

## 2. Close the mutual recursion with one ledger

For an eligible word of width n, split after floor(n/2) cells and apply
the exact coupled prefix/forest transformation. Every demanded ordinary
child power has width at most ceil(n/2), strictly smaller than n. Those
requests go back to the actual outer profile engine, sharing its code
and power caches. Induction on width, together with the existing exact
profile composition rules, proves every successful answer correct.
Outside the new guard, the preceding engine handles the request.

The canonical macro loop is unchanged. On a complete root return it
reports the exact primitive period p, terminal visits v, and, for n>=2,

    epsilon = v mod 2,     T = (1+epsilon)p - n + 1.

At n=1 use epsilon=0. A capped run reports only the last completed outer
endpoint, elapsed time and accounting; it supplies no putative period.

The shared ledger counts:

* Ordinary literal sweeps plus every prefix-kernel construction sweep
  against the same sweep cap.
* Existing profile work and all charged reset construction, forest edits,
  child queries, endpoint assembly and cache release against one selected
  operation cap. Reset work is a subset of the global total, not another
  total to add to it.
* Retained code/power caches and short-prefix certificates, live profile
  records, retained reset kernels, live forest/compiler records and the
  endpoint loop table against one record-reference cap.

The audit checks that the charged reset subset in the outer ledger equals
the constructor's selected-work total. Live records are released on both
success and caps. Record references are a defined accounting unit, not
resident memory bytes; selected operations are not full bit complexity.
Timestamp arithmetic and dictionary operations still need bit-cost
analysis for an asymptotic claim.

### Kernel retention matters

Keeping every compiled reset kernel for the entire counter exhausts the
200,000-reference cap before width 50 completes. The default therefore
retains kernels only within a top-level reset-power call and its recursive
children. Once no reset frame is live, it clears those kernels, charging
their released references. The ordinary child-profile cache persists.

Nested child requests can reuse live kernels, but a later top-level query
may reconstruct the same prefix state. The earlier once-per-state compiler
property holds within each retained table, not across the whole counter.
No global uniqueness saving is claimed for this policy. Mandatory cleanup
after an operation cap is also charged, even if that makes the final
selected-work count exceed the cap; it does no further trajectory work.

### Preserve ordinary cycle skipping for huge supplied horizons

The new endpoint path must not replace the existing engine's ordinary
loop skipping by an H-step return iteration when H is huge. It evaluates
blocks of at most 1,024 sweeps and stores exact full-word endpoints. If an
endpoint repeats after d elapsed sweeps, that equality certifies a return
of length d. Skip as many whole copies as fit, then compute the remainder.
The certified return need not be primitive.

The shield's terminal observation is zero throughout and its marker
histories are already known, so this skip preserves the full profile.
Endpoint scans, saved records, each actual block construction and cleanup
are charged. This retains ordinary full-state loop detection; it is not
a newly compressed controller-return identity. Block size is a finite
policy parameter, not an asymptotic theorem.

## 3. Matched complete-counter audit

The [audit script](coupled_profile_audit.py) and
[saved result](results/coupled-profile-counter.json) use shared caps of
2,000,000 literal/kernel sweeps, 300,000,000 selected operations and
200,000 record references. They verify the source hashes of the historical
periodic-prefix baseline; the nineteen paired isolated powers are also
rerun with fresh engines. Every completed canonical result is checked
by a fresh independent scalar lap. Capped outer endpoints are independently
replayed through their reported completed elapsed time.

| Complete counter | Baseline selected ops | Coupled selected ops | Baseline gates | Coupled gates |
| --- | ---: | ---: | ---: | ---: |
| n=35, largest cut | 16,002,231 | 16,016,503 | 3,343,264 | 3,343,264 |
| n=50, largest cut | 47,076,099 | 37,676,346 | 10,873,969 | 8,086,679 |
| n=50, balanced cut | 43,775,758 | 34,366,371 | 10,165,567 | 7,377,179 |

Width 35 makes no eligible coupled query; extra guards add 0.0892% selected
work and leave its gate count unchanged. Both width-50 policies answer
453 coupled profile requests. Their total sweep counts are 403,503 and
354,936, including 147,917 kernel construction sweeps in each run. Peak
record references are 32,184 and 28,365. Both recover the known period
439,822; this is not a new period computation.

| Hard deletion-code width | Clock | Baseline selected ops | Coupled selected ops | Baseline gates | Coupled gates |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 50 | 366,482 | 38,092,168 | 29,737,306 | 8,631,371 | 6,187,508 |
| 42 | 73,100 | 6,173,199 | 5,122,042 | 1,371,675 | 1,026,208 |
| 48 | 70,968 | 6,050,136 | 4,991,554 | 1,347,185 | 1,000,197 |

Every initially balanced prefix's complete deletion code is checked,
not only the final clock. Total selected work on these three jobs is
39,850,902 versus 50,315,503; gates are 8,213,913 versus 11,350,231.

The width-69 largest-cut run reaches the shared record cap at outer clock
68, after 212,096,337 selected operations and 46,373,879 gates. The balanced
run reaches the shared sweep cap at outer clock 439,841, after 283,999,723
selected operations and 62,581,918 gates. These are the same completed
outer clocks as the historical baseline, with unfinished internal queries.
Smaller work totals on these capped runs are not completed-counter
speedups. Neither run computes p_69.

The persistent-kernel width-50 control reaches the shared record cap at
outer clock 170,631, with 199,978 retained references and peak 199,993.
The next requested allocation would exceed the cap. It returns no period.
This control is why kernel lifetime is part of the reported policy.

Additional verification covers:

* All 2,055 Catalan states through width eight, under both cut policies,
  with horizons 0,1,7,31: 8,220 full profiles per policy, 870 erodible codes
  and 1,185 shield certificates. These small controls force coupling from
  width six and horizon one, with short-prefix compilation disabled.
* Nineteen saved residual powers, with all marker histories compared to
  both the previous engine and independent scalar evaluation. Selected
  operations total 723,072 versus 1,120,158; gates total 104,864 versus
  244,864. This full-profile/shared-budget comparison differs from the
  earlier standalone deferred-evaluator accounting.
* Two native silent powers at horizon 10^50+13, of widths six and 36.
  Full endpoints, marker events and visits agree with independent cycle
  references, and ordinary endpoint-loop skips exceed 10^49 sweeps.
* Twenty-eight related unit tests, including both power-cache settings,
  shared sweep/operation/record caps, cleanup, persistent reuse, retained
  earlier shortcuts and independent small canonical counts.

The independent reference work totals 2,668,175 sweeps and 110,944,238
gates, recorded separately from constructor work. All 21 source hashes
and both fixture hashes match. Exploratory runs are outside these fresh
audit totals. Recorded Python wall times vary and do not improve uniformly;
the demonstrated improvements are the explicit work counters above.

## 4. What remains to construct

The endpoint-only integration gap is closed on this guarded native class.
It is now possible to assess a new forest/controller identity directly
inside a complete counter with shared budgets, rather than extrapolating
isolated power savings.

The unresolved cost is still the number of actual controller returns
and recursive requests. Deferring untouched child trees does not remove
the H<=K R iteration barrier for a segment evaluated by literal kernels
and explicit reset blocks without a quiet-cycle answer. Ordinary exact
endpoint repetition remains available but gives no general short return.

The next substantive target is a proved transformation spanning multiple
coupled returns, with the actual feedback, endpoint, elapsed clock and
terminal parity retained and its guards and construction paid. Merely
enlarging retained kernel tables is already an unsuccessful memory policy
on the completed width-50 workload. If no such identity emerges, the
user-authorized mathematical detours remain worthwhile; the original
subexponential counting objective is still unachieved.

The subsequent [reach-profile construction](reach-guard-profiles.md)
does construct finite zero-buffer guards through smaller stopping queries,
preserving the complete profile. Its 173-sweep control absorbs multiple
positive exchanges with all guard work paid. However, the whole variant
loses to this coupled engine on all nineteen saved powers and roughly
doubles selected work at width 50. Retain this engine as the performance
baseline. That variant has not yet propagated reach observations through
these coupled shortcuts, so a combined implementation remains to be
measured; its stopping computations still need a cost bound.
