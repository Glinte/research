# Canonical period signatures for uniform return reductions

There is a cheap obstruction to a much larger class than the two-parameter
arithmetic family. Fix a removed width R. Allow **any** permutation G_m of
the Catalan states C_m, with distinguished root (m,0,...,0), and assign a
step from x the duration

    x[0] + c_R,

where c_R is independent of m. Suppose its weighted primitive root period
equals the physical canonical period p_(R+m) for every m>=1. No particular
decoder, zero-prefix section, or formula for G_m is assumed.

Then the singleton C_1 forces c_R=p_(R+1)-1. Write p=p_(R+1), and let r
be the number of states on the G_m root cycle. The root contributes m-1
to sum(x[0]-1); every other state contributes between zero and m-2,
because only the root has head m. Therefore

    r*p + m-1 <= p_(R+m) <= r*(p+m-2) + 1,
    1 <= r <= Catalan(m).

These inequalities prove a necessary integer interval for r, computable
without enumerating C_m or a physical orbit. At m=2 they are exact:

    p_(R+2) is either p_(R+1)+1 or 2*p_(R+1)+1.

This condition applies even to an otherwise unrestricted successor map.
Changing the endpoint formula alone cannot repair a failed signature.

For F_(d,q)=P_d A^q E, the singleton additionally forces
d+q=p_(R+1)-1. On C_2, P_d is the identity and both A and E exchange the
two states. Thus q odd gives the first possibility; q even gives the
second. In the previous normalization d=2R-1, q is forced to
p_(R+1)-2R. The tempting alternative formula q=T_R-R is not generally
valid: for R=5 it already gives the wrong return at residual state (1,1).

For example, the exact p_18=468 and p_19=936 rule out R=17 in the broad
model: the only predictions are 469 and 937. This is a contradiction on
canonical root periods, not merely on an unrelated suffix state.

## What this does and does not establish

The theorem applies to uniform families defined down to residual dimension
one, with the unaugmented state set C_m and exactly the head-plus-constant
duration above. It does not cover additional controller states, a duration
depending on the suffix, a coefficient of the head other than one, or a
family that is only asserted for larger residual dimensions. It also does
not rule out isolated reductions at a single physical width.

The full counting goal remains open. A rejection at some removed widths is
not a proof against every unbounded hierarchy. Conversely, passing the
inequalities or matching a finite list of periods does not prove an
endpoint identity, a first return, midpoint correctness, or fast evaluation.

The [implementation](../../../return_period_sieve.py) retains both possible periods
when only the physical pulse count is known. In T=(1+epsilon)*p-n+1, the
epsilon=1 alternative is allowed only when p is even. It never selects a
midpoint bit to make the rejection work. The optional arithmetic-family
sieve pays explicitly for every small Catalan table it constructs.

## Finite audit and provenance

The [audit](../../../return_period_sieve_audit.py) and
[raw results](../../../results/return-period-signatures.json) separate three tasks:

1. Apply the broad inequalities to all available pulse measurements,
   preserving every allowed midpoint interpretation. Of 114 removed widths
   with enough data, 106 are rejected; only 1,2,3,4,7,8,15,16 survive this
   necessary test. In particular, every R from 17 through 95 is rejected,
   as is every odd R from 97 through 133. The latter checks use residual
   dimension three because the intervening odd physical widths are absent.
   R=135 lacks a second measurement; even R>=96 lack their base measurement.
2. Independently recompute every physical count through width 40. These
   checks cost 2,264,989 literal sweeps, including midpoint replay, and
   give unconditional finite rejections at 30 of R=1,...,38. The remaining
   larger-width deductions are conditional on the supplied measurements;
   their import provenance is in [data/README.md](../../../data/README.md).
3. For the eight survivors, test **all** nonnegative arithmetic parameters
   d,q satisfying the forced sum, without requiring d=2R-1. R=7 and R=15
   fail by residual dimension four. The remaining parameters are uniquely
   identified by residual dimensions at most seven:

| Removed R | d | q |
|---:|---:|---:|
| 1 | 1 | 0 |
| 2 | 3 | 1 |
| 3 | 5 | 0 |
| 4 | 7 | 5 |
| 8 | 15 | 15 |
| 16 | 31 | 435 |

The arithmetic parameter test constructs 21,810 small table states across
1,746 evaluations, charging 438,675 gate evaluations and 343,873 permutation
entry updates. Those costs are separate from the physical verification.
The broad data sieve itself needs 341 integer comparisons and zero sweeps.
Ten focused tests check the inequalities against every permutation through
dimension three and every possible root-cycle subset at dimension four,
the uncertain midpoint conversion, parameter exhaustiveness, sparse-data
handling, and 625 literal one-zero returns through dimension seven.

The R=1 row is the existing one-zero return in these coordinates. Starting
at D_1(a,z)=(a+1,0,z), the first a sweeps feed a unit into (0,z) each time,
producing E(a,z). Its head is positive after every injection. The next
sweep resets the first pair and applies A to the remaining tail, giving
D_1(P_1 E(a,z)) at time a+1. There is no earlier return to the zero-second
section. The other rows already have the all-suffix certificates in
[arithmetic-induction-closure.md](../../../arithmetic-induction-closure.md).
Finite period matching is not used as their proof.

This also shows why arbitrary parameter fitting is not a new next step:
in the tested range it only rediscovers the certified families. There is
no claim that removed widths beyond the available data are excluded.

## Consequence for the next attempt

Do not seek a new successor formula while retaining the same uniform
head-plus-constant duration and state set. On the rejected widths this is
impossible already at the canonical root. A candidate must specify which
assumption changes, for example a suffix-dependent excursion duration or
additional controller states, and prove its complete suffix action.

That is a restriction on the next proposal, not a completed proposal. A
state-dependent return word obtained by simulation still pays for its
excursion. A useful construction must also bound its number of controller
states, recursive calls, and intermediate descriptions, and support the
physical midpoint needed for the pulse count. The earlier hidden-clock
examples remain mandatory correctness checks for a uniform suffix summary.

Run the focused theorem checks and reproduce the audit with:

```sh
python3 -m unittest -v test_return_period_sieve.py
python3 return_period_sieve_audit.py > results/return-period-signatures.json
```
