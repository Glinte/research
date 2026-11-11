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

The [implementation](return_period_sieve.py) retains both possible periods
when only the physical pulse count is known. In T=(1+epsilon)*p-n+1, the
epsilon=1 alternative is allowed only when p is even. It never selects a
midpoint bit to make the rejection work. The optional arithmetic-family
sieve pays explicitly for every small Catalan table it constructs.

Run the focused theorem checks with:

```sh
python3 -m unittest -v test_return_period_sieve.py
```
