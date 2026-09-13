# Round 55: permanent-front positivity

The target is mu_m > 0 for every m >= 436 in the canonical carrier
sequence F^m(1,1,...). Round 54 proves cap cancellation but leaves this
target open.

This effort retains the actual periodic carrier along with the cap.
The first proof target is an obstruction to absorbing an autonomous
Catalan factor into that carrier. The recovered 46-cell factor provides
a concrete test case. A useful certificate must prove initialization,
closure under the true width extension, and exclusion of a purely
periodic stream. It must either handle subsequent period doubling or
prove that doubling cannot occur.

Long persistence and protection of a prefix of the infinite stream are
not sufficient: neither alone proves that the prefix stays inside the
minimal transient. Arbitrarily replacing the bulk at each step, as in
Round 54's erosion construction, is also outside the canonical dynamics.

## Results

[The contact-episode proof](contact_episodes.md) gives an all-width
obstruction to permanently fixing a strict interior contact. Every
canonical carrier contact episode follows a finite Catalan orbit from a
terminal-one state until its next terminal-one event. It therefore ends
within one finite orbit period. A fixed cap contact k could still persist
at every width, but only if the cap returns to size k infinitely often.
The endpoint qualification is essential.

The same note proves an exact extinction test. If a is the carry entering
the actual periodic driver C and M_C its one-lap map, then the transient
decreases precisely when M_C^2(a)=a. It can vanish only from mu=1. At that
point the cap is R_k with k<=rho, and the cycle's last positive symbol r,
followed by z zeros, must satisfy z>=1 and r-z=k. The two-lap condition
remains necessary in addition to this geometry.

A coherent noncanonical period-8 example has a positive transient for
105 consecutive steps and then becomes purely periodic again. The tail
is never replaced. Thus genuine bulk evolution and power-of-two periods
alone do not establish permanent-front positivity.

## Validation

The audit enumerates 2,055 Catalan states through size 8, including 757
states on zero-terminal cycles. None of the latter occurs as a canonical
contact prefix in 8,672 checks through width 5,000. It checks 4,035
contact-episode endings. These finite checks support the written proof;
they are not the basis of its all-width quantifier.

Starting from the saved width-250,000 carrier, the exact finite-prefix
calculation predicts that the carrier contact at 56 first disappears
at width 366,776. The checker traverses 116,776 sweeps of a 56-cell state,
without reconstructing the future long cap or assuming a bulk period.

Reproduce the committed data with:

```
python3 contact_obstruction.py > results/round55-contacts.json
.venv/bin/python -m pytest -q test_contact_obstruction.py test_transposed_caps.py test_cap_boundary.py -W error
```

The focused suite passes 70 tests, including the previous cap theorems,
independent gate checks of the contact rules, all small admissible lasso
transitions, and extinction geometry for all primitive rooted mean-one
cycles through size 8.

## Remaining positive theorem

Permanent-front positivity is still open. The present obligation is a
canonical invariant excluding the explicit extinction configurations,
or a certificate that transfers protection among contacts as they change.
A proof keeping one contact permanently deep in the cap is ruled out.
No subexponential pulse-counting consequence has been obtained.

A precise sufficient next target is the three-cell barrier: whenever a
canonical lasso at width m>=436 has mu=3, prove M_C^2(a)!=a. Since the
preperiod can decrease only by one, this condition and mu_436=3 prove
mu_m>=3 by induction. Both boundary states observed through width 5,000
satisfy the stronger condition that a lies outside the two possible
periodic carries. Classifying all future such states remains open; two
examples do not justify the universal condition.
