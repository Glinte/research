# Delays at rank two allow every suffix after the packed ramp

A relaxed packed path can contain a [single 01 profile](rank-transfer-seeds.md)
with exponentially large factor ratio. The relaxation affects just the
first gate, outside the portion witnessing the large ratio.

Use the ordinary left-to-right sweep A. At the gate between sites zero
and one allow one extra option on two inputs,

\[
                 (2,b)\longmapsto(2+b,0),\qquad b\in\{0,1\}.
\]

In [particle coordinates](rank-history.md) this delays the second
particle's forced right move by a tick. If b is one, the third particle
then moves left as required by its updated predecessor. All later
particles obey the ordinary rule. With b zero the next particle, if
present, starts at least at site two and the remaining sweep is
independent. The extra option preserves the Catalan inequalities.

**Embedding.** For any nonempty Catalan row V of width m and any T,
a path of width \(n=m+7\) from the packed root to its first return
contains T consecutive **ordinary** sweeps with suffix
\(V,AV,\ldots,A^T V\) and site six always empty. The path includes
the ordinary ramp through all singletons. The number of ticks outside
the prescribed T can be bounded by \(O(n4^n)\), independent of T.
The path may repeat other rows and choose different exits on revisits.

Take V from the [even-sector register family](frontier-native.md)
of width \(m=O(r)\), with head-singleton word having at least
\(2^{r-2}\) distinct length-B factors in one lap, \(B=\Theta(r)\).
Use a full lap for T. Site seven is positive throughout. Since the root
has no 01 there, a **single finite maximal interval** contains the
whole stretch. On these sweeps its inverse-time profile is the reversed
head-singleton word by the [split identity](rank-factor-transfer.md#the-exact-missing-information).
Thus its ratio is at least \(2^{r-2}/B\). The inverse equations at this
site hold even outside the stretch because all gates there are ordinary.
Longer stretches also work, with T arbitrarily large.

The exact timing of the left boundary therefore matters. The packed
ramp and return, all the other rank gates, and an arbitrarily long
ordinary history around the factors together permit exponential
complexity. This gives no example on the genuine packed orbit or bound
on that orbit's profile ratio. It also gives no small bound on the
complexity of the steering choices.

## Two permutations at a fixed width

Write \(F_w(v)\) for the tail at the first positive leading-one
return of \((1)\Vert v\) under \(A_{w+1}\), where \(|v|=w\).
The return takes \(1+v_0\) steps, since the first sweep pulls the
second pile into the first and later sweeps decrement the head.
This section return permutes the Catalan rows of width w.

**Transitivity.** Positive words in \(A_w,F_w\) connect every ordered
pair of rows at width w. On a finite set the generated monoid contains
the inverses as positive powers. In particular it contains
\(K_w=A_w^{-1}F_w\). The [singleton cancellation](split-return-product.md#2-exact-cancellation-identity)
gives
\[
                  K_w((1)\Vert z)=(1)\Vert A_{w-1}z .
\]
Indeed, two sweeps on \((1,1)\Vert z\) give first
\((2,0)\Vert A_{w-1}z\), then \((1)\Vert A_w((1)\Vert A_{w-1}z)\).
On the same section the first positive return of \(A_w\) acts by
\(F_{w-1}\). Hence every pair in the section connects by induction from
width one. Every ordinary cycle meets the section by the head decrement,
proving transitivity on the full set.

## Realizing the permutations

Set \(w=n-3\). Use the section \((2,0,1)\Vert v\). We can make
the following three transitions on v, with products acting right to left,
\[
                    F_w,\quad F_w A_w^3,\quad F_w A_w^5 .
\]

* For \(F_w\), keep applying the extra option at \((2,0)\).
  The remaining row \((1)\Vert v\) sweeps autonomously. Stop at
  its first positive leading-one return.
* For exponent three begin with three ordinary sweeps. The first
  three sites go through \(201,120,300,210\), with the suffix
  advancing by one ordinary sweep each time.
* For exponent five append the steps \(210\to300\to210\) using
  the extra option at \((2,1)\) and then an ordinary sweep.
  Again the suffix advances twice.

For the last two transitions write z for the current suffix after
reaching 210. The next two ordinary sweeps give
\[
  (2,1,0)\Vert z
    \longmapsto (1,1)\Vert A_{w+1}((1)\Vert z)
    \longmapsto (2,0)\Vert A_{w+1}^2((1)\Vert z).
\]
The leading-one return takes at least two steps. Complete any
remaining steps with the extra option at \((2,0)\), ending at
\((2,0,1)\Vert F_w z\).

The three permutations generate \(F_w,A_w^3,A_w^5\), hence also
\(A_w\). Transitivity supplies a directed path of fewer than
\(\operatorname{Cat}(w)\) transitions between any two section
rows by deleting loops. Each transition costs at most \(w+6\)
ticks. At all intermediate rows the fourth particle is at site two
or three, precluding a packed return.

## Inserting an ordinary orbit

Write \(O_j\) for j singletons. Take the packed ramp to \(O_n\).
The next ordinary sweep and one extra option at \((2,0)\) take
\((1,1)\Vert (1)\Vert O_w\)
to \((2,0,1)\Vert F_w O_w\). Steer from here to
\[
       S\Vert V,\qquad S=(2,0,1,2,2,0,0).
\]
A direct seventeen-step sweep returns S to itself, with last
site zero throughout. At each joining gate the swept prefix
therefore sends nothing across the boundary. Run ordinary sweeps
for the least multiple of seventeen at least T. The prefix returns
to S, so we are back in the steering section. None of these rows
can be packed because the suffix has positive mass.

Steer to \((2,0,1)\Vert O_w\). One extra option at \((2,0)\)
gives \((2,0)\Vert A_{w+1}((1)\Vert O_w)=A_n O_n\).
Resume the original packed lap to the root. The two steering paths,
at most sixteen padding sweeps and the original lap give the claimed
overhead, since the ordinary period is at most \(\operatorname{Cat}(n)\).

The [checks](rank_source_steering_tests.py) compare the cell and
particle rules, test the three permutations and directed reachability,
and verify the silent prefix and packed splice.

    python3 -m unittest rank_source_steering_tests
