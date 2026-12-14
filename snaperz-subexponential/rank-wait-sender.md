# Locating the positive waits on the sender's list

The [positive wait criterion](rank-wait-positive.md)
bounds the prediction score F by a polynomial in the width n,
the marked mask score M and the positive wait score \(U_+\).
We give a sufficient condition for bounding \(U_+\) using only
**repetitions of elapsed times** visible on adjacent masks.
It also bounds the number of different wait lengths outright.

## Two readings of an elapsed time

Use the inverse packed lap. At each nonhead site M marks
the first hit in a run of incoming collisions with two bits.
P means the initial wait a before the hit is positive. Q
means that the occupied episode is visible and lasts more
than one tick. At even widths [parity](rank-single-even.md#what-c-alone-gives)
supplies both marks.

Take a receiving site numbered at least two, numbering the
head zero. Site one has no positive waits. Use one position
per Q episode at its immediate left neighbor, the sender.
The gaps below are cyclic. Write

* D for the elapsed time between the ends of the previous
  and current sender Q episodes,
* K for the time from the previous Q end to the end of the
  episode immediately preceding the current Q, zero when
  those two ends coincide,
* Z for the number of ticks strictly between the previous Q
  end and the current Q birth.

In particular \(Z-K>0\) is the sender's actual empty stretch
before this birth. Here K includes **all** intervening
episodes, even silent ones.

The sender's M gives \((D,K)\), since the ends are the
ends of the hit runs. Independently, the receiver's M
gives one group of runs per sender Q by joining across
single zeros. From the [group rule](rank-flux-erasure.md#keep-the-visible-episodes-first)
the distance between consecutive group ends is D. If the
first run of the group has v as its P bit then the number
of zeros immediately before it is \(Z+2-v\).
All later runs in the group have P zero. Put Y equal to
v times the Q bit on this first run, and \(B=YZ\).
The receiver thus gives \((D,B)\), with \(Y=[B>0]\).

**Identity.** Write one integer per group
\[
            f(K,B)=B-[B>0]K .
\]
Deleting the zeros gives the list scored by \(U_+\) at
this receiver. Indeed when v is one the receiver was
born from the immediately preceding sender drop and waited
through exactly \(Z-K\) ticks until the sender's birth.
Its positive wait is retained exactly when Y is one.

Both readings therefore have grammars of size
\(g=\operatorname{poly}(n,M)\) by the
[factor bounds](local-history.md#4-bounding-the-number-of-phrases)
and [grammar scans](rank-multiple.md#three-readings).
Naming the stretches between Q marks uses at most one
new complete stretch per join. In particular there are at
most \(g^2\) distinct positive retained wait lengths at this
site, even when individual lengths are very large.

## A sufficient condition on repeating windows of D

Fix an integer \(L\ge0\). At each dyadic k take an occurrence
starting at i of k successive sender Q positions. Use
nonwrapping windows in one fixed rotation of the list.
A shift d is allowed if \(0<|d|<k\) and the D windows on
\([i-Lk,i+k+Lk)\) and its translate by d both fit and agree.
Call i difficult when

* some allowed shift changes the length-k K word, and
* some allowed shift changes the length-k B word.

The two shifts may coincide. Let \(B_L\) be the maximum
of one and the number of different length-k words of f
with a difficult occurrence divided by k, over these k
and sender sites.

**Theorem.** \(F\le\operatorname{poly}(n,M,L,B_L)\).
In particular, excluding all difficult occurrences with
subexponential L suffices to reduce the prediction question
to M alone. Neither this exclusion nor the general growth
of M is proved here.

**Proof.** Apply the [shift argument](rank-flux-erasure-split.md#what-is-left-if-the-wait-list-contains-only-a)
to the readings \((D,K)\) and \((D,B)\). In detail,
set aside the \(O((1+L)k)\) occurrences within \((1+L)k\)
of a boundary. In each grammar descend to the lowest
rule containing the k positions with this much margin.
Group by the two rules and the two bins of k consecutive
offsets containing the respective central starts. There
are \(O(g^2(1+L)^2)\) groups because the enlarged interval
crosses the join in each rule.

In each group take x and y to be the exact offsets within
the bins on the K and B readings respectively. If the same
x occurs with a different f word then the corresponding
change of y is an allowed shift changing B. The larger
margin ensures the translated interval fits, and D agrees
because x is unchanged. Likewise if the same y occurs
with a different f word there is an allowed shift changing
K. Consequently at every remaining easy occurrence either
x or y alone fixes f in this group. That costs at most
\(2k\) different words per group. Difficult occurrences
contribute at most \(k B_L\) further words in total.
Extending to the next dyadic length when possible and
counting the leftover suffix directly gives the same
order of bound at all lengths. Convert to grammars, delete
the zeros and use the positive wait criterion.

## Discarding impossible combinations

The theorem still holds after restricting both shifts as
follows. When testing a change in K, shift the sender data
alone against the unshifted receiver data. For a change
in B shift the receiver alone. In both tests require that
the new length-k word of f differs from the original and
apply these checks to the resulting combination throughout
the matching window, including the margins.

Write P and b for the sender's wait bit and hit length,
and \(\gamma\) for the length of the receiver's **last**
hit run in the group. These are available in the respective
readings. With \(m=D-Z\) require
\[
        Z>K,\qquad m\ge b,\qquad P=[m>b],
                   \qquad \gamma\ge b-1.
\]
When P is one and the next position is in the window,
also require
\[
             [\gamma\ge b]=v_{\rm next}[K_{\rm next}=0].
\]

Indeed m is the true sender duration. Its last \(b-1\)
ticks before the drop have a positive right neighbor.
For a positive initial wait, a sole discharge transfers
positively and \(\gamma=m-1\ge b\). With multiple
discharges the penultimate discharge resets the pile
to one. The final transfer is positive exactly when at
least one of the \(\gamma\) ticks precedes the b hits,
giving a gain since that reset. A positive final transfer
persists until the next sender episode, which must then
have Q one and v one. Conversely with no intervening
episode, a positive v requires that transfer.

Use the larger letters in the same grammar groups as
before. Two occurrences sharing x and differing in f
now certify a receiver shift **passing all the checks**.
The shifted combination throughout the matching window
is exactly the one at the other occurrence. The same
holds for a shared y and a sender shift. Thus the
\(2k\) charge per group still works with the restricted
test. The shifts need only pass separately.

## Counting shifts on one stretch

We can also replace \(B_L\) by a maximum over **single
occurrences**, using only shifts that work in both directions.
At one start i and dyadic length k, keep shifts
\(0\le d<k\) for which the following two combinations
agree in D and pass all the checks above on the window
\([i-Lk,i+k+Lk)\). Every shifted window must fit.

| Combination at position t | Sender data | Receiver data |
|---|---:|---:|
| First | t | \(t+d\) |
| Second | \(t-d\) | t |

Let \(U_d,V_d\) be the length-k words of f at i from the
first and second combinations respectively. Choose a set
of these d including zero with the \(U_d\) pairwise
distinct and the \(V_d\) pairwise distinct. Let \(N_L\)
maximize its size over all choices including site, start
and dyadic length, with minimum one.

**Local bound.** \(F\le\operatorname{poly}(n,M,L,N_L)\).
All shifts in a set refer to the same actual stretch of
the two masks. A new choice of stretch does not add to
the count.

**Proof.** To bound factors of dyadic length m, use
\(k=4m\). Make the same grammar groups as above at length
m with bins of width m, this time requiring \((L+2)k\)
extra positions on each side. The boundary and group
costs increase by at most constant factors. In a group
use x and y for the sender and receiver offsets. Choose
as reference a member minimizing \(y-x\).

Write u and v for the changes in x and y from this
reference to another member. Then \(|u|,|v|<m\) and
\(0\le d=v-u<2m\). Take i one m before the start of
the reference target. Both combinations in the table
pass because in the rule coordinates they are portions
of the **other member's** true readings. In detail the
first is read at displacement \(-u\) relative to the
other target and the second at \(-v\), when times are
measured from the reference target. The margins cover
both readings through the test window. The other
target of length m occurs at offset \(m+u\) in \(U_d\)
and \(m+v\) in \(V_d\).

Take any inclusion-maximal set of shifts in the test
containing zero. Each d from the group shares either
its U word or its V word with a selected shift. Otherwise
we could add d. Hence all targets are substrings of at
most \(2N_L\) words of length k. This costs \(O(mN_L)\)
different targets per group. Finish as in the first
bound.

## Checks

The [literal checker](rank-wait-sender.py) compares D on
the two masks and recovers the retained positive waits
using f. It counts **all difficult occurrences** summed
over sender sites and dyadic k, including repeated f words.
The tests pass through width 36. At width 35 the 517,268
groups give 291,571 positive retained waits, of which
129,530 use nonzero K.

| Width | L = 0 | L = 1 | L = 2 | L = 4 |
|---:|---:|---:|---:|---:|
| 30 | 1,291 | 30 | 8 | 0 |
| 31 | 5,790 | 0 | 0 | 0 |
| 32 | 1,046 | 48 | 16 | 0 |
| 33 | 2,380 | 28 | 8 | 0 |
| 34 | 936 | 28 | 8 | 0 |
| 35 | 10,757 | 28 | 8 | 0 |
| 36 | 2,884 | 52 | 16 | 0 |

No difficult occurrence remains at \(L=4\) in widths
2 through 36. The largest k with a difficult occurrence
at \(L=0\) in that range is 256.

After restricting the shifts, no difficult occurrence
remains at **\(L=1\)** in this range. At \(L=0\)
the only surviving widths are 23, 35 and 36, with
55, 4 and 8 occurrences respectively.
The checker first screens for both changes using exact
names of dyadic factors, then tries individual shifts
on the surviving windows.

For the local bound it counts all positive d passing
both checks with \(U_d\ne U_0\) and \(V_d\ne V_0\).
Adding one bounds \(N_L\). In widths 2 through 36
there is at most one such d per stretch at \(L=0\),
so the bound is exact. Only widths 23 and 36 reach
\(N_0=2\). At \(L=1\) every width tested has \(N_1=1\).

    python3 rank-wait-sender.py
