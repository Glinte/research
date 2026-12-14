# Intersections of through paths in the two time directions

Consider the inverse packed trajectory of width n, extended
periodically to **integer** times. Fix internal cuts
\(1\le l<r<n\) and put \(w=r-l\). Use \(S_j=[x_j>0]\),
\(M_i=S_{i-1}S_i\) and
\(F_i=x_{i-1}(1-S_i)-S_{i-1}\). At a zero of \(M_i\), let
\(\gamma_i\) count the consecutive hits immediately preceding
that zero. Set \(\gamma_i=0\) on hits.

Choose any finite sets of the following two kinds of crossings.

* Each \(P\in\mathcal P\) is one [pile path](rank-mask-transport.md#following-a-pile)
  making positive transfers through **every** cut from l to r,
  at ticks \(T_l<\cdots<T_r\). Write \(f_i=F_i(T_i)\).
* Each \(D\in\mathcal D\) is a diagonal with integer label H
  such that \(g_i=\gamma_i(H-i)>0\) for **every** cut in the
  same interval. This is a through path in the other time
  direction by [zero matching](rank-mask-diagonals.md#the-path-in-the-other-time-direction).

Use distinct occurrences on the integer extension, so copies a
lap apart are allowed as separate crossings. Join P and D if
\(T_i=H-i\) at some cut i. Write
\[
  d_{\mathcal P}=\sum_{P\in\mathcal P}(w+1-\deg P),\qquad
  d_{\mathcal D}=\sum_{D\in\mathcal D}(w+1-\deg D).
\]

**Endpoint rule.** Given the through sets, their graph is
determined by the two ends alone. The adjacency test is
\[
                     T_l+l\le H\le T_r+r.                       \tag{1}
\]
Each degree is at most \(w+1\). Call a vertex saturated at
equality. At a saturated P the ordered neighboring labels
give **all** \(T_i+i\), in order of increasing i. Moreover, if
the neighbors at its interior cuts are saturated too, then
\[
                        f_r=f_{r-1}=\cdots=f_{l+1}.              \tag{2}
\]
Where the radius-one [local record W](rank-mask-powers.md#a-local-record)
is defined at l, it gives the first change \(f_{l+1}-f_l\)
even when it suppresses the initial amount.

Without saturation there are still bounds
\[
 \begin{aligned}
 \sum_{P\in\mathcal P}(f_{l+1}-f_r)_+
   &\le d_{\mathcal P}+d_{\mathcal D},\\
 \#\{P\in\mathcal P:f_r>f_{l+1}\}
   &\le d_{\mathcal P}+d_{\mathcal D}.
 \end{aligned}                                                    \tag{3}
\]
The same statements about amounts hold with D and P exchanged
and g in place of f. No closure assumption on the chosen sets
is needed. Omitting crossings can increase the deficits.

## Order of the intersections

The sequence \(T_i+i\) is strictly increasing. Suppose
\(T_i+i<H<T_{i+1}+i+1\). If \(H=T_i+i+1\), site i is occupied
at \(H-i=T_i+1\) by the arriving pile. But \(g_i>0\) requires
that site to be empty. Indeed a hit on the previous tick
keeps the left pile occupied, so a zero now requires a vacant
right site. Otherwise
\[
                  T_i+1\le H-i-1<T_{i+1}.
\]
While P waits on i its right neighbor stays occupied at every
such tick, contradicting \(g_{i+1}>0\). This proves (1), with
exactly one meeting when the test succeeds.

On each cut only one path can make a given positive transfer.
Transfer order is the same at all the cuts. After a transfer,
the receiving pile occupies that site until its next discharge
inclusive, so a later path reaches it strictly after that
discharge. Thus along D in increasing cut order the neighbors
occur in **decreasing** order of \(T_l\). In particular degree
counts distinct meeting cuts on either side. At saturation
every cut is accounted for.

## What can change at an interior intersection

Suppose P meets D at \((i,t)\), with \(l<i<r\). Put
\(a=f_{i+1}-f_i\) and \(b=g_{i+1}-g_i\). Then
\[
 \begin{aligned}
 a=-1 &\iff F_{i+1}(t-1)=0\iff b=-1,\\
 a>0  &\implies F_{i-1}(t+1)=0.
 \end{aligned}                                                    \tag{4}
\]
Indeed a is minus one plus the number of stays at i with
vacant left neighbor. The left neighbor is empty at \(t+1\)
by \(g_{i-1}>0\). Hence loss occurs exactly on an immediate
discharge at \(t+1\). Site \(i+1\) was empty at \(t-1\)
by \(g_{i+1}>0\), and site i was empty at t. Thus site \(i+1\)
is occupied at \(t+1\) precisely when \(F_{i+1}(t-1)>0\).
Also, if \(F_{i-1}(t+1)>0\), the vacant left neighbor fills
at \(t+2\) and persists as long as i is occupied, precluding
a positive a.

For the implication from \(a=-1\) to \(b=-1\), site i had
size one at \(t-1\), since it discharged zero. Put \(q=g_i\).
Throughout \([t-q,t-1]\) the left neighbor was occupied.
On every tick of that interval before \(t-1\), site i had
to stay, since a discharge would have emptied it. Its size
was therefore one throughout, and \(M_{i+1}\) hit on those
\(q-1\) ticks. It could not hit at \(t-q-1\). Such a hit
would have a vacant left neighbor of i by \(M_i=0\), raising
the size at i to at least two at \(t-q\). Hence \(g_{i+1}=q-1\).

To reverse the implication, match each zero at \((i,t)\) to
\((i,-t-n+\sum_{j<i}x_j(t))\). This is an involution on the
integer extension, since it sends zero index q to \(-q\) with
index zero fixed at the packed root. The
[path identity](rank-mask-diagonals.md#the-path-in-the-other-time-direction)
exchanges the two through families and preserves the meeting
cut, swapping f and g. Thus the same implication gives the
converse. It also gives the claimed symmetry of the bounds.

## Charging the missing meetings

Consider the step from i to \(i+1\) on P, for \(l<i<r\).
If no chosen diagonal meets P at i, charge a change to the
missing meeting at that cut of P. Otherwise (4) charges a
loss to a missing meeting on D at \(i+1\), and a gain to a
missing meeting on D at \(i-1\). In either case the indicated
transfer on D is zero, excluding every positive path there.
This proves (2). The first cut was omitted because the proof
uses the previous cut of D.

For each sign separately these charges are injective. A missing
cut on D fixes the adjacent cut of the charge, where at most
one path meets D. Thus both the total number of loss steps
and the total number of gain steps at interior cuts are at
most \(d_{\mathcal P}+d_{\mathcal D}\). Every loss has size
one, while a gain may be larger. This proves (3).

## Examples and scope

At width 16 on cuts 9 through 11 take the five paths with
\(T_9+9\) equal to \(283,287,291,295,299\), and diagonals
\(H=291,295,299\). The middle path meets all three, and
each diagonal meets three paths. The middle path carries \((3,2,2)\),
showing why (2) starts at the second cut.

One still has to identify the through sets. At width 24 for
\(H=47\) the diagonal values on internal cuts in order are
\[
 5,4,3,2,3,2,1,0,0,0,3,2,2,1,0,0,5,4,3,2,3,2,1.
\]
The positive radius-three segments about 4 and 20 agree, yet
they belong to different paths in the other direction. Thus
matching the label and these local diagonal segments alone
cannot certify a through path. The
[checks](test_rank_mask_incidence.py) verify both examples
and compare (1)–(4) with direct path tracing.
