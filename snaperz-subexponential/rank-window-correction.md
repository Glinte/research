# Absorbing the shift of the last amount

The [two-clock argument](rank-window-delays.md) permits a
correction e to the physical delay d. We can eliminate the
correction at a cost that only concerns **one repeated
schedule at a time**. The quantity to measure there uses
the wait on multiple discharges only. It can ignore the
wait entirely on every sole discharge.

## Statement

Take the visible list and notation of the
[delay theorem](rank-window-delays.md#test-on-a-single-stretch).
In particular S and R are the two duration schedules, P
the mass strictly before the receiving site just before
birth, and V the two right support bits, discharge count,
multiple flag I and list of interior collision lengths.
Define
\[
             Q=(S,R,P,V),\qquad W=(V,aI).
\]
Here a is the initial wait, and \(aI=D+C\) with
\(C=q_s I\) and D the sum through the penultimate discharge.
Write \(N_L^0\) for the delay test with **every correction
equal to zero**, using minimum one as before. All its
exchanges are physically legal.

Fix integers \(L,K\ge1\). Choose one site, one primitive
word B of length \(p>L\) on the Q alphabet, and one length
\(\ell\ge Kp\). Count different length-\(\ell\) words of W
having an occurrence within a larger interval, allowing
equality, where

* Q reads a repetition of B starting in any phase, possibly
  with a partial final copy,
* the interval is difficult in at least one of the
  [two window tests](rank-product-windows.md#the-bound)
  at L.

Divide by \(\ell\), and maximize over the choices including
B, with minimum one. Write \(\Phi_{L,K}\) for the result.
In particular the different B words are **not summed**.

**Theorem.** For the ratio \(R_L\) of difficult pairs and
single-edge prediction score F we have
\[
             R_L\le \operatorname{poly}(n,F)
                        (K^2+\Phi_{L,K})\,N_L^0 .           \tag{1}
\]
The bound holds for every K. It implies a deterministic
counting bound polynomial in \(n,F,L,K,\Phi_{L,K},N_L^0\)
using the same [counter](rank_window_visible.py). No
period or delay family is an input.

For instance if F and \(N_L^0\) are subexponential and
\(R_L\ge2^{cn}\) on a subsequence, we may take
\(K=\lceil 2^{cn/4}\rceil\). Then even restricted to a
single periodic Q the W ratio is exponential on factors
spanning **exponentially many copies** of that period.
The growth of these parameters on packed laps is open.

## A phase lemma with an arbitrary sum

Here is the algebraic step. Let D and C be two integer
templates on \([-2hk,2hk)\), each with at most \(g j\)
different factors of length j for every j. Take
\(g\ge2,\ h\ge1000g\). Suppose a collection of shifts
\((e_i,z_i)\) includes \((0,0)\), has both coordinates
of absolute value at most \(2k\), and satisfies
\[
             D(t)+C(t+e_i)=(D+C)(t+z_i)
                               \quad(-hk\le t<hk).         \tag{2}
\]
There is **no factor bound on the sum** in this lemma.

We can partition the collection into
\(\operatorname{poly}(g)\) classes. In each class choose
one of two rules, \(w_i=0\) or \(w_i=z_i\), for the
whole class. For any two members i and j, on the core
of radius \(hk/2\),
\[
 \begin{split}
        D(t+w_i-w_j)&=D(t),\\
        C(t+w_i-w_j+e_j)&=C(t+e_i).                       \tag{3}
 \end{split}
\]

**Proof.** With at most two distinct shifts take singletons.
If e is constant take \(w_i=0\). If z is constant then
\(C(t+e_i)\) is fixed, again giving \(w_i=0\). If
\(e_i=z_i\) use \(w_i=z_i\).

In the remaining case use the
[annihilator argument](additive-history.md#all-remaining-templates-are-locally-periodic)
on (2). For clarity, write \(E\) for forward translation.
Subtract the zero shift to obtain
\((E^{e_i}-1)C=(E^{z_i}-1)(D+C)\). Two shifts give a
nonzero common annihilator
\[
          (E^{e_i}-1)(E^{z_j}-1)-(E^{e_j}-1)(E^{z_i}-1)
\]
for C and \(D+C\), hence also D. The exceptional lines
giving an identically zero determinant for every pair
are exactly the cases treated above, as seen by expanding
at \(E=\exp(u)\) to orders two and three.

After translating the powers this is a recurrence of
order at most \(8k\) with nonzero extreme coefficients.
It holds wherever its arguments fit on the core of
radius \((h-10)k\), by the shift bounds. Extend the
templates bilaterally by this recurrence. A recurrence
of order zero gives identically zero on the core and
(3) directly. Otherwise (2) holds on the extensions since
its residual obeys the recurrence and vanishes on a full
initial block. For either D or C, any recurrence of order
\(1\le r\le8k\) on the extension implies a period at
most \(gr\). Two r-words among the first \(gr+1\)
starts in the core agree and equality propagates in both
directions. In particular both sequences are periodic.

Use the [Fourier phase proof](additive-history.md#bounding-the-number-of-phase-choices)
on these periodic sequences, with D first and C second.
At a frequency carried by all three of D, C and their sum,
there are at most two pairs of phases for \(e_i,z_i\).
This follows by intersecting the two circles in the
frequency equation. The distinct binary splits from such
frequencies have only \(O(g^2)\) simultaneous classes.
This step of the cited proof uses the repetition estimate
only for the **second** sequence C. Explicitly, with b
distinct splits one can select b distinct primes, one
distinguishing each split in the e shifts divided by their
gcd. Splitting frequencies of each type have joint period
at most \(P_C/2^{b-1}\), where \(P_C\) is the primitive
period of C. Nonsplitting frequencies with C phase fixed
under e have joint period at most \(P_C/2^b\). For the
remaining frequencies of C its phase is fixed under
\(e-z\), giving the same estimate using those shifts.
Taking the product of the associated period recurrences
and the shorter order when the original recurrence helps
gives \(2^b\le 2g(b+1)\).

In one simultaneous class let \(\alpha,\beta,\rho\) be
the least common multiples of the orders of the following
frequency sets, with empty lcm one.

* \(\alpha\) uses frequencies of D present in the sum.
* \(\beta\) uses frequencies of C present in the sum.
* \(\rho\) uses frequencies of D and C canceling in the sum.

For any difference of two members write
\(\Delta z=z_i-z_j,\ \Delta e=e_i-e_j\). The frequency
equation gives
\[
          \alpha\mid\Delta z,\qquad
          \beta\mid(\Delta z-\Delta e),\qquad
          \rho\mid\Delta e .
\]
The period of C is \(\operatorname{lcm}(\beta,\rho)\).
It has a recurrence of order at most \(\beta+\rho\),
so this period is at most \(g(\beta+\rho)\), using
the original recurrence if shorter.

If \(\beta\ge\rho\), the \(z-e\) values have at most
\(\rho/\gcd(\beta,\rho)\le2g\) residues modulo \(\rho\).
Refine by them and use \(w_i=z_i\). Then
\(\Delta z\) is a period of D, and
\(\Delta z-\Delta e\) of C, counting zero as trivial.
When \(\beta<\rho\), we can refine by e modulo
\(\beta\), giving \(\Delta e\) a period of C and
\(w_i=0\). There are at most
\(\beta/\gcd(\beta,\rho)\le2g\) choices.
This proves (3).

## Keep all occurrences until the last selection

Take one difficult occurrence of each distinct dyadic
length-k target \((X,Y)\), at a fixed site and test, as
in the [four-template proof](rank-window-delays.md#template-count).
Use \(g\ge2\) bounding the four grammar sizes,
\(h=1000(n+g)\), and margins \(20hk\) instead of hk.
This loses at most \(40hk\) starts at the ends. Group by
the same rules and bins, and write \(x_i,y_i,x'_i,y'_i\)
for translations in one group, all of absolute value
below k. Write
\[
           d_i=y_i-x_i,\quad d'_i=y'_i-x'_i,\quad
           r_i=x'_i-x_i,\quad s_i=y'_i-y_i .
\]

Run the [selection](rank-window-delays.md#discarding-repeated-phases)
on d and \(d'\) as a preliminary test only. If at most
\(2g\) survive, the group costs \(O(gk)\) target words.
Otherwise **go back to the entire group**. We use the
preliminary selections only to justify the following
period bounds. There will be one final charge per
target, avoiding a second factor of k.

On the reference core of radius \(16hk\), S and R have
least periods \(q_S,q_R\le2k\). The nonzero differences
in each of the four lists \(d,d',r,s\), in absolute
value, are periods of S, R, U, V respectively, for the
whole group. Use [the locking estimate](rank-window-delays.md#locking-the-two-schedules-together)
on this larger core. In particular if V has any period
at most \(2k\) there, and v is its least period, then
\[
        q_S/\gcd(v,q_S)\le2g,\qquad
        q_R/\gcd(v,q_R)\le2g.                               \tag{4}
\]
Indeed the proof uses the \(2g+1\) or more preliminary
selections with distinct d and \(d'\) residues modulo v,
and the small joint readings of V with each schedule.
The same applies to U when it has such a period.
This justifies refining **all** occurrences by r and s
modulo both schedule periods, at polynomial cost. A
varying list gives the needed short period and a constant
list needs no refinement. Differences of d and of s now
preserve both schedules. Use one such class below.

## A common periodic word

Center each occurrence at its second reading. At t in
these coordinates its offset from its own target is
\(t-y_i\). Write \(C_0(t)=C(t+s_o)\) in reference
coordinates for one fixed o, and set \(e_i=s_i-s_o\).
On the core of radius \(12hk\), the actual readings are
\[
 \begin{array}{c|c}
  \text{fields}&\text{value}\\ \hline
  S,R & S(t),\ R(t+s_o)\\
  U & U(t-d_i)\\
  V,D & V(t),\ D(t)\\
  C & C_0(t+e_i).
 \end{array}                                                 \tag{5}
\]
For R this uses that differences of s preserve R.
Since consecutive changes of P are \(m-m^*\), fixing
the actual P at zero at cost \(n+1\) fixes it throughout.
Thus the Q word is identical on all these intervals.
Each interval is difficult since it includes its own
difficult target.

If there are at most \(2K+1\) distinct e values, refine
by them and set \(w_i=0\) for the final selection below.
Otherwise Q has a period at most \(k/K\) on this core.
Indeed the e values span less than \(2k\). Their
closest positive difference is a period of S, R and V,
and so are all their positive differences. They preserve
P too, by the [bounded drift argument](rank-window-delays.md#realizing-the-shifts-on-one-stretch)
on the slightly larger available core. Let p be the
least period of Q here. It divides every difference
of e by the primitive rotation argument. We have
\[
                p=\operatorname{lcm}(v,q_S,q_R)
                         \le 4g^2v.                         \tag{6}
\]
The short least periods persist in the smaller core,
which contains more than two full periods of each.
Their lcm divides p. The integral drift of P per lcm
must vanish because its drift over p vanishes. Thus
the lcm is already a period of Q. Use (4) for the bound.
Also \(p>L\),
since Y is determined by V and a period at most L
on the target would pass the arithmetic test.

## Covering the actual sums by shifted copies

On the last core we have
\[
                 W_i(t)=(V(t),D(t)+C_0(t+e_i)).
\]
Consider each \(W_i\)'s least period b on
\([-4hk,4hk)\). We partition the class into
\(O(g^4K^2+(h+n)\Phi_{L,K})\) subclasses.

**Periods below \(Kp\).** For \(b<Kp\), v divides b
and \(b/v\le4g^2K\) by (6). Group by b and the residue
of e modulo b, using at most \(4g^2K\) choices for each
since differences of e are divisible by v. Then
\[
                 C_0(t+e_i)-C_0(t+e_j)
\]
has period b, being the difference between the two sums.
The step \(e_i-e_j\) is a multiple of b. Thus that
difference is a fixed increment along the step. On the
core of radius \(2hk\), repeat it \(n+1\) times inside
the larger interval. Since C takes values from zero
through n, the increment vanishes. Use \(w_i=0\) in
this case too.

**Periods above k.** Associate to each such i all its
length-\(10hk\) W words starting at \(-5hk+u\) for
\(0\le u<k\). These k words are distinct. A repetition
would give a period below k on the core of radius \(4hk\).
All words occur inside the difficult intervals in (5),
with the same periodic Q, and \(10hk\ge Kp\).

Greedily take one i as representative and collect all
remaining entries whose word sets intersect its set.
Repeat until exhausted. Representative sets are disjoint,
so there are at most \(10h\Phi_{L,K}\) classes. For each
representative j and member i, the intersection gives
a translation \(z_i\) with \(|z_i|<k,\ z_j=0\) and
\[
             W_i(t)=W_j(t+z_i)
                           \qquad(-2hk\le t<2hk).           \tag{7}
\]

**Intermediate periods \(Kp\le b\le k\).** Split further
by dyadic bands \(m\le b<2m\), with \(O(n)\) choices
from the packed lap length bound. Use the same greedy
procedure in one band, taking the m words of length
\(4m\) starting at \(0,\ldots,m-1\). These are distinct
by primitivity, and again \(4m\ge Kp\). We get at most
\(4\Phi_{L,K}\) classes per band and the same (7). Indeed
the two aligned periodic extensions agree on \(4m\)
letters. Their difference, using integer names for letters,
satisfies the recurrence
\((E^{b_i}-1)(E^{b_j}-1)\) of order below \(4m\).
Thus the extensions agree everywhere.

For each class in (7) apply the phase lemma to D and
\(C_0(\cdot+e_j)\), with shifts \(e_i-e_j,z_i\).
The two individual factor bounds follow from the
reference grammars. After polynomial refinement the
chosen w values satisfy, for any two entries i and l,
\[
 \begin{split}
       D(t+w_i-w_l)&=D(t),\\
       C_0(t+w_i-w_l+e_l)&=C_0(t+e_i)
                  \qquad(-hk/2\le t<hk/2).                \tag{8}
 \end{split}
\]
This holds also in the earlier cases with \(w_i=0\).

Each w is zero or preserves V on the core of radius
\(hk\), by the first coordinate in (7). In particular
the nonzero w values are multiples of v. Refine them
by their residues modulo both schedule periods at cost
at most \((2g)^2\) by (4). Their differences now
preserve both schedules. This refinement is unnecessary
when all w are zero.

## Charge once and use real exchanges

Write
\[
           \bar y_i=y_i+w_i,\qquad
           \bar d_i=\bar y_i-x_i=d_i+w_i .
\]
The original target at i reads X at \(x_i\) and Y at
\(\bar y_i\) since Y is a projection of V. Split into
at most three bins of \(\bar d\) values of diameter
at most \(2k\), using \(|\bar d_i|<3k\).

Within one bin select an entry i and discard all j for
which \(\bar d_i-\bar d_j\) is zero or its absolute value
is a period of X or Y on the reference \([-5k,5k)\).
Repeat until exhausted. Each selection accounts for
\(O(k)\) targets. For a period of X specify just
\(\bar y_j\) and read X at \(\bar y_j-\bar d_i\) in
place of \(x_j\). For a period of Y specify just \(x_j\)
and read Y at \(x_j+\bar d_i\) in place of \(\bar y_j\).
All slices fit since \(|x_j|<k,\ |\bar y_j|<2k\) and
the replacement moves by at most \(2k\).

Take the retained entry l of least \(\bar d\) as actual
stretch with its target at zero. For entry i use delay
\[
                \delta=\bar d_i-\bar d_l
\]
and **no correction**. Each such delay preserves both
schedules and P on \([-8k,8k)\), by the d and w
differences and the bounded drift argument. Read entry i
at \(t+x_l-x_i\) relative to its own target. Its S and U
match the stretch at t by the first template. In the
coordinates of (5) we have
\[
 \begin{array}{c|c}
  \text{witness i}&t+x_l+d_i\\
  \text{stretch l at }t+\delta&t+x_l+d_i+w_i-w_l .
 \end{array}
\]
Consequently R, V, D and C match the shifted stretch
exactly by (5), (8) and the periods of R and V. Since
R is also preserved by \(\delta\), all the required fields
of the delay test occur together. The witness includes
its difficult target starting at \(x_i-x_l\), hence is
difficult on \([-k,2k)\). Finally X and Y in the stretch
on \([-6k,6k)\) each include their own reference
\([-5k,5k)\), using the original \(x_l,y_l\).
A forbidden operand period would have been excluded by
the last selection.

Thus at most \(N_L^0\) entries were selected per final
class. The \(O(k)\) charge, number of classes and
original boundary loss prove (1).
