# Keeping only the minimum on long collision diagonals

Work in inverse time on the packed lap with zero-based sites.
Use \(M_l=S_{l-1}S_l\), where \(S_i=[x_i>0]\). Use exterior zero
masks, periodic time of period P and the packed root at time zero.
For an internal edge l, enumerate the **zero** ticks \(t_q\) of
\(M_l\) in order, starting at \(t_0=0\). The index q is cyclic
modulo the number of zeros per lap.

At any edge i let \(\gamma_i(t)\) count consecutive ones of \(M_i\)
immediately before t if \(M_i(t)=0\), and set it to zero otherwise.
For integer radius \(b\ge0\), define the single word
\[
           H_{l,b}(q)=\min_{-b\le j\le b}\gamma_{l+j}(t_q-j).
                                                                    \tag{1}
\]
It uses only ordinary masks. A positive letter requires simultaneous
ends of collision runs at **all** \(2b+1\) points of a descending
diagonal. A zero is retained at every other index. Write E for the
maximum cyclic k-factor count divided by k over positive k. Put
\[
  R_b(l)=E\big(H_{l,b}(q),H_{l,b}(-q)\big),\qquad
  D=\max_i E(M_i,M_{i+1}).
\]

**Theorem.** Assume
\[
                         \mathbb E_{i<j}\log E(M_i,M_j)=o(n)      \tag{2}
\]
over distinct internal edges. If \(D\ge 2^{\epsilon n}\) on a
subsequence, there is a constant \(c>0\) depending only on
\(\epsilon\) and an interval of at least cn cuts at each of these
widths such that, for **every fixed b**, all but \(o(n)\) cuts l
in it satisfy
\[
                              R_b(l)\ge 2^{cn}.                  \tag{3}
\]
The exceptions can depend on b. In particular (2) and
\[
                  \inf_{b\ge0}\limsup_n
                        n^{-1}\mathbb E_l\log R_b(l)=0          \tag{4}
\]
suffice for subexponential counting from n by the
[two-edge theorem](rank-local-pairs.md). The expectations over l
are over internal edges. The asymptotic estimates are open.
As in the [passage test](rank-mask-passages.md), (2) can equivalently
use ordinary XORs.

At b zero the second coordinate is exactly the current on noncollision
ticks. Increasing b removes the contributions of paths starting or
ending nearby and retains only a common minimum even on a long path.
The earlier passage test counts disjoint windows with many differing
currents. Such a count alone can be large on
[open strips with simple full current histories](rank-mask-open.md).
Here the new requirement is an exponential **factor score** of a
particular pair of filtered words.

## The path in the other time direction

Write \(P_l=\sum_{i<l}x_i\) and
\(F_l=x_{l-1}(1-S_l)-S_{l-1}\). At a zero of \(M_l\) the
[emission rule](rank-spread-edges.md#the-two-exterior-edges-of-a-strip)
gives
\[
              t_{-q}=-t_q-n+P_l(t_q)\pmod P,\qquad
              F_l(t_q)=\gamma_l(t_{-q}).                      \tag{5}
\]
Indeed the reflected clock starts at zero and consumes successive
zeros of \(M_l(-t)\), one per ordinary zero. The following ones
count the amount sent. After negating time these are preceding ones.

Follow a [positive pile path](rank-mask-transport.md#following-a-pile)
and record all its **positive transfers**, in order. A transfer across
edge i occurs with the pile at \(i-1\). On that path \(i-1+P_i(t)-t\)
is constant at the transfer times. Thus the matching zero ticks in
(5) decrease by **exactly one** on each successive edge, regardless
of the number of intervening stays. This proves that a string of
positive transfers appears as a straight diagonal with the same
amounts.

Conversely, an incoming positive transfer continues to a positive
transfer at the next edge exactly when the next diagonal entry is
positive. The receiving pile eventually discharges by the path clock.
At this discharge the same matching-time calculation holds even if
the amount sent is zero. In the other direction, a preceding
positive diagonal entry means that the reflected sender drops on
the current discharge. Indeed the sender is positive now and empty
one tick later at the preceding edge's discharge. The
[reflected discharge formula](idle-history.md#reflection-supplies-the-transfer-amounts)
says that this is precisely a fresh discharge in ordinary time,
the first of the sender's occupied episode. Hence the sender has
a preceding positive transfer on the same path. A new singleton
left at an old site by a discharge does not inherit that path.
At the head there is no preceding transfer. A pile reaching the
last site has size one by the Catalan suffix bound and cannot
move farther. Both conventions agree with the exterior zeros.

Consequently \(H_{l,b}(-q)\) is zero unless \(F_l(t_q)>0\) and
the corresponding path has b positive transfers on either side.
Otherwise it is the least amount on those \(2b+1\) transfers.

### What two equal support strips imply

Suppose two copies agree in supports on sites
\([l-b-1,l+b]\) with time margins \(2n+2\) about a zero tick.
In each copy use the actual zero index q at the tick. Then
\[
                         F_l(t_q)-H_{l,b}(-q)                   \tag{6}
\]
is the same in both copies. To see this, the transfer locations and
the starts and ends of paths in this band are given by the supports.
A positive transfer is a vacant site becoming occupied. On a
right collision the pile stays, and otherwise its old path ends or
moves. All the necessary decisions fit in the margins since paths
last at most \(2n-2\) ticks.

If the two central currents differ, both transfers are positive.
The difference persists unchanged on every stay and move, since
a stay adds the same amount in both copies and a move subtracts
one. It also persists backwards by the same formulas. Neither
path can start within the required transfers, since that would
give equal new singleton sizes. Neither can die there, since
that would require two equal singleton sizes. So the two minima
differ by precisely the difference of the central currents.
If the currents agree then either both minima vanish or the same
calculation gives equal lists on the common segment. This proves
(6), including radius zero.

The needed supports on any interval follow from
\(M_{l-b-3},\ldots,M_{l+b+1}\) with a one-tick margin at each
end and \(2b+2\) terminal bits by the
[backward support fill](rank-mask-fibers.md#which-paths-survive).
This step works in the actual inverse direction even when the
given words are in reverse order.

## A bound for two overlapping patterns

The following word estimate handles changes from ticks to zero
indices. Let X and Y be periodic words on the same integer clock,
with \(R=E(X,Y)\). Fix integers \(1\le a\le m/10\). Consider
samples w with two origins \(x_w,y_w\), \(|y_w-x_w|\le a\).
Suppose X about the first origin and Y about the second are each
fixed across the samples on respective intervals \(I_X,I_Y\).
Both intervals lie in \([-m,m]\) and contain \([-5a,5a]\).
Suppose also that each pair of samples w,z satisfies both tests.

* At some common offset from the first origins the two Y readings
  differ, and both positions relative to their second origins
  belong to \(I_Y\).
* At some common offset from the second origins the two X readings
  differ, and both positions relative to their first origins
  belong to \(I_X\).

Then the number of samples is
\[
                            O((m/a)R^2).                       \tag{7}
\]
The two fixed patterns can have short unrelated periods.

Use the [cyclic pair cover](rank-charge-pairs.md#a-small-cover-of-pair-factors)
at scale m to embed the readings on \([-3m,5m)\) about the first
origins into \(O(R)\) joint templates, with offsets of magnitude
at most \(2m\). Within each template let \(A_w,B_w\) denote the
embedded first and second origins. Group by bins of a consecutive
integers for **both** origins. Since their distance is at most a,
there are only \(O(m/a)\) bin pairs per template.

In a group with two or more samples, the \(A_w\) are distinct by
the first difference test and the \(B_w\) by the second. The
positive differences of the A positions are periods of the
fixed X pattern by overlap, and similarly for B and Y. Let p and
q be their respective least periods. Both are at most a, and the
A positions agree modulo p and the B positions modulo q.
Indeed two copies with spacing less than a agree on more than a
whole period, and all rotations of a primitive block are distinct.
The A positions must be **distinct modulo q**, since agreement there
would give equal Y readings in the first test by the congruence of
the B positions. Similarly the B positions are distinct modulo p.

Suppose \(p\ge q\), interchanging the fields if necessary.
On at least \(8a\) consecutive indices both periodic patterns
apply in one sample. The joint p-factors there determine both
starting residues, again by primitive rotations. Therefore
\[
                  Rp\ge\min(7a,\operatorname{lcm}(p,q)).
\]
The group size is bounded by both \(1+a/p\) and
\(q/\gcd(p,q)\) using just the A positions. Thus it is \(O(R)\).
This proves (7).

## A quantitative comparison at a chosen cut

Write \(N_i(t)=M_i(-t)\). Fix \(b+4\le l<i<r\le n\) with
\(l+b+1<i\), and put
\[
 \mathcal B=[l-b-3,l+b+1]\cup\{r\},\qquad
 C=\binom{n+r-l}{r-l},\qquad
 G=\prod_{j\in\mathcal B} E(M_i,M_j).
\]
Then with absolute constants
\[
       E(M_i,N_i)\le \operatorname{poly}(n)\,
                    2^{O(b+1)} C^2 G^4 R_b(l)^2.               \tag{8}
\]
The constant right mask at n can be used as written.

Apply the [offset estimate with margins](rank-offsets.md#requiring-agreement-around-the-patterns)
to \(M_i,N_i\). Cyclic and linear scores differ by at most one.
The two individual scores agree by reversal and are at most G.
Thus it suffices to bound the number of offsets by the right
side of (8) with \(G^2\) in place of \(G^4\).

Take a pair of fixed patterns on \([-m,m)\) whose central m-words
have least periods greater than \(m/8\), and one sample per distinct
offset. The ordinary and reflected origins u,v in each sample
satisfy \(|u-v|\le m/32\). We can assume \(m>10^6(n+1)^2\),
since smaller scales cost only polynomially many offsets.

### Fixing nearby data

At ordinary origins u the additional mask \(M_j\) on the same
interval costs at most \(O(E(M_i,M_j))\) possibilities.
Indeed shift each observed joint interval start back by
\(0,\ldots,\lfloor m/16\rfloor\) and take length \(3m\).
The resulting factors are distinct for different shifts because
the central m-word would otherwise have a forbidden period.
At equal shift different additional words still give different
joint factors. This proves the bound. The same applies at v to
\(N_j\) by reversal.

Fix these data for all \(j\in\mathcal B\) and both directions,
then the terminal support bits for (6) in both directions. The
total number of classes is at most \(2^{O(b+1)}G^2\).
Use the same interval for strip replay in both directions,
\([-3m/4,3m/4)\) about the respective origin, rounding endpoints
inwards. In the reflected copy use **increasing actual inverse
time** on the negated interval. Fix at the first tick in each
replay the row on \([l,r)\) and the mass before l. This makes
at most \((n+1)^2 C^2\) subclasses.

For any two surviving samples the \(F_l\) histories in ordinary
coordinates must differ in that replay. Otherwise the fixed
\(M_r\) and initial strip determine \(P_i\) throughout by
[forward replay](rank-spread-edges.md#the-two-exterior-edges-of-a-strip).
Then the rank identity
\[
              [P_i(-t)\ge h]=[P_i(t-n+h)\ge h]
                        \qquad(1\le h\le n)
\]
determines \(N_i\) on \([-2m/3,2m/3]\) relative to u, using
\(M_i=[P_i'=P_i+1]\). The two copies of the central reflected
word have different shifts within this common interval, at
distance at most \(m/16\), a contradiction. Exactly the same
argument on the negated interval forces a difference of actual
currents at equal offsets from the reflected origins as well.
Here the fixed \(N_r\) supplies the right boundary.

### Changing to zero indices

Take \(a=\lfloor m/(1000(n+1))\rfloor\). Partition by \(u-v\)
in bins of width at most \(a/4\), costing \(O(n)\) choices.
In one bin take a common shift e and write \(v'=v+e\) so
\(|v'-u|\le a/4\). Both the ordinary masks about u and the
reflected masks about \(v'\) are fixed on \([-.95m,.95m]\).

Use integer indices on the full periodic extension. Give the
ordinary zero \(t_q\) index q and the reflected zero \(-t_q\)
index \(-q\). In fact the reflected zero \(t_q+n-P_l(t_q)\)
has index exactly q. The increasing list of such zeros contains
every reflected zero once by the emission rule, and starts at
zero for q zero. The same rule, or (5), bounds the gap between
consecutive zeros in either list by \(n+1\).

Use \(X(q)=H_{l,b}(q)\) and \(Y(q)=H_{l,b}(-q)\). In each
sample take as origins

* x, the index of the first ordinary zero at or after u,
* y, the index of the first reflected zero at or after \(v'\).

Then \(|x-y|\le a/4+2n+2\le a\), by matching the first
ordinary zero to its reflected zero and counting at most one
zero per tick. The X readings on the ordinary zeros within
\(.9m\) of u are fixed by (1), including their index interval
relative to x. The Y readings on reflected zeros within
\(.9m\) of \(v'\) are fixed in the same way, using the reflected
masks read backwards. Here \(n+b+1\) ticks of margin suffice
for (1). Both index intervals are in \([-m,m]\) and contain
\([-5a,5a]\) by the gap bound.

The ordinary current mismatch found above must occur at zeros,
since on hits both currents are \(-1\). These zeros have equal
index offsets from x in the two samples. By (6), the Y readings
there differ. The corresponding reflected zeros lie within
\(.9m\) of \(v'\), since the relative time changes by at most
\(n+a/4\). For the mismatch in the reflected replay, the
reflected zeros have equal index offsets from y. Applying (6)
at their **negated** times gives different X readings there.
The matching ordinary zeros lie within \(.9m\) of u since the
original replay is centered on v and \(|u-v|\le m/32\).

Thus (7) applies, giving \(O(nR_b(l)^2)\) samples per bin per
subclass. This proves (8).

## From one cut to an interval

Assume (2) and \(D\ge2^{\epsilon n}\) along the indicated
subsequence. There is a fixed \(\rho>0\) such that at least
\(\rho n\) internal cuts i have \(E(M_i,N_i)\ge2^{\rho n}\).
Indeed the [neighborhood bound](rank-mask-bidirectional.md#four-edges-in-two-directions)
applies directly to the target \((M_h,M_{h+1})\). The replay
gives both \(P_h,P_{h+1}\) and their increments give these
masks with one extra tick of margin. This includes the two
exterior cases. In the distance choice there, try
\(\delta n\le m<2\delta n\) and threshold \(Q=2^{\eta n}\).
For fixed small \(\delta,\eta>0\) the binomial and polynomial
costs have log below \(\epsilon n\) for large n. Each ordinary
exceptional pair is counted for at most three m, so some m has
\(o(n)\) ordinary exceptions by (2). Thus at least \(m/5\)
reflection exceptions are necessary.

By (2) we can choose such an i with \(i>\rho n/2\) and
\(\log E(M_i,M_j)=o(n)\) uniformly outside a set of \(o(n)\)
partners j. Indeed one can take a threshold tending to zero
for the normalized logs slowly enough that the fraction of bad
pairs still tends to zero, then discard the vertices with more
than the square root of that fraction of bad partners.

Choose a fixed small \(\lambda>0\) with \(\lambda<\rho/4\).
Take \(i<r\le i+\lambda n\) among the good partners or use
the exterior n if in range. In the latter case the score is
bounded by that of any good partner pair. Consider all
\[
                     i-\lambda n\le l\le i-\lambda n/2 .
\]
Choose \(\lambda\) small enough that \(2\log_2 C\le\rho n/4\)
by the binomial bound. For each fixed b, all but \(o(n)\)
of these l use only good partners in the left band of
\(\mathcal B\). Then \(G^4=2^{o(n)}\) there. By (8) we have
\(\log_2 R_b(l)\ge\rho n/4\) for large n, proving (3).
The interval and exponent are independent of b, so each fixed
b gives the same positive lower bound on the limsup in (4).

## Checks

The [diagonal tests](test_rank_mask_diagonals.py) compare
[mask readings](rank_mask_diagonals.py) with direct path
tracing through width 19. They also check the
[width 49 example](rank-mask-centered.md) on edge 36. The
ordinary supports agree on sites 34 through 37 for 197 ticks.
The two radius-one minima in the other direction are 2 and 1,
respectively, recovering the full difference of the currents.

## Measurements at a prescribed pair of cuts

The [scanner](rank_mask_diagonals.cpp) enumerates a packed lap
and measures exact cyclic scores using the
[suffix array](local_history_measure.h) on two copies of each
word. Every cyclic factor of length at most one period occurs
in these copies. Longer words have score at most one.
The [cross-check](test_rank_mask_diagonal_scores.py) compares
all outputs with explicit cyclic factors and path tracing at
three choices of l through width 15.

Take \(l=\lfloor2n/3\rfloor,\ i=l-\lfloor n/8\rfloor\) and
\(w=\lfloor n/4\rfloor\). Write \(Z=Z_l^{5,w}\) for the
[ending word](rank-mask-endings.md), and J for its number of
nonzero letters. Scores below are rounded to one decimal place.

| n | P | \(E(M_i)\) | \(E(M_l,M_i)\) | \(R_0(l)\) | \(R_5(l)\) | J | \(E(Z)\) | \(E(Z,M_i)\) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 27 | 5634 | 5.7 | 33.8 | 31.8 | 7.3 | 2 | 2.0 | 7.6 |
| 31 | 115318 | 703.5 | 834.0 | 941.1 | 29.6 | 23 | 9.6 | 711.7 |
| 37 | 386156 | 2942.9 | 7565.8 | 5660.4 | 646.6 | 1542 | 378.3 | 3489.8 |
| 42 | 185444 | 1423.2 | 3557.1 | 1966.1 | 328.9 | 803 | 192.5 | 1763.6 |
| 45 | 729889 | 10262.6 | 18593.5 | 8329.6 | 523.7 | 1346 | 303.1 | 10657.0 |
| 50 | 439822 | 3340.4 | 5990.2 | 2205.8 | 170.6 | 544 | 104.7 | 3528.8 |

Here the filtered diagonal score is smaller than the radius-zero
score in all six samples. At width 45 the joint endpoint score
is still above ten thousand, but the single comparison mask
already accounts for a lower bound of 10262.6 after rounding.
These are selected pairs at finite widths. Neither monotonicity
in b nor an estimate on the required spatial averages follows.

~~~sh
g++ -std=c++17 -O3 rank_mask_diagonals.cpp -o /tmp/diagonals
for n in 27 31 37 42 45 50; do
    /tmp/diagonals "$n" "$((2*n/3))" "$((2*n/3-n/8))" "$((n/4))" 5
done
~~~

The first row gives the period and zero count, then the
numerator and maximizing length for the scores of \(M_i\),
\((M_l,M_i)\) and \((M_l,N_l)\). Subsequent rows give radius,
number of eligible transfers and number of nonzero codes, then
the numerator and length for \(R_b(l)\), the ending word alone
and that word paired with \(M_i\).
