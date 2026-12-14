# How many rows can share a strip of collision masks?

Take \(T+3\) consecutive full ordinary collision masks in inverse
order, at times \(-1,0,\ldots,T,T+1\). At **even packed width**
these readings alone suffice for the bounds below. For general
Catalan rows also record the set U of isolated singleton sites
at time T. Put
\[
                     R=n-\lceil T/2\rceil .
\]
Let N count distinct compatible width-n rows at time zero. By
invertibility one can count them at any other time of the window.

**Theorem.** From the given observations one can count p,
the number of positive [pile paths](rank-mask-transport.md)
surviving from time zero to time T. If \(p\le1\), then \(N\le1\).
Otherwise \(p\le R\) and
\[
 N\le \binom{p-1+\lfloor(R-p)/s\rfloor}{p-1}
  \le \begin{cases}
  2^{R-1} &s=1,\\
  F_R &s=2,
  \end{cases}                                                     \tag{1}
\]
where \(F_1=F_2=1\) are the Fibonacci numbers. Use \(s=1\)
for general inputs. Use \(s=2\) within one
[even sector](paired-layers.md) at time zero. Thus a mask word
occurs at most \(2\max(1,F_R)\) times on an even packed lap,
taking \(F_R=0\) for \(R\le0\), and the binomial bound applies
to each starting parity separately. The bound also holds when
the windows wrap around the lap.

Consequently any family of \(2^{\Omega(n)}\) packed phases
agreeing on these observations requires **linearly many**
simultaneously traversing paths and \(R-p=\Omega(n)\).
This follows from the binomial entropy bound. The general
Catalan estimate has the right order in the logarithm for every
diverging R, by the construction below. Its examples need not
belong to the packed lap.

## Which paths survive?

Let W be the [three-mask witness](rank-mask-transport.md#certifying-a-flux-from-the-masks-alone)
and S the support vector. In fact \(W=S-U\) at each interior
time. The witness marks every occupied site with a positive
neighbor and every pile of size at least two. An isolated unit
cannot have a right collision one tick later since it stays
alone on that side. Nor can it have had a right collision one
tick earlier. Such a stay would increase its pile unless the
left neighbor were positive, in which case that neighbor
would persist. These exclude the two other witness terms.

Start with \(S(T)=W(T)\lor U(T)\) and use
\[
    S_j(t)=W_j(t)\lor\big(\neg W_{j-1}(t)\land S_j(t+1)\big).
\]
Use exterior zeros. When W vanishes at j, a witnessed left
neighbor forces vacancy at j. Otherwise the left pile is at most
one, so a vacancy stays vacant and an isolated unit stays put.
In an even sector U always vanishes.

Label all positive sites at time zero. A label stays on a right
collision. Otherwise it moves one site right if the destination
becomes occupied, and dies if that site remains empty. A unit
left behind does not carry the label. This counts p in
\(O(n(T+1))\) operations on the readings. The labels preserve
strict order since moves enter previously vacant sites.

## The joint cost of survival and variation

Take any nonempty family sharing these supports. Let w be
the coordinatewise minimum of the initial rows and put
\(d=n-\sum_j w_j\). The coordinatewise minima follow the same
inverse updates through time T. Indeed for fixed support each
output is a constant or one input plus an offset. Thus w
has the common supports and all p surviving paths. A variable
initial pile must have a surviving label. Its difference in
any two rows follows the label at constant magnitude, and
death would require both values to equal one.

We claim that if \(p>0\), then
\[
                              p+d\le R.                          \tag{2}
\]
The rightmost surviving path in w stays at most \(n-d-p\)
times. Initially the mass through its site is at least p.
Each stay increases that mass by one and each move preserves
it, by [the path clock](rank-mask-transport.md#following-a-pile).

To bound moves, w can have deficient prefixes, so park its mass
as in the [permanent hole argument](rank-native-excess.md#proof).
Start \(u_0=0\), put \(u_{i+1}=(u_i+w_i-1)_+\) and
\(b_i=w_i+u_i-u_{i+1}\). Each b is zero or one and \(u_n=0\)
since w is bounded above by a Catalan row, whose every suffix
has mass at most its length. There are exactly \(n-d\) ones.

Every zero of b stays vacant. Indeed write
\(w_i=b_i+u_{i+1}-u_i\) and keep b fixed, updating
\(u'_i=u_i-F_i\) by the incoming inverse flux
\(F_i=w_{i-1}[w_i=0]-[w_{i-1}>0]\). Conservation preserves
the displayed representation and \(u_i\ge w_{i-1}-1\) gives
nonnegativity. At a zero of b initially \(u_i=u_{i+1}=w_i=0\).
Both incident fluxes then vanish so this persists.

Thus the rightmost path visits only ones of b. At least p ones
already lie at or to the left of its initial position. It makes
at most \(n-d-p\) moves. Adding the two bounds proves (2).

The choices above w are weak compositions of d among the p
survivors, with only multiples of s allowed. For the paired
case, the support and sector fix every pile parity. This gives
the first bound in (1). For the second, count the arrangements
of \(p-1\) unit parts and \(\lfloor(R-p)/s\rfloor\) parts of
size s. For \(s=1\) distinguish the two kinds. For \(s=2\)
append one unit part if necessary to reach length \(R-1\).
All tilings of that length by ones and twos number \(F_R\).

## Many simultaneous paths

For general Catalan rows put \(r=\lfloor(R-6)/5\rfloor\)
and suppose \(r\ge1\). Set \(b=n-2r\). Use the
[three-phase background](support-wave.md#4-a-single-extra-unit-and-the-complete-orbit)
of mass b, originally given on \(b+1\) sites, padding with
zeros to width n. Begin at phase zero at observation time
\(-1\). Add \(2r\) extra particles in any weak composition
among the \(2r\) positive sites
\[
                      3a+1,3a+2,\qquad 1\le a\le r.
\]
The initial rows are Catalan by the background prefix bounds.
In the interior from site 2 through \(b-3\) the background is
\((j+\text{phase})\bmod 3\). A path at a one stays and becomes
a two, and a path at a two moves right onto a one in the next
row. The last interior site can use the truncated positivity
bit at \(b-2\) on its right. Through \(T+2\) updates every
path remains in the interior since
\[
               3r+2+\lceil T/2\rceil+1\le b-3.
\]
The added amounts travel on these paths without changing any
support. This follows step by step by the same fixed-support
update. Thus even the full supports agree for \(T+3\) frames,
and the witness identity gives the same U at time T.
There are \(\binom{4r-1}{2r-1}=2^{\Omega(R)}\) rows.

The [tests](test_rank_mask_fibers.py) check the witness scan,
joint budget and bounds by exhaustive grouping, replay packed
laps with wraparound and check the simultaneous-path examples.

## Paired rows through one and a half times the width

For even n and \(3n/2-T\to+\infty\), there are also
\(2^{\Omega(3n/2-T)}\) rows **in one even sector** sharing
the entire support history. Use the following period-four
version of the [six-step transport](native-delay-line.md).
At inverse phase zero take the first row of the table, repeating
the middle block k times and padding by zeros after the last
pair. The unperturbed mass is \(6+8k\).

| Phase | Head | Repeated block | Last pair |
|---:|:---:|:---:|:---:|
| 0 | 33 | 0233 | 00 |
| 1 | 40 | 2330 | 20 |
| 2 | 13 | 3302 | 11 |
| 3 | 23 | 3023 | 10 |

Substituting the four rows in the [inverse rule](local-history.md#1-enough-local-information)
gives the table cyclically, including all block boundaries.
At phase zero each positive site of a block has a path to the
next positive site in spatial order four ticks later, provided
that next site is still in the blocks. In fact, numbering
coordinates within a block from zero, the paths starting at
1 and 2 move on the third and second updates respectively.
The one starting at 3 moves on the first and fourth updates.
All other steps are stays.

Choose integers \(1\le r<k\), \(d\ge1\), with
\[
              n=6+8k+2d,\qquad T+2\le12(k-r).
\]
At time \(-1\) start in phase zero. Distribute d pairs of
additional units arbitrarily among the \(3r\) positive sites of
the first r blocks. All the rows are Catalan since their initial
head covers every temporary deficit within a block and all final
zeros come after the full mass. Their pair parities agree.
The varying amounts stay on surviving paths for the full
\(T+2\) updates, since there are \(3(k-r)\) further positive
sites. Thus \(\binom{3r+d-1}{d}\) distinct rows have the same
supports, as in the general construction.

For the stated asymptotic take
\[
 r=\left\lfloor(3n/2-T-24)/24\right\rfloor,\qquad
 k=\left\lfloor(n-6)/8\right\rfloor-r .
\]
Then \(4r\le d\le4r+3\) and
\(12(k-r)\ge 3n/2-21-24r\ge T+3\). This gives the claim
even with a common even-sector phase. Membership in the
packed orbit would be an additional restriction.
