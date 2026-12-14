# Counting even laps from two lists per walk

Use the [rounded walks](paired-history.md#the-binary-walks) at
even width n. Each step of a walk H goes up or down by one.
At each local maximum take the a rising steps leading to it
and the b falling steps leading away. These start and end at
consecutive local minima. Read the peaks of each walk separately,
starting with the first peak at or after time zero. Use cyclic
neighbors at the ends.

On mark j, give the peak at t a label c as follows.

| c | Condition at the peak |
|---:|:---|
| 0 | No next mark at the same rounded position |
| 1 | Next mark at the same position, preceding mark absent or more than two below |
| 2 | Next mark at the same position, preceding mark two below |

The preceding mark cannot be at the peak position. In a shared
bond only the left mark has come up. The preceding mark two
below forces contact on the right, since otherwise the walk
continues straight.

**Theorem.** Measure two separate words, with one letter per peak.

1. The tagged climbs $(a,c)$.
2. Either the elapsed times $a+b$ between valleys or their
   differences in height $a-b$. Choose independently at each j.

Let D maximize one and the number of distinct length-k substrings
divided by k over these words and positive k, without wrapping.
From n alone the [peak counter](rank-peak-bits.md) with radius
zero takes deterministic $\operatorname{poly}(n,D)$ bit work for
the period, midpoint bit and physical pulse count. It needs no
choice or lists as input. If computing just the factor bound W
on individual even ranks, one can replace c by the single bit
$[c>0]$. If bounding just the rounded walks one can omit c.

## Synchronizing the slopes

Every rounded mark has $H_j(t)=H_j(-t)$. Indeed each scheduled
update is an involution, and the row immediately before row
zero fixes the packed marks. Here row zero has left endpoints
of parity $m-1$ where $n=2m$. In site coordinates this gives
$s_j(t)=s_j(-1-t)$. The larger of the two consecutive sites
$s_j(t-1),s_j(t)$ rounds up to $H_j(t)$ at parity $m-1+t$,
giving the assertion. Thus c is invariant under reflection.
Time zero is a peak or a valley, as steps have unit size.

A small grammar for the climbs gives one for $(b,c)$ by reversing
the list. If time zero is a peak move the last reversed letter
to the front. By the [single-word bound](local-history.md#4-bounding-the-number-of-phrases)
grammar sizes polynomial in n and D suffice for all the source
lists, since the lap has fewer than $4^n$ steps. Use either
of the following equalities, according to the chosen second word.
$$
 (3a+c)+(3b-c)=3(a+b),\qquad
 (3a+c)+(-3b-c)=3(a-b).
$$
The [addition theorem](additive-history.md) gives a small **joint**
grammar for $(a,b,c)$ in either case. In particular no joint
bound on tagged climbs and spacings is assumed. The construction
also works with the binary or unmarked projection of c.

Expand each triple into $a$ rising steps and $b$ falling steps, giving
the peak vertex its label. Computing the heights needs only
$3m+1$ possible inputs per grammar rule. Rotate at the first
peak if time zero was a peak. Its incoming slope length and
initial valley height follow from the first climb and $H_j(0)$.
All expansions cost a polynomial since $a,b\le3m$. The
[decoder](paired_arch.py) implements the two alignments and this
expansion on compressed words. The observation routines that
supply inputs in tests use literal walks.

## What the three labels recover

The ordered even rank $2j+2$ at ordinary time $t+m-1-j$ is
$H_j(t)-j-[c>0]$, using zero for the bit off peaks. Indeed a
collision with the next mark requires a peak of this mark.
This gives W by the [paired retiming](paired-history.md#the-binary-walks).

For an internal odd rank $2j+1$, let $u=t+m-1-j$. Its positions
at u and $u+1$ are equal exactly when $H_j$ turns at t. On a
peak they equal $H_j(t)-j-1$. The even rank on the right is
split on input exactly at label zero. The even rank on the left
ends level with the odd rank exactly at label two. This follows
by applying the even-position formula at $j-1$, since the marks
$j-1,j$ do not coincide at a peak of j. Thus the label tells
whether the stay was blocked, free and split, or free and tied.
On a valley the right rank never splits on input.

The [extra check](rank-peak-bits.md#the-three-outcomes) concerns
short constant runs of the odd position entered by an increase
and left by a decrease. If there is a stay, the first stay is
at a peak of the rounded walk. Indeed the incoming step was up
and the first change of direction is down. All stays in the run
have the same blocked or free status. So the labels give the
blocked bit from the first stay and the split bit by testing for
label zero at any peak in the run.

This recovers the extra lists in that counter by a bounded scan
of a single marked walk. Rotate to ordinary time, retaining the
ordinary endpoints. Store the position, the direction of entry,
the number of stays capped at n, and the two bits. Emit a letter
only when the run closes with the chosen site and number of stays.
With one copy of each grammar rule per incoming state, each key
costs a polynomial and there are only polynomially many keys.
This proves the claimed bound including discovery.

## Checks and limitations

The [tests](test_paired_arch.py) compare both decoders to ordinary
particle positions and the three outcomes through width 24. They
also check $2^{40}$ copies of the width-eight lap, including a
last-letter error. The [scanner](paired_history.cpp) takes the
literal lap and computes the five ratios on the peak clock at
each mark. The [scanner tests](test_paired_history.py) compare
to literal substring sets through width 18.

    python3 -m unittest test_paired_arch test_paired_history
    g++ -O3 -std=c++17 paired_history.cpp -o /tmp/paired
    /tmp/paired 52 --arches 3000000

After the mark and peak count each line gives (factor count,
length) for the following columns. Maxima over marks are shown.

| n | Tagged rise | Duration | Displacement | Binary tag | Plain rise |
|---:|---:|---:|---:|---:|---:|
| 26 | 25 | 79/4 | 43/2 | 61/3 | 69/4 |
| 36 | 1039/5 | 547/3 | 1116/7 | 575/3 | 146 |
| 42 | 2769 | 20821/9 | 18376/9 | 19919/8 | 7335/4 |
| 50 | 40655/8 | 4259 | 38099/10 | 41444/9 | 10252/3 |
| 52 | 182558/9 | 191019/11 | 169160/11 | 200927/11 | 192637/14 |
| 56 | 52723/8 | 11031/2 | 24244/5 | 5946 | 57032/13 |

The plain rise counts are already large in this range. Simplifying
just the labels still leaves the growth of the unmarked lists open.
