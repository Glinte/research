# Subexponentially many direct pulls per marker arrival

Let D(n) be the number of direct outer steps of the
[uncapped wall counter](mass-kernel-debit.md), K(n) the number of
[positive erasure marginals](erasure-marginal-clock.md), and q(n)
the number of [completion steps](erasure-completion-counter.md) on
the packed cycle. For n>=2,

    q(n) <= K(n) <= D(n) <= exp(O(sqrt(n log(n+1)))) q(n).

The same upper bound holds for the number of outer moves, including
the maximal lifted intervals. Thus a subexponential bound on **any**
of these quantities would imply it on all four. This controls the
outer traversal. The [smaller wall requests](mass-kernel-blocks.md)
still require a separate bound.

The main estimate applies inside the lap as well. At any one site,
even an interior site, at most exp(O(sqrt(n log(n+1)))) direct
pulls send their markers to the head on any one tick. The proof
uses only a finite sweep history, and allows nonsingleton pulls.

## A finite interval lemma

Use any ordinary sweep on a row of width w and mass m, with N=w+m.
Fix h>0. Choose active pulls from h at increasing phases s<T. A
marker starts at h on each such phase, moves left with its pile on
active pulls and stays on all other ticks. Suppose the following
conditions hold.

1. At T all these markers are at the same site j. If j=0, require
   that they first reached it exactly at T.
2. For any two chosen phases s<s', there is no site 0<i<h and time
   u with s'<u<=T such that both markers are at i at u and all
   outputs of cell i-1 at times s+1 through u are zero.

The number of chosen phases is at most

    exp(O(sqrt(N log(N+1)))).

**Proof.** Fix a threshold b>=1. Count the first source separately
and follow its marker from just after its launch to time T. It visits
at most w sites. Group the remaining sources by the current site i
of this first marker. Count separately any launch at the phase of
a drop of the first marker, at most one per site. The marker cannot
already be at 0 before T.

Consider one stay at i. Before the marker drops there are first
zero or more pushes into i and then only idle ticks. Indeed after
an idle tick cell i-1 is empty, so its next positive effective
count can only be one, which pulls i. Each push removes one unit
from the earlier prefix. Count separately all sources launched on
these push ticks, at most m per stay.

Write [a,e] for the remaining idle stretch in phases. Outputs at
i-1 at a+1 through e are zero. Here e is either the next drop
phase or T. Consider launches at a through e-1.

* If the marker stays through T, at most one launch remains in
  this stretch. Any two would both be at i at T in violation of
  condition 2.
* Otherwise let c be the mass strictly before i during the stretch.
  If i+c<=b, there are at most binom(i+c,i)<=2^b possible
  earlier prefixes of mass at most c. The sweep of that prefix
  determines whether to stay or drop, independently of the tail.
  A repetition before the drop would prevent the drop forever.
  Thus there are at most 2^b launches in the stretch.
* For i+c>b, the suffix beginning at i evolves independently on
  [a,e], with width plus mass smaller by i+c. Partition launches
  by the site of their marker at e. None of these markers can be
  to the left of i. At most one can be at i, by condition 2.
  Each of the at most w remaining groups satisfies both hypotheses
  on the shorter row, with terminal time e and positive endpoint.
  In particular a forbidden meeting for an interior suffix site
  would also be forbidden in the original row.

There are at most N^2 recursive groups and O(N(N+2^b)) separate
charges per node. The recursion depth is at most N/b. This gives
exp(O(b+(1+N/b) log(N+1))) with one b throughout. Taking b near
sqrt(N log(N+1)) proves the estimate.

### Application to direct physical pulls

A direct pull has no [affordable pivot](mass-kernel-forward.md).
If two such pulls from h violated condition 2, the intervening
pulls from h would also have their markers at i at time u. This
follows by the order of the one-site paths. From u until i is
pulled, outputs at i-1 stay zero since only an effective singleton
can next activate that empty cell. Thus the original pull and
the very next pull share the marked pull through i with the
exterior free throughout, an affordable pivot. On the packed lap
the marked pull always exists, since the packed root forces every
marker to have reached 0. This proves the claimed bound for any
one arrival. It also applies on an autonomous wall with the same
termination property.

## Comparing the three sections

On the diagonal, the arrival time of a terminal marker launched
at phase s is s+H(u) where the state is u followed by one.
The [debit identity](mass-kernel-units.md) says that successive
arrival times differ by the erasure marginal. The positive
marginals occur only at active pulls. Thus on one lap there are
K(n) distinct arrivals, including the final one at the root.
The last pull of each group has positive debit and is direct.
The finite interval lemma bounds the number of direct pulls in
that group, proving

    K(n) <= D(n) <= exp(O(sqrt(n log(n+1)))) K(n).

At most n consecutive maximal lifts occur between direct steps
by [strict pivot decrease](mass-kernel-blocks.md). This gives
the bound for outer moves as well.

For a sharper comparison with q(n), let b(y) count nonempty
balanced prefixes of y, including the full word. At the q(n)
completion endpoints y on the synchronized cycle,

    q(n) <= K(n) <= sum_y b(y) <= n q(n).

The first inequality follows from the completion-cycle theorem.
To see the second, write f(t)=t+H(x_t) on the ordinary lap. It
is nondecreasing. In a completion interval from a to T=f(a),
consider terminal markers launched at phases a<s<=T. Their
arrival times are f(s-1), since sweeping the preceding row and
erasing the terminal one leaves exactly the marked prefix. Thus
none arrives before T. At T each remaining marker gives a proper
balanced prefix of y=x_T, allowing the empty prefix for an arrival
at T. These b(y) possible prefixes determine the arrival times
uniquely by adding their erasure times to T. The completion
intervals partition one ordinary lap, giving the inequality.

## Measurements

The [literal census](mass_kernel_groups.py) works backwards from
the packed root for the direct groups and separately computes the
completion endpoints by sweeping. The final column is the largest
number of direct terminal pulls with one arrival time.

| n | q | Sum of b(y) | K | D | Largest |
|---:|---:|---:|---:|---:|---:|
| 16 | 2 | 3 | 2 | 2 | 1 |
| 25 | 6 | 22 | 7 | 31 | 8 |
| 27 | 10 | 31 | 10 | 23 | 5 |
| 29 | 10 | 36 | 10 | 16 | 4 |
| 31 | 42 | 154 | 45 | 93 | 6 |
| 35 | 30 | 120 | 32 | 69 | 6 |

Run `python -m unittest mass_kernel_groups_test`. The checks
through n=30 compare the direct counts with the counter's actual
keys and the distinct arrivals with the positive wall debits.
