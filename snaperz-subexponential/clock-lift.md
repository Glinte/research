# Empty intervals before root and section visits

For an erodible state x put H(x) equal to its erasure time and
B(x)=A^H(x) x. An *image time* on an ordinary orbit means an integer
time whose state equals B(x) for **some** x on that orbit. Include also
x off the directed B cycles. Write S_b for a head greater than b
followed by b zeros, and include the root itself at width n=b.

**Theorem.** A single all-one eroder of width b and duration h gives
the following exclusions on **every** erodible orbit of any width n>=b.
At each visit to S_b, the preceding M-1 ticks contain no image time.
Compute M from the [prefix ages](prefix-ages.md) as follows.

* At time h require the eroder to be nonempty and its full remaining
  prefix to have age h. This is the condition h<=C_b of that note.
* Among the nonempty balanced prefixes of the remaining word, take the
  least strictly positive value of h minus age. Use M=h+1 if there
  is none.

The [algorithm](clock_lift.py) takes O(bh+b) coordinate work, handling
O(log(b+h+2))-bit values. No period, full-width trajectory or erasure
lookup table is needed. The condition h<=C_b still has to be certified.
In particular, this theorem by itself gives no subexponential counter.

## 1. Ages exclude reverse jump endpoints

Consider an ordinary erodible trajectory y_t starting with y_0=O_b||z.
Let w be the [reverse erasure cost](reverse-erasure.md) and

    g(t) = t-w(y_t).

On an ordinary orbit g is nondecreasing since w(Ax)<=w(x)+1. Give each
balanced cut k of y_t the integer t-w(y_t[:k]), its *origin*. These
integers decrease weakly as k increases. Cut zero has origin t.

For t>=1 each positive cut copies the origin of its left neighbor in
the same row if its last cell is one. Otherwise it copies the origin of
that same cut in the preceding row. These are precisely the age rules.
Thus the only possible new origin in a row is t. The full-width origin
is g(t). The initial origins are nonpositive.

At time h the eroded word is a balanced prefix of y_h by
[prefix coupling](eroding-prefix-invariant.md). On that prefix the ages
computed by eroding agree with w. In particular there is a cut of
origin zero, so g(h)<=0. Every positive origin in the whole row occurs
inside this prefix by monotonicity in k. All these positive origins
are at least M by construction. Future origins cannot introduce one
of 1,...,M-1 since only the current time can be new. For earlier rows
including negative times use g(t)<=g(h). Thus

    g(Z) intersect {1,...,M-1} is empty.                    (1)

## 2. Transfer to forward completions

Set x_t=A^t x_0 with x_0 in S_b. Write D for the
[particle reflection](crossing-duality.md) and E=D A^n for the
[erasure reflection](reverse-erasure.md). Since w(E x)=H(x)-n,
E maps the erodible domain to itself and so does D.

The word D x_0 starts with O_b. Indeed the position of particle j
in D x_0 is the position of particle j in I^(j-1) x_0. For
0<=k<=b with k<n, the first k cells of I^k x_0 are U_k and the
next cell contains the old head minus k. This follows by the
[inverse ramp](canonical-ramp-simplex.md) since the zero immediately
after the active head insulates the tail at each step. So particle
k+1 is at k. This identifies the first b singleton cells, using the
position of particle b+1 when n>b.

Take y_0=D x_0 above. The reversing relation gives E x_s=y_(-s-n).
Consequently the image-time lift on x satisfies

    f(s) = s+H(x_s) = -g(-s-n).                           (2)

The set of image times is exactly f(Z) by periodicity. The desired
exclusion follows from (1). When b=n, one can compute the **exact**
gap to the last strictly preceding image as the first positive g(t)
on the ordinary all-one trajectory. It occurs by t=p_n. The function
`gap_at_width` stops earlier if the same argument certifies a gap
of at least n.

## 3. Starting a completion counter at the root

Assume the strictly preceding image gap at the root is at least n.
On a [completion cycle](erasure-completion-counter.md), reset a
full-width erasure marker at each completion. At each root the only
possible nonempty marker is the full width. If a root were strictly
inside one of these intervals, the marker could have suffered no
deletion since that interval began. In the n sweeps ending at the
root there is a terminal one, namely at I^(n-1) R_n=U_(n-1)||1.
The interval started at least n ticks earlier by the gap. This
contradiction proves the root is itself on the directed B cycle.
The width-one case also follows directly.

Thus in the certified range a completion counter may **start at R_n,
without a separate seed completion**. Sum the clocks and the ordinary
terminal counts until the next B return to R_n. Synchronization at
the root gives exactly one ordinary lap, hence the clock sum is p_n
and the parity of the count sum gives epsilon for n>=2. This removes
the earlier extra H(R_n) sweeps in a literal completion counter.
The new literal cost is p_n, plus any gap certification. Weighted
completion queries themselves remain a bottleneck.

There is also a lower-bound dichotomy for **all** n>=b. One has
H(R_n)<=p_n, since the nonempty eroding marker cannot be proper
at a root. Its image time H(R_n) is either p_n or a strictly
earlier time. Applying the exclusion at p_n gives

    p_n = H(R_n)    or    p_n >= H(R_n)+M.                (3)

This separates a single completion from every positive excess.
It uses no upper bound on p_n and no assumption n<=M.

## 4. Small certificates

| b | h | Remaining width | First cut of age h | M |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0 | 1 | 1 | 1 |
| 2 | 1 | 2 | 2 | 2 |
| 4 | 5 | 4 | 4 | 6 |
| 8 | 15 | 8 | 8 | 14 |
| 16 | 435 | 16 | 16 | 428 |
| 32 | 1871 | 24 | 24 | 1404 |

Each row certifies root membership throughout b<=n<=M. The omissions
at 3, 7 and 15 are checked separately by the single-width method.
Run `python -m unittest test_clock_lift`. This also compares endpoint
gaps against independent full-cycle forward erasure for all erodible
orbits through width nine and the root orbits through width 25.

## 5. Two larger windows

The [integer verifier](clock_lift_window.cpp) computes the same ages
as origins. At a positive balanced cut ending in one it copies the
origin immediately to its left. At a balanced cut ending in zero it
keeps the previous entry. Values at noncontacts are never read until
overwritten. The last positive origin encountered in a left-to-right
scan is the least one by monotonicity.

| b | h | Remaining width | First cut of age h | M | Pair gates |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 366775 | 56 | 56 | 366482 | 20176141 |
| 224 | 100003000 | 172 | 128 | 100002998 | 17100792294 |

Together these finite calculations prove the root belongs to the B
cycle for **every n through 100002998**. They also give (3) and the
section exclusion with M=100002998 for every n>=224. The eroder still
needs at least 172 more sweeps at width 224, so by prefix coupling and
the [canonical lower bound](erasure-front-counterexample.md),

    H(O_n) >= 100003172,    p_n >= 100003171+n      (n>=224).

These are lower bounds. The duration of the entire erasure, the
remaining completion queries, and the general complexity question
are not determined.

Reproduce with

    g++ -std=c++17 -O3 clock_lift_window.cpp -o /tmp/snaperz-clock
    /tmp/snaperz-clock 64 366775
    /tmp/snaperz-clock 224 100003000
    python -m unittest test_clock_lift test_clock_lift_window

The tests run the full width-64 checks and compare smaller controls
against the Python constructor. The longer width-224 command is
separate. It uses only one width-224 vector and one origin per cut.
